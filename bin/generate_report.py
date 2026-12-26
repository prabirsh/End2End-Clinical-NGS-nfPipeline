#!/usr/bin/env python3
"""
Generate the per-sample HTML report from the pipeline's own output files.

Every number in the report is read from a file the pipeline wrote:

  --qc          FASTQC_FILTER JSON (parse_fastqc.py): total_sequences, percent_q30,
                percent_gc, adapter_content
  --coverage    CALCULATE_COVERAGE summary: "Mean depth: X" and
                "Bases >=Nx: hit of n (pct%)"
  --duplicates  Picard/GATK MarkDuplicates metrics (PERCENT_DUPLICATION column)
  --variants    variant table (bcftools query -H): one row per filtered variant
  --purity      somatic only: TUMOR_PURITY_ESTIMATE text, shown as is

A file that is missing or cannot be parsed shows as MISSING, and the sample is
then never called PASS. The pipeline does not judge clinical actionability, so
the report says so instead of counting "actionable" variants.
"""
import argparse
import html
import json
import re
from datetime import datetime

PASS, WARN, FAIL, MISSING = 'PASS', 'WARN', 'FAIL', 'MISSING'

# These mirror the warnings in FASTQC_FILTER and MARK_DUPLICATES
MAX_ADAPTER_PCT = 5.0
GC_RANGE = (36.0, 44.0)
DUP_WARN, DUP_FAIL = 0.30, 0.50


def read_qc(path):
    try:
        with open(path, encoding='utf-8') as f:
            data = json.load(f)
        return data if isinstance(data, dict) else None
    except (OSError, ValueError):
        return None


def read_coverage(path):
    """Parse the CALCULATE_COVERAGE summary; None if the expected lines are absent."""
    try:
        with open(path, encoding='utf-8') as f:
            text = f.read()
    except OSError:
        return None
    mean = re.search(r'^Mean depth:\s*([\d.]+)', text, re.M)
    bases = re.search(r'^Bases >=(\d+)x:\s*(\d+)(?: of (\d+))?\s*\(([\d.]+)%\)', text, re.M)
    if not mean or not bases:
        return None
    return {
        'mean': float(mean.group(1)),
        'depth': int(bases.group(1)),
        'hit': int(bases.group(2)),
        'n': int(bases.group(3) or 0),
        'pct': float(bases.group(4)),
    }


def read_duplicate_rate(path):
    """PERCENT_DUPLICATION (a fraction) from a Picard metrics file, or None."""
    try:
        with open(path, encoding='utf-8') as f:
            lines = [line.rstrip('\n') for line in f]
    except OSError:
        return None
    for i, line in enumerate(lines):
        if line.startswith('LIBRARY\t'):
            header = line.split('\t')
            if i + 1 >= len(lines) or 'PERCENT_DUPLICATION' not in header:
                return None
            values = lines[i + 1].split('\t')
            try:
                return float(values[header.index('PERCENT_DUPLICATION')])
            except (IndexError, ValueError):
                return None
    return None


def read_variants(path):
    """(columns, rows) from a bcftools query -H table, or None if unreadable."""
    try:
        with open(path, encoding='utf-8') as f:
            lines = [line.rstrip('\n') for line in f if line.strip()]
    except OSError:
        return None
    columns, rows = [], []
    for line in lines:
        if line.startswith('#'):
            # "# [1]CHROM\t[2]POS..." -> ["CHROM", "POS", ...]
            columns = [re.sub(r'^\s*\[\d+\]', '', c) for c in line.lstrip('#').split('\t')]
        else:
            rows.append(line.split('\t'))
    return columns, rows


def read_text(path):
    try:
        with open(path, encoding='utf-8') as f:
            return f.read()
    except OSError:
        return None


def at_least(value, threshold):
    return PASS if value >= threshold else FAIL


def qc_rows(qc, args):
    if qc is None:
        return [('Raw read QC', 'not available', 'QC JSON missing or unreadable', MISSING)]
    rows = []
    total = qc.get('total_sequences')
    if isinstance(total, (int, float)):
        rows.append(('Total reads (R1 + R2)', f'{int(total):,}', f'>= {args.min_reads:,}', at_least(total, args.min_reads)))
    else:
        rows.append(('Total reads (R1 + R2)', 'not available', f'>= {args.min_reads:,}', MISSING))
    q30 = qc.get('percent_q30')
    if isinstance(q30, (int, float)):
        rows.append(('Reads with mean Phred >= 30', f'{q30:.1f}%', f'>= {args.min_q30:g}%', at_least(q30, args.min_q30)))
    else:
        rows.append(('Reads with mean Phred >= 30', 'not available', f'>= {args.min_q30:g}%', MISSING))
    gc = qc.get('percent_gc')
    if isinstance(gc, (int, float)):
        ok = GC_RANGE[0] < gc < GC_RANGE[1]
        rows.append(('GC content', f'{gc:.1f}%', f'{GC_RANGE[0]:g}-{GC_RANGE[1]:g}%', PASS if ok else WARN))
    adapter = qc.get('adapter_content')
    if isinstance(adapter, (int, float)):
        rows.append(('Adapter content (max)', f'{adapter:.1f}%', f'<= {MAX_ADAPTER_PCT:g}%', PASS if adapter <= MAX_ADAPTER_PCT else WARN))
    return rows


def coverage_rows(cov, dup, args):
    rows = []
    if cov is None:
        rows.append(('Target coverage', 'not available', 'coverage summary missing or unreadable', MISSING))
    else:
        rows.append(('Mean target depth', f"{cov['mean']:.1f}x", f'>= {args.min_coverage}x', at_least(cov['mean'], args.min_coverage)))
        of_n = f" ({cov['hit']:,} of {cov['n']:,})" if cov['n'] else ''
        rows.append((f"Target bases >= {cov['depth']}x", f"{cov['pct']:.2f}%{of_n}", f'>= {args.min_target_pct:g}%', at_least(cov['pct'], args.min_target_pct)))
    if dup is None:
        rows.append(('Duplicate rate', 'not available', 'duplicate metrics missing or unreadable', MISSING))
    else:
        status = FAIL if dup > DUP_FAIL else (WARN if dup > DUP_WARN else PASS)
        rows.append(('Duplicate rate', f'{100 * dup:.1f}%', f'<= {100 * DUP_WARN:g}% (fail > {100 * DUP_FAIL:g}%)', status))
    return rows


def metrics_table(rows):
    out = ['<table>', '<tr><th>Metric</th><th>Value</th><th>Threshold</th><th>Status</th></tr>']
    for name, value, threshold, status in rows:
        out.append(f'<tr><td>{html.escape(name)}</td><td>{html.escape(value)}</td>'
                   f'<td>{html.escape(threshold)}</td><td class="{status.lower()}">{status}</td></tr>')
    out.append('</table>')
    return '\n'.join(out)


def variants_table(columns, rows, max_rows):
    if not rows:
        return '<p>No variants passed filtering.</p>'
    shown = rows[:max_rows]
    out = ['<table>', '<tr>' + ''.join(f'<th>{html.escape(c)}</th>' for c in columns) + '</tr>']
    for row in shown:
        out.append('<tr>' + ''.join(f'<td>{html.escape(v)}</td>' for v in row) + '</tr>')
    out.append('</table>')
    if len(rows) > max_rows:
        out.append(f'<p>Showing the first {max_rows:,} of {len(rows):,} variants; '
                   'the full list is in the variant table file.</p>')
    return '\n'.join(out)


def overall(rows):
    statuses = [r[3] for r in rows]
    problems = [f'{r[0]} ({r[3]})' for r in rows if r[3] != PASS]
    if FAIL in statuses:
        return FAIL, 'QC FAILED: ' + '; '.join(problems) + '. Not suitable for reporting without review.'
    if problems:
        return 'REVIEW', 'QC needs manual review: ' + '; '.join(problems) + '.'
    return PASS, 'All QC metrics are within the configured thresholds.'


def build_report(args):
    qc = read_qc(args.qc)
    cov = read_coverage(args.coverage)
    dup = read_duplicate_rate(args.duplicates)
    variants = read_variants(args.variants)

    qc_part = qc_rows(qc, args)
    cov_part = coverage_rows(cov, dup, args)
    status, verdict = overall(qc_part + cov_part)

    if variants is None:
        variant_count = None
        variant_html = '<p class="missing">Variant table missing or unreadable.</p>'
        status, verdict = (status if status == FAIL else 'REVIEW'), verdict + ' Variant table missing.'
    else:
        columns, rows = variants
        variant_count = len(rows)
        variant_html = variants_table(columns, rows, args.max_variant_rows)

    count_text = 'not available' if variant_count is None else f'{variant_count:,}'
    purity_html = ''
    if args.purity:
        purity = read_text(args.purity)
        body = html.escape(purity) if purity is not None else 'Purity file missing or unreadable.'
        purity_html = f'<h2>Tumor Purity</h2>\n<pre>{body}</pre>'

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="utf-8">
    <title>NGS Report - {html.escape(args.sample)}</title>
    <style>
        body {{ font-family: Arial, sans-serif; margin: 40px; }}
        h1 {{ color: #2c3e50; }}
        h2 {{ color: #34495e; border-bottom: 2px solid #3498db; padding-bottom: 5px; }}
        table {{ border-collapse: collapse; width: 100%; margin: 20px 0; }}
        th, td {{ border: 1px solid #ddd; padding: 8px; text-align: left; }}
        th {{ background-color: #3498db; color: white; }}
        .pass {{ color: #27ae60; font-weight: bold; }}
        .fail {{ color: #e74c3c; font-weight: bold; }}
        .warn, .review, .missing {{ color: #d35400; font-weight: bold; }}
        pre {{ background: #f6f8fa; padding: 12px; white-space: pre-wrap; }}
    </style>
</head>
<body>
    <h1>NGS Analysis Report</h1>
    <p><strong>Sample ID:</strong> {html.escape(args.sample)}</p>
    <p><strong>Analysis:</strong> {html.escape(args.analysis)}</p>
    <p><strong>Report Date:</strong> {datetime.now().strftime("%Y-%m-%d %H:%M:%S")}</p>
    <p><strong>Pipeline Version:</strong> {html.escape(args.pipeline_version)}</p>

    <h2>Overall QC</h2>
    <p class="{status.lower()}">{status}</p>
    <p>{html.escape(verdict)}</p>

    <h2>Raw Read QC</h2>
    {metrics_table(qc_part)}

    <h2>Coverage and Duplicates</h2>
    {metrics_table(cov_part)}

    {purity_html}

    <h2>Variants</h2>
    <p>Variants passing filters: {count_text}</p>
    <p>Clinical significance and actionability are not assessed by this pipeline;
       every variant needs expert review before any clinical use.</p>
    {variant_html}

    <hr>
    <p><small>Research use only. Not validated for clinical diagnostics.</small></p>
</body>
</html>
"""


def main():
    parser = argparse.ArgumentParser(description='Generate the per-sample NGS report')
    parser.add_argument('--sample', required=True)
    parser.add_argument('--qc', required=True)
    parser.add_argument('--coverage', required=True)
    parser.add_argument('--variants', required=True)
    parser.add_argument('--duplicates', required=True)
    parser.add_argument('--purity')
    parser.add_argument('--analysis', default='germline')
    parser.add_argument('--min-reads', type=int, default=10_000_000)
    parser.add_argument('--min-q30', type=float, default=80.0)
    parser.add_argument('--min-coverage', type=int, default=50)
    parser.add_argument('--min-target-pct', type=float, default=95.0)
    parser.add_argument('--max-variant-rows', type=int, default=500)
    parser.add_argument('--pipeline-version', default='unknown')
    parser.add_argument('--output', required=True)
    args = parser.parse_args()

    with open(args.output, 'w', encoding='utf-8') as f:
        f.write(build_report(args))
    print(f'Report generated: {args.output}')


if __name__ == '__main__':
    main()
