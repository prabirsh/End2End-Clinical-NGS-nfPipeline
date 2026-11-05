#!/usr/bin/env python3
"""
Parse FastQC output and extract clinical QC metrics.

Takes the FastQC zip files of one sample (R1 and R2) and prints a single JSON
object that combines them:

  total_sequences  reads across all files (R1 + R2)
  percent_q30      % of reads whose mean Phred quality is >= 30, from the
                   "Per sequence quality scores" module. FastQC does not report
                   per-base Q30, so this is a read-level measure.
  percent_gc       read-weighted mean %GC
  adapter_content  highest cumulative adapter % at any read position, worst file

A per-file breakdown and the FastQC module verdicts are kept under "files".
A one-line summary per file goes to stderr for the task log.
"""
import json
import sys
import zipfile


def read_modules(text):
    """Split fastqc_data.txt into {module name: (status, rows)}."""
    modules = {}
    name = None
    for line in text.splitlines():
        if line.startswith('>>END_MODULE'):
            name = None
        elif line.startswith('>>'):
            name, _, status = line[2:].partition('\t')
            modules[name] = (status.strip(), [])
        elif name is not None and line and not line.startswith('#'):
            modules[name][1].append(line.split('\t'))
    return modules


def parse_fastqc_zip(fastqc_zip):
    """Return the raw counts needed to combine files, plus module verdicts."""
    with zipfile.ZipFile(fastqc_zip, 'r') as z:
        data_file = next(f for f in z.namelist() if f.endswith('fastqc_data.txt'))
        modules = read_modules(z.read(data_file).decode('utf-8'))

    basic = {row[0]: row[1] for row in modules.get('Basic Statistics', ('', []))[1] if len(row) > 1}
    total = int(basic.get('Total Sequences', 0))
    gc = float(basic.get('%GC', 0))

    q30_reads = q_reads = 0.0
    for row in modules.get('Per sequence quality scores', ('', []))[1]:
        quality, count = int(row[0]), float(row[1])
        q_reads += count
        if quality >= 30:
            q30_reads += count

    adapter_rows = modules.get('Adapter Content', ('', []))[1]
    adapter = max((float(v) for row in adapter_rows for v in row[1:]), default=0.0)

    return {
        'file': basic.get('Filename', fastqc_zip),
        'total_sequences': total,
        'percent_gc': gc,
        'q30_reads': q30_reads,
        'q_reads': q_reads,
        'adapter_content': adapter,
        'adapter_content_available': bool(adapter_rows),
        'module_status': {name: status for name, (status, _) in modules.items()},
    }


def combine(per_file):
    """Merge per-file metrics into one sample-level record."""
    total = sum(f['total_sequences'] for f in per_file)
    q_reads = sum(f['q_reads'] for f in per_file)
    q30 = sum(f['q30_reads'] for f in per_file)
    gc = sum(f['percent_gc'] * f['total_sequences'] for f in per_file) / total if total else 0.0
    return {
        'total_sequences': total,
        'percent_q30': round(100.0 * q30 / q_reads, 2) if q_reads else 0.0,
        'q30_method': 'percent of reads with mean Phred >= 30 (FastQC Per sequence quality scores)',
        'percent_gc': round(gc, 2),
        'adapter_content': round(max(f['adapter_content'] for f in per_file), 2),
        'adapter_content_available': all(f['adapter_content_available'] for f in per_file),
        'files': [
            {
                'file': f['file'],
                'total_sequences': f['total_sequences'],
                'percent_q30': round(100.0 * f['q30_reads'] / f['q_reads'], 2) if f['q_reads'] else 0.0,
                'percent_gc': f['percent_gc'],
                'adapter_content': round(f['adapter_content'], 2),
                'module_status': f['module_status'],
            }
            for f in per_file
        ],
    }


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print("Usage: parse_fastqc.py <fastqc.zip> [<fastqc.zip> ...]", file=sys.stderr)
        sys.exit(1)

    per_file = [parse_fastqc_zip(path) for path in sys.argv[1:]]
    for f in per_file:
        print(f"=== FastQC {f['file']}: {f['total_sequences']:,} reads, "
              f"%GC {f['percent_gc']:g}, adapter max {f['adapter_content']:.2f}% ===", file=sys.stderr)
    print(json.dumps(combine(per_file), indent=2))
