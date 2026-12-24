#!/usr/bin/env python3
"""
Generate the bundled test data: a small synthetic genome with reads simulated from it.

Everything here is self-consistent, so the pipeline can run end to end on it:
  reference/test_ref.fa (+ .fai, .dict)  8 kb random contig "chr_test", 42% GC
  target_regions.bed                     five 300 bp targets on that contig
  *_R1/_R2.fastq.gz                      5,000 read pairs (2 x 100 bp) per sample, ~125x
  resources/*.vcf                        known sites (BQSR), population AFs
                                         (--gnomad_common and --gnomad_af) and a PoN
  truth.tsv                              every simulated variant and its expected VAF

Samples (same names as samples.csv):
  SAMPLE001          germline: 4 heterozygous SNVs + 1 homozygous-alt SNV
  PATIENT001_normal  germline: 3 heterozygous SNVs
  PATIENT001_tumor   the same 3 germline SNVs + 3 somatic SNVs at ~30% VAF
                     (60% purity x heterozygous)

The sequence is synthetic: it is not GRCh38, and VEP cannot annotate it, so test
runs use --skip_annotation. Uses only the Python standard library and a fixed seed:
rerunning reproduces the same files. The resource VCFs are then bgzipped and
indexed by prepare_test_reference.sh (or already are, in the repository).
"""
import gzip
import hashlib
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 42
CONTIG = 'chr_test'
LENGTH = 8000
GC = 0.42
READ_LEN = 100
PAIRS = 5000
PURITY = 0.6
ERROR_RATE = 0.001

# BED-style (0-based start, end exclusive)
TARGETS = [(1000, 1300), (2200, 2500), (3400, 3700), (4600, 4900), (5800, 6100)]

# 1-based positions, all well inside a target
GERMLINE = {
    'SAMPLE001': [(1101, 'het'), (2301, 'het'), (3501, 'het'), (4701, 'het'), (5901, 'hom')],
    'PATIENT001': [(1201, 'het'), (3601, 'het'), (6001, 'het')],
}
SOMATIC = {'PATIENT001_tumor': [1151, 2401, 4801]}
SAMPLES = {  # sample_id -> individual whose germline variants it carries
    'SAMPLE001': 'SAMPLE001',
    'PATIENT001_tumor': 'PATIENT001',
    'PATIENT001_normal': 'PATIENT001',
}
PON_SITES = [1251, 3551]  # artifact sites for the panel of normals, not simulated
EXTRA_POPULATION_SITES = 12  # more common SNPs in the targets, for contamination

COMPLEMENT = str.maketrans('ACGT', 'TGCA')
TRANSITION = {'A': 'G', 'G': 'A', 'C': 'T', 'T': 'C'}


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def random_genome(rng):
    weights = [(1 - GC) / 2, GC / 2, GC / 2, (1 - GC) / 2]
    return ''.join(rng.choices('ACGT', weights=weights, k=LENGTH))


def with_alts(genome, positions):
    seq = list(genome)
    for pos in positions:
        seq[pos - 1] = TRANSITION[genome[pos - 1]]
    return ''.join(seq)


def write_reference(genome):
    ref_dir = os.path.join(HERE, 'reference')
    os.makedirs(ref_dir, exist_ok=True)
    fasta = os.path.join(ref_dir, 'test_ref.fa')
    header = f'>{CONTIG}\n'
    with open(fasta, 'w', newline='\n') as f:
        f.write(header)
        for i in range(0, LENGTH, 60):
            f.write(genome[i:i + 60] + '\n')
    # samtools faidx format: name, length, offset of first base, bases/line, bytes/line
    with open(fasta + '.fai', 'w', newline='\n') as f:
        f.write(f'{CONTIG}\t{LENGTH}\t{len(header)}\t60\t61\n')
    # Picard/GATK sequence dictionary (a SAM header)
    md5 = hashlib.md5(genome.upper().encode()).hexdigest()
    with open(os.path.join(ref_dir, 'test_ref.dict'), 'w', newline='\n') as f:
        f.write('@HD\tVN:1.6\n')
        f.write(f'@SQ\tSN:{CONTIG}\tLN:{LENGTH}\tM5:{md5}\n')


def write_bed():
    with open(os.path.join(HERE, 'target_regions.bed'), 'w', newline='\n') as f:
        for i, (start, end) in enumerate(TARGETS, 1):
            f.write(f'{CONTIG}\t{start}\t{end}\tTARGET_{i}\n')


def haplotypes(genome, sample):
    """Sequences a fragment can come from, with the probability of each."""
    germ = GERMLINE[SAMPLES[sample]]
    hap0 = with_alts(genome, [p for p, _ in germ])  # het and hom alts
    hap1 = with_alts(genome, [p for p, kind in germ if kind == 'hom'])
    if sample not in SOMATIC:
        return [(hap0, 0.5), (hap1, 0.5)]
    # Tumor cells carry the somatic SNVs on haplotype 0; normal contamination does not
    tumor0 = with_alts(hap0, SOMATIC[sample])
    return [(tumor0, 0.5 * PURITY), (hap0, 0.5 * (1 - PURITY)), (hap1, 0.5)]


def sequence_read(rng, seq):
    """Add sequencing errors; quality 'F' (Q37), '5' (Q20) on an error base."""
    bases, quals = [], []
    for base in seq:
        if rng.random() < ERROR_RATE:
            bases.append(rng.choice([b for b in 'ACGT' if b != base]))
            quals.append('5')
        else:
            bases.append(base)
            quals.append('F')
    return ''.join(bases), ''.join(quals)


def write_fastqs(rng, genome, sample):
    haps = haplotypes(genome, sample)
    seqs = [h for h, _ in haps]
    weights = [w for _, w in haps]
    paths = [os.path.join(HERE, f'{sample}_R{n}.fastq.gz') for n in (1, 2)]
    # mtime=0 keeps the gzip bytes identical between runs
    with gzip.GzipFile(paths[0], 'wb', mtime=0) as r1, gzip.GzipFile(paths[1], 'wb', mtime=0) as r2:
        for i in range(PAIRS):
            hap = rng.choices(seqs, weights=weights)[0]
            frag_len = max(200, min(400, int(rng.gauss(300, 30))))
            start = rng.randrange(0, LENGTH - frag_len + 1)
            frag = hap[start:start + frag_len]
            first, second = frag[:READ_LEN], revcomp(frag[-READ_LEN:])
            if rng.random() < 0.5:  # both orientations, so strand-bias filters see balance
                first, second = second, first
            name = f'@SIM:{sample}:{i + 1}'
            for handle, read, mate in ((r1, first, 1), (r2, second, 2)):
                seq, qual = sequence_read(rng, read)
                handle.write(f'{name} {mate}:N:0:1\n{seq}\n+\n{qual}\n'.encode())


def write_vcf(path, records, info_header=''):
    with open(path, 'w', newline='\n') as f:
        f.write('##fileformat=VCFv4.2\n')
        f.write(f'##contig=<ID={CONTIG},length={LENGTH}>\n')
        if info_header:
            f.write(info_header + '\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for pos, vid, ref, alt, info in sorted(records):
            f.write(f'{CONTIG}\t{pos}\t{vid}\t{ref}\t{alt}\t.\tPASS\t{info}\n')


def write_resources(rng, genome):
    res_dir = os.path.join(HERE, 'resources')
    os.makedirs(res_dir, exist_ok=True)
    germline_sites = sorted({p for sites in GERMLINE.values() for p, _ in sites})

    known = [(p, f'rs_test_{i}', genome[p - 1], TRANSITION[genome[p - 1]], '.')
             for i, p in enumerate(germline_sites, 1)]
    write_vcf(os.path.join(res_dir, 'known_sites.vcf'), known)

    # Population allele frequencies: the simulated germline sites plus extra common
    # SNPs. AFs stay in 0.05-0.20, the range GetPileupSummaries uses by default.
    taken = set(germline_sites) | {p for s in SOMATIC.values() for p in s} | set(PON_SITES)
    extra = []
    while len(extra) < EXTRA_POPULATION_SITES:
        start, end = rng.choice(TARGETS)
        pos = rng.randrange(start + 20, end - 20) + 1
        if all(abs(pos - t) > 5 for t in taken):
            taken.add(pos)
            extra.append(pos)
    population = [(p, '.', genome[p - 1], TRANSITION[genome[p - 1]], f'AF={rng.uniform(0.05, 0.2):.3f}')
                  for p in germline_sites + extra]
    write_vcf(os.path.join(res_dir, 'population_af.vcf'), population,
              '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency in the (synthetic) population">')

    pon = [(p, '.', genome[p - 1], TRANSITION[genome[p - 1]], '.') for p in PON_SITES]
    write_vcf(os.path.join(res_dir, 'pon.vcf'), pon)


def write_truth(genome):
    rows = []
    for sample, individual in SAMPLES.items():
        for pos, kind in GERMLINE[individual]:
            rows.append((sample, pos, genome[pos - 1], TRANSITION[genome[pos - 1]],
                         f'germline_{kind}', '1.00' if kind == 'hom' else '0.50'))
        for pos in SOMATIC.get(sample, []):
            rows.append((sample, pos, genome[pos - 1], TRANSITION[genome[pos - 1]],
                         'somatic', f'{0.5 * PURITY:.2f}'))
    with open(os.path.join(HERE, 'truth.tsv'), 'w', newline='\n') as f:
        f.write('sample\tchrom\tpos\tref\talt\ttype\texpected_vaf\n')
        for sample, pos, ref, alt, kind, vaf in sorted(rows):
            f.write(f'{sample}\t{CONTIG}\t{pos}\t{ref}\t{alt}\t{kind}\t{vaf}\n')


def main():
    rng = random.Random(SEED)
    genome = random_genome(rng)
    write_reference(genome)
    write_bed()
    for sample in SAMPLES:
        write_fastqs(rng, genome, sample)
    write_resources(rng, genome)
    write_truth(genome)
    print(f'Test data written under {HERE}')


if __name__ == '__main__':
    main()
