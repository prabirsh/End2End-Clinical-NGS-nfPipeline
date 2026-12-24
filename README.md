# End to End Clinical NGS Nextflow Pipeline 

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A524.04.0-brightgreen.svg)](https://www.nextflow.io/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**Maintained by: Prabir**
##  What This Pipeline Does

An automated NGS analysis pipeline that runs end-to-end from FASTQ to results.

- Automated **QC checks** with clear pass/fail customize logic  
- **Standalone HTML report** generation  
- Can be launched via **command line** or **web interface**

### Web Interface (Current Status)
- Web UI is a **template/demo**
- Uses **dummy data** for workflow illustration
- Backend integration and walkthrough video **planned**

---
### ▶️ Pipeline Web Interface Demo

 End 2 END Nextflow Pipeline Web Interface (Dummy) ![alt text](END_2_END_nfNGS.gif)

*Demo video showing the web interface workflow (UI template with dummy data).*



## Featuring:

- ✅ **GATK HaplotypeCaller** for germline variant calling
- ✅ **GATK Mutect2** for somatic variant calling with Panel of Normals support
- ✅ Comprehensive QC and coverage analysis
- ✅ Clinical-grade variant annotation
- ✅ Modern web interface and command-line execution
- ✅ Professional HTML reports

---

## 📊 Pipeline Overview

```
┌────────────────┐
│  FASTQ Files   │  Input: Paired-end reads
└───────┬────────┘
        │
        ▼
┌────────────────┐
│   Raw QC       │  FastQC -> Fail if <10M reads, <80% Q30
└───────┬────────┘  Clinical checkpoint: Reject poor quality
        │
        ▼
┌────────────────┐
│  Alignment     │  BWA-MEM -> SAM -> Sorted BAM
└───────┬────────┘  Mark duplicates, BQSR (if known sites)
        │
        ▼
┌────────────────┐
│  Coverage QC   │  Mean depth, uniformity, dropout detection
└───────┬────────┘  Clinical checkpoint: Ensure ≥100x target coverage
        │
        ├──────────────────┬──────────────────┐
        ▼                  ▼                  ▼
   ┌─────────┐      ┌─────────┐       ┌─────────┐
   │Germline │      │ Somatic │       │ Somatic │
   │         │      │ Paired  │       │Tumor-Only│
   │HaplotypeCaller | Mutect2 │       │Mutect2+PON
   └────┬────┘      └────┬────┘       └────┬────┘
        │                │                  │
        └────────┬───────┴──────────────────┘
                 ▼
        ┌────────────────┐
        │Variant Filtering  VCF -> Filtered VCF
        └───────┬────────┘  Depth, VAF, strand bias, population frequency
                │
                ▼
        ┌────────────────┐
        │  Annotation    │  VEP/ANNOVAR + ClinVar + COSMIC + OncoKB
        └───────┬────────┘
                │
                ▼
        ┌────────────────┐
        │Clinical Report │  HTML/PDF with QC metrics + actionable variants
        └────────────────┘
```

---


## Quick Start

## Installation

### A. System Requirements

- **Operating System**: Linux (Ubuntu 20.04+, CentOS 7+) or macOS
- **CPU**: 8+ cores recommended
- **RAM**: 32 GB minimum, 64 GB recommended
- **Storage**: 500 GB+ for analysis workspace

### B. Prerequisites

```bash
# Java 17 or later (current Nextflow releases no longer run on Java 11)
sudo apt install openjdk-17-jre-headless

# Python 3.8+
sudo apt install python3 python3-pip

# Docker (recommended)
curl -fsSL https://get.docker.com | sh
```

With `-profile docker` (or `singularity`) every step runs in its own pinned image
(FastQC, BWA + samtools, GATK 4.5.0.0, bcftools, VEP 110.1, Python); Nextflow pulls
them on first use. `-profile conda` builds the same tools from `environment.yml`.

### C. Automated Installation

```bash
# Download the pipeline
git clone https://github.com/prabirsh/End2End-Clinical-NGS-nfPipeline
cd End2End-Clinical-NGS-nfPipeline

# Run installer
sudo ./install.sh
```

### D. Manual Installation

```bash
# Install Nextflow
curl -s https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/

# Tools: either Docker (images are pulled automatically) or the conda environment.
# On a stock Miniconda, first remove Anaconda's 'defaults' channel (or accept its
# terms of service), or conda stops before solving. install.sh avoids this for you.
conda config --remove channels defaults
conda env create -n clinical_NGS_nf -f environment.yml
```

---

### Test Run (bundled synthetic data)

`test_data/` holds a small synthetic genome (8 kb contig `chr_test`, five 300 bp
targets) with ~125x simulated reads for three samples, plus matching resource VCFs.
`test_data/truth.tsv` lists every simulated variant and its expected VAF:
SAMPLE001 has 4 heterozygous + 1 homozygous SNV; PATIENT001 has 3 germline SNVs and
3 tumor-only somatic SNVs at ~30% VAF. The data is regenerated with
`python test_data/make_test_data.py` (fixed seed).

The sequence is not GRCh38, so these runs use `--skip_annotation`, and the read-count
gate is lowered with `--min_reads 1000`.

```bash
# One time: build the BWA index of the test reference
bash test_data/prepare_test_reference.sh

# Germline (all three samples)
nextflow run main.nf -profile docker \
    --analysis_type germline \
    --sample_sheet test_data/samples.csv \
    --reference_genome test_data/reference/test_ref.fa \
    --target_bed test_data/target_regions.bed \
    --known_sites test_data/resources/known_sites.vcf.gz \
    --min_reads 1000 --skip_annotation \
    --max_cpus 4 --max_memory 6.GB \
    --outdir results/test_germline

# Somatic, tumor-normal (PATIENT001). For tumor-only use
# --analysis_type somatic_tumor_only and add --pon test_data/resources/pon.vcf.gz
nextflow run main.nf -profile docker \
    --analysis_type somatic_paired \
    --sample_sheet test_data/samples.csv \
    --reference_genome test_data/reference/test_ref.fa \
    --target_bed test_data/target_regions.bed \
    --gnomad_common test_data/resources/population_af.vcf.gz \
    --gnomad_af test_data/resources/population_af.vcf.gz \
    --min_reads 1000 --skip_annotation \
    --max_cpus 4 --max_memory 6.GB \
    --outdir results/test_somatic
```

---

### Web Interface
```bash
# Start the web server
cd web
python3 api_server.py

# Open browser to http://localhost:5000
```

The server listens on `127.0.0.1` only. Set `NGS_API_HOST=0.0.0.0` to open it to your
network; Flask's debug mode (`NGS_API_DEBUG=1`) is honoured on localhost only, because
its debugger can run code.

### Command Line
```bash
# Germline analysis
nextflow run main.nf \
    --analysis_type germline \
    --sample_sheet samples.csv \
    --reference_genome /path/to/GRCh38.fa \
    --target_bed /path/to/targets.bed

# Somatic paired analysis  
nextflow run main.nf \
    --analysis_type somatic_paired \
    --sample_sheet samples.csv \
    --reference_genome /path/to/GRCh38.fa \
    --target_bed /path/to/targets.bed

# Somatic tumor-only analysis (requires Panel of Normals)
nextflow run main.nf \
    --analysis_type somatic_tumor_only \
    --sample_sheet samples.csv \
    --reference_genome /path/to/GRCh38.fa \
    --target_bed /path/to/targets.bed \
    --pon /path/to/panel_of_normals.vcf.gz
```

---

### Navigation of Web interface with dummy data

**Dashboard**
- View pipeline statistics
- Monitor active jobs
- See variant calling tool status

**New Analysis**
- Select analysis type
- Upload sample sheet
- Configure parameters
- Start pipeline

**Results**
- Browse completed analyses
- Download VCF files
- View HTML reports

**Logs**
- Real-time progress monitoring
- Error tracking
- Performance metrics

**User Manual**
- In-browser documentation
- Quick reference guide

### Running an Analysis

1. Click **"New Analysis"** in sidebar
2. Select analysis type from dropdown
3. Upload or specify sample sheet path
4. Enter reference genome path
5. Enter target BED file path
6. (Tumor-only) Enter Panel of Normals path
7. Click **"Start Pipeline"**
8. Switch to **"Logs"** tab to monitor progress

### Viewing Results

1. Navigate to **"Results"** tab
2. Click **"View Report"** for any completed sample
3. Download files using download buttons
4. Review QC metrics and variant calls

---

## Command Line Usage

### Basic Syntax

```bash
nextflow run main.nf [OPTIONS]
```

### Required Parameters

| Parameter | Description | Example |
|-----------|-------------|---------|
| `--analysis_type` | Type of analysis | `germline`, `somatic_paired`, `somatic_tumor_only` |
| `--sample_sheet` | CSV file with sample info | `samples.csv` |
| `--reference_genome` | Reference FASTA file. `GRCh38.fa.fai`, `GRCh38.dict` and the BWA index (`.amb .ann .bwt .pac .sa`) must sit next to it | `GRCh38.fa` |
| `--target_bed` | Target regions BED file | `targets.bed` |
| `--gnomad_common` | Somatic only: common-variant VCF with INFO/AF (plus `.tbi`), for contamination estimation | `small_exac_common_3.hg38.vcf.gz` |
| `--gnomad_af` | Tumor-only (recommended for paired too): allele-frequency-only gnomAD VCF (plus `.tbi`), Mutect2's `--germline-resource` | `af-only-gnomad.hg38.vcf.gz` |

### Optional Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--outdir` | Output directory | `results` |
| `--pon` | Panel of Normals (required for tumor-only; `.tbi` next to it) | `null` |
| `--known_sites` | Known variants for BQSR (`.tbi` or `.idx` next to it) | `null` |
| `--min_reads` | Raw QC: fail below this many total reads (R1 + R2) | `10000000` |
| `--min_q30` | Raw QC: fail below this % of reads with mean Phred >= 30 | `80` |
| `--fail_on_qc` | Stop the run on a raw-QC failure; set `false` to continue with a warning (e.g. tiny test data) | `true` |
| `--min_coverage` | Depth reported as "Bases >=Nx" in the coverage summary; the report fails a mean depth below it | `50` |
| `--min_target_pct` | Report: % of target bases that must reach `--min_coverage` | `95` |
| `--min_variant_depth` | Min read depth for a variant | `50` |
| `--min_vaf_germline` | Min VAF for germline (heterozygous) | `0.20` |
| `--min_vaf_somatic` | Min tumor VAF, somatic paired | `0.05` |
| `--min_vaf_tumor_only` | Min tumor VAF, tumor-only | `0.10` |
| `--min_alt_reads` | Min alt-supporting reads, somatic | `5` |
| `--vep_assembly` / `--vep_species` | VEP offline cache to use | `GRCh38` / `homo_sapiens` |
| `--vep_cache` | VEP cache directory (VEP 110 cache). Needed with Docker/Singularity; otherwise VEP uses `~/.vep` | `null` |
| `--skip_annotation` | Skip VEP; the variant table is built from the filtered VCF | `false` |
| `--keep_intermediate` | Also publish pre-deduplication BAMs | `false` |
| `--max_cpus` / `--max_memory` / `--max_time` | Upper limit for any single task. Set them to your machine, e.g. `--max_cpus 4 --max_memory 6.GB` on a laptop | `16` / `64.GB` / `48.h` |

---

## Support

For issues, questions, or feature requests:

**Maintained by: Prabir**

---

**Last Updated**: February 2026  
**Version**: 1.0.0
