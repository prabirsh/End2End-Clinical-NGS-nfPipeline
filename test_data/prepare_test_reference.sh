#!/bin/bash
#
# One-time setup for the bundled test data: builds the BWA index of the test
# reference. The .fai, .dict and the indexed resource VCFs are already in the repo.
# If you reran make_test_data.py, this also bgzips and indexes the new resource VCFs.
#
# Uses bwa/bgzip/tabix from PATH (e.g. `conda activate clinical_NGS_nf`), or else the
# same pinned images the pipeline uses, through Docker.

set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BWA_IMAGE='quay.io/biocontainers/mulled-v2-fe8faa35dbf6dc65a0f7f5d4ea12e31a79f73e40:219b6c272b25e7e642ae3ff0bf0c5c81a5135ab4-0'
HTSLIB_IMAGE='quay.io/biocontainers/bcftools:1.17--haef29d1_0'

# run <image> <command...>: the local tool if there is one, otherwise the container
run() {
    local image=$1; shift
    if command -v "$1" > /dev/null; then
        "$@"
    elif command -v docker > /dev/null; then
        docker run --rm -u "$(id -u):$(id -g)" -v "$DIR:$DIR" -w "$PWD" "$image" "$@"
    else
        echo "ERROR: '$1' not found and Docker is not available." >&2
        echo "Activate the pipeline's conda environment (see install.sh) or install Docker." >&2
        exit 1
    fi
}

cd "$DIR/reference"
if [[ -f test_ref.fa.bwt ]]; then
    echo "BWA index already present"
else
    echo "Building the BWA index of test_ref.fa..."
    run "$BWA_IMAGE" bwa index test_ref.fa
fi

cd "$DIR/resources"
for vcf in *.vcf; do
    [[ -e "$vcf" ]] || continue  # no plain VCFs: the committed .vcf.gz files are used
    echo "Compressing and indexing $vcf..."
    run "$HTSLIB_IMAGE" bgzip -f "$vcf"
    run "$HTSLIB_IMAGE" tabix -f -p vcf "$vcf.gz"
done

echo "Test data ready."
