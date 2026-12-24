#!/bin/bash
#
# Clinical NGS Pipeline - Installation Script
# Maintained by: Prabir
#
# Conda-first, reproducible installation

set -e

ENV_NAME="clinical_NGS_nf"
INSTALL_USER="${SUDO_USER:-$USER}"
USER_HOME=$(getent passwd "${INSTALL_USER}" | cut -d: -f6)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "╔════════════════════════════════════════════════════════╗"
echo "║                                                        ║"
echo "║      Clinical NGS Pipeline - Installation              ║"
echo "║               Maintained by: Prabir                    ║"
echo "║                                                        ║"
echo "╚════════════════════════════════════════════════════════╝"
echo ""

############################################
# Root check (system packages only)
############################################
if [[ $EUID -ne 0 ]]; then
   echo "❌ Run this script with sudo:"
   echo "   sudo ./install.sh"
   exit 1
fi

############################################
# System dependencies
############################################
# Nextflow needs Java 17 or later (Java 11 is no longer supported)
echo "📦 Installing system dependencies..."
apt-get update
apt-get install -y \
    openjdk-17-jre-headless \
    curl \
    wget \
    git \
    unzip \
    python3 \
    python3-venv

############################################
# Nextflow
############################################
echo ""
echo "🔧 Installing Nextflow..."
if ! command -v nextflow &> /dev/null; then
    curl -s https://get.nextflow.io | bash
    mv nextflow /usr/local/bin/
    chmod +x /usr/local/bin/nextflow
    echo "✅ Nextflow installed"
else
    echo "✅ Nextflow already installed"
fi

############################################
# Conda validation (USER scope)
############################################
echo ""
echo "🐍 Checking Conda for user: ${INSTALL_USER}"

CONDA_BIN=""
for dir in miniconda3 miniforge3 mambaforge anaconda3; do
    if [[ -x "${USER_HOME}/${dir}/condabin/conda" ]]; then
        CONDA_BIN="${USER_HOME}/${dir}/condabin/conda"
        break
    fi
done

if [[ -z "${CONDA_BIN}" ]]; then
    echo "❌ Conda not found under ${USER_HOME} (looked for miniconda3, miniforge3, mambaforge, anaconda3)."
    echo "Install Miniforge or Miniconda for ${INSTALL_USER}, then rerun."
    exit 1
fi
echo "✅ Using ${CONDA_BIN}"

############################################
# Conda environment with every pipeline tool (NON-ROOT)
############################################
# environment.yml holds BWA, samtools, GATK, FastQC, bcftools, VEP, bedtools and the
# Python packages.
#
# The package list is read out of it and installed with `conda create --override-channels`
# rather than `conda env create -f`: a stock Miniconda config lists Anaconda's 'defaults'
# channels, and conda then stops on their terms-of-service prompt even though
# environment.yml does not use them. `conda env create` has no --override-channels.
echo ""
echo "📦 Creating Conda environment '${ENV_NAME}' from environment.yml (this takes a while)..."

SPEC_FILE=$(mktemp)
chmod 644 "${SPEC_FILE}"
awk '/^dependencies:/ { deps = 1; next }
     deps && /^[[:space:]]*-[[:space:]]/ {
         sub(/\r$/, ""); sub(/^[[:space:]]*-[[:space:]]*/, ""); sub(/[[:space:]]*#.*/, "")
         if ($0 != "") print
     }' "${SCRIPT_DIR}/environment.yml" > "${SPEC_FILE}"

sudo -u "${INSTALL_USER}" bash << EOF
set -e
source "\$(${CONDA_BIN} info --base)/etc/profile.d/conda.sh"
CHANNELS="--override-channels -c conda-forge -c bioconda"

if conda env list | awk '{print \$1}' | grep -qx "${ENV_NAME}"; then
    echo "⚠️  Environment '${ENV_NAME}' exists; installing/updating the listed packages"
    conda install -y -n "${ENV_NAME}" \${CHANNELS} --file "${SPEC_FILE}"
else
    conda create -y -n "${ENV_NAME}" \${CHANNELS} --file "${SPEC_FILE}"
fi
echo "✅ Conda environment '${ENV_NAME}' ready"
EOF
rm -f "${SPEC_FILE}"

############################################
# Docker
############################################
# No image is pulled here: each process has its own pinned image (nextflow.config),
# and Nextflow pulls them on first use.
echo ""
echo "🐳 Checking Docker..."
if command -v docker &> /dev/null; then
    echo "✅ Docker is installed (Nextflow pulls the pinned images on first run)"
else
    echo "⚠️  Docker not installed. Use -profile conda, or install it:"
    echo "   https://docs.docker.com/get-docker/"
fi

# No directories are created: Nextflow makes work/ and results/ itself. Creating them
# here would make them root-owned (this script runs under sudo) and unwritable later.

############################################
# Done
############################################
echo ""
echo "✅ Installation completed successfully!"
echo ""
echo "════════════════════════════════════════════════════════"
echo "Next Steps:"
echo "════════════════════════════════════════════════════════"
echo ""
echo "1. Activate environment:"
echo "   conda activate ${ENV_NAME}"
echo ""
echo "2. Check Nextflow:"
echo "   nextflow -version"
echo ""
echo "3. Run the bundled test data (see 'Test Run' in README.md)."
echo "   With the environment active the tools are on PATH, so no -profile is needed:"
echo "   bash test_data/prepare_test_reference.sh"
echo "   nextflow run main.nf \\"
echo "       --analysis_type germline \\"
echo "       --sample_sheet test_data/samples.csv \\"
echo "       --reference_genome test_data/reference/test_ref.fa \\"
echo "       --target_bed test_data/target_regions.bed \\"
echo "       --known_sites test_data/resources/known_sites.vcf.gz \\"
echo "       --min_reads 1000 --skip_annotation \\"
echo "       --max_cpus 4 --max_memory 6.GB"
echo ""
echo "4. Start web API:"
echo "   cd web && python api_server.py"
echo ""
echo "════════════════════════════════════════════════════════"
echo "Maintained by: Prabir"
echo "════════════════════════════════════════════════════════"
