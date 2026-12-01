#!/bin/bash
# Setup CellOracle conda environment on CESGA.
# Run interactively (NOT via sbatch): bash 00_setup_env.sh
#
# Package versions are read from env/requirements-celloracle.txt and checked
# after installing, so that the environment is the one pinned for the published
# runs.
#
# The environment lives in $STORE2/conda. $LUSTRE is scratch storage purged
# after inactivity, so nothing permanent goes there.
set -euo pipefail

module load cesga/system miniconda3
eval "$(conda shell.bash hook)"

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REQ="$REPO_ROOT/env/requirements-celloracle.txt"
ENV_DIR="${CELLORACLE_ENV:-$STORE2/conda/celloracle}"

if [ ! -f "$REQ" ]; then
    echo "Cannot find $REQ. Run this script from the repository tree."
    exit 1
fi

# Python 3.10.20, the version stated in the header of the requirements file.
if [ ! -d "$ENV_DIR" ]; then
    conda create -y -p "$ENV_DIR" python=3.10.20
fi
conda activate "$ENV_DIR"

# Exact versions are read from the requirements file rather than written here,
# so that there is a single source for them.
pin() { grep -im1 "^$1==" "$REQ" || { echo "No pin for $1 in $REQ" >&2; exit 1; }; }

pip install --upgrade pip wheel setuptools
pip install \
    "$(pin celloracle)" \
    "$(pin scanpy)" \
    "$(pin anndata)" \
    "$(pin pandas)" \
    "$(pin pyarrow)" \
    "$(pin statsmodels)" \
    "$(pin numpy)" \
    "$(pin scipy)"

# gimmemotifs, for the promoter-based GRN. Installed with conda because it pulls
# binaries (bedtools, genomepy) that pip does not resolve.
conda install -y -c conda-forge -c bioconda gimmemotifs

# Check that the installed versions are the pinned ones and not whatever pip
# resolved on its own.
python "$REPO_ROOT/scripts/celloracle_scenicplus/check_env_pins.py" \
    "$REQ" celloracle scanpy anndata pandas pyarrow statsmodels numpy scipy

echo "Environment ready at $ENV_DIR"
python -c "import celloracle; print('celloracle', celloracle.__version__)"
