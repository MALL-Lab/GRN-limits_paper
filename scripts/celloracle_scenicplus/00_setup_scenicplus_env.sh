#!/bin/bash
# Setup SCENIC+ conda environment on CESGA ($STORE2).
# Run interactively (NOT via sbatch): bash 00_setup_scenicplus_env.sh
# Independent of celloracle env (incompatible deps).
#
# Installation constraints:
# - pycisTopic, pycistarget, scenicplus are NOT on PyPI, must install from GitHub.
# - SCENIC+ pyproject requires Python <=3.11.8, conda picks 3.11.15 by default
#   if you ask for python=3.11. Pin exactly to 3.11.8.
# - Installing scenicplus alone does not pull pycisTopic transitively. Each repo
#   must be cloned and installed separately, in dependency order.
set -uo pipefail

module load cesga/system miniconda3
eval "$(conda shell.bash hook)"

# Environment and library sources live in $STORE2, the permanent storage.
ENV_DIR="$STORE2/conda/scenicplus"
SRC_DIR="$STORE2/scenicplus_src"

# Pins are read from the versioned requirements file, the single source of truth.
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REQ="$REPO_ROOT/env/requirements-scenicplus.txt"
if [ ! -f "$REQ" ]; then
    echo "Cannot find $REQ. Run this script from the repository tree."
    exit 1
fi

# Create env with Python pinned to 3.11.8 (constraint of scenicplus pyproject)
if [ ! -d "$ENV_DIR" ]; then
    conda create -y -p "$ENV_DIR" python=3.11.8
fi
conda activate "$ENV_DIR"
PY_VERSION=$(python -c "import sys; print('{}.{}.{}'.format(*sys.version_info[:3]))")
if [ "$PY_VERSION" != "3.11.8" ]; then
    echo "Wrong Python: $PY_VERSION (need 3.11.8). Recreating env."
    rm -rf "$ENV_DIR"
    conda create -y -p "$ENV_DIR" python=3.11.8
    conda activate "$ENV_DIR"
fi

# Build deps
pip install --upgrade pip wheel setuptools cython numpy

# Clone the three SCENIC+ repos in dependency order.
#
# Each repository is checked out at the exact SHA pinned in
# env/requirements-scenicplus.txt, read from there so that there is a single
# source. These three libraries are not on PyPI, have no releases and their main
# branch moves, so installing the current HEAD would not rebuild this
# environment.
mkdir -p "$SRC_DIR"
cd "$SRC_DIR"

sha_of() {
    # Extract the SHA from the line "-e git+https://.../<repo>.git@<sha>#egg=..."
    grep -io "github.com/aertslab/$1.git@[0-9a-f]\{40\}" "$REQ" \
        | head -1 | cut -d@ -f2
}

for repo in pycisTopic pycistarget scenicplus; do
    SHA="$(sha_of "$repo")"
    if [ -z "$SHA" ]; then
        echo "Cannot find the SHA of $repo in $REQ. Aborting: installing the current"
        echo "HEAD would not rebuild this environment."
        exit 1
    fi
    if [ ! -d "$SRC_DIR/$repo" ]; then
        git clone "https://github.com/aertslab/$repo.git"
    fi
    (cd "$SRC_DIR/$repo" && git fetch --all --quiet && git checkout --quiet "$SHA")
    echo "$repo at $SHA"
done

# Install each in order. pycistarget depends on pycisTopic, and scenicplus on both.
pip install ./pycisTopic
pip install ./pycistarget
# pybedtools 0.9.1 needs --no-build-isolation because its setup.py expects
# setuptools in the build env which pip's isolated build env does not provide.
pip install --no-build-isolation pybedtools==0.9.1
pip install ./scenicplus

# Pipeline support packages, at the versions of the requirements file.
pin() { grep -im1 "^$1==" "$REQ" || { echo "No pin for $1 in $REQ" >&2; exit 1; }; }
pip install \
    "$(pin scanpy)" "$(pin anndata)" "$(pin mudata)" \
    "$(pin pyarrow)" "$(pin polars)" "$(pin statsmodels)"

# Check that the environment built is the pinned one.
python "$REPO_ROOT/scripts/celloracle_scenicplus/check_env_pins.py" \
    "$REQ" scanpy anndata mudata pyarrow polars statsmodels

echo "Environment ready at $ENV_DIR"
echo "Sources at $SRC_DIR"
echo "Test imports:"
python -c "
import pycisTopic, pycistarget, scenicplus, scanpy, mudata
print('pycisTopic', pycisTopic.__version__)
print('pycistarget', pycistarget.__version__)
print('scenicplus', scenicplus.__version__)
print('scanpy', scanpy.__version__)
print('mudata', mudata.__version__)
print('SCENIC+ environment ready')
"
