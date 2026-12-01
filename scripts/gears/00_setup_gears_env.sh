#!/bin/bash
# Setup GEARS conda environment on CESGA. Verifying CUDA needs a GPU node.
# Run interactively (NOT via sbatch): bash 00_setup_gears_env.sh
#
# The pinned versions are in env/requirements-gears.txt, which CANNOT be
# installed as is with pip install -r: torch==2.1.2+cu121 is not on PyPI and
# needs the PyTorch index, which the requirements file does not name. torch is
# therefore installed separately and explicitly below.
set -euo pipefail

module load cesga/system miniconda3
eval "$(conda shell.bash hook)"

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REQ="$REPO_ROOT/env/requirements-gears.txt"
ENV_DIR="${GEARS_ENV:-$STORE2/conda/gears}"

if [ ! -f "$REQ" ]; then
    echo "Cannot find $REQ. Run this script from within the repository tree."
    exit 1
fi

# Python 3.10.20, the version given in the header of the requirements file.
if [ ! -d "$ENV_DIR" ]; then
    conda create -y -p "$ENV_DIR" python=3.10.20
fi
conda activate "$ENV_DIR"

pin() { grep -im1 "^$1==" "$REQ" || { echo "No pin for $1 in $REQ" >&2; exit 1; }; }

pip install --upgrade pip wheel setuptools

# torch and torchvision with CUDA 12.1, from the PyTorch index. The +cu121
# wheels are not on PyPI: without --index-url pip silently installs the CPU
# build and training falls back to CPU, about twenty times slower than the 20
# minutes per replicate in the run_metadata.txt of the five seeded runs.
pip install --index-url https://download.pytorch.org/whl/cu121 \
    torch==2.1.2+cu121 torchvision==0.16.2+cu121

pip install \
    "$(pin torch_geometric)" \
    "$(pin cell-gears)" \
    "$(pin scanpy)" \
    "$(pin anndata)" \
    "$(pin pandas)" \
    "$(pin numpy)" \
    "$(pin scipy)"

python "$REPO_ROOT/scripts/celloracle_scenicplus/check_env_pins.py" \
    "$REQ" cell-gears torch_geometric scanpy anndata pandas numpy scipy

# CUDA is checked by asking torch, not through the pins. On a login node this
# gives False, as expected: verify it on a GPU node.
python - <<'PY'
import torch
print("torch", torch.__version__)
print("CUDA available:", torch.cuda.is_available())
if torch.cuda.is_available():
    print("GPU:", torch.cuda.get_device_name(0))
else:
    print("WARNING: no CUDA here. This is expected on a login node.")
    print("Check on a GPU node before launching the training.")
PY

echo "Environment ready at $ENV_DIR"
echo "Next step: python scripts/gears/01_prepare_pertdata.py"
