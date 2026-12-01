#!/bin/bash
#SBATCH -J scplus_official_A549
#SBATCH -o logs/scplus_official_%j.log
#SBATCH -e logs/scplus_official_%j.err
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH -p medium
# Official SCENIC+ pipeline for A549:
#   - step 01 (extract master h5ad) only if it does not exist (passes 1 and 2 over Tahoe, ~1-2 h)
#   - official step 02 (pycistarget + arboreto GBM + simulate_perturbation)
# 12 h of wall time because the per-gene GBM training of step 7 of 02 is expensive.
set -euo pipefail

module load cesga/system miniconda3/22.11.1-1
eval "$(conda shell.bash hook)"
conda activate "$STORE2/conda/scenicplus"

export CELL_LINE_NAME="A549"
export HDF5_USE_FILE_LOCKING=FALSE
export GENOMEPY_HOME="${TMPDIR:-/tmp}/genomepy_${SLURM_JOB_ID}"
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/xdg_cache_${SLURM_JOB_ID}"
mkdir -p "$GENOMEPY_HOME" "$XDG_CACHE_HOME"

SCRIPT_DIR="$HOME/grn_limits/scripts"
cd "$SCRIPT_DIR"

echo "============================================================"
echo "SCENIC+ OFFICIAL pipeline: $CELL_LINE_NAME"
echo "SLURM job: $SLURM_JOB_ID, host: $(hostname), started: $(date -Iseconds)"
echo "Python: $(which python)"
echo "scenicplus: $(python -c 'import scenicplus; print(scenicplus.__version__)' 2>&1 | tail -1)"
echo "n_cpu: $SLURM_CPUS_PER_TASK, mem: $SLURM_MEM_PER_NODE MB"
echo "============================================================"

run_step() {
    local name=$1
    local script=$2
    echo ""
    echo "------------------------------------------------------------"
    echo "STEP: $name ($(date -Iseconds))"
    echo "------------------------------------------------------------"
    python "$script"
    echo "STEP $name DONE at $(date -Iseconds)"
}

H5AD_MASTER_PATH=$(python -c "import sys; sys.path.insert(0, '.'); from config import H5AD_MASTER; print(H5AD_MASTER)")
if [ -f "$H5AD_MASTER_PATH" ]; then
    echo "Master h5ad already exists: $H5AD_MASTER_PATH (skipping step 01)"
else
    echo "Master h5ad missing, building it with step 01..."
    run_step "01_extract_a549" "01_extract_a549.py"
fi

run_step "02_scenic_plus_official" "02_scenic_plus_official.py"
# Steps 03-07 are not run here: the official pipeline is self-contained up to
# its step 8 (overlap test), and 03-07 read the CellOracle outputs or
# SIGNATURE_FILE, not the official signature. The official signatures are
# analysed by 09 to 14.

echo ""
echo "============================================================"
echo "SCENIC+ OFFICIAL A549 DONE at $(date -Iseconds)"
echo "============================================================"
OUT_DIR="$LUSTRE/grn_limits/scenic_plus"
ls -lh $OUT_DIR/*official* 2>/dev/null || true
