#!/bin/bash
#SBATCH -J scplus_official_arr
#SBATCH -o logs/scplus_official_%A_%a.log
#SBATCH -e logs/scplus_official_%A_%a.err
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -p medium
#SBATCH -a 0-1
# Official SCENIC+ pipeline for PANC-1 and HepG2/C3A. A549 runs separately, with
# run_scenic_plus_official.sbatch. Cell lines: A549 (lung), PANC-1 (pancreas)
# and HepG2/C3A (liver).
# 64G of memory: PANC-1 peaks at 45.8 GB during the simulation (A549 at 21.5 GB),
# because it has more cells.
# 12 h of wall time, conservative: A549 takes 2 h 25 min end to end, and PANC-1
# and HepG2 are similar.
# The TSS BED and the GENCODE v44 GTF are read from the shared path
# $LUSTRE/scenic-plus/data/ or, failing that, from a per-line copy under
# OUT_DIR/scenic_plus/ (see 02_scenic_plus_official.py).
set -euo pipefail

module load cesga/system miniconda3/22.11.1-1
eval "$(conda shell.bash hook)"
conda activate "$STORE2/conda/scenicplus"

CELL_LINES=(PANC1 HEPG2C3A)
export CELL_LINE_NAME="${CELL_LINES[$SLURM_ARRAY_TASK_ID]}"
export HDF5_USE_FILE_LOCKING=FALSE
export GENOMEPY_HOME="${TMPDIR:-/tmp}/genomepy_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/xdg_cache_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$GENOMEPY_HOME" "$XDG_CACHE_HOME"

SCRIPT_DIR="$HOME/grn_limits/scripts"
cd "$SCRIPT_DIR"

echo "============================================================"
echo "SCENIC+ OFFICIAL pipeline: $CELL_LINE_NAME (array task $SLURM_ARRAY_TASK_ID)"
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
    echo "STEP ($CELL_LINE_NAME): $name ($(date -Iseconds))"
    echo "------------------------------------------------------------"
    python "$script"
    echo "STEP $name DONE at $(date -Iseconds)"
}

H5AD_MASTER_PATH=$(python -c "import sys; sys.path.insert(0, '.'); from config import H5AD_MASTER; print(H5AD_MASTER)")
SIG_PATH=$(python -c "import sys, os; sys.path.insert(0, '.'); from config import SCENICPLUS_OUT_DIR, TF_TO_PERTURB; print(os.path.join(SCENICPLUS_OUT_DIR, f'{TF_TO_PERTURB.lower()}_ko_signature_scenicplus_official.csv'))")

if [ -f "$H5AD_MASTER_PATH" ]; then
    echo "Master h5ad already exists: $H5AD_MASTER_PATH (skipping step 01)"
else
    echo "Master h5ad missing, building it with step 01..."
    run_step "01_extract_${CELL_LINE_NAME}" "01_extract_a549.py"
fi

if [ -f "$SIG_PATH" ]; then
    echo "Official signature already exists: $SIG_PATH (skipping step 02)"
else
    run_step "02_scenic_plus_official_${CELL_LINE_NAME}" "02_scenic_plus_official.py"
fi

echo ""
echo "============================================================"
echo "SCENIC+ OFFICIAL $CELL_LINE_NAME DONE at $(date -Iseconds)"
echo "============================================================"
ls -lh "$(dirname "$SIG_PATH")"/*official* 2>/dev/null || true
