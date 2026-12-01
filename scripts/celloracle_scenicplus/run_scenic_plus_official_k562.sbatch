#!/bin/bash
#SBATCH -J scplus_official_K562
#SBATCH -o logs/scplus_official_%j.log
#SBATCH -e logs/scplus_official_%j.err
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH -p medium
# Official SCENIC+ pipeline for K562 (pilot 5: validation against the Replogle
# K562 SP1 KO in the same cell line).
# K562 is not in Tahoe-100M, so the master h5ad is built from the
# Replogle 2022 K562 gwps non-targeting controls (75k cells).
# ATAC: ENCFF948AFM (ENCODE IDR pooled K562, 4.2 MB, 181k peaks).
# Mem=96G: 01_extract_replogle_k562.py opens the 62 GB Replogle h5ad in backed
# mode and loads only the controls, and step 02 needs margin (PANC-1 peaks at
# 45.8 GB).
set -euo pipefail

module load cesga/system miniconda3/22.11.1-1
eval "$(conda shell.bash hook)"
conda activate "$STORE2/conda/scenicplus"

export CELL_LINE_NAME="K562"
export HDF5_USE_FILE_LOCKING=FALSE
export GENOMEPY_HOME="${TMPDIR:-/tmp}/genomepy_${SLURM_JOB_ID}"
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/xdg_cache_${SLURM_JOB_ID}"
mkdir -p "$GENOMEPY_HOME" "$XDG_CACHE_HOME"

SCRIPT_DIR="$HOME/grn_limits/scripts"
cd "$SCRIPT_DIR"

echo "============================================================"
echo "SCENIC+ OFFICIAL pipeline: K562 (same cell line as Replogle)"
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
    echo "STEP (K562): $name ($(date -Iseconds))"
    echo "------------------------------------------------------------"
    python "$script"
    echo "STEP $name DONE at $(date -Iseconds)"
}

H5AD_MASTER_PATH=$(python -c "import sys; sys.path.insert(0, '.'); from config import H5AD_MASTER; print(H5AD_MASTER)")
SIG_PATH=$(python -c "import sys, os; sys.path.insert(0, '.'); from config import SCENICPLUS_OUT_DIR, TF_TO_PERTURB; print(os.path.join(SCENICPLUS_OUT_DIR, f'{TF_TO_PERTURB.lower()}_ko_signature_scenicplus_official.csv'))")

if [ -f "$H5AD_MASTER_PATH" ]; then
    echo "Master h5ad already exists: $H5AD_MASTER_PATH (skipping step 01)"
else
    echo "Master h5ad missing, building it from the Replogle K562 NT controls..."
    run_step "01_extract_replogle_k562" "01_extract_replogle_k562.py"
fi

if [ -f "$SIG_PATH" ]; then
    echo "Official signature already exists: $SIG_PATH (skipping step 02)"
else
    run_step "02_scenic_plus_official_K562" "02_scenic_plus_official.py"
fi

echo ""
echo "============================================================"
echo "SCENIC+ OFFICIAL K562 DONE at $(date -Iseconds)"
echo "============================================================"
ls -lh "$(dirname "$SIG_PATH")"/*official* 2>/dev/null || true
