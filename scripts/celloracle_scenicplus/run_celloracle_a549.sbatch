#!/bin/bash
#SBATCH -J celloracle_a549
#SBATCH -o logs/celloracle_a549_%j.log
#SBATCH -e logs/celloracle_a549_%j.err
#SBATCH -c 8
#SBATCH --mem=96G
#SBATCH -t 1-12:00:00
#SBATCH -p medium

# CellOracle pipeline for A549 (the A549 run of pilot 1).
# Sequential: 01 -> 02 -> 03 -> drug_annotation -> 05 -> 06 -> 07.
# Total expected wall time ~20h on medium partition (A549, ~20-40K cells).
set -euo pipefail

module load cesga/system miniconda3/22.11.1-1
eval "$(conda shell.bash hook)"
conda activate "$LUSTRE/conda/celloracle"

export OUT_DIR="$LUSTRE/grn_limits"
mkdir -p "$OUT_DIR"

# Isolate genomepy/diskcache per job to avoid sqlite lock contention
# (concurrent jobs sharing the cache on LUSTRE corrupt it: disk I/O error).
export GENOMEPY_HOME="${TMPDIR:-/tmp}/genomepy_${SLURM_JOB_ID}"
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/xdg_cache_${SLURM_JOB_ID}"
mkdir -p "$GENOMEPY_HOME" "$XDG_CACHE_HOME"

SCRIPT_DIR="$HOME/grn_limits/scripts"

# Record environment state for reproducibility (overwrites each run)
pip freeze > "$OUT_DIR/requirements.lock.txt"
echo "Environment frozen to $OUT_DIR/requirements.lock.txt"
echo "CellOracle: $(python -c 'import celloracle; print(celloracle.__version__)')"
echo "SLURM job: $SLURM_JOB_ID, host: $(hostname), started: $(date -Iseconds)"
echo "GENOMEPY_HOME: $GENOMEPY_HOME"

run_step() {
    local name=$1
    local script=$2
    echo ""
    echo "============================================================"
    echo "STEP: $name"
    echo "Started: $(date -Iseconds)"
    echo "============================================================"
    python "$SCRIPT_DIR/$script"
    echo "STEP $name DONE at $(date -Iseconds)"
}

run_step "01_extract_a549"        "01_extract_a549.py"
run_step "02_infer_grn"           "02_infer_grn.py"
run_step "03_validate_perturbation" "03_validate_perturbation.py"
run_step "drug_annotation"        "drug_annotation.py"
run_step "05_gene_overlap"        "05_gene_overlap.py"
run_step "06_specificity"         "06_specificity.py"
run_step "07_verdict"             "07_verdict.py"

echo ""
echo "============================================================"
echo "A549 PIPELINE COMPLETE"
echo "Finished: $(date -Iseconds)"
echo "============================================================"
echo ""
echo "Key artefacts:"
ls -lh "$OUT_DIR/"*.csv "$OUT_DIR/"*.md "$OUT_DIR/"*.h5ad 2>/dev/null || true
