#!/bin/bash
#SBATCH -J celloracle_crossline
#SBATCH -o logs/celloracle_crossline_%A_%a.log
#SBATCH -e logs/celloracle_crossline_%A_%a.err
#SBATCH -c 8
#SBATCH --mem=96G
#SBATCH -t 4-00:00:00
#SBATCH -p long
#SBATCH --qos=long
#SBATCH -a 0-1

# Cross-line runs of pilot 1 (NCI-H460 and SW480): SP1 KO vs Plicamycin in
# two more cell lines. Array of 2 cell lines. A549 runs separately, with
# run_celloracle_a549.sbatch.
# Each array task runs the full 01 -> 07 pipeline for its assigned cell line.
# Expected wall time ~48h, because H460 and SW480 have ~2.5x more cells than A549.
set -euo pipefail

module load cesga/system miniconda3/22.11.1-1
eval "$(conda shell.bash hook)"
conda activate "$LUSTRE/conda/celloracle"

CELL_LINES=(H460 SW480)
export CELL_LINE_NAME="${CELL_LINES[$SLURM_ARRAY_TASK_ID]}"

OUT_DIR="$LUSTRE/grn_limits/r2/$CELL_LINE_NAME"
mkdir -p "$OUT_DIR"

SCRIPT_DIR="$HOME/grn_limits/scripts"

echo "============================================================"
echo "Cross-line task $SLURM_ARRAY_TASK_ID: $CELL_LINE_NAME"
echo "SLURM job: $SLURM_JOB_ID, host: $(hostname), started: $(date -Iseconds)"
echo "OUT_DIR: $OUT_DIR"
echo "CellOracle: $(python -c 'import celloracle; print(celloracle.__version__)')"
echo "============================================================"

pip freeze > "$OUT_DIR/requirements.lock.txt"

run_step() {
    local name=$1
    local script=$2
    echo ""
    echo "------------------------------------------------------------"
    echo "STEP ($CELL_LINE_NAME): $name"
    echo "Started: $(date -Iseconds)"
    echo "------------------------------------------------------------"
    python "$SCRIPT_DIR/$script"
    echo "STEP $name DONE at $(date -Iseconds)"
}

run_step "01_extract"              "01_extract_a549.py"
run_step "02_infer_grn"            "02_infer_grn.py"
run_step "03_validate_perturbation" "03_validate_perturbation.py"
run_step "drug_annotation"         "drug_annotation.py"
run_step "05_gene_overlap"         "05_gene_overlap.py"
run_step "06_specificity"          "06_specificity.py"
run_step "07_verdict"              "07_verdict.py"

echo ""
echo "============================================================"
echo "Cross-line task $SLURM_ARRAY_TASK_ID ($CELL_LINE_NAME) COMPLETE"
echo "Finished: $(date -Iseconds)"
echo "============================================================"
ls -lh "$OUT_DIR/"*.csv "$OUT_DIR/"*.md "$OUT_DIR/"*.h5ad 2>/dev/null || true
