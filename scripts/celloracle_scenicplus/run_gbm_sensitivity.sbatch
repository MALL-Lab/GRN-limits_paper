#!/bin/bash
#SBATCH --job-name=gbm_sens
#SBATCH --output=logs/gbm_sens_%A_%a.log
#SBATCH --error=logs/gbm_sens_%A_%a.err
#SBATCH -c 16
#SBATCH --mem=96G
#SBATCH -t 4-00:00:00
#SBATCH -p long
#SBATCH --qos=long
#SBATCH --array=0-1
#
# Sensitivity of pilot 5 to the number of estimators of the GBM.
#
# WHY. The pilots behind the negative result use n_estimators=200, 25 times
# fewer than the scenicplus default. The sweep tests whether the negative result
# holds with more estimators or reflects an under-trained model.
#
# WHAT. Reruns pilot 5 (K562, the decisive pilot: scRNA-seq, ATAC-seq and
# validation from the same cell line) with 1,000 and 5,000 estimators. With the
# published run at 200, the sweep covers 200 -> 1,000 -> 5,000.
#
# COST. The published run trained 2,477 regressors with 200 estimators in
# 6,883 s. Scaling linearly: ~9.5 h with 1,000 and ~48 h with 5,000. Hence the
# long partition with explicit qos and 4 days, which is what keeps the CESGA
# job submit plugin from reassigning the job to medium.
#
# OUTPUTS. With SCPLUS_N_ESTIMATORS different from 200 the script writes to
# scenic_plus/gbm_sensitivity/n<N>/, never over the published outputs.

set -euo pipefail

# HDF5 file locking fails randomly per node on LUSTRE.
export HDF5_USE_FILE_LOCKING=FALSE
export GENOMEPY_HOME="${TMPDIR:-/tmp}/genomepy_${SLURM_JOB_ID}"
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/xdg_cache_${SLURM_JOB_ID}"
mkdir -p "$GENOMEPY_HOME" "$XDG_CACHE_HOME"

module load cesga/2020 miniconda3/22.11.1-1 2>/dev/null || module load miniconda3 2>/dev/null || true
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$STORE2/conda/scenicplus"

SCRIPTS="$STORE2/grn_limits/scripts"

case "$SLURM_ARRAY_TASK_ID" in
  0) export SCPLUS_N_ESTIMATORS=1000 ;;
  1) export SCPLUS_N_ESTIMATORS=5000 ;;
  *) echo "unexpected task id"; exit 1 ;;
esac

export CELL_LINE_NAME="K562"

echo "=== gbm_sens n_estimators=$SCPLUS_N_ESTIMATORS on $(hostname) ==="
echo "start: $(date --iso-8601=seconds)"
python -c "import scenicplus, scanpy, sklearn; print('scenicplus', scenicplus.__version__, '| scanpy', scanpy.__version__, '| sklearn', sklearn.__version__)"

python -u "$SCRIPTS/celloracle_scenicplus/02_scenic_plus_official.py"

echo "end: $(date --iso-8601=seconds)"
