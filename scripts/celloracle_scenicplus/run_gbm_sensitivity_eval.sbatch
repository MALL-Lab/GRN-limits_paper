#!/bin/bash
#SBATCH --job-name=gbm_sens_eval
#SBATCH --output=logs/gbm_sens_eval_%A_%a.log
#SBATCH --error=logs/gbm_sens_eval_%A_%a.err
#SBATCH --time=00:20:00
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=0-1
#
# Evaluation step of the n_estimators sweep (run_gbm_sensitivity.sbatch retrains
# the pilot 5 simulation with 1,000 and 5,000 trees). Each signature is scored
# against the measured Replogle knockout with 12_canonical_ground_truth.py in
# sweep mode: Pearson and Spearman without SP1, the regulon enrichment, and the
# deltas against the published run with 200.
#
# Light: 12_ runs in about 29 s. Each task is submitted once its retraining has
# finished:   sbatch --array=0 ...   and then   --array=1 ...
#
# Outputs go to scenic_plus/gbm_sensitivity/n<N>/ and never overwrite the
# published ones.

set -euo pipefail

export HDF5_USE_FILE_LOCKING=FALSE
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/cache"
mkdir -p "$XDG_CACHE_HOME"

module load cesga/2020 miniconda3/22.11.1-1 2>/dev/null || module load miniconda3 2>/dev/null || true
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$STORE2/conda/scenicplus"

SCRIPTS="$STORE2/grn_limits/scripts"

case "$SLURM_ARRAY_TASK_ID" in
  0) export SCPLUS_N_ESTIMATORS=1000 ;;
  1) export SCPLUS_N_ESTIMATORS=5000 ;;
  *) echo "unexpected task id"; exit 1 ;;
esac

echo "=== gbm_sens_eval n_estimators=$SCPLUS_N_ESTIMATORS on $(hostname) ==="
echo "start: $(date --iso-8601=seconds)"
python -c "import scanpy, scipy, pandas, numpy; print('scanpy', scanpy.__version__, '| scipy', scipy.__version__, '| pandas', pandas.__version__)"

python -u "$SCRIPTS/celloracle_scenicplus/12_canonical_ground_truth.py"

echo "end: $(date --iso-8601=seconds)"
