#!/bin/bash
#SBATCH --job-name=gt_canonical
#SBATCH --output=logs/gt_canonical_%A_%a.log
#SBATCH --error=logs/gt_canonical_%A_%a.err
#SBATCH --time=01:00:00
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --array=0-1
#
# Single comparator for the SCENIC+ table, with the rank correlation.
#   task 0: Replogle GWPS, pilots 3 and 5 (12_canonical_ground_truth.py). Light, 374 MB h5ad.
#   task 1: Nadig HepG2, pilot 4 (13_nadig_rank_correlation.py). Loads a 5.6 GB h5ad,
#           hence the memory.
#
# The two tasks are independent: if one fails, the other continues.

set -euo pipefail

# HDF5 file locking fails randomly per node on LUSTRE: without this, the same
# script works on some nodes and fails on others with Errno 11.
export HDF5_USE_FILE_LOCKING=FALSE
# genomepy/filelock needs NFS locks that some nodes lack. Local cache.
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/cache"
mkdir -p "$XDG_CACHE_HOME"

module load cesga/2020 miniconda3/22.11.1-1 2>/dev/null || module load miniconda3 2>/dev/null || true
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$STORE2/conda/scenicplus"

SCRIPTS="$STORE2/grn_limits/scripts"

echo "=== task $SLURM_ARRAY_TASK_ID on $(hostname) ==="
echo "start: $(date --iso-8601=seconds)"
python -c "import scanpy, scipy, pandas, numpy; print('scanpy', scanpy.__version__, '| scipy', scipy.__version__, '| pandas', pandas.__version__)"

case "$SLURM_ARRAY_TASK_ID" in
  0) python -u "$SCRIPTS/12_canonical_ground_truth.py" ;;
  1) python -u "$SCRIPTS/13_nadig_rank_correlation.py" ;;
  *) echo "unexpected task id"; exit 1 ;;
esac

echo "end: $(date --iso-8601=seconds)"
