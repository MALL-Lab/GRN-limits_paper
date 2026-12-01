#!/bin/bash
#SBATCH --job-name=nadig_enrich
#SBATCH --output=logs/nadig_enrich_%j.log
#SBATCH --error=logs/nadig_enrich_%j.err
#SBATCH --time=01:00:00
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#
# SP1 regulon enrichment of pilot 4 against Nadig HepG2
# (14_nadig_regulon_enrichment.py).
#
# Loads the 5.6 GB Nadig h5ad, hence the 96G. Same profile as task 1 of
# run_canonical_ground_truth.sbatch, which fits comfortably in short.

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

echo "=== nadig_enrich on $(hostname) ==="
echo "start: $(date --iso-8601=seconds)"
python -c "import scanpy, scipy, pandas, numpy; print('scanpy', scanpy.__version__, '| scipy', scipy.__version__, '| pandas', pandas.__version__)"

python -u "$SCRIPTS/14_nadig_regulon_enrichment.py"

echo "end: $(date --iso-8601=seconds)"
