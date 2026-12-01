#!/bin/bash
# Trivial references and specificity of pilot 6 (script 13) in the short queue.
# Reads the Replogle pseudo-bulk, the GEARS training data and the Nadig h5ad
# from STORE2, and also writes to STORE2. No GPU needed.
#
# Usage, on the login node from $STORE2/grn_limits (the logs go to its
# logs/) and with the commit that has been synchronised:
#   GIT_COMMIT=<sha> GIT_DIRTY=0 sbatch scripts/gears/run_trivial_references.sbatch --smoke
#   GIT_COMMIT=<sha> GIT_DIRTY=0 sbatch scripts/gears/run_trivial_references.sbatch
#
# Memory: the Nadig h5ad (5.6 GB) is loaded whole to keep the NTC cells, as in
# 13_nadig_rank_correlation.py, and that is what requires the 64 GB.
#SBATCH -J trivial_refs
#SBATCH -p short
#SBATCH -t 00:45:00
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -o logs/trivial_refs_%j.log
#SBATCH -e logs/trivial_refs_%j.err

# HDF5 file locking fails at random on some nodes on LUSTRE.
export HDF5_USE_FILE_LOCKING=FALSE
export XDG_CACHE_HOME="${TMPDIR:-/tmp}/cache"
mkdir -p "$XDG_CACHE_HOME"

source /etc/profile
module load cesga/system miniconda3/22.11.1-1
source activate "$STORE2/conda/gears"

# Temporary working directory on LUSTRE. Inputs and outputs live in STORE2.
WORK="$LUSTRE/grn_limits/work/$SLURM_JOB_ID"
mkdir -p "$WORK" && cd "$WORK" || exit 1

echo "=== $(hostname) job $SLURM_JOB_ID commit ${GIT_COMMIT:-unknown} dirty ${GIT_DIRTY:-unknown} ==="
date --iso-8601=seconds
python -u "$STORE2/grn_limits/scripts/gears/13_trivial_references_and_specificity.py" "$@"
RC=$?
echo "exit code: $RC"
date --iso-8601=seconds
exit $RC
