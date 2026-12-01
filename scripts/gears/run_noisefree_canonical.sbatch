#!/bin/bash
# Post hoc sensitivity analyses of pilot 6 (script 15) in the short queue: the
# GEARS prediction without the noise of the 300 sampled control cells, from the
# checkpoint of the primary run, and the trivial reference for Table 5. CPU only.
#
# Usage, on the login node from $STORE2/grn_limits (the logs go to its
# logs/) and with the commit that has been synchronised:
#   GIT_COMMIT=<sha> GIT_DIRTY=0 sbatch scripts/gears/run_noisefree_canonical.sbatch
#
# Memory: GEARS loads cell_graphs.pkl (6.2 GB) when reading the data, hence the
# 64 GB.
#SBATCH -J noisefree_canon
#SBATCH -p short
#SBATCH -t 00:45:00
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -o logs/noisefree_canon_%j.log
#SBATCH -e logs/noisefree_canon_%j.err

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
python -u "$STORE2/grn_limits/scripts/gears/15_noisefree_and_canonical_reference.py" "$@"
RC=$?
echo "exit code: $RC"
date --iso-8601=seconds
exit $RC
