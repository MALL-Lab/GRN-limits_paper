#!/bin/bash
# GEARS multi-seed: 5 independent replicates of training and SP1 KO
# prediction, to measure whether the result of pilot 6 depends on the seed.
#
# Each array task uses its SLURM_ARRAY_TASK_ID as the seed, applied to the
# split, to the model initialisation and to numpy and torch. For reference, the
# primary run (split seed 20260422) trained in 39.8 min on an A100, as printed
# in results/gears_pilot/logs/gears_full_6696189.log, so 1 h 30 min per task
# leaves ample margin.
#
# Usage:
#   sbatch run_gears_multiseed.sbatch
#   sbatch --array=1-3 run_gears_multiseed.sbatch     # subset
#
# Sizing: -c 32 is NOT optional. The CESGA job submit plugin requires exactly
# (nodes * gpus_per_node * 32) CPUs when an A100 is requested, and rejects the
# submission with "CPU count specification invalid" if fewer are requested.
#SBATCH -J gears_mseed
#SBATCH -p short
#SBATCH -t 01:30:00
#SBATCH --mem=64G
#SBATCH -c 32
#SBATCH --gres=gpu:a100:1
#SBATCH --array=1-5
#SBATCH -o logs/gears_mseed_%A_%a.log
#SBATCH -e logs/gears_mseed_%A_%a.err

export HDF5_USE_FILE_LOCKING=FALSE
export XDG_CACHE_HOME=$TMPDIR/cache
mkdir -p $XDG_CACHE_HOME

source /etc/profile
module load cesga/system miniconda3/22.11.1-1
source activate "$STORE2/conda/gears"

cd "$HOME/gears"
mkdir -p logs

echo "=== Node info ==="
hostname
nvidia-smi 2>&1 | head -15
date

export GEARS_SEED=${SLURM_ARRAY_TASK_ID}
export GEARS_EPOCHS=${GEARS_EPOCHS:-5}

echo ""
echo "=== Training GEARS, seed=$GEARS_SEED, epochs=$GEARS_EPOCHS ==="
python scripts/10_train_predict_multiseed.py
RC=$?
echo "exit code: $RC"

echo ""
echo "=== Done ==="
date
exit $RC
