#!/bin/bash
#SBATCH -J gears_full
#SBATCH -p short
#SBATCH -t 01:00:00
#SBATCH --mem=64G
#SBATCH -c 32
#SBATCH --gres=gpu:a100:1
#SBATCH -o logs/gears_full_%j.log
#SBATCH -e logs/gears_full_%j.err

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

export GEARS_EPOCHS=${GEARS_EPOCHS:-5}

echo ""
echo "=== [1/3] Training GEARS + predicting SP1 KO ==="
python scripts/02_train_predict_sp1.py
RC1=$?
echo "[1/3] exit code: $RC1"
if [ $RC1 -ne 0 ]; then echo "ABORT: training failed"; exit $RC1; fi

echo ""
echo "=== [2/3] Overlap test vs canonical TF targets ==="
python scripts/03_overlap_test_gears.py
RC2=$?
echo "[2/3] exit code: $RC2"

echo ""
echo "=== [3/3] Cross-check vs Plicamycin real DE ==="
python scripts/04_cross_check_plicamycin.py
RC3=$?
echo "[3/3] exit code: $RC3"

echo ""
echo "=== Done ==="
date
echo "Exit codes: train=$RC1 overlap=$RC2 xcheck=$RC3"
