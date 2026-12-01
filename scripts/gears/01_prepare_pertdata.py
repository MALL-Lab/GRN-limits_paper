"""Builds the PertData of Replogle K562 essential, the input of pilot 6.

PROVENANCE. The dataset is not ours: replogle_k562_essential is one of the
datasets distributed by the GEARS library itself, which downloads it from
Harvard Dataverse and preprocesses it. This script builds nothing by hand: it
only calls that download. 02_ and 10_ load the resulting directory with
pd_obj.load(data_path=...).

The script also checks three counts against those of the primary run, as
printed in results/gears_pilot/logs/gears_full_6696189.log and in the five
run_metadata.txt files of the seeded replicates, and stops if they differ. If
GEARS changes the dataset under the same name, the script reports it instead of
letting pilot 6 be retrained silently on different data.

Usage:
    python 01_prepare_pertdata.py

The run time is that of the download (several GB) plus the preprocessing. It is
needed only once: 02_ and 10_ read the directory it builds.
"""
import os
import sys

# Same environment variables and defaults as the rest of the folder.
LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
DATA_DIR = os.environ.get("GEARS_DATA_DIR", os.path.join(LUSTRE, "gears-data"))
DATASET = "replogle_k562_essential"
DATASET_PATH = os.path.join(DATA_DIR, DATASET)

# Counts of the primary run. Sources:
#   results/gears_pilot/logs/gears_full_6696189.log  ->  adata.shape, n pert_names
#   results/gears_pilot/multiseed_metadata/*    ->  n_conditions, in all five
EXPECTED_CELLS = 162246
EXPECTED_GENES = 5000
EXPECTED_PERT_NAMES = 9853
EXPECTED_CONDITIONS = 1088


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    print(f"DATA_DIR: {DATA_DIR}", flush=True)

    from gears import PertData

    pd_obj = PertData(DATA_DIR)
    if os.path.exists(DATASET_PATH):
        print(f"{DATASET_PATH} already exists, loading it without downloading again.", flush=True)
        pd_obj.load(data_path=DATASET_PATH)
    else:
        print(f"Downloading and preprocessing {DATASET}...", flush=True)
        pd_obj.load(data_name=DATASET)

    n_cel, n_gen = pd_obj.adata.shape
    n_pert = len(pd_obj.pert_names)
    n_cond = pd_obj.adata.obs["condition"].nunique()

    print(f"  adata.shape      : {n_cel} x {n_gen}", flush=True)
    print(f"  n pert_names (GO): {n_pert}", flush=True)
    print(f"  n conditions     : {n_cond}", flush=True)

    problemas = []
    if (n_cel, n_gen) != (EXPECTED_CELLS, EXPECTED_GENES):
        problemas.append(
            f"adata.shape {n_cel}x{n_gen}, the primary run had "
            f"{EXPECTED_CELLS}x{EXPECTED_GENES}")
    if n_pert != EXPECTED_PERT_NAMES:
        problemas.append(
            f"pert_names {n_pert}, the primary run had {EXPECTED_PERT_NAMES}")
    if n_cond != EXPECTED_CONDITIONS:
        problemas.append(
            f"conditions {n_cond}, the five replicates had "
            f"{EXPECTED_CONDITIONS}")

    if problemas:
        print("\nERROR: the downloaded dataset is not the one used for the primary run.")
        for p in problemas:
            print(f"  - {p}")
        print("\nStopping. Retraining pilot 6 on a different dataset and comparing")
        print("the result with the primary run would not measure what it is meant to.")
        return 1

    print(f"\nOK, matches the primary run. Ready at {DATASET_PATH}")
    print("Next: 02_train_predict_sp1.py (one run) or")
    print("      10_train_predict_multiseed.py (the five replicates)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
