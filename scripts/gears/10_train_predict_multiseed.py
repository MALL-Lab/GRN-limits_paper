"""Trains GEARS with a given seed and predicts the SP1 KO signature.

Multi-seed version of 02_train_predict_sp1.py. Everything is identical except
that the seed is read from the environment variable GEARS_SEED and applied to
the split, to the model initialisation and to the numpy and torch generators.
The output goes to one subdirectory per seed so that replicates do not
overwrite each other.

Rationale: perturbation-prediction models can be sensitive to initialisation,
so the dependence of the result on the seed is measured here rather than
assumed.

Usage:
    GEARS_SEED=1 GEARS_EPOCHS=5 python 10_train_predict_multiseed.py
"""
import os
import random
import time

import numpy as np
import pandas as pd
import torch

# CESGA paths, overridable through environment variables as in
# scripts/celloracle_scenicplus/config.py, so that the script does not depend on
# a particular installation.
LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
DATA_DIR = os.environ.get("GEARS_DATA_DIR", os.path.join(LUSTRE, "gears-data"))
OUT_BASE = os.environ.get(
    "GEARS_MULTISEED_DIR", os.path.join(LUSTRE, "grn_limits", "gears_multiseed"))
DATASET_PATH = os.path.join(DATA_DIR, "replogle_k562_essential")
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"

SEED = int(os.environ["GEARS_SEED"])
N_EPOCHS = int(os.environ.get("GEARS_EPOCHS", 5))
OUT_DIR = os.path.join(OUT_BASE, f"seed_{SEED}")
os.makedirs(OUT_DIR, exist_ok=True)

# Seed in all three generators, not only in the split.
random.seed(SEED)
np.random.seed(SEED)
torch.manual_seed(SEED)
if torch.cuda.is_available():
    torch.cuda.manual_seed_all(SEED)

print(f"[{time.strftime('%H:%M:%S')}] GEARS multi-seed, SEED={SEED}", flush=True)
print(f"DEVICE: {DEVICE}  torch: {torch.__version__}", flush=True)
if torch.cuda.is_available():
    print(f"GPU: {torch.cuda.get_device_name(0)}", flush=True)
print(f"OUT_DIR: {OUT_DIR}", flush=True)

from gears import PertData, GEARS

print(f"[{time.strftime('%H:%M:%S')}] Loading PertData...", flush=True)
pd_obj = PertData(DATA_DIR)
pd_obj.load(data_path=DATASET_PATH)
print(f"  adata.shape: {pd_obj.adata.shape}", flush=True)
print(f"  n pert_names: {len(pd_obj.pert_names)}", flush=True)

# Premise of the experiment: SP1 never enters training.
#
# Note which variable is checked. pert_names is NOT the list of perturbations in
# the dataset. It is the universe of perturbable genes that GEARS knows from the
# GO graph (9853 entries), and SP1 IS in it, as it must be for GEARS to predict
# it. The perturbations actually present in training are the categories of
# adata.obs["condition"], and none of them is SP1. 02_train_predict_sp1.py
# prints "SP1 in pert_names: True", which is correct and consistent with a
# zero-shot prediction.
sp1_in_universe = "SP1" in list(pd_obj.pert_names)
conditions = set(pd_obj.adata.obs["condition"].astype(str).unique())
sp1_in_train = any(c.split("+")[0] == "SP1" or c.split("+")[-1] == "SP1" for c in conditions)
print(f"  SP1 in pert_names (GO universe, expected True): {sp1_in_universe}", flush=True)
print(f"  n conditions in the dataset: {len(conditions)}", flush=True)
print(f"  SP1 among the training conditions (expected False): {sp1_in_train}", flush=True)
assert not sp1_in_train, "SP1 is among the training conditions, so the prediction would not be zero-shot"

print(f"[{time.strftime('%H:%M:%S')}] Preparing split (seed={SEED})...", flush=True)
pd_obj.prepare_split(split="simulation", seed=SEED)
pd_obj.get_dataloader(batch_size=32, test_batch_size=128)

print(f"[{time.strftime('%H:%M:%S')}] Initializing GEARS...", flush=True)
gears_model = GEARS(pd_obj, device=DEVICE)
gears_model.model_initialize(hidden_size=64)

print(f"[{time.strftime('%H:%M:%S')}] Training {N_EPOCHS} epochs...", flush=True)
t0 = time.time()
gears_model.train(epochs=N_EPOCHS, lr=1e-3)
dt = time.time() - t0
print(f"[{time.strftime('%H:%M:%S')}] Training done in {dt/60:.1f} min", flush=True)

print(f"[{time.strftime('%H:%M:%S')}] Predicting SP1 KO...", flush=True)
sp1_pred = gears_model.predict([["SP1"]])["SP1"]

adata = pd_obj.adata
ctrl_mask = (adata.obs["condition"] == "ctrl").to_numpy()
import scipy.sparse as sp_sparse

X_ctrl = adata.X[ctrl_mask]
ctrl_mean = (
    np.asarray(X_ctrl.mean(axis=0)).flatten()
    if sp_sparse.issparse(X_ctrl)
    else np.asarray(X_ctrl).mean(axis=0)
)

gene_ensg = list(adata.var_names)
gene_symbol = (
    list(adata.var["gene_name"].astype(str))
    if "gene_name" in adata.var.columns
    else gene_ensg
)

assert len(sp1_pred) == len(ctrl_mean), f"pred={len(sp1_pred)} vs ctrl={len(ctrl_mean)}"
delta = sp1_pred - ctrl_mean

df = pd.DataFrame(
    {
        "gene_ensg": gene_ensg,
        "gene_symbol": gene_symbol,
        "ctrl_mean": ctrl_mean,
        "sp1_ko_pred": sp1_pred,
        "delta": delta,
        "abs_delta": np.abs(delta),
    }
).sort_values("abs_delta", ascending=False).reset_index(drop=True)

out_csv = os.path.join(OUT_DIR, "sp1_ko_signature_gears.csv")
df.to_csv(out_csv, index=False)
print(f"  Signature saved: {out_csv}", flush=True)

with open(os.path.join(OUT_DIR, "run_metadata.txt"), "w") as fh:
    fh.write(f"seed={SEED}\nepochs={N_EPOCHS}\ntrain_minutes={dt/60:.2f}\n")
    fh.write(f"torch={torch.__version__}\ndevice={DEVICE}\n")
    fh.write(f"n_pert_names_GO={len(pd_obj.pert_names)}\n")
    fh.write(f"n_conditions={len(conditions)}\nsp1_in_train={sp1_in_train}\n")

print(f"\nTop-10 by |delta|:", flush=True)
print(df.head(10)[["gene_symbol", "delta"]].to_string(index=False), flush=True)
print(f"\n[{time.strftime('%H:%M:%S')}] Seed {SEED} complete.", flush=True)
