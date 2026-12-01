"""Train GEARS on Replogle K562 essential and predict SP1 KO signature.

Outputs:
  sp1_ko_signature_gears.csv -- gene-level delta (perturbed - ctrl) with gene_symbol
"""
import os
import sys
import numpy as np
import pandas as pd
import torch
import time

# CESGA paths, overridable through environment variables as in
# scripts/celloracle_scenicplus/config.py, so that the script does not depend on
# a particular installation.
LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
DATA_DIR = os.environ.get("GEARS_DATA_DIR", os.path.join(LUSTRE, "gears-data"))
OUT_DIR = os.environ.get(
    "GEARS_OUT_DIR", os.path.join(LUSTRE, "grn_limits", "gears_pilot"))
os.makedirs(OUT_DIR, exist_ok=True)
DATASET_PATH = os.path.join(DATA_DIR, "replogle_k562_essential")
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"

print(f"[{time.strftime('%H:%M:%S')}] GEARS pilot: Replogle K562 -> SP1 KO signature", flush=True)
print(f"DEVICE: {DEVICE}", flush=True)
print(f"torch: {torch.__version__}", flush=True)
if torch.cuda.is_available():
    print(f"GPU: {torch.cuda.get_device_name(0)}", flush=True)
print(f"DATA_DIR: {DATA_DIR}", flush=True)
print(f"OUT_DIR:  {OUT_DIR}", flush=True)

from gears import PertData, GEARS

# 1. Load PertData (uses preprocessed pyg)
print(f"[{time.strftime('%H:%M:%S')}] Loading PertData...", flush=True)
pd_obj = PertData(DATA_DIR)
pd_obj.load(data_path=DATASET_PATH)
print(f"  adata.shape: {pd_obj.adata.shape}", flush=True)
print(f"  n pert_names: {len(pd_obj.pert_names)}", flush=True)
print(f"  SP1 in pert_names: {'SP1' in pd_obj.pert_names}", flush=True)

# 2. Prepare split and dataloader
print(f"[{time.strftime('%H:%M:%S')}] Preparing split...", flush=True)
# Note: the primary run is seeded ONLY through the split on the next line.
# There is no torch.manual_seed or np.random.seed, so model initialisation
# varies between executions and this script does not reproduce the exact r of
# the primary run (+0.191 with the normalised comparator, +0.368 with the
# unnormalised one). It is left unseeded on purpose: seeding it would suggest
# that the primary run was deterministic, and it was not.
# 10_train_predict_multiseed.py seeds all three generators and produces the five
# replicates (r from +0.157 to +0.255 with the normalised comparator, +0.272 to
# +0.430 with the unnormalised one).
pd_obj.prepare_split(split="simulation", seed=20260422)
pd_obj.get_dataloader(batch_size=32, test_batch_size=128)

# 3. Initialise GEARS and train
print(f"[{time.strftime('%H:%M:%S')}] Initializing GEARS model...", flush=True)
gears_model = GEARS(pd_obj, device=DEVICE)
gears_model.model_initialize(hidden_size=64)

# 4. Train
# Five epochs by default, as in the primary run: run_gears_full.sbatch exports
# GEARS_EPOCHS=5 and results/gears_pilot/logs/gears_full_6696189.log prints
# "Training GEARS for 5 epochs".
N_EPOCHS = int(os.environ.get("GEARS_EPOCHS", 5))
print(f"[{time.strftime('%H:%M:%S')}] Training GEARS for {N_EPOCHS} epochs...", flush=True)
t0 = time.time()
gears_model.train(epochs=N_EPOCHS, lr=1e-3)
dt = time.time() - t0
print(f"[{time.strftime('%H:%M:%S')}] Training done in {dt:.1f}s = {dt/60:.1f} min", flush=True)

# Save model
model_dir = os.path.join(OUT_DIR, "model_checkpoint")
os.makedirs(model_dir, exist_ok=True)
gears_model.save_model(model_dir)
print(f"  Model saved to: {model_dir}", flush=True)

# 5. Predict SP1 KO
print(f"[{time.strftime('%H:%M:%S')}] Predicting SP1 KO transcriptome...", flush=True)
pred_result = gears_model.predict([["SP1"]])
print(f"  predict keys: {list(pred_result.keys())}", flush=True)
sp1_pred = pred_result["SP1"]   # shape: (n_genes,) mean predicted expression
print(f"  sp1_pred shape: {sp1_pred.shape}", flush=True)

# 6. Compute ctrl mean as reference
adata = pd_obj.adata
ctrl_mask = (adata.obs["condition"] == "ctrl").to_numpy()
# adata.X may be sparse. Use mean across control cells for each gene.
import scipy.sparse as sp_sparse
X_ctrl = adata.X[ctrl_mask]
if sp_sparse.issparse(X_ctrl):
    ctrl_mean = np.asarray(X_ctrl.mean(axis=0)).flatten()
else:
    ctrl_mean = np.asarray(X_ctrl).mean(axis=0)

# Check the alignment between gene names and prediction
gene_ensg = list(adata.var_names)
if "gene_name" in adata.var.columns:
    gene_symbol = list(adata.var["gene_name"].astype(str))
else:
    gene_symbol = gene_ensg

# 7. Delta = predicted - ctrl
assert len(sp1_pred) == len(ctrl_mean), (
    f"pred={len(sp1_pred)} vs ctrl={len(ctrl_mean)} misaligned"
)
delta = sp1_pred - ctrl_mean

df = pd.DataFrame({
    "gene_ensg": gene_ensg,
    "gene_symbol": gene_symbol,
    "ctrl_mean": ctrl_mean,
    "sp1_ko_pred": sp1_pred,
    "delta": delta,
    "abs_delta": np.abs(delta),
})
df = df.sort_values("abs_delta", ascending=False).reset_index(drop=True)

# Save
out_csv = os.path.join(OUT_DIR, "sp1_ko_signature_gears.csv")
df.to_csv(out_csv, index=False)
print(f"  Signature saved: {out_csv}", flush=True)

# Summary
print(f"\n=== SUMMARY ===", flush=True)
print(f"N genes: {len(df)}", flush=True)
print(f"Top-20 by |delta|:", flush=True)
print(df.head(20)[["gene_symbol", "ctrl_mean", "sp1_ko_pred", "delta"]].to_string(index=False), flush=True)

# Up/down counts thresholds
thresholds = [0.05, 0.1, 0.2, 0.5]
print(f"\nUp/Down counts at various |delta| thresholds:", flush=True)
for t in thresholds:
    n_up = ((df["delta"] > t)).sum()
    n_dn = ((df["delta"] < -t)).sum()
    print(f"  |delta|>{t}: UP={n_up}, DOWN={n_dn}, TOTAL={n_up+n_dn}", flush=True)

print(f"\n[{time.strftime('%H:%M:%S')}] Pilot complete.", flush=True)
