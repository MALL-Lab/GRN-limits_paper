"""
03_validate_perturbation.py: compare CellOracle SP1 KO simulation vs real
Tahoe drug perturbations using robust statistics.

Pipeline:
  1. Load oracle result (from step 02), extract delta_X signature.
  2. Load master h5ad (from step 01), compute per-drug delta vs DMSO.
  3. For each drug with n>=MIN_N_CELLS_PER_DRUG, permutation-corr against
     the CellOracle signature (Pearson + Spearman), SEED fixed, N>=1000.
  4. Apply BH global FDR across all drug tests.
  5. Report Plicamycin specifically, and build non-SP1 drug pool ranking.

Outputs:
  - sp1_ko_signature.csv  (gene-level delta from CellOracle)
  - sp1_ko_vs_real_drugs.csv (one row per drug: r, perm_p, q)
  - sp1_ko_vs_plicamycin.csv (one row, primary comparator)

Usage: python 03_validate_perturbation.py
"""
import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc
import celloracle as co

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    OUT_DIR, H5AD_MASTER, ORACLE_FILE, SIGNATURE_FILE, DRUGS_VS_KO_FILE,
    PLICAMYCIN_COMPARISON_FILE, TF_TO_PERTURB, MIN_N_CELLS_PER_DRUG,
    N_PERMUTATIONS, FDR_ALPHA, SEED, log_config,
)
from utils.stats import assert_scale, permutation_corr, apply_global_fdr

log_config()

# ── Load CellOracle result ─────────────────────────────────────────────
print(f"\nLoading oracle object from {ORACLE_FILE}...")
oracle = co.load_hdf5(ORACLE_FILE)
print(f"  Oracle adata: {oracle.adata.shape}")
print(f"  Layers available: {list(oracle.adata.layers.keys())}")

if "delta_X" not in oracle.adata.layers:
    raise RuntimeError("oracle.adata.layers['delta_X'] missing. "
                       "Did step 02 run simulate_shift successfully?")

delta_X = oracle.adata.layers["delta_X"]
mean_delta = np.asarray(delta_X.mean(axis=0)).flatten()
co_genes = oracle.adata.var_names.tolist()

signature = pd.DataFrame({"gene": co_genes, "delta_mean": mean_delta})
signature = signature.sort_values("delta_mean").reset_index(drop=True)

n_up = int((signature["delta_mean"] > 0.01).sum())
n_down = int((signature["delta_mean"] < -0.01).sum())
print(f"\nSP1 KO signature: {len(signature)} genes")
print(f"  up   (delta > +0.01): {n_up}")
print(f"  down (delta < -0.01): {n_down}")
print(f"  top 5 down: {signature.head(5)[['gene', 'delta_mean']].to_string(index=False)}")
print(f"  top 5 up:   {signature.tail(5)[['gene', 'delta_mean']].to_string(index=False)}")

signature.to_csv(SIGNATURE_FILE, index=False)
print(f"\nSignature saved to {SIGNATURE_FILE}")

if n_up == 0:
    print("\nWARNING: signature is monotonically non-positive (0 upregulated genes). "
          "This is a known limitation of promoter-only base GRN. Document in verdict.",
          flush=True)

# ── Load master h5ad ───────────────────────────────────────────────────
print(f"\nLoading master h5ad from {H5AD_MASTER}...")
adata = sc.read_h5ad(H5AD_MASTER)
print(f"  Shape: {adata.shape}")
print(f"  Layers: {list(adata.layers.keys())}")

# Confirm same scale as CellOracle input
assert_scale(
    adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X,
    expected="log1p_norm", label="master.X"
)

dmso_mask = adata.obs["is_control"].values
plic_mask = adata.obs["is_plicamycin"].values
print(f"  DMSO cells: {dmso_mask.sum()}")
print(f"  Plicamycin cells: {plic_mask.sum()}")

if dmso_mask.sum() == 0:
    raise RuntimeError("No DMSO control cells in master h5ad")

# DMSO mean (baseline)
dmso_mean = np.asarray(adata.X[dmso_mask].mean(axis=0)).flatten()

# ── Align CellOracle signature to master gene space ────────────────────
tahoe_genes = adata.var_names.tolist()
tahoe_gene_idx = {g: i for i, g in enumerate(tahoe_genes)}
co_gene_idx = {g: i for i, g in enumerate(co_genes)}
shared_genes = sorted(set(co_genes) & set(tahoe_genes))
print(f"\nGenes shared (CellOracle x master h5ad): {len(shared_genes)}")

co_idx = [co_gene_idx[g] for g in shared_genes]
tahoe_idx = [tahoe_gene_idx[g] for g in shared_genes]
co_signature_aligned = mean_delta[co_idx]

# ── Per-drug delta signatures ──────────────────────────────────────────
print(f"\nComputing per-drug deltas (n >= {MIN_N_CELLS_PER_DRUG})...")
drugs = adata.obs["drug"].value_counts()
drugs_eligible = drugs[drugs >= MIN_N_CELLS_PER_DRUG].index.tolist()
# Exclude DMSO from the "drug" set (it is the baseline)
drugs_eligible = [d for d in drugs_eligible if "DMSO" not in str(d).upper()]
print(f"  Eligible drugs (non-DMSO, n >= {MIN_N_CELLS_PER_DRUG}): {len(drugs_eligible)}")

low_power = drugs[(drugs < MIN_N_CELLS_PER_DRUG)].reset_index()
low_power.columns = ["drug", "n_cells"]
low_power.to_csv(os.path.join(OUT_DIR, "low_power_drugs.csv"), index=False)
print(f"  Excluded low-power drugs reported in low_power_drugs.csv: {len(low_power)}")

# ── Permutation-corr per drug ──────────────────────────────────────────
print(f"\nRunning permutation tests (N={N_PERMUTATIONS}, seed={SEED})...")
results = []
for i, drug in enumerate(drugs_eligible):
    cell_mask = (adata.obs["drug"].values == drug)
    n_cells = int(cell_mask.sum())
    drug_mean = np.asarray(adata.X[cell_mask].mean(axis=0)).flatten()
    real_delta_full = drug_mean - dmso_mean
    real_delta = real_delta_full[tahoe_idx]

    res_pearson = permutation_corr(co_signature_aligned, real_delta,
                                   n=N_PERMUTATIONS, seed=SEED,
                                   method="pearson")
    res_spearman = permutation_corr(co_signature_aligned, real_delta,
                                    n=N_PERMUTATIONS, seed=SEED,
                                    method="spearman")
    results.append({
        "drug": drug,
        "n_cells": n_cells,
        "pearson": res_pearson["r"],
        "pearson_p_emp": res_pearson["p_emp"],
        "spearman": res_spearman["r"],
        "spearman_p_emp": res_spearman["p_emp"],
    })
    if (i + 1) % 20 == 0:
        print(f"  {i+1}/{len(drugs_eligible)} drugs processed", flush=True)

results_df = pd.DataFrame(results)

# ── Global FDR over permutation p-values ───────────────────────────────
print(f"\nApplying BH global FDR (alpha={FDR_ALPHA})...")
q_pearson, rej_p = apply_global_fdr(results_df["pearson_p_emp"].values,
                                    alpha=FDR_ALPHA)
q_spearman, rej_s = apply_global_fdr(results_df["spearman_p_emp"].values,
                                     alpha=FDR_ALPHA)
results_df["pearson_q"] = q_pearson
results_df["pearson_reject"] = rej_p
results_df["spearman_q"] = q_spearman
results_df["spearman_reject"] = rej_s

results_df = results_df.sort_values("pearson", ascending=False).reset_index(drop=True)
results_df.to_csv(DRUGS_VS_KO_FILE, index=False)
print(f"\nResults saved to {DRUGS_VS_KO_FILE}")

# ── Summary ────────────────────────────────────────────────────────────
print(f"\n{'='*70}")
print(f"SUMMARY: SP1 KO vs {len(drugs_eligible)} drugs (n>=100)")
print(f"{'='*70}")
print(f"  Mean Pearson:     {results_df['pearson'].mean():+.4f}")
print(f"  Median Pearson:   {results_df['pearson'].median():+.4f}")
print(f"  Fraction r > 0:   {(results_df['pearson'] > 0).mean():.2%}")
print(f"  Drugs with q<0.1 (Pearson): {int(rej_p.sum())}")
print(f"\nTop 10 by Pearson (most similar to SP1 KO):")
for _, row in results_df.head(10).iterrows():
    print(f"  {row['drug']:35s} r={row['pearson']:+.4f} q={row['pearson_q']:.2e} "
          f"n={row['n_cells']}")
print(f"\nBottom 10 by Pearson (most opposite):")
for _, row in results_df.tail(10).iterrows():
    print(f"  {row['drug']:35s} r={row['pearson']:+.4f} q={row['pearson_q']:.2e} "
          f"n={row['n_cells']}")

# ── Plicamycin specifically ────────────────────────────────────────────
plic_rows = results_df[results_df["drug"].str.lower().str.contains(
    "licam|mithramycin", na=False, regex=True)]

if len(plic_rows) == 0:
    print("\nNO PLICAMYCIN ROW in results (either absent or n < MIN_N_CELLS). "
          "Criterion 1 cannot be evaluated from this script alone.")
    plic_df = pd.DataFrame([{
        "comparator": "Plicamycin",
        "status": "absent_or_low_n",
        "pearson": np.nan, "pearson_p_emp": np.nan, "pearson_q": np.nan,
    }])
else:
    print(f"\n{'='*70}")
    print(f"PRIMARY COMPARATOR: Plicamycin (SP1 inhibitor)")
    print(f"{'='*70}")
    for _, row in plic_rows.iterrows():
        print(f"  {row['drug']}: r={row['pearson']:+.4f} perm_p={row['pearson_p_emp']:.4f} "
              f"q={row['pearson_q']:.2e} n={row['n_cells']}")
    plic_df = plic_rows.copy()

plic_df.to_csv(PLICAMYCIN_COMPARISON_FILE, index=False)
print(f"\nPlicamycin comparison saved to {PLICAMYCIN_COMPARISON_FILE}")

print("\nDone.")
