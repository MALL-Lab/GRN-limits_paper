"""
05_gene_overlap.py: gene-set overlap between CellOracle SP1 KO signature
and real Plicamycin DE vs DMSO (Criterion 2).

Pipeline:
  1. Load master h5ad, subset to Plicamycin and DMSO cells.
  2. Run Wilcoxon DE (scanpy rank_genes_groups) Plicamycin vs DMSO.
  3. Select top TOP_N_REAL_DRUG (30) downregulated genes with FDR<TARGET_DE_FDR.
  4. Compare against top TOP_N_CELLORACLE (100) downregulated genes from
     sp1_ko_signature.csv.
  5. Hypergeometric test over shared gene universe.

Output: gene_overlap_plicamycin.csv (one row with overlap, expected, p, genes)
        plus DE table plicamycin_de.csv for QC.

Usage: python 05_gene_overlap.py
"""
import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    OUT_DIR, H5AD_MASTER, SIGNATURE_FILE, GENE_OVERLAP_FILE,
    TOP_N_CELLORACLE, TOP_N_REAL_DRUG, TARGET_DE_FDR,
    OVERLAP_FRACTION_THRESHOLD, OVERLAP_HYPERGEOM_ALPHA,
    LOG2FC_THRESHOLD, log_config,
)
from utils.stats import hypergeom_overlap

log_config()

# ── Load master h5ad ───────────────────────────────────────────────────
print(f"\nLoading {H5AD_MASTER}...")
adata = sc.read_h5ad(H5AD_MASTER)
print(f"  Shape: {adata.shape}")

plic_mask = adata.obs["is_plicamycin"].values
dmso_mask = adata.obs["is_control"].values
print(f"  Plicamycin cells: {plic_mask.sum()}")
print(f"  DMSO cells: {dmso_mask.sum()}")

if plic_mask.sum() == 0:
    raise RuntimeError("No Plicamycin cells in master h5ad. Step 01 did not capture them.")
if plic_mask.sum() < 20:
    print(f"WARNING: only {plic_mask.sum()} Plicamycin cells. DE power will be low.",
          flush=True)

# ── Subset and run Wilcoxon DE ─────────────────────────────────────────
sub = adata[plic_mask | dmso_mask].copy()
sub.obs["group"] = np.where(sub.obs["is_plicamycin"].values, "Plicamycin", "DMSO")
sub.obs["group"] = sub.obs["group"].astype("category")

print(f"\nRunning Wilcoxon DE Plicamycin ({plic_mask.sum()}) vs DMSO ({dmso_mask.sum()})...")
sc.tl.rank_genes_groups(sub, groupby="group", groups=["Plicamycin"],
                        reference="DMSO", method="wilcoxon", use_raw=False)

names = sub.uns["rank_genes_groups"]["names"]["Plicamycin"]
logfc = sub.uns["rank_genes_groups"]["logfoldchanges"]["Plicamycin"]
pvals = sub.uns["rank_genes_groups"]["pvals"]["Plicamycin"]
pvals_adj = sub.uns["rank_genes_groups"]["pvals_adj"]["Plicamycin"]
scores = sub.uns["rank_genes_groups"]["scores"]["Plicamycin"]

de = pd.DataFrame({
    "gene": names,
    "logfc": logfc,
    "pval": pvals,
    "padj": pvals_adj,
    "score": scores,
})
de_path = os.path.join(OUT_DIR, "plicamycin_de.csv")
de.to_csv(de_path, index=False)
print(f"  Full DE table saved to {de_path}")

# ── Select top real-drug downregulated ─────────────────────────────────
de_sig = de[(de["padj"] < TARGET_DE_FDR) & (de["logfc"] < 0)]
de_sig = de_sig.sort_values("logfc").head(TOP_N_REAL_DRUG)
print(f"\n  Plicamycin significantly downregulated (FDR<{TARGET_DE_FDR}, logfc<0): "
      f"{len(de[(de['padj'] < TARGET_DE_FDR) & (de['logfc'] < 0)])}")
print(f"  Top {TOP_N_REAL_DRUG} selected: {len(de_sig)} (may be fewer if DE yields less)")
real_down_set = set(de_sig["gene"].tolist())

# Sanity check: separately report genes passing |logfc| > threshold
strong_down = de[(de["padj"] < TARGET_DE_FDR) & (de["logfc"] < -LOG2FC_THRESHOLD)]
print(f"  Genes with padj<{TARGET_DE_FDR} AND logfc<{-LOG2FC_THRESHOLD}: "
      f"{len(strong_down)}")

# ── Load CellOracle signature and select top downregulated ─────────────
print(f"\nLoading CellOracle signature from {SIGNATURE_FILE}...")
co_sig = pd.read_csv(SIGNATURE_FILE)
co_down = co_sig.sort_values("delta_mean").head(TOP_N_CELLORACLE)
co_down_set = set(co_down["gene"].tolist())
print(f"  Top {TOP_N_CELLORACLE} CellOracle downregulated: {len(co_down_set)}")

# ── Hypergeometric test ────────────────────────────────────────────────
# Universe: genes tested in BOTH (intersection of DE table and CellOracle sig)
universe = sorted(set(de["gene"]) & set(co_sig["gene"]))
print(f"\nShared gene universe: {len(universe)}")

# Keep only genes in universe to enforce subset assumption of hypergeom
real_down_set_u = real_down_set & set(universe)
co_down_set_u = co_down_set & set(universe)
print(f"  Real drug top-down in universe:  {len(real_down_set_u)}")
print(f"  CellOracle top-down in universe: {len(co_down_set_u)}")

if len(real_down_set_u) == 0:
    print("\nWARNING: no real-drug down genes in universe. Hypergeom undefined.")
    result_row = {
        "comparator": "Plicamycin",
        "overlap": 0, "expected": np.nan, "enrichment": np.nan, "p_value": np.nan,
        "universe_size": len(universe),
        "set_real_size": 0, "set_co_size": len(co_down_set_u),
        "fraction_recovered": np.nan, "criterion_2_met": False,
        "overlap_genes": "",
    }
else:
    hg = hypergeom_overlap(real_down_set_u, co_down_set_u, universe)
    fraction = hg["overlap"] / len(real_down_set_u)
    criterion_2_met = (
        fraction >= OVERLAP_FRACTION_THRESHOLD
        and hg["p_value"] < OVERLAP_HYPERGEOM_ALPHA
    )
    result_row = {
        "comparator": "Plicamycin",
        "overlap": hg["overlap"],
        "expected": hg["expected"],
        "enrichment": hg["enrichment"],
        "p_value": hg["p_value"],
        "universe_size": hg["universe_size"],
        "set_real_size": hg["set_a_size"],
        "set_co_size": hg["set_b_size"],
        "fraction_recovered": fraction,
        "criterion_2_met": criterion_2_met,
        "overlap_genes": ",".join(hg["overlap_genes"]),
    }
    print(f"\n{'='*70}")
    print("GENE-SET OVERLAP (Criterion 2)")
    print(f"{'='*70}")
    print(f"  Overlap:          {hg['overlap']}/{len(real_down_set_u)} "
          f"(fraction recovered = {fraction:.2%})")
    print(f"  Expected (null):  {hg['expected']:.2f}")
    print(f"  Enrichment:       {hg['enrichment']:.2f}x")
    print(f"  Hypergeom p:      {hg['p_value']:.2e}")
    print(f"  Threshold:        fraction >= {OVERLAP_FRACTION_THRESHOLD} "
          f"AND p < {OVERLAP_HYPERGEOM_ALPHA}")
    print(f"  Criterion 2 met:  {criterion_2_met}")
    if hg["overlap"] > 0:
        print(f"\n  Overlapping genes: {', '.join(hg['overlap_genes'])}")

pd.DataFrame([result_row]).to_csv(GENE_OVERLAP_FILE, index=False)
print(f"\nResult saved to {GENE_OVERLAP_FILE}")
print("\nDone.")
