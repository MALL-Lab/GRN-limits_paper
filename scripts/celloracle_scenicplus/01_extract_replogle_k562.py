"""
01_extract_replogle_k562.py: build the K562 master h5ad from the Replogle 2022
genome-wide screen (gwps).

Used instead of 01_extract_a549.py for K562, which is not in Tahoe-100M. The
non-targeting controls of the Replogle K562 gwps single-cell h5ad (75k cells)
are the scRNA-seq baseline. SCENIC+ is inferred on these cells, and the
simulated SP1 knockout is compared with the SP1 versus non-targeting contrast
measured in the same screen, in the same cell line.

Inputs:
  - $STORE2/crispr-validation/replogle_k562_gwps/K562_gwps_raw_singlecell_01.h5ad

Outputs:
  - H5AD_MASTER (config) -> $LUSTRE/grn_limits/r2/K562/tahoe_CVCL_0004_master.h5ad
  - per_drug_counts.csv (placeholder, K562 has no drugs)

Notes:
  - obs.is_control = True for every cell (all are non-targeting)
  - obs.is_plicamycin = False for every cell (no plicamycin in Replogle)
  - obs.drug = "non-targeting" (placeholder)
  - X normalised to 1e4 + log1p, raw counts kept in the counts_raw layer
  - follows the H5AD_MASTER naming of config.py so that
    02_scenic_plus_official.py loads it
"""
import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy.sparse import csr_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    OUT_DIR, H5AD_MASTER, TARGET_CELL_LINE, CELL_LINE_NAME, TARGET_TISSUE,
    NORMALIZE_TARGET_SUM, SEED, log_config, N_TOP_HVG,
)

STORE2 = os.environ["STORE2"]
REPLOGLE_SC = os.path.join(STORE2, "crispr-validation/replogle_k562_gwps/K562_gwps_raw_singlecell_01.h5ad")
NT_LABEL = "non-targeting"

log_config()
os.makedirs(OUT_DIR, exist_ok=True)

print(f"\nLoading Replogle K562 gwps single-cell (backed mode) from {REPLOGLE_SC}")
adata = sc.read_h5ad(REPLOGLE_SC, backed="r")
print(f"  Full shape (backed): {adata.shape}")
print(f"  obs cols: {list(adata.obs.columns)}")

# Keep the non-targeting controls (unperturbed K562 baseline) and load only
# that subset into memory with to_memory(). The whole h5ad (62 GB) does not fit
# in 64 GB of memory. Backed mode materialises only the 75k non-targeting cells.
mask = (adata.obs["gene"] == NT_LABEL).values
print(f"\n  Non-targeting cells: {int(mask.sum())}")
sub = adata[mask].to_memory()
adata.file.close()
del adata
print(f"  Subset materialized in memory: {sub.shape}")

# Var: Replogle uses ENSG IDs as var.index. SCENIC+ pipeline expects gene symbols.
# Map ENSG -> symbol via var['gene_name'].
print(f"\n  var cols: {list(sub.var.columns)}")
if "gene_name" in sub.var.columns:
    sub.var["ensg_id"] = sub.var.index
    sub.var.index = sub.var["gene_name"].astype(str)
    # Drop duplicates (some symbols may map to multiple ENSG)
    n_dup = sub.var.index.duplicated().sum()
    if n_dup > 0:
        print(f"  Duplicated symbols: {n_dup} -> keeping first occurrence")
        keep_mask = ~sub.var.index.duplicated(keep="first")
        sub = sub[:, keep_mask].copy()
    sub.var_names_make_unique()
    print(f"  Genes after symbol remap: {sub.shape[1]}")

# Build standard obs schema expected by 02_scenic_plus_official.py
sub.obs["barcode"] = sub.obs.index
sub.obs["drug"] = NT_LABEL
sub.obs["cell_line_id"] = TARGET_CELL_LINE
sub.obs["is_control"] = True   # all cells are NT controls
sub.obs["is_plicamycin"] = False  # no plicamycin in Replogle

# Save raw counts in layer
print(f"\n  Storing raw counts in layer 'counts_raw'...")
if isinstance(sub.X, np.ndarray):
    sub.layers["counts_raw"] = csr_matrix(sub.X.copy())
else:
    sub.layers["counts_raw"] = sub.X.copy()

# Filter
print("\n  Filtering cells (min_genes=200) and genes (min_cells=10)...")
sc.pp.filter_cells(sub, min_genes=200)
sc.pp.filter_genes(sub, min_cells=10)

# Normalise + log1p
print(f"  Normalize total -> {NORMALIZE_TARGET_SUM} + log1p...")
sc.pp.normalize_total(sub, target_sum=NORMALIZE_TARGET_SUM)
sc.pp.log1p(sub)
print(f"  After norm: shape={sub.shape}, X.max={float(sub.X.max()):.2f}")

# HVG, PCA, UMAP, leiden (consistent with 01_extract_a549.py)
print(f"  HVG (n_top={N_TOP_HVG})...")
sc.pp.highly_variable_genes(sub, n_top_genes=N_TOP_HVG)
sc.tl.pca(sub, n_comps=50, random_state=SEED)
sc.pp.neighbors(sub, random_state=SEED)
sc.tl.umap(sub, random_state=SEED)
sc.tl.leiden(sub, resolution=0.5, random_state=SEED)

# Metadata
sub.uns["dataset_source"] = "Replogle 2022 K562 gwps non-targeting controls"
sub.uns["extraction_seed"] = SEED
sub.uns["target_cell_line"] = TARGET_CELL_LINE

# Per-drug summary (placeholder)
per_drug = sub.obs["drug"].value_counts().reset_index()
per_drug.columns = ["drug", "n_cells"]
per_drug.to_csv(os.path.join(OUT_DIR, "per_drug_counts.csv"), index=False)

# Save master h5ad
sub.write(H5AD_MASTER)
print(f"\nMaster h5ad saved to {H5AD_MASTER}")
print(f"  Shape: {sub.shape}")
print(f"  File size: {os.path.getsize(H5AD_MASTER) / 1e6:.1f} MB")
print(f"  Leiden clusters: {sub.obs['leiden'].nunique()}")
print(f"  is_control sum: {sub.obs['is_control'].sum()}")
print(f"  is_plicamycin sum: {sub.obs['is_plicamycin'].sum()}")
print("\nDone.")
