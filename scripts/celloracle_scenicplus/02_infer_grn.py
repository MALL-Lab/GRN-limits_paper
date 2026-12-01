"""
02_infer_grn.py: infer the GRN with CellOracle using a promoter-based base GRN.

Loads the master h5ad from step 01, builds a promoter-based base GRN,
infers context-specific GRN per cluster, and runs in silico TF perturbation.

Usage: python 02_infer_grn.py
"""
import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc
import celloracle as co

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    OUT_DIR, H5AD_MASTER, TARGET_CELL_LINE, TF_TO_PERTURB, FORCE_TFS,
    ALPHA_RIDGE, N_PROPAGATION, N_TOP_HVG, LEIDEN_RESOLUTION, KNN_K,
    ORACLE_FILE, LINKS_FILE, SEED, log_config,
)

log_config()

# ── Load data ───────────────────────────────────────────────────────────
print(f"\nLoading {H5AD_MASTER}...")
adata = sc.read_h5ad(H5AD_MASTER)
print(f"  Shape: {adata.shape}")
print(f"  Clusters: {adata.obs['leiden'].nunique()}")

# ── Step 1: Promoter-based base GRN ────────────────────────────────────
print("\nBuilding promoter-based base GRN...")
# CellOracle provides prebuilt promoter base GRNs for human
# Format: wide matrix with peak_id, gene_short_name as IDs, TF names as columns (0/1)
base_grn = co.data.load_human_promoter_base_GRN()
print(f"  Base GRN: {base_grn.shape[0]} peaks x {base_grn.shape[1] - 2} TFs")

# Filter to genes in our dataset
genes_in_data = set(adata.var_names)
base_grn = base_grn[base_grn["gene_short_name"].isin(genes_in_data)].copy()
print(f"  After filtering to dataset genes: {base_grn.shape[0]} peaks")

# ── Step 2: Preprocess and initialise CellOracle ──────────────────────
print("Selecting highly variable genes...")
sc.pp.filter_genes(adata, min_counts=1)
sc.pp.highly_variable_genes(adata, n_top_genes=N_TOP_HVG)
# Force inclusion of key TFs even if not HVG
forced = []
for tf in FORCE_TFS:
    if tf in adata.var_names and not adata.var.loc[tf, 'highly_variable']:
        adata.var.loc[tf, 'highly_variable'] = True
        forced.append(tf)
if forced:
    print(f"  Forced {len(forced)} TFs into HVG: {', '.join(forced)}")
adata = adata[:, adata.var.highly_variable].copy()
print(f"  Genes after HVG filter: {adata.shape[1]}")

# Re-filter base GRN to HVG genes
genes_in_data = set(adata.var_names)
base_grn = base_grn[base_grn["gene_short_name"].isin(genes_in_data)].copy()
print(f"  Base GRN after HVG filter: {base_grn.shape[0]} peaks")

# Initialise Oracle with the HVG-filtered AnnData
print("\nRe-initializing CellOracle with HVG data...")
oracle = co.Oracle()
oracle.import_anndata_as_raw_count(
    adata=adata,
    cluster_column_name="leiden",
    embedding_name="X_umap"
)
oracle.import_TF_data(TF_info_matrix=base_grn)

print("Performing PCA...")
oracle.perform_PCA()

print("KNN imputation...")
n_comps = min(50, oracle.adata.shape[1] - 1)
oracle.knn_imputation(n_pca_dims=n_comps, k=KNN_K, balanced=True,
                      b_sight=n_comps*2, b_maxl=n_comps*4)

# Get links (regulatory connections with weights)
links = oracle.get_links(
    cluster_name_for_GRN_unit="leiden",
    alpha=ALPHA_RIDGE,
    verbose_level=1
)

# Filter significant links
links.filter_links(p=0.001, weight="coef_abs", threshold_number=2000)

print(f"\nGRN inference complete.")
print(f"  Clusters with GRN: {len(links.links_dict)}")
for cluster, df in links.links_dict.items():
    print(f"    Cluster {cluster}: {len(df)} significant edges")

# ── Step 3: In silico TF perturbation ──────────────────────────────────
print(f"\nPreparing GRN for simulation...")
oracle.fit_GRN_for_simulation(alpha=ALPHA_RIDGE)

print(f"Simulating {TF_TO_PERTURB} knockout...")

# Check if TF is in the data
if TF_TO_PERTURB not in oracle.adata.var_names:
    raise RuntimeError(f"{TF_TO_PERTURB} not found in HVG-filtered data. "
                       "Criterion 1 cannot be evaluated without this TF.")
else:
    oracle.simulate_shift(
        perturb_condition={TF_TO_PERTURB: 0.0},
        n_propagation=N_PROPAGATION
    )

    # Get perturbation results from oracle internals
    print(f"  Perturbation simulation complete.")

    # Shift vectors stored in obsm
    if "delta_embedding_random" in oracle.adata.obsm:
        shift = pd.DataFrame(oracle.adata.obsm["delta_embedding_random"],
                             index=oracle.adata.obs_names)
        print(f"  Shape of shift vectors: {shift.shape}")
        perturb_path = os.path.join(OUT_DIR, f"perturbation_{TF_TO_PERTURB}_KO_shift.csv")
        shift.to_csv(perturb_path)
        print(f"  Shift vectors saved to {perturb_path}")

    # Also save the simulated expression values
    if "simulated_count" in oracle.adata.layers:
        sim = pd.DataFrame(oracle.adata.layers["simulated_count"],
                           index=oracle.adata.obs_names,
                           columns=oracle.adata.var_names)
        sim_path = os.path.join(OUT_DIR, f"perturbation_{TF_TO_PERTURB}_KO_simulated.csv.gz")
        sim.to_csv(sim_path, compression="gzip")
        print(f"  Simulated expression saved to {sim_path}")

    # Summary stats
    print(f"\n  Available obsm keys: {list(oracle.adata.obsm.keys())}")
    print(f"  Available layers: {list(oracle.adata.layers.keys())}")

# ── Step 4: Save GRN ───────────────────────────────────────────────────
oracle.to_hdf5(ORACLE_FILE)
print(f"\nOracle object saved to {ORACLE_FILE}")

links.to_hdf5(LINKS_FILE)
print(f"Links saved to {LINKS_FILE}")

print("\nDone!")
