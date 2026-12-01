"""
01_extract_a549.py: extract the master subset of TARGET_CELL_LINE from Tahoe-100M.

The cell line is set with the CELL_LINE_NAME environment variable (A549 by
default, see config.py). Scans every parquet file and keeps:
  - the DMSO control cells (used to build per-drug delta signatures)
  - the Plicamycin cells (SP1 inhibitor, primary comparator)
  - the cells of every drug with at least MIN_N_CELLS_PER_DRUG cells in the line
Each category is capped by Bernoulli subsampling (MAX_CELLS_* in config.py,
Plicamycin uncapped).

Normalises uniformly (normalize_total(1e4) + log1p) so that downstream scripts
work on a single consistent scale. Saves the master h5ad read by 02, 03 and 05.

Usage: python 01_extract_a549.py
"""
import os
import sys
import glob
import hashlib
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy.sparse import csr_matrix, lil_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    TAHOE_DATA, TAHOE_META, OUT_DIR, H5AD_MASTER, TARGET_CELL_LINE,
    MIN_N_CELLS_PER_DRUG, NORMALIZE_TARGET_SUM, SEED, log_config,
    MAX_CELLS_DMSO, MAX_CELLS_PLICAMYCIN, MAX_CELLS_OTHER_DRUG,
)
from utils.stats import assert_scale

log_config()

os.makedirs(OUT_DIR, exist_ok=True)

# ── Dataset version fingerprint ────────────────────────────────────────
gene_meta_path = os.path.join(TAHOE_META, "gene_metadata.parquet")
with open(gene_meta_path, "rb") as f:
    dataset_hash = hashlib.sha256(f.read()).hexdigest()[:16]
print(f"Dataset fingerprint (gene_metadata.parquet sha256 prefix): {dataset_hash}")

# ── Load gene vocabulary ──────────────────────────────────────────────
gene_meta = pd.read_parquet(gene_meta_path)
token_to_gene = dict(zip(gene_meta["token_id"], gene_meta["gene_symbol"]))
gene_symbols_ordered = gene_meta.sort_values("token_id")["gene_symbol"].tolist()
n_genes = len(gene_symbols_ordered)
gene_idx = {g: i for i, g in enumerate(gene_symbols_ordered)}
print(f"Gene vocabulary: {n_genes} genes")

# ── Pass 1: scan all parquets, count cells per drug in the target line ─
parquets = sorted(glob.glob(os.path.join(TAHOE_DATA, "*.parquet")))
print(f"\nPass 1: counting {TARGET_CELL_LINE} cells per drug across {len(parquets)} parquets...")

drug_counts = {}
parquet_hits = []  # (parquet_path, n_cells of the target line)

for i, pf in enumerate(parquets):
    try:
        meta = pd.read_parquet(pf, columns=["cell_line_id", "drug"])
        a549_mask = meta["cell_line_id"] == TARGET_CELL_LINE
        if not a549_mask.any():
            continue
        a549_drugs = meta.loc[a549_mask, "drug"]
        for drug, n in a549_drugs.value_counts().items():
            drug_counts[drug] = drug_counts.get(drug, 0) + int(n)
        parquet_hits.append((pf, int(a549_mask.sum())))
    except Exception as e:
        print(f"  WARN {os.path.basename(pf)}: {e}", flush=True)
    if (i + 1) % 200 == 0:
        n_drugs_so_far = len(drug_counts)
        print(f"  {i+1}/{len(parquets)} scanned, {len(parquet_hits)} with target line, "
              f"{n_drugs_so_far} drugs seen", flush=True)

print(f"\nPass 1 done: {len(parquet_hits)} parquets contain {TARGET_CELL_LINE}, "
      f"{len(drug_counts)} distinct drug labels")

# ── Decide which drugs to keep ─────────────────────────────────────────
def is_dmso(name):
    return "DMSO" in str(name).upper()

def is_plicamycin(name):
    return "licam" in str(name).lower() or "mithramycin" in str(name).lower()

keep_drugs = set()
for drug, n in drug_counts.items():
    if is_dmso(drug) or is_plicamycin(drug) or n >= MIN_N_CELLS_PER_DRUG:
        keep_drugs.add(drug)

dmso_total = sum(n for d, n in drug_counts.items() if is_dmso(d))
plic_total = sum(n for d, n in drug_counts.items() if is_plicamycin(d))
kept_perturbed = len([d for d in keep_drugs if not is_dmso(d) and not is_plicamycin(d)])
print(f"\nKeep criteria met:")
print(f"  DMSO labels kept:       {sum(1 for d in keep_drugs if is_dmso(d))} "
      f"({dmso_total} cells)")
print(f"  Plicamycin labels kept: {sum(1 for d in keep_drugs if is_plicamycin(d))} "
      f"({plic_total} cells)")
print(f"  Other drugs (n>=100):   {kept_perturbed}")
print(f"  Total drugs to extract: {len(keep_drugs)}")

if plic_total == 0:
    print("\nWARNING: no Plicamycin/Mithramycin cells detected for A549. "
          "Criterion 1 (specificity vs Plicamycin) cannot be evaluated.",
          flush=True)

# ── Per-drug subsample probabilities (Bernoulli, reproducible) ─────────
# H460 and SW480 have ~5M cells when every qualifying drug is kept, more than
# GRN inference fits in memory. Each drug category is capped with Bernoulli
# sampling.
def cap_for_drug(drug):
    if is_dmso(drug):
        return MAX_CELLS_DMSO
    if is_plicamycin(drug):
        return MAX_CELLS_PLICAMYCIN
    return MAX_CELLS_OTHER_DRUG

drug_keep_prob = {}
for drug in keep_drugs:
    total = drug_counts.get(drug, 0)
    cap = cap_for_drug(drug)
    if cap is None or total <= cap:
        drug_keep_prob[drug] = 1.0
    else:
        drug_keep_prob[drug] = cap / total

expected_cells = sum(
    min(drug_counts[d], cap_for_drug(d) or drug_counts[d])
    for d in keep_drugs
)
print(f"\nSubsample caps (Bernoulli, seed={SEED}):")
print(f"  DMSO: {MAX_CELLS_DMSO}, Plicamycin: {MAX_CELLS_PLICAMYCIN}, other: {MAX_CELLS_OTHER_DRUG}")
print(f"  Expected cells after subsample: ~{expected_cells}")

sampling_rng = np.random.default_rng(SEED)

# ── Pass 2: extract rows and build sparse matrix in a single stream ────
# Single-pass streaming: each parquet is mapped through a token_id to
# gene_idx vector and appended to the sparse buffers, so only the sparse
# matrix grows. Buffering DataFrames per parquet and concatenating them
# would hold ~3x the data in memory at peak.
print(f"\nPass 2: extracting cells + building sparse matrix (streaming) for {TARGET_CELL_LINE}...")

# Pre-compute token_id -> gene_idx once (vectorised lookup)
max_tok = int(gene_meta["token_id"].max()) + 1
tok_to_gidx = np.full(max_tok, -1, dtype=np.int32)
for tok, sym in token_to_gene.items():
    gidx = gene_idx.get(sym, -1)
    if gidx >= 0:
        tok_to_gidx[int(tok)] = gidx

# Pre-allocate flat arrays instead of Python lists. Appending tens of
# millions of entries to lists fragments memory and doubles the peak RSS
# relative to the steady state (about 94 GB with ~1.2M cells).
# Upper bound on total non-zeros: expected_cells * AVG_NNZ_PER_CELL.
# Tahoe cells typically have ~3k-5k non-zeros, so 6k leaves a safety
# margin. The buffers grow if the bound is exceeded and are truncated to
# the used size at the end.
AVG_NNZ_PER_CELL = 6000
nnz_cap = expected_cells * AVG_NNZ_PER_CELL
print(f"  Pre-allocating CSR buffers for up to {expected_cells} cells x {AVG_NNZ_PER_CELL} nnz each "
      f"(~{nnz_cap * 12 / 1e9:.1f} GB)")
rows_arr = np.empty(nnz_cap, dtype=np.int32)
cols_arr = np.empty(nnz_cap, dtype=np.int32)
vals_arr = np.empty(nnz_cap, dtype=np.float32)
obs_records = []
unmapped_tokens = 0
row_idx = 0
nnz_idx = 0

for pi, (pf, _) in enumerate(parquet_hits):
    try:
        full = pd.read_parquet(
            pf,
            columns=["genes", "expressions", "drug", "cell_line_id",
                     "BARCODE_SUB_LIB_ID"]
        )
        subset = full[
            (full["cell_line_id"] == TARGET_CELL_LINE) &
            (full["drug"].isin(keep_drugs))
        ]
        del full  # release before building per-cell arrays
        if len(subset) > 0:
            # Bernoulli subsample per drug (seed fixed, reproducible)
            probs = subset["drug"].map(drug_keep_prob).astype(float).values
            draws = sampling_rng.random(len(subset))
            subset = subset[draws < probs]
        for _, cell in subset.iterrows():
            toks = np.asarray(cell["genes"], dtype=np.int64)
            exprs = np.asarray(cell["expressions"], dtype=np.float32)
            valid_tok = (toks >= 0) & (toks < max_tok)
            toks = toks[valid_tok]
            exprs = exprs[valid_tok]
            gidx = tok_to_gidx[toks]
            keep = gidx >= 0
            unmapped_tokens += int((~keep).sum())
            gidx = gidx[keep]
            exprs = exprs[keep]
            n = len(gidx)
            if nnz_idx + n > nnz_cap:
                # Rare: grow buffers by 25% if heuristic underestimated
                grow = max(int(nnz_cap * 0.25), n)
                new_cap = nnz_cap + grow
                rows_arr = np.resize(rows_arr, new_cap)
                cols_arr = np.resize(cols_arr, new_cap)
                vals_arr = np.resize(vals_arr, new_cap)
                print(f"  nnz buffer resized: {nnz_cap} -> {new_cap} at cell {row_idx}",
                      flush=True)
                nnz_cap = new_cap
            rows_arr[nnz_idx:nnz_idx+n] = row_idx
            cols_arr[nnz_idx:nnz_idx+n] = gidx.astype(np.int32)
            vals_arr[nnz_idx:nnz_idx+n] = exprs
            nnz_idx += n
            obs_records.append((
                cell["BARCODE_SUB_LIB_ID"],
                cell["drug"],
                cell["cell_line_id"],
            ))
            row_idx += 1
        del subset
    except Exception as e:
        print(f"  WARN {os.path.basename(pf)}: {e}", flush=True)
    if (pi + 1) % 50 == 0:
        print(f"  {pi+1}/{len(parquet_hits)} processed, {row_idx} cells, "
              f"{nnz_idx} nnz", flush=True)

n_cells = row_idx
print(f"\nPass 2 done: {n_cells} cells extracted, {nnz_idx} total nnz")

print("\nAssembling CSR matrix...")
# Truncate buffers to actual size and build CSR in place (no concatenation peak).
X = csr_matrix(
    (vals_arr[:nnz_idx], (rows_arr[:nnz_idx], cols_arr[:nnz_idx])),
    shape=(n_cells, n_genes),
    dtype=np.float32,
)
del rows_arr, cols_arr, vals_arr

cells = pd.DataFrame(
    obs_records,
    columns=["BARCODE_SUB_LIB_ID", "drug", "cell_line_id"],
)
del obs_records
print(f"  Sparse matrix: {X.shape}, nnz={X.nnz} "
      f"({100*X.nnz/(X.shape[0]*X.shape[1]):.2f}% density)")
print(f"  Unmapped tokens encountered: {unmapped_tokens}")

# ── Check raw scale ────────────────────────────────────────────────────
print(f"\nRaw expression stats (pre-normalization):")
print(f"  max: {X.max():.3f}")
print(f"  mean (nonzero): {X.data.mean():.3f}")
print(f"  median (nonzero): {np.median(X.data):.3f}")
# Tahoe stores normalised counts per cell (the sum varies). Checked before
# normalisation.
row_sums = np.asarray(X.sum(axis=1)).flatten()
print(f"  Row sum (total counts per cell): "
      f"min={row_sums.min():.1f} median={np.median(row_sums):.1f} "
      f"max={row_sums.max():.1f}")

# ── Assemble AnnData ───────────────────────────────────────────────────
obs = pd.DataFrame({
    "barcode": cells["BARCODE_SUB_LIB_ID"].values,
    "drug": cells["drug"].values,
    "cell_line_id": cells["cell_line_id"].values,
    "is_control": cells["drug"].apply(is_dmso).values,
    "is_plicamycin": cells["drug"].apply(is_plicamycin).values,
}, index=cells["BARCODE_SUB_LIB_ID"].values)

var = pd.DataFrame({"gene_symbol": gene_symbols_ordered},
                   index=gene_symbols_ordered)

adata = ad.AnnData(X=X, obs=obs, var=var)
adata.uns["dataset_hash"] = dataset_hash
adata.uns["extraction_seed"] = SEED
adata.uns["n_parquets_scanned"] = len(parquets)
adata.uns["n_parquets_with_a549"] = len(parquet_hits)

# ── Preprocessing pipeline (unified) ───────────────────────────────────
print("\nPreprocessing: filter, normalize, log1p, HVG, PCA, UMAP, leiden...")
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=10)

# Keep raw counts in a layer for downstream DE analysis
adata.layers["counts_raw"] = adata.X.copy()

sc.pp.normalize_total(adata, target_sum=NORMALIZE_TARGET_SUM)
sc.pp.log1p(adata)

# Sanity check: log1p + normalize_total(1e4) should give max in [0, 13]
assert_scale(adata.X.toarray() if hasattr(adata.X, "toarray")
             else adata.X, expected="log1p_norm", label="adata.X")
print(f"  Scale check passed: max={adata.X.max():.3f}")

sc.pp.highly_variable_genes(adata, n_top_genes=3000)
sc.tl.pca(adata, n_comps=50, random_state=SEED)
sc.pp.neighbors(adata, random_state=SEED)
sc.tl.umap(adata, random_state=SEED)
sc.tl.leiden(adata, resolution=0.5, random_state=SEED)

print(f"\nFinal AnnData: {adata.shape}")
print(f"  DMSO cells:       {adata.obs['is_control'].sum()}")
print(f"  Plicamycin cells: {adata.obs['is_plicamycin'].sum()}")
print(f"  Unique drugs:     {adata.obs['drug'].nunique()}")
print(f"  Leiden clusters:  {adata.obs['leiden'].nunique()}")

# ── Per-drug summary ───────────────────────────────────────────────────
per_drug = adata.obs["drug"].value_counts().reset_index()
per_drug.columns = ["drug", "n_cells"]
per_drug_path = os.path.join(OUT_DIR, "per_drug_counts.csv")
per_drug.to_csv(per_drug_path, index=False)
print(f"\nPer-drug counts saved to {per_drug_path}")

# ── Save master h5ad ───────────────────────────────────────────────────
adata.write(H5AD_MASTER)
print(f"\nMaster h5ad saved to {H5AD_MASTER}")
print(f"  File size: {os.path.getsize(H5AD_MASTER) / 1e6:.1f} MB")
print("\nDone.")
