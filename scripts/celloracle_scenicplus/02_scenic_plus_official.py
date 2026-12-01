"""
02_scenic_plus_official.py: SCENIC+ (v1.0a2) adapted to bulk ATAC, for the SP1 KO.

Uses these SCENIC+ modules:
  - TF_to_gene.calculate_TFs_to_genes_relationships (GBM regression via
    arboreto, importance per TF->target)
  - pycistarget cisTarget (motif enrichment, cistromes)
  - Cistrome filter on TF->gene regulon
  - simulation.train_gene_expression_models + simulate_perturbation
    (iterative forward perturbation using per-gene GBM regressors)

Design choices driven by data constraints:
  - No scATAC per cell (only bulk ATAC ENCODE consensus peaks). We skip
    pycistopic topic modelling (needs per-cell accessibility) and use bulk
    cistromes from pycistarget as region filter. Valid approximation for a
    single homogeneous cell line.
  - Raw counts loaded from the master h5ad layer 'counts_raw', normalised
    + log1p for GBM regression input.
  - Region-to-gene proximity restricted to +-10kb of the TSS.
    A +-150kb window yields pseudo-universal regulons, because every TF
    saturates with the same target set.

Inputs from config.py:
  - H5AD_MASTER, ATAC_PEAKS_BY_LINE, CISTARGET_RANKINGS_REGIONS
  - gencode_v44_tss.bed (built from the GENCODE GTF if missing)

Outputs in SCENICPLUS_OUT_DIR:
  - tf2g_official_{LINE}.tsv
  - eregulons_official_{LINE}.tsv (TF, target, importance, motif_hit, and rho
    when the TF-to-gene table has it)
  - sp1_ko_signature_scenicplus_official.csv
  - scplus_obj_official_{LINE}.pkl
  - overlap_test_official_{LINE}.tsv  (built-in canonical overlap test)
"""
import os
import sys
import gzip
import json
import pickle
import time
import re

import numpy as np
import pandas as pd
import scanpy as sc
import pyranges as pr
from scipy import sparse, stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    OUT_DIR, H5AD_MASTER, TARGET_CELL_LINE, CELL_LINE_NAME, TARGET_TISSUE,
    TF_TO_PERTURB, FORCE_TFS, N_TOP_HVG,
    SEED, log_config,
    ATAC_PEAKS_DIR, ATAC_PEAKS_BY_LINE,
    CISTARGET_RANKINGS_REGIONS,
    SCENICPLUS_OUT_DIR,
    GENCODE_TSS_BED, GENCODE_GTF_GZ, GENCODE_GTF_URL,
)

log_config()

# The n_estimators sweep writes to its own subdirectory so that it never
# overwrites the outputs of the published run. With the variable unset, or
# set to 200, the output path is the default one.
_N_EST_ENV = os.environ.get("SCPLUS_N_ESTIMATORS")
if _N_EST_ENV and int(_N_EST_ENV) != 200:
    SCENICPLUS_OUT_DIR = os.path.join(
        SCENICPLUS_OUT_DIR, "gbm_sensitivity", f"n{int(_N_EST_ENV)}")
    print(f"  SWEEP: outputs go to {SCENICPLUS_OUT_DIR}")

os.makedirs(SCENICPLUS_OUT_DIR, exist_ok=True)

t_start = time.time()


def log_step(name):
    dt = time.time() - t_start
    print(f"\n{'=' * 70}\n[t={dt:.1f}s] {name}\n{'=' * 70}", flush=True)


def resolve_atac_files():
    for k in (CELL_LINE_NAME, CELL_LINE_NAME.upper().replace("-", ""), CELL_LINE_NAME.upper()):
        if k in ATAC_PEAKS_BY_LINE:
            return [os.path.join(ATAC_PEAKS_DIR, f) for f in ATAC_PEAKS_BY_LINE[k]]
    raise KeyError(f"No ATAC mapping for {CELL_LINE_NAME}")


# ------------------------------------------------------------------
# Step 1: Load scRNA with raw counts + select HVGs
# ------------------------------------------------------------------
log_step("Step 1: Load scRNA + HVG selection")
print(f"Loading scRNA master from {H5AD_MASTER}...")
adata_rna = sc.read_h5ad(H5AD_MASTER)
print(f"  Shape: {adata_rna.shape}")
print(f"  Layers: {list(adata_rna.layers.keys())}")
print(f"  DMSO: {adata_rna.obs['is_control'].sum()}, Plicamycin: {adata_rna.obs['is_plicamycin'].sum()}")

if "log1p" in adata_rna.uns and "base" not in adata_rna.uns["log1p"]:
    adata_rna.uns["log1p"]["base"] = None

if "counts_raw" in adata_rna.layers:
    print("  Using counts_raw layer")
    adata_raw = sc.AnnData(
        X=adata_rna.layers["counts_raw"].copy(),
        obs=adata_rna.obs.copy(),
        var=adata_rna.var.copy(),
    )
else:
    print("  WARN: no counts_raw layer, using X as-is")
    adata_raw = adata_rna.copy()

# HVG + force key TFs
# Try seurat_v3 on raw counts (requires scikit-misc). Fallback to cell-ranger
# on log-normalised data if seurat_v3 is unavailable.
print(f"\nSelecting {N_TOP_HVG} HVGs...")
for col in ["highly_variable", "means", "dispersions", "dispersions_norm"]:
    if col in adata_raw.var.columns:
        adata_raw.var = adata_raw.var.drop(columns=[col])

try:
    sc.pp.highly_variable_genes(
        adata_raw, n_top_genes=N_TOP_HVG, flavor="seurat_v3",
    )
    print("  HVG flavor used: seurat_v3")
except Exception as e:
    print(f"  seurat_v3 failed ({e}), falling back to cell_ranger on log1p")
    adata_norm = adata_raw.copy()
    sc.pp.normalize_total(adata_norm, target_sum=1e4)
    sc.pp.log1p(adata_norm)
    sc.pp.highly_variable_genes(
        adata_norm, n_top_genes=N_TOP_HVG, flavor="cell_ranger",
    )
    adata_raw.var["highly_variable"] = adata_norm.var["highly_variable"].values
    print("  HVG flavor used: cell_ranger (fallback)")

forced = []
for tf in FORCE_TFS:
    if tf in adata_raw.var_names and not adata_raw.var.loc[tf, "highly_variable"]:
        adata_raw.var.loc[tf, "highly_variable"] = True
        forced.append(tf)
if forced:
    print(f"  Forced {len(forced)} TFs into HVG: {', '.join(forced)}")
adata_raw = adata_raw[:, adata_raw.var.highly_variable].copy()
print(f"  Genes after HVG filter: {adata_raw.shape[1]}")

if TF_TO_PERTURB not in adata_raw.var_names:
    raise RuntimeError(f"{TF_TO_PERTURB} not in HVG set")

# Normalise + log1p for regression inputs
sc.pp.normalize_total(adata_raw, target_sum=1e4)
sc.pp.log1p(adata_raw)
print(f"  Normalized + log1p. X range: [{float(adata_raw.X.min()):.2f}, {float(adata_raw.X.max()):.2f}]")

# Build df_EXP (cells x genes) for GBM regression
X_dense = adata_raw.X.toarray() if sparse.issparse(adata_raw.X) else adata_raw.X
df_EXP = pd.DataFrame(
    X_dense, index=adata_raw.obs_names.astype(str),
    columns=adata_raw.var_names.astype(str),
)
# Shrink memory: downsample to N_CELLS_SAMPLE if too big to keep
N_CELLS_SAMPLE = 25000
if len(df_EXP) > N_CELLS_SAMPLE:
    rng = np.random.default_rng(SEED)
    # Stratified: keep all control cells (for later perturbation), sample rest
    ctrl_mask = adata_raw.obs["is_control"].values
    ctrl_idx = np.where(ctrl_mask)[0]
    non_ctrl_idx = np.where(~ctrl_mask)[0]
    n_non_ctrl_keep = max(0, N_CELLS_SAMPLE - len(ctrl_idx))
    sampled_non_ctrl = rng.choice(non_ctrl_idx, size=min(n_non_ctrl_keep, len(non_ctrl_idx)), replace=False)
    keep_idx = np.sort(np.concatenate([ctrl_idx, sampled_non_ctrl]))
    df_EXP = df_EXP.iloc[keep_idx].copy()
    adata_raw = adata_raw[keep_idx].copy()
    print(f"  Downsampled to {len(df_EXP)} cells (all {len(ctrl_idx)} controls kept)")
print(f"  df_EXP shape: {df_EXP.shape}")

# ------------------------------------------------------------------
# Step 2: Load bulk ATAC consensus peaks
# ------------------------------------------------------------------
log_step("Step 2: Load bulk ATAC consensus")
atac_files = resolve_atac_files()
peak_dfs = []
for f in atac_files:
    opener = gzip.open if f.endswith(".gz") else open
    with opener(f, "rt") as fh:
        df = pd.read_csv(
            fh, sep="\t", header=None, comment="#",
            names=["Chromosome", "Start", "End", "name", "score", "strand",
                   "signal_value", "p_value", "q_value", "peak"],
        )
    peak_dfs.append(df[["Chromosome", "Start", "End", "score"]])
peaks = pd.concat(peak_dfs, ignore_index=True)
peaks_pr = pr.PyRanges(peaks).merge()
print(f"  Consensus regions after merge: {len(peaks_pr)}")

# ------------------------------------------------------------------
# Step 3: Region-to-gene proximity (restricted to +-10kb of TSS)
# ------------------------------------------------------------------
log_step("Step 3: Region-to-gene (proximal +/-10kb TSS)")


def _build_tss_bed(gtf_path, bed_path):
    """Parse GENCODE GTF and write TSS BED (chrom, tss, tss+1, gene_name, 0, strand)."""
    import gzip as gz
    print(f"  Parsing TSS from {gtf_path}...")
    rows = []
    with gz.open(gtf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            chrom, start, end, strand, attrs = cols[0], int(cols[3]) - 1, int(cols[4]), cols[6], cols[8]
            name = None
            for attr in attrs.split(";"):
                attr = attr.strip()
                if attr.startswith("gene_name"):
                    name = attr.split('"')[1]
                    break
            if not name:
                continue
            tss = start if strand == "+" else end - 1
            rows.append((chrom, tss, tss + 1, name, 0, strand))
    with open(bed_path, "w") as fh:
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")
    print(f"  TSS BED written: {len(rows)} genes -> {bed_path}")


def _resolve_tss_bed():
    """Locate the TSS BED. Priority: the shared path, then a per-line copy under
    SCENICPLUS_OUT_DIR, then build it from the GENCODE GTF (downloaded if missing).
    Always returns a valid path."""
    # 1. Shared path (config: GENCODE_TSS_BED)
    if os.path.isfile(GENCODE_TSS_BED):
        return GENCODE_TSS_BED
    # 2. Per-line copy under SCENICPLUS_OUT_DIR
    legacy = os.path.join(SCENICPLUS_OUT_DIR, "gencode_v44_tss.bed")
    if os.path.isfile(legacy):
        print(f"  TSS BED found at the per-line path: {legacy} (consider symlinking to {GENCODE_TSS_BED})")
        return legacy
    # 3. Build it: download the GTF if missing, parse the TSS to the shared path
    print(f"  TSS BED not found; auto-building at {GENCODE_TSS_BED}...")
    os.makedirs(os.path.dirname(GENCODE_TSS_BED), exist_ok=True)
    if not os.path.isfile(GENCODE_GTF_GZ):
        print(f"  Downloading GENCODE GTF from {GENCODE_GTF_URL}...")
        import urllib.request
        urllib.request.urlretrieve(GENCODE_GTF_URL, GENCODE_GTF_GZ)
    _build_tss_bed(GENCODE_GTF_GZ, GENCODE_TSS_BED)
    return GENCODE_TSS_BED


tss_file = _resolve_tss_bed()

tss_df = pd.read_csv(
    tss_file, sep="\t", header=None,
    names=["Chromosome", "Start", "End", "gene", "score", "strand"],
)
tss_pr = pr.PyRanges(tss_df)

PROXIMAL_KB = 10
tss_ext = tss_pr.slack(PROXIMAL_KB * 1000)
region_to_gene = peaks_pr.join(tss_ext)
r2g_df = region_to_gene.df if hasattr(region_to_gene, "df") else region_to_gene.as_df()
r2g_df["region_id"] = (
    r2g_df["Chromosome"].astype(str) + ":"
    + r2g_df["Start"].astype(str) + "-"
    + r2g_df["End"].astype(str)
)
r2g_region_to_gene = r2g_df.groupby("region_id")["gene"].apply(set).to_dict()
print(f"  Region-to-gene pairs (+/-{PROXIMAL_KB}kb): {len(r2g_region_to_gene)} regions")

# ------------------------------------------------------------------
# Step 4: Motif enrichment via pycistarget
# ------------------------------------------------------------------
log_step("Step 4: pycistarget motif enrichment")
from pycistarget.motif_enrichment_cistarget import cisTarget, cisTargetDatabase

region_set_name = f"{CELL_LINE_NAME}_consensus"
ctx_db = cisTargetDatabase(
    fname=CISTARGET_RANKINGS_REGIONS,
    region_sets={region_set_name: peaks_pr},
    name=f"hg38_v10_{CELL_LINE_NAME}",
    fraction_overlap=0.4,
)
print(f"  cisTargetDatabase loaded")

ct = cisTarget(
    region_set=peaks_pr,
    name=region_set_name,
    species="homo_sapiens",
    auc_threshold=0.005,
    nes_threshold=3.0,
    rank_threshold=0.05,
    annotation_version="v10nr_clust",
    annotation_to_use=["Direct_annot", "Orthology_annot"],
)
ct.run_ctx(ctx_db=ctx_db)
print(f"  motif_enrichment shape: {ct.motif_enrichment.shape}")

cistromes = {}
for tf_key, val in ct.cistromes.get("Region_set", {}).items():
    regions = set()
    if isinstance(val, dict):
        for layer_val in val.values():
            if hasattr(layer_val, "__iter__") and not isinstance(layer_val, str):
                regions |= set(layer_val)
    elif hasattr(val, "__iter__") and not isinstance(val, str):
        regions |= set(val)
    base_tf = re.split(r"_\(|_direct|_extended|_Orthology|_Motif_similarity", tf_key)[0]
    if base_tf and regions:
        cistromes.setdefault(base_tf, set()).update(regions)
print(f"  Cistromes: {len(cistromes)} TFs")
if TF_TO_PERTURB in cistromes:
    print(f"  {TF_TO_PERTURB} cistrome: {len(cistromes[TF_TO_PERTURB])} regions")

tf_to_motif_genes = {}
for tf, regs in cistromes.items():
    g = set()
    for reg in regs:
        g |= r2g_region_to_gene.get(reg, set())
    tf_to_motif_genes[tf] = g
print(f"  TFs with motif-proximal genes: {sum(1 for v in tf_to_motif_genes.values() if v)}")
if TF_TO_PERTURB in tf_to_motif_genes:
    print(f"  {TF_TO_PERTURB} motif-proximal genes: {len(tf_to_motif_genes[TF_TO_PERTURB])}")

# ------------------------------------------------------------------
# Step 5: TF-to-gene GBM regression (official scenicplus module)
# ------------------------------------------------------------------
log_step("Step 5: TF-to-gene GBM regression (arboreto GBM via scenicplus.TF_to_gene)")
from scenicplus.TF_to_gene import calculate_TFs_to_genes_relationships

tf_names = sorted(set(cistromes.keys()) & set(adata_raw.var_names))
for t in FORCE_TFS:
    if t in adata_raw.var_names and t not in tf_names:
        tf_names.append(t)
print(f"  TFs for GBM regression: {len(tf_names)}")

temp_dir = os.path.join(os.environ.get("TMPDIR", "/tmp"), f"scplus_tf2g_{CELL_LINE_NAME}")
os.makedirs(temp_dir, exist_ok=True)

n_cpu = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))
print(f"  n_cpu: {n_cpu}  temp_dir: {temp_dir}")

t_gbm = time.time()
tf2g = calculate_TFs_to_genes_relationships(
    df_exp_mtx=df_EXP,
    tf_names=tf_names,
    temp_dir=temp_dir,
    method="GBM",
    n_cpu=n_cpu,
    seed=SEED,
)
print(f"  GBM done in {time.time() - t_gbm:.1f}s")
print(f"  TF-to-gene shape: {tf2g.shape}")
print(f"  columns: {list(tf2g.columns)}")
print(tf2g.head())

tf2g_file = os.path.join(SCENICPLUS_OUT_DIR, f"tf2g_official_{CELL_LINE_NAME}.tsv")
tf2g.to_csv(tf2g_file, sep="\t", index=False)
print(f"  Saved: {tf2g_file}")

# ------------------------------------------------------------------
# Step 6: Build eRegulons (motif filter + positive importance + top-N)
# ------------------------------------------------------------------
log_step("Step 6: Build eRegulons")
TOP_N_PER_TF = 200

# Detect column names (arboreto + _add_correlation produces: TF, target, importance, rho, regulation)
col_map = {c.lower(): c for c in tf2g.columns}
tf_col = col_map.get("tf", "TF")
tgt_col = col_map.get("target", "target")
imp_col = col_map.get("importance", "importance")
rho_col = col_map.get("rho")  # may be None if correlation wasn't added

print(f"  tf2g column mapping: TF={tf_col}, target={tgt_col}, importance={imp_col}, rho={rho_col}")

eregulons = {}
for tf, grp in tf2g.groupby(tf_col):
    motif_genes = tf_to_motif_genes.get(tf, set())
    grp = grp.sort_values(imp_col, ascending=False).copy()
    grp["motif_hit"] = grp[tgt_col].isin(motif_genes)
    # Filter: motif support + positive importance (exclude TF itself as target)
    filt = grp[grp["motif_hit"] & (grp[imp_col] > 0) & (grp[tgt_col] != tf)]
    # No filter on the sign of rho: both directions are kept (activation and
    # repression), because SP1 is known as an activator but the regression may
    # detect secondary repression.
    filt = filt.head(TOP_N_PER_TF)
    if len(filt) >= 5:
        cols_keep = [tgt_col, imp_col, "motif_hit"]
        if rho_col and rho_col in filt.columns:
            cols_keep.append(rho_col)
        eregulons[tf] = filt[cols_keep].rename(columns={tgt_col: "target", imp_col: "importance"})

print(f"  eRegulons with >=5 motif-filtered targets: {len(eregulons)}")
if TF_TO_PERTURB in eregulons:
    sp1_er = eregulons[TF_TO_PERTURB]
    print(f"\n  === {TF_TO_PERTURB} eRegulon (OFFICIAL) ===")
    print(f"  n_targets: {len(sp1_er)}")
    print(f"  importance range: [{sp1_er['importance'].min():.4f}, {sp1_er['importance'].max():.4f}]")
    print(f"  Top 15 by importance:")
    print(sp1_er.head(15).to_string(index=False))
else:
    print(f"  WARN: {TF_TO_PERTURB} not in eregulons after filters")
    sp1_raw = tf2g[tf2g[tf_col] == TF_TO_PERTURB].sort_values(imp_col, ascending=False)
    print(f"  SP1 raw GBM (no motif filter): {len(sp1_raw)} targets, top 15:")
    print(sp1_raw.head(15))
    print("  Injecting ALL SP1 GBM targets (no motif filter) as fallback for comparison")
    fallback = sp1_raw[sp1_raw[tgt_col] != TF_TO_PERTURB].head(TOP_N_PER_TF).copy()
    fallback["motif_hit"] = False
    eregulons[TF_TO_PERTURB] = fallback[[tgt_col, imp_col, "motif_hit"]].rename(
        columns={tgt_col: "target", imp_col: "importance"}
    )

er_rows = []
for tf, df_er in eregulons.items():
    for _, row in df_er.iterrows():
        er_rows.append({
            "TF": tf, "target": row["target"],
            "importance": row["importance"],
            "motif_hit": row["motif_hit"],
        })
er_df = pd.DataFrame(er_rows)
er_file = os.path.join(SCENICPLUS_OUT_DIR, f"eregulons_official_{CELL_LINE_NAME}.tsv")
er_df.to_csv(er_file, sep="\t", index=False)
print(f"  Saved eRegulons table: {er_file}")

# ------------------------------------------------------------------
# Step 7: Simulate SP1 KO via official simulation module
# ------------------------------------------------------------------
log_step("Step 7: Simulate SP1 KO")
from scenicplus.simulation import train_gene_expression_models, simulate_perturbation

# gene_to_TF dict
gene_to_TF = {}
for tf, df_er in eregulons.items():
    for tgt in df_er["target"].values:
        gene_to_TF.setdefault(tgt, []).append(tf)

target_genes = [g for g in adata_raw.var_names if g in gene_to_TF]
print(f"  Target genes with at least one TF regulator: {len(target_genes)}")

t_train = time.time()
print(f"  Training GBM gene expression models...")
# The scenicplus default (simulation.GBM_KWARGS) is learning_rate=0.01 with
# n_estimators=5000. 200 are used here, 25 times fewer, because with 5000 the
# training of the ~2,500 regressors on this number of genes takes about 48 hours
# instead of under two (6,883 s with 200, in the log of job 6699526).
#
# The reduction affects the pilots behind the negative result, so N_ESTIMATORS
# can be set through SCPLUS_N_ESTIMATORS to sweep the value and check that the
# negative result does not depend on it. Without the environment variable the
# behaviour is identical to the published run.
N_ESTIMATORS = int(os.environ.get("SCPLUS_N_ESTIMATORS", 200))
custom_gbm_kwargs = {
    "learning_rate": 0.01,
    "n_estimators": N_ESTIMATORS,
    "max_features": 0.1,
    "random_state": SEED,
}
print(f"  n_estimators = {N_ESTIMATORS}"
      + ("" if N_ESTIMATORS == 200 else "  (SWEEP, not the published value)"))
regressors = train_gene_expression_models(
    df_EXP=df_EXP,
    gene_to_TF=gene_to_TF,
    genes=target_genes,
    regressor_type="GBM",
    regressor_kwargs=custom_gbm_kwargs,
)
print(f"  Trained {len(regressors)} regressors in {time.time() - t_train:.1f}s")

# Simulate SP1 -> 0 on control cells only
ctrl_mask = adata_raw.obs["is_control"].values
df_EXP_ctrl = df_EXP.loc[adata_raw.obs_names[ctrl_mask]]
print(f"  Control cells for simulation: {len(df_EXP_ctrl)}")

perturbation = {TF_TO_PERTURB: 0.0}
print(f"  Running simulate_perturbation (n_iter=3)...")
t_sim = time.time()
perturbed = simulate_perturbation(
    df_EXP=df_EXP_ctrl,
    perturbation=perturbation,
    keep_intermediate=False,
    n_iter=3,
    regressors=regressors,
)
print(f"  Simulation done in {time.time() - t_sim:.1f}s. shape: {perturbed.shape}")

# delta_mean = mean(perturbed) - mean(original)
orig_mean = df_EXP_ctrl.mean(axis=0)
pert_mean = perturbed.mean(axis=0)
common = [g for g in df_EXP_ctrl.columns if g in pert_mean.index]
delta = pert_mean.loc[common] - orig_mean.loc[common]

sig = pd.DataFrame({
    "gene": adata_raw.var_names.tolist(),
    "delta_mean": [float(delta.get(g, 0.0)) for g in adata_raw.var_names],
})
sig = sig.sort_values("delta_mean").reset_index(drop=True)

sig_file = os.path.join(SCENICPLUS_OUT_DIR, f"{TF_TO_PERTURB.lower()}_ko_signature_scenicplus_official.csv")
sig.to_csv(sig_file, index=False)
print(f"\n  Signature saved: {sig_file}")
print(f"  shape: {sig.shape}")
n_up = int((sig["delta_mean"] > 0.01).sum())
n_down = int((sig["delta_mean"] < -0.01).sum())
print(f"  Up (>0.01): {n_up}  Down (<-0.01): {n_down}")
print(f"  SP1 delta: {float(sig.loc[sig['gene'] == TF_TO_PERTURB, 'delta_mean'].iloc[0]):.4f}")
print(f"  Top 10 DOWN:\n{sig.head(10).to_string(index=False)}")
print(f"\n  Top 10 UP:\n{sig.tail(10).to_string(index=False)}")

# ------------------------------------------------------------------
# Step 8: Overlap test vs canonical SP1 sources
# ------------------------------------------------------------------
log_step("Step 8: Overlap test vs canonical SP1")

# SP1 eRegulon gene set (targets of SP1 in the regulon built above)
sp1_targets_new = set(eregulons.get(TF_TO_PERTURB, pd.DataFrame({"target": []}))["target"].tolist())
print(f"  SCENIC+ official SP1 regulon: {len(sp1_targets_new)} targets")

# Universe = HVG + standard (approx 20k protein-coding)
UNIVERSE_N = 20000
regulon_genes_in_universe = sp1_targets_new

# Canonical source 1: TRRUST v2
print(f"\n  --- TRRUST v2 ---")
trrust_url = "https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv"
trrust_local = os.path.join(SCENICPLUS_OUT_DIR, "trrust_rawdata.human.tsv")
if not os.path.isfile(trrust_local):
    import urllib.request
    try:
        urllib.request.urlretrieve(trrust_url, trrust_local)
    except Exception as e:
        print(f"    TRRUST download failed: {e}")
trrust_sp1 = set()
if os.path.isfile(trrust_local):
    trrust = pd.read_csv(trrust_local, sep="\t", header=None,
                         names=["TF", "target", "mode", "ref"])
    trrust_sp1 = set(trrust[trrust["TF"] == "SP1"]["target"])
    print(f"    TRRUST SP1 canonical targets: {len(trrust_sp1)}")

# Canonical source 2: CollecTRI, through decoupler or, failing that, the OmniPath API
print(f"\n  --- CollecTRI ---")
collectri_url = "https://raw.githubusercontent.com/saezlab/pypath-omnipath/main/pypath/data/collectri.tsv"
collectri_local = os.path.join(SCENICPLUS_OUT_DIR, "collectri.tsv")
collectri_sp1 = set()
# decoupler's get_collectri if available, else the OmniPath API
try:
    import decoupler as dc
    col_net = dc.get_collectri(organism="human")
    collectri_sp1 = set(col_net[col_net["source"] == "SP1"]["target"])
    print(f"    CollecTRI SP1 targets (via decoupler): {len(collectri_sp1)}")
except Exception as e:
    print(f"    decoupler.get_collectri failed: {e}")
    # Fallback: direct download from saezlab's omnipath
    try:
        import urllib.request
        omni_url = "https://omnipathdb.org/interactions?fields=sources,references&genesymbols=1&organisms=9606&resources=CollecTRI&license=academic"
        with urllib.request.urlopen(omni_url, timeout=30) as r:
            data = r.read().decode()
        from io import StringIO
        col_net = pd.read_csv(StringIO(data), sep="\t")
        if "source_genesymbol" in col_net.columns:
            collectri_sp1 = set(col_net[col_net["source_genesymbol"] == "SP1"]["target_genesymbol"])
        print(f"    CollecTRI SP1 targets (via omnipath API): {len(collectri_sp1)}")
    except Exception as e2:
        print(f"    omnipath fallback failed: {e2}")

# Canonical source 3: ENCODE+ChEA consensus (via Enrichr's libraries)
print(f"\n  --- ENCODE+ChEA consensus (Enrichr) ---")
chea_url = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X"
chea_sp1 = set()
try:
    import urllib.request
    with urllib.request.urlopen(chea_url, timeout=60) as r:
        chea_raw = r.read().decode()
    for line in chea_raw.strip().split("\n"):
        parts = line.split("\t")
        if parts[0].startswith("SP1 "):  # match "SP1 human ENCODE" format
            chea_sp1 = set(g.split(",")[0] for g in parts[2:] if g)
            break
    print(f"    ENCODE+ChEA SP1 consensus targets: {len(chea_sp1)}")
except Exception as e:
    print(f"    ENCODE+ChEA download failed: {e}")

# Canonical source 4: TRANSFAC / JASPAR predictions from Enrichr
print(f"\n  --- TRANSFAC and JASPAR PWMs (Enrichr) ---")
trans_url = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TRANSFAC_and_JASPAR_PWMs"
trans_sp1 = set()
try:
    with urllib.request.urlopen(trans_url, timeout=60) as r:
        trans_raw = r.read().decode()
    for line in trans_raw.strip().split("\n"):
        parts = line.split("\t")
        if parts[0].startswith("SP1 "):
            trans_sp1 |= set(g.split(",")[0] for g in parts[2:] if g)
    print(f"    TRANSFAC+JASPAR SP1 targets: {len(trans_sp1)}")
except Exception as e:
    print(f"    TRANSFAC download failed: {e}")


def overlap_stats(A, B, universe_n=UNIVERSE_N):
    """Overlap + hypergeometric p-value + fold enrichment vs random."""
    A = set(A); B = set(B)
    inter = A & B
    n_inter = len(inter)
    expected = len(A) * len(B) / universe_n
    fold = n_inter / expected if expected > 0 else 0.0
    # Hypergeometric: k success in n draws from M successes in N population
    # scipy.stats.hypergeom: (M=universe_n, n=|A|, N=|B|), sf(k-1) = P(>=k)
    p = stats.hypergeom.sf(n_inter - 1, universe_n, len(A), len(B)) if len(A) > 0 and len(B) > 0 else 1.0
    pct_canonical = n_inter / len(B) if len(B) > 0 else 0.0
    pct_regulon = n_inter / len(A) if len(A) > 0 else 0.0
    return {
        "overlap": n_inter, "regulon_size": len(A), "canonical_size": len(B),
        "pct_canonical": pct_canonical, "pct_regulon": pct_regulon,
        "expected_random": expected, "fold_vs_random": fold,
        "hypergeom_p": p,
    }


print(f"\n  === OVERLAP RESULTS ===")
rows = []
for name, canonical in [
    ("TRRUST_v2", trrust_sp1),
    ("CollecTRI", collectri_sp1),
    ("ENCODE_ChEA", chea_sp1),
    ("TRANSFAC_JASPAR", trans_sp1),
]:
    if len(canonical) == 0:
        print(f"    {name}: SKIPPED (source unavailable)")
        continue
    stat = overlap_stats(sp1_targets_new, canonical)
    stat["source"] = name
    rows.append(stat)
    print(f"    {name}: overlap={stat['overlap']}/{stat['canonical_size']} "
          f"({100 * stat['pct_canonical']:.1f}% of canonical), "
          f"fold={stat['fold_vs_random']:.2f}x, "
          f"p={stat['hypergeom_p']:.2e}")

ov_df = pd.DataFrame(rows)[
    ["source", "regulon_size", "canonical_size", "overlap",
     "pct_canonical", "pct_regulon", "expected_random", "fold_vs_random", "hypergeom_p"]
] if rows else pd.DataFrame()
ov_file = os.path.join(SCENICPLUS_OUT_DIR, f"overlap_test_official_{CELL_LINE_NAME}.tsv")
ov_df.to_csv(ov_file, sep="\t", index=False)
print(f"\n  Saved overlap test: {ov_file}")

# Also run a top-20 version (most important targets only)
if TF_TO_PERTURB in eregulons and len(eregulons[TF_TO_PERTURB]) >= 20:
    top20 = set(eregulons[TF_TO_PERTURB].head(20)["target"].tolist())
    print(f"\n  === TOP-20 OVERLAP RESULTS ===")
    rows20 = []
    for name, canonical in [
        ("TRRUST_v2", trrust_sp1),
        ("CollecTRI", collectri_sp1),
        ("ENCODE_ChEA", chea_sp1),
        ("TRANSFAC_JASPAR", trans_sp1),
    ]:
        if len(canonical) == 0:
            continue
        stat = overlap_stats(top20, canonical)
        stat["source"] = name + "_top20"
        rows20.append(stat)
        print(f"    {name} (top20): overlap={stat['overlap']}/{stat['canonical_size']} "
              f"({100 * stat['pct_canonical']:.1f}% of canonical), "
              f"fold={stat['fold_vs_random']:.2f}x, "
              f"p={stat['hypergeom_p']:.2e}")
    if rows20:
        ov20 = pd.DataFrame(rows20)[
            ["source", "regulon_size", "canonical_size", "overlap",
             "pct_canonical", "pct_regulon", "expected_random", "fold_vs_random", "hypergeom_p"]
        ]
        ov20_file = os.path.join(SCENICPLUS_OUT_DIR, f"overlap_test_official_{CELL_LINE_NAME}_top20.tsv")
        ov20.to_csv(ov20_file, sep="\t", index=False)
        print(f"  Saved top-20 overlap: {ov20_file}")

# ------------------------------------------------------------------
# Step 9: Save pickle container
# ------------------------------------------------------------------
log_step("Step 9: Save pickle")
container = {
    "cell_line": CELL_LINE_NAME,
    "tf_to_perturb": TF_TO_PERTURB,
    "n_hvg": int(adata_raw.shape[1]),
    "n_cells_used": int(adata_raw.shape[0]),
    "n_control_cells": int(ctrl_mask.sum()),
    "n_tfs_with_regulon": len(eregulons),
    "sp1_regulon_size": len(eregulons.get(TF_TO_PERTURB, [])),
    "sp1_top20": list(top20) if TF_TO_PERTURB in eregulons and len(eregulons[TF_TO_PERTURB]) >= 20 else [],
    "eregulons": {tf: df.to_dict("records") for tf, df in eregulons.items()},
    "signature_file": sig_file,
    "overlap_file": ov_file,
    "seed": SEED,
    "proximal_kb": PROXIMAL_KB,
    "top_n_per_tf": TOP_N_PER_TF,
    "scenic_plus_version": "1.0a2 (official modules: TF_to_gene, simulation)",
}
pkl_file = os.path.join(SCENICPLUS_OUT_DIR, f"scplus_obj_official_{CELL_LINE_NAME}.pkl")
with open(pkl_file, "wb") as fh:
    pickle.dump(container, fh)
print(f"  Saved pickle: {pkl_file}")

t_total = time.time() - t_start
print(f"\n{'=' * 70}")
print(f"DONE ({CELL_LINE_NAME}) in {t_total:.1f}s ({t_total / 60:.1f} min)")
print(f"{'=' * 70}", flush=True)
