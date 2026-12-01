"""
config.py: shared configuration of the CellOracle and SCENIC+ pipelines.

The pipeline scripts import their settings from here at the top. Paths,
versions, seeds, hyperparameters and thresholds live here so that every
script uses the same values.

The cell line is set with the environment variable CELL_LINE_NAME (keys in
CELL_LINE_MAP) and defaults to A549 when unset or empty. The cross-line runs
set CELL_LINE_NAME=H460 or SW480 before running the pipeline. The output
directory is isolated per cell line under OUT_DIR_BASE/r2/<cell_name>/ so
that simultaneous jobs do not collide.
"""
import os

# ── Reproducibility ────────────────────────────────────────────────────
SEED = 20260418

# ── Cell line catalog (Tahoe-100M subset) ──────────────────────────────
# keys: short name used in env var, values: (cellosaurus_id, tissue)
CELL_LINE_MAP = {
    "A549":     ("CVCL_0023", "Lung"),
    "H460":     ("CVCL_0459", "Lung"),
    "NCIH460":  ("CVCL_0459", "Lung"),
    "SW480":    ("CVCL_0546", "Bowel"),
    # SCENIC+ lines (ENCODE ATAC-seq available)
    "PANC1":    ("CVCL_0480", "Pancreas"),
    "PANC-1":   ("CVCL_0480", "Pancreas"),
    "HEPG2C3A": ("CVCL_1098", "Liver"),
    "HEPG2":    ("CVCL_1098", "Liver"),
    # K562 is not in Tahoe-100M. The scRNA-seq baseline is the non-targeting
    # controls of the Replogle 2022 K562 gwps screen, extracted by
    # 01_extract_replogle_k562.py, so that the prediction is validated against
    # the Replogle SP1 CRISPRi knockout in the same cell line.
    "K562":     ("CVCL_0004", "Leukemia"),
}

# Resolve cell line from env or default (empty string also falls back to A549)
_CELL_LINE_NAME = (os.environ.get("CELL_LINE_NAME") or "A549").upper()
if _CELL_LINE_NAME not in CELL_LINE_MAP:
    raise ValueError(
        f"Unknown CELL_LINE_NAME='{_CELL_LINE_NAME}'. "
        f"Valid options: {list(CELL_LINE_MAP.keys())}"
    )
TARGET_CELL_LINE, TARGET_TISSUE = CELL_LINE_MAP[_CELL_LINE_NAME]
CELL_LINE_NAME = _CELL_LINE_NAME  # canonical name exported

# ── Dataset and paths (CESGA) ──────────────────────────────────────────
LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
TAHOE_DIR = os.path.join(LUSTRE, "tahoe-100m")
OUT_DIR_BASE = os.path.join(LUSTRE, "grn_limits")

# One output subdirectory per cell line: OUT_DIR_BASE/r2/<line>/.
OUT_DIR = os.path.join(OUT_DIR_BASE, "r2", _CELL_LINE_NAME)

TAHOE_DATA = os.path.join(TAHOE_DIR, "data")
TAHOE_META = os.path.join(TAHOE_DIR, "metadata")

# Dataset version fingerprint (compute at load with sha256 of gene_metadata.parquet)
DATASET_VERSION_FILE = os.path.join(TAHOE_META, "gene_metadata.parquet")

# ── Biology ────────────────────────────────────────────────────────────
TF_TO_PERTURB = "SP1"

# TFs forced into HVG (priority list)
FORCE_TFS = ["SP1", "KLF5", "TP53", "SRSF2", "SPI1", "HIF1A", "KLF8", "E2F1", "DNMT3A"]

# ── CellOracle hyperparameters ─────────────────────────────────────────
ALPHA_RIDGE = 10
N_PROPAGATION = 3
N_TOP_HVG = 3000
LEIDEN_RESOLUTION = 0.5
KNN_K = 30

# ── Statistics ─────────────────────────────────────────────────────────
N_PERMUTATIONS = 1000
MIN_N_CELLS_PER_DRUG = 100
FDR_ALPHA = 0.1
NORMALIZE_TARGET_SUM = 1e4

# ── Subsampling caps per drug (Bernoulli with SEED, reproducible) ──────
# H460 and SW480 have ~377 drugs with n>=100. A cap of 3000 cells per drug
# gives ~1.2M cells in total and a peak RSS of 94 GB, which runs out of
# memory at the end of pass 2 of 01_extract_a549.py.
# The caps below target ~150-200k cells in total, to fit in 96 GB with margin.
# Statistical power: 500 cells per drug gives CV < 5% on mean delta,
# plenty for drugs_vs_KO correlations that only need mean(drug) - mean(DMSO).
# Set any to None to disable the cap.
MAX_CELLS_DMSO = 20000
MAX_CELLS_PLICAMYCIN = None   # keep all, primary comparator (~15k per line)
MAX_CELLS_OTHER_DRUG = 500

# ── Success criteria thresholds ────────────────────────────────────────
# Criterion 1: specificity relative to non-SP1 drug pool
SPECIFICITY_TOP_PCT = 0.10  # Plicamycin must rank in the top 10%
SPECIFICITY_AMBIGUOUS_PCT = 0.20  # between 10% and 20% = ambiguous

# Criterion 2: gene-set overlap
TOP_N_CELLORACLE = 100
TOP_N_REAL_DRUG = 30
OVERLAP_FRACTION_THRESHOLD = 0.30
OVERLAP_HYPERGEOM_ALPHA = 0.01

# Criterion 3: reproducibility of top targets
TOP5_CO_TARGETS_REQUIRED = 3
LOG2FC_THRESHOLD = 0.10
TARGET_DE_FDR = 0.10

# ── Output file naming ─────────────────────────────────────────────────
H5AD_MASTER = os.path.join(OUT_DIR, f"tahoe_{TARGET_CELL_LINE}_master.h5ad")
SIGNATURE_FILE = os.path.join(OUT_DIR, f"{TF_TO_PERTURB.lower()}_ko_signature.csv")
DRUGS_VS_KO_FILE = os.path.join(OUT_DIR, f"{TF_TO_PERTURB.lower()}_ko_vs_real_drugs.csv")
PLICAMYCIN_COMPARISON_FILE = os.path.join(OUT_DIR, f"{TF_TO_PERTURB.lower()}_ko_vs_plicamycin.csv")
DRUG_ANNOTATION_FILE = os.path.join(OUT_DIR, "drug_annotation.csv")
GENE_OVERLAP_FILE = os.path.join(OUT_DIR, "gene_overlap_plicamycin.csv")
ORACLE_FILE = os.path.join(OUT_DIR, f"oracle_{TARGET_CELL_LINE}.celloracle.oracle")
LINKS_FILE = os.path.join(OUT_DIR, f"links_{TARGET_CELL_LINE}.celloracle.links")
# Per-line verdict written by 07_verdict.py (verdict.md for every line).
if _CELL_LINE_NAME == "A549":
    VERDICT_FILE = os.path.join(OUT_DIR, "verdict.md")
else:
    VERDICT_FILE = os.path.join(OUT_DIR, "verdict.md")
REQUIREMENTS_LOCK = os.path.join(OUT_DIR, "requirements.lock.txt")

# ── SCENIC+ pilot paths ─────────────────────────────────────────────────
# Data lives in $LUSTRE/scenic-plus/data/ after transfer from the download machine.
SCENICPLUS_DATA_DIR = os.path.join(LUSTRE, "scenic-plus", "data")
ATAC_PEAKS_DIR = os.path.join(SCENICPLUS_DATA_DIR, "atac_encode")
CISTARGET_DB_DIR = os.path.join(SCENICPLUS_DATA_DIR, "cistarget_db")
CISTARGET_RANKINGS_REGIONS = os.path.join(
    CISTARGET_DB_DIR, "hg38_screen_v10_clust.regions_vs_motifs.rankings.feather"
)
CISTARGET_SCORES_REGIONS = os.path.join(
    CISTARGET_DB_DIR, "hg38_screen_v10_clust.regions_vs_motifs.scores.feather"
)

# TSS BED and GENCODE v44 GTF: shared by every cell line, under
# SCENICPLUS_DATA_DIR. 02_scenic_plus_official.py builds them if missing
# (downloads the GENCODE GTF and parses the TSS), and uses a per-line copy
# under SCENICPLUS_OUT_DIR if one exists and the shared file does not.
GENCODE_TSS_BED = os.path.join(SCENICPLUS_DATA_DIR, "gencode_v44_tss.bed")
GENCODE_GTF_GZ = os.path.join(SCENICPLUS_DATA_DIR, "gencode.v44.basic.gtf.gz")
GENCODE_GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz"

# ATAC ENCODE peaks per cell line (consensus IDR pooled file).
# Map: CELL_LINE_NAME -> list of BED.gz files (replicates / variants of IDR).
# HepG2/C3A uses the ATAC-seq peaks of the parental HepG2 line.
ATAC_PEAKS_BY_LINE = {
    "A549":   ["ENCFF795ASF.bed.gz"],   # IDR pooled (2.9 MB)
    "PANC-1": ["ENCFF182SSP.bed.gz"],   # IDR pooled (5.2 MB)
    # HepG2: ENCFF080WLT (the pooled file) returns 404 in ENCODE (deprecated).
    # ENCFF518WNZ (5.1 MB, alternative IDR) is a valid released file.
    "HEPG2C3A": ["ENCFF518WNZ.bed.gz"],
    # K562 IDR thresholded peaks (ENCODE search 2026-04-29, 4.2 MB, 181k peaks)
    "K562":     ["ENCFF948AFM.bed.gz"],
    # Aliases for common naming variants
    "PANC1":  ["ENCFF182SSP.bed.gz"],
    "HEPG2":  ["ENCFF518WNZ.bed.gz"],
}

SCENICPLUS_OUT_DIR = os.path.join(OUT_DIR, "scenic_plus")
SCENICPLUS_MUDATA_FILE = os.path.join(
    SCENICPLUS_OUT_DIR, f"scplus_{TARGET_CELL_LINE}.h5mu"
)
SCENICPLUS_SIGNATURE_FILE = os.path.join(
    SCENICPLUS_OUT_DIR, f"{TF_TO_PERTURB.lower()}_ko_signature_scenicplus.csv"
)


def log_config():
    """Print config summary. Call at top of every script."""
    print("=" * 70)
    print("CONFIG")
    print("=" * 70)
    print(f"  CELL_LINE_NAME:    {CELL_LINE_NAME}")
    print(f"  TARGET_CELL_LINE:  {TARGET_CELL_LINE} ({TARGET_TISSUE})")
    print(f"  TF_TO_PERTURB:     {TF_TO_PERTURB}")
    print(f"  SEED:              {SEED}")
    print(f"  TAHOE_DIR:         {TAHOE_DIR}")
    print(f"  OUT_DIR:           {OUT_DIR}")
    print(f"  ALPHA_RIDGE:       {ALPHA_RIDGE}")
    print(f"  N_PROPAGATION:     {N_PROPAGATION}")
    print(f"  N_TOP_HVG:         {N_TOP_HVG}")
    print(f"  MIN_N_CELLS:       {MIN_N_CELLS_PER_DRUG}")
    print(f"  N_PERMUTATIONS:    {N_PERMUTATIONS}")
    print(f"  FDR_ALPHA:         {FDR_ALPHA}")
    print("=" * 70, flush=True)
