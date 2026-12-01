"""Extended overlap tests: sensitivity to regulon size cap."""
import os

# Same paths as overlap_test_official.py, relative to the repository root: this
# script produces the two figures of the extended regulon quoted in the
# manuscript (2,889 targets, 22.67%), from the versioned results directory.
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results", "scenicplus_official")
CACHE = os.environ.get("CANONICAL_CACHE", os.path.join(ROOT, ".cache", "canonical"))
os.makedirs(CACHE, exist_ok=True)

# Versioned snapshot of three of the four collections (snapshots/). The fourth,
# TRANSFAC/JASPAR, is not redistributed: overlap_test_official.py downloads it
# into the cache, and its hash is checked.
import hashlib
import shutil
SNAPSHOT = os.path.join(ROOT, "snapshots", "canonical_2026-04-22")
SHA_FILE = os.path.join(ROOT, "docs", "canonical_snapshot_2026-04-22.sha256")
if os.path.isdir(SNAPSHOT):
    for _f in os.listdir(SNAPSHOT):
        if _f.endswith((".tsv", ".txt")) and not os.path.isfile(os.path.join(CACHE, _f)):
            shutil.copyfile(os.path.join(SNAPSHOT, _f), os.path.join(CACHE, _f))


def check_snapshot(path):
    """Report whether the file used is the one that produced the published figures."""
    name = os.path.basename(path)
    pub = {}
    if os.path.isfile(SHA_FILE):
        for line in open(SHA_FILE, encoding="utf-8"):
            parts = line.split()
            if len(parts) == 2:
                pub[parts[1].lstrip("*")] = parts[0]
    if name not in pub or not os.path.isfile(path):
        return
    h = hashlib.sha256(open(path, "rb").read()).hexdigest()
    verdict = ("identical to the snapshot of 2026-04-22" if h == pub[name]
               else "DIFFERS from the snapshot of 2026-04-22, published figures may not reproduce")
    print(f"  {name}: {verdict}")
TF2G = os.environ.get("TF2G_A549", os.path.join(RES, "tf2g_official_A549.tsv"))
OUT_FILE = os.path.join(RES, "overlap_sensitivity_A549.tsv")

import pandas as pd
import numpy as np
from scipy import stats

tf2g = pd.read_csv(TF2G, sep="\t")
print("Canonical collections used, against the published snapshot:")
for _f in ("trrust_rawdata.human.tsv", "collectri_sp1.tsv", "enrichr_ENCODE_ChEA.txt", "enrichr_TRANSFAC_JASPAR.txt"):
    check_snapshot(os.path.join(CACHE, _f))
print(f"Full tf2g: {tf2g.shape}")
print(f"Columns: {list(tf2g.columns)}")

sp1_raw = tf2g[tf2g["TF"] == "SP1"].sort_values("importance", ascending=False)
print(f"\nSP1 raw GBM: {len(sp1_raw)} edges (no motif filter)")
print(f"importance range: [{sp1_raw['importance'].min():.4f}, {sp1_raw['importance'].max():.4f}]")
print(f"top 20:")
print(sp1_raw.head(20))
# Count those with importance > 0
print(f"\nimportance > 0: {(sp1_raw['importance'] > 0).sum()}")
print(f"importance > 1: {(sp1_raw['importance'] > 1).sum()}")
print(f"importance > 0.1: {(sp1_raw['importance'] > 0.1).sum()}")


# Load canonical sources (already cached)
trrust = pd.read_csv(os.path.join(CACHE, "trrust_rawdata.human.tsv"), sep="\t", header=None,
                     names=["TF", "target", "mode", "ref"])
trrust_sp1 = set(trrust[trrust["TF"] == "SP1"]["target"])

chea_sp1 = set()
with open(os.path.join(CACHE, "enrichr_ENCODE_ChEA.txt")) as fh:
    for line in fh:
        parts = line.strip().split("\t")
        if parts[0].startswith("SP1 "):
            chea_sp1 |= set(g.split(",")[0] for g in parts[2:] if g)

collectri = pd.read_csv(os.path.join(CACHE, "collectri_sp1.tsv"), sep="\t")
src = "source_genesymbol" if "source_genesymbol" in collectri.columns else "source"
tgt = "target_genesymbol" if "target_genesymbol" in collectri.columns else "target"
collectri_sp1 = set(collectri[collectri[src] == "SP1"][tgt])

trans_sp1 = set()
with open(os.path.join(CACHE, "enrichr_TRANSFAC_JASPAR.txt")) as fh:
    for line in fh:
        parts = line.strip().split("\t")
        if parts[0].startswith("SP1 "):
            trans_sp1 |= set(g.split(",")[0] for g in parts[2:] if g)

UNIVERSE_N = 20000


def ov(A, B, name):
    A = set(A); B = set(B)
    inter = A & B
    n_inter = len(inter)
    exp = len(A) * len(B) / UNIVERSE_N
    fold = n_inter / exp if exp > 0 else 0.0
    p = stats.hypergeom.sf(n_inter - 1, UNIVERSE_N, len(A), len(B)) if len(A) > 0 and len(B) > 0 else 1.0
    return {"test": name, "regulon": len(A), "canonical": len(B), "overlap": n_inter,
            "pct_canon": round(100 * n_inter / len(B), 2) if len(B) > 0 else 0,
            "fold": round(fold, 2), "p": round(p, 4)}


print("\n\nSENSITIVITY TO REGULON SIZE (no motif filter, pure GBM ranking)")
print("=" * 100)
sources = [("TRRUST_472", trrust_sp1), ("CollecTRI_1335", collectri_sp1),
           ("ChEA_707", chea_sp1), ("TRANSFAC_3133", trans_sp1)]

rows = []
for k in [20, 50, 100, 200, 500, 1000, 2000, len(sp1_raw)]:
    top_k = set(sp1_raw.head(k)["target"].tolist())
    for src_name, canon in sources:
        r = ov(top_k, canon, f"SP1_top{k}_vs_{src_name}")
        rows.append(r)

df = pd.DataFrame(rows)
print(df.to_string(index=False))
df.to_csv(OUT_FILE, sep="\t", index=False)

# Null floor of the overlap test: random sets of 200 genes instead of the GBM
# ranking.
print("\n\nNULL FLOOR (random 200 genes x 1000 permutations)")
np.random.seed(42)
# Use universe of HVG genes (3009 from the pipeline) since regulon is drawn from there
universe_genes = set(tf2g["target"].unique())
print(f"  Gene universe used: {len(universe_genes)} targets")
for src_name, canon in sources:
    overlaps = []
    for _ in range(1000):
        rand_reg = set(np.random.choice(list(universe_genes), 200, replace=False))
        overlaps.append(len(rand_reg & canon))
    mean_ov = np.mean(overlaps)
    p95 = np.percentile(overlaps, 95)
    print(f"  Random 200 vs {src_name}: mean overlap={mean_ov:.2f}, p95={p95:.0f}")
