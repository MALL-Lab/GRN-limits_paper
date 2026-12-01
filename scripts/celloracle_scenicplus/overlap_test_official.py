"""Run overlap test of SCENIC+ official SP1 regulon vs canonical sources."""
import os
import pandas as pd
import numpy as np
from scipy import stats
import urllib.request
import io


# Paths, relative to the repository root. The input eRegulon is the versioned
# results/scenicplus_official/eregulons_official_A549.tsv (EREGULONS_A549
# overrides it), and the four pilot 2 figures quoted in the manuscript are
# written next to it.
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RES = os.path.join(ROOT, "results", "scenicplus_official")

# The four canonical collections are third-party resources, cached outside the
# source tree. CANONICAL_CACHE points to an existing copy. Reproducing the
# published figures REQUIRES the versions downloaded on 22 April 2026, because
# these databases are updated in place.
CACHE = os.environ.get("CANONICAL_CACHE", os.path.join(ROOT, ".cache", "canonical"))
os.makedirs(CACHE, exist_ok=True)

# Versioned snapshot of three of the four collections (snapshots/). The fourth,
# TRANSFAC/JASPAR, is not redistributed: it is downloaded and its hash checked.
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

eregulons_file = os.environ.get(
    "EREGULONS_A549", os.path.join(RES, "eregulons_official_A549.tsv"))
OUT_FILE = os.path.join(RES, "overlap_test_official_A549.tsv")
UNIVERSE_N = 20000  # protein-coding genes approximation

er = pd.read_csv(eregulons_file, sep="\t")
print(f"Loaded eRegulons: {er.shape}")
print(f"TFs: {er['TF'].nunique()}")
print(f"TF counts:\n{er['TF'].value_counts()}")

# SP1 regulon
sp1_reg = er[er["TF"] == "SP1"]
sp1_targets_all = set(sp1_reg["target"])
sp1_top20 = set(sp1_reg.sort_values("importance", ascending=False).head(20)["target"])
sp1_top50 = set(sp1_reg.sort_values("importance", ascending=False).head(50)["target"])
print(f"\nSP1 regulon: {len(sp1_reg)} targets")
print(f"  Top 20 importance: {sorted(sp1_top20)}")


def overlap_stats(A, B, universe_n=UNIVERSE_N, name=""):
    A = set(A); B = set(B)
    inter = A & B
    n_inter = len(inter)
    expected = len(A) * len(B) / universe_n if universe_n > 0 else 0.0
    fold = n_inter / expected if expected > 0 else 0.0
    p = stats.hypergeom.sf(n_inter - 1, universe_n, len(A), len(B)) if len(A) > 0 and len(B) > 0 else 1.0
    pct_canon = n_inter / len(B) if len(B) > 0 else 0.0
    pct_reg = n_inter / len(A) if len(A) > 0 else 0.0
    return {
        "comparison": name,
        "regulon_size": len(A), "canonical_size": len(B),
        "overlap": n_inter,
        "pct_canonical": round(100 * pct_canon, 2),
        "pct_regulon": round(100 * pct_reg, 2),
        "expected_random": round(expected, 2),
        "fold_vs_random": round(fold, 2),
        "hypergeom_p": p,
    }


# ----- Canonical sources -----

# TRRUST v2
print("\n--- TRRUST v2 ---")
trrust_url = "https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv"
trrust_local = os.path.join(CACHE, "trrust_rawdata.human.tsv")
if not os.path.isfile(trrust_local):
    try:
        urllib.request.urlretrieve(trrust_url, trrust_local)
    except Exception as e:
        print(f"TRRUST download failed: {e}")

trrust_sp1 = set()
if os.path.isfile(trrust_local):
    trrust = pd.read_csv(trrust_local, sep="\t", header=None,
                         names=["TF", "target", "mode", "ref"])
    trrust_sp1 = set(trrust[trrust["TF"] == "SP1"]["target"])
    print(f"  TRRUST SP1 canonical targets: {len(trrust_sp1)}")

# ENCODE+ChEA consensus via Enrichr
print("\n--- ENCODE+ChEA Consensus (Enrichr) ---")
chea_url = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X"
chea_local = os.path.join(CACHE, "enrichr_ENCODE_ChEA.txt")
if not os.path.isfile(chea_local):
    try:
        with urllib.request.urlopen(chea_url, timeout=60) as r:
            with open(chea_local, "w", encoding="utf-8") as fh:
                fh.write(r.read().decode())
    except Exception as e:
        print(f"  ChEA download failed: {e}")

chea_sp1 = set()
if os.path.isfile(chea_local):
    with open(chea_local) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if parts[0].startswith("SP1 "):
                chea_sp1 |= set(g.split(",")[0] for g in parts[2:] if g)
    print(f"  ENCODE+ChEA SP1 consensus targets: {len(chea_sp1)}")

# TRANSFAC/JASPAR PWMs via Enrichr
print("\n--- TRANSFAC and JASPAR PWMs (Enrichr) ---")
trans_url = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TRANSFAC_and_JASPAR_PWMs"
trans_local = os.path.join(CACHE, "enrichr_TRANSFAC_JASPAR.txt")
if not os.path.isfile(trans_local):
    try:
        with urllib.request.urlopen(trans_url, timeout=60) as r:
            with open(trans_local, "w", encoding="utf-8") as fh:
                fh.write(r.read().decode())
    except Exception as e:
        print(f"  TRANSFAC download failed: {e}")

trans_sp1 = set()
if os.path.isfile(trans_local):
    with open(trans_local) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if parts[0].startswith("SP1 "):
                trans_sp1 |= set(g.split(",")[0] for g in parts[2:] if g)
    print(f"  TRANSFAC+JASPAR SP1 targets: {len(trans_sp1)}")

# CollecTRI via OmniPath
print("\n--- CollecTRI (OmniPath) ---")
collectri_local = os.path.join(CACHE, "collectri_sp1.tsv")
collectri_sp1 = set()
if not os.path.isfile(collectri_local):
    try:
        url = "https://omnipathdb.org/interactions?fields=sources,references&genesymbols=1&organisms=9606&resources=CollecTRI&license=academic"
        with urllib.request.urlopen(url, timeout=60) as r:
            text = r.read().decode()
        col_net = pd.read_csv(io.StringIO(text), sep="\t")
        col_net.to_csv(collectri_local, sep="\t", index=False)
    except Exception as e:
        print(f"  OmniPath download failed: {e}")

if os.path.isfile(collectri_local):
    col_net = pd.read_csv(collectri_local, sep="\t")
    src_col = "source_genesymbol" if "source_genesymbol" in col_net.columns else col_net.columns[0]
    tgt_col = "target_genesymbol" if "target_genesymbol" in col_net.columns else col_net.columns[1]
    collectri_sp1 = set(col_net[col_net[src_col] == "SP1"][tgt_col])
    print(f"  CollecTRI SP1 targets: {len(collectri_sp1)}")

# ----- Overlap tests -----
print("\n" + "=" * 80)
print("\nCanonical collections used, against the published snapshot:")
for _p in (trrust_local, collectri_local, chea_local, trans_local):
    check_snapshot(_p)

print("OVERLAP TEST: SCENIC+ official SP1 regulon (A549) vs canonical sources")
print("=" * 80)

sources = [
    ("TRRUST_v2", trrust_sp1),
    ("CollecTRI", collectri_sp1),
    ("ENCODE_ChEA", chea_sp1),
    ("TRANSFAC_JASPAR", trans_sp1),
]

# An empty source aborts the script: the manuscript quotes one figure per
# source, and a network failure would otherwise drop a row without notice.
empty_sources = [n for n, c in sources if len(c) == 0]
if empty_sources:
    raise SystemExit(
        "ERROR: no targets for " + ", ".join(empty_sources) + ". This is usually a "
        "download failure. The partial table is NOT written: the manuscript "
        "quotes one figure per source, and a table with missing rows cannot be "
        "told apart from one in which that source gave zero. Cache: " + CACHE)

rows_all = []
for name, canonical in sources:
    # Full regulon (200 targets)
    s = overlap_stats(sp1_targets_all, canonical, name=f"{name}_full200")
    rows_all.append(s)
    # Top-20
    s20 = overlap_stats(sp1_top20, canonical, name=f"{name}_top20")
    rows_all.append(s20)
    # Top-50
    s50 = overlap_stats(sp1_top50, canonical, name=f"{name}_top50")
    rows_all.append(s50)

df_overlap = pd.DataFrame(rows_all)
print()
print(df_overlap.to_string(index=False))
df_overlap.to_csv(OUT_FILE, sep="\t", index=False)
print(f"\nSaved: {OUT_FILE}")

# Print summary verdict
print("\n" + "=" * 80)
print("VERDICT SUMMARY")
print("=" * 80)
max_pct = df_overlap["pct_canonical"].max() if len(df_overlap) else 0.0
max_row = df_overlap.loc[df_overlap["pct_canonical"].idxmax()] if len(df_overlap) else None
print(f"  Max pct_canonical: {max_pct}% ({max_row['comparison'] if max_row is not None else 'N/A'})")
print(f"  Number of tests with fold >= 2: {int((df_overlap['fold_vs_random'] >= 2).sum())}")
print(f"  Number of tests with p < 0.01: {int((df_overlap['hypergeom_p'] < 0.01).sum())}")
print(f"  Number of tests with pct_canonical >= 30%: {int((df_overlap['pct_canonical'] >= 30).sum())}")
print(f"  Number of tests with pct_canonical >= 10%: {int((df_overlap['pct_canonical'] >= 10).sum())}")
