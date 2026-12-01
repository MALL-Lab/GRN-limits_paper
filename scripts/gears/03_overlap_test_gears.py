"""Test overlap of GEARS-predicted SP1 KO signature vs canonical TF-target sources.

Uses same canonical sources as SCENIC+ overlap test (TRRUST v2, CollecTRI,
ENCODE+ChEA, TRANSFAC+JASPAR) for direct comparability.
"""
import os
import pandas as pd
import numpy as np
from scipy import stats
import urllib.request
import io

# CESGA paths, overridable through environment variables as in
# scripts/celloracle_scenicplus/config.py, so that the script does not depend on
# a particular installation.
LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
OUT_DIR = os.environ.get(
    "GEARS_OUT_DIR", os.path.join(LUSTRE, "grn_limits", "gears_pilot"))
SIG_FILE = os.environ.get(
    "GEARS_SIG", os.path.join(OUT_DIR, "sp1_ko_signature_gears.csv"))
CACHE = "/tmp/gears_overlap_cache"
os.makedirs(CACHE, exist_ok=True)

UNIVERSE_N = 20000

print("Loading GEARS SP1 KO signature...", flush=True)
sig = pd.read_csv(SIG_FILE)
print(f"  Shape: {sig.shape}")
print(f"  Columns: {list(sig.columns)}")

# Drop rows with missing gene_symbol (map to ENSG if needed)
sig = sig[sig["gene_symbol"].notna()].copy()
sig["gene_symbol"] = sig["gene_symbol"].astype(str)
sig = sig.drop_duplicates("gene_symbol").reset_index(drop=True)
print(f"  After dedup by symbol: {sig.shape}")

# Compute signature sets: top-K |delta| genes
# K values: 20 (strict), 50, 100 (comparable to SCENIC+ regulon top50), 200 (total regulon)
# Also try top with |delta| thresholds
sig_abs = sig.sort_values("abs_delta", ascending=False).reset_index(drop=True)

sig_sets = {}
for k in [20, 50, 100, 200, 500]:
    sig_sets[f"gears_top{k}"] = set(sig_abs.head(k)["gene_symbol"])

# Also just downregulated (SP1 KO expected to downregulate true targets)
sig_down = sig[sig["delta"] < 0].sort_values("delta", ascending=True)
sig_up = sig[sig["delta"] > 0].sort_values("delta", ascending=False)
for k in [50, 100]:
    sig_sets[f"gears_down{k}"] = set(sig_down.head(k)["gene_symbol"])
    sig_sets[f"gears_up{k}"] = set(sig_up.head(k)["gene_symbol"])

print("Signature set sizes:")
for name, s in sig_sets.items():
    print(f"  {name}: {len(s)}")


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
        "signature_size": len(A),
        "canonical_size": len(B),
        "overlap": n_inter,
        "pct_canonical": round(100 * pct_canon, 2),
        "pct_signature": round(100 * pct_reg, 2),
        "expected_random": round(expected, 2),
        "fold_vs_random": round(fold, 2),
        "hypergeom_p": p,
    }


# ----- Canonical sources -----

# TRRUST v2
print("\n--- TRRUST v2 ---", flush=True)
trrust_local = os.path.join(CACHE, "trrust.tsv")
if not os.path.isfile(trrust_local):
    urllib.request.urlretrieve(
        "https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv",
        trrust_local,
    )
trrust = pd.read_csv(trrust_local, sep="\t", header=None,
                     names=["TF", "target", "mode", "ref"])
trrust_sp1 = set(trrust[trrust["TF"] == "SP1"]["target"])
print(f"  TRRUST SP1 targets: {len(trrust_sp1)}")

# ENCODE+ChEA
print("\n--- ENCODE+ChEA Consensus (Enrichr) ---", flush=True)
chea_local = os.path.join(CACHE, "chea.txt")
if not os.path.isfile(chea_local):
    with urllib.request.urlopen(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X",
        timeout=60,
    ) as r:
        with open(chea_local, "w", encoding="utf-8") as fh:
            fh.write(r.read().decode())
chea_sp1 = set()
with open(chea_local) as fh:
    for line in fh:
        parts = line.strip().split("\t")
        if parts[0].startswith("SP1 "):
            chea_sp1 |= set(g.split(",")[0] for g in parts[2:] if g)
print(f"  ENCODE+ChEA SP1: {len(chea_sp1)}")

# TRANSFAC+JASPAR
print("\n--- TRANSFAC+JASPAR PWMs (Enrichr) ---", flush=True)
trans_local = os.path.join(CACHE, "transfac.txt")
if not os.path.isfile(trans_local):
    with urllib.request.urlopen(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TRANSFAC_and_JASPAR_PWMs",
        timeout=60,
    ) as r:
        with open(trans_local, "w", encoding="utf-8") as fh:
            fh.write(r.read().decode())
trans_sp1 = set()
with open(trans_local) as fh:
    for line in fh:
        parts = line.strip().split("\t")
        if parts[0].startswith("SP1 "):
            trans_sp1 |= set(g.split(",")[0] for g in parts[2:] if g)
print(f"  TRANSFAC+JASPAR SP1: {len(trans_sp1)}")

# CollecTRI
print("\n--- CollecTRI (OmniPath) ---", flush=True)
collectri_local = os.path.join(CACHE, "collectri.tsv")
if not os.path.isfile(collectri_local):
    url = "https://omnipathdb.org/interactions?fields=sources,references&genesymbols=1&organisms=9606&resources=CollecTRI&license=academic"
    with urllib.request.urlopen(url, timeout=60) as r:
        text = r.read().decode()
    col_net = pd.read_csv(io.StringIO(text), sep="\t")
    col_net.to_csv(collectri_local, sep="\t", index=False)
col_net = pd.read_csv(collectri_local, sep="\t")
src_col = "source_genesymbol" if "source_genesymbol" in col_net.columns else col_net.columns[0]
tgt_col = "target_genesymbol" if "target_genesymbol" in col_net.columns else col_net.columns[1]
collectri_sp1 = set(col_net[col_net[src_col] == "SP1"][tgt_col])
print(f"  CollecTRI SP1: {len(collectri_sp1)}")

# ----- Overlap tests -----
print("\n" + "=" * 90)
print("OVERLAP TEST: GEARS SP1 KO signature (Replogle K562 -> predict) vs canonicals")
print("=" * 90, flush=True)

sources = [
    ("TRRUST_v2", trrust_sp1),
    ("CollecTRI", collectri_sp1),
    ("ENCODE_ChEA", chea_sp1),
    ("TRANSFAC_JASPAR", trans_sp1),
]

rows_all = []
for src_name, canonical in sources:
    if len(canonical) == 0:
        print(f"  {src_name}: SKIPPED (source empty)")
        continue
    for sig_name, sig_set in sig_sets.items():
        s = overlap_stats(sig_set, canonical, name=f"{src_name}__{sig_name}")
        rows_all.append(s)

df_overlap = pd.DataFrame(rows_all)
print("\n" + df_overlap.to_string(index=False))
out_tsv = os.path.join(OUT_DIR, "overlap_gears_vs_canonical.tsv")
df_overlap.to_csv(out_tsv, sep="\t", index=False)
print(f"\nSaved: {out_tsv}")

# ---- Verdict ----
print("\n" + "=" * 90)
print("VERDICT")
print("=" * 90)

# Prime metric: best fold and best pct among top-K signatures (not down/up)
prime_rows = df_overlap[df_overlap["comparison"].str.contains("top")]
max_pct = prime_rows["pct_canonical"].max() if len(prime_rows) else 0
max_row = prime_rows.loc[prime_rows["pct_canonical"].idxmax()] if len(prime_rows) else None
max_fold = prime_rows["fold_vs_random"].max() if len(prime_rows) else 0
fold_row = prime_rows.loc[prime_rows["fold_vs_random"].idxmax()] if len(prime_rows) else None

print(f"  Max pct_canonical (top-K): {max_pct}% ({max_row['comparison'] if max_row is not None else 'N/A'})")
print(f"  Max fold_vs_random (top-K): {max_fold}x ({fold_row['comparison'] if fold_row is not None else 'N/A'})")
print(f"  N tests with pct_canonical >= 30%: {int((df_overlap['pct_canonical'] >= 30).sum())}")
print(f"  N tests with pct_canonical >= 10%: {int((df_overlap['pct_canonical'] >= 10).sum())}")
print(f"  N tests with fold >= 2 and p < 0.01: {int(((df_overlap['fold_vs_random'] >= 2) & (df_overlap['hypergeom_p'] < 0.01)).sum())}")

# Final verdict
if max_pct >= 30:
    verdict = "POSITIVE: GEARS recovers >=30% of canonical SP1 targets"
elif max_pct < 10:
    verdict = "NEGATIVE: GEARS recovers <10% of canonical SP1 targets"
else:
    verdict = "AMBIGUOUS: GEARS recovers 10-30% of canonical SP1 targets"
print(f"\n  -> {verdict}")
