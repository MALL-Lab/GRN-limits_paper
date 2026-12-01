"""Cross-check GEARS SP1 KO signature vs real Plicamycin treatment in A549.

Applies two criteria:
  C2: >=30% of top-30 real down genes in top-100 GEARS predictions (hypergeom p<0.01)
  C3: >=3/5 top GEARS targets downregulated in real treatment
"""
import os
import pandas as pd
import numpy as np
from scipy import stats

# Inputs and output live in the repository. The CESGA paths are used only if an
# input is missing from it.
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CESGA = os.path.join(
    os.environ.get("LUSTRE", "/path/to/LUSTRE"),
    "grn_limits")


def _resolve(rel_repo, rel_cesga):
    local = os.path.join(ROOT, rel_repo)
    return local if os.path.exists(local) else os.path.join(CESGA, rel_cesga)


GEARS_CSV = _resolve("results/gears_pilot/sp1_ko_signature_gears.csv",
                     "gears_pilot/sp1_ko_signature_gears.csv")
PLICAMYCIN_CSV = _resolve("results/celloracle_pilot/plicamycin_de.csv",
                          "plicamycin_de.csv")
OUT = os.path.join(ROOT, "results", "gears_pilot", "cross_check_plicamycin.tsv")

# Load
sig = pd.read_csv(GEARS_CSV)
sig = sig[sig["gene_symbol"].notna()].copy()
sig["gene_symbol"] = sig["gene_symbol"].astype(str)
sig = sig.drop_duplicates("gene_symbol").reset_index(drop=True)
plicamycin = pd.read_csv(PLICAMYCIN_CSV)

print(f"GEARS signature: {sig.shape}")
print(f"Plicamycin DE:   {plicamycin.shape}")

# Universe = intersection
universe = set(sig["gene_symbol"]) & set(plicamycin["gene"])
UNIVERSE_N = len(universe)
print(f"Gene universe intersection: {UNIVERSE_N}")

# Top-30 real down (logfc < 0 & padj < 0.1)
plicamycin_down = plicamycin[(plicamycin["logfc"] < 0) & (plicamycin["padj"] < 0.1)]
plicamycin_down_sorted = plicamycin_down.sort_values("logfc", ascending=True)
top30_real_down = set(plicamycin_down_sorted.head(30)["gene"])
print(f"Plicamycin top-30 down genes: {sorted(top30_real_down)}")

# Top-100 GEARS (most DOWN, since SP1 KO should downregulate targets)
sig_down = sig[sig["delta"] < 0].sort_values("delta", ascending=True)
top100_gears_down = set(sig_down.head(100)["gene_symbol"])
print(f"GEARS top-100 down gene_symbols: {len(top100_gears_down)}")

# C2: hypergeometric overlap
inter = top30_real_down & top100_gears_down
n_inter = len(inter)
expected = len(top30_real_down) * len(top100_gears_down) / UNIVERSE_N
fold = n_inter / expected if expected > 0 else 0
p = stats.hypergeom.sf(
    n_inter - 1, UNIVERSE_N, len(top30_real_down), len(top100_gears_down)
) if n_inter > 0 else 1.0
pct_canon = 100 * n_inter / len(top30_real_down) if len(top30_real_down) else 0

print(f"\nC2: overlap(top30_real_down, top100_gears_down)")
print(f"  n_inter: {n_inter}")
print(f"  pct of real_down: {pct_canon:.1f}%")
print(f"  fold vs random: {fold:.2f}x")
print(f"  hypergeom p: {p:.3e}")
c2_passed = (pct_canon >= 30) and (p < 0.01)
print(f"  C2 passed (>=30% & p<0.01): {c2_passed}")

# C3: top-5 GEARS targets (most DOWN) -> N/5 actually DOWN in real
top5_gears = sig_down.head(5)
top5_syms = list(top5_gears["gene_symbol"])
print(f"\nC3: top-5 GEARS most-down targets:")
real_dict = dict(zip(plicamycin["gene"], plicamycin["logfc"]))
real_pval = dict(zip(plicamycin["gene"], plicamycin["padj"]))
n_real_down = 0
rows = []
for gs in top5_syms:
    lfc = real_dict.get(gs, np.nan)
    pad = real_pval.get(gs, np.nan)
    down = (not pd.isna(lfc)) and (lfc < -0.10) and (not pd.isna(pad)) and (pad < 0.1)
    if down:
        n_real_down += 1
    rows.append({"gene": gs, "plicamycin_logfc": lfc, "plicamycin_padj": pad, "counted_down": down})
    print(f"  {gs}: logfc={lfc}, padj={pad}, counted_down={down}")
c3_passed = n_real_down >= 3
print(f"  C3 passed (>=3/5): {n_real_down}/5 = {c3_passed}")

# Save
summary = {
    "C2_overlap_real30_gears100": n_inter,
    "C2_pct_real_down": pct_canon,
    "C2_fold_vs_random": fold,
    "C2_hypergeom_p": p,
    "C2_passed": c2_passed,
    "C3_top5_recovered": n_real_down,
    "C3_passed": c3_passed,
    "n_criteria_passed": int(c2_passed) + int(c3_passed),
}
print("\nSummary:")
for k, v in summary.items():
    print(f"  {k}: {v}")

pd.DataFrame([summary]).to_csv(OUT, sep="\t", index=False)
print(f"\nSaved: {OUT}")
