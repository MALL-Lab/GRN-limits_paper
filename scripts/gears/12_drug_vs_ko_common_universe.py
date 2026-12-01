"""Drug versus knockout on a common gene universe.

04_cross_check_plicamycin.py takes the 30 genes most downregulated by
Plicamycin across the whole genome and only then intersects them with the GEARS
universe, where few of them are present. This script first fixes a common
universe, the genes present both in the GEARS table aligned with the measured KO
and in the response to Plicamycin, and only then selects each top-k. It compares
the three pairs (GEARS prediction, Replogle KO measured in K562 and Plicamycin
in A549).

This is a post hoc analysis. It adds two sensitivity analyses: the drug top-k
without the significance filter, and a null matched for baseline expression,
because the top of the KO is full of highly expressed genes. It also reports a
trivial reference, baseline expression as a predictor, on the whole aligned
table.

The primary comparator is the log2 fold-change normalised for library size. The
script takes the aligned table and the KO column as arguments, and run_all.py
runs it twice, the second time with the v3 table written by script 14 and
real_log_norm:
  python 12_drug_vs_ko_common_universe.py                       # unnormalised
  python 12_drug_vs_ko_common_universe.py --aligned results/gears_pilot/\
gears_vs_gwps_aligned_v3.csv --ko-col real_log_norm --suffix _norm
The helpers live in overlap_utils.py, shared with script 14.
"""
import argparse
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from overlap_utils import (benjamini_hochberg, detrend, matched_null,  # noqa: E402
                           overlap_test, top_down)

# Same pattern as script 04: inputs and output in the repository, and the CESGA
# paths only as a fallback if an input is missing.
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CESGA = os.path.join(
    os.environ.get("LUSTRE", "/path/to/LUSTRE"),
    "grn_limits")


def _resolve(rel_repo, rel_cesga):
    local = os.path.join(ROOT, rel_repo)
    return local if os.path.exists(local) else os.path.join(CESGA, rel_cesga)


_ap = argparse.ArgumentParser()
_ap.add_argument("--aligned", default=None, help="aligned table, by default the unnormalised v2 table")
_ap.add_argument("--ko-col", default="real_log", help="column of the measured KO")
_ap.add_argument("--suffix", default="", help="suffix of the output files")
_args = _ap.parse_args()
KO_COL = _args.ko_col

ALIGNED_CSV = (os.path.join(ROOT, _args.aligned) if _args.aligned else
               _resolve("results/gears_pilot/gears_vs_gwps_aligned_v2.csv",
                        "gears_pilot/gears_vs_gwps_aligned_v2.csv"))
GEARS_CSV = _resolve("results/gears_pilot/sp1_ko_signature_gears.csv",
                     "gears_pilot/sp1_ko_signature_gears.csv")
PLICAMYCIN_CSV = _resolve("results/celloracle_pilot/plicamycin_de.csv",
                          "plicamycin_de.csv")
OUT_JSON = os.path.join(ROOT, "results", "gears_pilot", f"drug_vs_ko_common_universe{_args.suffix}.json")
OUT_TSV = os.path.join(ROOT, "results", "gears_pilot", f"drug_vs_ko_common_universe{_args.suffix}.tsv")

KS = [30, 50, 100, 200]
PRIMARY_K = 100
PADJ = 0.1            # filter on the drug response, as in script 04
ALPHA_C2 = 0.01       # hypergeometric threshold of criterion C2 in script 04
PUBLISHED_GEARS_KO = 22   # GEARS vs measured KO, top-100, unnormalised comparator


def sha256_lf(path):
    """As in scripts 14 and 16: the inputs live in the repository and git may
    check them out with CRLF, so the hash is taken with LF line endings."""
    with open(path, "rb") as f:
        return hashlib.sha256(f.read().replace(b"\r\n", b"\n")).hexdigest()


# --- Loading -----------------------------------------------------------------
# The aligned table goes through the same filters as 05_validate_gears_vs_gwps.py.
# The v2 table has no missing values in real_lin or real_z, so filtering only on
# the KO column and the prediction keeps the same rows.
aligned = pd.read_csv(ALIGNED_CSV)
n_aligned_raw = len(aligned)
aligned = aligned.dropna(subset=[KO_COL, "pred_delta"])
aligned = aligned[np.isfinite(aligned[KO_COL])]
aligned = aligned[aligned["symbol"].notna()].copy()
aligned["symbol"] = aligned["symbol"].astype(str)
n_aligned_dup = int(aligned["symbol"].duplicated().sum())
aligned = aligned.drop_duplicates("symbol", keep="first")

plic = pd.read_csv(PLICAMYCIN_CSV)
plic = plic[plic["gene"].notna()].copy()
plic["gene"] = plic["gene"].astype(str)
n_plic_dup = int(plic["gene"].duplicated().sum())
plic = plic.drop_duplicates("gene", keep="first")

gears = pd.read_csv(GEARS_CSV)
gears = gears[gears["gene_symbol"].notna()].copy()
gears["gene_symbol"] = gears["gene_symbol"].astype(str)
gears = gears.drop_duplicates("gene_symbol").reset_index(drop=True)

print(f"Aligned GEARS/KO table: {n_aligned_raw} rows, {len(aligned)} after filters "
      f"({n_aligned_dup} duplicated symbols)")
print(f"Plicamycin: {len(plic)} genes ({n_plic_dup} duplicated)")

# --- Common universe and coverage ----------------------------------------------
universe = set(aligned["symbol"]) & set(plic["gene"])
N = len(universe)
upper_extra = len({s.upper() for s in aligned["symbol"]} & {g.upper() for g in plic["gene"]}) - N
print(f"Common universe: {N} genes ({upper_extra} more would match ignoring case)")

plic_down_all = plic[(plic["logfc"] < 0) & (plic["padj"] < PADJ)].sort_values(
    ["logfc", "gene"], kind="mergesort")
gears_set = set(gears["gene_symbol"])
aligned_set = set(aligned["symbol"])
top30_genome = []
for g, lfc, pad in plic_down_all.head(30)[["gene", "logfc", "padj"]].itertuples(index=False):
    if g in universe:
        where = "common universe"
    elif g in gears_set:
        where = "in GEARS, without measured KO"
    else:
        where = "outside the GEARS set"
    top30_genome.append({"gene": g, "logfc": float(lfc), "padj": float(pad), "where": where})
n_top30_in = sum(r["where"] == "common universe" for r in top30_genome)
print(f"Genome-wide Plicamycin top-30 inside the common universe: {n_top30_in}")

# --- Rankings within the universe -------------------------------------------------
al_u = aligned[aligned["symbol"].isin(universe)]
pl_u = plic[plic["gene"].isin(universe)]
pl_u_filt = pl_u[pl_u["padj"] < PADJ]

# Anchor: the top-100 overlap of 22 with the unnormalised comparator is computed
# on the whole aligned table.
anchor = overlap_test(set(top_down(aligned, "pred_delta", "symbol", 100)),
                      set(top_down(aligned, KO_COL, "symbol", 100)), len(aligned))
print(f"Anchor, GEARS vs KO on the aligned table (N = {len(aligned)}): "
      f"{anchor['overlap']} (unnormalised comparator: {PUBLISHED_GEARS_KO})")

rows = []
sets_k = {}
for k in KS:
    g = set(top_down(al_u, "pred_delta", "symbol", k))
    ko = set(top_down(al_u, KO_COL, "symbol", k))
    drug = {"padj<0.1": set(top_down(pl_u_filt, "logfc", "gene", k)),
            "unfiltered": set(top_down(pl_u, "logfc", "gene", k))}
    sets_k[k] = {"gears": g, "ko": ko, "drug": drug}
    rows.append({"k": k, "drug_filter": "not applicable", "comparison": "GEARS vs KO",
                 **overlap_test(g, ko, N)})
    for filt, dset in drug.items():
        rows.append({"k": k, "drug_filter": filt, "comparison": "GEARS vs drug",
                     **overlap_test(g, dset, N)})
        rows.append({"k": k, "drug_filter": filt, "comparison": "KO vs drug",
                     **overlap_test(ko, dset, N)})

table = pd.DataFrame(rows)
primary = table[(table.k == PRIMARY_K) & (table.drug_filter.isin(["not applicable", "padj<0.1"]))]
table["q_bh_primary"] = np.nan
table.loc[primary.index, "q_bh_primary"] = benjamini_hochberg(list(primary.p))

# --- Sensitivity analysis 1: the drug top-k without the filter -------------------------
# Without the significance filter the top-k fills with genes with a large log2FC and
# a high padj. They are counted, and the rank in that list of the genes shared by
# the KO and the filtered drug set is reported.
padj_of = pl_u.set_index("gene")["padj"]
nf_order = pl_u[pl_u["logfc"] < 0].sort_values(["logfc", "gene"], kind="mergesort")["gene"]
nf_rank = {g: i + 1 for i, g in enumerate(nf_order)}
no_signif = {k: int((padj_of.reindex(sorted(sets_k[k]["drug"]["unfiltered"])) >= PADJ).sum())
             for k in KS}

# --- Sensitivity analysis 2: null matched for baseline expression ---------------------
# The null keeps the decile composition of ctrl_mean (baseline expression in K562)
# of the second set of each pair and holds the first fixed. Each pair uses its own
# generator with the same seed, so each is reproducible on its own.
SEED = 20261030
B_PERM = 10000
ctrl = aligned.set_index("symbol")["ctrl_mean"].reindex(sorted(universe))
assert ctrl.notna().all(), "ctrl_mean has missing values inside the universe"
deciles = pd.qcut(ctrl.rank(method="first"), 10, labels=False)
pools = {d: deciles[deciles == d].index.values for d in range(10)}


s100 = sets_k[PRIMARY_K]
matched = {
    "GEARS vs KO": matched_null(s100["gears"], s100["ko"], deciles, pools, SEED, B_PERM),
    "GEARS vs drug": matched_null(s100["gears"], s100["drug"]["padj<0.1"],
                                           deciles, pools, SEED, B_PERM),
    "KO vs drug": matched_null(s100["ko"], s100["drug"]["padj<0.1"],
                                        deciles, pools, SEED, B_PERM),
}
expr_pct = {name: float(stats.percentileofscore(ctrl.values, ctrl.reindex(sorted(st)).median()))
            for name, st in [("GEARS", s100["gears"]), ("KO", s100["ko"]),
                             ("drug padj<0.1", s100["drug"]["padj<0.1"]),
                             ("drug unfiltered", s100["drug"]["unfiltered"] & universe)]}

# --- Trivial reference: baseline expression ---------------------------------------------
# A predictor with no information about the perturbation: the genes most expressed
# in the control go down most. It is measured on the whole aligned table (with the
# defaults, the one behind r = 0.368 and the top-100 overlap of 22 with the
# unnormalised comparator), and the correlation of GEARS with the KO is also given
# after removing the expression trend from both (degree-3 polynomial in log10
# ctrl_mean).
log_ctrl = np.log10(aligned["ctrl_mean"].clip(lower=1e-4)).values
ko_vals = aligned[KO_COL]

ko_all = set(top_down(aligned, KO_COL, "symbol", 100))
gears_all = set(top_down(aligned, "pred_delta", "symbol", 100))
expr_top = set(aligned.sort_values(["ctrl_mean", "symbol"], ascending=[False, True],
                                   kind="mergesort").head(100)["symbol"])
trivial = {
    "n": len(aligned),
    "pearson_gears_ko": float(stats.pearsonr(ko_vals, aligned.pred_delta)[0]),
    "pearson_minus_log10_expression_ko": float(stats.pearsonr(ko_vals, -log_ctrl)[0]),
    "pearson_gears_ko_detrended": float(stats.pearsonr(
        detrend(ko_vals.values, log_ctrl, 3), detrend(aligned.pred_delta.values, log_ctrl, 3))[0]),
    "spearman_ko_log10_expression": float(stats.spearmanr(ko_vals, log_ctrl)[0]),
    "spearman_gears_log10_expression": float(stats.spearmanr(aligned.pred_delta, log_ctrl)[0]),
    "top100_ko_and_gears": len(ko_all & gears_all),
    "top100_ko_and_top100_expression": len(ko_all & expr_top),
    "top100_gears_and_top100_expression": len(gears_all & expr_top),
}

# --- Power: minimum overlap for p < 0.01 --------------------------------------------
mde = []
for k in KS:
    o = 0
    while stats.hypergeom.sf(o - 1, N, k, k) >= ALPHA_C2:
        o += 1
    mde.append({"k": k, "expected": k * k / N, "min_overlap_p001": o,
                "min_fold": o / (k * k / N)})

# --- Rule: does the measured KO agree with the drug? -----------------------------
# Yes if the KO vs drug overlap has p < 0.01 at k = 100 with the padj filter, and
# p < 0.05 at k = 200 both with and without it.
def p_of(k, filt, comp):
    r = table[(table.k == k) & (table.drug_filter == filt) & (table.comparison == comp)]
    return float(r.p.iloc[0])


rule = {
    "p_k100_padj": p_of(100, "padj<0.1", "KO vs drug"),
    "p_k200_padj": p_of(200, "padj<0.1", "KO vs drug"),
    "p_k200_unfiltered": p_of(200, "unfiltered", "KO vs drug"),
}
rule["met"] = bool(rule["p_k100_padj"] < ALPHA_C2 and rule["p_k200_padj"] < 0.05
                        and rule["p_k200_unfiltered"] < 0.05)

shared = sorted(sets_k[PRIMARY_K]["ko"] & sets_k[PRIMARY_K]["drug"]["padj<0.1"])
genes = {
    "ko_and_drug_k100": [
        {"gene": s,
         "ko_real_log": float(al_u.set_index("symbol").at[s, KO_COL]),
         "drug_logfc": float(pl_u.set_index("gene").at[s, "logfc"])} for s in shared],
    "drug_top30_genome": top30_genome,
    "top100_gears": sorted(sets_k[PRIMARY_K]["gears"]),
    "top100_ko": sorted(sets_k[PRIMARY_K]["ko"]),
    "top100_drug_padj": sorted(sets_k[PRIMARY_K]["drug"]["padj<0.1"]),
}

# --- Output ------------------------------------------------------------------------
pd.set_option("display.width", 200)
print("\n" + table[["k", "drug_filter", "comparison", "overlap", "size_a", "size_b",
                    "expected", "fold", "p", "q_bh_primary"]].to_string(index=False))
print(f"\nMinimum overlap for p < {ALPHA_C2}: {mde}")
print(f"Rule, measured KO vs drug: {rule}")
print(f"Genes shared by KO and drug at k = {PRIMARY_K}: {shared}")
print(f"Not significant in the unfiltered top-k: {no_signif}")
print(f"Rank of the shared genes in the unfiltered list: { {g: nf_rank.get(g) for g in shared} }")
print(f"Null matched for expression (k = {PRIMARY_K}, B = {B_PERM}): {matched}")
print(f"Baseline-expression percentile of the median of each top-{PRIMARY_K}: {expr_pct}")
print(f"Trivial reference, baseline expression: {trivial}")

result = {
    "description": "Drug versus SP1 knockout on a common gene universe. Post hoc.",
    "comparator": {"table": os.path.relpath(ALIGNED_CSV, ROOT).replace(os.sep, "/"), "column": KO_COL},
    "inputs_sha256_lf": {os.path.relpath(p, ROOT).replace(os.sep, "/"): sha256_lf(p)
                 for p in (ALIGNED_CSV, GEARS_CSV, PLICAMYCIN_CSV)},
    "parameters": {"ks": KS, "k_primary": PRIMARY_K, "drug_padj": PADJ,
                   "alpha_c2": ALPHA_C2, "test": "one-sided hypergeometric, P(X >= o)"},
    "coverage": {"aligned_table_rows": n_aligned_raw, "aligned_table_after_filters": len(aligned),
                  "duplicated_symbols_aligned": n_aligned_dup, "drug_genes": len(plic),
                  "duplicated_drug_genes": n_plic_dup, "common_universe": N,
                  "would_match_ignoring_case": upper_extra,
                  "drug_top30_in_universe": n_top30_in},
    "published_anchor": {"published": PUBLISHED_GEARS_KO, **anchor},
    "tests": json.loads(table.to_json(orient="records")),
    "power": mde,
    "rule": rule,
    "sensitivity": {
        "nonsignificant_in_unfiltered_topk": {str(k): v for k, v in no_signif.items()},
        "rank_of_shared_in_unfiltered_list": {g: nf_rank.get(g) for g in shared},
        "expression_matched_null": {"seed": SEED, "permutations": B_PERM,
                                          "bins": "deciles of ctrl_mean in K562",
                                          "k": PRIMARY_K, **{c: v for c, v in matched.items()}},
        "median_expression_percentile_top100": expr_pct,
    },
    "trivial_reference_expression": trivial,
    "genes": genes,
}
with open(OUT_JSON, "w", encoding="utf-8") as f:
    json.dump(result, f, ensure_ascii=False, indent=2)
table.to_csv(OUT_TSV, sep="\t", index=False)
print(f"\nSaved: {OUT_JSON}\nSaved: {OUT_TSV}")
