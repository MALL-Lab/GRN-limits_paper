"""
08_cross_line.py: aggregate the CellOracle results of the three cell lines
(A549, NCI-H460 and SW480).

Loads the signature and verdict of each cell line from OUT_DIR_BASE/r2/<name>/
and produces:

1. Pairwise Pearson correlation of the 3 CellOracle SP1 KO signatures
2. Gene-set overlap 3-way (hypergeometric) on top-100 downregulated
3. Summary of the per-line decisions read from each verdict.md
4. A consolidated verdict Markdown file (r2/crossline_verdict.md)

Expected to run on OUT_DIR_BASE ($LUSTRE/grn_limits) after the three
single-line pipelines have completed.

Usage: python 08_cross_line.py
"""
import os
import sys
import itertools
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    OUT_DIR_BASE, LUSTRE, TF_TO_PERTURB, CELL_LINE_MAP,
    TOP_N_CELLORACLE, OVERLAP_FRACTION_THRESHOLD, OVERLAP_HYPERGEOM_ALPHA,
    log_config,
)
from utils.stats import hypergeom_overlap

# Lines we expect to aggregate
LINES_TO_AGGREGATE = ["A549", "H460", "SW480"]

log_config()


def resolve_out_dir(cell_name):
    """Return the OUT_DIR used by that line's pipeline (OUT_DIR_BASE/r2/<line>/,
    as in config.py)."""
    return os.path.join(OUT_DIR_BASE, "r2", cell_name)


def load_signature(cell_name):
    """Load sp1_ko_signature.csv for a given cell line, or return None."""
    path = os.path.join(resolve_out_dir(cell_name),
                        f"{TF_TO_PERTURB.lower()}_ko_signature.csv")
    if not os.path.exists(path):
        print(f"  MISSING: {path}")
        return None
    df = pd.read_csv(path)
    return df.set_index("gene")["delta_mean"]


def load_verdict_status(cell_name):
    """Parse the verdict.md for the cell line and return a summary dict."""
    path = os.path.join(resolve_out_dir(cell_name), "verdict.md")
    # A549 path, as in the A549 branch of VERDICT_FILE in config.py
    legacy_a549 = os.path.join(resolve_out_dir(cell_name), "verdict.md")
    if not os.path.exists(path) and os.path.exists(legacy_a549):
        path = legacy_a549
    if not os.path.exists(path):
        return {"cell_line": cell_name, "verdict_file_found": False}
    with open(path, encoding="utf-8") as f:
        content = f.read()
    decision = "UNKNOWN"
    for tag in ("SUCCESS", "AMBIGUOUS", "NEGATIVE"):
        if f"**{tag}**" in content or f"DECISION: {tag}" in content:
            decision = tag
            break
    return {
        "cell_line": cell_name,
        "verdict_file_found": True,
        "decision": decision,
        "path": path,
    }


# ── Load signatures ──────────────────────────────────────────────────
print("\nLoading signatures...")
signatures = {}
for cl in LINES_TO_AGGREGATE:
    s = load_signature(cl)
    if s is not None:
        signatures[cl] = s
        print(f"  {cl}: {len(s)} genes, max|delta|={s.abs().max():.4f}")

if len(signatures) < 2:
    print("\nERROR: need at least 2 signatures to compute cross-line analysis. Aborting.")
    sys.exit(1)

# ── Pairwise signature correlation ────────────────────────────────────
print(f"\n{'='*60}")
print("PAIRWISE SIGNATURE CORRELATION")
print(f"{'='*60}")
pairs = []
for a, b in itertools.combinations(sorted(signatures.keys()), 2):
    sa, sb = signatures[a], signatures[b]
    shared = sorted(set(sa.index) & set(sb.index))
    va, vb = sa.loc[shared].values, sb.loc[shared].values
    pr = pearsonr(va, vb)
    sr = spearmanr(va, vb)
    pairs.append({
        "pair": f"{a}_vs_{b}",
        "line_a": a, "line_b": b,
        "n_shared_genes": len(shared),
        "pearson": float(pr.statistic),
        "pearson_p": float(pr.pvalue),
        "spearman": float(sr.statistic),
        "spearman_p": float(sr.pvalue),
    })
    print(f"  {a} vs {b}: n={len(shared)}, Pearson={pr.statistic:+.4f} (p={pr.pvalue:.2e}), "
          f"Spearman={sr.statistic:+.4f}")

corr_df = pd.DataFrame(pairs)
corr_path = os.path.join(OUT_DIR_BASE, "r2", "cross_line_signatures_correlation.csv")
os.makedirs(os.path.dirname(corr_path), exist_ok=True)
corr_df.to_csv(corr_path, index=False)
print(f"\nSaved: {corr_path}")

# ── Gene-set overlap 3-way (top N downregulated per line) ─────────────
print(f"\n{'='*60}")
print(f"GENE-SET OVERLAP (top {TOP_N_CELLORACLE} downregulated per line)")
print(f"{'='*60}")

top_sets = {}
universe = None
for cl, s in signatures.items():
    top = s.nsmallest(TOP_N_CELLORACLE).index.tolist()
    top_sets[cl] = set(top)
    if universe is None:
        universe = set(s.index)
    else:
        universe &= set(s.index)

print(f"\nShared universe (genes in all signatures): {len(universe)}")

# All pairwise overlaps
overlap_rows = []
for a, b in itertools.combinations(sorted(top_sets.keys()), 2):
    A, B = top_sets[a] & universe, top_sets[b] & universe
    hg = hypergeom_overlap(A, B, sorted(universe))
    overlap_rows.append({
        "pair": f"{a}_vs_{b}",
        "line_a": a, "line_b": b,
        "overlap": hg["overlap"],
        "expected": hg["expected"],
        "enrichment": hg["enrichment"],
        "p_value": hg["p_value"],
        "fraction_a_in_b": hg["overlap"] / max(len(A), 1),
        "overlap_genes": ",".join(hg["overlap_genes"]),
    })
    print(f"  {a} vs {b}: overlap={hg['overlap']}/{len(A)}, "
          f"expected={hg['expected']:.1f}, enrichment={hg['enrichment']:.2f}x, "
          f"p={hg['p_value']:.2e}")

# 3-way intersection (if 3 lines)
if len(top_sets) == 3:
    lines_list = sorted(top_sets.keys())
    a, b, c = lines_list
    three_way = top_sets[a] & top_sets[b] & top_sets[c] & universe
    print(f"\n  3-way intersection ({a} & {b} & {c}): {len(three_way)} genes")
    if three_way:
        print(f"    Genes: {sorted(three_way)}")

overlap_df = pd.DataFrame(overlap_rows)
overlap_path = os.path.join(OUT_DIR_BASE, "r2", "cross_line_gene_overlap.csv")
overlap_df.to_csv(overlap_path, index=False)
print(f"\nSaved: {overlap_path}")

# ── Per-line verdicts ─────────────────────────────────────────────────
print(f"\n{'='*60}")
print("PER-LINE VERDICTS")
print(f"{'='*60}")
verdicts = [load_verdict_status(cl) for cl in LINES_TO_AGGREGATE]
for v in verdicts:
    print(f"  {v['cell_line']:8s}: "
          f"found={v['verdict_file_found']}, "
          f"decision={v.get('decision', 'N/A')}")

# ── Consolidated cross-line verdict ──────────────────────────────────
decisions = [v.get("decision", "UNKNOWN") for v in verdicts if v["verdict_file_found"]]
n_success = decisions.count("SUCCESS")
n_ambiguous = decisions.count("AMBIGUOUS")
n_negative = decisions.count("NEGATIVE")

# Cross-line success: >=2 lines with SUCCESS AND Pearson>0.3 in every pair
min_pair_pearson = corr_df["pearson"].min() if len(corr_df) else float("nan")
max_pair_pearson = corr_df["pearson"].max() if len(corr_df) else float("nan")

if n_success >= 2 and min_pair_pearson > 0.3:
    r2_decision = "SUCCESS"
    narrative = ("Cross-line validation passed. CellOracle produces SP1 KO "
                 "signatures that are reproducible across lines and meets the 3 "
                 "criteria in at least 2 of the 3 lines.")
elif n_success >= 1 and min_pair_pearson > 0.1:
    r2_decision = "AMBIGUOUS"
    narrative = ("Partial cross-line validation. The signatures correlate "
                 "moderately, but not all criteria are met in multiple "
                 "lines.")
elif n_negative == len([v for v in verdicts if v["verdict_file_found"]]):
    r2_decision = "NEGATIVE"
    narrative = ("No line meets the criteria. The method is not validated in "
                 "this setting.")
else:
    r2_decision = "INCONCLUSIVE"
    narrative = ("Mixed result without a clear majority.")

# ── Write the cross-line summary (Markdown) ──────────────────────────
lines = []
lines.append(f"# Consolidated cross-line verdict: {TF_TO_PERTURB} KO")
lines.append("")
lines.append(f"## Decision: **{r2_decision}**")
lines.append("")
lines.append(narrative)
lines.append("")
lines.append("## Per-line decisions")
lines.append("")
lines.append("| Line | Verdict file | Decision |")
lines.append("|---|---|---|")
for v in verdicts:
    lines.append(f"| {v['cell_line']} | {'found' if v['verdict_file_found'] else 'missing'} "
                 f"| {v.get('decision', 'N/A')} |")
lines.append("")
lines.append("## Signature correlation between lines")
lines.append("")
lines.append("| Pair | N shared | Pearson | Spearman |")
lines.append("|---|---|---|---|")
for r in pairs:
    lines.append(f"| {r['pair']} | {r['n_shared_genes']} | "
                 f"{r['pearson']:+.4f} (p={r['pearson_p']:.2e}) | "
                 f"{r['spearman']:+.4f} |")
lines.append("")
lines.append("## Top-downregulated gene overlap (hypergeometric)")
lines.append("")
lines.append("| Pair | Overlap | Expected | Enrichment | p |")
lines.append("|---|---|---|---|---|")
for r in overlap_rows:
    lines.append(f"| {r['pair']} | {r['overlap']} | {r['expected']:.1f} | "
                 f"{r['enrichment']:.2f}x | {r['p_value']:.2e} |")
lines.append("")
if len(top_sets) == 3:
    lines.append(f"## 3-way intersection")
    lines.append("")
    three_way = set.intersection(*top_sets.values()) & universe
    lines.append(f"- Genes in top-{TOP_N_CELLORACLE} downregulated across "
                 f"**all 3 lines**: {len(three_way)}")
    if three_way:
        lines.append(f"- Genes: `{', '.join(sorted(three_way))}`")
    lines.append("")

verdict_r2_path = os.path.join(OUT_DIR_BASE, "r2", "crossline_verdict.md")
with open(verdict_r2_path, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))
print(f"\nConsolidated cross-line verdict saved to {verdict_r2_path}")
print(f"\n{'='*60}")
print(f"GLOBAL CROSS-LINE DECISION: {r2_decision}")
print(f"{'='*60}")
print("\nDone.")
