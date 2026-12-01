"""
09_cross_line_official.py: cross-line synthesis of the three official SCENIC+
lines (A549, PANC1 and HEPG2C3A).

Inputs (local, in results/scenicplus_official/):
  - <line>_signature.csv  (delta_mean per gene after the simulated SP1 KO)
  - eregulons_official_<line>.tsv  (TF, target, importance, motif_hit)

Outputs (in results/scenicplus_official/):
  - cross_line_signatures_correlation.tsv  (Pearson + Spearman between the 3 lines)
  - cross_line_top_genes_overlap.tsv       (top-N down/up, 3-way overlap)
  - cross_line_sp1_regulon_overlap.tsv     (SP1 regulon target overlap between lines)
  - a Markdown summary of the three tables, also printed to stdout

Does not use config.py: runs locally on the result tables listed above.
"""
import os
import sys
import pandas as pd
import numpy as np
from scipy.stats import pearsonr, spearmanr, hypergeom

LINES = ["A549", "PANC1", "HEPG2C3A"]
TF = "SP1"
# The script lives in scripts/celloracle_scenicplus/, two levels below the
# repository root.
RESULTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           "..", "..", "results", "scenicplus_official")
RESULTS_DIR = os.path.abspath(RESULTS_DIR)
TOP_N = 30


def load_signatures():
    sigs = {}
    for line in LINES:
        path = os.path.join(RESULTS_DIR, f"{line}_signature.csv")
        df = pd.read_csv(path)
        sigs[line] = df.set_index("gene")["delta_mean"]
        print(f"  {line}: {len(df)} genes")
    return sigs


def load_eregulons():
    """Return dict line -> set(SP1 targets)."""
    sp1_targets = {}
    for line in LINES:
        path = os.path.join(RESULTS_DIR, f"eregulons_official_{line}.tsv")
        df = pd.read_csv(path, sep="\t")
        sp1_df = df[df["TF"] == TF]
        sp1_targets[line] = set(sp1_df["target"].tolist())
        print(f"  {line} SP1 regulon: {len(sp1_targets[line])} targets")
    return sp1_targets


def cross_line_signature_correlation(sigs):
    """Pearson + Spearman across the gene-by-line matrix."""
    df = pd.DataFrame(sigs).dropna()
    print(f"\n  Common genes after intersection: {len(df)}")
    rows = []
    for i, l1 in enumerate(LINES):
        for l2 in LINES[i + 1:]:
            r, p_r = pearsonr(df[l1], df[l2])
            rho, p_rho = spearmanr(df[l1], df[l2])
            rows.append({
                "line1": l1, "line2": l2,
                "pearson_r": r, "pearson_p": p_r,
                "spearman_rho": rho, "spearman_p": p_rho,
                "n_genes": len(df),
            })
    return pd.DataFrame(rows)


def top_genes_overlap(sigs, top_n=TOP_N, direction="down"):
    """3-way overlap of top N genes per signature."""
    tops = {}
    for line, sig in sigs.items():
        ordered = sig.sort_values()
        if direction == "down":
            tops[line] = set(ordered.head(top_n).index)
        else:
            tops[line] = set(ordered.tail(top_n).index)
    rows = []
    rows.append({
        "comparison": "all3",
        "direction": direction,
        "top_n": top_n,
        "overlap_count": len(set.intersection(*tops.values())),
        "overlap_genes": ",".join(sorted(set.intersection(*tops.values()))),
    })
    for i, l1 in enumerate(LINES):
        for l2 in LINES[i + 1:]:
            inter = tops[l1] & tops[l2]
            rows.append({
                "comparison": f"{l1}_vs_{l2}",
                "direction": direction,
                "top_n": top_n,
                "overlap_count": len(inter),
                "overlap_genes": ",".join(sorted(inter)),
            })
    return pd.DataFrame(rows)


def sp1_regulon_overlap(sp1_targets):
    """Overlap matrix of SP1 regulons across lines."""
    rows = []
    rows.append({
        "comparison": "all3",
        "regulon_count": [len(sp1_targets[l]) for l in LINES],
        "overlap_count": len(set.intersection(*sp1_targets.values())),
        "overlap_genes": ",".join(sorted(set.intersection(*sp1_targets.values()))),
    })
    for i, l1 in enumerate(LINES):
        for l2 in LINES[i + 1:]:
            inter = sp1_targets[l1] & sp1_targets[l2]
            rows.append({
                "comparison": f"{l1}_vs_{l2}",
                "regulon_count": (len(sp1_targets[l1]), len(sp1_targets[l2])),
                "overlap_count": len(inter),
                "overlap_genes": ",".join(sorted(inter)),
            })
    return pd.DataFrame(rows)


def write_summary(corr_df, top_down, top_up, regulon_overlap, sigs, sp1_targets):
    """Markdown summary of the three comparisons."""
    out = []
    out.append("# Official SCENIC+ pipeline, cross-line summary (A549, PANC1, HEPG2C3A)")
    out.append("")
    out.append("## Cross-line signatures (delta_mean per gene after the simulated SP1 KO)")
    out.append("")
    out.append("| line1 | line2 | Pearson r | p | Spearman rho | p | n |")
    out.append("|---|---|---|---|---|---|---|")
    for _, r in corr_df.iterrows():
        out.append(
            f"| {r['line1']} | {r['line2']} | {r['pearson_r']:.3f} | "
            f"{r['pearson_p']:.2e} | {r['spearman_rho']:.3f} | "
            f"{r['spearman_p']:.2e} | {int(r['n_genes'])} |"
        )
    out.append("")
    out.append(f"## Overlap top-{TOP_N} downregulated")
    out.append("")
    out.append("| comparison | overlap | genes |")
    out.append("|---|---|---|")
    for _, r in top_down.iterrows():
        genes = r["overlap_genes"][:120] + ("..." if len(r["overlap_genes"]) > 120 else "")
        out.append(f"| {r['comparison']} | {r['overlap_count']} | {genes} |")
    out.append("")
    out.append(f"## Overlap top-{TOP_N} upregulated")
    out.append("")
    out.append("| comparison | overlap | genes |")
    out.append("|---|---|---|")
    for _, r in top_up.iterrows():
        genes = r["overlap_genes"][:120] + ("..." if len(r["overlap_genes"]) > 120 else "")
        out.append(f"| {r['comparison']} | {r['overlap_count']} | {genes} |")
    out.append("")
    out.append(f"## SP1 regulon overlap (predicted TF targets)")
    out.append("")
    out.append("| comparison | regulon_sizes | overlap | genes |")
    out.append("|---|---|---|---|")
    for _, r in regulon_overlap.iterrows():
        genes = r["overlap_genes"][:120] + ("..." if len(r["overlap_genes"]) > 120 else "")
        out.append(f"| {r['comparison']} | {r['regulon_count']} | {r['overlap_count']} | {genes} |")
    out.append("")
    out.append("## Summary")
    out.append("")
    pearson_max = corr_df["pearson_r"].abs().max()
    pearson_min = corr_df["pearson_r"].abs().min()
    overlap_3way_down = top_down[top_down["comparison"] == "all3"]["overlap_count"].iloc[0]
    overlap_3way_regulon = regulon_overlap[regulon_overlap["comparison"] == "all3"]["overlap_count"].iloc[0]
    out.append(
        f"- Cross-line Pearson correlation of the signatures between {pearson_min:.2f} and {pearson_max:.2f}."
    )
    out.append(
        f"- Three-way overlap of the top-{TOP_N} downregulated genes: **{overlap_3way_down}** genes."
    )
    out.append(
        f"- Three-way overlap of the SP1 regulon: **{overlap_3way_regulon}** targets shared by the three lines."
    )
    out.append("")
    out.append("For comparison, the CellOracle signatures of pilot 1 correlate at Pearson 0.51-0.63 "
               "and share 6 genes three-way. The tables above give the same measures for SCENIC+.")
    return "\n".join(out)


def main():
    print("Loading signatures...")
    sigs = load_signatures()
    print("\nLoading eregulons...")
    sp1_targets = load_eregulons()

    print("\nComputing cross-line correlation...")
    corr_df = cross_line_signature_correlation(sigs)
    corr_df.to_csv(os.path.join(RESULTS_DIR, "cross_line_signatures_correlation.tsv"),
                   sep="\t", index=False)

    print("Computing top-genes overlap...")
    top_down = top_genes_overlap(sigs, direction="down")
    top_up = top_genes_overlap(sigs, direction="up")
    pd.concat([top_down, top_up]).to_csv(
        os.path.join(RESULTS_DIR, "cross_line_top_genes_overlap.tsv"),
        sep="\t", index=False,
    )

    print("Computing regulon overlap...")
    regulon_overlap = sp1_regulon_overlap(sp1_targets)
    regulon_overlap.to_csv(
        os.path.join(RESULTS_DIR, "cross_line_sp1_regulon_overlap.tsv"),
        sep="\t", index=False,
    )

    print("Writing summary...")
    md = write_summary(corr_df, top_down, top_up, regulon_overlap, sigs, sp1_targets)
    with open(os.path.join(RESULTS_DIR, "cross_line_summary.md"), "w", encoding="utf-8") as fh:
        fh.write(md)
    print("\nDone. Files written to:", RESULTS_DIR)
    print("\n" + "=" * 70)
    print(md)


if __name__ == "__main__":
    main()
