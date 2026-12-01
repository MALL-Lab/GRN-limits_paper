"""
14_nadig_regulon_enrichment.py: SP1 regulon enrichment of pilot 4 against the
Nadig 2024 HepG2 knockout, with its fold.

Pilot 4 compares SCENIC+ with Nadig HepG2, not with Replogle, so the choice of
pseudocount handled by 12_canonical_ground_truth.py does not apply (see the
header of 13_nadig_rank_correlation.py).

WHAT IT DOES
Computes the enrichment of the SP1 regulon among the genes down in the Nadig
HepG2 DE, with exactly the same DE as 13_nadig_rank_correlation.py and the same
enrichment computation as 12_canonical_ground_truth.py, so that the regulon
enrichment of the pilot 4 rows of Table 2 comes from a script, with its fold.

REGRESSION CONTROL
Before computing the enrichment, reproduces the published pilot 4 values (genes
in common and Pearson without SP1). If they do not match, the h5ad or the scanpy
version differs and the enrichment would not be comparable with the published
values, so the script aborts instead of writing a number that looks valid.

The HEPG2C3A row is also compared with a reference value (overlap 1, expected
0.4, p=0.33). This comparison is informative only: a difference is reported,
not enforced.

Outputs ($LUSTRE/grn_limits/scenic_plus/):
  nadig_regulon_enrichment.tsv
  a Markdown summary
"""
import os
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import pearsonr, hypergeom

LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
STORE2 = os.environ.get("STORE2", "/path/to/STORE2")

NADIG = f"{STORE2}/crispr-validation/nadig_jurkat_hepg2/GSE264667_hepg2_raw_singlecell_01.h5ad"
TF = "SP1"
NT_LABEL = "non-targeting"

LINE_PATHS = {
    "HEPG2C3A": f"{LUSTRE}/grn_limits/r2/HEPG2C3A/scenic_plus",
    "A549":     f"{LUSTRE}/grn_limits/scenic_plus",
    "PANC1":    f"{LUSTRE}/grn_limits/r2/PANC1/scenic_plus",
}
OUT_DIR = f"{LUSTRE}/grn_limits/scenic_plus"

# Same threshold as 12_canonical_ground_truth.py, so that the fold of pilot 4 is
# comparable with those of pilots 3 and 5 in the same table.
DOWN_THRESHOLD = -0.1

# Hard control: the published pilot 4 values, from 13_nadig_rank_correlation.py.
EXPECTED = {"HEPG2C3A": {"n_common": 634, "pearson_r_noSP1": -0.023},
            "A549":     {"n_common": 692, "pearson_r_noSP1": 0.007},
            "PANC1":    {"n_common": 852, "pearson_r_noSP1": -0.021}}
TOL = 0.005

# Informative reference for the HEPG2C3A row, not a control.
LEGACY_HEPG2C3A = {"overlap": 1, "expected_random": 0.4, "hypergeom_p": 0.33}


def compute_nadig_de():
    """Wilcoxon SP1 vs non-targeting, identical to 13_ and 11_."""
    print(f"Loading Nadig HepG2 (5.6 GB): {NADIG}", flush=True)
    adata = sc.read_h5ad(NADIG)
    print(f"  full shape: {adata.shape}", flush=True)

    sub = adata[adata.obs["gene"].isin([TF, NT_LABEL])].copy()
    del adata
    n_sp1 = int((sub.obs["gene"] == TF).sum())
    n_nt = int((sub.obs["gene"] == NT_LABEL).sum())
    print(f"  cells SP1={n_sp1}  NT={n_nt}", flush=True)

    sc.pp.normalize_total(sub, target_sum=1e4)
    sc.pp.log1p(sub)
    sc.tl.rank_genes_groups(sub, "gene", reference=NT_LABEL, groups=[TF], method="wilcoxon")

    ensg_to_symbol = sub.var["gene_name"].to_dict()
    res = sub.uns["rank_genes_groups"]
    de = pd.DataFrame({
        "ensg": pd.DataFrame(res["names"])[TF].tolist(),
        "log2FC": pd.DataFrame(res["logfoldchanges"])[TF].tolist(),
        "pval": pd.DataFrame(res["pvals"])[TF].tolist(),
        "pval_adj": pd.DataFrame(res["pvals_adj"])[TF].tolist(),
    })
    de["gene"] = [ensg_to_symbol.get(e, None) for e in de["ensg"]]
    de = de.dropna(subset=["gene"])
    de = de.sort_values("pval").drop_duplicates(subset=["gene"], keep="first")
    # paper_statistics.py reads the number of significant DE genes from this
    # line of the SLURM log (results/scenicplus_official/logs/nadig_enrich_9644979.log)
    # with the pattern "significativos FDR<0.1: <n>", so the text stays as printed
    # in that run.
    print(f"  tabla DE: {de.shape}, significativos FDR<0.1: {int((de.pval_adj < 0.1).sum())}",
          flush=True)
    return de.set_index("gene")["log2FC"], n_sp1, n_nt


def load_regulon(line):
    """SP1 targets according to SCENIC+, as in 12_canonical_ground_truth.py."""
    er = pd.read_csv(os.path.join(LINE_PATHS[line], f"eregulons_official_{line}.tsv"),
                     sep="\t")
    return set(er[er["TF"] == TF]["target"].tolist())


def load_prediction(line):
    sig = pd.read_csv(os.path.join(LINE_PATHS[line],
                                   "sp1_ko_signature_scenicplus_official.csv"))
    return sig.set_index("gene")["delta_mean"]


def regulon_enrichment(obs, regulon, threshold=DOWN_THRESHOLD):
    """Are the SP1 regulon targets enriched among the downregulated genes?

    Same computation as the function of 12_canonical_ground_truth.py. It is
    duplicated rather than imported because the scripts of this directory run
    standalone on the cluster, without a package, and a cross import would tie
    them to a layout that does not exist there.
    """
    universe = set(obs.index)
    down = set(obs[obs < threshold].index)
    reg = regulon & universe
    ov = reg & down
    M, n, N, K = len(universe), len(reg), len(down), len(ov)
    if min(M, n, N) == 0:
        return {"regulon_size": n, "down_observed": N, "overlap": K,
                "expected_random": np.nan, "fold_vs_random": np.nan,
                "hypergeom_p": np.nan}
    expected = n * N / M
    return {
        "regulon_size": n, "down_observed": N, "overlap": K,
        "expected_random": expected,
        "fold_vs_random": K / expected if expected > 0 else np.nan,
        "hypergeom_p": float(1 - hypergeom(M, n, N).cdf(K - 1)) if K > 0 else 1.0,
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    obs, n_sp1, n_nt = compute_nadig_de()

    print(f"\n{'=' * 70}")
    print("REGRESSION CONTROL: reproduce the published pilot 4 values")
    print(f"{'=' * 70}", flush=True)

    all_ok = True
    for line in LINE_PATHS:
        pred = load_prediction(line)
        common = pred.index.intersection(obs.index)
        no_sp1 = [g for g in common if g != TF]
        r2, _ = pearsonr(pred.loc[no_sp1], obs.loc[no_sp1])

        exp = EXPECTED[line]
        n_ok = len(common) == exp["n_common"]
        r_ok = abs(r2 - exp["pearson_r_noSP1"]) < TOL
        print(f"  {line:9s} n {len(common)} vs {exp['n_common']} {'OK' if n_ok else 'FAIL'}, "
              f"Pearson {r2:+.4f} vs {exp['pearson_r_noSP1']:+.4f} {'OK' if r_ok else 'FAIL'}",
              flush=True)
        all_ok &= (n_ok and r_ok)

    if not all_ok:
        print("\nABORT: pilot 4 does not reproduce its published values. The h5ad or "
              "the scanpy version differs, and an enrichment computed on another DE "
              "would not be comparable with the table.", flush=True)
        sys.exit(1)

    print(f"\n{'=' * 70}")
    print(f"REGULON ENRICHMENT against Nadig (threshold log2FC < {DOWN_THRESHOLD})")
    print(f"{'=' * 70}", flush=True)

    rows = []
    for line in LINE_PATHS:
        e = regulon_enrichment(obs, load_regulon(line))
        e["line"] = line
        e["n_cells_sp1"] = n_sp1
        e["n_cells_nt"] = n_nt
        e["down_threshold"] = DOWN_THRESHOLD
        rows.append(e)
        fold = e["fold_vs_random"]
        fold_s = "nan" if not np.isfinite(fold) else f"{fold:.2f}"
        print(f"  {line:9s} regulon={e['regulon_size']:4d}  down={e['down_observed']:5d}  "
              f"overlap={e['overlap']:3d}  expected={e['expected_random']:.2f}  "
              f"fold={fold_s}  p={e['hypergeom_p']:.4f}", flush=True)

    df = pd.DataFrame(rows)
    out_tsv = os.path.join(OUT_DIR, "nadig_regulon_enrichment.tsv")
    df.to_csv(out_tsv, sep="\t", index=False)
    print(f"\nWritten: {out_tsv}", flush=True)

    hep = df[df.line == "HEPG2C3A"].iloc[0]
    print(f"\n{'=' * 70}")
    print("COMPARISON WITH THE REFERENCE VALUE (HEPG2C3A row of pilot 4)")
    print(f"{'=' * 70}", flush=True)
    print(f"  reference value            : overlap={LEGACY_HEPG2C3A['overlap']}  "
          f"expected={LEGACY_HEPG2C3A['expected_random']}  "
          f"p={LEGACY_HEPG2C3A['hypergeom_p']}", flush=True)
    print(f"  computed here              : overlap={int(hep['overlap'])}  "
          f"expected={hep['expected_random']:.2f}  p={hep['hypergeom_p']:.4f}", flush=True)
    reproduce = (int(hep["overlap"]) == LEGACY_HEPG2C3A["overlap"]
                 and abs(hep["hypergeom_p"] - LEGACY_HEPG2C3A["hypergeom_p"]) < 0.01)
    print(f"  {'Reproduces the reference value' if reproduce else 'Does NOT reproduce the reference value'}",
          flush=True)

    md = [
        "# SP1 regulon enrichment against Nadig HepG2 (pilot 4)",
        "",
        f"Wilcoxon DE, SP1 vs non-targeting, {n_sp1} SP1 cells and {n_nt} NT cells.",
        f"Downregulated genes have log2FC < {DOWN_THRESHOLD}, the threshold that "
        "script 12_ applies to pilots 3 and 5, so the folds are comparable "
        "across pilots.",
        "",
        "| Line | regulon | down | overlap | expected | fold | p |",
        "|---|---|---|---|---|---|---|",
    ]
    for _, e in df.iterrows():
        fold = e["fold_vs_random"]
        fold_s = "n/a" if not np.isfinite(fold) else f"{fold:.2f}"
        md.append(f"| {e['line']} | {int(e['regulon_size'])} | {int(e['down_observed'])} | "
                  f"{int(e['overlap'])} | {e['expected_random']:.2f} | {fold_s} | "
                  f"{e['hypergeom_p']:.4f} |")
    md += [
        "",
        "## Comparison with the reference value",
        "",
        f"The reference value for HEPG2C3A is `p=0.33` without a fold "
        f"(`overlap 1, expected 0.4`), and no script of the repository "
        f"writes it.",
        "",
        f"Computed here: overlap {int(hep['overlap'])}, expected {hep['expected_random']:.2f}, "
        f"p {hep['hypergeom_p']:.4f}.",
        "",
        ("Reproduces the reference value." if reproduce else
         "Does NOT reproduce the reference value."),
    ]
    out_md = os.path.join(OUT_DIR, "nadig_regulon_enrichment_summary.md")
    with open(out_md, "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")
    print(f"Written: {out_md}", flush=True)


if __name__ == "__main__":
    main()
