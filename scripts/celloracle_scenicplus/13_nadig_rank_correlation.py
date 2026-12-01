"""
13_nadig_rank_correlation.py: rank correlation of pilot 4, with its p-value and
confidence interval.

Pilot 4 compares SCENIC+ with Nadig 2024 HepG2, not with Replogle, so the
choice of pseudocount handled by 12_canonical_ground_truth.py does not apply.
Its comparator is a Wilcoxon DE on single-cell data, with a single version.

The Spearman correlation is reported with its p-value and Fisher interval next
to the Pearson correlation, so that both enter the global FDR family and the
manuscript table on an equal footing.

The DE is computed exactly as in 11_crispr_validation_nadig_hepg2.py, so that
the published pilot 4 result does not change: normalize_total to 1e4, log1p,
Wilcoxon SP1 vs non-targeting, ENSG to symbol mapping, and for duplicated
symbols the most significant entry is kept. The published Pearson values
(EXPECTED) are checked as a control.

Outputs ($LUSTRE/grn_limits/scenic_plus/):
  nadig_rank_correlations.tsv
  a Markdown summary, also printed to stdout
"""
import os

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import pearsonr, spearmanr, norm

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

# Published pilot 4 values, from 11_crispr_validation_nadig_hepg2.py. If the DE
# is not reproduced, the h5ad or the scanpy version differs and the rest is not
# comparable.
EXPECTED = {"HEPG2C3A": {"n_common": 634, "pearson_r_noSP1": -0.023},
            "A549":     {"n_common": 692, "pearson_r_noSP1": 0.007},
            "PANC1":    {"n_common": 852, "pearson_r_noSP1": -0.021}}
TOL = 0.005


def fisher_ci(r, n, conf=0.95):
    if n < 4 or not np.isfinite(r) or abs(r) >= 1:
        return (float("nan"), float("nan"))
    z = np.arctanh(r)
    se = 1.0 / np.sqrt(n - 3)
    crit = norm.ppf(1 - (1 - conf) / 2)
    return (float(np.tanh(z - crit * se)), float(np.tanh(z + crit * se)))


def compute_nadig_de():
    """Wilcoxon SP1 vs non-targeting, identical to 11_crispr_validation_nadig_hepg2.py."""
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
    print(f"  DE table: {de.shape}, significant at FDR<0.1: {int((de.pval_adj < 0.1).sum())}",
          flush=True)
    print(f"  SP1 self log2FC: {de.loc[de.gene == TF, 'log2FC'].values}", flush=True)
    return de.set_index("gene")["log2FC"], n_sp1, n_nt


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    obs, n_sp1, n_nt = compute_nadig_de()

    rows, all_ok = [], True
    print(f"\n{'=' * 70}\nCorrelations against Nadig HepG2\n{'=' * 70}", flush=True)
    for line, path in LINE_PATHS.items():
        sig = pd.read_csv(os.path.join(path, "sp1_ko_signature_scenicplus_official.csv"))
        sig = sig.set_index("gene")["delta_mean"]
        common = sig.index.intersection(obs.index)
        no_sp1 = [g for g in common if g != TF]

        r, pr = pearsonr(sig.loc[common], obs.loc[common])
        rho, prho = spearmanr(sig.loc[common], obs.loc[common])
        r2, pr2 = pearsonr(sig.loc[no_sp1], obs.loc[no_sp1])
        rho2, prho2 = spearmanr(sig.loc[no_sp1], obs.loc[no_sp1])
        r2_lo, r2_hi = fisher_ci(r2, len(no_sp1))
        rho2_lo, rho2_hi = fisher_ci(rho2, len(no_sp1))

        rows.append({
            "line": line, "n_common": len(common), "n_noSP1": len(no_sp1),
            "n_cells_sp1": n_sp1, "n_cells_nt": n_nt,
            "pearson_r": r, "pearson_p": pr, "spearman_rho": rho, "spearman_p": prho,
            "pearson_r_noSP1": r2, "pearson_p_noSP1": pr2,
            "pearson_ci_lo_noSP1": r2_lo, "pearson_ci_hi_noSP1": r2_hi,
            "spearman_rho_noSP1": rho2, "spearman_p_noSP1": prho2,
            "spearman_ci_lo_noSP1": rho2_lo, "spearman_ci_hi_noSP1": rho2_hi,
        })
        print(f"  {line:9s} n={len(common):4d}  "
              f"Pearson without SP1 {r2:+.4f} (p={pr2:.3g})  "
              f"Spearman without SP1 {rho2:+.4f} (p={prho2:.3g})", flush=True)

        exp = EXPECTED[line]
        n_ok = len(common) == exp["n_common"]
        r_ok = abs(r2 - exp["pearson_r_noSP1"]) < TOL
        print(f"  {'':9s} control: n {len(common)} vs {exp['n_common']} {'OK' if n_ok else 'FAIL'}, "
              f"Pearson {r2:+.4f} vs {exp['pearson_r_noSP1']:+.4f} {'OK' if r_ok else 'FAIL'}",
              flush=True)
        all_ok &= (n_ok and r_ok)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_DIR, "nadig_rank_correlations.tsv"), sep="\t", index=False)

    if not all_ok:
        print("\nWARNING: the Nadig DE does not reproduce the published one. Check the "
              "scanpy and h5ad versions before using these numbers.", flush=True)

    md = ["# Pilot 4 with rank correlation", "",
          f"Wilcoxon DE over {n_sp1} SP1 cells and {n_nt} non-targeting cells, identical",
          "to that of script 11_, with Spearman, p values and Fisher intervals added.", "",
          f"Reproduces the published result: {'yes' if all_ok else 'NO, check'}", "",
          "| Line | n | Pearson without SP1 | 95% CI | p | Spearman without SP1 | 95% CI | p |",
          "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        md.append(
            f"| {r['line']} | {r['n_common']} | {r['pearson_r_noSP1']:+.3f} | "
            f"[{r['pearson_ci_lo_noSP1']:+.3f}, {r['pearson_ci_hi_noSP1']:+.3f}] | "
            f"{r['pearson_p_noSP1']:.3g} | {r['spearman_rho_noSP1']:+.3f} | "
            f"[{r['spearman_ci_lo_noSP1']:+.3f}, {r['spearman_ci_hi_noSP1']:+.3f}] | "
            f"{r['spearman_p_noSP1']:.3g} |")
    with open(os.path.join(OUT_DIR, "nadig_rank_correlations_summary.md"), "w") as fh:
        fh.write("\n".join(md))
    print("\n" + "\n".join(md), flush=True)


if __name__ == "__main__":
    main()
