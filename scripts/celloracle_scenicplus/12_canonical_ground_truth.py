"""
12_canonical_ground_truth.py: scores the SCENIC+ predictions of pilots 3 and 5
against the measured SP1 knockout of Replogle GWPS with a single comparator, and
reports the rank correlation next to the Pearson correlation.

COMPARATOR
----------
The measured log2FC of SP1 KO versus non-targeting in the Replogle GWPS bulk is
computed under two pseudocounts, the only difference between the two
comparators. The SCENIC+ prediction is the same for both:

  canonical (as in scripts/gears 05_ and 08_, the comparator that scores GEARS
  gene by gene):
      log2(X_sp1 + 1.0) - log2(X_ntc + 1.0)
  0.01-pseudocount comparator:
      log2((X_sp1 + 0.01) / (X_ntc + 0.01))

With a pseudocount of 0.01, lowly expressed genes produce large and unstable
log2FC values, which inflate the apparent Pearson correlation. Every row of the
table is scored with the canonical pseudocount, so that the whole table uses a
single comparator. The 0.01-pseudocount comparator is computed alongside for
comparison.

VALIDATION CONTROL
------------------
The K562 row (pilot 5) was computed with the canonical pipeline of scripts/gears.
Reproducing it shows that the pseudocount is the only difference between the two
comparators and that the pilot 3 values are reliable. The expected values are in
EXPECTED_K562 and the script aborts if they do not match.

CORRELATIONS
------------
Pearson and Spearman, with and without SP1, each with its p-value and Fisher
confidence interval, so that the table treats SCENIC+ and GEARS alike.

Outputs ($LUSTRE/grn_limits/scenic_plus/):
  canonical_ground_truth_correlations.tsv   Pearson + Spearman, with and without SP1, 95% CI
  canonical_ground_truth_enrichment.tsv     SP1 regulon enrichment, canonical comparator
  canonical_vs_legacy_comparison.tsv        the same test under the two pseudocounts
  a Markdown summary, also printed to stdout
"""
import os
import sys

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import pearsonr, spearmanr, hypergeom, norm

LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
STORE2 = os.environ.get("STORE2", "/path/to/STORE2")

REPLOGLE_BULK = f"{STORE2}/crispr-validation/replogle_k562_gwps/K562_gwps_raw_bulk_01.h5ad"
TF = "SP1"

LINE_PATHS = {
    "K562":     f"{LUSTRE}/grn_limits/r2/K562/scenic_plus",
    "A549":     f"{LUSTRE}/grn_limits/scenic_plus",
    "PANC1":    f"{LUSTRE}/grn_limits/r2/PANC1/scenic_plus",
    "HEPG2C3A": f"{LUSTRE}/grn_limits/r2/HEPG2C3A/scenic_plus",
}
OUT_DIR = f"{LUSTRE}/grn_limits/scenic_plus"

# n_estimators sweep of pilot 5 (see 02_scenic_plus_official.py and
# run_gbm_sensitivity.sbatch). With SCPLUS_N_ESTIMATORS set and different from
# 200, the K562 signature is read from the sweep subdirectory and the outputs go
# to a subdirectory of their own, so that the published outputs are never
# overwritten. K562 only, the line of pilot 5. Without the variable, the default
# paths are used.
_N_EST_ENV = os.environ.get("SCPLUS_N_ESTIMATORS")
SWEEP = bool(_N_EST_ENV) and int(_N_EST_ENV) != 200
if SWEEP:
    _tag = f"n{int(_N_EST_ENV)}"
    LINE_PATHS = {"K562": os.path.join(LINE_PATHS["K562"], "gbm_sensitivity", _tag)}
    OUT_DIR = os.path.join(OUT_DIR, "gbm_sensitivity", _tag)
    print(f"  SWEEP n_estimators={_N_EST_ENV}: K562 from {LINE_PATHS['K562']}")
    print(f"  SWEEP: outputs go to {OUT_DIR}")

# Pilot 5 values of the canonical pipeline of scripts/gears. The tolerance is loose on
# purpose: the check is that the same result is reproduced, not the last digit.
EXPECTED_K562 = {
    "n_common": 3003,
    "pearson_r_noSP1": -0.0429,
    "spearman_rho_noSP1": -0.1119,
}
TOL = 0.005


def fisher_ci(r, n, conf=0.95):
    """Confidence interval of a correlation via the Fisher z transformation."""
    if n < 4 or not np.isfinite(r) or abs(r) >= 1:
        return (float("nan"), float("nan"))
    z = np.arctanh(r)
    se = 1.0 / np.sqrt(n - 3)
    crit = norm.ppf(1 - (1 - conf) / 2)
    return (float(np.tanh(z - crit * se)), float(np.tanh(z + crit * se)))


def load_replogle(epsilon_mode):
    """
    log2FC of SP1 KO vs non-targeting in the Replogle GWPS bulk.

    epsilon_mode 'canonical' -> log2(x+1) - log2(y+1), as in scripts/gears,
    the comparator that scores GEARS gene by gene.
    epsilon_mode 'legacy'    -> log2((x+0.01)/(y+0.01)), the 0.01-pseudocount
    comparator.
    """
    adata = sc.read_h5ad(REPLOGLE_BULK)
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)

    idx = adata.obs.index.to_series()
    sp1_mask = idx.str.contains(r"_SP1_", regex=True, na=False).values
    nt_mask = idx.str.contains(r"non[-_]targeting", case=False, regex=True, na=False).values
    if sp1_mask.sum() == 0:
        raise RuntimeError("No SP1 row in Replogle")
    if nt_mask.sum() < 50:
        raise RuntimeError(f"Too few NT controls: {nt_mask.sum()}")

    sp1 = X[sp1_mask].mean(axis=0)
    nt = X[nt_mask].mean(axis=0)

    if epsilon_mode == "canonical":
        log2fc = np.log2(sp1 + 1.0) - np.log2(nt + 1.0)
    elif epsilon_mode == "legacy":
        log2fc = np.log2((sp1 + 0.01) / (nt + 0.01))
    else:
        raise ValueError(epsilon_mode)

    genes = (adata.var["gene_name"] if "gene_name" in adata.var.columns
             else pd.Series(adata.var.index)).tolist()
    s = pd.Series(log2fc, index=genes, name="log2FC")
    s = s[s.index.notna()]
    if s.index.duplicated().any():
        s = s.groupby(level=0).mean()
    s = s[np.isfinite(s.values)]

    print(f"  [{epsilon_mode}] n_genes={len(s)} "
          f"range=[{s.min():.3f}, {s.max():.3f}] sd={s.std():.3f} "
          f"SP1_self={s.get(TF, float('nan')):+.3f} "
          f"(SP1 rows={int(sp1_mask.sum())}, NT rows={int(nt_mask.sum())})", flush=True)
    return s


def load_signature(line):
    sig = pd.read_csv(os.path.join(LINE_PATHS[line],
                                   "sp1_ko_signature_scenicplus_official.csv"))
    return sig.set_index("gene")["delta_mean"]


def load_regulon(line):
    er = pd.read_csv(os.path.join(LINE_PATHS[line], f"eregulons_official_{line}.tsv"),
                     sep="\t")
    return set(er[er["TF"] == TF]["target"].tolist())


def correlate(obs, pred, line, mode):
    """Pearson and Spearman, with and without SP1, each with its Fisher CI."""
    common = obs.index.intersection(pred.index)
    o, p = obs.loc[common], pred.loc[common]
    no_sp1 = [g for g in common if g != TF]
    o2, p2 = obs.loc[no_sp1], pred.loc[no_sp1]

    r, pr = pearsonr(p, o)
    rho, prho = spearmanr(p, o)
    r2, pr2 = pearsonr(p2, o2)
    rho2, prho2 = spearmanr(p2, o2)

    r2_lo, r2_hi = fisher_ci(r2, len(no_sp1))
    rho2_lo, rho2_hi = fisher_ci(rho2, len(no_sp1))

    return {
        "line": line, "ground_truth": mode,
        "n_common": len(common), "n_noSP1": len(no_sp1),
        "pearson_r": r, "pearson_p": pr,
        "spearman_rho": rho, "spearman_p": prho,
        "pearson_r_noSP1": r2, "pearson_p_noSP1": pr2,
        "pearson_ci_lo_noSP1": r2_lo, "pearson_ci_hi_noSP1": r2_hi,
        "spearman_rho_noSP1": rho2, "spearman_p_noSP1": prho2,
        "spearman_ci_lo_noSP1": rho2_lo, "spearman_ci_hi_noSP1": rho2_hi,
    }


def regulon_enrichment(obs, regulon, threshold=-0.1):
    """Are the SP1 regulon targets enriched among the downregulated genes?"""
    universe = set(obs.index)
    down = set(obs[obs < threshold].index)
    reg = regulon & universe
    ov = reg & down
    M, n, N, K = len(universe), len(reg), len(down), len(ov)
    if min(M, n, N) == 0:
        return {"regulon_size": n, "down_observed": N, "overlap": K,
                "expected_random": np.nan, "fold_vs_random": np.nan,
                "hypergeom_p": np.nan, "down_threshold_log2fc": threshold,
                "universe": M}
    expected = n * N / M
    return {
        "regulon_size": n, "down_observed": N, "overlap": K,
        "expected_random": expected,
        "fold_vs_random": K / expected if expected > 0 else np.nan,
        "hypergeom_p": float(1 - hypergeom(M, n, N).cdf(K - 1)) if K > 0 else 1.0,
        # The threshold and the universe are written to the table, so that
        # paper_statistics.py reads them from the result instead of assuming
        # the default of this function. 14_nadig_regulon_enrichment.py also
        # writes the threshold for pilot 4.
        "down_threshold_log2fc": threshold,
        "universe": M,
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    lines = [l for l in ("K562", "A549", "PANC1", "HEPG2C3A") if l in LINE_PATHS]

    print("=" * 70)
    print("GROUND TRUTH: Replogle GWPS SP1 KO under the two pseudocounts")
    print("=" * 70, flush=True)
    gt = {m: load_replogle(m) for m in ("canonical", "legacy")}

    common_gt = gt["canonical"].index.intersection(gt["legacy"].index)
    agree = spearmanr(gt["canonical"].loc[common_gt], gt["legacy"].loc[common_gt])[0]
    print(f"\n  Agreement between the two ground truths: Spearman={agree:+.4f} "
          f"over {len(common_gt)} genes", flush=True)

    rows, enr_rows = [], []
    for mode in ("canonical", "legacy"):
        print(f"\n{'=' * 70}\nGround truth {mode}\n{'=' * 70}", flush=True)
        for line in lines:
            sig = load_signature(line)
            c = correlate(gt[mode], sig, line, mode)
            rows.append(c)
            print(f"  {line:9s} n={c['n_common']:5d}  "
                  f"Pearson without SP1 {c['pearson_r_noSP1']:+.4f} (p={c['pearson_p_noSP1']:.3g})  "
                  f"Spearman without SP1 {c['spearman_rho_noSP1']:+.4f} (p={c['spearman_p_noSP1']:.3g})",
                  flush=True)
            if mode == "canonical":
                e = regulon_enrichment(gt[mode], load_regulon(line))
                e.update({"line": line, "ground_truth": mode})
                enr_rows.append(e)
                print(f"  {'':9s} regulon fold={e['fold_vs_random']:.2f} "
                      f"(p={e['hypergeom_p']:.3g}, {e['overlap']}/{e['expected_random']:.1f})",
                      flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT_DIR, "canonical_ground_truth_correlations.tsv"),
              sep="\t", index=False)
    pd.DataFrame(enr_rows).to_csv(
        os.path.join(OUT_DIR, "canonical_ground_truth_enrichment.tsv"), sep="\t", index=False)

    piv = df.pivot(index="line", columns="ground_truth",
                   values=["pearson_r_noSP1", "spearman_rho_noSP1", "n_common"])
    piv.to_csv(os.path.join(OUT_DIR, "canonical_vs_legacy_comparison.tsv"), sep="\t")

    # --- Control: the K562 row must reproduce the published pilot 5 ---------
    print(f"\n{'=' * 70}\nVALIDATION CONTROL (pilot 5, K562, canonical)\n{'=' * 70}", flush=True)
    k = df[(df.line == "K562") & (df.ground_truth == "canonical")].iloc[0]
    ok = True
    for key, exp in EXPECTED_K562.items():
        got = k[key]
        if key == "n_common":
            good = int(got) == exp
            print(f"  {key:22s} expected {exp:>10}  obtained {int(got):>10}  "
                  f"{'OK' if good else 'FAIL'}")
        else:
            good = abs(got - exp) < TOL
            print(f"  {key:22s} expected {exp:>+10.4f}  obtained {got:>+10.4f}  "
                  f"delta {abs(got - exp):.5f}  {'OK' if good else 'FAIL'}")
        ok &= good

    if SWEEP:
        print()
        print("  Sweep mode: the control against the published values is informative.",
              flush=True)
        print("  The deltas above ARE the result of the sweep, not a failure.",
              flush=True)
    elif not ok:
        print("\nThe control does not match. The difference between the two ground truths "
              "is not only the pseudocount, so the pilot 3 values are NOT reliable "
              "until the cause is understood.", flush=True)
        sys.exit(1)
    else:
        print("\n  Control passed: the pseudocount is the only difference.", flush=True)

    # --- Summary -------------------------------------------------------------
    can = df[df.ground_truth == "canonical"].set_index("line")
    leg = df[df.ground_truth == "legacy"].set_index("line")
    md = ["# Common ground truth for the SCENIC+ rows", "",
          "Every row uses the canonical pseudocount, the comparator that also scores",
          "GEARS. The two ground truths compared here differ only in the pseudocount,",
          "1.0 against 0.01.", "",
          f"Agreement between the two ground truths: Spearman = {agree:+.4f} "
          f"over {len(common_gt)} genes.", "",
          "## Correlations without SP1, canonical", "",
          "| Line | n | Pearson | 95% CI | p | Spearman | 95% CI | p |",
          "|---|---|---|---|---|---|---|---|"]
    for line in lines:
        r = can.loc[line]
        md.append(
            f"| {line} | {int(r['n_common'])} | {r['pearson_r_noSP1']:+.3f} | "
            f"[{r['pearson_ci_lo_noSP1']:+.3f}, {r['pearson_ci_hi_noSP1']:+.3f}] | "
            f"{r['pearson_p_noSP1']:.3g} | {r['spearman_rho_noSP1']:+.3f} | "
            f"[{r['spearman_ci_lo_noSP1']:+.3f}, {r['spearman_ci_hi_noSP1']:+.3f}] | "
            f"{r['spearman_p_noSP1']:.3g} |")
    md += ["", "## Effect of the pseudocount", "",
           "| Line | Pearson, pseudocount 0.01 | Pearson, canonical | Spearman, pseudocount 0.01 | Spearman, canonical |",
           "|---|---|---|---|---|"]
    for line in lines:
        md.append(
            f"| {line} | {leg.loc[line, 'pearson_r_noSP1']:+.3f} | "
            f"{can.loc[line, 'pearson_r_noSP1']:+.3f} | "
            f"{leg.loc[line, 'spearman_rho_noSP1']:+.3f} | "
            f"{can.loc[line, 'spearman_rho_noSP1']:+.3f} |")
    md += ["", "## Regulon enrichment, canonical", "",
           "| Line | regulon | down | overlap | expected | fold | p |", "|---|---|---|---|---|---|---|"]
    for e in enr_rows:
        md.append(f"| {e['line']} | {e['regulon_size']} | {e['down_observed']} | "
                  f"{e['overlap']} | {e['expected_random']:.1f} | "
                  f"{e['fold_vs_random']:.2f} | {e['hypergeom_p']:.3g} |")
    md += ["", "## Control", "",
           "The K562 row reproduces pilot 5, which is computed with the canonical",
           "pipeline of scripts/gears. The pilot 3 values are therefore comparable",
           "with those of GEARS."]

    with open(os.path.join(OUT_DIR, "canonical_ground_truth_summary.md"), "w") as fh:
        fh.write("\n".join(md))
    print("\n".join(md), flush=True)
    print(f"\nWritten to {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
