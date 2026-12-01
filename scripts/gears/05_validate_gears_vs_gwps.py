"""
Held-out validation: GEARS zero-shot SP1 prediction vs Replogle GWPS SP1 KO real.

Setup:
  - GEARS trained on Replogle K562 essential (1093 perturbations, NO SP1).
  - Predicted SP1 KO transcriptome via gears_model.predict([['SP1']]) (zero-shot).
  - Real SP1 KO measured in Replogle GWPS (separate dataset, same lab/cell line, distinct guides).
  - Real delta computed as X[SP1_guide] - mean(X[non-targeting controls]).

Outputs:
  gears_vs_gwps_aligned_v2.csv      gene-level aligned table (real_lin, real_log, real_z, pred_delta)
  gears_vs_gwps_correlations_v2.csv Pearson + Spearman across 3 real-delta metrics
  gears_vs_gwps_topk_v2.csv         top-K signed and unsigned overlap
"""
import os
import sys
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats
from scipy.stats import hypergeom

# CESGA paths, overridable through environment variables as in
# scripts/celloracle_scenicplus/config.py, so that the script does not depend on
# a particular installation.
LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
STORE2 = os.environ.get("STORE2", "/path/to/STORE2")
OUT_DIR = os.environ.get(
    "GEARS_OUT_DIR", os.path.join(LUSTRE, "grn_limits", "gears_pilot"))
GEARS_SIG = os.environ.get(
    "GEARS_SIG", os.path.join(OUT_DIR, "sp1_ko_signature_gears.csv"))
GWPS_BULK = os.environ.get("GWPS_BULK", os.path.join(
    STORE2, "crispr-validation", "replogle_k562_gwps",
    "K562_gwps_raw_bulk_01.h5ad"))


def main():
    print("[1] Loading GEARS signature...", flush=True)
    gears = pd.read_csv(GEARS_SIG)
    print(f"  GEARS shape: {gears.shape}", flush=True)

    print("[2] Loading GWPS bulk...", flush=True)
    ad = sc.read_h5ad(GWPS_BULK)
    X = ad.X.toarray() if hasattr(ad.X, "toarray") else np.asarray(ad.X)

    idx = pd.Series(ad.obs.index.astype(str))
    sp1_mask = idx.str.contains("_SP1_", regex=False, na=False).values
    ntc_mask = idx.str.contains("non-targeting", regex=False, na=False).values
    print(f"  SP1 rows: {sp1_mask.sum()}, NTC rows: {ntc_mask.sum()}", flush=True)
    if sp1_mask.sum() == 0 or ntc_mask.sum() == 0:
        print("ERROR: SP1 or NTC missing", flush=True)
        sys.exit(1)

    X_sp1 = X[sp1_mask].mean(axis=0)
    X_ntc = X[ntc_mask].mean(axis=0)
    X_ntc_std = X[ntc_mask].std(axis=0)

    print("[3] Compute real delta in 3 metrics...", flush=True)
    delta_lin = X_sp1 - X_ntc
    delta_log = np.log2(X_sp1 + 1.0) - np.log2(X_ntc + 1.0)
    zscore = (X_sp1 - X_ntc) / np.where(X_ntc_std > 0, X_ntc_std, 1.0)

    sp1_var = np.where(ad.var.index == "ENSG00000185591")[0]
    if len(sp1_var) > 0:
        i = sp1_var[0]
        print(f"  SP1 KD efficiency: log2FC={delta_log[i]:+.3f} (X_sp1={X_sp1[i]:.3f}, X_ntc={X_ntc[i]:.3f})", flush=True)

    print("[4] Build aligned dataframe...", flush=True)
    gwps_df = pd.DataFrame({
        "ensg": ad.var.index.astype(str),
        "symbol": ad.var.gene_name.astype(str),
        "real_lin": delta_lin,
        "real_log": delta_log,
        "real_z": zscore,
    })
    gears_min = gears[["gene_ensg", "gene_symbol", "delta", "ctrl_mean", "sp1_ko_pred"]].rename(
        columns={"delta": "pred_delta"}
    )
    merged = gwps_df.merge(gears_min, left_on="ensg", right_on="gene_ensg", how="inner")
    merged = merged.dropna(subset=["real_lin", "real_log", "real_z", "pred_delta"])
    merged = merged[np.isfinite(merged.real_log)]
    print(f"  merged: {merged.shape}", flush=True)

    print("[5] Correlations (3 metrics)...", flush=True)
    corr_results = []
    for label in ["real_lin", "real_log", "real_z"]:
        p_r, p_p = stats.pearsonr(merged[label], merged.pred_delta)
        s_r, s_p = stats.spearmanr(merged[label], merged.pred_delta)
        print(f"  {label}: Pearson r={p_r:+.4f} p={p_p:.2e} | Spearman r={s_r:+.4f} p={s_p:.2e}", flush=True)
        corr_results.append({"metric": label, "pearson_r": p_r, "pearson_p": p_p, "spearman_r": s_r, "spearman_p": s_p})

    print("[6] Top-K signed and unsigned overlap (real_log vs pred_delta)...", flush=True)
    topk_results = []
    for k in [50, 100, 200, 500, 1000]:
        for direction, ascending in [("DOWN", True), ("UP", False)]:
            real_top = set(
                merged.nsmallest(k, "real_log").symbol if ascending
                else merged.nlargest(k, "real_log").symbol
            )
            pred_top = set(
                merged.nsmallest(k, "pred_delta").symbol if ascending
                else merged.nlargest(k, "pred_delta").symbol
            )
            overlap = len(real_top & pred_top)
            expected = (k * k) / len(merged)
            fold = overlap / expected if expected > 0 else float("nan")
            p = hypergeom.sf(overlap - 1, len(merged), k, k)
            print(f"  Top-{k} {direction}: overlap={overlap}/{expected:.1f} fold={fold:.2f}x p={p:.2e}", flush=True)
            topk_results.append({"k": k, "direction": direction, "overlap": overlap, "expected": expected, "fold": fold, "p": p})
        # ABS (top by |delta|)
        real_abs = set(merged.assign(a=merged.real_log.abs()).nlargest(k, "a").symbol)
        pred_abs = set(merged.assign(a=merged.pred_delta.abs()).nlargest(k, "a").symbol)
        overlap = len(real_abs & pred_abs)
        expected = (k * k) / len(merged)
        fold = overlap / expected if expected > 0 else float("nan")
        p = hypergeom.sf(overlap - 1, len(merged), k, k)
        print(f"  Top-{k} ABS:  overlap={overlap}/{expected:.1f} fold={fold:.2f}x p={p:.2e}", flush=True)
        topk_results.append({"k": k, "direction": "ABS", "overlap": overlap, "expected": expected, "fold": fold, "p": p})

    print("[7] Sign agreement on top-200 most-changed real...", flush=True)
    sub_top = merged.assign(a=merged.real_log.abs()).nlargest(200, "a")
    sign_top = (np.sign(sub_top.real_log) == np.sign(sub_top.pred_delta)).mean()
    print(f"  Sign agreement (top-200 most-changed real): {sign_top * 100:.1f}%", flush=True)

    print("[8] Save outputs...", flush=True)
    merged.to_csv(os.path.join(OUT_DIR, "gears_vs_gwps_aligned_v2.csv"), index=False)
    pd.DataFrame(corr_results).to_csv(os.path.join(OUT_DIR, "gears_vs_gwps_correlations_v2.csv"), index=False)
    pd.DataFrame(topk_results).to_csv(os.path.join(OUT_DIR, "gears_vs_gwps_topk_v2.csv"), index=False)

    print("\n=== HEADLINE ===", flush=True)
    p_r, _ = stats.pearsonr(merged.real_log, merged.pred_delta)
    s_r, _ = stats.spearmanr(merged.real_log, merged.pred_delta)
    print(f"Held-out validation: GEARS zero-shot SP1 vs Replogle GWPS SP1 KO real", flush=True)
    print(f"  N genes merged: {len(merged)}", flush=True)
    print(f"  Pearson  (log2FC): {p_r:+.3f}", flush=True)
    print(f"  Spearman (log2FC): {s_r:+.3f}", flush=True)
    print(f"  Sign agree top-200 real: {sign_top * 100:.1f}%", flush=True)


if __name__ == "__main__":
    main()
