"""
Head-to-head: SCENIC+ K562 (zero-shot SP1 KO) vs Replogle GWPS K562 SP1 KO real.

Mirror of `05_validate_gears_vs_gwps.py` but for the SCENIC+ official prediction
(file format `gene, delta_mean`). Same Replogle GWPS reference, so the resulting
metrics are directly comparable to the GEARS table.
"""
import os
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
OUT_DIR = os.environ.get("SCENIC_K562_DIR", os.path.join(
    LUSTRE, "grn_limits", "r2", "K562", "scenic_plus"))
SCENIC_SIG = os.environ.get("SCENIC_SIG", os.path.join(
    OUT_DIR, "sp1_ko_signature_scenicplus_official.csv"))
GWPS_BULK = os.environ.get("GWPS_BULK", os.path.join(
    STORE2, "crispr-validation", "replogle_k562_gwps",
    "K562_gwps_raw_bulk_01.h5ad"))


def main():
    print("[1] Loading SCENIC+ K562 signature...", flush=True)
    sp = pd.read_csv(SCENIC_SIG)
    sp = sp.rename(columns={"gene": "symbol", "delta_mean": "pred_delta"})
    print(f"  shape: {sp.shape}", flush=True)

    print("[2] Loading GWPS bulk...", flush=True)
    ad = sc.read_h5ad(GWPS_BULK)
    X = ad.X.toarray() if hasattr(ad.X, "toarray") else np.asarray(ad.X)
    idx = pd.Series(ad.obs.index.astype(str))
    sp1_mask = idx.str.contains("_SP1_", regex=False, na=False).values
    ntc_mask = idx.str.contains("non-targeting", regex=False, na=False).values
    print(f"  SP1: {sp1_mask.sum()}, NTC: {ntc_mask.sum()}", flush=True)
    delta_log = np.log2(X[sp1_mask].mean(axis=0) + 1.0) - np.log2(X[ntc_mask].mean(axis=0) + 1.0)
    gwps = pd.DataFrame({
        "symbol": ad.var.gene_name.astype(str),
        "real_log": delta_log,
    })

    print("[3] Merge by symbol...", flush=True)
    m = gwps.merge(sp[["symbol", "pred_delta"]], on="symbol", how="inner")
    m = m.dropna()
    m = m[np.isfinite(m.real_log) & np.isfinite(m.pred_delta)]
    print(f"  merged: {m.shape}", flush=True)

    p_r, p_p = stats.pearsonr(m.real_log, m.pred_delta)
    s_r, s_p = stats.spearmanr(m.real_log, m.pred_delta)
    print(f"\n=== SCENIC+ K562 vs Replogle GWPS K562 (real) ===", flush=True)
    print(f"  Pearson  r={p_r:+.4f} (p={p_p:.2e})", flush=True)
    print(f"  Spearman r={s_r:+.4f} (p={s_p:.2e})", flush=True)

    print("\n=== Top-K overlap (signed) ===", flush=True)
    rows = []
    for k in [50, 100, 200, 500]:
        for direction, ascending in [("DOWN", True), ("UP", False)]:
            real_top = set(
                m.nsmallest(k, "real_log").symbol if ascending
                else m.nlargest(k, "real_log").symbol
            )
            pred_top = set(
                m.nsmallest(k, "pred_delta").symbol if ascending
                else m.nlargest(k, "pred_delta").symbol
            )
            overlap = len(real_top & pred_top)
            expected = (k * k) / len(m)
            fold = overlap / expected if expected > 0 else float("nan")
            p = hypergeom.sf(overlap - 1, len(m), k, k)
            print(f"  Top-{k} {direction}: {overlap}/{expected:.1f} fold={fold:.2f}x p={p:.2e}", flush=True)
            rows.append({"k": k, "direction": direction, "overlap": overlap, "expected": expected, "fold": fold, "p": p})

    sub = m.assign(a=m.real_log.abs()).nlargest(200, "a")
    sign = (np.sign(sub.real_log) == np.sign(sub.pred_delta)).mean()
    print(f"\n  Sign agreement top-200 most-changed real: {sign * 100:.1f}%", flush=True)

    m.to_csv(os.path.join(OUT_DIR, "scenicplus_vs_gwps_aligned.csv"), index=False)
    pd.DataFrame(rows).to_csv(os.path.join(OUT_DIR, "scenicplus_vs_gwps_topk.csv"), index=False)


if __name__ == "__main__":
    main()
