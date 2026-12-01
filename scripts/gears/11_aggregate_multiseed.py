"""Aggregates the multi-seed GEARS replicates and measures whether pilot 6 is stable.

Answers three questions, in order of importance:
  1. How well each seed, on its own, correlates with the measured SP1 KO.
     If all give a high r, the result of the primary run is not a seed artefact.
  2. How similar the seeds are to each other. This is the internal check: low
     agreement between replicates together with a high r against the
     measurement would be odd and would call for a closer look.
  3. The top-K downregulated genes, the metric of the head-to-head.

Runs on CESGA after the array, or locally if the CSV files are copied.

Usage:
    python 11_aggregate_multiseed.py [dir_with_seed_*] [aligned_csv_path]
"""
import os
import sys
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, hypergeom

LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
SEED_DIR = sys.argv[1] if len(sys.argv) > 1 else os.environ.get(
    "GEARS_MULTISEED_DIR",
    os.path.join(LUSTRE, "grn_limits", "gears_multiseed"))
# The measured KO: the aligned real_log of 05_validate_gears_vs_gwps.py
# (unnormalised comparator), the one used for pilots 5 and 6.
ALIGNED = sys.argv[2] if len(sys.argv) > 2 else os.environ.get(
    "GEARS_ALIGNED",
    os.path.join(os.environ.get("HOME", "/path/to/HOME"),
                 "gears", "bundle", "gears_vs_gwps_aligned_v2.csv"))

seed_dirs = sorted(
    d for d in os.listdir(SEED_DIR) if d.startswith("seed_")
) if os.path.isdir(SEED_DIR) else []
if not seed_dirs:
    sys.exit(f"No seed_* subdirectories in {SEED_DIR}")

print(f"Replicates found: {', '.join(seed_dirs)}\n")

ref = pd.read_csv(ALIGNED)[["symbol", "real_log"]].drop_duplicates("symbol")

sigs = {}
rows = []
for d in seed_dirs:
    seed = d.replace("seed_", "")
    path = os.path.join(SEED_DIR, d, "sp1_ko_signature_gears.csv")
    if not os.path.exists(path):
        print(f"  [WARNING] missing {path}, incomplete replicate")
        continue
    sig = pd.read_csv(path)
    sig = sig.rename(columns={"gene_symbol": "symbol", "delta": "pred_delta"})
    sig = sig.drop_duplicates("symbol")
    sigs[seed] = sig.set_index("symbol")["pred_delta"]

    m = ref.merge(sig[["symbol", "pred_delta"]], on="symbol", how="inner")
    r, rp = pearsonr(m.pred_delta, m.real_log)
    s, sp = spearmanr(m.pred_delta, m.real_log)

    # top-K down, the metric of the head-to-head
    k = 100
    real_down = set(m.nsmallest(k, "real_log").symbol)
    pred_down = set(m.nsmallest(k, "pred_delta").symbol)
    ov = len(real_down & pred_down)
    exp = k * k / len(m)
    p_ov = hypergeom.sf(ov - 1, len(m), k, k)

    rows.append(
        {
            "seed": seed,
            "n": len(m),
            "pearson_r": r,
            "pearson_p": rp,
            "spearman_rho": s,
            "top100_down_overlap": ov,
            "top100_down_fold": ov / exp if exp else np.nan,
            "top100_down_p": p_ov,
        }
    )

res = pd.DataFrame(rows)
print("=== Each seed against the measured SP1 KO ===")
print(res.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

print("\n=== Summary across replicates ===")
for col in ["pearson_r", "spearman_rho", "top100_down_overlap"]:
    v = res[col]
    print(f"  {col:22s} mean {v.mean():.4f}  sd {v.std():.4f}  min {v.min():.4f}  max {v.max():.4f}")

# Agreement between replicates
print("\n=== Agreement between pairs of seeds ===")
pair_rows = []
for a, b in combinations(sorted(sigs), 2):
    common = sigs[a].index.intersection(sigs[b].index)
    r, _ = pearsonr(sigs[a][common], sigs[b][common])
    top_a = set(sigs[a][common].nsmallest(100).index)
    top_b = set(sigs[b][common].nsmallest(100).index)
    pair_rows.append(
        {"pair": f"{a} vs {b}", "n": len(common), "pearson_r": r,
         "top100_down_shared": len(top_a & top_b)}
    )
pairs = pd.DataFrame(pair_rows)
print(pairs.to_string(index=False, float_format=lambda v: f"{v:.4g}"))

out_dir = SEED_DIR
res.to_csv(os.path.join(out_dir, "multiseed_vs_real.csv"), index=False)
pairs.to_csv(os.path.join(out_dir, "multiseed_pairwise.csv"), index=False)
print(f"\nWrote multiseed_vs_real.csv and multiseed_pairwise.csv to {out_dir}")

# Robustness criterion, defined on the unnormalised comparator: the result of
# the primary run (r=+0.368, top-100 down=22) is robust if every replicate keeps
# r>0.25 and a significantly enriched top-100.
if not res.empty:
    robust = bool((res.pearson_r > 0.25).all() and (res.top100_down_p < 0.01).all())
    print(f"\nVERDICT: {'ROBUST' if robust else 'NOT ROBUST'} "
          f"(criterion: every seed with r>0.25 and top-100 down p<0.01)")
    print(f"  minimum r observed: {res.pearson_r.min():.4f}")
    print(f"  maximum top-100 p:  {res.top100_down_p.max():.3g}")
