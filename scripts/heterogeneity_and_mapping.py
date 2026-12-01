#!/usr/bin/env python
"""
Heterogeneity across cell lines and traceability of the identifier mapping.

HETEROGENEITY. Pilots 3 and 4 aggregate several cell lines and the text reports
a range. A range hides whether the lines agree with each other or one of them
behaves differently, so Cochran's Q and I2 are computed on the Fisher
z-transformed correlations, with the pooled effect from a DerSimonian-Laird
random-effects model. The same is done for the cross-line correlations of
pilot 1, as a check of internal consistency.

IDENTIFIER MAPPING. The analyses align prediction and measurement by Ensembl
identifier for GEARS and by gene symbol for SCENIC+, and genes are lost at
each step. How many are lost, and where, has to
be documented, so the loss is quantified for each alignment.

Output: paper/results/heterogeneity_and_mapping.json

Usage:
    python scripts/heterogeneity_and_mapping.py
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
STATS = ROOT / "paper" / "results" / "paper_statistics.json"
OUT = ROOT / "paper" / "results" / "heterogeneity_and_mapping.json"

S = json.loads(STATS.read_text(encoding="utf-8"))


def meta_correlations(entries):
    """
    Meta-analysis of correlations on the Fisher z scale.
    entries: list of (label, r, n).
    """
    z = np.array([np.arctanh(r) for _, r, _ in entries])
    w = np.array([n - 3 for _, _, n in entries], dtype=float)   # 1/var
    z_fixed = float((w * z).sum() / w.sum())

    Q = float((w * (z - z_fixed) ** 2).sum())
    k = len(entries)
    df = k - 1
    p_Q = float(chi2.sf(Q, df)) if df > 0 else float("nan")
    I2 = float(max(0.0, (Q - df) / Q * 100)) if Q > 0 else 0.0

    # DerSimonian-Laird
    C = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    w_r = 1.0 / (1.0 / w + tau2)
    z_random = float((w_r * z).sum() / w_r.sum())
    se_random = float(np.sqrt(1.0 / w_r.sum()))

    return {
        "per_study": [
            {"label": lab, "r": float(r), "n": int(n)} for lab, r, n in entries
        ],
        "Q": Q, "df": df, "p_heterogeneity": p_Q, "I2_percent": I2, "tau2": tau2,
        "pooled_r_fixed": float(np.tanh(z_fixed)),
        "pooled_r_random": float(np.tanh(z_random)),
        "pooled_r_random_ci95": [
            float(np.tanh(z_random - 1.96 * se_random)),
            float(np.tanh(z_random + 1.96 * se_random)),
        ],
        "heterogeneous": bool(p_Q < 0.10) if df > 0 else False,
    }


res = {"heterogeneity": {}, "id_mapping": {}}

# --- Pilot 3: three lines against the same K562 KO -----------------------
# n_noSP1, not n_common. The r excludes SP1 and is therefore computed on one
# observation fewer, and that n enters the model as the weight (n - 3). The
# same convention is used in power_analysis.py and multiplicity_and_ci.py.
p3 = [(r["line"], r["pearson_r_noSP1"], r["n_noSP1"])
      for r in S["pilot3_scenicplus_cross_tissue"]["lines"]]
res["heterogeneity"]["pilot3_cross_tissue"] = meta_correlations(p3)

# --- Pilot 4: three lines against the HepG2 KO --------------------------
p4 = [(k, v["pearson_noSP1"], v["n_noSP1"])
      for k, v in S["pilot4_scenicplus_nadig_hepg2"]["lines"].items()]
res["heterogeneity"]["pilot4_nadig"] = meta_correlations(p4)

# --- Pilot 1: internal consistency across CellOracle lines --------------
p1 = [(c["pair"], c["pearson_r"], c["n_shared"])
      for c in S["pilot1_celloracle"]["cross_line_correlations"]]
res["heterogeneity"]["pilot1_internal"] = meta_correlations(p1)

# --- Identifier mapping --------------------------------------------------
# The v3 tables carry both comparators and have the same rows as the aligned
# tables with the unnormalised comparator alone. The rows are all that is used
# here.
g = pd.read_csv(RES / "gears_pilot" / "gears_vs_gwps_aligned_v3.csv")
sc = pd.read_csv(RES / "scenicplus_k562_gwps" / "scenicplus_vs_gwps_aligned_v3.csv")
sig = pd.read_csv(RES / "gears_pilot" / "sp1_ko_signature_gears.csv")

n_model = len(sig)
n_aligned_gears = len(g)
n_aligned_scenic = len(sc)
dup_sig = int(sig["gene_symbol"].duplicated().sum()) if "gene_symbol" in sig.columns else None
shared = len(set(g.symbol) & set(sc.symbol))

res["id_mapping"] = {
    "gears_model_genes": int(n_model),
    "gears_aligned_to_measurement": int(n_aligned_gears),
    "gears_lost": int(n_model - n_aligned_gears),
    "gears_lost_pct": float((n_model - n_aligned_gears) / n_model * 100),
    "gears_duplicate_symbols_in_signature": dup_sig,
    "scenicplus_aligned_to_measurement": int(n_aligned_scenic),
    "genes_shared_by_both_methods": int(shared),
    "note": (
        "The genes lost in the GEARS alignment are model genes whose Ensembl "
        "identifier is not among the measured genes. The two methods start from "
        "different gene sets, which is why the head-to-head is scored on the "
        "intersection of each method's genes with the measurement."
    ),
}

OUT.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")

print("HETEROGENEITY ACROSS LINES\n")
for name, h in res["heterogeneity"].items():
    print(f"--- {name}")
    for st in h["per_study"]:
        print(f"      {st['label']:<18} r={st['r']:+.3f}  n={st['n']:,}")
    print(f"      Q={h['Q']:.2f} (df={h['df']}), p={h['p_heterogeneity']:.3f}, "
          f"I2={h['I2_percent']:.1f}%  ->  {'HETEROGENEOUS' if h['heterogeneous'] else 'homogeneous'}")
    print(f"      pooled (random) r={h['pooled_r_random']:+.3f} "
          f"[{h['pooled_r_random_ci95'][0]:+.3f}, {h['pooled_r_random_ci95'][1]:+.3f}]\n")

m = res["id_mapping"]
print("IDENTIFIER MAPPING\n")
print(f"  genes in the GEARS model            : {m['gears_model_genes']:,}")
print(f"  aligned with the measurement        : {m['gears_aligned_to_measurement']:,}")
print(f"  lost                                : {m['gears_lost']:,} ({m['gears_lost_pct']:.1f}%)")
print(f"  duplicate symbols in the signature  : {m['gears_duplicate_symbols_in_signature']}")
print(f"  SCENIC+ universe                    : {m['scenicplus_aligned_to_measurement']:,}")
print(f"  shared by both methods              : {m['genes_shared_by_both_methods']:,}")
print(f"\nWrote {OUT.relative_to(ROOT)}")
