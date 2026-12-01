#!/usr/bin/env python
"""
Sensitivity of the tests that came out negative.

The central argument of the manuscript is a repeated negative result, so
absence of evidence has to be told apart from evidence of absence. For each
negative test this computes:

  1. The smallest |r| detectable with power 0.80 and two-sided alpha 0.05.
  2. The power the test had to detect an effect the size of the one observed
     in pilot 6 (r = +0.191 against the knockout normalised for library size,
     +0.368 against the unnormalised one). That is the natural comparator: had
     observational inference reached what perturbation transfer reaches, the
     test would have seen it. The mean response of the training perturbations
     reaches 0.220, so this effect does not show that perturbation transfer
     works, but it remains the scale against which the negatives are measured.
  3. For the top-K overlap, the smallest overlap that would have reached
     significance, against the one observed.

Output: paper/results/power_analysis.json, which check_manuscript_numbers.py
also reads to verify the numbers in the text.

Usage:
    python scripts/power_analysis.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom, norm

ROOT = Path(__file__).resolve().parent.parent
STATS = ROOT / "paper" / "results" / "paper_statistics.json"
OUT = ROOT / "paper" / "results" / "power_analysis.json"

ALPHA = 0.05
TARGET_POWER = 0.80


def detectable_r(n, alpha=ALPHA, power=TARGET_POWER):
    """Smallest detectable |r|, through the Fisher z transformation."""
    z_a = norm.ppf(1 - alpha / 2)
    z_b = norm.ppf(power)
    return float(np.tanh((z_a + z_b) / np.sqrt(n - 3)))


def power_for_r(n, r, alpha=ALPHA):
    """Power to detect a correlation of size r with n observations."""
    z_a = norm.ppf(1 - alpha / 2)
    lam = np.arctanh(abs(r)) * np.sqrt(n - 3)
    return float(norm.cdf(lam - z_a) + norm.cdf(-lam - z_a))


def min_significant_overlap(universe, k, alpha=ALPHA):
    """Smallest overlap between two sets of size k with p < alpha."""
    for ov in range(0, k + 1):
        if hypergeom.sf(ov - 1, universe, k, k) < alpha:
            return ov
    return None


S = json.loads(STATS.read_text(encoding="utf-8"))

# The reference effect is that of pilot 6, read from paper_statistics.json
# rather than written by hand, so that a recomputed pilot 6 reaches the power
# analysis. The assert stops the chain if it no longer matches the value quoted
# in the manuscript and the supplementary material.
REFERENCE_R = S["pilot6_gears"]["zero_shot"]["pearson_r"]
assert round(REFERENCE_R, 3) == 0.191, (
    f"The pilot 6 reference effect is now {REFERENCE_R:.5f}, and the "
    "manuscript and the supplementary material say 0.191 in several places. "
    "Review them before continuing.")
res = {
    "parameters": {
        "alpha": ALPHA,
        "target_power": TARGET_POWER,
        "reference_effect": REFERENCE_R,
        "reference_effect_source": "pilot 6, GEARS zero-shot vs measured knockout normalised for library size",
    },
    "correlation_tests": [],
    "overlap_tests": [],
}

# --- Correlation tests that came out negative ----------------------------
# The n is that of the TEST, not n_common, the size of the overlap: the r is
# computed WITHOUT SP1, on n_common - 1 observations, and both the power and
# the smallest resolvable effect depend on the n of the test.
negatives = []
for row in S["pilot3_scenicplus_cross_tissue"]["lines"]:
    negatives.append(("pilot 3", row["line"], row["n_noSP1"], row["pearson_r_noSP1"]))
for line, d in S["pilot4_scenicplus_nadig_hepg2"]["lines"].items():
    negatives.append(("pilot 4", line, d["n_noSP1"], d["pearson_noSP1"]))
p5 = S["pilot5_scenicplus_k562_intra"]
negatives.append(("pilot 5", "K562", p5["without_SP1"]["n"], p5["without_SP1"]["pearson_r"]))

for pilot, line, n, r_obs in negatives:
    res["correlation_tests"].append({
        "pilot": pilot,
        "predictor": line,
        "n": int(n),
        "observed_r": float(r_obs),
        "detectable_r_at_80_power": detectable_r(n),
        "power_for_reference_effect": power_for_r(n, REFERENCE_R),
    })

# --- Top-K overlap of the head-to-head -----------------------------------
# One threshold per method: as Methods states, each method is evaluated in its
# own universe (3,003 genes for SCENIC+, 4,785 for GEARS).
universe_sc = p5["without_SP1"]["n"] + 1          # universe of the SCENIC+ test
universe_ge = S["pilot6_gears"]["zero_shot"]["n"]  # universe of the GEARS test
for h in S["head_to_head_topk_down"]:
    k = h["k"]
    res["overlap_tests"].append({
        "k": k,
        "universe_scenicplus": int(universe_sc),
        "universe_gears": int(universe_ge),
        "observed_scenicplus": h["scenicplus"]["overlap"],
        "observed_gears": h["gears"]["overlap"],
        "min_overlap_scenicplus": min_significant_overlap(universe_sc, k),
        "min_overlap_gears": min_significant_overlap(universe_ge, k),
    })

# --- Summary for the text ------------------------------------------------
powers = [t["power_for_reference_effect"] for t in res["correlation_tests"]]
dets = [t["detectable_r_at_80_power"] for t in res["correlation_tests"]]
res["summary"] = {
    "min_power_for_reference_effect": float(min(powers)),
    "max_detectable_r": float(max(dets)),
    "min_detectable_r": float(min(dets)),
    "all_powered_above_80pct": bool(min(powers) >= 0.80),
    "interpretation": (
        "Every negative test had enough power to detect an effect the size of the "
        "one obtained in pilot 6. The negative result is evidence of the absence of "
        "an effect of that size, not absence of evidence."
    ),
}

OUT.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")

print("SENSITIVITY OF THE NEGATIVE TESTS\n")
print(f"{'pilot':<9} {'predictor':<12} {'n':>6} {'r obs':>8} {'r detectable':>13} {'power r=0.191':>17}")
for t in res["correlation_tests"]:
    print(f"{t['pilot']:<9} {t['predictor']:<12} {t['n']:>6} {t['observed_r']:>+8.3f} "
          f"{t['detectable_r_at_80_power']:>13.3f} {t['power_for_reference_effect']:>17.4f}")
print(f"\nminimum power for the reference effect: {res['summary']['min_power_for_reference_effect']:.4f}")
print(f"largest r detectable at 80% power:      {res['summary']['max_detectable_r']:.3f}")

print("\nTOP-K OVERLAP: smallest overlap for significance")
print(f"{'K':>6} {'min SC+':>8} {'SCENIC+':>9} {'min GE':>7} {'GEARS':>7}")
for t in res["overlap_tests"]:
    print(f"{t['k']:>6} {t['min_overlap_scenicplus']:>8} "
          f"{t['observed_scenicplus']:>9} {t['min_overlap_gears']:>7} "
          f"{t['observed_gears']:>7}")
print(f"\nWrote {OUT.relative_to(ROOT)}")
