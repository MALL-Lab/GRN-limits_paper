#!/usr/bin/env python
"""
Global multiple-comparison correction and confidence intervals.

Benjamini-Hochberg correction is applied once over the union of all the tests
that contribute to a conclusion, across the whole manuscript rather than pilot
by pilot, and a 95% confidence interval is added for every correlation and
every enrichment.

The inventory of tests is read from paper_statistics.json, not written by hand.

Why it matters here: almost every test in the manuscript is NEGATIVE. Multiple
comparison correction can only remove significance, never add it, so it cannot
rescue a negative. Where it does bite is on the POSITIVE claims (direction
"positive" below), and the point is to check that they survive.

Output: paper/results/multiplicity_and_ci.json

Usage:
    python scripts/multiplicity_and_ci.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

ROOT = Path(__file__).resolve().parent.parent
STATS = ROOT / "paper" / "results" / "paper_statistics.json"
OUT = ROOT / "paper" / "results" / "multiplicity_and_ci.json"

ALPHA = 0.05


def fisher_ci(r, n, conf=0.95):
    """CI of a Pearson correlation through the Fisher z transformation."""
    if n < 4:
        return (float("nan"), float("nan"))
    z = np.arctanh(r)
    se = 1.0 / np.sqrt(n - 3)
    crit = norm.ppf(1 - (1 - conf) / 2)
    return (float(np.tanh(z - crit * se)), float(np.tanh(z + crit * se)))


def fold_ci(observed, expected, conf=0.95):
    """
    CI of the enrichment, treating the overlap as Poisson. A reasonable
    approximation when the overlap is small relative to the universe, which
    holds for every top-K here.
    """
    if observed == 0:
        hi = 3.689 / expected      # exact Poisson upper limit for 0 events
        return (0.0, float(hi))
    crit = norm.ppf(1 - (1 - conf) / 2)
    lo = observed * (1 - 1 / (9 * observed) - crit / (3 * np.sqrt(observed))) ** 3
    hi = (observed + 1) * (1 - 1 / (9 * (observed + 1)) + crit / (3 * np.sqrt(observed + 1))) ** 3
    return (float(lo / expected), float(hi / expected))


def benjamini_hochberg(pvals):
    """BH q-values. Returns a list aligned with the input."""
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = np.array(pvals)[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty(n)
    out[order] = q
    return out.tolist()


S = json.loads(STATS.read_text(encoding="utf-8"))
tests = []

# --- Correlations --------------------------------------------------------
p5 = S["pilot5_scenicplus_k562_intra"]
p6 = S["pilot6_gears"]

# Both statistics are listed here, and one primary statistic per comparison is
# marked further down. The Spearman is reported as a sensitivity analysis and
# also enters the wide family, which is reported alongside.
#
# The n of each test is the number of observations that entered it, not the
# size of the overlap: SP1 is excluded from these correlations, so it is
# n_noSP1. With n_common the Fisher interval would come from a sample size that
# is not that of the test.
for row in S["pilot3_scenicplus_cross_tissue"]["lines"]:
    tests.append({
        "family": "correlation", "pilot": "pilot 3", "label": f"SCENIC+ {row['line']} vs K562 KO",
        "statistic": "pearson_noSP1", "estimate": row["pearson_r_noSP1"],
        "n": row["n_noSP1"], "p": row["pearson_p_noSP1"], "direction": "negative",
    })
    tests.append({
        "family": "correlation", "pilot": "pilot 3",
        "label": f"SCENIC+ {row['line']} vs K562 KO, Spearman",
        "statistic": "spearman_noSP1", "estimate": row["spearman_rho_noSP1"],
        "n": row["n_noSP1"], "p": row["spearman_p_noSP1"], "direction": "negative",
    })

for line, d in S["pilot4_scenicplus_nadig_hepg2"]["lines"].items():
    tests.append({
        "family": "correlation", "pilot": "pilot 4", "label": f"SCENIC+ {line} vs HepG2 KO",
        "statistic": "pearson_noSP1", "estimate": d["pearson_noSP1"],
        "n": d["n_noSP1"], "p": d["p"], "direction": "negative",
    })
    tests.append({
        "family": "correlation", "pilot": "pilot 4",
        "label": f"SCENIC+ {line} vs HepG2 KO, Spearman",
        "statistic": "spearman_noSP1", "estimate": d["spearman_rho_noSP1"],
        "n": d["n_noSP1"], "p": d["spearman_p_noSP1"], "direction": "negative",
    })

tests.append({
    "family": "correlation", "pilot": "pilot 5", "label": "SCENIC+ K562 vs K562 KO, SP1 excluded",
    "statistic": "pearson_noSP1", "estimate": p5["without_SP1"]["pearson_r"],
    "n": p5["without_SP1"]["n"], "p": p5["without_SP1"]["pearson_p"], "direction": "negative",
})
tests.append({
    "family": "correlation", "pilot": "pilot 5", "label": "SCENIC+ K562 vs K562 KO, Spearman",
    "statistic": "spearman_noSP1", "estimate": p5["without_SP1"]["spearman_rho"],
    "n": p5["without_SP1"]["n"], "p": p5["without_SP1"]["spearman_p"], "direction": "negative",
})
tests.append({
    "family": "correlation", "pilot": "pilot 6", "label": "GEARS vs K562 KO, Pearson",
    "statistic": "pearson", "estimate": p6["zero_shot"]["pearson_r"],
    "n": p6["zero_shot"]["n"], "p": p6["zero_shot"]["pearson_p"], "direction": "positive",
})
tests.append({
    "family": "correlation", "pilot": "pilot 6", "label": "GEARS vs K562 KO, Spearman",
    "statistic": "spearman", "estimate": p6["zero_shot"]["spearman_rho"],
    "n": p6["zero_shot"]["n"], "p": p6["zero_shot"]["spearman_p"], "direction": "positive",
})
for c in S["pilot1_celloracle"]["cross_line_correlations"]:
    tests.append({
        "family": "correlation", "pilot": "pilot 1", "label": f"cross-line {c['pair']}",
        "statistic": "pearson", "estimate": c["pearson_r"], "n": c["n_shared"],
        "p": c["pearson_p"], "direction": "positive",
    })
    # The pilot 1 Spearman is reported in the pilot 1 table and quoted in the
    # main text. As the legend of the FDR table defines it, the wide family
    # corrects over every statistic as its own test, so these three belong to
    # it.
    tests.append({
        "family": "correlation", "pilot": "pilot 1",
        "label": f"cross-line {c['pair']}, Spearman",
        "statistic": "spearman", "estimate": c["spearman_rho"], "n": c["n_shared"],
        "p": c["spearman_p"], "direction": "positive",
    })

# --- Enrichments ---------------------------------------------------------
for h in S["head_to_head_topk_down"]:
    for meth in ("scenicplus", "gears"):
        d = h[meth]
        # The expected overlap comes from paper_statistics.py, computed as
        # K*K/universe. Rebuilding it as overlap/fold would be undefined in a
        # row with fold 0 and would reach fold_ci as NaN.
        exp = d["expected"]
        tests.append({
            "family": "enrichment", "pilot": "head-to-head",
            "label": f"{meth} top-{h['k']} down", "statistic": "fold",
            "estimate": d["fold"], "observed": d["overlap"], "expected": exp,
            "p": d["p"], "direction": "positive" if meth == "gears" else "negative",
        })
for c in S["head_to_head_canonical"]:
    for meth in ("scenicplus", "gears"):
        d = c[meth]
        exp = d["overlap"] / d["fold"] if d["fold"] else float("nan")
        tests.append({
            "family": "enrichment", "pilot": "canonical",
            "label": f"{meth} {c['source']}", "statistic": "fold",
            "estimate": d["fold"], "observed": d["overlap"], "expected": exp,
            "p": d["p"], "direction": "positive" if meth == "gears" else "negative",
        })
reg = p5["regulon_enrichment"]
tests.append({
    "family": "enrichment", "pilot": "pilot 5", "label": "SP1 regulon vs downregulated",
    "statistic": "fold", "estimate": reg["fold_vs_random"], "observed": reg["overlap"],
    "expected": reg["expected_random"], "p": reg["hypergeom_p"], "direction": "negative",
})
# The pilot 4 regulon enrichment is computed with the same criterion as the
# rest of the table, is a test of the same kind as that of pilot 5 and supports
# the same conclusion, so it belongs to the family.
reg4 = S["pilot4_scenicplus_nadig_hepg2"]["regulon_enrichment"]
tests.append({
    "family": "enrichment", "pilot": "pilot 4",
    "label": "SP1 regulon HEPG2C3A vs HepG2 downregulated",
    "statistic": "fold", "estimate": reg4["fold_vs_random"], "observed": reg4["overlap"],
    "expected": reg4["expected_random"], "p": reg4["hypergeom_p"], "direction": "negative",
})
# The regulon enrichments of the three pilot 3 lines and of the two
# cross-tissue lines of pilot 4 are in Table 2 and are of the same kind as those
# of pilots 4 and 5. Additional file 3 places every test that contributes to a
# conclusion in a single family, so these five are included.
for _ln in S["pilot3_scenicplus_cross_tissue"]["lines"]:
    _e = _ln["regulon_enrichment"]
    tests.append({
        "family": "enrichment", "pilot": "pilot 3",
        "label": f"SP1 regulon {_ln['line']} vs K562 downregulated",
        "statistic": "fold", "estimate": _e["fold_vs_random"], "observed": _e["overlap"],
        "expected": _e["expected_random"], "p": _e["hypergeom_p"], "direction": "negative",
    })
for _ln in ("A549", "PANC1"):
    _e = S["pilot4_scenicplus_nadig_hepg2"]["lines"][_ln]["regulon_enrichment"]
    tests.append({
        "family": "enrichment", "pilot": "pilot 4",
        "label": f"SP1 regulon {_ln} vs HepG2 downregulated",
        "statistic": "fold", "estimate": _e["fold_vs_random"], "observed": _e["overlap"],
        "expected": _e["expected_random"], "p": _e["hypergeom_p"], "direction": "negative",
    })
# The main text uses the three overlap enrichments of pilot 1 as evidence
# ("their most downregulated genes overlap 4.25 to 6.82 times more than expected
# by chance"). They are enrichments with a hypergeometric p, the same kind of
# test as the head-to-head and canonical rows, so they are primary.
for o in S["pilot1_celloracle"]["pairwise_overlap_enrichment"]:
    tests.append({
        "family": "enrichment", "pilot": "pilot 1", "label": f"overlap {o['pair']}",
        "statistic": "fold", "estimate": o["enrichment"], "observed": o["overlap"],
        "expected": o["expected"], "p": o["p"], "direction": "positive",
    })

# --- Trivial reference and specificity of pilot 6 --------------------------
# The three statistics of the two pilot 6 tests: Delta r of GEARS against the
# mean response of the training perturbations, with a one-sided bootstrap p and
# a gene-bootstrap CI, and the rank of SP1 among the strong Replogle knockouts
# by raw and by centred similarity, with empirical p equal to rank / N. What the
# text claims about them is an absence, as for the negatives, hence direction
# negative. They carry their own CI, or none.
_tr = S["pilot6_trivial_reference"]["runs"]["published"]
tests.append({
    "family": "trivial_reference", "pilot": "pilot 6",
    "label": "GEARS minus mean training response, Pearson",
    "statistic": "delta_r", "estimate": _tr["delta_r"], "ci95": list(_tr["delta_r_ci95"]),
    "p": _tr["p_bootstrap"], "direction": "negative",
})
_spr = S["pilot6_specificity"]["runs"]["published"]
for _kind, _rank, _pct in (("raw", "rank_raw", "pct_raw"), ("centred", "rank_centred", "pct_centred")):
    tests.append({
        "family": "specificity", "pilot": "pilot 6",
        "label": f"SP1 rank among strong knockouts, {_kind}",
        "statistic": "rank_percentile", "estimate": _spr[_pct], "ci95": [None, None],
        "observed": _spr[_rank], "n": S["pilot6_specificity"]["n_strong"],
        "p": _spr[_pct], "direction": "negative",
    })

# --- Primary statistic versus sensitivity ---------------------------------
# Pearson and Spearman of the same comparison are not independent hypotheses:
# they are two statistics of a single null hypothesis and they are correlated.
# Entering both into the BH family counts the same comparison twice. The policy
# is one primary statistic per comparison within the family, with the rest
# reported as sensitivity analyses.
#
# The primary statistic is the Pearson, not because of how it performs but
# because it is the one reported throughout the six pilots and the one that
# defines the metric of the manuscript table. Choosing the primary statistic by
# its result would amount to choosing the result.
#
# BOTH policies are computed and both are reported. That is the answer to the
# objection of having chosen the convenient family: if no conclusion depends on
# which one is used, there is no choice to make.
for t in tests:
    t["is_primary"] = not t["statistic"].startswith("spearman")
    if "ci95" in t:
        continue
    if t["family"] == "correlation":
        lo, hi = fisher_ci(t["estimate"], t["n"])
    else:
        lo, hi = fold_ci(t["observed"], t["expected"])
    t["ci95"] = [lo, hi]

primary = [t for t in tests if t["is_primary"]]
for t, q in zip(primary, benjamini_hochberg([t["p"] for t in primary])):
    t["q_value"] = float(q)
    t["significant_after_fdr"] = bool(q < ALPHA)
for t in tests:
    if not t["is_primary"]:
        t["q_value"] = None
        t["significant_after_fdr"] = None

# Wide policy, which counts every statistic as its own test.
for t, q in zip(tests, benjamini_hochberg([t["p"] for t in tests])):
    t["q_wide_family"] = float(q)


def _survival(subset, qkey):
    pos = [t for t in subset if t["direction"] == "positive"]
    surv = [t for t in pos if t[qkey] is not None and t[qkey] < ALPHA]
    return len(pos), len(surv)

n_pos, n_surv = _survival(primary, "q_value")
n_pos_w, n_surv_w = _survival(tests, "q_wide_family")

res = {
    "policy": (
        "Benjamini-Hochberg over one primary statistic per comparison, corrected in a "
        "single global family. Pearson and Spearman of the same comparison are two "
        "statistics of one hypothesis, not two hypotheses, so Pearson enters the "
        "family and Spearman is reported as a sensitivity analysis. alpha = 0.05."
    ),
    "policy_wide": (
        "Alternative, more conservative policy that counts every statistic as its own "
        "test. It is reported to show that no conclusion depends on the choice."
    ),
    "n_tests": len(primary),
    "n_tests_wide_family": len(tests),
    "n_sensitivity_tests": len(tests) - len(primary),
    "n_positive_claims": n_pos,
    "n_positive_surviving_fdr": n_surv,
    "all_positive_claims_survive": n_surv == n_pos,
    "n_positive_claims_wide": n_pos_w,
    "n_positive_surviving_fdr_wide": n_surv_w,
    "conclusions_invariant_to_policy": all(
        (t["q_value"] < ALPHA) == (t["q_wide_family"] < ALPHA) for t in primary
    ),
    "tests": tests,
}
if not res["conclusions_invariant_to_policy"]:
    diverge = [t for t in primary if (t["q_value"] < ALPHA) != (t["q_wide_family"] < ALPHA)]
    print("\nWARNING: some conclusion DOES depend on the multiplicity policy:")
    for t in diverge:
        print(f"  {t['pilot']} {t['label']}: q_primary={t['q_value']:.4f} "
              f"q_wide={t['q_wide_family']:.4f}")
OUT.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")

print(f"PRIMARY FAMILY: {len(primary)} tests   "
      f"(+{len(tests) - len(primary)} sensitivity tests, outside the correction)\n")
print(f"{'pilot':<13} {'test':<42} {'est':>8} {'CI 95%':>18} {'p':>10} {'q':>10} {'q wide':>10}")
for t in sorted(tests, key=lambda x: x["q_wide_family"]):
    if t["ci95"][0] is None:
        ci = "--"
    elif t["family"] in ("correlation", "trivial_reference"):
        ci = f"[{t['ci95'][0]:+.3f}, {t['ci95'][1]:+.3f}]"
    else:
        ci = f"[{t['ci95'][0]:.2f}, {t['ci95'][1]:.2f}]"
    q = f"{t['q_value']:.2e}" if t["is_primary"] else "sens."
    print(f"{t['pilot']:<13} {t['label'][:42]:<42} {t['estimate']:>8.3f} {ci:>18} "
          f"{t['p']:>10.2e} {q:>10} {t['q_wide_family']:>10.2e}")

print(f"\nPrimary policy ({len(primary)} tests):  "
      f"{n_surv} of {n_pos} positive claims survive")
print(f"Wide policy    ({len(tests)} tests):  "
      f"{n_surv_w} of {n_pos_w} positive claims survive")
print(f"NO CONCLUSION DEPENDS ON THE POLICY: {res['conclusions_invariant_to_policy']}")
print(f"\nWrote {OUT.relative_to(ROOT)}")
