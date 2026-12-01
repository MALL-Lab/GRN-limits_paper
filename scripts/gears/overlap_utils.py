"""Shared helpers for gene-set overlap and expression trends.

Scripts 12 and 14 import them, so both compute the same quantities with the same
functions. fold_ci and benjamini_hochberg are copies of the functions of the
same name in scripts/multiplicity_and_ci.py, which cannot be imported because it
runs the whole calculation when loaded.
"""
import numpy as np
from scipy import stats
from scipy.stats import norm


def fold_ci(observed, expected, conf=0.95):
    if observed == 0:
        hi = 3.689 / expected
        return (0.0, float(hi))
    crit = norm.ppf(1 - (1 - conf) / 2)
    lo = observed * (1 - 1 / (9 * observed) - crit / (3 * np.sqrt(observed))) ** 3
    hi = (observed + 1) * (1 - 1 / (9 * (observed + 1)) + crit / (3 * np.sqrt(observed + 1))) ** 3
    return (float(lo / expected), float(hi / expected))


def benjamini_hochberg(pvals):
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = np.array(pvals)[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty(n)
    out[order] = q
    return out.tolist()


def overlap_test(a, b, n_universe):
    """One-tailed hypergeometric test, P(X >= observed), with the actual expected overlap."""
    o = len(a & b)
    expected = len(a) * len(b) / n_universe
    p = float(stats.hypergeom.sf(o - 1, n_universe, len(a), len(b)))
    lo, hi = fold_ci(o, expected)
    return {"overlap": o, "size_a": len(a), "size_b": len(b),
            "expected": expected, "fold": o / expected,
            "fold_ci95_lo": lo, "fold_ci95_hi": hi, "p": p}


def top_down(df, value, key, k):
    """The k most downregulated genes, with ties broken by symbol so the result is deterministic."""
    d = df[df[value] < 0].sort_values([value, key], kind="mergesort")
    return list(d.head(k)[key])


def detrend(y, x, degree=3):
    """Residual of y after removing a polynomial in x."""
    return y - np.polyval(np.polyfit(x, y, degree), x)


def matched_null(a, b, deciles, pools, seed, n_perm):
    """Null that keeps the decile composition of set b and holds set a fixed.

    deciles  Series with the decile of each gene in the universe
    pools    decile -> genes of the universe in that decile
    Each call uses its own generator with the same seed, so each pair is
    reproducible on its own.
    """
    rng = np.random.default_rng(seed)
    comp = deciles.reindex(sorted(b)).value_counts().sort_index()
    hits = np.empty(n_perm, dtype=int)
    for i in range(n_perm):
        draw = np.concatenate([rng.choice(pools[d], size=n, replace=False) for d, n in comp.items()])
        hits[i] = len(a & set(draw))
    o = len(a & b)
    return {"overlap": o, "expected_matched": float(hits.mean()),
            "fold_matched": o / float(hits.mean()),
            "p_empirical": float((np.sum(hits >= o) + 1) / (n_perm + 1))}
