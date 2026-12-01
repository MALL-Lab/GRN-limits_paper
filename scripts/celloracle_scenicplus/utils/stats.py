"""
utils/stats.py: robust statistical helpers used across the pipeline scripts.

Scale checks, permutation correlations with explicit N and seed, global FDR,
hypergeometric overlap and specificity rank. Seeds and N are always explicit,
for reproducibility.
"""
import numpy as np
from scipy.stats import pearsonr, spearmanr, hypergeom
from statsmodels.stats.multitest import multipletests


def assert_scale(mat, expected, label="matrix"):
    """Fail fast if matrix is not in expected scale.

    expected: one of 'log2', 'log1p_norm', 'raw', 'zscore'.
    label: identifier for error messages.
    """
    m = float(np.asarray(mat).max())
    lo = float(np.asarray(mat).min())
    checks = {
        "log2":       lambda: 0 <= m < 25 and lo >= 0,
        "log1p_norm": lambda: 0 <= m < 15 and lo >= 0,
        "raw":        lambda: m > 100 and lo >= 0,
        "zscore":     lambda: abs(m) < 20 and abs(lo) < 20,
    }
    if expected not in checks:
        raise ValueError(f"Unknown expected scale: {expected}")
    if not checks[expected]():
        raise ValueError(
            f"Scale mismatch for '{label}': max={m:.3f}, min={lo:.3f} "
            f"incompatible with '{expected}'"
        )
    return True


def permutation_corr(x, y, n, seed, method="pearson"):
    """Permutation test for correlation. Enforces explicit N and seed.

    Permutes x labels (gene identities) n times, returns observed r,
    null distribution, and empirical two-sided p-value.

    n: must be >= 1000 (hard lower bound for publication-grade)
    seed: must be an integer, no default allowed
    method: 'pearson' or 'spearman'
    """
    if not isinstance(n, int) or n < 1000:
        raise ValueError(f"n must be integer >= 1000, got {n}")
    if not isinstance(seed, int):
        raise ValueError(f"seed must be integer, got {type(seed)}")

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.shape != y.shape:
        raise ValueError(f"x and y shape mismatch: {x.shape} vs {y.shape}")
    if x.ndim != 1:
        raise ValueError(f"x must be 1D, got {x.ndim}D")

    corr_fn = pearsonr if method == "pearson" else spearmanr
    r_obs = corr_fn(x, y).statistic

    rng = np.random.default_rng(seed)
    null = np.empty(n, dtype=float)
    for i in range(n):
        perm = rng.permutation(x)
        null[i] = corr_fn(perm, y).statistic

    # two-sided empirical p
    p_emp = (np.abs(null) >= abs(r_obs)).sum() / n
    return {"r": r_obs, "p_emp": p_emp, "null": null, "method": method, "n": n}


def apply_global_fdr(p_values, alpha=0.1, method="fdr_bh"):
    """BH global correction over a flat list of p-values.

    Returns q-values in same order as input. Enforces alpha as explicit arg.
    """
    p = np.asarray(p_values, dtype=float)
    if np.any(np.isnan(p)):
        raise ValueError("NaN p-values not allowed in FDR correction")
    reject, q, _, _ = multipletests(p, alpha=alpha, method=method)
    return q, reject


def hypergeom_overlap(set_a, set_b, universe):
    """Hypergeometric test for gene set overlap.

    set_a, set_b: iterables of gene symbols
    universe: iterable of all testable genes (background)

    Returns dict with overlap_count, expected, enrichment, p_value.
    """
    A = set(set_a)
    B = set(set_b)
    U = set(universe)
    if not A.issubset(U) or not B.issubset(U):
        missing_a = len(A - U)
        missing_b = len(B - U)
        raise ValueError(
            f"Sets not contained in universe: "
            f"{missing_a} of A missing, {missing_b} of B missing"
        )
    M = len(U)
    n_a = len(A)
    n_b = len(B)
    overlap = len(A & B)
    expected = n_a * n_b / M
    # P(X >= overlap) under hypergeometric(M, n_a, n_b)
    p = hypergeom.sf(overlap - 1, M, n_a, n_b)
    enrichment = overlap / expected if expected > 0 else float("inf")
    return {
        "overlap": overlap,
        "expected": expected,
        "enrichment": enrichment,
        "p_value": float(p),
        "universe_size": M,
        "set_a_size": n_a,
        "set_b_size": n_b,
        "overlap_genes": sorted(A & B),
    }


def specificity_rank(target_r, background_rs):
    """Rank of target correlation within background pool.

    Returns percentile (0-1, where 1 = most positive) and top_pct
    (fraction of background with r >= target).
    """
    bg = np.asarray(background_rs, dtype=float)
    n = len(bg)
    if n < 10:
        raise ValueError(f"Background too small for specificity: n={n}")
    n_higher_or_equal = (bg >= target_r).sum()
    top_pct = n_higher_or_equal / n
    percentile = 1.0 - top_pct
    return {
        "percentile": float(percentile),
        "top_pct": float(top_pct),
        "n_background": n,
        "n_higher_or_equal": int(n_higher_or_equal),
    }
