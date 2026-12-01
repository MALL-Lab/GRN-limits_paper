#!/usr/bin/env python
"""
Recompute from the primary result files every value quoted in the manuscript
and write them to paper/results/paper_statistics.json.

Each value is read from a versioned file, and most blocks of the JSON record
that file under "source_file" or "source". The sanity checks at the end fail
if the data stop supporting a statement of the manuscript.

Usage:
    python scripts/paper_statistics.py

Exits with SystemExit if any sanity check fails.
"""

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, hypergeom

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = ROOT / "paper" / "results"
OUT.mkdir(parents=True, exist_ok=True)

stats = {}


def corr_block(x, y, label):
    r, rp = pearsonr(x, y)
    s, sp = spearmanr(x, y)
    return {
        "label": label,
        "n": int(len(x)),
        "pearson_r": float(r),
        "pearson_p": float(rp),
        "spearman_rho": float(s),
        "spearman_p": float(sp),
    }


# ---------------------------------------------------------------------------
# Canonical ground truth
# ---------------------------------------------------------------------------
# The measured log2FC of the SP1 knockout in the Replogle GWPS is the one
# computed by scripts/gears (05_ and 08_). GEARS and SCENIC+ are both scored
# against it, which makes the head-to-head comparison like for like.
#
# The primary comparator is that log2FC computed after scaling each pseudo-bulk
# to the median library size of the controls: the Replogle bulk is not
# normalised for sequencing depth, and the cells with the SP1 knockout have
# 10.7% fewer UMIs. The v3 tables (scripts/gears/14) carry both scales, and
# here real_log is the normalised one (real_log_norm). The unnormalised
# comparator is the sensitivity analysis in "published_comparator_sensitivity",
# read further down from the tables computed with it.
gears_al = pd.read_csv(RES / "gears_pilot" / "gears_vs_gwps_aligned_v3.csv").rename(
    columns={"real_log_norm": "real_log"})
scenic_al = pd.read_csv(RES / "scenicplus_k562_gwps" / "scenicplus_vs_gwps_aligned_v3.csv").rename(
    columns={"real_log_norm": "real_log"})
TRIV = RES / "trivial_references"
_cmp = json.loads((TRIV / "comparator_summary.json").read_text(encoding="utf-8"))
_triv = json.loads((TRIV / "trivial_references.json").read_text(encoding="utf-8"))

shared = gears_al.merge(
    scenic_al[["symbol", "real_log"]], on="symbol", how="inner", suffixes=("_g", "_s")
)
gt_max_diff = float(np.abs(shared["real_log_g"] - shared["real_log_s"]).max())
stats["ground_truth_check"] = {
    "description": "GEARS and SCENIC+ scored against the same measured log2FC from the Replogle GWPS",
    "n_shared_genes": int(len(shared)),
    "max_abs_difference": gt_max_diff,
    "identical": bool(gt_max_diff == 0.0),
}

# ---------------------------------------------------------------------------
# Pilot 1: CellOracle, consistency across cell lines
# ---------------------------------------------------------------------------
p1_corr = pd.read_csv(RES / "celloracle_pilot" / "r2" / "cross_line_signatures_correlation.csv")
p1_ovl = pd.read_csv(RES / "celloracle_pilot" / "r2" / "cross_line_gene_overlap.csv")

three_way = set.intersection(*[set(str(g).split(",")) for g in p1_ovl["overlap_genes"]])
stats["pilot1_celloracle"] = {
    "cross_line_correlations": [
        {
            "pair": r["pair"],
            "n_shared": int(r["n_shared_genes"]),
            "pearson_r": float(r["pearson"]),
            "pearson_p": float(r["pearson_p"]),
            "spearman_rho": float(r["spearman"]),
            # The Spearman p lets these three tests enter the wide FDR family.
            "spearman_p": float(r["spearman_p"]),
        }
        for _, r in p1_corr.iterrows()
    ],
    "pearson_range": [float(p1_corr["pearson"].min()), float(p1_corr["pearson"].max())],
    "spearman_range": [float(p1_corr["spearman"].min()), float(p1_corr["spearman"].max())],
    # Each pairwise enrichment separately, so that the three tests enter the
    # FDR family. The range that the text quotes is stored below.
    "pairwise_overlap_enrichment": [
        {
            "pair": r["pair"],
            "overlap": int(r["overlap"]),
            "expected": float(r["expected"]),
            "enrichment": float(r["enrichment"]),
            "p": float(r["p_value"]),
        }
        for _, r in p1_ovl.iterrows()
    ],
    "pairwise_overlap_enrichment_range": [
        float(p1_ovl["enrichment"].min()),
        float(p1_ovl["enrichment"].max()),
    ],
    "three_way_intersection_genes": sorted(three_way),
    "three_way_intersection_size": len(three_way),
}

# ---------------------------------------------------------------------------
# Pilots 3 and 4: SCENIC+ against CRISPR
# ---------------------------------------------------------------------------
# Canonical ground truth, the same comparator that scores GEARS. The _norm
# tables are written by scripts/gears/14 with the library-size-normalised
# comparator and the same computation as
# scripts/celloracle_scenicplus/12_canonical_ground_truth.py. The tables with
# the unnormalised comparator are read further down for the sensitivity to the
# comparator.
sc_corr_all = pd.read_csv(RES / "scenicplus_official" / "canonical_ground_truth_correlations_norm.tsv",
                          sep="\t")
sc_corr = sc_corr_all[sc_corr_all.ground_truth == "norm"]
sc_enr_all = pd.read_csv(RES / "scenicplus_official" / "canonical_ground_truth_enrichment_norm.tsv",
                         sep="\t")
sc_enr = sc_enr_all[sc_enr_all.ground_truth == "norm"]

# Plicamycin against the CellOracle prediction in each cell line: correlation
# with the predicted signature and percentile among the other drugs.
_plic_lines = {}
for _ln in ("A549", "H460", "SW480"):
    _v = pd.read_csv(RES / "celloracle_pilot" / "r2" / _ln / "sp1_ko_vs_plicamycin.csv").iloc[0]
    _s = pd.read_csv(RES / "celloracle_pilot" / "r2" / _ln / "specificity_plicamycin.csv").iloc[0]
    _plic_lines[_ln] = {
        "n_cells": int(_v.n_cells),
        "pearson_r": float(_v.pearson), "spearman_rho": float(_v.spearman),
        "percentile_vs_other_drugs": float(_s.percentile_vs_non_sp1),
        "n_other_drugs": int(_s.n_non_sp1_pool),
        "criterion_top_decile_met": bool(_s.criterion_1_met),
    }
stats["pilot1_celloracle"]["plicamycin_vs_prediction"] = {
    "source_files": "results/celloracle_pilot/r2/<line>/sp1_ko_vs_plicamycin.csv and specificity_plicamycin.csv",
    "lines": _plic_lines,
    "n_lines_negative": sum(v["pearson_r"] < 0 for v in _plic_lines.values()),
    "n_lines_top_decile": sum(v["criterion_top_decile_met"] for v in _plic_lines.values()),
}

stats["pilot3_scenicplus_cross_tissue"] = {
    "comparator": "Replogle 2022 K562 SP1 KO",
    "ground_truth_version": "normalised for library size (pseudocount 1.0), shared with GEARS",
    "lines": [
        {
            "line": r["line"],
            "n_common": int(r["n_common"]),
            # n of the test, one less than the overlap because SP1 is
            # excluded. It goes with the r without SP1.
            "n_noSP1": int(r["n_noSP1"]),
            "pearson_r": float(r["pearson_r"]),
            "pearson_r_noSP1": float(r["pearson_r_noSP1"]),
            "pearson_p_noSP1": float(r["pearson_p_noSP1"]),
            "spearman_rho_noSP1": float(r["spearman_rho_noSP1"]),
            "spearman_p_noSP1": float(r["spearman_p_noSP1"]),
        }
        for _, r in sc_corr[sc_corr.line != "K562"].iterrows()
    ],
}
# Regulon enrichment of each line, quoted in Table 2 and part of the FDR family.
for _ln in stats["pilot3_scenicplus_cross_tissue"]["lines"]:
    _e = sc_enr[sc_enr.line == _ln["line"]].iloc[0]
    _ln["regulon_enrichment"] = {
        "regulon_size": int(_e.regulon_size), "down_observed": int(_e.down_observed),
        "overlap": int(_e.overlap), "expected_random": float(_e.expected_random),
        "fold_vs_random": float(_e.fold_vs_random), "hypergeom_p": float(_e.hypergeom_p),
    }

for key, col in (("pearson_noSP1_range", "pearson_r_noSP1"),
                 ("spearman_noSP1_range", "spearman_rho_noSP1")):
    sub = sc_corr[sc_corr.line != "K562"][col]
    stats["pilot3_scenicplus_cross_tissue"][key] = [float(sub.min()), float(sub.max())]

# Pilot 4: the comparator is Nadig, not Replogle, so the pseudocount of the
# Replogle log2FC does not apply to it. Correlations written by
# scripts/celloracle_scenicplus/13_nadig_rank_correlation.py.
nad = pd.read_csv(RES / "scenicplus_official" / "nadig_rank_correlations.tsv", sep="\t")
stats["pilot4_scenicplus_nadig_hepg2"] = {
    "comparator": "Nadig 2024 HepG2 SP1 KO",
    "source_file": "results/scenicplus_official/nadig_rank_correlations.tsv",
    "recomputed_from_primary": True,
    "n_cells_sp1": int(nad.n_cells_sp1.iloc[0]),
    "n_cells_nt": int(nad.n_cells_nt.iloc[0]),
    "lines": {
        r["line"]: {
            "n_common": int(r["n_common"]),
            "n_noSP1": int(r["n_noSP1"]),
            # With SP1, for the "all genes" column of Table 2.
            "pearson_r": float(r["pearson_r"]),
            "pearson_p": float(r["pearson_p"]),
            "pearson_noSP1": float(r["pearson_r_noSP1"]),
            "p": float(r["pearson_p_noSP1"]),
            "spearman_rho_noSP1": float(r["spearman_rho_noSP1"]),
            "spearman_p_noSP1": float(r["spearman_p_noSP1"]),
        }
        for _, r in nad.iterrows()
    },
}

# Regulon enrichment of pilot 4, from
# scripts/celloracle_scenicplus/14_nadig_regulon_enrichment.py. A gene counts as
# downregulated by magnitude (log2FC < -0.1), the same definition that
# 12_canonical_ground_truth.py applies to pilots 3 and 5.
nad_enr = pd.read_csv(RES / "scenicplus_official" / "nadig_regulon_enrichment.tsv", sep="\t")
_ne = nad_enr[nad_enr.line == "HEPG2C3A"].iloc[0]
# Per line, for the two cross-tissue rows against Nadig in Table 2 and for the
# FDR family.
for _ln, _d in stats["pilot4_scenicplus_nadig_hepg2"]["lines"].items():
    _e = nad_enr[nad_enr.line == _ln].iloc[0]
    _d["regulon_enrichment"] = {
        "regulon_size": int(_e.regulon_size), "down_observed": int(_e.down_observed),
        "overlap": int(_e.overlap), "expected_random": float(_e.expected_random),
        "fold_vs_random": float(_e.fold_vs_random), "hypergeom_p": float(_e.hypergeom_p),
        "universe": int(round(_e.regulon_size * _e.down_observed / _e.expected_random)),
    }

stats["pilot4_scenicplus_nadig_hepg2"]["regulon_enrichment"] = {
    "source_file": "results/scenicplus_official/nadig_regulon_enrichment.tsv",
    "down_threshold": float(_ne["down_threshold"]),
    "regulon_size": int(_ne["regulon_size"]),
    "down_observed": int(_ne["down_observed"]),
    "overlap": int(_ne["overlap"]),
    "expected_random": float(_ne["expected_random"]),
    "fold_vs_random": float(_ne["fold_vs_random"]),
    "hypergeom_p": float(_ne["hypergeom_p"]),
}

# ---------------------------------------------------------------------------
# Pilot 5: SCENIC+ in K562, same cell line (recomputed here, canonical ground truth)
# ---------------------------------------------------------------------------
s = scenic_al
s_no = s[s.symbol != "SP1"]
p5 = {
    "with_SP1": corr_block(s.pred_delta, s.real_log, "SCENIC+ K562 vs GWPS, with SP1"),
    "without_SP1": corr_block(s_no.pred_delta, s_no.real_log, "SCENIC+ K562 vs GWPS, without SP1"),
    "n_nonzero_prediction": int((s.pred_delta != 0).sum()),
    "pct_nonzero_prediction": float((s.pred_delta != 0).mean() * 100),
}
k562_enr = sc_enr[sc_enr.line == "K562"].iloc[0]
# The regulon enrichment uses the same comparator as the Pearson and Spearman
# correlations of the same row. The fixed -0.1 threshold is not invariant to
# scale: the 0.01-pseudocount comparator has a wider distribution and marks a
# much larger share of the transcriptome as downregulated (see
# "fraction_below_threshold" in "pseudocount_sensitivity").
p5["regulon_enrichment"] = {
    "regulon_size": int(k562_enr.regulon_size),
    "down_observed": int(k562_enr.down_observed),
    "overlap": int(k562_enr.overlap),
    "expected_random": float(k562_enr.expected_random),
    "fold_vs_random": float(k562_enr.fold_vs_random),
    "hypergeom_p": float(k562_enr.hypergeom_p),
    # The universe is not hard-coded: it follows exactly from the TSV, because
    # expected_random = regulon_size * down_observed / universe. It is the
    # universe of 8,246 genes quoted in the manuscript.
    "universe": (
        int(round(k562_enr.regulon_size * k562_enr.down_observed
                  / k562_enr.expected_random))
        if "universe" not in sc_enr.columns else int(k562_enr.universe)
    ),
    # The threshold is read from the TSV when it has the column, and otherwise
    # is the -0.1 that 12_canonical_ground_truth.py applies.
    "down_threshold_log2fc": (
        float(k562_enr.down_threshold_log2fc)
        if "down_threshold_log2fc" in sc_enr.columns else -0.1
    ),
}

# ---------------------------------------------------------------------------
# Sensitivity to the pseudocount of the comparator
# ---------------------------------------------------------------------------
# The measured log2FC depends on a pseudocount, which is a parameter of the
# comparator and not of either method. Limitations states how much the results
# move when it changes, so those values are computed here. The sensitivity is
# measured on the library-size-normalised comparator: scripts/gears/14
# recomputes the log2FC with a pseudocount of 0.01 over the same normalised
# means. In the keys, "canonical" is the unit-pseudocount comparator and
# "legacy" the 0.01-pseudocount comparator. The same quantities for the
# unnormalised comparator are in "published_comparator_sensitivity".
_leg = sc_corr_all[sc_corr_all.ground_truth == "norm_eps001"].set_index("line")
_can = sc_corr_all[sc_corr_all.ground_truth == "norm"].set_index("line")
_x = ["A549", "PANC1", "HEPG2C3A"]
_legacy_enr = sc_enr_all[sc_enr_all.ground_truth == "norm_eps001"].set_index("line")
_agree = (_cmp["spearman_agreement_norm_eps001"], _cmp["n_genes"])
_sd = {"canonical": _cmp["sd"]["norm"], "legacy": _cmp["sd"]["norm_eps001"]}

stats["pseudocount_sensitivity"] = {
    "comparator": "normalised for library size",
    "canonical_epsilon": 1.0,
    "legacy_epsilon": 0.01,
    "cross_tissue_range_canonical": [float(_can.loc[_x, "pearson_r_noSP1"].min()),
                                     float(_can.loc[_x, "pearson_r_noSP1"].max())],
    "cross_tissue_range_legacy": [float(_leg.loc[_x, "pearson_r_noSP1"].min()),
                                  float(_leg.loc[_x, "pearson_r_noSP1"].max())],
    "pilot5_canonical": float(_can.loc["K562", "pearson_r_noSP1"]),
    "pilot5_legacy": float(_leg.loc["K562", "pearson_r_noSP1"]),
    "pilot5_legacy_p": float(_leg.loc["K562", "pearson_p_noSP1"]),
    "regulon_fold_canonical": float(k562_enr.fold_vs_random),
    # K562 row of the regulon enrichment with the 0.01-pseudocount comparator.
    "regulon_fold_legacy": float(_legacy_enr.loc["K562", "fold_vs_random"]),
    "all_signs_preserved": bool(
        (np.sign(_can.loc[_x + ["K562"], "pearson_r_noSP1"])
         == np.sign(_leg.loc[_x + ["K562"], "pearson_r_noSP1"])).all()
    ),
    # Gene-by-gene agreement between the two pseudocounts, from the comparator
    # summary written by scripts/gears/14 (comparator_summary.json).
    "agreement_spearman": float(_agree[0]),
    "agreement_n_genes": int(_agree[1]),
    # Per-line p values with the 0.01-pseudocount comparator, which show which
    # cross-tissue tests reach nominal significance under it.
    "cross_tissue_legacy_p": {l: float(_leg.loc[l, "pearson_p_noSP1"]) for l in _x},
    "cross_tissue_legacy_r": {l: float(_leg.loc[l, "pearson_r_noSP1"]) for l in _x},
    "cross_tissue_canonical_p": {l: float(_can.loc[l, "pearson_p_noSP1"]) for l in _x},
    "lines_changing_sign": [l for l in _x + ["K562"] if np.sign(_can.loc[l, "pearson_r_noSP1"])
                            != np.sign(_leg.loc[l, "pearson_r_noSP1"])],
    "cross_tissue_legacy_nominally_significant": [
        l for l in _x if _leg.loc[l, "pearson_p_noSP1"] < 0.05],
    "cross_tissue_canonical_nominally_significant": [
        l for l in _x if _can.loc[l, "pearson_p_noSP1"] < 0.05],
    # Standard deviations of the two ground truths, behind the "widens the
    # distribution threefold" of Methods.
    "sd_canonical": float(_sd["canonical"]),
    "sd_legacy": float(_sd["legacy"]),
    "sd_ratio_legacy_over_canonical": float(_sd["legacy"]) / float(_sd["canonical"]),
    "fraction_below_threshold": {k: float(v) for k, v in _cmp["fraction_below_minus_0_1"].items()},
    "source": "results/scenicplus_official/canonical_ground_truth_correlations_norm.tsv, "
              "canonical_ground_truth_enrichment_norm.tsv, "
              "results/trivial_references/comparator_summary.json",
}
# Dispersion of the SCENIC+ prediction. The share of non-zero predictions does
# not say whether the effects are small, so the share below 0.001 in absolute
# value is recorded as well.
_al = scenic_al
p5["pct_abs_pred_below_0_001"] = float((_al.pred_delta.abs() < 0.001).mean() * 100)
p5["n_aligned_for_dispersion"] = int(len(_al))

stats["pilot5_scenicplus_k562_intra"] = p5

# ---------------------------------------------------------------------------
# Pilot 6: GEARS (recomputed here)
# ---------------------------------------------------------------------------
g = gears_al
p6 = {"zero_shot": corr_block(g.pred_delta, g.real_log, "GEARS vs GWPS, log2FC")}
# Pilots 3 to 5 report their correlations without SP1, because there SP1 is an
# outlier that inflates them. Pilot 6 is also computed without SP1, so that the
# tables that the text compares follow the same convention.
_g_nosp1 = g[g.symbol != "SP1"]
p6["zero_shot_no_SP1"] = corr_block(_g_nosp1.pred_delta, _g_nosp1.real_log,
                                    "GEARS vs GWPS, log2FC, SP1 excluded")

top = 200
real_rank = g.reindex(g.real_log.abs().sort_values(ascending=False).index).head(top)
sign_agree = float((np.sign(real_rank.real_log) == np.sign(real_rank.pred_delta)).mean() * 100)
p6["sign_agreement_top200_pct"] = sign_agree

# The trivial reference with the same conventions as GEARS in Table 3: with SP1,
# over the 4,785 genes, and the sign agreement over the same top 200.
p6["mbtrain"] = corr_block(g.mbtrain_published, g.real_log, "mean training response vs GWPS, with SP1")
p6["mbtrain_sign_agreement_top200_pct"] = float(
    (np.sign(real_rank.real_log) == np.sign(real_rank.mbtrain_published)).mean() * 100)

topk = pd.read_csv(RES / "gears_pilot" / "gears_vs_gwps_topk_v3.csv")
p6["topk_down"] = [
    {
        "k": int(r.k),
        "overlap": int(r.overlap),
        "expected": float(r.expected),
        "fold": float(r.fold),
        "p": float(r.p),
    }
    for _, r in topk[topk.direction == "DOWN"].iterrows()
]
stats["pilot6_gears"] = p6

# ---------------------------------------------------------------------------
# Pilot 6 multi-seed: five replicates varying the seed of the split, numpy and torch
# ---------------------------------------------------------------------------
# Scored against the library-size-normalised comparator (scripts/gears/14).
ms_path = RES / "gears_multiseed" / "multiseed_vs_real_v3.csv"
if ms_path.exists():
    ms = pd.read_csv(ms_path)
    pw = pd.read_csv(RES / "gears_multiseed" / "multiseed_pairwise.csv")
    reported = p6["zero_shot"]["pearson_r"]
    stats["pilot6_multiseed"] = {
        "n_replicates": int(len(ms)),
        "per_seed": [
            {
                "seed": int(r.seed),
                "pearson_r": float(r.pearson_r),
                "top100_down_overlap": int(r.top100_down_overlap),
                "top100_down_fold": float(r.top100_down_fold),
                "top100_down_p": float(r.top100_down_p),
            }
            for _, r in ms.iterrows()
        ],
        "pearson_mean": float(ms.pearson_r.mean()),
        "pearson_sd": float(ms.pearson_r.std()),
        "pearson_min": float(ms.pearson_r.min()),
        "pearson_max": float(ms.pearson_r.max()),
        "top100_mean": float(ms.top100_down_overlap.mean()),
        "top100_min": int(ms.top100_down_overlap.min()),
        "top100_max": int(ms.top100_down_overlap.max()),
        "reported_run_within_range": bool(
            ms.pearson_r.min() <= reported <= ms.pearson_r.max()
        ),
        # Agreement between replicates, the internal control: it measures how
        # similar the predictions are to each other, not how accurate they are.
        # The checks below compare the pairwise mean with the agreement with
        # the measurement.
        "pairwise_pearson_mean": float(pw.pearson_r.mean()),
        "pairwise_pearson_median": float(pw.pearson_r.median()),
        "pairwise_top100_shared_mean": float(pw.top100_down_shared.mean()),
        "n_pairs": int(len(pw)),
        "pairwise_pearson_min": float(pw.pearson_r.min()),
        "pairwise_pearson_max": float(pw.pearson_r.max()),
        "pairwise_top100_shared_min": int(pw.top100_down_shared.min()),
        "pairwise_top100_shared_max": int(pw.top100_down_shared.max()),
        "verdict_criterion": "all replicates with r>0.25 and top-100 down p<0.01",
        "verdict_robust": bool((ms.pearson_r > 0.25).all() and (ms.top100_down_p < 0.01).all()),
    }

# ---------------------------------------------------------------------------
# Head-to-head: top-K downregulated, same metric and same ground truth
# ---------------------------------------------------------------------------
sc_topk = pd.read_csv(RES / "scenicplus_k562_gwps" / "scenicplus_vs_gwps_topk_v3.csv")
h2h = []
# The expected overlap of a top-K against a top-K is K*K/universe, with each
# method's own universe, as stated in Methods. It is stored rather than
# recovered downstream as overlap/fold, which is undefined when the fold is 0.
UNIVERSE_SCENICPLUS = stats["pilot5_scenicplus_k562_intra"]["with_SP1"]["n"]
UNIVERSE_GEARS = p6["zero_shot"]["n"]
# The mean training response with the same computation, for its column in
# Table 4. Only K = 100 is part of T1. The other three K are post hoc and stay
# out of the FDR family: multiplicity_and_ci.py iterates over the two methods only.
mb_topk = pd.read_csv(RES / "trivial_references" / "mbtrain_vs_gwps_topk.csv").set_index("k")
for _, r in sc_topk.iterrows():
    k = int(r.k)
    gears_row = topk[(topk.k == k) & (topk.direction == "DOWN")]
    if gears_row.empty:
        continue
    gr = gears_row.iloc[0]
    h2h.append(
        {
            "k": k,
            "scenicplus": {
                "overlap": int(r.down_overlap),
                "fold": float(r.down_fold),
                "p": float(r.down_p),
                "expected": k * k / UNIVERSE_SCENICPLUS,
            },
            "gears": {
                "overlap": int(gr.overlap),
                "fold": float(gr.fold),
                "p": float(gr.p),
                "expected": k * k / UNIVERSE_GEARS,
            },
            "mbtrain": {
                "overlap": int(mb_topk.loc[k, "overlap"]),
                "fold": float(mb_topk.loc[k, "fold"]),
                "p": float(mb_topk.loc[k, "p"]),
                "expected": k * k / UNIVERSE_GEARS,
            },
        }
    )
stats["head_to_head_topk_down"] = h2h

# ---------------------------------------------------------------------------
# Head-to-head: canonical targets, both in K562, both signatures at 200 genes
# ---------------------------------------------------------------------------
sc_can = pd.read_csv(RES / "scenicplus_k562_gwps" / "overlap_test_official_K562.tsv", sep="\t")
g_can = pd.read_csv(RES / "gears_pilot" / "overlap_gears_vs_canonical.tsv", sep="\t")
g_can200 = g_can[g_can.comparison.str.endswith("__gears_top200")].copy()
g_can200["source"] = g_can200.comparison.str.replace("__gears_top200", "", regex=False)

canon = []
for _, r in sc_can.iterrows():
    gr = g_can200[g_can200.source == r.source]
    if gr.empty:
        continue
    gr = gr.iloc[0]
    canon.append(
        {
            "source": r.source,
            "canonical_size": int(r.canonical_size),
            "scenicplus": {
                "signature_size": int(r.regulon_size),
                "overlap": int(r.overlap),
                "fold": float(r.fold_vs_random),
                "p": float(r.hypergeom_p),
            },
            "gears": {
                "signature_size": int(gr.signature_size),
                "overlap": int(gr.overlap),
                "fold": float(gr.fold_vs_random),
                "p": float(gr.hypergeom_p),
            },
        }
    )
stats["head_to_head_canonical"] = canon
stats["head_to_head_canonical_summary"] = {
    "sources_favouring_gears": [c["source"] for c in canon if c["gears"]["fold"] > c["scenicplus"]["fold"]],
    "sources_favouring_scenicplus": [
        c["source"] for c in canon if c["scenicplus"]["fold"] > c["gears"]["fold"]
    ],
}

# ---------------------------------------------------------------------------
# Values read from versioned files that this script does not produce
# ---------------------------------------------------------------------------
_plic = pd.read_csv(RES / "gears_pilot" / "cross_check_plicamycin.tsv", sep="\t").iloc[0]
stats["plicamycin_cross_check"] = {
    "source_file": "results/gears_pilot/cross_check_plicamycin.tsv",
    # Not a top-100 against top-100: 04_cross_check_plicamycin.py intersects
    # the 30 most downregulated MEASURED genes with the 100 most downregulated
    # PREDICTED genes.
    "overlap_real30_pred100": int(_plic["C2_overlap_real30_gears100"]),
    "p": float(_plic["C2_hypergeom_p"]),
    "fold_vs_random": float(_plic["C2_fold_vs_random"]),
    "top5_recovered": int(_plic["C3_top5_recovered"]),
    "n_criteria_passed": int(_plic["n_criteria_passed"]),
}

# The zero-shot setting of pilot 6 is the central claim of the paper, so its
# evidence is read from the metadata of the five multi-seed runs, versioned in
# results/gears_pilot/multiseed_metadata/.
_meta_dir = RES / "gears_pilot" / "multiseed_metadata"
_seeds = []
for _f in sorted(_meta_dir.glob("seed_*_run_metadata.txt")):
    _kv = dict(
        ln.split("=", 1) for ln in _f.read_text(encoding="utf-8").splitlines() if "=" in ln
    )
    _seeds.append(_kv)
# Values read from the versioned SLURM logs: the SCENIC+ K562 run (job 6699526)
# and the Nadig enrichment (job 9644979). If a log changes or disappears, this
# fails.
_k562_log = (RES / "scenicplus_official" / "logs" / "scplus_official_6699526.log"
             ).read_text(encoding="utf-8", errors="replace")
_nadig_log = (RES / "scenicplus_official" / "logs" / "nadig_enrich_9644979.log"
              ).read_text(encoding="utf-8", errors="replace")
_ntc = re.search(r"Non-targeting cells: ([0-9]+)", _k562_log)
_nde = re.search(r"significativos FDR<0.1: ([0-9]+)", _nadig_log)
_wall = re.search(r"Job Wall-clock time: ([0-9:]+)", _k562_log)
_mem = re.search(r"Memory Utilized: ([0-9.]+) GB", _k562_log)
assert _ntc and _nde and _wall and _mem, "the K562 or Nadig logs lack the expected lines"
p5["n_control_cells_for_inference"] = int(_ntc.group(1))
p5["source_file_n_control_cells"] = "results/scenicplus_official/logs/scplus_official_6699526.log"
stats["pilot4_scenicplus_nadig_hepg2"]["n_de_genes_fdr01"] = int(_nde.group(1))
stats["pilot4_scenicplus_nadig_hepg2"]["source_file_n_de"] = (
    "results/scenicplus_official/logs/nadig_enrich_9644979.log")
stats["compute_scenicplus_k562"] = {
    "job_id": 6699526,
    "wall_clock": _wall.group(1),
    "wall_clock_hours": round(sum(int(x) * f for x, f in zip(_wall.group(1).split(":"), (1, 1/60, 1/3600))), 2),
    "max_memory_gb": float(_mem.group(1)),
    "source_file": "results/scenicplus_official/logs/scplus_official_6699526.log, results/slurm_accounting.txt",
}

# Identifiers of the primary data, checked against each public repository
# (figshare file sizes byte by byte, sha256 of Tahoe shard 0 against the LFS
# object of the release, URL hard-coded in the GEARS library). They are external
# constants: they live here so that the text, docs/DATA.md and the checker
# agree, not because they are recomputed.
stats["data_sources"] = {
    "replogle_2022": {
        "figshare_doi": "10.25452/figshare.plus.20029387",
        "licence": "CC BY 4.0",
        "md5_verified_on_cluster": "2026-10-30",
        "files": {
            "K562_gwps_raw_bulk_01.h5ad": {"bytes": 374587922, "md5_published": "4570b53c9d62ff6df281e622f0350060"},
            "K562_gwps_raw_singlecell_01.h5ad": {"bytes": 65830941948, "md5_published": "887e3e6a8c8df6eadf7a3030a53c9546"},
            "K562_essential_raw_singlecell_01.h5ad": {"bytes": 10661879995, "md5_published": "4f1122ce1c7f13299a68df6459a266d3"},
        },
    },
    "gears_training_set": {
        "name": "replogle_k562_essential",
        "dataverse_datafile": 7458695,
        "bytes": 669703049, "md5_published": "84eed779531de88f83d3eb16a773a261",
    },
    "nadig_2024": {"geo_accession": "GSE264667", "file": "GSE264667_hepg2_raw_singlecell_01.h5ad", "bytes": 5614460941},
    "tahoe_100m": {
        "huggingface_dataset": "tahoebio/Tahoe-100M", "licence": "CC0 1.0",
        "snapshot_date": "2026-03-29", "n_shards": 3388,
        "shard0_sha256": "50c176f5986283a54a9dddab232b291328b6a906b2f2651534618692e03714a1",
    },
    "canonical_collections": {
        "download_date": "2026-04-22",
        "sha256_file": "docs/canonical_snapshot_2026-04-22.sha256",
        "licences": {"TRRUST_v2": "CC BY-SA 4.0", "CollecTRI": "composite, OmniPath academic",
                     "ENCODE_ChEA": "Enrichr library", "TRANSFAC_JASPAR": "Enrichr library, TRANSFAC component"},
    },
}

# Peak counts of the four ENCODE BED files.
_peaks = pd.read_csv(RES / "scenicplus_official" / "atac_peak_counts.tsv", sep="\t")
stats["atac_peaks"] = {
    r.cell_line: {"accession": r.accession, "n_peaks": int(r.n_peaks)}
    for r in _peaks.itertuples()
}

# Sensitivity of pilot 5 to the number of estimators of the GBM used in the
# simulation. The pilots ran with 200, one twenty-fifth of the library default.
# The sweep retrains the K562 simulation with more trees and scores it against
# the same measured knockout. Every run present under gbm_sensitivity/ is read.
_gbm_dir = RES / "scenicplus_official" / "gbm_sensitivity"
_gbm = {}
for _d in sorted(_gbm_dir.glob("n*")):
    # Against the library-size-normalised comparator, recomputed by
    # scripts/gears/14 from the versioned signature of each run.
    _c = _d / "canonical_ground_truth_correlations_norm.tsv"
    if not _c.exists():
        continue
    _cc = pd.read_csv(_c, sep="\t")
    _row = _cc[(_cc.line == "K562") & (_cc.ground_truth == "norm")].iloc[0]
    _en = pd.read_csv(_d / "canonical_ground_truth_enrichment_norm.tsv", sep="\t").iloc[0]
    _sig = pd.read_csv(_d / "sp1_ko_signature_scenicplus_official.csv").set_index("gene")["delta_mean"]
    _sig200 = pd.read_csv(RES / "scenicplus_k562_gwps" / "sp1_ko_signature_scenicplus_official.csv"
                          ).set_index("gene")["delta_mean"]
    _com = _sig.index.intersection(_sig200.index)
    # Cost, from the SLURM log of the retraining (not of the evaluation).
    _tlog = next(iter(sorted((_d / "logs").glob("gbm_sens_[0-9]*.log"))), None)
    _tm = re.search(r"Trained ([0-9]+) regressors in ([0-9.]+)s",
                    _tlog.read_text(encoding="utf-8", errors="replace")) if _tlog else None
    _gbm[int(_d.name[1:])] = {
        "n_estimators": int(_d.name[1:]),
        "training_seconds": float(_tm.group(2)) if _tm else None,
        "n_regressors": int(_tm.group(1)) if _tm else None,
        "pearson_noSP1": float(_row.pearson_r_noSP1), "pearson_p_noSP1": float(_row.pearson_p_noSP1),
        "spearman_noSP1": float(_row.spearman_rho_noSP1), "spearman_p_noSP1": float(_row.spearman_p_noSP1),
        "n_common": int(_row.n_common),
        "regulon_fold": float(_en.fold_vs_random),
        "signature_r_vs_published": float(np.corrcoef(_sig[_com], _sig200[_com])[0, 1]),
        "source_dir": f"results/scenicplus_official/gbm_sensitivity/{_d.name}/",
    }
_tm200 = re.search(r"Trained ([0-9]+) regressors in ([0-9.]+)s", _k562_log)
stats["pilot5_sensitivity_n_estimators"] = {
    "published_n_estimators": 200,
    "published_training_seconds": float(_tm200.group(2)) if _tm200 else None,
    "n_regressors": int(_tm200.group(1)) if _tm200 else None,
    "library_default_n_estimators": 5000,
    "runs": _gbm,
    "conclusion_holds_in_all_runs": all(
        r["pearson_noSP1"] < 0 and r["pearson_p_noSP1"] < 0.05 for r in _gbm.values()),
}

# The five perturbations that GEARS cannot predict, from the .err file of the run.
_err = (RES / "gears_pilot" / "logs" / "gears_full_6696189.err").read_text(
    encoding="utf-8", errors="replace")
_m = re.search(r"not in the GO graph[^\[]*\[([^\]]*)\]", _err, re.S)
_dropped = sorted(re.findall(r"'([^']+)'", _m.group(1))) if _m else []

# Cells and genes, from the .log file of the same run.
_log = (RES / "gears_pilot" / "logs" / "gears_full_6696189.log").read_text(
    encoding="utf-8", errors="replace")
_ms = re.search(r"adata\.shape:\s*\((\d+),\s*(\d+)\)", _log)
_n_cells = int(_ms.group(1)) if _ms else None
_n_genes = int(_ms.group(2)) if _ms else None

stats["gears_training"] = {
    "source_file": "results/gears_pilot/multiseed_metadata/",
    "n_replicates_documented": len(_seeds),
    "n_conditions_in_training": int(_seeds[0]["n_conditions"]) if _seeds else None,
    "n_pert_names_go_graph": int(_seeds[0]["n_pert_names_GO"]) if _seeds else None,
    "sp1_in_training": any(k.get("sp1_in_train", "").strip() == "True" for k in _seeds),
    # The .err file of the run lists the five perturbations that GEARS drops
    # because they are not in the GO graph, and 1,088 plus those five are the
    # 1,093 annotated perturbations quoted in the manuscript. Cells and genes
    # come from the .log file of the same run. Both files are versioned:
    # results/**/*.log and *.err are excepted in .gitignore on purpose, because
    # they document the runs.
    "n_perturbations_dropped": len(_dropped),
    "perturbations_dropped": _dropped,
    "n_annotated_perturbations": (int(_seeds[0]["n_conditions"]) + len(_dropped)
                                  if _seeds else None),
    "n_cells": _n_cells,
    "n_genes": _n_genes,
    "source_file_run_log": "results/gears_pilot/logs/gears_full_6696189.log",
    "source_file_dropped": "results/gears_pilot/logs/gears_full_6696189.err",
}
# The 1,088 are all the conditions of the split, control included.
# scripts/gears/13 writes the saved split of each run to training_conditions.csv:
# 733 perturbations plus the control go to training, 82 to validation and 272
# to testing.
_tc = pd.read_csv(TRIV / "training_conditions.csv")
_tcp = _tc[_tc.run == "published"]
stats["gears_training"].update({
    "n_conditions": int(len(_tcp)),
    "n_train_conditions": int((_tcp.set == "train").sum()),
    "control_in_train": bool(((_tcp.set == "train") & (_tcp.condition == "ctrl")).any()),
    "n_train_perturbations": int(((_tcp.set == "train") & (_tcp.condition != "ctrl")).sum()),
    "n_val_perturbations": int((_tcp.set == "val").sum()),
    "n_test_perturbations": int((_tcp.set == "test").sum()),
    "split_sizes_identical_across_runs": bool(
        _tc.groupby(["run", "set"]).size().unstack().nunique().eq(1).all()),
    "source_file_split": "results/trivial_references/training_conditions.csv",
})

# ---------------------------------------------------------------------------
# Normalised comparator, trivial reference and specificity
# ---------------------------------------------------------------------------
# From results/trivial_references/, written by scripts/gears/13 and 14. Every
# GEARS value is reported next to the value of its trivial reference.
_t1, _t2, _sens = _triv["t1"], _triv["t2"], _triv["sensitivities"]
_seed_runs = [k for k in _t1 if k != "published"]
stats["comparator"] = {
    "library_sp1_over_ref": float(_cmp["library_sp1_over_ref"]),
    "library_reduction_pct": float(100 * (1 - _cmp["library_sp1_over_ref"])),
    "l_ref": float(_cmp["l_ref"]),
    "external_validation_r": {sc_: float(_cmp["external_validation"][sc_]["all_genes"])
                              for sc_ in ("norm", "pub")},
    "baseline_expression_r": {"norm": float(_cmp["eb"]["r_norm"]), "pub": float(_cmp["eb"]["r_pub"])},
    "agreement_spearman_norm_pub": float(_cmp["spearman_agreement_norm_pub"]),
    "n_genes": int(_cmp["n_genes"]),
    "sign_agreement_top200_mbtrain": float(_cmp["sign_agreement_top200_norm"]["mbtrain"]),
    "source": "results/trivial_references/comparator_summary.json",
}
stats["pilot6_trivial_reference"] = {
    "reference": "mean of the training perturbations (Ahlmann-Eltze 2025)",
    "n_genes": int(_t1["published"]["n"]),
    "runs": {
        run: {"r_gears": v["r_gears"], "r_mbtrain": v["r_mbtrain"], "delta_r": v["delta_r"],
              "delta_r_ci95": v["delta_r_ci95"], "p_bootstrap": v["p_bootstrap_one_sided"],
              "r_gears_mbtrain": v["r_gears_mbtrain"],
              "top100_gears": int(v["top100_gears"]["overlap"]),
              "top100_mbtrain": int(v["top100_mbtrain"]["overlap"]),
              "top100_mbtrain_fold": v["top100_mbtrain"]["fold"],
              "top100_mbtrain_p": v["top100_mbtrain"]["p"],
              "mcnemar_p": v["mcnemar"]["p"], "passes": bool(v["passes"])}
        for run, v in _t1.items()},
    "n_seeds_passing": int(_triv["verdict"]["t1"]["seeds_passing"]),
    "passes": bool(_triv["verdict"]["t1"]["passes"]),
    "seeds_r_gears_range": [min(_t1[k]["r_gears"] for k in _seed_runs), max(_t1[k]["r_gears"] for k in _seed_runs)],
    "seeds_r_mbtrain_range": [min(_t1[k]["r_mbtrain"] for k in _seed_runs),
                              max(_t1[k]["r_mbtrain"] for k in _seed_runs)],
    "n_seeds_below_mbtrain": int(sum(_t1[k]["delta_r"] < 0 for k in _seed_runs)),
    "published_comparator": {run: _sens["t1"][run]["ko_pub"] for run in _t1},
    "n_seeds_below_mbtrain_published_comparator": int(sum(
        _sens["t1"][k]["ko_pub"]["r_gears"] < _sens["t1"][k]["ko_pub"]["r_mbtrain"] for k in _seed_runs)),
    "mbgwps_r": {"all": _sens["t1"]["published"]["mbgwps_all_norm"]["r_reference"],
                 "strong": _sens["t1"]["published"]["mbgwps_strong_norm"]["r_reference"]},
    "baseline_expression_top100": int(_sens["t1"]["eb"]["top100_norm"]["overlap"]),
    # Thresholds of the two tests, so that Methods quotes them from the data.
    "constants": _triv["constants"],
    "source": "results/trivial_references/trivial_references.json",
}
_spec = pd.read_csv(TRIV / "specificity_per_perturbation.csv.gz")
_strong = _spec[_spec.strong]
_essential = set(c.split("+")[0] for c in _tc.condition if c != "ctrl")
_top50 = _strong.sort_values("gears_published__norm__raw", ascending=False).head(50)
stats["pilot6_specificity"] = {
    "n_strong": int(_t2["published"]["raw"]["n"]),
    "n_strong_published_by_replogle": 1973,
    "runs": {run: {"rank_raw": int(v["raw"]["rank"]), "pct_raw": v["raw"]["percentile"],
                   "r_sp1": v["raw"]["r_sp1"], "rank_centred": int(v["centred"]["rank"]),
                   "pct_centred": v["centred"]["percentile"], "passes": bool(v["passes"])}
             for run, v in _t2.items()},
    "n_seeds_passing": int(_triv["verdict"]["t2"]["seeds_passing"]),
    "passes": bool(_triv["verdict"]["t2"]["passes"]),
    "seeds_pct_raw_range": [min(_t2[k]["raw"]["percentile"] for k in _seed_runs),
                            max(_t2[k]["raw"]["percentile"] for k in _seed_runs)],
    "seeds_pct_centred_range": [min(_t2[k]["centred"]["percentile"] for k in _seed_runs),
                                max(_t2[k]["centred"]["percentile"] for k in _seed_runs)],
    "median_r_strong": float(_strong["gears_published__norm__raw"].median()),
    "most_similar_raw": [{"gene": a, "r": float(b)} for a, b in _sens["t2"]["most_similar_published"]["raw"]],
    "most_similar_centred": [{"gene": a, "r": float(b)}
                             for a, b in _sens["t2"]["most_similar_published"]["centred"]],
    "top50_in_essential_screen": int(_top50.target_symbol.isin(_essential).sum()),
    "strong_in_essential_screen": int(_strong.target_symbol.isin(_essential).sum()),
    "reference_ranks_raw": {k: int(v["raw"]["rank"]) for k, v in _sens["t2"]["references"].items()},
    "sensitivity_published_run": {k: {"rank_raw": int(v["raw"]["rank"]), "rank_centred": int(v["centred"]["rank"]),
                                      "n": int(v["raw"]["n"])}
                                  for k, v in _sens["t2"]["published"].items()},
    "source": "results/trivial_references/specificity_per_perturbation.csv.gz",
}
stats["verdict"] = {
    "t1_passes": bool(_triv["verdict"]["t1"]["passes"]),
    "t2_passes": bool(_triv["verdict"]["t2"]["passes"]),
}
_st = _triv["detrended"]
_rv = _triv["reevaluations"]
stats["detrended"] = {
    "gears": {run: {sc_: {"r": v[sc_]["pearson"]["r"], "ci95": v[sc_]["pearson"]["ci95"],
                          "matched_fold": v[sc_]["top100_matched_null"]["fold_matched"],
                          "matched_p": v[sc_]["top100_matched_null"]["p_empirical"],
                          "matched_overlap": v[sc_]["top100_matched_null"]["overlap"],
                          "matched_expected": v[sc_]["top100_matched_null"]["expected_matched"]}
                    for sc_ in ("norm", "pub")} for run, v in _st["gears"].items()},
    "pilot5": {sc_: {"r": v["pearson"]["r"], "ci95": v["pearson"]["ci95"],
                     "matched_overlap": v["top100_matched_null"]["overlap"],
                     "matched_expected": v["top100_matched_null"]["expected_matched"]}
               for sc_, v in _st["pilot5"].items()},
    "pilot3": {ln: {"r": v["detrended"]["norm"]["r"], "ci95": v["detrended"]["norm"]["ci95"]}
               for ln, v in _rv["pilot3"].items() if ln != "K562"},
    "pilot4": {ln: {"r": v["detrended"]["r"], "ci95": v["detrended"]["ci95"]}
               for ln, v in _rv["pilot4"].items()},
    "negatives_positive_after_detrending": _rv["negatives_positive_after_detrending"],
}
stats["detrended"]["gears_seeds_norm_r_range"] = [
    min(stats["detrended"]["gears"][k]["norm"]["r"] for k in _seed_runs),
    max(stats["detrended"]["gears"][k]["norm"]["r"] for k in _seed_runs)]

# The same quantities with the unnormalised comparator, for the sensitivity
# analysis stated in Limitations, read from the tables computed with it.
_g2 = pd.read_csv(RES / "gears_pilot" / "gears_vs_gwps_aligned_v2.csv")
_tk2 = pd.read_csv(RES / "gears_pilot" / "gears_vs_gwps_topk_v2.csv")
_ms2 = pd.read_csv(RES / "gears_multiseed" / "multiseed_vs_real.csv")
_cc2 = pd.read_csv(RES / "scenicplus_official" / "canonical_ground_truth_correlations.tsv", sep="\t")
_cc2 = _cc2[_cc2.ground_truth == "canonical"].set_index("line")
_ce2 = pd.read_csv(RES / "scenicplus_official" / "canonical_ground_truth_enrichment.tsv", sep="\t").set_index("line")
_sk2 = pd.read_csv(RES / "scenicplus_k562_gwps" / "scenicplus_vs_gwps_topk.csv").set_index("k")
_r100 = _tk2[(_tk2.k == 100) & (_tk2.direction == "DOWN")].iloc[0]
stats["published_comparator_sensitivity"] = {
    "pilot6_pearson": float(pearsonr(_g2.pred_delta, _g2.real_log)[0]),
    "pilot6_top100": int(_r100.overlap), "pilot6_top100_fold": float(_r100.fold),
    "multiseed_range": [float(_ms2.pearson_r.min()), float(_ms2.pearson_r.max())],
    "multiseed_mean": float(_ms2.pearson_r.mean()),
    "pilot3_range": [float(_cc2.loc[["A549", "PANC1", "HEPG2C3A"], "pearson_r_noSP1"].min()),
                     float(_cc2.loc[["A549", "PANC1", "HEPG2C3A"], "pearson_r_noSP1"].max())],
    "pilot5_pearson_noSP1": float(_cc2.loc["K562", "pearson_r_noSP1"]),
    "pilot5_p_noSP1": float(_cc2.loc["K562", "pearson_p_noSP1"]),
    "pilot5_regulon_fold": float(_ce2.loc["K562", "fold_vs_random"]),
    "scenicplus_top100": int(_sk2.loc[100, "down_overlap"]),
    "mbtrain_pearson": float(_sens["t1"]["published"]["ko_pub"]["r_mbtrain"]),
    "source": "unnormalised comparator files: gears_vs_gwps_aligned_v2.csv, gears_vs_gwps_topk_v2.csv, "
              "multiseed_vs_real.csv, canonical_ground_truth_*.tsv, scenicplus_vs_gwps_topk.csv",
}

# Drug against knockout over a common universe (scripts/gears/12). The version
# with the normalised comparator is the primary one, and the version with the
# unnormalised comparator is a sensitivity analysis.
def _plic_block(path):
    d = json.loads(path.read_text(encoding="utf-8"))
    t = pd.DataFrame(d["tests"])

    def _row(k, filt, comp):
        r = t[(t.k == k) & (t.drug_filter == filt) & (t.comparison == comp)].iloc[0]
        return {"overlap": int(r.overlap), "expected": float(r.expected), "fold": float(r.fold), "p": float(r.p)}
    m = d["sensitivity"]["expression_matched_null"]
    return {
        "universe": int(d["coverage"]["common_universe"]),
        "ko_vs_drug_k100": _row(100, "padj<0.1", "KO vs drug"),
        "gears_vs_drug_k100": _row(100, "padj<0.1", "GEARS vs drug"),
        "gears_vs_ko_k100": _row(100, "not applicable", "GEARS vs KO"),
        "ko_vs_drug_k200": _row(200, "padj<0.1", "KO vs drug"),
        "ko_vs_drug_k200_unfiltered": _row(200, "unfiltered", "KO vs drug"),
        "matched": {c: {"fold": float(m[c]["fold_matched"]), "p": float(m[c]["p_empirical"]),
                        "expected": float(m[c]["expected_matched"])}
                    for c in ("KO vs drug", "GEARS vs drug", "GEARS vs KO")},
        "rule_met": bool(d["rule"]["met"]),
        "shared_genes_k100": [x["gene"] for x in d["genes"]["ko_and_drug_k100"]],
        # The genes the drug lowers most across the transcriptome, named in the text.
        "drug_top30_genome": [x["gene"] for x in d["genes"]["drug_top30_genome"]],
        "source": str(path.relative_to(ROOT)).replace("\\", "/"),
    }


stats["plicamycin_common_universe"] = {
    "norm": _plic_block(RES / "gears_pilot" / "drug_vs_ko_common_universe_norm.json"),
    "pub": _plic_block(RES / "gears_pilot" / "drug_vs_ko_common_universe.json"),
    "drug_cell_line": "A549", "knockout_cell_line": "K562",
}

# Two post hoc sensitivity analyses (scripts/gears/15).
if "noisefree" in _sens:
    _nf = _sens["noisefree"]
    stats["noisefree_prediction"] = {
        "post_hoc": True, "job": _nf["job"],
        "r": _nf["r"], "r_mbtrain": _nf["r_mbtrain"], "delta_r": _nf["delta_r"],
        "delta_r_ci95": _nf["delta_r_ci95"], "p_bootstrap": _nf["p_bootstrap_one_sided"],
        "r_published_comparator": _nf["r_with_ko_pub"], "r_with_mbtrain": _nf["r_with_mbtrain"],
        "top100": int(_nf["top100"]["overlap"]), "top100_mbtrain": int(_nf["top100_mbtrain"]),
        "rank_raw": int(_nf["specificity"]["raw"]["rank"]),
        "rank_centred": int(_nf["specificity"]["centred"]["rank"]),
        "n_strong": int(_nf["specificity"]["raw"]["n"]),
        "noise": _nf["noise"],
        # Share of the variance of the primary-run prediction that is sampling
        # noise, if the noise is independent of the noise-free prediction: 1 - r^2.
        "noise_share_of_variance": 1 - _nf["noise"]["pearson_published_noisefree"] ** 2,
        "source": "results/trivial_references/gears_published_noisefree.csv, specificity_noisefree.csv",
    }
if "six_run_mean" in _sens:
    _ens = _sens["six_run_mean"]
    stats["six_run_average"] = {
        "post_hoc": True, "reference": "average of the six training-mean references",
        "r": _ens["r"], "r_mbtrain": _ens["r_mbtrain"], "delta_r": _ens["delta_r"],
        "delta_r_ci95": _ens["delta_r_ci95"], "p_bootstrap": _ens["p_bootstrap_one_sided"],
        "r_with_mbtrain": _ens["r_with_mbtrain"],
        "top100": int(_ens["top100"]["overlap"]), "top100_mbtrain": int(_ens["top100_mbtrain"]["overlap"]),
        "min_r_between_references": _ens["r_min_among_mbtrain"],
        "source": "results/trivial_references/trivial_references.json",
    }
_ctr = TRIV / "canonical_trivial_reference.tsv"
if _ctr.exists():
    _c = pd.read_csv(_ctr, sep="\t")
    stats["canonical_trivial_reference"] = {
        "post_hoc": True, "universe": 20000, "top": 200,
        "rows": {f"{r.signature}|{r.source}": {"overlap": int(r.overlap), "fold": float(r.fold_vs_random),
                                               "p": float(r.hypergeom_p)} for r in _c.itertuples()},
        "source": "results/trivial_references/canonical_trivial_reference.tsv",
    }
# Neighbours of SP1 in the GO graph of GEARS, a post hoc diagnostic for the
# Discussion (scripts/gears/16).
_gon = TRIV / "sp1_go_neighbours.json"
if _gon.exists():
    _g = json.loads(_gon.read_text(encoding="utf-8"))
    stats["gears_go_neighbours"] = {
        "post_hoc": True, "k": _g["k"], "gnn_layers": _g["gnn_layers"],
        "n_edges_to_sp1": _g["n_edges_to_sp1"],
        "neighbours": [v["gene"] for v in _g["neighbours"]],
        "perturbed_in_screen": _g["neighbours_perturbed_in_screen"],
        "n_trained": _g["n_trained_neighbours"],
        "splits": _g["per_run"],
        "runs_with_trained_neighbour": _g["runs_with_trained_neighbour"],
        "closest_knockouts": _g["closest_in_specificity"],
        "closest_knockouts_with_edge_to_sp1": _g["closest_with_edge_to_sp1"],
        "source": "results/trivial_references/sp1_go_neighbours.json",
    }

# ---------------------------------------------------------------------------
# Pilot 2: the SCENIC+ A549 regulon against the canonical collections
# ---------------------------------------------------------------------------
_p2 = pd.read_csv(RES / "scenicplus_official" / "overlap_test_official_A549.tsv",
                  sep="	").set_index("comparison")
stats["pilot2_a549_canonical"] = {
    "source_file": "results/scenicplus_official/overlap_test_official_A549.tsv",
    "regulon_size": int(_p2.loc["TRRUST_v2_full200", "regulon_size"]),
    "pct_canonical": {
        f: float(_p2.loc[f"{f}_full200", "pct_canonical"])
        for f in ("TRRUST_v2", "CollecTRI", "TRANSFAC_JASPAR", "ENCODE_ChEA")
    },
    "canonical_size": {
        f: int(_p2.loc[f"{f}_full200", "canonical_size"])
        for f in ("TRRUST_v2", "CollecTRI", "TRANSFAC_JASPAR", "ENCODE_ChEA")
    },
}

# The extended regulon, the other two values of the same paragraph.
_p2s = pd.read_csv(RES / "scenicplus_official" / "overlap_sensitivity_A549.tsv",
                   sep="	")
_ext = _p2s[_p2s["test"].str.startswith("SP1_top2889_")]
stats["pilot2_a549_extended_regulon"] = {
    "source_file": "results/scenicplus_official/overlap_sensitivity_A549.tsv",
    "n_targets": int(_ext["regulon"].iloc[0]),
    "best_pct_canonical": float(_ext["pct_canon"].max()),
    "best_source": _ext.loc[_ext["pct_canon"].idxmax(), "test"].split("_vs_")[1],
}

# The 30% threshold of pilot 2 cannot be reached with the regulon capped at 200
# targets in three of the four collections, and the same regulon is above chance
# in two of them.
_p2_src = ("TRRUST_v2", "CollecTRI", "TRANSFAC_JASPAR", "ENCODE_ChEA")
stats["pilot2_a549_canonical"]["fold"] = {
    f: float(_p2.loc[f"{f}_full200", "fold_vs_random"]) for f in _p2_src}
stats["pilot2_a549_canonical"]["p"] = {
    f: float(_p2.loc[f"{f}_full200", "hypergeom_p"]) for f in _p2_src}
stats["pilot2_a549_canonical"]["max_recall_pct_at_cap"] = {
    f: 100.0 * stats["pilot2_a549_canonical"]["regulon_size"]
    / stats["pilot2_a549_canonical"]["canonical_size"][f] for f in _p2_src}

# The enrichment p of pilot 5 does not say whether the regulon is depleted. The
# opposite tail measures that.
_re5 = stats["pilot5_scenicplus_k562_intra"]["regulon_enrichment"]
stats["pilot5_scenicplus_k562_intra"]["regulon_depletion_p"] = float(hypergeom.cdf(
    _re5["overlap"], _re5["universe"], _re5["down_observed"], _re5["regulon_size"]))

# How much the guide lowers SP1 in K562. Gilbert 2014 reports a typical 90-99%.
_spec_kd = pd.read_csv(RES / "trivial_references" / "specificity_per_perturbation.csv.gz",
                       usecols=["is_sp1", "strong", "fold_expr"])
_fe_strong = _spec_kd.loc[_spec_kd["strong"], "fold_expr"].dropna()
_fe_sp1 = float(_spec_kd.loc[_spec_kd["is_sp1"], "fold_expr"].iloc[0])
stats["sp1_knockdown_k562"] = {
    "source_file": "results/trivial_references/specificity_per_perturbation.csv.gz",
    "fold_expr": _fe_sp1,
    "knockdown_pct": 100.0 * (1.0 - _fe_sp1),
    "n_strong_with_fold_expr": int(len(_fe_strong)),
    "pct_strong_with_stronger_knockdown": 100.0 * float((_fe_strong < _fe_sp1).mean()),
    "median_strong_knockdown_pct": 100.0 * (1.0 - float(_fe_strong.median())),
}

# The pilot 4 comparator is the Scanpy logfoldchanges after a Wilcoxon test, with
# a pseudocount of 1e-9. Its correlations are checked not to depend on the tail
# of that distribution.
_de4 = pd.read_csv(RES / "scenicplus_official" / "crispr_nadig_hepg2_de.tsv",
                   sep="\t").dropna(subset=["gene"]).set_index("gene")
_clip4 = {}
for _ln in ("HEPG2C3A", "A549", "PANC1"):
    _s4 = pd.read_csv(RES / "scenicplus_official" / f"{_ln}_signature.csv").set_index("gene")["delta_mean"]
    _c4 = [g for g in _s4.index.intersection(_de4.index) if g != "SP1"]
    _clip4[_ln] = float(pearsonr(_s4.loc[_c4], _de4.loc[_c4, "log2FC"].clip(-1, 1))[0])
stats["pilot4_comparator_tail"] = {
    "source_file": "results/scenicplus_official/crispr_nadig_hepg2_de.tsv",
    "n_genes": int(len(_de4)),
    "pct_below_minus_0_1": 100.0 * float((_de4["log2FC"] < -0.1).mean()),
    "min_log2fc": float(_de4["log2FC"].min()),
    "pearson_noSP1_clipped_at_1": _clip4,
}

# ---------------------------------------------------------------------------
# Sanity checks
# ---------------------------------------------------------------------------
checks = []


def check(cond, msg):
    checks.append((bool(cond), msg))


_gs = stats["pilot5_sensitivity_n_estimators"]
check(1000 in _gs["runs"], "the sweep run with 1,000 estimators is missing")
check(_gs["conclusion_holds_in_all_runs"],
      "a run of the n_estimators sweep loses the pilot 5 anti-correlation")
check(all(r["signature_r_vs_published"] > 0.95 for r in _gs["runs"].values()),
      "a signature of the sweep departs from the 200-estimator signature more than expected")
check(all(abs(r["regulon_fold"] - p5["regulon_enrichment"]["fold_vs_random"]) < 1e-9
          for r in _gs["runs"].values()),
      "the regulon enrichment should be identical across the sweep: the parameter does not touch the network")

check(stats["ground_truth_check"]["identical"],
      "GEARS and SCENIC+ must share exactly the same measured log2FC")

# The multi-seed replicates agree more with each other than with the measurement.
if "pilot6_multiseed" in stats:
    check(stats["pilot6_multiseed"]["pairwise_pearson_mean"]
          > stats["pilot6_multiseed"]["pearson_mean"],
          f"agreement between replicates {stats['pilot6_multiseed']['pairwise_pearson_mean']:.3f} "
          f"should exceed agreement with the measurement {stats['pilot6_multiseed']['pearson_mean']:.3f}")

# Plicamycin does not reach the top decile in any line, and its correlation is
# negative in two lines and positive in the third.
_pl = stats["pilot1_celloracle"]["plicamycin_vs_prediction"]
check(_pl["n_lines_top_decile"] == 0,
      f"Plicamycin reaches the top decile in {_pl['n_lines_top_decile']} lines")
check(_pl["n_lines_negative"] == 2 and _pl["lines"]["A549"]["pearson_r"] > 0,
      "Plicamycin should be negative in H460 and SW480 and positive in A549, as the text states")

# With the normalised comparator one cross-tissue test, HepG2/C3A, is nominally
# significant with both pseudocounts, in the negative direction.
_ps = stats["pseudocount_sensitivity"]
check(_ps["cross_tissue_canonical_nominally_significant"] == ["HEPG2C3A"],
      "unit pseudocount: nominally significant cross-tissue tests "
      f"{_ps['cross_tissue_canonical_nominally_significant']}")
check(_ps["cross_tissue_legacy_nominally_significant"] == ["HEPG2C3A"],
      "0.01 pseudocount: nominally significant cross-tissue tests "
      f"{_ps['cross_tissue_legacy_nominally_significant']}")
check(2.5 < _ps["sd_ratio_legacy_over_canonical"] < 3.5,
      f"the 0.01 pseudocount widens the distribution {_ps['sd_ratio_legacy_over_canonical']:.2f} times "
      "and the text says threefold")
check(p5["n_control_cells_for_inference"] == 75328
      and stats["pilot4_scenicplus_nadig_hepg2"]["n_de_genes_fdr01"] == 119,
      "the values read from the logs (75,328 cells, 119 DE genes) differ from those in the manuscript")

# Two values equal to 8,246 derived along independent paths: the universe of the
# enrichment follows from expected = n*N/M on the TSV, and the n of the agreement
# from the intersection of the two ground truths. They must be the same set of
# genes. If they stop matching, one of them has changed universe while the text
# would still say 8,246 in both places.
check(p5["regulon_enrichment"]["universe"]
      == stats["pseudocount_sensitivity"]["agreement_n_genes"],
      f"enrichment universe {p5['regulon_enrichment']['universe']} "
      f"against agreement n "
      f"{stats['pseudocount_sensitivity']['agreement_n_genes']}")
# The head-to-head expectation is computed as K*K/universe. It must reproduce the
# fold of the result table in the rows where the fold is not zero, otherwise the
# formula is not the one that produced those values and the confidence interval
# would come from something else.
for _h in stats["head_to_head_topk_down"]:
    for _m in ("scenicplus", "gears"):
        _d = _h[_m]
        if _d["fold"]:
            check(abs(_d["overlap"] / _d["expected"] - _d["fold"]) < 0.01,
                  f"head-to-head {_m} K={_h['k']}: expected {_d['expected']:.4f} gives fold "
                  f"{_d['overlap'] / _d['expected']:.4f} and the table has {_d['fold']:.4f}")

# Expected range with the library-size-normalised comparator.
check(0.15 < p6["zero_shot"]["pearson_r"] < 0.25,
      f"GEARS Pearson out of range: {p6['zero_shot']['pearson_r']:.4f}")
# The manuscript argues that the pilot 6 correlation does not rest on SP1, unlike
# the apparent correlations of pilots 3 and 4. If that stopped being true, the
# paper would have to say something else.
check(abs(p6["zero_shot_no_SP1"]["pearson_r"] - p6["zero_shot"]["pearson_r"]) < 0.01,
      f"Removing SP1 moves the pilot 6 Pearson from "
      f"{p6['zero_shot']['pearson_r']:.4f} to {p6['zero_shot_no_SP1']['pearson_r']:.4f}, "
      f"and the text states that the result does not depend on SP1")

# The zero-shot setting is the central claim of the manuscript and is read from
# the metadata of the five runs. If any of them reported SP1 in training, the
# paper would state something false.
_gt = stats["gears_training"]
check(_gt["sp1_in_training"] is False,
      "A multi-seed replicate reports SP1 in training, and the "
      "manuscript states that the prediction is zero-shot")
check(_gt["n_replicates_documented"] == 5,
      f"{_gt['n_replicates_documented']} replicates are documented and the text says five")
# The 1,088 are conditions of the split including the control, not training
# perturbations.
check(_gt["n_conditions"] == 1088 and _gt["n_conditions_in_training"] == 1088,
      f"The split has {_gt['n_conditions']} conditions and the manuscript quotes 1,088")
check((_gt["n_train_perturbations"], _gt["n_val_perturbations"], _gt["n_test_perturbations"])
      == (733, 82, 272) and _gt["control_in_train"] and _gt["split_sizes_identical_across_runs"],
      f"Split: {_gt['n_train_perturbations']} / {_gt['n_val_perturbations']} / "
      f"{_gt['n_test_perturbations']} and the text says 733 / 82 / 272")
check(_gt["n_train_perturbations"] + _gt["n_val_perturbations"] + _gt["n_test_perturbations"]
      == _gt["n_conditions"] - 1,
      "The perturbations of the split plus the control should add up to the conditions")
check(_gt["n_perturbations_dropped"] == 5,
      f"The .err file lists {_gt['n_perturbations_dropped']} dropped perturbations "
      f"and the manuscript implies five (1,093 annotated minus 1,088 trained)")
check(_gt["n_annotated_perturbations"] == 1093,
      f"The annotated perturbations come to {_gt['n_annotated_perturbations']} and the "
      f"manuscript quotes 1,093")
check((_gt["n_cells"], _gt["n_genes"]) == (162246, 5000),
      f"The run log gives {_gt['n_cells']} x {_gt['n_genes']} and the "
      f"manuscript quotes 162,246 x 5,000")
check(p6["zero_shot"]["pearson_p"] < 1e-30,
      "The GEARS Pearson p should be highly significant, even though GEARS does not beat the trivial reference")
check(-0.10 < p5["without_SP1"]["pearson_r"] < 0.0,
      f"SCENIC+ K562 without SP1 should be slightly negative: {p5['without_SP1']['pearson_r']:.4f}")
check(p5["without_SP1"]["pearson_p"] < 0.05,
      "The anti-correlation of SCENIC+ K562 without SP1 should be significant")
check(p5["regulon_enrichment"]["fold_vs_random"] < 1.0,
      "The SP1 regulon of SCENIC+ K562 should be enriched less than chance")
check(65 <= p6["sign_agreement_top200_pct"] <= 80,
      f"Sign agreement out of range: {p6['sign_agreement_top200_pct']:.1f}%")
check(len(stats["pilot1_celloracle"]["three_way_intersection_genes"]) == 6,
      "The three-way intersection of pilot 1 should have 6 genes")
check(all(h["gears"]["fold"] > h["scenicplus"]["fold"] for h in h2h),
      "GEARS should beat SCENIC+ at every top-K")
check(len(stats["head_to_head_canonical_summary"]["sources_favouring_scenicplus"]) == 1,
      "Exactly one canonical source should favour SCENIC+ (TRANSFAC/JASPAR)")

if "pilot6_multiseed" in stats:
    ms_s = stats["pilot6_multiseed"]
    check(ms_s["n_replicates"] == 5, "There should be 5 multi-seed replicates")
    # With the normalised comparator the robustness criterion is not met: four
    # of the five replicates fall below 0.25, as the text states.
    check(not ms_s["verdict_robust"], "The multi-seed verdict should not be robust with KO_norm")
    check(sum(r["pearson_r"] < 0.25 for r in ms_s["per_seed"]) == 4,
          f"Replicates below 0.25: {sum(r['pearson_r'] < 0.25 for r in ms_s['per_seed'])}, the text says four")
    check(ms_s["reported_run_within_range"],
          "The run reported in the paper should fall within the multi-seed range")

# --- Normalised comparator, trivial reference and specificity ---------------------
_tr, _sp, _vd = stats["pilot6_trivial_reference"], stats["pilot6_specificity"], stats["verdict"]
check(not _vd["t1_passes"] and not _vd["t2_passes"],
      f"Verdict: T1 passes {_vd['t1_passes']}, T2 passes {_vd['t2_passes']}, and the text is written for neither")
_pr = _tr["runs"]["published"]
check(_pr["r_gears"] < _pr["r_mbtrain"] and _pr["delta_r_ci95"][0] < 0 < _pr["delta_r_ci95"][1]
      and _pr["top100_gears"] < _pr["top100_mbtrain"],
      "In the primary run GEARS should not beat the mean training response")
check(_tr["n_seeds_below_mbtrain"] == 4 and _tr["n_seeds_passing"] == 0,
      f"Seeds below the mean training response: {_tr['n_seeds_below_mbtrain']}")
check(abs(_pr["r_gears"] - p6["zero_shot_no_SP1"]["pearson_r"]) < 1e-9,
      "The T1 r is the pilot 6 r without SP1, over the same genes")
check(_sp["runs"]["published"]["rank_raw"] == 950 and _sp["runs"]["published"]["rank_centred"] == 1051
      and _sp["n_strong"] == 1962 and _sp["n_seeds_passing"] == 0,
      "Ranks of SP1 in the specificity test")
check(stats["comparator"]["external_validation_r"]["norm"] > stats["comparator"]["external_validation_r"]["pub"],
      "The normalised comparator should be closer to the normalised Replogle bulk")
check(stats["comparator"]["baseline_expression_r"]["norm"] < p6["zero_shot"]["pearson_r"]
      < stats["comparator"]["baseline_expression_r"]["pub"],
      "Baseline expression should fall below GEARS only with the normalised comparator")
_pn = stats["plicamycin_common_universe"]["norm"]
check(_pn["rule_met"] and _pn["ko_vs_drug_k100"]["overlap"] == 8 and _pn["gears_vs_drug_k100"]["overlap"] == 1,
      "Drug against knockout in the common universe: 8 and 1 of 100, with the rule of script 12 met")
check(stats["detrended"]["negatives_positive_after_detrending"] == [],
      f"Negative results that would change after detrending: {stats['detrended']['negatives_positive_after_detrending']}")
if "noisefree_prediction" in stats:
    _nf = stats["noisefree_prediction"]
    check(_nf["top100"] <= _nf["top100_mbtrain"] and _nf["rank_raw"] > 0.05 * _nf["n_strong"],
          "Without sampling noise, GEARS should still neither beat the reference in the top-100 nor be specific")
    check(0.7 < _nf["noise"]["mean_z2_published_vs_noisefree"] < 1.3,
          f"The difference between the primary-run and noise-free predictions should match sampling 300 cells: "
          f"{_nf['noise']['mean_z2_published_vs_noisefree']:.2f}")
if "six_run_average" in stats:
    _ens = stats["six_run_average"]
    check(_ens["delta_r_ci95"][0] > 0 and _ens["top100"] < _ens["top100_mbtrain"],
          "The average of the six runs beats its reference in r, with the CI above 0, "
          "but not in the top-100, as Limitations states")
if "gears_go_neighbours" in stats:
    _gn = stats["gears_go_neighbours"]
    check(_gn["n_trained"]["published"] == 0 and not _gn["closest_knockouts_with_edge_to_sp1"],
          "No GO neighbour of SP1 is in the training set of the primary run, and none of "
          "the perturbations closest to the prediction has an edge to SP1")
    check(not any(stats["pilot6_trivial_reference"]["runs"][r]["passes"]
                  or stats["pilot6_specificity"]["runs"][r]["passes"] for r in _gn["runs_with_trained_neighbour"]),
          "The replicates with a GO neighbour of SP1 in training pass neither of the two tests either")

failed = [m for ok, m in checks if not ok]
for ok, m in checks:
    print(f"  [{'OK ' if ok else 'FAIL'}] {m}")

out_path = OUT / "paper_statistics.json"
out_path.write_text(json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"\nWrote {out_path.relative_to(ROOT)}")
print(f"Sanity checks: {len(checks) - len(failed)}/{len(checks)} OK")

if failed:
    sys.exit("SANITY CHECKS FAILED:\n  - " + "\n  - ".join(failed))
