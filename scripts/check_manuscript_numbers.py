#!/usr/bin/env python
"""
Check that the key values written in the manuscript match
paper/results/paper_statistics.json and the other JSON files in paper/results/.

LaTeX cannot read the JSON at compile time without complicating the build, so
each value listed below is formatted from the data and searched for verbatim in
the printed text of the main and supplementary .tex files. A second list checks
the direction of the results, and the values printed inside the figures are
checked against the same data.

Usage:
    python scripts/paper_statistics.py && python scripts/check_manuscript_numbers.py

Exits with SystemExit if any value in the manuscript does not match the data.
A value added to the text needs its own entry here.
"""

import hashlib
import json
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TEX = ROOT / "paper" / "latex" / "01_Article_MainText.tex"
# The supplementary file is checked like the main text: the additional files are
# part of the manuscript and come from the same JSON files.
SUP = ROOT / "paper" / "latex" / "02_Article_Supplementary.tex"
STATS = ROOT / "paper" / "results" / "paper_statistics.json"
POWER = ROOT / "paper" / "results" / "power_analysis.json"
MULT = ROOT / "paper" / "results" / "multiplicity_and_ci.json"
HET = ROOT / "paper" / "results" / "heterogeneity_and_mapping.json"

if not STATS.exists():
    sys.exit("paper/results/paper_statistics.json is missing. Run scripts/paper_statistics.py first")

s = json.loads(STATS.read_text(encoding="utf-8"))
pw = json.loads(POWER.read_text(encoding="utf-8")) if POWER.exists() else None
mt = json.loads(MULT.read_text(encoding="utf-8")) if MULT.exists() else None
_by = {t["label"]: t for t in mt["tests"]} if mt else {}
hm = json.loads(HET.read_text(encoding="utf-8")) if HET.exists() else None
raw = TEX.read_text(encoding="utf-8")
if SUP.exists():
    raw += "\n" + SUP.read_text(encoding="utf-8")

# Strip LaTeX comments: only what is actually printed is checked.
body = "\n".join(re.sub(r"(?<!\\)%.*$", "", ln) for ln in raw.splitlines())

# Needles are searched for without line breaks, so that a phrase split by line
# wrapping in the .tex does not count as missing.
flat = " ".join(body.split())

p1 = s["pilot1_celloracle"]
ps = s["pseudocount_sensitivity"]
p3 = s["pilot3_scenicplus_cross_tissue"]
p4 = s["pilot4_scenicplus_nadig_hepg2"]
p5 = s["pilot5_scenicplus_k562_intra"]
p6 = s["pilot6_gears"]
h2h = {h["k"]: h for h in s["head_to_head_topk_down"]}
canon = {c["source"]: c for c in s["head_to_head_canonical"]}
p2 = s["pilot2_a549_canonical"]
p2x = s["pilot2_a549_extended_regulon"]
gtr = s["gears_training"]
ms = s["pilot6_multiseed"]
# Trivial reference, specificity and normalised comparator.
tr = s["pilot6_trivial_reference"]
_kd = s["sp1_knockdown_k562"]
_t4 = s["pilot4_comparator_tail"]
_det = s["detrended"]
_mf = [v["norm"]["matched_fold"] for v in _det["gears"].values()]
_det5_exp = _det["pilot5"]["norm"]["matched_expected"]
_t1 = tr["runs"]["published"]
sp = s["pilot6_specificity"]
_t2 = sp["runs"]["published"]
pcs = s["published_comparator_sensitivity"]
cmp_ = s["comparator"]
ver = s["verdict"]
_crit = float(re.search(r"r>([0-9.]+)", ms["verdict_criterion"]).group(1))
_het = hm["heterogeneity"]
_NUM = {0: "none", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
# Top 5% of the strong knockouts (SPEC_PERCENTILE in scripts/gears/test_constants.py).
_SPEC_PCT = 0.05
_ds = s["data_sources"]
_data_md = (ROOT / "docs" / "DATA.md").read_text(encoding="utf-8") if (ROOT / "docs" / "DATA.md").exists() else ""
_req_paper = (ROOT / "env" / "requirements-paper.txt").read_text(encoding="utf-8").splitlines()
_n_paper_pkgs = sum(1 for l in _req_paper if l.strip() and not l.strip().startswith("#"))
_word = {3: "three", 4: "four", 5: "five", 6: "six", 7: "seven"}.get(_n_paper_pkgs, str(_n_paper_pkgs))
pl = p1["plicamycin_vs_prediction"]
_gs = s["pilot5_sensitivity_n_estimators"]
# Methods and Limitations: thresholds of the two tests of pilot 6, its post hoc
# sensitivity analyses (script 15 and section 10 of script 14) and the drug in the
# common universe.
rc = tr["constants"]
nf = s["noisefree_prediction"]
ens = s["six_run_average"]
spr = sp["sensitivity_published_run"]
pln = s["plicamycin_common_universe"]["norm"]
_ovl = {t["k"]: t for t in pw["overlap_tests"]}
_a549 = next(l for l in p3["lines"] if l["line"] == "A549")
gon = s["gears_go_neighbours"]
_seeds_neighbour = [r for r in gon["runs_with_trained_neighbour"] if r != "published"]
_reg_sizes = [l["regulon_enrichment"]["regulon_size"] for l in p3["lines"]] + \
             [v["regulon_enrichment"]["regulon_size"] for v in p4["lines"].values()]
_reg_min, _reg_max = min(_reg_sizes), max(_reg_sizes)
_WORDS = {10: "ten", 11: "eleven", 12: "twelve", 13: "thirteen", 14: "fourteen",
          15: "fifteen", 16: "sixteen", 17: "seventeen", 18: "eighteen", 20: "twenty"}


def _pfmt(p):
    """Same rounding as the tables: two decimals from 0.1, three below."""
    return f"{p:.2f}" if p >= 0.1 else f"{p:.3f}"


def _ptab(p):
    """p value as in Table 4: decimal from 0.001, scientific notation below."""
    if p >= 0.001:
        return _pfmt(p)
    m, e = f"{p:.1e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def _psp(p):
    """p value in scientific notation as the prose writes it, with spaces."""
    m, e = f"{p:.1e}".split("e")
    return f"{m} \\times 10^{{{int(e)}}}"


def _t4_row(h):
    """Row of Table 4, with the largest fold of each K in bold."""
    best = max(("scenicplus", "gears", "mbtrain"), key=lambda m: h[m]["fold"])

    def celda(m, dec):
        c = f"{h[m]['overlap']} ({h[m]['fold']:.{dec}f}$\\times$)"
        return f"\\textbf{{{c}}}" if m == best else c

    return (f"{h['k']} & {celda('scenicplus', 2)} & {_pfmt(h['scenicplus']['p'])} & "
            f"{celda('gears', 1)} & {_ptab(h['gears']['p'])} & "
            f"{celda('mbtrain', 1)} & {_ptab(h['mbtrain']['p'])}")


def _sci0(p):
    """p value with one significant figure, as in 8 \\times 10^{-7}."""
    m, e = f"{p:.0e}".split("e")
    return f"{m} \\times 10^{{{int(e)}}}"


def _ord(n):
    """English ordinal with a thousands separator: 950th, 1,051st."""
    suf = "th" if 10 <= n % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n:,}{suf}"


def _p2s(p):
    """p value as in Table 5, with two significant figures: decimal from 0.001."""
    if p >= 0.001:
        return f"{p:.{1 - math.floor(math.log10(p))}f}"
    m, e = f"{p:.1e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def _mbc(src):
    """Mean training response against a canonical collection (post hoc, script 15)."""
    return s["canonical_trivial_reference"]["rows"][f"mbtrain_published|{src}"]


_T5_NAMES = {"TRRUST_v2": "TRRUST v2", "CollecTRI": "CollecTRI", "ENCODE_ChEA": "ENCODE-ChEA",
               "TRANSFAC_JASPAR": "TRANSFAC/JASPAR"}


def _t5_row(src):
    """Row of Table 5 with the three signatures and the largest fold in bold."""
    c = canon[src]
    celdas = [(c["scenicplus"]["fold"], c["scenicplus"]["p"]), (c["gears"]["fold"], c["gears"]["p"]),
              (_mbc(src)["fold"], _mbc(src)["p"])]
    top = max(f for f, _ in celdas)
    partes = [(f"\\textbf{{{f:.2f}}}" if f == top else f"{f:.2f}") + f" & {_p2s(p)}" for f, p in celdas]
    return f"{_T5_NAMES[src]} & " + " & ".join(partes) + " \\\\"


def _lowercase_sentences(text):
    """Sentences that start in lower case after a full stop, except abbreviations.

    A line of prose joined to a LaTeX comment leaves the rest of the sentence
    without its start: it compiles, passes the value checks and appears in the
    PDF starting in lower case.
    """
    bad = []
    for m in re.finditer(r"(?<![A-Za-z])[a-z][a-z)]*\. ([a-z]{2,})", text):
        before = text[max(0, m.start() - 6):m.end()]
        if re.search(r"(?:e\.g|i\.e|et al|vs|cf)\. [a-z]{2,}$", before):
            continue
        bad.append(text[max(0, m.start() - 25):m.end()])
    return bad


def _abstract_words():
    """Words of the abstract as plain text, labels included.

    This is what a submission form counts when the abstract is pasted: each
    formula becomes its tokens ("p = 0.002" is three). The limit is 250 words.
    """
    a = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", TEX.read_text(encoding="utf-8"), re.S).group(1)
    a = "\n".join(re.sub(r"(?<!\\)%.*$", "", ln) for ln in a.splitlines())
    a = re.sub(r"\\textbf\{([^}]*)\}", r"\1", a).replace("\\%", "%")
    a = re.sub(r"\$([^$]*)\$", lambda m: m.group(1).replace("\\times", "x"), a)
    return len(a.split())


_n_abstract = _abstract_words()
_h, _m, _sec = (int(x) for x in s["compute_scenicplus_k562"]["wall_clock"].split(":"))
_wall_phrase = f"{_h} hours {round(_m + _sec / 60)} minutes"

# (label, string that must appear in the text, canonical value for the report)
expected = [
    ("pilot1 pearson min", f"{p1['pearson_range'][0]:.3f}", p1["pearson_range"][0]),
    ("pilot1 pearson max", f"{p1['pearson_range'][1]:.3f}", p1["pearson_range"][1]),
    ("pilot1 spearman min", f"{p1['spearman_range'][0]:.3f}", p1["spearman_range"][0]),
    ("pilot1 spearman max", f"{p1['spearman_range'][1]:.3f}", p1["spearman_range"][1]),
    ("pilot1 enrich min", f"{p1['pairwise_overlap_enrichment_range'][0]:.2f}", None),
    ("pilot1 enrich max", f"{p1['pairwise_overlap_enrichment_range'][1]:.2f}", None),
    ("pilot3 noSP1 min", f"{abs(p3['pearson_noSP1_range'][0]):.3f}", None),
    # Exact p values of Table 2.
    *[(f"table2 p pearson {l['line']}", f"$p={l['pearson_p_noSP1']:.2f}$"
       if l['pearson_p_noSP1'] >= 0.1 else f"$p={l['pearson_p_noSP1']:.3f}$", None)
      for l in p3["lines"]],
    *[(f"table2 p spearman {l['line']}", f"$p={l['spearman_p_noSP1']:.2f}$", None)
      for l in p3["lines"]],
    ("table2 p pearson pilot4", f"$p={p4['lines']['HEPG2C3A']['p']:.2f}$", None),
    ("table2 p spearman pilot4",
     f"$p={p4['lines']['HEPG2C3A']['spearman_p_noSP1']:.2f}$", None),
    ("pilot4 regulon fold", f"{p4['regulon_enrichment']['fold_vs_random']:.2f}", None),
    ("pilot4 regulon p", f"{p4['regulon_enrichment']['hypergeom_p']:.3f}", None),
    ("pilot5 n_common", f"the {p5['with_SP1']['n']:,} genes", None),
    ("pilot5 pct nonzero", f"{p5['pct_nonzero_prediction']:.1f}\\%", None),
    ("pilot5 pearson with SP1", f"${p5['with_SP1']['pearson_r']:+.3f}$", None),
    ("pilot5 pearson without SP1", f"${p5['without_SP1']['pearson_r']:+.3f}$", None),
    ("pilot5 spearman with SP1", f"at ${p5['with_SP1']['spearman_rho']:+.3f}$ with SP1", None),
    ("pilot5 spearman without SP1", f"${p5['without_SP1']['spearman_rho']:+.3f}$ without", None),
    ("pilot5 raw p", f"raw $p = {p5['without_SP1']['pearson_p']:.3f}$", None),
    ("pilot5 expected by chance", f"against {p5['regulon_enrichment']['expected_random']:.1f} expected", None),
    ("pilot5 dispersion", f"{p5['pct_abs_pred_below_0_001']:.1f}\\%", None),
    ("pilot5 regulon overlap", str(p5["regulon_enrichment"]["overlap"]), None),
    ("pilot5 regulon fold", f"{p5['regulon_enrichment']['fold_vs_random']:.2f}-fold", None),
    ("pilot6 pearson", f"$r = {p6['zero_shot']['pearson_r']:+.3f}$", None),
    ("pilot6 spearman", f"Spearman correlation of ${p6['zero_shot']['spearman_rho']:+.3f}$", None),
    ("pilot6 n in Table 3", f"$n = {p6['zero_shot']['n']:,}$ aligned genes", None),
    ("pilot6 without SP1, Table 3 footnote",
     f"excluding it gives $r = {p6['zero_shot_no_SP1']['pearson_r']:+.3f}$ for GEARS and "
     f"${_t1['r_mbtrain']:+.3f}$ for the reference", None),
    ("pilot6 spearman without SP1", f"{p6['zero_shot_no_SP1']['spearman_rho']:.3f}", None),
    ("pilot6 n_genes", f"{p6['zero_shot']['n']:,}", None),
    ("pilot6 sign agreement", f"{p6['sign_agreement_top200_pct']:.1f}\\%", None),
    ("ground truth shared", f"{s['ground_truth_check']['n_shared_genes']:,}", None),
    # The SCENIC+ top-100 is checked in the K=100 row of Table 4.
    ("h2h k100 gears overlap", f"recovered {h2h[100]['gears']['overlap']}", None),
    ("h2h k100 gears fold", f"{h2h[100]['gears']['fold']:.1f} times", None),
    ("h2h k200 gears overlap", f"{h2h[200]['gears']['overlap']} ({h2h[200]['gears']['fold']:.1f}$\\times$)", None),
    # The other values of the head-to-head paragraph.
    ("h2h k100 GEARS p", f"($p = {_psp(h2h[100]['gears']['p'])}$)", None),
    ("h2h k200 counts",
     f"the counts were {h2h[200]['scenicplus']['overlap']} and {h2h[200]['gears']['overlap']}", None),
    ("h2h k50 GEARS p", f"($p = {h2h[50]['gears']['p']:.3f}$ at $K = 50$)", None),
    ("h2h GEARS range above chance",
     f"between {min(h['gears']['fold'] for h in h2h.values()):.1f} and "
     f"{max(h['gears']['fold'] for h in h2h.values()):.1f} times above chance", None),
    # The whole of Table 4, row by row.
    *[(f"table4 K={h['k']}", _t4_row(h), None) for h in s["head_to_head_topk_down"]],
    ("canonical TRRUST scenic", f"{canon['TRRUST_v2']['scenicplus']['fold']:.2f}-fold", None),
    ("canonical TRRUST gears", f"{canon['TRRUST_v2']['gears']['fold']:.2f}-fold", None),
    ("canonical TRANSFAC scenic", f"{canon['TRANSFAC_JASPAR']['scenicplus']['fold']:.2f}-fold", None),
    ("canonical TRANSFAC gears", f"{canon['TRANSFAC_JASPAR']['gears']['fold']:.2f}-fold", None),
    ("multiseed pearson mean", f"${ms['pearson_mean']:+.3f}$", None),
    ("multiseed pearson min", f"${ms['pearson_min']:+.3f}$", None),
    ("multiseed pearson max", f"${ms['pearson_max']:+.3f}$", None),
    ("multiseed top100 range",
     f"ranged from {ms['top100_min']} to {ms['top100_max']} with a mean of {ms['top100_mean']:.0f}", None),
    ("multiseed pairwise range", f"from {ms['pairwise_pearson_min']:.2f} to {ms['pairwise_pearson_max']:.2f}", None),
    # Pilot 3 has moderate heterogeneity and pilot 4 none, so each has its own I2.
    ("het: I2 pilot 4", f"($I^2 = {round(_het['pilot4_nadig']['I2_percent'])}$, "
                        f"$p = {_het['pilot4_nadig']['p_heterogeneity']:.2f}$)", None),
    ("het: I2 pilot 3", f"($I^2 = {round(_het['pilot3_cross_tissue']['I2_percent'])}\\%$, "
                        f"$p = {_het['pilot3_cross_tissue']['p_heterogeneity']:.2f}$)", None),
    ("het: I2 pilot 1", f"($I^2 = {round(_het['pilot1_internal']['I2_percent'])}\\%$", None),
    ("het: pooled pilot3", f"${hm['heterogeneity']['pilot3_cross_tissue']['pooled_r_random']:+.3f}$ for pilot 3 (95\\% CI", None),
    ("het: pooled pilot4", f"${hm['heterogeneity']['pilot4_nadig']['pooled_r_random']:+.3f}$ for pilot 4 (95\\% CI", None),
    ("het: pooled pilot1", f"{hm['heterogeneity']['pilot1_internal']['pooled_r_random']:.3f}", None),
    ("map: genes lost", str(hm['id_mapping']['gears_lost']), None),
    ("map: pct lost", f"{hm['id_mapping']['gears_lost_pct']:.1f}", None),
    ("map: shared genes", f"{hm['id_mapping']['genes_shared_by_both_methods']:,}", None),
    ("fdr: n tests", f"family of {mt['n_tests']} tests", None),
    ("fdr: n wide family", f"wider family of {mt['n_tests_wide_family']}", None),
    ("fdr: n sensitivity", f"remaining {mt['n_sensitivity_tests']}", None),
    ("fdr: positive claims surviving",
     f"{_WORDS[mt['n_positive_surviving_fdr']].capitalize()} of the {_WORDS[mt['n_positive_claims']]}", None),
    ("ci: GEARS pearson low", f"{_by['GEARS vs K562 KO, Pearson']['ci95'][0]:.3f}", None),
    ("ci: GEARS pearson high", f"{_by['GEARS vs K562 KO, Pearson']['ci95'][1]:.3f}", None),
    # External value cited in the Discussion (Cusanovich 2014, PLOS Genet 10:e1004226).
    # It does not come from our data, and is fixed here so that editing cannot alter it.
    ("external: non-functional binding", "88.9", None),
    ("q: pilot5 without SP1, prose", f"$q = {_by['SCENIC+ K562 vs K562 KO, SP1 excluded']['q_value']:.3f}$", None),
    ("q: pilot5 without SP1, table", f"q={_by['SCENIC+ K562 vs K562 KO, SP1 excluded']['q_value']:.3f}$", None),
    # Pseudocount sensitivity, stated in Limitations
    ("sens: 0.01-pseudocount range", f"$[{ps['cross_tissue_range_legacy'][0]:+.3f}, {ps['cross_tissue_range_legacy'][1]:+.3f}]$", None),
    ("sens: regulon, unit to 0.01 pseudocount", f"from {ps['regulon_fold_canonical']:.2f} to {ps['regulon_fold_legacy']:.2f}", None),
    ("sens: ground-truth agreement", f"Spearman {ps['agreement_spearman']:.3f} over {ps['agreement_n_genes']:,} genes", None),
    ("power: maximum resolvable r", f"{pw['summary']['max_detectable_r']:.3f}", None),
    ("power: resolvable r pilot 5", f"above {[t for t in pw['correlation_tests'] if t['pilot']=='pilot 5'][0]['detectable_r_at_80_power']:.3f}", None),
    ("power: min overlap SC+ K=100", f"is {[t for t in pw['overlap_tests'] if t['k']==100][0]['min_overlap_scenicplus']} genes at $K = 100$", None),
    ("power: min overlap SC+ K=200", f"and {[t for t in pw['overlap_tests'] if t['k']==200][0]['min_overlap_scenicplus']} at $K = 200$", None),
    ("power: min overlap GEARS K=100", str([t for t in pw['overlap_tests'] if t['k']==100][0]['min_overlap_gears']), None),
    ("power: min overlap GEARS K=200", str([t for t in pw['overlap_tests'] if t['k']==200][0]['min_overlap_gears']), None),
    (
        "canonical TRANSFAC size",
        f"{canon['TRANSFAC_JASPAR']['canonical_size']:,}",
        None,
    ),
    # Pilot 2: recovery of the canonical targets and the extended regulon.
    ("pilot2: worst source, ENCODE-ChEA", f"from {p2['pct_canonical']['ENCODE_ChEA']:.2f}\\%", None),
    ("pilot2: best source, TRRUST", f"{p2['pct_canonical']['TRRUST_v2']:.2f}\\% in TRRUST", None),
    ("pilot2: extended regulon, targets", f"{p2x['n_targets']:,}", None),
    ("pilot2: extended regulon, best pct", f"{p2x['best_pct_canonical']:.2f}", None),
    # Enrichment in pilot 2, depletion of the pilot 5 regulon, SP1 knockdown, the
    # pilot 4 comparator and the sensitivity analyses.
    ("pilot2: TRRUST enrichment",
     f"({p2['fold']['TRRUST_v2']:.2f}-fold, $p = {p2['p']['TRRUST_v2']:.3f}$)", None),
    ("pilot2: CollecTRI enrichment",
     f"({p2['fold']['CollecTRI']:.2f}-fold, $p = {_psp(p2['p']['CollecTRI'])}$)", None),
    ("pilot2: not enriched, ENCODE-ChEA", f"ENCODE-ChEA ({p2['fold']['ENCODE_ChEA']:.2f}-fold)", None),
    ("pilot2: not enriched, TRANSFAC", f"TRANSFAC/JASPAR ({p2['fold']['TRANSFAC_JASPAR']:.2f}-fold)", None),
    ("pilot5: regulon depletion", f"depletion ($p = {p5['regulon_depletion_p']:.2f}$)", None),
    ("SP1: knockdown in K562 against the strong knockouts",
     f"{_kd['knockdown_pct']:.0f}\\%, less than in {_kd['pct_strong_with_stronger_knockdown']:.0f}\\% of the strong", None),
    ("SP1: median knockdown of the strong knockouts", f"whose median is {_kd['median_strong_knockdown_pct']:.0f}\\%", None),
    ("pilot4: genes below -0.1", f"{_t4['pct_below_minus_0_1']:.1f}\\% of its {_t4['n_genes']:,} genes", None),
    ("pilot4: correlations with the clipped fold-change",
     "leaves them at ${:+.3f}$, ${:+.3f}$ and ${:+.3f}$".format(
         *(_t4['pearson_noSP1_clipped_at_1'][k] for k in ("HEPG2C3A", "A549", "PANC1"))), None),
    ("reference: baseline expression, top-100", f"alone recovered {tr['baseline_expression_top100']} of the 100", None),
    ("replicates: matched null, range",
     "between {:.2f} and {:.2f}-fold".format(min(_mf), max(_mf)), None),
    ("primary run: matched null",
     f"{_det['gears']['published']['norm']['matched_fold']:.2f}-fold ($p = {_det['gears']['published']['norm']['matched_p']:.2f}$) in the primary run", None),
    ("T2 with the unnormalised comparator",
     f"{_ord(sp['sensitivity_published_run']['pub_strong']['rank_raw'])} of the strong perturbations against the unnormalised", None),
    ("T2 with the Z-normalised Replogle bulk",
     f"{_ord(sp['sensitivity_published_run']['z_strong']['rank_raw'])} against the Z-normalised", None),
    ("detrended: GEARS",
     "$r = {:.3f}$ (95\\% CI {:.3f} to {:.3f})".format(
         _det['gears']['published']['norm']['r'], *_det['gears']['published']['norm']['ci95']), None),
    ("detrended: pilot 5",
     "$r = {:+.3f}$ (${:+.3f}$ to ${:+.3f}$)".format(
         _det['pilot5']['norm']['r'], *_det['pilot5']['norm']['ci95']), None),
    ("matched null: pilot 5 expectation", f"against {_det5_exp:.1f} expected", None),
    ("matched null: GEARS",
     f"those of GEARS {_det['gears']['published']['norm']['matched_overlap']}, against {_det['gears']['published']['norm']['matched_expected']:.1f}", None),
    # Size of the GEARS training set, quoted in a figure and twice in the text.
    ("GEARS: annotated perturbations", f"{gtr['n_annotated_perturbations']:,}", None),
    ("GEARS: trained perturbations", f"{gtr['n_conditions_in_training']:,}", None),
    ("GEARS: training cells", f"{gtr['n_cells']:,}", None),
    # Each needle carries context so that it cannot match another quantity with
    # the same digits.
    ("multi-seed: pairwise mean", f"mean of {ms['pairwise_pearson_mean']:.2f}", None),
    ("multi-seed: mean against the measurement", f"against a mean of {ms['pearson_mean']:.2f}", None),
    # The values printed in Figure 3 are checked in the PDF further down.
    ("0.01-pseudocount comparator: HepG2/C3A p", f"$p = {ps['cross_tissue_legacy_p']['HEPG2C3A']:.3f}$", None),
    ("Plicamycin A549", f"${pl['lines']['A549']['pearson_r']:+.2f}$", None),
    ("Plicamycin H460", f"${pl['lines']['H460']['pearson_r']:+.2f}$", None),
    ("Plicamycin SW480", f"${pl['lines']['SW480']['pearson_r']:+.2f}$", None),
    ("Nadig: DE genes at FDR<0.1", f"{p4['n_de_genes_fdr01']} genes reached significance", None),
    ("K562: control cells", f"{p5['n_control_cells_for_inference']:,} non-targeting control cells", None),
    ("K562: job wall-clock time", _wall_phrase, None),
    ("K562: job peak memory", f"{round(s['compute_scenicplus_k562']['max_memory_gb'])} GB peak memory", None),
    # The GEARS p in TRRUST is written in decimal, like every p from 0.001 upwards
    # in the same table.
    ("canonical TRRUST gears p", f"$p = {canon['TRRUST_v2']['gears']['p']:.4f}$", None),
    ("table5 TRRUST gears p", f"& {canon['TRRUST_v2']['gears']['p']:.4f} ", None),
    ("ATAC K562: peaks", f"{round(s['atac_peaks']['K562']['n_peaks'] / 1000) * 1000:,} peaks", None),
    # Accessions of the primary data, in the Data section.
    ("data: Replogle figshare", _ds["replogle_2022"]["figshare_doi"], None),
    ("data: GEARS dataverse", f"Harvard Dataverse file {_ds['gears_training_set']['dataverse_datafile']}", None),
    ("data: Nadig GEO", f"GEO accession {_ds['nadig_2024']['geo_accession']}", None),
    ("data: Tahoe HF", _ds["tahoe_100m"]["huggingface_dataset"].replace("_", "\\_"), None),
    ("data: collections, download date", "downloaded on 22 April 2026", None),
    # Table 2: the column with SP1 and the two cross-tissue rows of pilot 4, with
    # the legend that states sizes and universes.
    *[(f"table2 with SP1 {l['line']}", f"& ${l['pearson_r']:+.3f}$ &", None) for l in p3["lines"]],
    *[(f"table2 with SP1 pilot4 {k}", f"& ${v['pearson_r']:+.3f}$ &", None) for k, v in p4["lines"].items()],
    ("table2 with SP1 pilot5", f"$\\mathbf{{{p5['with_SP1']['pearson_r']:+.3f}}}$", None),
    *[(f"table2 n pilot4 {k}", f"Nadig HepG2 & {v['n_common']} &", None) for k, v in p4["lines"].items()],
    *[(f"table2 pearson pilot4 {k}", f"${v['pearson_noSP1']:+.3f}$ ($p={_pfmt(v['p'])}$)", None)
      for k, v in p4["lines"].items()],
    *[(f"table2 spearman pilot4 {k}", f"${v['spearman_rho_noSP1']:+.3f}$ ($p={_pfmt(v['spearman_p_noSP1'])}$)", None)
      for k, v in p4["lines"].items()],
    *[(f"table2 fold pilot4 {k}",
       f"fold {v['regulon_enrichment']['fold_vs_random']:.2f} ($p={_pfmt(v['regulon_enrichment']['hypergeom_p'])}$)", None)
      for k, v in p4["lines"].items()],
    *[(f"table2 fold pilot3 {l['line']}",
       f"fold {l['regulon_enrichment']['fold_vs_random']:.2f} ($p={_pfmt(l['regulon_enrichment']['hypergeom_p'])}$)", None)
      for l in p3["lines"]],
    ("table2 regulon sizes", f"capped at 200 targets, all of them measured in K562 and {_reg_min} to {_reg_max}", None),
    ("table2 universes",
     f"the {p5['regulon_enrichment']['universe']:,} genes measured by Replogle or the "
     f"{p4['lines']['HEPG2C3A']['regulon_enrichment']['universe']:,} measured by Nadig", None),
    # SCENIC+ hyperparameters stated in Methods. Those not in the JSON are fixed
    # here against 02_scenic_plus_official.py (custom_gbm_kwargs, DOWNSAMPLE_CELLS
    # and n_iter), so that the text cannot change them unless this list changes too.
    ("scenicplus: n_estimators used", f"{_gs['published_n_estimators']} estimators", None),
    ("scenicplus: library default", f"default of {_gs['library_default_n_estimators']:,}", None),
    ("scenicplus: learning rate", "learning rate of 0.01", None),
    ("scenicplus: max_features", "10\\% of the features", None),
    ("scenicplus: subsampling", "25,000 cells", None),
    ("scenicplus: n_iter", "three propagation rounds", None),
    ("sweep: n1000 pearson", f"${_gs['runs']['1000']['pearson_noSP1']:+.3f}$ ($p = {_gs['runs']['1000']['pearson_p_noSP1']:.3f}$)", None),
    # The two Spearman values carry the context of Methods, so that they cannot
    # match the table of Additional file 2 instead.
    ("sweep: 200-estimator value in Methods", f"moved from ${p5['without_SP1']['pearson_r']:+.3f}$ to", None),
    ("sweep: spearman in Methods",
     f"rank correlation from ${p5['without_SP1']['spearman_rho']:+.3f}$ to "
     f"${_gs['runs']['1000']['spearman_noSP1']:+.3f}$ and ${_gs['runs']['5000']['spearman_noSP1']:+.3f}$", None),
    ("sweep: n5000 pearson", f"${_gs['runs']['5000']['pearson_noSP1']:+.3f}$ ($p = {_gs['runs']['5000']['pearson_p_noSP1']:.4f}$)", None),
    ("sweep: signatures", f"correlated at {_gs['runs']['1000']['signature_r_vs_published']:.2f} and {_gs['runs']['5000']['signature_r_vs_published']:.2f}", None),
    ("sweep: estimators", f"{_gs['runs']['1000']['n_estimators']:,} and with {_gs['runs']['5000']['n_estimators']:,} estimators", None),
    # Trivial reference and specificity of pilot 6, normalised comparator and
    # GEARS splits.
    ("GEARS: training split",
     f"assigns {gtr['n_train_perturbations']} of these perturbations, together with the control, to training, "
     f"{gtr['n_val_perturbations']} to validation and {gtr['n_test_perturbations']} to testing", None),
    ("abstract: training perturbations", f"trained on {gtr['n_train_perturbations']} measured perturbations", None),
    ("reference: training perturbations",
     f"response of the {gtr['n_train_perturbations']} training perturbations", None),
    ("abstract: GEARS r", f"reached $r = {p6['zero_shot']['pearson_r']:+.3f}$ over {p6['zero_shot']['n']:,} genes", None),
    ("abstract: pilot 5 without SP1",
     f"excluding SP1 was ${p5['without_SP1']['pearson_r']:+.3f}$ ($p = {p5['without_SP1']['pearson_p']:.3f}$)", None),
    ("T1: reference r", f"reached $r = {_t1['r_mbtrain']:+.3f}$", None),
    ("T1: difference and 95% CI",
     f"The difference with GEARS was ${_t1['delta_r']:+.3f}$ (95\\% CI ${_t1['delta_r_ci95'][0]:+.3f}$ "
     f"to ${_t1['delta_r_ci95'][1]:+.3f}$)", None),
    ("T1: top-100", f"the mean response recovered {_t1['top100_mbtrain']} and GEARS {_t1['top100_gears']}", None),
    ("T1: GEARS against the reference", f"correlated with each other at {_t1['r_gears_mbtrain']:.2f}", None),
    ("T1: seeds below the reference",
     f"In {_NUM[tr['n_seeds_below_mbtrain']]} of the five training replicates GEARS also fell below the mean response", None),
    ("T1 with the unnormalised comparator",
     f"${pcs['pilot6_pearson']:+.3f}$ and ${pcs['mbtrain_pearson']:+.3f}$, with the mean response ahead in "
     f"{_NUM[tr['n_seeds_below_mbtrain_published_comparator']]} of the five replicates", None),
    ("unnormalised comparator, abstract", f"normalisation the model reached $r = {pcs['pilot6_pearson']:+.3f}$", None),
    ("unnormalised comparator, pilot 6", f"it looked stronger, at $r = {pcs['pilot6_pearson']:+.3f}$", None),
    ("comparator: SP1 library", f"carried a {cmp_['library_reduction_pct']:.1f}\\% smaller library", None),
    ("T2: strong perturbations", f"Among the {sp['n_strong']:,} perturbations of the genome-wide screen", None),
    ("T2: raw rank", f"ranked {_ord(_t2['rank_raw'])} by its correlation with the prediction", None),
    ("T2: centred rank", f"and {_ord(_t2['rank_centred'])} after removing the response that all of them share", None),
    ("T2: abstract", f"ranking it {_ord(_t2['rank_raw'])} of {sp['n_strong']:,}", None),
    ("T2: correlation with SP1", f"The correlation with SP1, {_t2['r_sp1']:.2f}, sat at the median", None),
    ("T2: closest knockouts",
     ", ".join(g["gene"] for g in sp["most_similar_raw"][:5]) + f" and {sp['most_similar_raw'][5]['gene']}, "
     f"at correlations between {sp['most_similar_raw'][5]['r']:.2f} and {sp['most_similar_raw'][0]['r']:.2f}", None),
    ("T2: essential-gene screen",
     f"{sp['top50_in_essential_screen']} of the 50 closest are perturbations of the essential-gene screen", None),
    ("table3 pearson",
     f"Pearson $r$ ($\\log_2$ fold-change) & ${p6['zero_shot']['pearson_r']:+.3f}$ & ${p6['mbtrain']['pearson_r']:+.3f}$", None),
    ("table3 spearman",
     f"Spearman $\\rho$ ($\\log_2$ fold-change) & ${p6['zero_shot']['spearman_rho']:+.3f}$ "
     f"& ${p6['mbtrain']['spearman_rho']:+.3f}$", None),
    ("table3 top-100", f"Top-100 down recovered & {_t1['top100_gears']} & {_t1['top100_mbtrain']}", None),
    ("table3 sign agreement",
     f"Sign agreement, top-200 & {p6['sign_agreement_top200_pct']:.1f}\\% & {p6['mbtrain_sign_agreement_top200_pct']:.1f}\\%", None),
    ("table3 SP1 rank",
     f"Rank of SP1 among {sp['n_strong']:,} knockouts & {_t2['rank_raw']:,} "
     f"& {sp['reference_ranks_raw']['mbtrain_published']:,}", None),
    ("multi-seed: standard deviation", f"standard deviation of {ms['pearson_sd']:.3f}", None),
    ("multi-seed: below the criterion",
     f"{_NUM[sum(r['pearson_r'] < _crit for r in ms['per_seed'])]} of the five fell below {_crit:.2f}", None),
    ("multi-seed: weakest top-100",
     f"the weakest at $p = {_sci0(max(r['top100_down_p'] for r in ms['per_seed']))}$", None),
    ("multi-seed: shared top-100",
     f"shared between {ms['pairwise_top100_shared_min']} and {ms['pairwise_top100_shared_max']} "
     f"of their 100 most downregulated genes", None),
    ("multi-seed: recovered by each", f"recovered {ms['top100_min']} to {ms['top100_max']} of the measured ones", None),
    # Power against the reference effect, the GEARS r with the normalised
    # comparator. The minimum is rounded down.
    ("power: reference effect", f"the $r = {pw['parameters']['reference_effect']:.3f}$ obtained in pilot 6", None),
    ("power: minimum, Discussion",
     f"had power above {int(pw['summary']['min_power_for_reference_effect'] * 100) / 100:.2f}", None),
    ("power: minimum, Methods",
     f"exceeds {int(pw['summary']['min_power_for_reference_effect'] * 100) / 100:.2f} in all seven negative tests", None),
    # Methods, normalised comparator
    ("Methods: training conditions",
     f"The {gtr['n_train_conditions']} conditions its split assigns to training, "
     f"{gtr['n_train_perturbations']} perturbations and the control", None),
    ("Methods: reference library", f"{cmp_['l_ref']:,.0f} UMIs per cell", None),
    ("Methods: SP1 library", f"have a library {cmp_['library_reduction_pct']:.1f}\\% smaller", None),
    ("Methods: effect of depth", f"by up to {-math.log2(cmp_['library_sp1_over_ref']):.2f}", None),
    ("Methods: unnormalised baseline expression",
     f"reached $r = {cmp_['baseline_expression_r']['pub']:.2f}$ against the measured signature", None),
    ("Methods: normalised baseline expression", f"and with it $r = {cmp_['baseline_expression_r']['norm']:.2f}$", None),
    ("Methods: external validation",
     f"at Pearson {cmp_['external_validation_r']['norm']:.3f} against {cmp_['external_validation_r']['pub']:.3f}", None),
    ("Methods: control cells of the noise-free prediction", f"over all {nf['noise']['control_cells']:,} control cells", None),
    # Methods, the two tests of pilot 6
    ("Methods: T1 conditions", f"over the {gtr['n_train_conditions']} conditions of the training split", None),
    ("Methods: T1 scaling", f"scales the reference by {gtr['n_train_perturbations']}/{gtr['n_train_conditions']}", None),
    ("Methods: T1 genes", f"over the {tr['n_genes']:,} aligned genes other than SP1", None),
    ("Methods: T1 bootstrap", f"from {rc['B_BOOT']:,} bootstrap resamples of genes", None),
    ("Methods: T1 top-K", f"how many of the {rc['K_TOP']} most downregulated measured genes", None),
    ("Methods: T2 criteria",
     f"at least {rc['STRONG_AD_MIN']} genes changed by the Anderson-Darling test, at least "
     f"{rc['STRONG_CELLS_MIN']} cells, and a knockdown of at least {round(100 * (1 - rc['STRONG_FOLD_MAX']))}\\%", None),
    ("Methods: T2 strong knockouts",
     f"select {sp['n_strong']:,} perturbations, against the {sp['n_strong_published_by_replogle']:,} the authors", None),
    ("Methods: T2 percentile", f"ranks within the top {rc['SPEC_PERCENTILE'] * 100:.0f}\\% on both", None),
    ("Methods: replicates required", f"by at least {_NUM[rc['SEEDS_REQUIRED']]} of the five replicates", None),
    ("Methods: reference from the whole screen",
     f"predicts that knockout at $r = {tr['mbgwps_r']['all']:.3f}$, above GEARS", None),
    ("Methods: SP1 among all perturbations",
     f"Ranked among all {spr['norm_all']['n']:,} perturbations of the screen instead of only the strong ones, "
     f"SP1 is {_ord(spr['norm_all']['rank_raw'])}", None),
    # Methods, statistics
    ("Methods: observed SCENIC+ overlaps",
     f"against the {_ovl[100]['observed_scenicplus']} and {_ovl[200]['observed_scenicplus']} genes it recovered", None),
    ("Methods: regulon threshold",
     f"marks {100 * ps['fraction_below_threshold']['norm']:.1f}\\% of them in the normalised measurement and "
     f"{100 * ps['fraction_below_threshold']['pub']:.1f}\\% in the unnormalised one", None),
    ("C2: common universe", f"over the {pln['universe']:,} genes present in all three", None),
    # Limitations
    ("Lim: pilot 3 unnormalised",
     f"ran from ${pcs['pilot3_range'][0]:+.3f}$ to ${pcs['pilot3_range'][1]:+.3f}$", None),
    ("Lim: pilot 5 unnormalised", f"$r = {pcs['pilot5_pearson_noSP1']:+.3f}$, still significant", None),
    ("Lim: unit-pseudocount range",
     f"from $[{ps['cross_tissue_range_canonical'][0]:+.3f}, {ps['cross_tissue_range_canonical'][1]:+.3f}]$ to", None),
    ("Lim: A549 changes sign",
     f"Only A549 in pilot 3 changed sign, from ${_a549['pearson_r_noSP1']:+.3f}$ to "
     f"${ps['cross_tissue_legacy_r']['A549']:+.3f}$", None),
    ("Lim: HepG2/C3A with both pseudocounts",
     f"($p = {ps['cross_tissue_canonical_p']['HEPG2C3A']:.3f}$ and $p = {ps['cross_tissue_legacy_p']['HEPG2C3A']:.3f}$)",
     None),
    ("Lim: noise share", f"accounts for about {100 * nf['noise_share_of_variance']:.0f}\\% of the variance", None),
    ("Lim: noise-free, r",
     f"from {_t1['r_gears']:.3f} to {nf['r']:.3f}, against {nf['r_mbtrain']:.3f} for the reference", None),
    ("Lim: noise-free, top-100", f"level with the reference at {nf['top100']} genes", None),
    ("Lim: noise-free, SP1",
     f"left SP1 {_ord(nf['rank_raw'])} of the {nf['n_strong']:,} strong knockouts", None),
    ("Lim: six-run average, r",
     f"lifted the correlation to {ens['r']:.3f}, above the {ens['r_mbtrain']:.3f} of their averaged references", None),
    ("Lim: six-run average, CI",
     f"(difference ${ens['delta_r']:+.3f}$, 95\\% CI ${ens['delta_r_ci95'][0]:+.3f}$ to "
     f"${ens['delta_r_ci95'][1]:+.3f}$)", None),
    ("Lim: six-run average, top-100",
     f"than its reference, {ens['top100']} against {ens['top100_mbtrain']}", None),
    # Discussion, Implications and Conclusions
    ("Disc: power against the reference effect",
     f"to detect a correlation of {pw['parameters']['reference_effect']:.3f}, the one", None),
    ("Disc: pilot 5 regulon",
     f"overlapped the downregulated genes {p5['regulon_enrichment']['fold_vs_random']:.2f} times as often as chance",
     None),
    ("Disc: specificity in the six runs",
     f"in none of the six runs did SP1 rank among the {rc['SPEC_PERCENTILE'] * 100:.0f}\\% of strong knockouts", None),
    ("Disc: pilot 6 with and without normalisation",
     f"a correlation of ${p6['zero_shot']['pearson_r']:+.3f}$, or of ${pcs['pilot6_pearson']:+.3f}$ before", None),
    ("Disc: GO neighbours",
     f"combining the gene with the {_WORDS[gon['k']]} genes whose annotations overlap its own most", None),
    ("Disc: only perturbed neighbour",
     f"only one, {gon['perturbed_in_screen'][0]}, was perturbed in the essential-gene screen at all", None),
    ("Disc: replicates with the neighbour in training",
     f"{gon['perturbed_in_screen'][0]} was in training in {_NUM[len(_seeds_neighbour)]} of the five", None),
    ("Disc: similarity to the reference", f"which the prediction tracks at $r = {_t1['r_gears_mbtrain']:.2f}$", None),
    ("Disc: SP1 rank", f"SP1 ranked {_ord(_t2['rank_raw'])} of the {sp['n_strong']:,}, near the middle", None),
    ("Concl: unnormalised comparator", f"a correlation of ${pcs['pilot6_pearson']:+.3f}$ looked like success", None),
    ("Methods: GO neighbours",
     f"receives edges from the {_WORDS[gon['k']]} genes whose annotations overlap its own most", None),
    # Drug section, legends of Figures 2 and 3, and Table 5
    ("Drug: knockout against drug",
     f"shared {pln['ko_vs_drug_k100']['overlap']} with the 100 most downregulated by Plicamycin, "
     f"{pln['ko_vs_drug_k100']['fold']:.1f} times the {pln['ko_vs_drug_k100']['expected']:.1f} expected by chance "
     f"($p = {pln['ko_vs_drug_k100']['p']:.4f}$)", None),
    ("Drug: matched null",
     f"{pln['matched']['KO vs drug']['fold']:.1f} times an expectation matched for baseline expression "
     f"($p = {pln['matched']['KO vs drug']['p']:.3f}$)", None),
    ("Drug: k = 200", f"({pln['ko_vs_drug_k200']['overlap']} shared, $p = {_sci0(pln['ko_vs_drug_k200']['p'])}$)", None),
    ("Drug: unfiltered",
     f"and without it ({pln['ko_vs_drug_k200_unfiltered']['overlap']} shared, "
     f"$p = {pln['ko_vs_drug_k200_unfiltered']['p']:.3f}$)", None),
    ("Drug: GEARS",
     f"shared {_NUM[pln['gears_vs_drug_k100']['overlap']]} with the drug and {pln['gears_vs_ko_k100']['overlap']} "
     f"with the knockout", None),
    ("Drug: GEARS against knockout, matched null",
     f"matched for baseline expression ($p = {pln['matched']['GEARS vs KO']['p']:.2f}$", None),
    ("Drug: common universe", f"Over the {pln['universe']:,} genes present in all three signatures", None),
    ("Fig 3 legend: strong knockouts", f"each of the {sp['n_strong']:,} strong knockouts", None),
    ("Fig 3 legend: SP1 rank", f"It ranks {_ord(_t2['rank_raw'])}.", None),
    ("Fig 3 legend: universe", f"within the {pln['universe']:,} genes present in all three", None),
    ("Fig 3 legend: knockout against drug",
     f"share {pln['ko_vs_drug_k100']['overlap']}, {pln['ko_vs_drug_k100']['fold']:.1f} times the chance expectation "
     f"and {pln['matched']['KO vs drug']['fold']:.1f} times an expectation matched for baseline expression",
     None),
    ("Fig 3 legend: GEARS",
     f"{pln['gears_vs_ko_k100']['overlap']} with the knockout, "
     f"{pln['matched']['GEARS vs KO']['fold']:.1f} times the matched expectation", None),
    ("Canonical: trivial reference",
     f"at {_mbc('TRRUST_v2')['fold']:.2f} and {_mbc('ENCODE_ChEA')['fold']:.2f}-fold, and close to it in "
     f"CollecTRI, at {_mbc('CollecTRI')['fold']:.2f}", None),
    ("Canonical: TRANSFAC, trivial reference",
     f"nor the mean training response ({_mbc('TRANSFAC_JASPAR')['fold']:.2f}-fold, "
     f"$p = {_mbc('TRANSFAC_JASPAR')['p']:.3f}$)", None),
    *[(f"table5 row {src}", _t5_row(src), None) for src in _T5_NAMES],
]

missing = []
for label, needle, _ in expected:
    if needle not in flat:
        missing.append((label, needle))
    print(f"  [{'OK ' if needle in flat else 'FAIL'}] {label}: searches for \"{needle}\"")

# The versioned figures are checked against the data, not only the text: an
# outdated figure cannot be told apart from a current one unless its text is read.
figure_mismatches = []
_S1 = ROOT / "paper" / "figures" / "FigureS1.pdf"
if _S1.exists() and pw:
    try:
        import fitz  # PyMuPDF
        _t = " ".join(" ".join(p.get_text() for p in fitz.open(str(_S1))).split())
        for _test in pw["correlation_tests"]:
            _n = f"{_test['n']:,}"
            _alt = str(_test["n"])
            if f"n = {_n}" not in _t and f"n = {_alt}" not in _t:
                figure_mismatches.append(
                    f"FigureS1 does not show n = {_n} for {_test['pilot']} {_test['predictor']}"
                )
    except ImportError:
        print("\n  [WARNING] without PyMuPDF the figures are not checked")

# Figures 1 to 3 also print values, and the manuscript states that they are
# checked.
_FIG_NEEDLES = {
    "Figure1.pdf": [f"{gtr['n_train_perturbations']:,} measured perturbations"],
    "Figure2.pdf": [
        f"r = {p6['zero_shot']['pearson_r']:+.3f}", f"n = {p6['zero_shot']['n']:,}",
        f"top-100 down: {h2h[100]['gears']['overlap']}",
        f"r = {p5['with_SP1']['pearson_r']:+.3f}", f"n = {p5['with_SP1']['n']:,}",
        f"top-100 down: {h2h[100]['scenicplus']['overlap']}",
        f"= {p6['zero_shot']['spearman_rho']:+.3f}", f"= {p5['with_SP1']['spearman_rho']:+.3f}",
        "mean training response",
    ],
    # Trivial reference per run, specificity, and drug against knockout over the
    # common universe.
    "Figure3.pdf": [
        "criterion (" + re.search(r"r>([0-9.]+)", ms["verdict_criterion"]).group(1).ljust(4, "0")[:4] + ")",
        "mean training response",
        f"SP1, {_ord(_t2['rank_raw'])} of {sp['n_strong']:,}",
        f"Common universe ({s['plicamycin_common_universe']['norm']['universe']:,} genes)",
    ],
}
try:
    import fitz  # PyMuPDF
    for _fname, _needles in _FIG_NEEDLES.items():
        _fp = ROOT / "paper" / "figures" / _fname
        if not _fp.exists():
            figure_mismatches.append(f"{_fname} does not exist")
            continue
        _t = " ".join(" ".join(pg.get_text() for pg in fitz.open(str(_fp))).split())
        for _nd in _needles:
            if _nd not in _t:
                figure_mismatches.append(f"{_fname} does not show \"{_nd}\"")
except ImportError:
    pass

if figure_mismatches:
    print("\n  FIGURES OUT OF DATE WITH RESPECT TO THE DATA:")
    for _m in figure_mismatches:
        print(f"    [FAIL] {_m}")
    print("    Regenerate with: python scripts/make_figures.py")


# The direction of each result is checked too, not only the digits.
claims = [
    (
        "the most favourable case is not the worst row of Table 2: HepG2/C3A in pilot 3 has a lower "
        "Pearson r without SP1 than pilot 5",
        next(l for l in p3["lines"] if l["line"] == "HEPG2C3A")["pearson_r_noSP1"] < p5["without_SP1"]["pearson_r"],
    ),
    (
        "the text describes SP1 as among the largest measured values in pilot 5",
        "among the largest measured" in flat,
    ),
    (
        "the pilot 4 comparator is a Scanpy fold-change, with a minimum below -20",
        _t4["min_log2fc"] < -20,
    ),
    (
        "Methods describes the SCENIC+ run as an adaptation, and Limitations states it",
        "adaptation and not the full pipeline" in flat
        and "could behave differently, and this study does not test it" in flat,
    ),
    (
        "the 30% threshold cannot be reached with the cap of 200 in three collections, and two are above "
        "chance, as the text says",
        sum(v < 30 for v in p2["max_recall_pct_at_cap"].values()) == 3
        and sum(p2["p"][f] < 0.05 and p2["fold"][f] > 1 for f in p2["p"]) == 2
        and "could not have reached it in three of the four collections" in flat,
    ),
    (
        "the SP1 knockdown is below the typical 90-99% that the text cites",
        _kd["knockdown_pct"] < 90,
    ),
    (
        "in pilot 5 without SP1 the Pearson p is smaller than the Spearman p",
        p5["without_SP1"]["pearson_p"] < p5["without_SP1"]["spearman_p"],
    ),
    (
        "no observational negative turns positive after detrending, as Methods says",
        _det["negatives_positive_after_detrending"] == []
        and "no observational negative turned positive" in flat,
    ),
    (
        "the text calls the main GEARS run the primary run",
        "primary run" in flat,
    ),
    (
        "the text describes the FDR family by what it contains and names what stays outside it",
        "Outside it stay" in flat,
    ),
    (
        "GEARS beats SCENIC+ at every top-K",
        all(h["gears"]["fold"] > h["scenicplus"]["fold"] for h in s["head_to_head_topk_down"]),
    ),
    (
        "exactly one canonical source favours SCENIC+",
        len(s["head_to_head_canonical_summary"]["sources_favouring_scenicplus"]) == 1,
    ),
    (
        "that source is TRANSFAC_JASPAR and the text names it",
        s["head_to_head_canonical_summary"]["sources_favouring_scenicplus"] == ["TRANSFAC_JASPAR"]
        and "TRANSFAC/JASPAR" in flat,
    ),
    (
        "the reported run falls within the multi-seed range",
        ms["reported_run_within_range"],
    ),
    (
        "replicates agree more with each other than with the measurement, and the text says so",
        ms["pairwise_pearson_mean"] > ms["pearson_mean"]
        and "Replicates agree with each other more than with the measurement" in flat,
    ),
    (
        "HepG2/C3A is the only cross-tissue test that is nominally significant with both pseudocounts, "
        "and its correlation is negative",
        ps["cross_tissue_legacy_nominally_significant"] == ["HEPG2C3A"]
        and ps["cross_tissue_canonical_nominally_significant"] == ["HEPG2C3A"]
        and next(l for l in p3["lines"] if l["line"] == "HEPG2C3A")["pearson_r_noSP1"] < 0,
    ),
    (
        "Plicamycin: no line in the top decile, and two lines with a negative correlation",
        pl["n_lines_top_decile"] == 0 and pl["n_lines_negative"] == 2,
    ),
    (
        "criterion 3 of pilot 1 is the same in Results, Methods and Additional file 1",
        "same direction under Plicamycin" in flat
        and "directionally consistent way under Plicamycin" in flat,
    ),
    (
        "pilot 6: removing SP1 changes neither the GEARS r and rho nor the reference r at three decimals, "
        "and the footnote says so",
        f"{p6['zero_shot']['pearson_r']:.3f}" == f"{p6['zero_shot_no_SP1']['pearson_r']:.3f}"
        and f"{p6['zero_shot']['spearman_rho']:.3f}" == f"{p6['zero_shot_no_SP1']['spearman_rho']:.3f}"
        and f"{p6['mbtrain']['pearson_r']:.3f}" == f"{_t1['r_mbtrain']:.3f}"
        and "because here it changes nothing" in flat,
    ),
    (
        "Table 2 has the three lines of pilot 4, like the power analysis, the heterogeneity analysis and "
        "Additional file 2",
        len(p4["lines"]) == 3
        and "4 & A549 & Nadig HepG2" in flat and "4 & PANC-1 & Nadig HepG2" in flat
        and "cross-tissue controls against this second experiment" in flat,
    ),
    (
        "the Figure 2 legend states that the insets include SP1",
        "statistics in both insets include SP1" in flat,
    ),
    (
        "the minimum-overlap table only says that GEARS clears the threshold by a wide margin if it does so at every K",
        all(t["observed_gears"] >= t["min_overlap_gears"] for t in pw["overlap_tests"])
        or "a wide margin" not in flat,
    ),
    (
        "GEARS exceeds the minimum overlap at K = 100, 200 and 500 and not at K = 50, as the legend says",
        sorted(t["k"] for t in pw["overlap_tests"] if t["observed_gears"] >= t["min_overlap_gears"]) == [100, 200, 500]
        and "exceeds the threshold at $K = 100$, 200 and 500, but not at $K = 50$" in flat,
    ),
    (
        "GEARS recovers more genes than SCENIC+ at all four K, as the text says",
        all(h["gears"]["overlap"] > h["scenicplus"]["overlap"] for h in h2h.values())
        and "recovered more genes than SCENIC+" in flat,
    ),
    (
        "GEARS is significant only from K = 100 onwards, as the text says",
        h2h[50]["gears"]["p"] >= 0.05
        and all(h2h[k]["gears"]["p"] < 0.05 for k in (100, 200, 500))
        and "only from $K = 100$ onwards" in flat,
    ),
    (
        "SCENIC+ falls below chance at K = 100, 200 and 500 and is never significant, as the text says",
        all(h2h[k]["scenicplus"]["fold"] < 1 for k in (100, 200, 500))
        and all(h["scenicplus"]["p"] >= 0.05 for h in h2h.values())
        and "fell below the chance expectation at $K = 100$, 200 and 500" in flat,
    ),
    (
        "the mean training response beats GEARS at three of the four K, as the text says",
        sum(h["mbtrain"]["fold"] > h["gears"]["fold"] for h in h2h.values()) == 3
        and "exceeds GEARS at three of the four thresholds" in flat,
    ),
    (
        "the n_estimators sweep keeps the anti-correlation, and the text states the reduced number of estimators",
        _gs["conclusion_holds_in_all_runs"] and "one twenty-fifth of the library default" in flat,
    ),
    # With the normalised comparator the Pearson r of the sweep is monotonic, while
    # the Spearman rho with 1,000 estimators lies above the 200-estimator value.
    # That the 200-estimator run is the most favourable holds for the primary
    # statistic. That more estimators strengthen the anti-correlation can only be
    # said if it holds for both statistics.
    (
        "in Pearson every run of the sweep is more negative than the 200-estimator run, and the text calls "
        "the latter the most favourable",
        all(r["pearson_noSP1"] < p5["without_SP1"]["pearson_r"] for r in _gs["runs"].values())
        and "5000" in _gs["runs"]
        and "most favourable of the three" in flat,
    ),
    (
        "the text only says that more estimators make the anti-correlation stronger if that also holds in Spearman",
        all(r["spearman_noSP1"] < p5["without_SP1"]["spearman_rho"] for r in _gs["runs"].values())
        or "make the anti-correlation stronger" not in flat,
    ),
    (
        "no sentence of the printed text starts in lower case: " + str(_lowercase_sentences(flat)[:3]),
        not _lowercase_sentences(flat),
    ),
    (
        "docs/DATA.md carries the same identifiers as the Data section, and the hash file of the snapshot exists",
        all(k in _data_md for k in (_ds["replogle_2022"]["figshare_doi"], _ds["nadig_2024"]["geo_accession"],
                                    _ds["tahoe_100m"]["huggingface_dataset"],
                                    str(_ds["gears_training_set"]["dataverse_datafile"]),
                                    _ds["tahoe_100m"]["shard0_sha256"]))
        and (ROOT / _ds["canonical_collections"]["sha256_file"]).exists(),
    ),
    (
        "env/requirements-paper.txt pins %d packages and Availability of data and materials gives the "
        "same number" % _n_paper_pkgs,
        _word + " standard scientific packages" in flat,
    ),
    (
        "the multi-seed criterion is met with the unnormalised comparator and not with the normalised one, "
        "and the text says both",
        not ms["verdict_robust"]
        and pcs["multiseed_range"][0] > _crit
        and "On the unnormalised measurement all five met it" in flat
        and "the criterion was not met" in flat,
    ),
    (
        "pilots 3 and 4 are homogeneous across lines",
        not hm["heterogeneity"]["pilot3_cross_tissue"]["heterogeneous"]
        and not hm["heterogeneity"]["pilot4_nadig"]["heterogeneous"],
    ),
    (
        "the positive claims that do not survive the global FDR are the two named in Additional file 3",
        sorted(t["label"] for t in mt["tests"] if t["is_primary"] and t["direction"] == "positive"
               and t["q_value"] >= 0.05) == ["gears TRANSFAC_JASPAR", "gears top-50 down"]
        and "the enrichment of GEARS against TRANSFAC/JASPAR and its overlap at $K = 50$" in flat,
    ),
    (
        "the three statistics of the two pilot 6 tests are in the global family and none is significant",
        len([t for t in mt["tests"] if t["family"] in ("trivial_reference", "specificity")]) == 3
        and all(t["q_value"] >= 0.05 for t in mt["tests"] if t["family"] in ("trivial_reference", "specificity")),
    ),
    (
        "the decisive result of pilot 5 survives the FDR",
        _by["SCENIC+ K562 vs K562 KO, SP1 excluded"]["significant_after_fdr"],
    ),
    (
        "every negative test has power > 0.95 against the reference effect, the GEARS r with the normalised comparator",
        pw["summary"]["min_power_for_reference_effect"] > 0.95
        and abs(pw["parameters"]["reference_effect"] - p6["zero_shot"]["pearson_r"]) < 1e-9,
    ),
    (
        "pilots 5 and 6 share an identical ground truth",
        s["ground_truth_check"]["identical"],
    ),
    (
        "pilot 5 without SP1 is a significant anti-correlation",
        p5["without_SP1"]["pearson_r"] < 0 and p5["without_SP1"]["pearson_p"] < 0.05,
    ),
    (
        "neither test of pilot 6 is passed, by the primary run or by any replicate",
        not ver["t1_passes"] and not ver["t2_passes"]
        and tr["n_seeds_passing"] == 0 and sp["n_seeds_passing"] == 0,
    ),
    (
        "GEARS falls below the mean training response in the primary run, in r and in the top-100",
        _t1["delta_r"] < 0 and _t1["top100_gears"] < _t1["top100_mbtrain"],
    ),
    (
        "no run places SP1 in the top 5%, raw or centred, and the text says so",
        all(r["pct_raw"] > _SPEC_PCT and r["pct_centred"] > _SPEC_PCT for r in sp["runs"].values())
        and "No replicate placed SP1 within the top 5\\%" in flat,
    ),
    (
        "SP1 sits around the median of the strong perturbations, as the text says",
        0.45 <= _t2["pct_raw"] <= 0.55 and "sat at the median" in flat,
    ),
    (
        "drug against knockout over the common universe meets the rule of script 12 with both comparators",
        s["plicamycin_common_universe"]["norm"]["rule_met"] and s["plicamycin_common_universe"]["pub"]["rule_met"],
    ),
    # Methods and Limitations
    (
        "without normalisation, baseline expression predicts the knockout better than GEARS, and Methods says so",
        cmp_["baseline_expression_r"]["pub"] > pcs["pilot6_pearson"]
        and "more than the perturbation-trained model" in flat,
    ),
    (
        "with the 0.01-pseudocount comparator only A549 changes sign, as the text says",
        ps["lines_changing_sign"] == ["A549"]
        and "Only A549 in pilot 3 changed sign" in flat,
    ),
    (
        "the pilot 5 anti-correlation is significant with the three comparators and the regulon stays below "
        "chance, as the text says",
        p5["without_SP1"]["pearson_p"] < 0.05 and ps["pilot5_legacy_p"] < 0.05 and pcs["pilot5_p_noSP1"] < 0.05
        and max(ps["regulon_fold_canonical"], ps["regulon_fold_legacy"], pcs["pilot5_regulon_fold"]) < 1
        and "still significant" in flat,
    ),
    (
        "without normalisation, GEARS and the reference both rise and stay close to each other, as Limitations says",
        pcs["pilot6_pearson"] > p6["zero_shot"]["pearson_r"] and pcs["mbtrain_pearson"] > _t1["r_mbtrain"]
        and abs(pcs["pilot6_pearson"] - pcs["mbtrain_pearson"]) < 0.05
        and "both looked stronger and stayed close to each other" in flat,
    ),
    (
        "the two positive claims lost to the FDR are not significant before correction either, as the text says",
        all(t["p"] >= 0.05 for t in mt["tests"] if t["label"] in ("gears TRANSFAC_JASPAR", "gears top-50 down"))
        and "survives the correction except two" in flat,
    ),
    (
        "the mean of the whole screen beats GEARS, and SP1 stays outside the top 5% among all perturbations",
        tr["mbgwps_r"]["all"] > p6["zero_shot"]["pearson_r"]
        and spr["norm_all"]["rank_raw"] / spr["norm_all"]["n"] > _SPEC_PCT,
    ),
    (
        "without sampling noise GEARS stays below its reference, and the six-run average does not beat its "
        "reference in the top-100",
        nf["r"] < nf["r_mbtrain"] and nf["top100"] <= nf["top100_mbtrain"]
        and ens["top100"] < ens["top100_mbtrain"]
        and "not enough to overtake the reference" in flat,
    ),
    # Discussion, Implications and Conclusions
    (
        "no GO neighbour of SP1 is in the training set of the primary run, the only one perturbed in the "
        "screen is in its test set, the replicates trained on it pass neither test and the six closest "
        "knockouts have no edge to SP1",
        gon["n_trained"]["published"] == 0 and len(gon["perturbed_in_screen"]) == 1
        and gon["splits"]["published"]["test"] == gon["perturbed_in_screen"]
        and not any(tr["runs"][r]["passes"] or sp["runs"][r]["passes"] for r in gon["runs_with_trained_neighbour"])
        and not gon["closest_knockouts_with_edge_to_sp1"]
        and "held out for testing, so none of the genes" in flat
        and "share an edge with SP1 in that graph" in flat,
    ),
    # Drug section and Table 5
    (
        "the drug section calls the drug a partial proxy, and the rule is met with the normalised knockout",
        "partial proxy" in flat and pln["rule_met"],
    ),
    (
        "the genes named in the drug section are those shared with the knockout and those the drug lowers most",
        {"ACTB", "ACTG1", "GAPDH", "HSPB1", "TGFB1"} <= set(pln["shared_genes_k100"])
        and {"FOSB", "GBP1", "IFI27", "IFIT2", "RHOB", "RSAD2"} <= set(pln["drug_top30_genome"])
        and "among them ACTB, ACTG1, GAPDH, HSPB1 and TGFB1" in flat
        and "including FOSB, GBP1, IFI27, IFIT2, RHOB and RSAD2" in flat,
    ),
    (
        "GEARS against the knockout over the common universe does not beat the expression-matched null, "
        "as the text says",
        pln["matched"]["GEARS vs KO"]["p"] >= 0.05
        and "not significantly more than an expectation matched" in flat,
    ),
    (
        "the mean training response beats GEARS on canonical targets in TRRUST, ENCODE and TRANSFAC, not in "
        "CollecTRI, and in TRANSFAC it is not significant and stays below SCENIC+",
        sorted(c for c in canon if _mbc(c)["fold"] > canon[c]["gears"]["fold"])
        == ["ENCODE_ChEA", "TRANSFAC_JASPAR", "TRRUST_v2"]
        and _mbc("TRANSFAC_JASPAR")["p"] >= 0.05
        and _mbc("TRANSFAC_JASPAR")["fold"] < canon["TRANSFAC_JASPAR"]["scenicplus"]["fold"]
        and "exceeds GEARS in three of the four collections" in flat,
    ),
    (
        f"the abstract fits within 250 words, labels included ({_n_abstract})",
        _n_abstract <= 250,
    ),
]
bad_claims = [c for c, ok in claims if not ok]
for c, ok in claims:
    print(f"  [{'OK ' if ok else 'FAIL'}] {c}")

n_total = len(expected) + len(claims)
n_bad = len(missing) + len(bad_claims)
print(f"\nValues and claims verified: {n_total - n_bad}/{n_total}")
if not figure_mismatches:
    print("Versioned figures consistent with the data: OK")

if missing or bad_claims or figure_mismatches:
    msg = []
    if missing:
        msg += [f"value missing from the text or different: {lab} -> {ned}" for lab, ned in missing]
    msg += bad_claims
    msg += figure_mismatches
    sys.exit("MANUSCRIPT AND DATA DO NOT MATCH:\n  - " + "\n  - ".join(msg))
