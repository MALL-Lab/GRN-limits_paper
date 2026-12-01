#!/usr/bin/env python
"""
Generate paper/latex/02_Article_Supplementary.tex.

Four additional files, all referred to in the main text:
  1. Success criteria of pilot 1, with their thresholds as stated.
  2. Sensitivity of the negative tests, read from power_analysis.json. It is
     NOT observed power: the smallest detectable effect depends only on n, and
     the power is computed against a reference effect taken from pilot 6, not
     against the effect each test returned.
  3. Global multiple comparison control, from multiplicity_and_ci.json, under
     the two family policies.
  4. Direction of the predicted signature. The table of canonical targets in
     the main text does not filter by direction, because the curated
     collections list targets without a sign. This control repeats the
     comparison with the signature restricted to downregulated genes and checks
     that the ordering between methods does not change. It is read from the
     primary TSVs, not from paper_statistics.json, which keeps only the variant
     used in the main text.

The tables are built from the JSON files, never by hand, for the same reason
as the figures: when a number changes, it changes here on its own.

Usage:
    python scripts/power_analysis.py && python scripts/make_supplementary.py
"""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
POWER = ROOT / "paper" / "results" / "power_analysis.json"
MULT = ROOT / "paper" / "results" / "multiplicity_and_ci.json"
OUT = ROOT / "paper" / "latex" / "02_Article_Supplementary.tex"

if not POWER.exists():
    raise SystemExit("power_analysis.json is missing. Run scripts/power_analysis.py first")
P = json.loads(POWER.read_text(encoding="utf-8"))
if not MULT.exists():
    raise SystemExit("multiplicity_and_ci.json is missing. Run scripts/multiplicity_and_ci.py first")
M = json.loads(MULT.read_text(encoding="utf-8"))
# paper_statistics.json, for the n_estimators sweep table of Additional file 2.
STATS = ROOT / "paper" / "results" / "paper_statistics.json"
if not STATS.exists():
    raise SystemExit("paper_statistics.json is missing. Run scripts/paper_statistics.py first")
S = json.loads(STATS.read_text(encoding="utf-8"))
HET = ROOT / "paper" / "results" / "heterogeneity_and_mapping.json"
H = json.loads(HET.read_text(encoding="utf-8"))

# Additional file 4: sensitivity to the direction of the signature. Read from
# the primary TSVs rather than paper_statistics.json, because
# paper_statistics.py keeps only the variant in the main text (top 200 by
# |delta|) and drops the directed ones, which are exactly what this control
# needs.
GEARS_CANON = ROOT / "results" / "gears_pilot" / "overlap_gears_vs_canonical.tsv"
SCPLUS_CANON = ROOT / "results" / "scenicplus_k562_gwps" / "overlap_test_official_K562.tsv"
for _f in (GEARS_CANON, SCPLUS_CANON):
    if not _f.exists():
        raise SystemExit(f"{_f.relative_to(ROOT)} is missing and is needed for Additional file 4")


def _read_tsv(path):
    rows = []
    with path.open(encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def _lbl(x):
    """LaTeX-safe labels: underscores break compilation."""
    return (x.replace("_vs_", " vs ")
             .replace("TRANSFAC_JASPAR", "TRANSFAC/JASPAR")
             .replace("TRRUST_v2", "TRRUST v2")
             .replace("ENCODE_ChEA", "ENCODE-ChEA")
             .replace("scenicplus", "SCENIC+")
             .replace("gears", "GEARS")
             # Cell line names as in the main text and in Table S1.
             .replace("HEPG2C3A", "HepG2/C3A")
             .replace("PANC1", "PANC-1")
             .replace("_", " "))[:44]


def _fmt_ci(t):
    lo, hi = t["ci95"]
    if lo is None:
        return "--"
    if t["family"] in ("correlation", "trivial_reference"):
        return f"${lo:+.3f}$ to ${hi:+.3f}$"
    if hi != hi:      # nan
        return f"{lo:.2f} to $\\infty$"
    return f"{lo:.2f} to {hi:.2f}"

def _q(t):
    """Sensitivity tests get no q: they are not in the family."""
    return f"{t['q_value']:.2g}" if t["is_primary"] else "--"

rows_mult = "\n".join(
    f"{t['pilot']} & {_lbl(t['label'])} & {t['estimate']:.3f} & {_fmt_ci(t)} "
    f"& {t['p']:.2g} & {_q(t)} & {t['q_wide_family']:.2g} \\\\"
    for t in sorted(M["tests"], key=lambda x: x["q_wide_family"])
)

def _pw(x):
    """Power against the reference effect, to three decimals, or >0.999 when
    above that."""
    return "$>0.999$" if x > 0.999 else f"{x:.3f}"


rows_corr = "\n".join(
    f"{t['pilot'].replace('pilot ', '')} & {t['predictor'].replace('HEPG2C3A', 'HepG2/C3A').replace('PANC1', 'PANC-1')} "
    f"& {t['n']:,} & ${t['observed_r']:+.3f}$ & {t['detectable_r_at_80_power']:.3f} "
    f"& {_pw(t['power_for_reference_effect'])} \\\\"
    for t in P["correlation_tests"]
)



def _obs(observado, minimo):
    """Bold only when the observed overlap reaches the minimum, which GEARS does
    not at K = 50."""
    return f"\\textbf{{{observado}}}" if observado >= minimo else f"{observado}"


rows_ovl = "\n".join(
    f"{t['k']} & {t['min_overlap_scenicplus']} & {_obs(t['observed_scenicplus'], t['min_overlap_scenicplus'])} "
    f"& {t['min_overlap_gears']} & {_obs(t['observed_gears'], t['min_overlap_gears'])} \\\\"
    for t in P["overlap_tests"]
)
# The reference effect comes from power_analysis.json, which takes it from
# pilot 6, so it is never written by hand.
_ref_r = P["parameters"]["reference_effect"]
_uni_sc = P["overlap_tests"][0]["universe_scenicplus"]
_uni_ge = P["overlap_tests"][0]["universe_gears"]
_min_pow = P["summary"]["min_power_for_reference_effect"]
_mb_r = S["pilot6_trivial_reference"]["runs"]["published"]["r_mbtrain"]
_k_exceed = [t["k"] for t in P["overlap_tests"] if t["observed_gears"] >= t["min_overlap_gears"]]
_k_short = [t["k"] for t in P["overlap_tests"] if t["observed_gears"] < t["min_overlap_gears"]]
_h3 = H["heterogeneity"]["pilot3_cross_tissue"]
_h4 = H["heterogeneity"]["pilot4_nadig"]
if _h3["heterogeneous"] or _h4["heterogeneous"] or _h4["I2_percent"] > 0:
    raise SystemExit("The legend of Figure S1 describes the heterogeneity of pilots 3 and 4, and it has changed")

# --- Additional file 4: the directed signature against the undirected one ----
# K=100 rather than 200 because it is the largest K for which the directed
# variant exists. Comparing top100 with down100 isolates the effect of direction
# at constant K.
_SRC_LBL = {"TRRUST_v2": "TRRUST v2", "CollecTRI": "CollecTRI",
            "ENCODE_ChEA": "ENCODE-ChEA", "TRANSFAC_JASPAR": "TRANSFAC/JASPAR"}
_g = {r["comparison"]: r for r in _read_tsv(GEARS_CANON)}
_s = {r["source"]: r for r in _read_tsv(SCPLUS_CANON)}

rows_dir, _winner_pub, _winner_dir = [], [], []
for _src, _lab in _SRC_LBL.items():
    sc = float(_s[_src]["fold_vs_random"])
    pub = float(_g[f"{_src}__gears_top200"]["fold_vs_random"])
    t100 = _g[f"{_src}__gears_top100"]
    d100 = _g[f"{_src}__gears_down100"]
    rows_dir.append(
        f"{_lab} & {sc:.2f} & {pub:.2f} & {float(t100['fold_vs_random']):.2f} & "
        f"{float(d100['fold_vs_random']):.2f} & {float(d100['hypergeom_p']):.3g} \\\\"
    )
    _winner_pub.append("GEARS" if pub > sc else "SCENIC+")
    _winner_dir.append("GEARS" if float(d100["fold_vs_random"]) > sc else "SCENIC+")
rows_dir = "\n".join(rows_dir)

# The text says that direction changes which genes enter but not the ordering
# between methods. If that stops being true, this aborts.
assert _winner_pub == _winner_dir, (
    f"The ordering changes with the directed signature: top-200 {_winner_pub}, "
    f"directed {_winner_dir}. Additional file 4 and the sentence in Methods that "
    f"says the ordering holds must be rewritten."
)
_n_gears_pub = _winner_pub.count("GEARS")

# The text below makes claims about the FDR that cannot be left written by
# hand: how many positive claims survive, which single test changes status
# between its raw p and its q, which positive claims are lost, and that no
# conclusion depends on which of the two multiplicity policies is applied. If
# adding a test makes any of them false, this aborts instead of publishing a
# false sentence. The last one carries the argument that the choice of family is
# not a choice of result.
# The counts come from the JSON. Only the number words are written by hand,
# hence the dictionary.
_WORD = {1: "One", 2: "Two", 3: "Three", 4: "Four", 5: "Five", 6: "Six",
         7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven",
         12: "twelve", 13: "thirteen", 14: "fourteen", 15: "fifteen",
         16: "sixteen", 17: "seventeen", 18: "eighteen", 19: "nineteen",
         20: "twenty"}
_n_surv = M["n_positive_surviving_fdr"]
_n_pos = M["n_positive_claims"]
if _n_surv not in _WORD or _n_pos not in _WORD:
    raise SystemExit(
        f"{_n_surv} of {_n_pos} positive claims survive and the dictionary of "
        f"number words does not reach that far. Extend it or write the sentence with digits."
    )
_surv_phrase = f"{_WORD[_n_surv].capitalize()} of the {_WORD[_n_pos]}"
# How many of the seven observational correlations have an interval that
# includes zero. The legend of Figure S1 states the count, so it is counted
# here rather than assumed.
_obs = [t for t in M["tests"] if t["statistic"] == "pearson_noSP1"]
_cross = [t for t in _obs if t["ci95"][0] <= 0 <= t["ci95"][1]]
_below = [t for t in _obs if t["ci95"][1] < 0]
_NUM = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven"}
if len(_cross) == len(_obs):
    _zero_phrase = f"The {_NUM[len(_obs)]} observational intervals sit on or across zero."
else:
    def _name(t):
        if t["pilot"] == "pilot 5":
            return "that of pilot 5"
        line = t["label"].split(" vs ")[0].replace("SCENIC+ ", "")
        line = line.replace("HEPG2C3A", "HepG2/C3A").replace("PANC1", "PANC-1")
        return f"that of {line} in {t['pilot']}"
    _zero_phrase = (f"{_NUM[len(_cross)].capitalize()} of the {_NUM[len(_obs)]} observational "
                    "intervals cross zero, and "
                    + " and ".join(_name(t) for t in _below)
                    + (" lies" if len(_below) == 1 else " lie") + " entirely below it.")


def _sci(p):
    """p in LaTeX notation, such as 7.8 \\times 10^{-10}."""
    m, e = f"{p:.1e}".split("e")
    return f"{m} \\times 10^{{{int(e)}}}"


_q_spear5_wide = next(t["q_wide_family"] for t in M["tests"]
                      if t["pilot"] == "pilot 5" and t["statistic"] == "spearman_noSP1")
# The text states that the pilot 5 rank statistic survives in the wide family.
if _q_spear5_wide >= 0.05:
    raise SystemExit(f"The pilot 5 rank statistic does not survive in the wide family: q={_q_spear5_wide:.4f}")

_q_pilot5 = next(t["q_value"] for t in M["tests"]
                 if t["pilot"] == "pilot 5" and t["statistic"].startswith("pearson"))
_q_transfac = next(t["q_value"] for t in M["tests"]
                   if t["pilot"] == "canonical" and t["label"] == "scenicplus TRANSFAC_JASPAR")
# The text states that this one survives and so does pilot 5. If either stopped
# doing so, the whole section would change meaning and changing the number would
# not be enough.
for _name, _q in (("pilot 5 Pearson", _q_pilot5), ("SCENIC+ TRANSFAC/JASPAR", _q_transfac)):
    if _q >= 0.05:
        raise SystemExit(
            f"The text states that {_name} survives the correction, but q={_q:.4f}. "
            f"The section must be rewritten, not only the number updated."
        )
_flip = [t for t in M["tests"]
         if t["is_primary"] and (t["p"] < 0.05) != (t["q_value"] < 0.05)]
# One test changes status between p and q, and the text names it: the PANC-1
# regulon against the genes downregulated in K562.
FLIP_NAMED = ["SP1 regulon PANC1 vs K562 downregulated"]
if [t["label"] for t in _flip] != FLIP_NAMED:
    raise SystemExit(
        "The text names the single test that changes status between p and q, and now they are: "
        + ", ".join(f"{t['pilot']} {t['label']} (p={t['p']:.3g}, q={t['q_value']:.3g})"
                    for t in _flip)
    )
_panc = _flip[0]
_q_hepg2 = next(t["q_value"] for t in M["tests"]
                if t["pilot"] == "pilot 3" and t["label"] == "SCENIC+ HEPG2C3A vs K562 KO")
_pos_lost = sorted(t["label"] for t in M["tests"]
                   if t["is_primary"] and t["direction"] == "positive" and t["q_value"] >= 0.05)
if _pos_lost != ["gears TRANSFAC_JASPAR", "gears top-50 down"]:
    raise SystemExit(f"The text names two lost positive claims and they are {_pos_lost}")
_pilot6_tests = [t for t in M["tests"] if t["family"] in ("trivial_reference", "specificity")]
if len(_pilot6_tests) != 3 or any(t["q_value"] < 0.05 for t in _pilot6_tests):
    raise SystemExit("The three statistics of the two tests of pilot 6 should be in the family, none significant")
if not M["conclusions_invariant_to_policy"]:
    raise SystemExit(
        "The text states that no conclusion depends on the multiplicity policy, "
        "but multiplicity_and_ci.py says otherwise. That is the argument that "
        "answers the objection of having chosen the family, so the section must "
        "be rewritten, not only the number."
    )

# Sensitivity of pilot 5 to the number of estimators in the simulation. The
# reported row comes from the pilot 5 block and the others from the sweep, all
# from the JSON.
_gs = S["pilot5_sensitivity_n_estimators"]
_pub = S["pilot5_scenicplus_k562_intra"]
_sweep_rows = [{
    "n": _gs["published_n_estimators"], "tag": " (reported)",
    "r": _pub["without_SP1"]["pearson_r"], "rp": _pub["without_SP1"]["pearson_p"],
    "rho": _pub["without_SP1"]["spearman_rho"], "rhop": _pub["without_SP1"]["spearman_p"],
    "fold": _pub["regulon_enrichment"]["fold_vs_random"], "sig": 1.0,
    "secs": _gs["published_training_seconds"],
}] + [{
    "n": r["n_estimators"],
    "tag": " (library default)" if r["n_estimators"] == _gs["library_default_n_estimators"] else "",
    "r": r["pearson_noSP1"], "rp": r["pearson_p_noSP1"],
    "rho": r["spearman_noSP1"], "rhop": r["spearman_p_noSP1"],
    "fold": r["regulon_fold"], "sig": r["signature_r_vs_published"], "secs": r["training_seconds"],
} for _, r in sorted(_gs["runs"].items(), key=lambda kv: int(kv[0]))]


def _p_tab(p):
    """Decimal from 0.001 upwards, scientific notation below, as in the main text."""
    return f"{p:.3f}" if p >= 0.001 else _sci(p)


rows_sweep = "\n".join(
    f"{row['n']:,}{row['tag']} & ${row['r']:+.3f}$ & ${_p_tab(row['rp'])}$ "
    f"& ${row['rho']:+.3f}$ & ${_p_tab(row['rhop'])}$ & {row['fold']:.2f} "
    f"& {row['sig']:.2f} & {row['secs'] / 3600:.1f} \\\\"
    for row in _sweep_rows
)
# What the legend of the table claims is checked before the table is written.
# The Pearson, the primary statistic, must stay at or below the reported run.
# The Spearman need not, so the sentence about it is built from the data. If
# the Pearson stopped doing so, the legend and Methods would change meaning and
# changing the number would not be enough.
if not all(row["r"] <= _sweep_rows[0]["r"] for row in _sweep_rows):
    raise SystemExit("The Pearson of the sweep is no longer monotonic: review the table legend and Methods")
_rho_up = [row for row in _sweep_rows[1:] if row["rho"] > _sweep_rows[0]["rho"]]
if not _rho_up:
    _sweep_phrase = ("More estimators make the anti-correlation stronger, so the reported setting is\n"
                     "the most favourable of the three to observational inference.")
else:
    _sweep_phrase = (
        "In Pearson, the primary statistic, more estimators make the correlation more\n"
        "negative, so the reported setting is the most favourable of the three to\n"
        "observational inference. On the rank statistic the run with "
        + " and ".join(f"{row['n']:,}" for row in _rho_up)
        + " estimators\nis less negative than the reported one, and every run stays below zero.")
    if not all(row["rho"] < 0 for row in _sweep_rows):
        raise SystemExit("A Spearman of the sweep is no longer negative: review the table legend")
assert len({round(row["fold"], 6) for row in _sweep_rows}) == 1, "the regulon fold differs between runs"

doc = r"""%% Additional files. Written by scripts/make_supplementary.py, do not edit by hand.

\onecolumn
\fancyhead{}
\renewcommand{\floatpagefraction}{0.1}
\newpage

\setcounter{table}{0}
\setcounter{figure}{0}
\makeatletter
\renewcommand{\thetable}{S\@arabic\c@table}
\renewcommand{\thefigure}{S\@arabic\c@figure}
\makeatother

\section*{Additional file 1: success criteria of pilot 1}

Pilot 1 was scored against the three criteria below, and a positive verdict
required all three to be met.

\subsection*{Primary success, all three conditions required}

\textbf{1. Relative specificity.} The correlation between the simulated SP1
knockout and the Plicamycin response must rank in the top 10\% against a pool of
drugs with no known SP1 mechanism, with positive Pearson correlation and
permutation $p < 0.01$. The question this asks is whether the SP1 knockout
resembles Plicamycin more than it resembles an arbitrary drug, which does not
depend on the absolute value of $r$ and is therefore robust to global technical
noise.

\textbf{2. Gene-set overlap.} At least 30\% of the 30 most downregulated genes
under Plicamycin, taken from differential expression against DMSO at FDR $<
0.1$, must appear among the 100 most downregulated genes predicted by
CellOracle. Formally tested with the hypergeometric distribution at $p < 0.01$
over the shared gene background.

\textbf{3. Reproducibility of the top targets.} At least 3 of the 5 top
predicted targets must change in a directionally consistent way under
Plicamycin, with $|\log_2 \mathrm{FC}| > 0.1$ and FDR $< 0.1$.

\subsection*{Operational definition of the comparison pool}

Drugs were annotated against DrugBank and the literature. Excluded from the pool
were any with direct SP1 inhibition, including Plicamycin, mithramycin A and its
analogues, any with documented effects on the SP1-MDM2-p53 axis, and any with
reported transcriptional effects mediated by SP1. The resulting pool was
required to contain at least 80 drugs.

\subsection*{Interpretation of the outcomes}

Plicamycin outside the top 20\% of the pool means the method is not valid as
configured. Ranking between the top 10\% and 20\% without meeting the gene-set
overlap criterion is an ambiguous result, and meeting all three criteria is a
success. If neither relative specificity nor gene-set overlap is met, the pilot
is reported as a limitation of the promoter-only base network, which is how it
is reported here.

\section*{Additional file 2: sensitivity of the negative tests}

The central claim of this work rests on negative results. Those that take the
form of a correlation against a measured knockout were assessed for sensitivity,
and they are the seven given here. Pilots 1 and 2 are not among them and do not
appear below: pilot 1 is scored against a drug response by a ranking criterion, and pilot 2 against curated collections by recovery rate, so
neither yields a correlation coefficient that belongs on this scale.

These are not observed powers, which would be circular: both quantities are
computed against a reference taken from another pilot, the correlation that
pilot 6 reaches on the same measurement, chosen because it is the size of
effect a competing approach yields, and they are independent of the effect
each test actually returned. Figure \ref{fig:forest} gives the seven with their
confidence intervals. Table \ref{tab:power} gives, for each, the smallest effect
it could have resolved at 80\% power with $\alpha = 0.05$ two-sided, computed
with the Fisher $z$ transformation, and its power to detect an effect the size of
the one obtained in pilot 6 against the knockout normalised for library size
($r = """ + f"{_ref_r:.3f}" + r"""$). The mean response of the training perturbations reaches
$r = """ + f"{_mb_r:.3f}" + r"""$ on the same comparison, so this reference is a scale for the
negative results and not evidence that perturbation transfer succeeds. Table
\ref{tab:nestimators} reports a different kind of sensitivity: the decisive test
repeated with more estimators in the simulation regressors, which on Pearson
strengthens the anti-correlation (Methods).

\begin{figure}[htbp]
\centering
\includegraphics[width=0.92\linewidth]{FigureS1.pdf}
\caption{\textbf{Every correlation against a measured knockout, with its
confidence interval.} Each row is one comparison between an inferred network and
a measured SP1 knockout, with the point estimate and its 95\% interval. Pilots 1
and 2 are scored on different quantities and are not shown. """ + _zero_phrase + r"""
The perturbation-trained model of pilot 6 and the mean response of its training
perturbations, which carries no information about SP1, are shown below the rule
for reference, and both fall outside that range on the same measurement. Sample
sizes are given on the right. Pilots 3 and 4 each aggregate three cell lines,
and neither shows significant heterogeneity ($I^2 = """ + f"{_h3['I2_percent']:.0f}" + r"""\%$ and
""" + f"{_h4['I2_percent']:.0f}" + r"""\%), so the ranges do not average over lines that disagree.}
\label{fig:forest}
\end{figure}

\clearpage

\begin{table}[htbp]
\centering
\caption{\textbf{Power of the negative correlation tests.} The reference effect
is the correlation that perturbation transfer reaches in pilot 6 against the
knockout normalised for library size. Every one of these tests had a power of at least
""" + f"{_min_pow:.3f}" + r""" to detect an effect of that size. Here $n$ is the number of observations entering the
test, which is one fewer than the overlap reported in Table
\ref{tab:pilots2345} because SP1 is excluded from every correlation.}
\label{tab:power}
\small
\begin{tabular}{llrrrr}
\hline
Pilot & Predictor & $n$ & Observed $r$ & Resolvable $r$ & Power at $r = """ + f"{_ref_r:.3f}" + r"""$ \\
\hline
""" + rows_corr + r"""
\hline
\end{tabular}
\end{table}

The same logic applies to the overlap statistic used in the head-to-head. Table
\ref{tab:minoverlap} gives the smallest overlap that would have reached
significance at each threshold, against the values actually observed.

\begin{table}[htbp]
\centering
\caption{\textbf{Overlap needed for significance.} Observational inference does
not approach the threshold at any $K$. GEARS exceeds the threshold at $K = 100$, 200 and 500, but not at $K = 50$. Each method carries its own threshold because each is evaluated
in its own universe, """ + f"{_uni_sc:,}" + r""" genes for SCENIC+ and """ + f"{_uni_ge:,}" + r""" for the perturbation
model, so a single shared column would hold one of the two to a standard that is
not its own.}
\label{tab:minoverlap}
\small
\begin{tabular}{rrrrr}
\hline
 & \multicolumn{2}{c}{SCENIC+} & \multicolumn{2}{c}{GEARS} \\
\cline{2-3} \cline{4-5}
$K$ & minimum & observed & minimum & observed \\
\hline
""" + rows_ovl + r"""
\hline
\end{tabular}
\end{table}

\begin{table}[htbp]
\centering
\caption{\textbf{Sensitivity of the decisive test to the number of estimators in
the simulation.} The pilot 5 simulation was repeated with more gradient-boosting
estimators per gene, up to the library default of 5,000, against the same
measured knockout. Network inference does not use this parameter, so the regulon
and its enrichment are identical in the three runs. Correlations exclude SP1.
""" + _sweep_phrase + r""" The penultimate
column is the correlation of each simulated signature with the reported one
over the 3,003 genes, and the last the wall time of the per-gene regressors.}
\label{tab:nestimators}
\footnotesize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{lrrrrrrr}
\hline
Estimators & Pearson $r$ & $p$ & Spearman $\rho$ & $p$ & Regulon fold & $r$ with reported & Training (h) \\
\hline
""" + rows_sweep + r"""
\hline
\end{tabular}
\end{table}

\section*{Additional file 3: global multiple comparison control}

The tests of pilots 1 and 3 to 6, of the head-to-head and of the curated
collections belong to a single family for the
purpose of multiple comparison control, and Benjamini-Hochberg correction was
applied across all of them at once rather than within each pilot. Table
\ref{tab:fdr} lists the full set with effect estimates, 95\% confidence
intervals, raw $p$ values and $q$ values.

Defining that family requires one decision. Pearson and Spearman of the same
comparison are not independent hypotheses: they are two statistics of a single
null hypothesis and they are correlated. Counting both would enter the same
comparison into the family twice. We therefore correct over one primary
statistic per comparison, giving a family of """ + str(M["n_tests"]) + r""" tests, and report the
remaining """ + str(M["n_sensitivity_tests"]) + r""" as sensitivity analyses. The primary statistic is the Pearson
correlation, chosen because it is the one reported throughout the six pilots and
the one that defines the metric of the main table, not because of how it
performs. For pilot 5 the two statistics agree: both stay below $\alpha$ once
corrected, the Pearson correlation in this family and the rank statistic in the
wider one.

Because the choice of family is itself a researcher degree of freedom, Table
\ref{tab:fdr} reports both policies side by side: the primary-statistic family
used here, and the wider family of """ + str(M["n_tests_wide_family"]) + r""" that counts every statistic as its own
test. \textbf{No conclusion in this manuscript differs between them.} Every test
significant under one policy is significant under the other, so there is no
choice to be made and nothing was gained by making it.

""" + _surv_phrase + r""" positive claims survive. The two that do not, the
enrichment of GEARS against TRANSFAC/JASPAR and its overlap at $K = 50$, are
reported as non-significant in the main text. A positive claim here is a
correlation or an enrichment above chance. The perturbation-trained model meets
that standard and so does the mean response of its training perturbations, so
the family also includes the three statistics of the two tests that compare them
and measure whether the prediction is specific to SP1. None of the three is
significant. In the other direction, the anti-correlation of pilot 5 survives
correction at $q = """ + f"{_q_pilot5:.3f}" + r"""$ on the Pearson statistic and at
$q = """ + f"{_q_spear5_wide:.3f}" + r"""$ on the rank statistic in the wider family, and the cross-tissue correlation of
HepG2/C3A against the K562 knockout survives at $q = """ + f"{_q_hepg2:.3f}" + r"""$, also negative. The
TRANSFAC/JASPAR enrichment of SCENIC+, the one collection that favours
observational inference, survives at $q = """ + f"{_q_transfac:.3f}" + r"""$, so that exception is real and
not a multiplicity artefact.

One result changes status between its raw $p$ and its $q$. The SP1 regulon
inferred in PANC-1 overlaps the genes downregulated in K562 """ + f"{_panc['estimate']:.2f}" + r""" times as
often as chance ($p = """ + f"{_panc['p']:.3f}" + r"""$) and does not survive correction
($q = """ + f"{_panc['q_value']:.3f}" + r"""$).

\begin{table}[htbp]
\centering
\caption{\textbf{All tests in the family, under both multiplicity
policies.} The $q$ column corrects over one primary statistic per comparison,
and rows marked -- are the sensitivity analyses excluded from that family. The final
column corrects over every statistic as its own test. No test is significant
under one policy and not the other. Correlation intervals use the Fisher $z$
transformation, enrichment intervals the Poisson approximation. The difference
between two correlations carries a gene-bootstrap interval, and the two rank
tests carry none. KO, knockout.}
\label{tab:fdr}
\scriptsize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{llrlrrr}
\hline
 & & & & & \multicolumn{2}{c}{$q$ value} \\
\cline{6-7}
Pilot & Test & Estimate & 95\% CI & $p$ & Primary & Wide \\
\hline
""" + rows_mult + r"""
\hline
\end{tabular}
\end{table}


\clearpage
\section*{Additional file 4: direction of the predicted signature}

The comparison against curated collections in Table \ref{tab:canonical} does not
filter the predicted signature by direction. The collections record that a
factor regulates a gene without recording the sign, and SP1 both activates and
represses, so a signature restricted to downregulated genes would answer a
narrower question than the one the collections can address. The choice is
nonetheless a choice, and this file reports what happens under the alternative.

Table \ref{tab:direction} repeats the comparison with the signature restricted
to predicted downregulated genes. The restricted variant is given at $K = 100$,
the largest size for which it was computed, and the unrestricted signature is
shown at the same $K$ so that the two differ only in direction.

\begin{table}[!ht]
\centering
\caption{\textbf{Enrichment of canonical SP1 targets under a directed
signature.} Fold enrichment for the SCENIC+ regulon and for the perturbation
model under three signature definitions. The top-200 column is the one in
Table \ref{tab:canonical}. The last column gives the hypergeometric $p$ for the
directed variant.}
\label{tab:direction}
\small
\begin{tabular}{lrrrrr}
\hline
 & & \multicolumn{3}{c}{Perturbation model} & \\
\cline{3-5}
Source & SCENIC+ & top-200 & top-100 & down-100 & $p$ (down-100) \\
\hline
""" + rows_dir + r"""
\hline
\end{tabular}
\end{table}

Restricting the signature to downregulated genes lowers the fold in two
collections and raises it in the other two, so the effect is not a uniform
penalty. What does not change is the ordering between the two methods: the
perturbation model is more enriched than the SCENIC+ regulon in the same """ + f"{_n_gears_pub}" + r""" of
the four collections under either definition, and TRANSFAC/JASPAR remains the
one collection that favours observational inference. The ordering reported in the
main text therefore does not rest on the choice of direction. Reaching 100
downregulated genes also requires descending to a smaller
predicted effect than the unrestricted signature does, so the directed variant
is not the top-200 test filtered, it is a test with a lower effect threshold.
"""

OUT.write_text(doc, encoding="utf-8")
print(f"Wrote {OUT.relative_to(ROOT)}")
print(f"  Additional file 1: success criteria of pilot 1")
print(f"  Additional file 2: {len(P['correlation_tests'])} correlation tests, "
      f"{len(P['overlap_tests'])} overlap thresholds")
print(f"  Additional file 4: direction control, GEARS ahead in {_n_gears_pub}/4 "
      f"under both definitions")
