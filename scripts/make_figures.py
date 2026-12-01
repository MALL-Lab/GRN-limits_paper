#!/usr/bin/env python
"""
Generate the figures of the manuscript.

The figures READ their values from paper/results/paper_statistics.json and the
other JSON files in paper/results/, and never hard-code them.
check_manuscript_numbers.py verifies the text against the same JSON files, so
figure and text cannot drift apart.

The scatter plots and the specificity histogram need the individual points, not
only the aggregates, so they read their tables from results/ directly.
Everything else comes from the JSON files.

Usage:
    python scripts/paper_statistics.py && python scripts/make_figures.py
"""

import json
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
STATS = ROOT / "paper" / "results" / "paper_statistics.json"
OUT = ROOT / "paper" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

if not STATS.exists():
    raise SystemExit("paper_statistics.json is missing. Run scripts/paper_statistics.py first")
S = json.loads(STATS.read_text(encoding="utf-8"))

# Categorical palette of two entities, in fixed order and never cycled.
# Checked for colour vision deficiency: protan dE 14.5, normal 22.8, contrast
# above 3:1 on a light surface.
OBS = "#4C72B0"        # observational inference (SCENIC+, CellOracle)
PERT = "#C44E52"       # perturbation transfer (GEARS)
INK = "#222222"
MUTED = "#6b6b6b"
GRID = "#dddddd"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 9,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "axes.edgecolor": MUTED,
    "axes.linewidth": 0.6,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "text.color": INK,
    "axes.labelcolor": INK,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

# Without this, matplotlib stamps the creation date inside each PDF and the four
# figures differ byte for byte on every run even when their content is
# identical. Running the chain would then leave four meaningless binary diffs in
# the working tree, and a diff that means nothing ends up ignored when it does
# mean something. The PNGs do not need it because matplotlib writes no date into
# them.
NO_DATE = {"CreationDate": None}


def panel_label(ax, letter):
    ax.text(-0.24, 1.10, letter, transform=ax.transAxes,
            fontsize=11, fontweight="bold", va="bottom", ha="left", color=INK)


def tidy(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color=GRID, linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)


def ordinal(n):
    """English ordinal with thousands separator: 950th, 1,051st."""
    suf = "th" if 10 <= n % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n:,}{suf}"


# ===========================================================================
# Figure 1: design of the six pilots
# ===========================================================================
def figure1():
    # The pilot 6 label is the number of training perturbations, read from the
    # JSON so that figure and text cannot diverge. It does not count the
    # control, which the split also assigns to training.
    _n_train = S["gears_training"]["n_train_perturbations"]
    design = [
        ("1", "CellOracle", "Tahoe scRNA, 3 lines", "Plicamycin response", False),
        ("2", "SCENIC+", "A549 scRNA + ATAC", "Canonical databases", False),
        # Pilot 3 covers three lines, A549 included. Pilot 4 carries, besides the
        # matched-tissue comparison, two cross-tissue controls against the same
        # KO, as in Table 2.
        ("3", "SCENIC+", "A549, PANC-1, HepG2/C3A", "K562 KO, cross-tissue", False),
        ("4", "SCENIC+", "HepG2/C3A (+A549, PANC-1)", "HepG2 KO, matched and cross-tissue", False),
        ("5", "SCENIC+", "K562 scRNA + K562 ATAC", "K562 KO, same line", False),
        ("6", "GEARS", f"{_n_train:,} measured perturbations",
         "K562 KO, same line", True),
    ]
    closes = [
        "",
        "drug may not equal knockout",
        "databases are incomplete",
        "tissue mismatch",
        "the remaining cell line mismatch",
        "the inference paradigm itself",
    ]

    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    ax.set_xlim(0, 10)
    ax.set_ylim(-0.45, len(design) - 0.25)
    ax.axis("off")

    for i, ((num, method, src, comp, ok), closed) in enumerate(zip(design, closes)):
        y = len(design) - 1 - i
        colour = PERT if ok else OBS
        # Background band per pilot, so that each row reads as a unit.
        ax.add_patch(plt.Rectangle((0.2, y - 0.36), 9.6, 0.72,
                                   facecolor=colour, alpha=0.06, edgecolor="none", zorder=0))
        ax.text(0.45, y, num, fontsize=10, fontweight="bold", va="center", ha="center", color=colour)
        ax.text(1.0, y + 0.14, method, fontsize=8.5, fontweight="bold", va="center", color=INK)
        ax.text(1.0, y - 0.16, f"from {src}", fontsize=7, va="center", color=MUTED)
        ax.text(4.6, y, "vs", fontsize=7, va="center", ha="center", color=MUTED, style="italic")
        ax.text(5.1, y, comp, fontsize=8, va="center", color=INK)
        # Pilot 6 neither beats the mean training response nor is specific to
        # SP1.
        verdict = "not specific" if ok else "fails"
        ax.text(9.6, y, verdict, fontsize=8, fontweight="bold", va="center", ha="right", color=colour)
        if closed:
            ax.annotate("", xy=(0.45, y + 0.40), xytext=(0.45, y + 0.62),
                        arrowprops=dict(arrowstyle="-|>", color=MUTED, linewidth=0.8,
                                        shrinkA=0, shrinkB=0))
            ax.text(0.75, y + 0.5, f"closes: {closed}", fontsize=6.5,
                    va="center", color=MUTED, style="italic")

    ax.text(0.2, len(design) - 0.55, "Each pilot closes the main objection to the one above",
            fontsize=8, color=MUTED, style="italic")
    fig.savefig(OUT / "Figure1.pdf", metadata=NO_DATE)
    fig.savefig(OUT / "Figure1.png")
    plt.close(fig)
    print("  Figure1: design of the six pilots")


# ===========================================================================
# Figure 2: the head-to-head
# ===========================================================================
def figure2():
    # Against the knockout normalised for library size, as in the rest of the
    # paper.
    g = pd.read_csv(RES / "gears_pilot" / "gears_vs_gwps_aligned_v3.csv").rename(
        columns={"real_log_norm": "real_log"})
    s = pd.read_csv(RES / "scenicplus_k562_gwps" / "scenicplus_vs_gwps_aligned_v3.csv").rename(
        columns={"real_log_norm": "real_log"})
    mb = S["pilot6_trivial_reference"]["runs"]["published"]
    p6 = S["pilot6_gears"]
    p5 = S["pilot5_scenicplus_k562_intra"]
    h2h = {h["k"]: h for h in S["head_to_head_topk_down"]}
    canon = S["head_to_head_canonical"]

    fig = plt.figure(figsize=(7.2, 5.4))
    # Slightly larger wspace, so that the bar labels of panel C do not touch the
    # "ENCODE-ChEA" tick label of panel D.
    gs = GridSpec(2, 2, figure=fig, hspace=0.42, wspace=0.34)

    def scatter(ax, df, colour, title, r, rho, n, hits, letter):
        real_dn = set(df.nsmallest(100, "real_log").symbol)
        pred_dn = set(df.nsmallest(100, "pred_delta").symbol)
        hit = df[df.symbol.isin(real_dn & pred_dn)]
        ax.scatter(df.pred_delta, df.real_log, s=3, c=MUTED, alpha=0.18,
                   linewidths=0, zorder=2, rasterized=True)
        ax.scatter(hit.pred_delta, hit.real_log, s=14, c=colour, alpha=0.95,
                   linewidths=0.5, edgecolors="white", zorder=4)
        m, b = np.polyfit(df.pred_delta, df.real_log, 1)
        xs = np.linspace(df.pred_delta.min(), df.pred_delta.max(), 50)
        ax.plot(xs, m * xs + b, color=colour, linewidth=1.6, zorder=3)
        ax.axhline(0, color=GRID, linewidth=0.6, zorder=1)
        ax.axvline(0, color=GRID, linewidth=0.6, zorder=1)
        ax.set_xlabel("Predicted change after SP1 knockout")
        ax.set_ylabel("Measured log2 fold-change")
        ax.set_title(title, color=INK, pad=8)
        ax.text(0.03, 0.97,
                f"r = {r:+.3f}\n$\\rho$ = {rho:+.3f}\nn = {n:,}\ntop-100 down: {hits}",
                transform=ax.transAxes, va="top", ha="left", fontsize=6.8, color=INK,
                bbox=dict(boxstyle="round,pad=0.35", facecolor="white",
                          edgecolor=GRID, linewidth=0.5))
        tidy(ax)
        ax.grid(axis="both", color=GRID, linewidth=0.4)
        panel_label(ax, letter)

    ax = fig.add_subplot(gs[0, 0])
    scatter(ax, g, PERT, "GEARS (perturbation transfer)",
            p6["zero_shot"]["pearson_r"], p6["zero_shot"]["spearman_rho"],
            p6["zero_shot"]["n"], h2h[100]["gears"]["overlap"], "A")

    ax = fig.add_subplot(gs[0, 1])
    scatter(ax, s, OBS, "SCENIC+ (observational inference)",
            p5["with_SP1"]["pearson_r"], p5["with_SP1"]["spearman_rho"],
            p5["with_SP1"]["n"], h2h[100]["scenicplus"]["overlap"], "B")

    # Panel C: top-K recovery, the head-to-head metric
    ax = fig.add_subplot(gs[1, 0])
    ks = sorted(h2h)
    x = np.arange(len(ks))
    w = 0.36
    gears_f = [h2h[k]["gears"]["fold"] for k in ks]
    scenic_f = [h2h[k]["scenicplus"]["fold"] for k in ks]
    ax.bar(x - w / 2, scenic_f, w, color=OBS, label="SCENIC+", zorder=3,
           edgecolor="white", linewidth=0.8)
    ax.bar(x + w / 2, gears_f, w, color=PERT, label="GEARS", zorder=3,
           edgecolor="white", linewidth=0.8)
    # The raw count goes as the label, which is what the reader wants to know.
    # Bars below the chance line carry their label just above that line rather
    # than above the bar, where the dashed line would cross it.
    def _y_label(f):
        return f + 0.25 if f >= 1 else 1.2
    for xi, f, n in zip(x - w / 2, scenic_f, [h2h[k]["scenicplus"]["overlap"] for k in ks]):
        ax.text(xi, _y_label(f), str(n), ha="center", va="bottom", fontsize=6.5, color=INK)
    for xi, f, n in zip(x + w / 2, gears_f, [h2h[k]["gears"]["overlap"] for k in ks]):
        ax.text(xi, _y_label(f), str(n), ha="center", va="bottom", fontsize=6.5, color=INK)
    # The trivial reference at all four K, as in Table 4. Its test uses only
    # K = 100, and the legend says so. The diamonds sit to the right of the bars
    # because at K = 200 and 500 they would fall on the GEARS label.
    mb_f = [h2h[k]["mbtrain"]["fold"] for k in ks]
    ax.scatter(x + w / 2 + 0.28, mb_f, marker="D", s=22, color=INK, zorder=6,
               edgecolors="white", linewidths=0.6, label="mean training response")
    # "chance" goes in the legend: as text it would clash with the top-500 label.
    ax.axhline(1, color=MUTED, linewidth=0.9, linestyle="--", zorder=4, label="chance")
    ax.set_xticks(x)
    ax.set_xticklabels([f"top-{k}" for k in ks])
    ax.set_ylabel("Fold enrichment")
    # High ceiling and a two-column legend: otherwise the mean training response
    # diamond at K = 50 would fall inside the legend.
    ax.set_ylim(0, max(max(gears_f), max(mb_f)) * 1.45)
    ax.set_title("Recovery of the measured response", color=INK, pad=8)
    ax.legend(frameon=False, loc="upper right", ncol=2, fontsize=6.2, columnspacing=1.0)
    tidy(ax)
    panel_label(ax, "C")
    ax.text(0.5, -0.30, "labels give the number of genes recovered",
            transform=ax.transAxes, fontsize=6.2, color=MUTED, ha="center", style="italic")

    # Panel D: canonical targets, both signatures at 200 genes and both in K562
    ax = fig.add_subplot(gs[1, 1])
    # Names as in the tables and in the text: ENCODE-ChEA with a hyphen.
    labels = [c["source"].replace("_", " ").replace("TRANSFAC JASPAR", "TRANSFAC/\nJASPAR")
              .replace("ENCODE ChEA", "ENCODE-ChEA") for c in canon]
    y = np.arange(len(canon))
    h = 0.36
    ax.barh(y + h / 2, [c["scenicplus"]["fold"] for c in canon], h, color=OBS,
            label="SCENIC+", zorder=3, edgecolor="white", linewidth=0.8)
    ax.barh(y - h / 2, [c["gears"]["fold"] for c in canon], h, color=PERT,
            label="GEARS", zorder=3, edgecolor="white", linewidth=0.8)
    # The trivial reference on the GEARS bar, as in panel C: the top 200 of the
    # mean training response, selected the same way (post hoc, gears/15).
    _ctr = S["canonical_trivial_reference"]["rows"]
    ax.scatter([_ctr[f"mbtrain_published|{c['source']}"]["fold"] for c in canon], y - h / 2,
               marker="D", s=22, color=INK, zorder=6, edgecolors="white", linewidths=0.6,
               label="mean training response")
    ax.axvline(1, color=MUTED, linewidth=0.9, linestyle="--", zorder=4)
    ax.text(1.05, len(canon) - 0.45, "chance", fontsize=6.5, color=MUTED, style="italic")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    # barh draws index 0 at the bottom. Inverting the axis puts the sources in
    # the same order as the table in the text, with TRRUST at the top.
    ax.invert_yaxis()
    ax.set_xlabel("Fold enrichment for canonical SP1 targets")
    ax.set_xlim(0, 3.65)
    ax.set_title("Agreement with prior knowledge", color=INK, pad=8)
    # Bottom right, where there are no bars. At the top it would clash with the
    # TRRUST bars. With the mean training response diamond in it, the legend
    # reaches into the body of the panel or covers the TRANSFAC/JASPAR bars.
    ax.legend(frameon=False, loc="lower right", fontsize=6.2, handletextpad=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color=GRID, linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)
    panel_label(ax, "D")

    fig.savefig(OUT / "Figure2.pdf", metadata=NO_DATE)
    fig.savefig(OUT / "Figure2.png")
    plt.close(fig)
    print("  Figure2: head-to-head in K562")


# ===========================================================================
# Figure 3: trivial reference across runs, specificity, drug against knockout
# ===========================================================================
def figure3():
    """Three results, all against the knockout normalised for library size:
    GEARS against the mean response of the training perturbations run by run,
    the similarity of the prediction to each strong knockout, and drug against
    KO on the common universe."""
    tr = S["pilot6_trivial_reference"]
    sp = S["pilot6_specificity"]
    ms = S["pilot6_multiseed"]
    pl = S["plicamycin_common_universe"]["norm"]
    spec = pd.read_csv(RES / "trivial_references" / "specificity_per_perturbation.csv.gz")
    strong = spec[spec.strong]

    fig = plt.figure(figsize=(7.2, 2.9))
    gs = GridSpec(1, 3, figure=fig, wspace=0.55)

    # A: GEARS against the mean training response, in the six runs
    ax = fig.add_subplot(gs[0, 0])
    runs = ["published"] + [f"seed_{i}" for i in range(1, 6)]
    xs = np.arange(len(runs))
    rg = [tr["runs"][r]["r_gears"] for r in runs]
    rm = [tr["runs"][r]["r_mbtrain"] for r in runs]
    for xi, a, b in zip(xs, rg, rm):
        ax.plot([xi, xi], [a, b], color=GRID, linewidth=1.2, zorder=2)
    ax.scatter(xs, rm, s=26, marker="D", color=INK, zorder=4, edgecolors="white",
               linewidths=0.6, label="mean training response")
    ax.scatter(xs, rg, s=34, color=PERT, zorder=5, edgecolors="white", linewidths=0.8,
               label="GEARS")
    # The robustness criterion for the replicates, defined on the unnormalised
    # comparator. It is read from verdict_criterion so that it is not written
    # twice.
    _crit = float(re.search(r"r>([0-9.]+)", ms["verdict_criterion"]).group(1))
    ax.axhline(_crit, color=MUTED, linewidth=0.8, linestyle="--", zorder=1)
    ax.text(-0.5, _crit, f"criterion ({_crit:.2f})", fontsize=6.2, color=MUTED,
            va="bottom", ha="left")
    ax.set_xticks(xs)
    ax.set_xticklabels(["prim."] + [str(i) for i in range(1, 6)])
    ax.set_xlim(-0.6, len(runs) - 0.4)
    ax.set_ylim(0, max(max(rg), max(rm), _crit) * 1.45)
    ax.set_xlabel("Training run")
    ax.set_ylabel("Correlation with measured KO")
    ax.set_title("Against a trivial reference", color=INK, pad=8)
    ax.legend(frameon=False, loc="upper left", fontsize=6.2, handletextpad=0.3)
    tidy(ax)
    panel_label(ax, "A")

    # B: similarity of the primary prediction to each strong knockout
    ax = fig.add_subplot(gs[0, 1])
    vals = strong["gears_published__norm__raw"].to_numpy()
    r_sp1 = sp["runs"]["published"]["r_sp1"]
    rank = sp["runs"]["published"]["rank_raw"]
    top5 = float(np.quantile(vals, 0.95))
    counts, _, _ = ax.hist(vals, bins=36, color=MUTED, alpha=0.55, zorder=3,
                           edgecolor="white", linewidth=0.4)
    # Top margin so that the labels do not overlap the bars.
    ymax = max(counts) * 1.5
    ax.set_ylim(0, ymax)
    ax.axvline(top5, color=MUTED, linewidth=0.8, linestyle="--", zorder=4)
    ax.text(top5, ymax * 0.80, "top 5% ", fontsize=6.2, color=MUTED, va="top", ha="right")
    ax.axvline(r_sp1, color=PERT, linewidth=1.4, zorder=5)
    ax.text(r_sp1, ymax * 0.98, f"SP1, {ordinal(rank)} \nof {sp['n_strong']:,} ", fontsize=6.2,
            color=PERT, va="top", ha="right")
    ax.set_xlabel("Correlation of the prediction\nwith each strong knockout")
    ax.set_ylabel("Knockouts")
    ax.set_title("Specificity to SP1", color=INK, pad=8)
    tidy(ax)
    panel_label(ax, "B")

    # C: drug against KO on the common universe, top 100 of each signature
    ax = fig.add_subplot(gs[0, 2])
    pairs = [("measured\nKO vs\ndrug", pl["ko_vs_drug_k100"], pl["matched"]["KO vs drug"], MUTED),
             ("GEARS\nvs drug", pl["gears_vs_drug_k100"], pl["matched"]["GEARS vs drug"], PERT),
             ("GEARS vs\nmeasured\nKO", pl["gears_vs_ko_k100"], pl["matched"]["GEARS vs KO"], PERT)]
    xs = np.arange(len(pairs))
    obs = [p[1]["overlap"] for p in pairs]
    ax.bar(xs, obs, 0.55, color=[p[3] for p in pairs], alpha=0.85, zorder=3,
           edgecolor="white", linewidth=0.8)
    ax.scatter(xs, [p[1]["expected"] for p in pairs], marker="_", s=260, color=INK,
               linewidths=1.2, zorder=4, label="chance")
    ax.scatter(xs, [p[2]["expected"] for p in pairs], marker="o", s=18, facecolors="white",
               edgecolors=INK, linewidths=0.9, zorder=5, label="matched for expression")
    # The label goes above the bar and both markers, so that the one for GEARS
    # against the drug is not hidden by the chance marker.
    for xi, v, p_ in zip(xs, obs, pairs):
        top = max(v, p_[1]["expected"], p_[2]["expected"])
        ax.text(xi, top + 0.5, str(v), ha="center", va="bottom", fontsize=7.5,
                fontweight="bold", color=INK)
    ax.set_xticks(xs)
    ax.set_xticklabels([p[0] for p in pairs], fontsize=6.2)
    ax.set_ylabel("Genes shared, top 100 each")
    ax.set_ylim(0, max(obs) * 1.55)
    ax.set_title(f"Common universe ({pl['universe']:,} genes)", color=INK, pad=8)
    ax.legend(frameon=False, loc="upper right", fontsize=6.2, handletextpad=0.3)
    tidy(ax)
    panel_label(ax, "C")

    fig.savefig(OUT / "Figure3.pdf", metadata=NO_DATE)
    fig.savefig(OUT / "Figure3.png")
    plt.close(fig)
    print("  Figure3: trivial reference, specificity and drug against KO")




# ===========================================================================
# Figure S1: forest plot of the negative tests with their intervals
# ===========================================================================
def figureS1():
    """
    What the tables do not show: the confidence intervals of the negative
    tests, all together and with the positive effect as a reference. It is the
    standard format for presenting a negative result with its uncertainty.
    """
    import json as _json
    pw = _json.loads((ROOT / "paper" / "results" / "power_analysis.json").read_text(encoding="utf-8"))
    mt = _json.loads((ROOT / "paper" / "results" / "multiplicity_and_ci.json").read_text(encoding="utf-8"))
    het = _json.loads((ROOT / "paper" / "results" / "heterogeneity_and_mapping.json").read_text(encoding="utf-8"))
    by_label = {t["label"]: t for t in mt["tests"]}

    rows = []
    for t in pw["correlation_tests"]:
        pilot = t["pilot"].replace("pilot ", "Pilot ")
        pred = t["predictor"].replace("HEPG2C3A", "HepG2/C3A").replace("PANC1", "PANC-1")
        # find the CI computed for the same test
        ci = None
        for lab, e in by_label.items():
            if e["family"] == "correlation" and abs(e["estimate"] - t["observed_r"]) < 1e-9:
                ci = e["ci95"]
                break
        rows.append((f"{pilot}  {pred}", t["observed_r"], ci, t["n"]))

    p6 = S["pilot6_gears"]["zero_shot"]
    ci6 = by_label["GEARS vs K562 KO, Pearson"]["ci95"]

    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    y = np.arange(len(rows))[::-1]
    for yi, (lab, est, ci, n) in zip(y, rows):
        if ci:
            ax.plot([ci[0], ci[1]], [yi, yi], color=OBS, linewidth=1.6, zorder=3,
                    solid_capstyle="butt")
        ax.scatter([est], [yi], s=30, color=OBS, zorder=4, edgecolors="white", linewidths=0.8)
        ax.text(-0.47, yi, lab, fontsize=7, va="center", ha="left", color=INK)
        ax.text(0.58, yi, f"n = {n:,}", fontsize=6.5, va="center", ha="right", color=MUTED)

    # The positive effect as a reference, separated by a rule
    y6 = -1.4
    ax.plot([ci6[0], ci6[1]], [y6, y6], color=PERT, linewidth=1.6, zorder=3, solid_capstyle="butt")
    ax.scatter([p6["pearson_r"]], [y6], s=30, color=PERT, zorder=4,
               edgecolors="white", linewidths=0.8)
    ax.text(-0.47, y6, "Pilot 6  GEARS (K562)", fontsize=7, va="center", ha="left",
            color=INK, fontweight="bold")
    # The n values go in a column to the right of the widest interval, that of
    # GEARS, which reaches 0.39.
    ax.text(0.58, y6, f"n = {p6['n']:,}", fontsize=6.5, va="center", ha="right", color=MUTED)
    # The pilot 6 trivial reference, with its Fisher CI over the same genes
    # (without SP1), so that the positive is never read without it.
    _mb = S["pilot6_trivial_reference"]
    _rm, _nm = _mb["runs"]["published"]["r_mbtrain"], _mb["n_genes"]
    _z, _se = np.arctanh(_rm), 1 / np.sqrt(_nm - 3)
    ym = -2.2
    ax.plot([np.tanh(_z - 1.96 * _se), np.tanh(_z + 1.96 * _se)], [ym, ym], color=INK,
            linewidth=1.6, zorder=3, solid_capstyle="butt")
    ax.scatter([_rm], [ym], s=26, marker="D", color=INK, zorder=4, edgecolors="white", linewidths=0.8)
    ax.text(-0.47, ym, "Pilot 6  mean training response", fontsize=7, va="center", ha="left", color=INK)
    ax.text(0.58, ym, f"n = {_nm:,}", fontsize=6.5, va="center", ha="right", color=MUTED)
    ax.axhline(-0.7, color=GRID, linewidth=0.8)

    ax.axvline(0, color=MUTED, linewidth=0.9, linestyle="--", zorder=2)
    ax.set_xlim(-0.5, 0.6)
    ax.set_ylim(-2.8, len(rows) - 0.4)
    ax.set_yticks([])
    ax.set_xlabel("Correlation with the measured SP1 knockout (95% CI)")
    ax.spines["left"].set_visible(False)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color=GRID, linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)

    h3 = het["heterogeneity"]["pilot3_cross_tissue"]
    h4 = het["heterogeneity"]["pilot4_nadig"]
    ax.text(0.5, 1.04,
            f"No significant heterogeneity across lines in pilots 3 and 4 "
            f"($I^2$ = {h3['I2_percent']:.0f}% and {h4['I2_percent']:.0f}%)",
            transform=ax.transAxes, fontsize=7, color=MUTED, ha="center", style="italic")

    fig.savefig(OUT / "FigureS1.pdf", metadata=NO_DATE)
    fig.savefig(OUT / "FigureS1.png")
    plt.close(fig)
    print("  FigureS1: forest plot of the negative tests")


if __name__ == "__main__":
    print("Generating figures from paper_statistics.json:")
    figure1()
    figure2()
    figure3()
    figureS1()
    print(f"\nWritten to {OUT.relative_to(ROOT)}")
