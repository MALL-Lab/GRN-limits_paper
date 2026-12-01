"""
07_verdict.py: consolidate the three success criteria into the per-line verdict
file (VERDICT_FILE, verdict.md).

Reads the outputs of 03 (perm_corr + BH), 05 (gene overlap hypergeom), 06
(specificity ranking) and writes a Markdown verdict against the three success
criteria whose thresholds are set in config.py.

Usage: python 07_verdict.py
"""
import os
import sys
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    OUT_DIR, SIGNATURE_FILE, DRUGS_VS_KO_FILE, PLICAMYCIN_COMPARISON_FILE,
    GENE_OVERLAP_FILE, VERDICT_FILE, TF_TO_PERTURB, TARGET_CELL_LINE,
    CELL_LINE_NAME, TARGET_TISSUE,
    SPECIFICITY_TOP_PCT, SPECIFICITY_AMBIGUOUS_PCT,
    OVERLAP_FRACTION_THRESHOLD, OVERLAP_HYPERGEOM_ALPHA,
    TOP5_CO_TARGETS_REQUIRED, LOG2FC_THRESHOLD, TARGET_DE_FDR,
    ALPHA_RIDGE, N_PROPAGATION, N_TOP_HVG, LEIDEN_RESOLUTION,
    N_PERMUTATIONS, MIN_N_CELLS_PER_DRUG, log_config,
)

log_config()

# ── Load the per-line outputs of 03, 05 and 06 ─────────────────────────
sig = pd.read_csv(SIGNATURE_FILE)
drugs_vs_ko = pd.read_csv(DRUGS_VS_KO_FILE)
plic_ranked = pd.read_csv(os.path.join(OUT_DIR, "specificity_plicamycin.csv"))
overlap = pd.read_csv(GENE_OVERLAP_FILE)
de_plic = pd.read_csv(os.path.join(OUT_DIR, "plicamycin_de.csv"))

# ── Criterion 1: specificity (from 06) ─────────────────────────────────
c1_met = bool(plic_ranked["criterion_1_met"].any())
c1_ambiguous = bool(plic_ranked["criterion_1_ambiguous"].any())
plic_row = plic_ranked.iloc[0] if len(plic_ranked) > 0 else None

# ── Criterion 2: gene-set overlap (from 05) ────────────────────────────
c2_met = bool(overlap["criterion_2_met"].iloc[0]) if len(overlap) > 0 else False

# ── Criterion 3: top-5 CellOracle targets direction check ──────────────
top5 = sig.sort_values("delta_mean").head(5)["gene"].tolist()
print(f"Top 5 CellOracle downregulated targets: {top5}")
de_top5 = de_plic[de_plic["gene"].isin(top5)].set_index("gene")
recovered = []
for g in top5:
    if g not in de_top5.index:
        continue
    row = de_top5.loc[g]
    if (row["logfc"] < -LOG2FC_THRESHOLD) and (row["padj"] < TARGET_DE_FDR):
        recovered.append((g, float(row["logfc"]), float(row["padj"])))
c3_met = len(recovered) >= TOP5_CO_TARGETS_REQUIRED

# ── Summary numbers ────────────────────────────────────────────────────
n_up = int((sig["delta_mean"] > 0.01).sum())
n_down = int((sig["delta_mean"] < -0.01).sum())
mean_r = float(drugs_vs_ko["pearson"].mean())
median_r = float(drugs_vs_ko["pearson"].median())
frac_positive = float((drugs_vs_ko["pearson"] > 0).mean())
n_drugs = len(drugs_vs_ko)

# ── Global verdict ─────────────────────────────────────────────────────
all_met = c1_met and c2_met and c3_met
any_met = c1_met or c2_met or c3_met

if all_met:
    decision = "SUCCESS"
    narrative = (
        "The three criteria are met. GRN inference and KO simulation with "
        "CellOracle on Tahoe-100M are validated empirically "
        f"for {CELL_LINE_NAME}/{TF_TO_PERTURB}."
    )
elif c1_met and not c2_met:
    decision = "AMBIGUOUS"
    narrative = (
        "Specificity met, but the gene-set overlap with Plicamycin is below "
        "the threshold. The signature predicted by CellOracle separates SP1 "
        "from the background but does not reproduce the identity of its "
        "targets at the required level."
    )
elif c1_ambiguous and c2_met:
    decision = "AMBIGUOUS"
    narrative = (
        "Gene overlap met, but specificity in the ambiguous zone (10-20%). "
        "The signature recapitulates real targets but does not separate SP1 "
        "from random drugs with high confidence."
    )
elif c1_ambiguous or c2_met or c3_met:
    decision = "AMBIGUOUS"
    narrative = (
        "Partial signal: at least one criterion met or in the ambiguous "
        "zone, but not all three met."
    )
else:
    decision = "NEGATIVE"
    narrative = (
        "No criterion met. The SP1 KO signature predicted by CellOracle "
        "does not reproduce the Plicamycin response on any of the three "
        "criteria."
    )

# ── Write verdict.md ───────────────────────────────────────────────────
lines = []
lines.append(f"# Verdict: {TF_TO_PERTURB} KO in {CELL_LINE_NAME} ({TARGET_CELL_LINE}, {TARGET_TISSUE})")
lines.append("")
lines.append(f"## Decision: **{decision}**")
lines.append("")
lines.append(narrative)
lines.append("")
lines.append("## Configuration evaluated")
lines.append("")
lines.append(f"| Parameter | Value |")
lines.append(f"|---|---|")
lines.append(f"| Cell line | {CELL_LINE_NAME} ({TARGET_CELL_LINE}, {TARGET_TISSUE}) |")
lines.append(f"| TF KO | {TF_TO_PERTURB} |")
lines.append(f"| alpha ridge | {ALPHA_RIDGE} |")
lines.append(f"| n_propagation | {N_PROPAGATION} |")
lines.append(f"| HVG top N | {N_TOP_HVG} |")
lines.append(f"| leiden resolution | {LEIDEN_RESOLUTION} |")
lines.append(f"| min n cells per drug | {MIN_N_CELLS_PER_DRUG} |")
lines.append(f"| N permutations | {N_PERMUTATIONS} |")
lines.append("")
lines.append("## Summary of results")
lines.append("")
lines.append(f"- Signature genes total: {len(sig)}")
lines.append(f"- Upregulated (|delta|>0.01): {n_up}")
lines.append(f"- Downregulated (|delta|>0.01): {n_down}")
lines.append(f"- Drugs evaluated (n>=100): {n_drugs}")
lines.append(f"- Mean Pearson across drugs: {mean_r:+.4f}")
lines.append(f"- Median Pearson: {median_r:+.4f}")
lines.append(f"- Fraction positive: {frac_positive:.2%}")
lines.append("")
lines.append("## Criterion 1: relative specificity")
lines.append("")
if plic_row is not None:
    lines.append(f"- Plicamycin r = **{plic_row['pearson']:+.4f}** (perm p = {plic_row['pearson_p_emp']:.4f})")
    lines.append(f"- Rank vs non-SP1 pool (n={int(plic_row['n_non_sp1_pool'])}): "
                 f"top **{plic_row['top_pct_vs_non_sp1']:.1%}**")
    lines.append(f"- Threshold: top <= {SPECIFICITY_TOP_PCT:.0%} "
                 f"(ambiguous {SPECIFICITY_TOP_PCT:.0%}-{SPECIFICITY_AMBIGUOUS_PCT:.0%})")
    lines.append(f"- Verdict: **{'MET' if c1_met else 'AMBIGUOUS' if c1_ambiguous else 'NOT MET'}**")
else:
    lines.append("- Plicamycin absent from the analysis")
lines.append("")
lines.append("## Criterion 2: gene-set overlap")
lines.append("")
if len(overlap) > 0:
    r = overlap.iloc[0]
    lines.append(f"- Overlap: {int(r['overlap'])}/{int(r['set_real_size'])} "
                 f"(fraction recovered = {r['fraction_recovered']:.2%})")
    lines.append(f"- Expected under the null: {r['expected']:.2f}")
    lines.append(f"- Enrichment: {r['enrichment']:.2f}x")
    lines.append(f"- Hypergeom p: {r['p_value']:.2e}")
    lines.append(f"- Threshold: fraction >= {OVERLAP_FRACTION_THRESHOLD:.0%} AND p < {OVERLAP_HYPERGEOM_ALPHA}")
    lines.append(f"- Verdict: **{'MET' if c2_met else 'NOT MET'}**")
    if r["overlap"] > 0 and isinstance(r["overlap_genes"], str):
        lines.append(f"- Overlapping genes: {r['overlap_genes']}")
lines.append("")
lines.append("## Criterion 3: reproducibility of the top 5 targets")
lines.append("")
lines.append(f"- Top 5 CellOracle: {', '.join(top5)}")
lines.append(f"- Recovered in Plicamycin (logfc<{-LOG2FC_THRESHOLD}, padj<{TARGET_DE_FDR}): "
             f"**{len(recovered)}/5**")
for g, lfc, padj in recovered:
    lines.append(f"  - {g}: logfc={lfc:+.3f}, padj={padj:.2e}")
lines.append(f"- Threshold: >= {TOP5_CO_TARGETS_REQUIRED}/5 recovered")
lines.append(f"- Verdict: **{'MET' if c3_met else 'NOT MET'}**")
lines.append("")
lines.append("## Generated artefacts")
lines.append("")
lines.append(f"- `{os.path.basename(SIGNATURE_FILE)}`")
lines.append(f"- `{os.path.basename(DRUGS_VS_KO_FILE)}`")
lines.append(f"- `{os.path.basename(PLICAMYCIN_COMPARISON_FILE)}`")
lines.append(f"- `{os.path.basename(GENE_OVERLAP_FILE)}`")
lines.append(f"- `plicamycin_de.csv`")
lines.append(f"- `specificity_ranking.csv`")
lines.append(f"- `specificity_plicamycin.csv`")
lines.append("")
lines.append("## Decision rule")
lines.append("")
if decision == "SUCCESS":
    lines.append("SUCCESS: the three criteria are met.")
elif decision == "AMBIGUOUS":
    lines.append("AMBIGUOUS: at least one criterion is met or in the ambiguous zone, but not all three are met.")
else:
    lines.append("NEGATIVE: no criterion is met or in the ambiguous zone, so the KO "
                 "signature is not validated against Plicamycin.")

with open(VERDICT_FILE, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))

print(f"\nVerdict written to {VERDICT_FILE}")
print(f"\n{'='*70}")
print(f"GLOBAL DECISION: {decision}")
print(f"{'='*70}")
print(f"  Criterion 1 (specificity): {'MET' if c1_met else ('AMBIGUOUS' if c1_ambiguous else 'NOT MET')}")
print(f"  Criterion 2 (gene overlap): {'MET' if c2_met else 'NOT MET'}")
print(f"  Criterion 3 (top-5 reproducibility): {'MET' if c3_met else 'NOT MET'}")
print("\nDone.")
