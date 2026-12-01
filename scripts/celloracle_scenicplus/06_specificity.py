"""
06_specificity.py: Criterion 1, Plicamycin specificity ranking vs non-SP1 pool.

Reads sp1_ko_vs_real_drugs.csv and drug_annotation.csv, builds the non-SP1 drug
pool, and computes Plicamycin's percentile rank within it. Compares against
SPECIFICITY_TOP_PCT threshold from config.

Output: specificity_ranking.csv with all drugs annotated + rank info, plus a
printed verdict line.

Usage: python 06_specificity.py
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import (
    OUT_DIR, DRUGS_VS_KO_FILE, DRUG_ANNOTATION_FILE,
    SPECIFICITY_TOP_PCT, SPECIFICITY_AMBIGUOUS_PCT, log_config,
)
from utils.stats import specificity_rank

log_config()

# ── Load inputs ────────────────────────────────────────────────────────
print(f"\nLoading drug vs KO correlations from {DRUGS_VS_KO_FILE}...")
corr = pd.read_csv(DRUGS_VS_KO_FILE)
print(f"  Drugs: {len(corr)}")

print(f"Loading drug annotations from {DRUG_ANNOTATION_FILE}...")
ann = pd.read_csv(DRUG_ANNOTATION_FILE)
print(f"  Drugs annotated: {len(ann)}")

# ── Merge and tag ──────────────────────────────────────────────────────
merged = corr.merge(ann[["drug", "sp1_mechanism", "sp1_related"]],
                    on="drug", how="left")
n_unmatched = int(merged["sp1_mechanism"].isna().sum())
if n_unmatched > 0:
    print(f"\nWARNING: {n_unmatched} drugs missing annotation. Treating as 'unknown'.")
    merged["sp1_mechanism"] = merged["sp1_mechanism"].fillna("unknown")
    merged["sp1_related"] = merged["sp1_related"].fillna(False)

print("\nMerged annotations summary:")
print(merged["sp1_mechanism"].value_counts().to_string())

# ── Identify Plicamycin ────────────────────────────────────────────────
plic_rows = merged[merged["drug"].str.lower().str.contains(
    "licam|mithramycin", na=False, regex=True)]

if len(plic_rows) == 0:
    print("\nERROR: No Plicamycin in correlation results. "
          "Criterion 1 cannot be evaluated.")
    pd.DataFrame([{
        "status": "plicamycin_absent",
        "criterion_1_met": False,
        "criterion_1_ambiguous": False,
    }]).to_csv(os.path.join(OUT_DIR, "specificity_ranking.csv"), index=False)
    sys.exit(0)

# ── Build non-SP1 pool ─────────────────────────────────────────────────
# Exclude SP1-related drugs AND 'unknown' drugs from the null pool (conservative)
non_sp1 = merged[
    (merged["sp1_mechanism"] == "none")
]
print(f"\nNon-SP1 drug pool size: {len(non_sp1)}")

if len(non_sp1) < 10:
    print(f"\nERROR: non-SP1 pool too small ({len(non_sp1)} < 10). "
          "Cannot evaluate specificity.")
    sys.exit(1)

# ── Rank Plicamycin within non-SP1 pool by Pearson ────────────────────
print(f"\n{'='*70}")
print(f"CRITERION 1: SPECIFICITY OF PLICAMYCIN vs NON-SP1 POOL")
print(f"{'='*70}")

records = []
for _, plic in plic_rows.iterrows():
    r_obs = float(plic["pearson"])
    spec = specificity_rank(r_obs, non_sp1["pearson"].values)
    top_pct = spec["top_pct"]
    criterion_1_met = (
        r_obs > 0
        and plic["pearson_p_emp"] < 0.01
        and top_pct <= SPECIFICITY_TOP_PCT
    )
    criterion_1_ambiguous = (
        r_obs > 0
        and SPECIFICITY_TOP_PCT < top_pct <= SPECIFICITY_AMBIGUOUS_PCT
    )
    verdict = (
        "MET" if criterion_1_met
        else ("AMBIGUOUS" if criterion_1_ambiguous else "NOT_MET")
    )
    print(f"\n  {plic['drug']}")
    print(f"    r = {r_obs:+.4f}, perm_p = {plic['pearson_p_emp']:.4f}")
    print(f"    Rank vs non-SP1 pool (n={spec['n_background']}): "
          f"top {top_pct:.1%} (percentile {spec['percentile']:.1%})")
    print(f"    Threshold top <= {SPECIFICITY_TOP_PCT:.0%} "
          f"(ambiguous zone {SPECIFICITY_TOP_PCT:.0%}-{SPECIFICITY_AMBIGUOUS_PCT:.0%})")
    print(f"    Criterion 1: {verdict}")
    records.append({
        "drug": plic["drug"],
        "pearson": r_obs,
        "pearson_p_emp": plic["pearson_p_emp"],
        "pearson_q": plic["pearson_q"],
        "top_pct_vs_non_sp1": top_pct,
        "percentile_vs_non_sp1": spec["percentile"],
        "n_non_sp1_pool": spec["n_background"],
        "n_higher_or_equal": spec["n_higher_or_equal"],
        "criterion_1_met": criterion_1_met,
        "criterion_1_ambiguous": criterion_1_ambiguous,
    })

# ── Save full ranking table ────────────────────────────────────────────
merged_sorted = merged.sort_values("pearson", ascending=False).reset_index(drop=True)
merged_sorted["rank"] = range(1, len(merged_sorted) + 1)
merged_sorted["rank_in_non_sp1"] = np.where(
    merged_sorted["sp1_mechanism"] == "none",
    merged_sorted.groupby(merged_sorted["sp1_mechanism"] == "none").cumcount() + 1,
    np.nan,
)
ranking_path = os.path.join(OUT_DIR, "specificity_ranking.csv")
merged_sorted.to_csv(ranking_path, index=False)
print(f"\nFull ranking saved to {ranking_path}")

plic_result_path = os.path.join(OUT_DIR, "specificity_plicamycin.csv")
pd.DataFrame(records).to_csv(plic_result_path, index=False)
print(f"Plicamycin specificity saved to {plic_result_path}")

print("\nDone.")
