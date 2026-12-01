"""
drug_annotation.py: annotate drugs in the master h5ad with SP1 mechanism flag.

Produces drug_annotation.csv with one row per drug and columns:
  - drug
  - n_cells (from master h5ad)
  - sp1_mechanism   one of: direct, indirect_MDM2_p53, indirect_other, none, and
                    control for the DMSO vehicle
  - sp1_related     bool (True unless sp1_mechanism is 'none' or 'control')
  - rationale       short string
  - source          'manual_curation_2026_04' for the curated list, 'default_none' for unmatched

This annotation feeds 06_specificity.py, which builds the "non-SP1 drug pool"
against which Plicamycin specificity is evaluated.

Curation policy: conservative. A drug is flagged sp1_related=True if there is
any published mechanistic link to SP1 regulation, even if indirect.

Usage: python drug_annotation.py
"""
import os
import sys
import pandas as pd
import scanpy as sc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from config import OUT_DIR, H5AD_MASTER, DRUG_ANNOTATION_FILE, log_config

log_config()

# ── Curated SP1 mechanism dictionary ──────────────────────────────────
# Keys: substring matched case-insensitively against drug name
# Values: (mechanism, rationale)
SP1_MECHANISM_CURATED = {
    # Direct SP1 inhibitors (GC-rich DNA binding)
    "plicamycin":  ("direct", "Plicamycin (Mithramycin A) binds GC-rich DNA, displaces SP1"),
    "mithramycin": ("direct", "Mithramycin A binds GC-rich DNA, direct SP1 competitor"),

    # Indirect via MDM2-p53 axis (SP1 regulates MDM2, affects p53 degradation)
    "docetaxel":   ("indirect_MDM2_p53", "Taxanes stabilize p53 via MDM2 axis influenced by SP1"),
    "paclitaxel":  ("indirect_MDM2_p53", "Same as docetaxel"),
    "cabazitaxel": ("indirect_MDM2_p53", "Taxane family"),
    "nutlin":      ("indirect_MDM2_p53", "MDM2 inhibitor, downstream of SP1 regulation"),
    "idasanutlin": ("indirect_MDM2_p53", "MDM2 inhibitor, downstream of SP1 regulation"),
    "rg7388":      ("indirect_MDM2_p53", "MDM2 inhibitor"),

    # Indirect via topoisomerase II inhibition (reduces SP1 target gene transcription)
    "mitoxantrone": ("indirect_other", "Topo II inhibitor, affects SP1-driven transcription"),
    "amsacrine":    ("indirect_other", "Topo II inhibitor"),
    "idarubicin":   ("indirect_other", "Anthracycline, topo II inhibitor"),
    "doxorubicin":  ("indirect_other", "Anthracycline"),
    "daunorubicin": ("indirect_other", "Anthracycline"),
    "etoposide":    ("indirect_other", "Topo II poison, affects SP1-regulated genes"),
    "teniposide":   ("indirect_other", "Topo II poison"),

    # Indirect via HSP90 client destabilisation (SP1 is HSP90-dependent in some contexts)
    "17-aag":       ("indirect_other", "HSP90 inhibitor, destabilizes SP1 client proteins"),
    "tanespimycin": ("indirect_other", "HSP90 inhibitor"),
    "ganetespib":   ("indirect_other", "HSP90 inhibitor"),

    # Indirect via HIF1A (SP1 co-regulator in hypoxia response)
    "px-478":       ("indirect_other", "HIF1A inhibitor, SP1-HIF1A cooperativity"),

    # mTOR / rapamycin axis modulates SP1 nuclear localisation
    "rapamycin":    ("indirect_other", "mTOR inhibitor, modulates SP1 localization"),
    "temsirolimus": ("indirect_other", "mTOR inhibitor"),
    "everolimus":   ("indirect_other", "mTOR inhibitor"),
}


def annotate_drug(drug_name):
    """Return (mechanism, rationale) for a drug name string."""
    lc = str(drug_name).lower()
    if "DMSO" in str(drug_name).upper():
        return ("control", "DMSO vehicle control")
    for key, (mech, rationale) in SP1_MECHANISM_CURATED.items():
        if key in lc:
            return (mech, rationale)
    return ("none", "no curated SP1 link")


# ── Load master and annotate ───────────────────────────────────────────
print(f"\nLoading {H5AD_MASTER}...")
adata = sc.read_h5ad(H5AD_MASTER)
print(f"  Shape: {adata.shape}")

drug_counts = adata.obs["drug"].value_counts()
print(f"  Unique drugs in master: {len(drug_counts)}")

records = []
for drug, n in drug_counts.items():
    mech, rationale = annotate_drug(drug)
    sp1_related = mech not in ("none", "control")
    records.append({
        "drug": drug,
        "n_cells": int(n),
        "sp1_mechanism": mech,
        "sp1_related": sp1_related,
        "rationale": rationale,
        "source": "manual_curation_2026_04",
    })

ann = pd.DataFrame(records).sort_values(
    ["sp1_related", "n_cells"], ascending=[False, False]
).reset_index(drop=True)
ann.to_csv(DRUG_ANNOTATION_FILE, index=False)

# ── Report ─────────────────────────────────────────────────────────────
print(f"\n{'='*70}")
print("DRUG ANNOTATION SUMMARY")
print(f"{'='*70}")
for mech in ann["sp1_mechanism"].unique():
    sub = ann[ann["sp1_mechanism"] == mech]
    print(f"  {mech:25s}: {len(sub):3d} drugs, {int(sub['n_cells'].sum()):>7d} cells")

sp1_related_count = int(ann["sp1_related"].sum())
non_sp1_count = int((~ann["sp1_related"]).sum()) - int((ann["sp1_mechanism"] == "control").sum())
print(f"\n  SP1-related drugs: {sp1_related_count}")
print(f"  Non-SP1 pool size: {non_sp1_count}")

if non_sp1_count < 50:
    print("\nWARNING: non-SP1 pool has fewer than 50 drugs. "
          "Specificity criterion may lack power.")

print(f"\nAnnotation saved to {DRUG_ANNOTATION_FILE}")
print("\nDone.")
