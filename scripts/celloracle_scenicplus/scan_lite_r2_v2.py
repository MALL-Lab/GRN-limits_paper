"""
scan_lite_r2_v2.py: TF-inhibitor availability across all 50 Tahoe cell lines.

The Tahoe data contain 50 cell lines (the metadata lists 1000 drivers). The
scan covers all 50 lines with candidate inhibitors of 14 transcription factors.

Output:
- r2v2_drug_tf_matrix.csv: for each (cell_line, TF) tuple, lists the best
  candidate drug and its n_cells
- a Markdown summary: per TF, how many lines have a usable inhibitor

Usage: python scan_lite_r2_v2.py
"""
import os
import sys
import glob
import time
import pandas as pd
import pyarrow.parquet as pq

LUSTRE = os.environ.get("LUSTRE", "/path/to/LUSTRE")
TAHOE_DATA = os.path.join(LUSTRE, "tahoe-100m", "data")
TAHOE_META = os.path.join(LUSTRE, "tahoe-100m", "metadata")
OUT_DIR = os.path.join(LUSTRE, "grn_limits")
os.makedirs(OUT_DIR, exist_ok=True)

MIN_N_CELLS = 100

# Panel of TFs with known pharmacological inhibitors
TF_INHIBITORS = {
    "SP1":    ["plicamycin", "mithramycin"],
    "TP53":   ["nutlin", "idasanutlin", "rg7388", "rg7112", "kevetrin", "apr-246", "eprenetapopt"],
    "MYC":    ["jq1", "jq-1", "10058-f4", "myci975", "omomyc", "marizomib", "apto-253"],
    "E2F1":   ["palbociclib", "abemaciclib", "ribociclib", "dinaciclib", "trilaciclib"],
    "CTNNB1": ["icg-001", "icg001", "pri-724", "pri724", "xav939", "iwp-2", "lgk974", "wnt974"],
    "HIF1A":  ["px-478", "px478", "digoxin", "acriflavine", "chetomin", "topotecan"],
    "STAT3":  ["stattic", "napabucasin", "wp1066", "stx-0119"],
    "NFKB":   ["bay 11-7082", "parthenolide", "curcumin", "bortezomib"],
    "ESR1":   ["fulvestrant", "tamoxifen", "raloxifene", "bazedoxifene", "elacestrant"],
    "AR":     ["enzalutamide", "apalutamide", "bicalutamide", "abiraterone", "darolutamide"],
    "HDAC":   ["vorinostat", "romidepsin", "panobinostat", "belinostat", "entinostat", "tucidinostat"],
    "BRD4":   ["jq1", "jq-1", "otx015", "molibresib", "cpi-0610", "mivebresib"],
    "KLF5":   ["ml264", "mln8237", "alisertib"],
    "FOXM1":  ["siomycin", "thiostrepton", "fdi-6"],
}


def match_drug(drug_name, patterns):
    lc = str(drug_name).lower()
    for p in patterns:
        if p in lc:
            return p
    return None


# ── Scan all parquets ─────────────────────────────────────────────────
parquets = sorted(glob.glob(os.path.join(TAHOE_DATA, "*.parquet")))
print(f"Scanning {len(parquets)} parquets...", flush=True)

counts = {}  # (cell_line_id, drug) -> n
t0 = time.time()
for i, pf in enumerate(parquets):
    try:
        meta = pq.read_table(pf, columns=["cell_line_id", "drug"]).to_pandas()
        for (cl, drug), n in meta.value_counts(["cell_line_id", "drug"]).items():
            counts[(cl, drug)] = counts.get((cl, drug), 0) + int(n)
    except Exception as e:
        print(f"  WARN {os.path.basename(pf)}: {e}", flush=True)
    if (i + 1) % 400 == 0:
        print(f"  {i+1}/{len(parquets)} ({time.time()-t0:.0f}s)", flush=True)

print(f"\nScan done in {time.time()-t0:.0f}s, {len(counts)} tuples", flush=True)

# ── Build DataFrame and map to names ──────────────────────────────────
df = pd.DataFrame([{"cell_line_id": cl, "drug": d, "n_cells": n}
                   for (cl, d), n in counts.items()])
cl_meta = pd.read_parquet(os.path.join(TAHOE_META, "cell_line_metadata.parquet"))
cl_uniq = cl_meta[["cell_name", "Cell_ID_Cellosaur", "Organ"]].drop_duplicates("Cell_ID_Cellosaur")
df = df.merge(cl_uniq, left_on="cell_line_id", right_on="Cell_ID_Cellosaur", how="left")

print(f"\nCell lines found: {df['cell_name'].nunique()}")
print(f"Drugs per line (median): {df.groupby('cell_line_id').size().median()}")

# ── TF availability matrix ────────────────────────────────────────────
cell_lines = sorted(df["cell_line_id"].unique())
rows = []
for cl in cell_lines:
    sub = df[df["cell_line_id"] == cl]
    cell_name = sub["cell_name"].iloc[0] if len(sub) else cl
    organ = sub["Organ"].iloc[0] if len(sub) else "?"
    for tf, patterns in TF_INHIBITORS.items():
        matches = []
        for _, row in sub.iterrows():
            p = match_drug(row["drug"], patterns)
            if p:
                matches.append((row["drug"], int(row["n_cells"]), p))
        matches.sort(key=lambda x: -x[1])
        if matches:
            best_drug, best_n, best_pat = matches[0]
            viable = best_n >= MIN_N_CELLS
        else:
            best_drug, best_n, best_pat, viable = None, 0, None, False
        rows.append({
            "cell_line_id": cl, "cell_name": cell_name, "organ": organ,
            "tf": tf, "best_drug": best_drug, "n_cells": best_n,
            "pattern": best_pat, "viable": viable,
        })

mat = pd.DataFrame(rows)
mat.to_csv(os.path.join(OUT_DIR, "r2v2_drug_tf_matrix.csv"), index=False)

# ── Per-TF summary ────────────────────────────────────────────────────
print(f"\n{'='*60}")
print("PER-TF AVAILABILITY (lines with a viable inhibitor)")
print(f"{'='*60}")
lines_md = ["# Cross-line TF-inhibitor scan", "",
            f"Threshold: n >= {MIN_N_CELLS} per (cell_line, drug).", "",
            "## Per-TF availability (lines with viable inhibitor)", "",
            "| TF | N lines viable | Total lines | Best lines (drug, n) |",
            "|---|---|---|---|"]

for tf in TF_INHIBITORS.keys():
    sub = mat[(mat["tf"] == tf) & (mat["viable"])]
    n_viable = len(sub)
    total = mat[mat["tf"] == tf].shape[0]
    print(f"\n{tf}: {n_viable}/{total} lines viable")
    if n_viable > 0:
        top = sub.sort_values("n_cells", ascending=False).head(5)
        preview = []
        for _, r in top.iterrows():
            print(f"  {r['cell_name']:12s} ({r['organ'][:15]:15s}): {r['best_drug'][:25]:25s} n={r['n_cells']}")
            preview.append(f"{r['cell_name']} ({r['best_drug']}, {r['n_cells']})")
        lines_md.append(f"| {tf} | {n_viable} | {total} | {'; '.join(preview)} |")
    else:
        lines_md.append(f"| {tf} | 0 | {total} | none |")

# ── Cross-line candidates: TFs viable in >=3 lines ────────────────────
print(f"\n{'='*60}")
print("CROSS-LINE CANDIDATES (TF viable in >=3 lines)")
print(f"{'='*60}")
lines_md.append("")
lines_md.append("## Cross-line candidates (TF viable in >=3 lines)")
lines_md.append("")

strong = []
for tf in TF_INHIBITORS.keys():
    n = ((mat["tf"] == tf) & (mat["viable"])).sum()
    if n >= 3:
        strong.append((tf, int(n)))
strong.sort(key=lambda x: -x[1])
for tf, n in strong:
    print(f"  {tf}: {n} lines")
    lines_md.append(f"- **{tf}**: {n} lines viable")

if not strong:
    print("  None found")
    lines_md.append("- None. A cross-line test is not feasible with this drug panel.")

# ── Per-organ summary ─────────────────────────────────────────────────
lines_md.append("")
lines_md.append("## Cross-line within same organ (TFs with >=2 lines per organ)")
lines_md.append("")
lines_md.append("| Organ | TF | Lines |")
lines_md.append("|---|---|---|")
for organ in sorted(mat["organ"].dropna().unique()):
    o_mat = mat[(mat["organ"] == organ) & (mat["viable"])]
    for tf in TF_INHIBITORS.keys():
        tf_sub = o_mat[o_mat["tf"] == tf]
        if len(tf_sub) >= 2:
            lines_list = tf_sub["cell_name"].tolist()
            lines_md.append(f"| {organ} | {tf} | {', '.join(lines_list)} |")

summary_path = os.path.join(OUT_DIR, "r2v2_summary.md")
with open(summary_path, "w", encoding="utf-8") as f:
    f.write("\n".join(lines_md))
print(f"\nSummary saved to {summary_path}")
print("\nDone.")
