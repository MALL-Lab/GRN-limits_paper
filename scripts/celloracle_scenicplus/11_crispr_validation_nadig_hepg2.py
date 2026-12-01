"""
11_crispr_validation_nadig_hepg2.py: same-tissue CRISPR validation of SCENIC+
against the measured SP1 knockout of Nadig 2024 in HepG2.

HepG2/C3A (CVCL_1098, SCENIC+ line) and parental HepG2 (CVCL_0027, Nadig 2024)
share the same background, which reduces the cross-tissue bias of the
Replogle K562 test. Compares:
  - SCENIC+ HEPG2C3A (SP1 regulon + signature) -> the same-tissue predictor
  - SCENIC+ A549 and SCENIC+ PANC1 -> cross-tissue baselines (expected to be worse)

Metrics:
  1. Wilcoxon DE SP1 vs NT in Nadig HepG2 -> observed log2FC + FDR
  2. Pearson + Spearman between the SCENIC+ delta_mean and the observed log2FC
  3. Top-N overlap (down) predicted ∩ observed (hypergeometric)
  4. Regulon enrichment among the observed down genes

Inputs (cluster paths):
  - $STORE2/crispr-validation/nadig_jurkat_hepg2/GSE264667_hepg2_raw_singlecell_01.h5ad
  - $LUSTRE/grn_limits/r2/HEPG2C3A/scenic_plus/sp1_ko_signature_scenicplus_official.csv (signature)
  - $LUSTRE/grn_limits/r2/HEPG2C3A/scenic_plus/eregulons_official_HEPG2C3A.tsv (regulon)
  - the same for A549 (base path) and PANC1 (r2/PANC1/scenic_plus)

Outputs (in $LUSTRE/grn_limits/scenic_plus/):
  - crispr_nadig_hepg2_de.tsv (DE table)
  - crispr_nadig_hepg2_correlation.tsv, crispr_nadig_hepg2_top_overlap.tsv and
    crispr_nadig_hepg2_regulon_enrichment.tsv (per-line metrics)
  - a Markdown summary, also printed to stdout
"""
import os
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import pearsonr, spearmanr, hypergeom

LUSTRE = os.environ["LUSTRE"]
STORE2 = os.environ["STORE2"]

NADIG_HEPG2 = os.path.join(STORE2, "crispr-validation/nadig_jurkat_hepg2/GSE264667_hepg2_raw_singlecell_01.h5ad")
TF = "SP1"
NT_LABEL = "non-targeting"

LINE_PATHS = {
    "A549":     os.path.join(LUSTRE, "grn_limits/scenic_plus"),
    "PANC1":    os.path.join(LUSTRE, "grn_limits/r2/PANC1/scenic_plus"),
    "HEPG2C3A": os.path.join(LUSTRE, "grn_limits/r2/HEPG2C3A/scenic_plus"),
}
OUT_DIR = os.path.join(LUSTRE, "grn_limits/scenic_plus")


def compute_nadig_de():
    """Load Nadig HepG2, normalise, Wilcoxon SP1 vs NT, return per-gene log2FC + FDR."""
    print(f"\nLoading Nadig HepG2: {NADIG_HEPG2}")
    adata = sc.read_h5ad(NADIG_HEPG2)
    print(f"  Shape full: {adata.shape}")
    # Filter to SP1 + NT only
    mask = adata.obs["gene"].isin([TF, NT_LABEL])
    sub = adata[mask].copy()
    n_sp1 = int((sub.obs["gene"] == TF).sum())
    n_nt = int((sub.obs["gene"] == NT_LABEL).sum())
    print(f"  SP1 cells: {n_sp1}, NT cells: {n_nt}")
    if n_sp1 < 30:
        print(f"  WARNING: only {n_sp1} SP1 cells, statistical power limited")

    # Normalise + log1p (consistent with SCENIC+ scaling)
    print("  Normalizing total + log1p...")
    sc.pp.normalize_total(sub, target_sum=1e4)
    sc.pp.log1p(sub)

    # Wilcoxon DE
    print("  Running Wilcoxon SP1 vs NT...")
    sc.tl.rank_genes_groups(sub, "gene", reference=NT_LABEL, groups=[TF], method="wilcoxon")

    # Extract DE table (Nadig var.index = ENSG IDs, mapped to symbols via var.gene_name)
    ensg_to_symbol = sub.var["gene_name"].to_dict()
    res = sub.uns["rank_genes_groups"]
    ensg_ids = pd.DataFrame(res["names"])[TF].tolist()
    log2fc = pd.DataFrame(res["logfoldchanges"])[TF].tolist()
    pvals = pd.DataFrame(res["pvals"])[TF].tolist()
    pvals_adj = pd.DataFrame(res["pvals_adj"])[TF].tolist()
    de = pd.DataFrame({
        "ensg": ensg_ids,
        "gene": [ensg_to_symbol.get(e, None) for e in ensg_ids],
        "log2FC": log2fc,
        "pval": pvals,
        "pval_adj": pvals_adj,
    })
    n_unmapped = de["gene"].isna().sum()
    print(f"  Unmapped ENSG ids dropped: {n_unmapped}")
    de = de.dropna(subset=["gene"])
    # Some genes can have multiple ENSG ids: keep the most significant per symbol
    de = de.sort_values("pval").drop_duplicates(subset=["gene"], keep="first")
    de = de.sort_values("log2FC")
    print(f"  DE table shape: {de.shape}")
    print(f"  log2FC range: [{de['log2FC'].min():.3f}, {de['log2FC'].max():.3f}]")
    sp1_row = de[de["gene"] == TF]
    print(f"  SP1 self log2FC: {sp1_row['log2FC'].values[0] if len(sp1_row) else 'N/A'}")
    print(f"  Top 10 down (FDR<0.1):")
    print(de[de["pval_adj"] < 0.1].head(10).to_string(index=False))
    print(f"  Top 10 up (FDR<0.1):")
    print(de[de["pval_adj"] < 0.1].tail(10).to_string(index=False))
    print(f"  Total significant DE (FDR<0.1): {(de['pval_adj'] < 0.1).sum()}")
    return de


def load_predictions(line):
    base = LINE_PATHS[line]
    sig = pd.read_csv(os.path.join(base, "sp1_ko_signature_scenicplus_official.csv"))
    sig = sig.set_index("gene")["delta_mean"]
    er = pd.read_csv(os.path.join(base, f"eregulons_official_{line}.tsv"), sep="\t")
    sp1_regulon = set(er[er["TF"] == TF]["target"].tolist())
    return sig, sp1_regulon


def correlate(sig, de):
    """Correlate SCENIC+ delta_mean with Nadig log2FC over common genes."""
    de_idx = de.set_index("gene")["log2FC"]
    common = sig.index.intersection(de_idx.index)
    if len(common) < 20:
        return None
    pred = sig.loc[common].values
    obs = de_idx.loc[common].values
    r, p_r = pearsonr(pred, obs)
    rho, p_rho = spearmanr(pred, obs)
    common_noSP1 = [g for g in common if g != TF]
    pred_no = sig.loc[common_noSP1].values
    obs_no = de_idx.loc[common_noSP1].values
    r2, p2 = pearsonr(pred_no, obs_no)
    rho2, p_rho2 = spearmanr(pred_no, obs_no)
    return {
        "n_common": len(common),
        "pearson_r": r, "pearson_p": p_r,
        "spearman_rho": rho, "spearman_p": p_rho,
        "pearson_r_noSP1": r2, "pearson_p_noSP1": p2,
        "spearman_rho_noSP1": rho2, "spearman_p_noSP1": p_rho2,
    }


def top_overlap(sig, de, top_n=30):
    de_idx = de.set_index("gene")["log2FC"]
    common = sig.index.intersection(de_idx.index)
    if len(common) < top_n * 2:
        return None
    pred_top = set(sig.loc[common].sort_values().head(top_n).index)
    obs_top = set(de_idx.loc[common].sort_values().head(top_n).index)
    inter = pred_top & obs_top
    universe = len(common)
    rv = hypergeom(universe, top_n, top_n)
    p = 1 - rv.cdf(len(inter) - 1) if len(inter) > 0 else 1.0
    return {
        "top_n": top_n,
        "universe": universe,
        "overlap": len(inter),
        "expected_random": top_n * top_n / universe,
        "fold_vs_random": len(inter) / (top_n * top_n / universe),
        "hypergeom_p_oneside": p,
        "overlap_genes": ",".join(sorted(inter)),
    }


def regulon_enrichment(regulon, de, fdr_threshold=0.1):
    """Are SP1 regulon targets enriched in Nadig DE down (FDR<0.1, log2FC<0)?"""
    de_sig = de[(de["pval_adj"] < fdr_threshold) & (de["log2FC"] < 0)]
    universe = set(de["gene"])
    down_observed = set(de_sig["gene"])
    regulon_in_universe = regulon & universe
    overlap = regulon_in_universe & down_observed
    M = len(universe)
    n = len(regulon_in_universe)
    N = len(down_observed)
    K = len(overlap)
    if min(M, n, N) == 0:
        return {"universe": M, "regulon_size": n, "down_observed": N, "overlap": K,
                "expected_random": np.nan, "fold_vs_random": np.nan,
                "hypergeom_p_oneside": np.nan}
    rv = hypergeom(M, n, N)
    p = 1 - rv.cdf(K - 1) if K > 0 else 1.0
    expected = n * N / M
    return {
        "universe": M, "regulon_size": n, "down_observed": N, "overlap": K,
        "expected_random": expected,
        "fold_vs_random": K / expected if expected > 0 else np.nan,
        "hypergeom_p_oneside": p,
        "fdr_threshold": fdr_threshold,
    }


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    de = compute_nadig_de()
    de.to_csv(os.path.join(OUT_DIR, "crispr_nadig_hepg2_de.tsv"), sep="\t", index=False)

    rows_corr, rows_top, rows_enr = [], [], []
    for line in ["HEPG2C3A", "A549", "PANC1"]:
        print(f"\n{'=' * 60}\n{line}\n{'=' * 60}")
        sig, regulon = load_predictions(line)
        c = correlate(sig, de)
        c["line"] = line
        rows_corr.append(c)
        print(f"  Correlation: Pearson={c['pearson_r']:.3f}, without SP1={c['pearson_r_noSP1']:.3f}")
        for tn in (30, 100, 300):
            o = top_overlap(sig, de, top_n=tn)
            if o is None:
                continue
            o["line"] = line
            rows_top.append(o)
            print(f"  Top-{tn} overlap: {o['overlap']}/{tn} (expected ~{o['expected_random']:.1f}, "
                  f"p={o['hypergeom_p_oneside']:.2e})")
        e = regulon_enrichment(regulon, de)
        e["line"] = line
        rows_enr.append(e)
        print(f"  Regulon enrichment in Nadig DE down (FDR<0.1): "
              f"overlap={e['overlap']}, fold={e['fold_vs_random']:.2f}, "
              f"p={e['hypergeom_p_oneside']:.2e}")

    df_corr = pd.DataFrame(rows_corr)
    df_top = pd.DataFrame(rows_top)
    df_enr = pd.DataFrame(rows_enr)
    df_corr.to_csv(os.path.join(OUT_DIR, "crispr_nadig_hepg2_correlation.tsv"), sep="\t", index=False)
    df_top.to_csv(os.path.join(OUT_DIR, "crispr_nadig_hepg2_top_overlap.tsv"), sep="\t", index=False)
    df_enr.to_csv(os.path.join(OUT_DIR, "crispr_nadig_hepg2_regulon_enrichment.tsv"), sep="\t", index=False)

    md = []
    md.append("# CRISPR validation against Nadig HepG2, SCENIC+ regulons (matched tissue)")
    md.append("")
    md.append(f"Matched-tissue test: SCENIC+ inferred in HEPG2C3A (CVCL_1098, clonal) "
              f"against the Nadig 2024 SP1 KO in parental HepG2 (CVCL_0027). Same background.")
    md.append(f"")
    md.append(f"Nadig DE: SP1={int((de['gene'] == 'SP1').sum())} genes, significant at FDR<0.1: "
              f"{int((de['pval_adj'] < 0.1).sum())}")
    md.append("")
    md.append("## 1. Correlation of the predicted signature with the Nadig log2FC")
    md.append("")
    md.append("| line (predictor) | n_common | Pearson r | p | Pearson without SP1 | p | Spearman | Spearman without SP1 |")
    md.append("|---|---|---|---|---|---|---|---|")
    for _, r in df_corr.iterrows():
        md.append(
            f"| {r['line']} | {int(r['n_common'])} | {r['pearson_r']:.3f} | {r['pearson_p']:.2e} "
            f"| {r['pearson_r_noSP1']:.3f} | {r['pearson_p_noSP1']:.2e} "
            f"| {r['spearman_rho']:.3f} | {r['spearman_rho_noSP1']:.3f} |"
        )
    md.append("")
    md.append("## 2. Top-N down predicted ∩ Nadig down")
    md.append("")
    md.append("| line | top_n | overlap | expected | fold | p_hypergeom |")
    md.append("|---|---|---|---|---|---|")
    for _, r in df_top.iterrows():
        md.append(f"| {r['line']} | {int(r['top_n'])} | {int(r['overlap'])} | "
                  f"{r['expected_random']:.1f} | {r['fold_vs_random']:.2f} | "
                  f"{r['hypergeom_p_oneside']:.2e} |")
    md.append("")
    md.append("## 3. SP1 regulon enrichment among the Nadig downregulated genes (FDR<0.1, log2FC<0)")
    md.append("")
    md.append("| line | universe | regulon_size | down_obs | overlap | expected | fold | p_hypergeom |")
    md.append("|---|---|---|---|---|---|---|---|")
    for _, r in df_enr.iterrows():
        md.append(f"| {r['line']} | {int(r['universe'])} | {int(r['regulon_size'])} | "
                  f"{int(r['down_observed'])} | {int(r['overlap'])} | "
                  f"{r['expected_random']:.1f} | {r['fold_vs_random']:.2f} | "
                  f"{r['hypergeom_p_oneside']:.2e} |")
    md.append("")
    md.append("## Summary")
    md.append("")
    hepg2 = df_corr[df_corr["line"] == "HEPG2C3A"].iloc[0]
    hepg2_enr = df_enr[df_enr["line"] == "HEPG2C3A"].iloc[0]
    md.append(f"- HEPG2C3A (matched tissue) against Nadig HepG2: Pearson without SP1 = "
              f"**{hepg2['pearson_r_noSP1']:.3f}** (p={hepg2['pearson_p_noSP1']:.2e})")
    md.append(f"- HEPG2C3A regulon enrichment among the Nadig downregulated genes: fold={hepg2_enr['fold_vs_random']:.2f}, "
              f"p={hepg2_enr['hypergeom_p_oneside']:.2e}")
    md.append(f"- A549 (cross-tissue) without SP1: "
              f"Pearson={df_corr[df_corr['line']=='A549'].iloc[0]['pearson_r_noSP1']:.3f}")
    md.append(f"- PANC1 (cross-tissue) without SP1: "
              f"Pearson={df_corr[df_corr['line']=='PANC1'].iloc[0]['pearson_r_noSP1']:.3f}")
    md.append("")
    md.append("Caveat: only 78 SP1 KO cells in Nadig limit the statistical power. If HEPG2C3A "
              "does not outperform the cross-tissue A549 and PANC1 in this test, its SCENIC+ regulon does not "
              "capture a liver-specific SP1 signal.")
    with open(os.path.join(OUT_DIR, "crispr_nadig_hepg2_summary.md"), "w") as fh:
        fh.write("\n".join(md))
    print("\n=== SUMMARY ===")
    print("\n".join(md))


if __name__ == "__main__":
    main()
