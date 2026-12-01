"""Trivial reference and specificity tests of pilot 6, run locally.

Reads only files in the repository: the tables that script 13 writes to
results/trivial_references/, the GEARS predictions and the SCENIC+ predictions.
Evaluates the two tests with the constants in test_constants.py.

T1, trivial reference: Delta r = r(GEARS, KO_norm) - r(MB-train, KO_norm) with
a 95% CI from a bootstrap over genes, and a GEARS top-100 strictly larger than
the MB-train top-100.
T2, specificity: SP1 in the top 5% of the strong perturbations by raw and
centred similarity with the prediction.
Each test passes if it passes in the primary run and in at least 4 of the 5
seeds. KO_norm is the measured SP1 KO normalised for library size, and MB-train
is the mean response of the training perturbations of each run.

Also computed, outside the two tests: the sensitivity analyses, the
re-evaluation with KO_norm of pilots 3, 4 and 5, of the multi-seed criterion and
of the head-to-head, and the expression-detrended metrics. Each re-evaluated
figure is first recomputed with the unnormalised comparator (KO_pub) and checked
against the existing table in results/, and the script stops if it differs.

Writes:
  results/trivial_references/trivial_references.json
  results/trivial_references/comparator_summary.json
  results/trivial_references/mbtrain_vs_gwps_topk.csv
  results/gears_pilot/gears_vs_gwps_aligned_v3.csv
  results/gears_pilot/gears_vs_gwps_topk_v3.csv
  results/gears_multiseed/multiseed_vs_real_v3.csv
  results/scenicplus_k562_gwps/scenicplus_vs_gwps_aligned_v3.csv
  results/scenicplus_k562_gwps/scenicplus_vs_gwps_topk_v3.csv
  results/scenicplus_official/pilot3_vs_k562_aligned_v3.csv
  results/scenicplus_official/canonical_ground_truth_correlations_norm.tsv
  results/scenicplus_official/canonical_ground_truth_enrichment_norm.tsv
  and the same two _norm tables in each results/scenicplus_official/gbm_sensitivity/<setting>/
"""
import hashlib
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import hypergeom, norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import test_constants as PC  # noqa: E402
from overlap_utils import detrend, matched_null, overlap_test, top_down  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
TR = os.path.join(ROOT, "results", "trivial_references")
RUNS = ["published"] + [f"seed_{s}" for s in range(1, 6)]
PRED = {"published": "results/gears_pilot/sp1_ko_signature_gears.csv",
        **{f"seed_{s}": f"results/gears_multiseed/seed_{s}/sp1_ko_signature_gears.csv"
           for s in range(1, 6)}}
LINES3 = ["A549", "PANC1", "HEPG2C3A"]


def pcol(run):
    """Prediction column in the v3 table: the primary run keeps the v2 column name."""
    return "pred_delta" if run == "published" else f"pred_delta_{run}"
TOL = 1e-6
TOL_NADIG = 0.005   # the tolerance of 13_nadig_rank_correlation.py


def sha256_lf(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read().replace(b"\r\n", b"\n")).hexdigest()


def fisher_ci(r, n, k=0, conf=PC.CI_LEVEL):
    """Fisher CI. k is the number of partialled-out covariates (n - 3 - k)."""
    se = 1.0 / np.sqrt(n - 3 - k)
    z = np.arctanh(r)
    crit = norm.ppf(1 - (1 - conf) / 2)
    return float(np.tanh(z - crit * se)), float(np.tanh(z + crit * se))


def pearson(x, y):
    return float(stats.pearsonr(x, y)[0])


def check(name, ok, value, controls):
    controls[name] = {"ok": bool(ok), "value": value}
    print(f"  [{'OK' if ok else 'FAIL'}] {name}: {value}", flush=True)
    if not ok:
        raise SystemExit(f"Check failed: {name} = {value}")


# --- 0. Test constants -------------------------------------------------------------
CONSTANTS = {k: v for k, v in vars(PC).items() if k.isupper()}


# --- Bootstrap of Delta r ------------------------------------------------------------
def boot_delta_r(xg, xm, y, seed=PC.SEED_BOOT, B=PC.B_BOOT, chunk=500):
    """Delta r = r(xg, y) - r(xm, y) over resamples of genes with replacement."""
    rng = np.random.default_rng(seed)
    n = len(y)
    out = np.empty(B)

    def r_rows(a, b):
        a = a - a.mean(axis=1, keepdims=True)
        b = b - b.mean(axis=1, keepdims=True)
        return (a * b).sum(1) / np.sqrt((a * a).sum(1) * (b * b).sum(1))

    for start in range(0, B, chunk):
        m = min(chunk, B - start)
        idx = rng.integers(0, n, size=(m, n))
        yy = y[idx]
        out[start:start + m] = r_rows(xg[idx], yy) - r_rows(xm[idx], yy)
    return out


def mcnemar_exact(b, c):
    return 1.0 if b + c == 0 else float(stats.binomtest(b, b + c, 0.5).pvalue)


def rank_of_sp1(df, col):
    """Rank of SP1 among the rows of df by column col (1 = most similar).
    Ties count against SP1."""
    v = df.loc[df.is_sp1, col]
    assert len(v) == 1, "SP1 does not appear exactly once"
    r_sp1 = float(v.iloc[0])
    others = df.loc[~df.is_sp1, col].to_numpy()
    rank = 1 + int(np.sum(others >= r_sp1))
    return {"r_sp1": r_sp1, "rank": rank, "n": int(len(df)), "percentile": rank / len(df)}


def detrended(y, x, cov):
    """Pearson correlation of y and x after removing a polynomial in cov from both, with its CI."""
    ry = detrend(np.asarray(y, float), cov, PC.DETREND_DEGREE)
    rx = detrend(np.asarray(x, float), cov, PC.DETREND_DEGREE)
    r = pearson(ry, rx)
    lo, hi = fisher_ci(r, len(y), k=PC.DETREND_DEGREE)
    return {"r": r, "ci95": [lo, hi], "n": int(len(y))}


def decile_pools(cov_by_key):
    deciles = pd.qcut(cov_by_key.rank(method="first"), 10, labels=False)
    pools = {d: deciles[deciles == d].index.values for d in range(10)}
    return deciles, pools


def main():
    controls = {}
    print("[0] Constants", flush=True)
    if len(CONSTANTS) != 14:
        raise SystemExit(f"Unexpected test constants: {sorted(CONSTANTS)}")

    meta = json.load(open(os.path.join(TR, "run_metadata.json"), encoding="utf-8"))
    bad = [k for k, v in meta["controls"].items() if not v["ok"]]
    check("cluster controls", not bad and not meta["smoke"],
          {"failed": bad, "smoke": meta["smoke"], "job": meta["slurm_job_id"]}, controls)

    per_gene = pd.read_csv(os.path.join(TR, "k562_per_gene.csv"))
    gspace = pd.read_csv(os.path.join(TR, "gears_space_per_gene.csv"))
    spec = pd.read_csv(os.path.join(TR, "specificity_per_perturbation.csv.gz"))
    hepg2 = pd.read_csv(os.path.join(TR, "hepg2_per_gene.csv"))

    # --- 1. GEARS aligned table v3, by Ensembl ID ------------------------------------
    print("[1] GEARS aligned table v3", flush=True)
    pub = pd.read_csv(os.path.join(ROOT, PRED["published"]))
    gv3 = per_gene.rename(columns={"ko_sp1_pub": "real_log_pub", "ko_sp1_norm": "real_log_norm"}).merge(
        pub[["gene_ensg", "gene_symbol", "delta", "ctrl_mean"]].rename(columns={"delta": "pred_delta"}),
        left_on="ensg", right_on="gene_ensg", how="inner")
    for run in RUNS[1:]:
        s = pd.read_csv(os.path.join(ROOT, PRED[run]))[["gene_ensg", "delta"]]
        gv3 = gv3.merge(s.rename(columns={"delta": f"pred_delta_{run}"}), on="gene_ensg", how="left")
    gv3 = gv3.merge(gspace.drop(columns=["gene_symbol", "ctrl_mean"]), on="gene_ensg", how="left")
    v2 = pd.read_csv(os.path.join(ROOT, "results/gears_pilot/gears_vs_gwps_aligned_v2.csv"))
    d = gv3.set_index("ensg")["real_log_pub"].reindex(v2["ensg"]).to_numpy() - v2["real_log"].to_numpy()
    check("v3 reproduces the real_log of v2", len(gv3) == 4785 and np.nanmax(np.abs(d)) < TOL
          and gv3.notna().all().all(), {"n": len(gv3), "max_dif": float(np.nanmax(np.abs(d)))}, controls)
    gv3.to_csv(os.path.join(ROOT, "results/gears_pilot/gears_vs_gwps_aligned_v3.csv"),
               index=False, float_format="%.8g")
    g = gv3[gv3["ensg"] != PC.SP1_ENSG].copy()
    g["key"] = g["symbol"] + "|" + g["ensg"]          # ties broken by symbol, identity by Ensembl ID
    n_g = len(g)

    # --- 2. T1 -----------------------------------------------------------------------
    print("[2] T1, trivial reference", flush=True)
    y = g["real_log_norm"].to_numpy()
    K100 = set(top_down(g, "real_log_norm", "key", PC.K_TOP))
    t1 = {}
    for run in RUNS:
        xg = g[pcol(run)].to_numpy()
        xm = g[f"mbtrain_{run}"].to_numpy()
        r_g, r_m = pearson(xg, y), pearson(xm, y)
        dist = boot_delta_r(xg, xm, y)
        lo, hi = np.quantile(dist, [(1 - PC.CI_LEVEL) / 2, 1 - (1 - PC.CI_LEVEL) / 2])
        G100 = set(top_down(g, pcol(run), "key", PC.K_TOP))
        M100 = set(top_down(g, f"mbtrain_{run}", "key", PC.K_TOP))
        b, c = len((K100 & G100) - M100), len((K100 & M100) - G100)
        t1[run] = {
            "n": n_g, "r_gears": r_g, "r_mbtrain": r_m, "delta_r": r_g - r_m,
            "delta_r_ci95": [float(lo), float(hi)],
            "p_bootstrap_one_sided": float((1 + np.sum(dist <= 0)) / (PC.B_BOOT + 1)),
            "r_gears_mbtrain": pearson(xg, xm),
            "top100_gears": overlap_test(G100, K100, n_g), "top100_mbtrain": overlap_test(M100, K100, n_g),
            "mcnemar": {"gears_only": b, "mbtrain_only": c, "p": mcnemar_exact(b, c)},
        }
        t1[run]["passes"] = bool(lo > 0 and t1[run]["top100_gears"]["overlap"] > t1[run]["top100_mbtrain"]["overlap"])
        print(f"  {run:10s} r GEARS {r_g:+.4f}  r MB-train {r_m:+.4f}  Delta {r_g - r_m:+.4f} "
              f"[{lo:+.4f}, {hi:+.4f}]  top-100 {t1[run]['top100_gears']['overlap']} vs "
              f"{t1[run]['top100_mbtrain']['overlap']}  passes={t1[run]['passes']}", flush=True)

    # --- 3. T2 -----------------------------------------------------------------------
    print("[3] T2, specificity", flush=True)
    strong = spec[spec.strong].copy()
    check("strong perturbations in the table", len(strong) == 1962 and strong.is_sp1.sum() == 1,
          int(len(strong)), controls)
    t2 = {}
    for run in RUNS:
        raw = rank_of_sp1(strong, f"gears_{run}__norm__raw")
        cent = rank_of_sp1(strong, f"gears_{run}__norm__cent")
        t2[run] = {"raw": raw, "centred": cent,
                   "passes": bool(raw["percentile"] <= PC.SPEC_PERCENTILE and cent["percentile"] <= PC.SPEC_PERCENTILE)}
        print(f"  {run:10s} raw {raw['rank']}/{raw['n']} ({raw['percentile']:.3f})  "
              f"centred {cent['rank']}/{cent['n']} ({cent['percentile']:.3f})  passes={t2[run]['passes']}",
              flush=True)

    # --- 4. Verdict ------------------------------------------------------------------------
    def verdict(t):
        seeds = sum(t[r]["passes"] for r in RUNS[1:])
        return {"published": t["published"]["passes"], "seeds_passing": int(seeds),
                "passes": bool(t["published"]["passes"] and seeds >= PC.SEEDS_REQUIRED)}
    v1, v2_ = verdict(t1), verdict(t2)
    print(f"  T1 {v1}  T2 {v2_}", flush=True)

    # --- 5. Sensitivity analyses -------------------------------------------------------------
    print("[5] Sensitivity analyses", flush=True)
    sens = {"t1": {}, "t2": {}}
    y_pub = g["real_log_pub"].to_numpy()
    eb = -np.log10(g["ntc_mean_norm"].clip(lower=1e-4).to_numpy())
    for run in RUNS:
        xg = g[pcol(run)].to_numpy()
        sens["t1"][run] = {
            "ko_pub": {"r_gears": pearson(xg, y_pub), "r_mbtrain": pearson(g[f"mbtrain_{run}"], y_pub)},
            "mbgwps_all_norm": {"r_reference": pearson(g["mbgwps_all_norm"], y),
                                  "delta_r": pearson(xg, y) - pearson(g["mbgwps_all_norm"], y)},
            "mbgwps_strong_norm": {"r_reference": pearson(g["mbgwps_strong_norm"], y),
                                    "delta_r": pearson(xg, y) - pearson(g["mbgwps_strong_norm"], y)},
        }
    # EB predicts that the most expressed genes go down most: its top-100 down set
    # is the 100 most negative values of -log10 of the expression.
    sens["t1"]["eb"] = {"r_norm": pearson(eb, y), "r_pub": pearson(eb, y_pub),
                        "top100_norm": overlap_test(set(top_down(g.assign(e=eb), "e", "key", PC.K_TOP)),
                                                    K100, n_g)}
    for run in RUNS:
        sens["t2"][run] = {
            f"{scale}_{subset}": {"raw": rank_of_sp1(df, f"gears_{run}__{scale}__raw"),
                                  "centred": rank_of_sp1(df, f"gears_{run}__{scale}__cent")}
            for scale in ("norm", "pub", "z") for subset, df in (("strong", strong), ("all", spec))}
    sens["t2"]["references"] = {
        nm: {"raw": rank_of_sp1(strong, f"{nm}__norm__raw"), "centred": rank_of_sp1(strong, f"{nm}__norm__cent")}
        for nm in [f"mbtrain_{r}" for r in RUNS] + ["eb", "scenicplus"]}
    top_pub = strong.sort_values("gears_published__norm__raw", ascending=False).head(10)
    top_cen = strong.sort_values("gears_published__norm__cent", ascending=False).head(10)
    sens["t2"]["most_similar_published"] = {
        "raw": top_pub[["target_symbol", "gears_published__norm__raw"]].values.tolist(),
        "centred": top_cen[["target_symbol", "gears_published__norm__cent"]].values.tolist()}
    sens["external_validation"] = meta["controls"]["external_validation_pearson_with_z_sp1"]["value"]

    # --- 6. Re-evaluations with KO_norm -----------------------------------------------------
    print("[6] Re-evaluations", flush=True)
    reev = {}
    # 6a. Multi-seed robustness criterion, with the convention of script 11 (by
    # symbol, SP1 included).
    ref11 = gv3[["symbol", "real_log_pub", "real_log_norm"]].drop_duplicates("symbol")
    ms_pub = pd.read_csv(os.path.join(ROOT, "results/gears_multiseed/multiseed_vs_real.csv"))
    rows = []
    for s in range(1, 6):
        sig = pd.read_csv(os.path.join(ROOT, PRED[f"seed_{s}"])).rename(
            columns={"gene_symbol": "symbol", "delta": "pred_delta"}).drop_duplicates("symbol")
        m = ref11.merge(sig[["symbol", "pred_delta"]], on="symbol", how="inner")
        row = {"seed": s, "n": len(m)}
        for scale in ("pub", "norm"):
            row[f"r_{scale}"] = pearson(m.pred_delta, m[f"real_log_{scale}"])
            real_down = set(m.nsmallest(100, f"real_log_{scale}").symbol)
            pred_down = set(m.nsmallest(100, "pred_delta").symbol)
            ov = len(real_down & pred_down)
            row[f"top100_{scale}"] = ov
            row[f"top100_p_{scale}"] = float(hypergeom.sf(ov - 1, len(m), 100, 100))
        rows.append(row)
    ms = pd.DataFrame(rows)
    d = np.abs(ms["r_pub"].to_numpy() - ms_pub["pearson_r"].to_numpy()).max()
    check("published multi-seed reproduced", d < TOL and (ms["top100_pub"].to_numpy()
          == ms_pub["top100_down_overlap"].to_numpy()).all(), float(d), controls)
    reev["multiseed"] = {
        "per_seed": ms.to_dict(orient="records"),
        "criterion_met_norm": bool((ms["r_norm"] > 0.25).all() and (ms["top100_p_norm"] < 0.01).all()),
        "mean_r_norm": float(ms["r_norm"].mean()), "sd_r_norm": float(ms["r_norm"].std()),
        "r_range_norm": [float(ms["r_norm"].min()), float(ms["r_norm"].max())]}

    # 6b. Pilot 5, SCENIC+ K562, by symbol as in script 08.
    sym = per_gene[~per_gene["symbol"].duplicated(keep=False)].set_index("symbol")
    sc5 = pd.read_csv(os.path.join(ROOT, "results/scenicplus_k562_gwps/scenicplus_vs_gwps_aligned.csv"))
    sc5 = sc5.join(sym[["ko_sp1_pub", "ko_sp1_norm", "ntc_mean_norm"]], on="symbol")
    d = np.abs(sc5["ko_sp1_pub"] - sc5["real_log"]).max()
    check("pilot 5: real_log reproduced", d < TOL and sc5.notna().all().all(), float(d), controls)
    sc5 = sc5.rename(columns={"real_log": "real_log_published", "ko_sp1_pub": "real_log_pub",
                              "ko_sp1_norm": "real_log_norm"})
    sc5.drop(columns=["real_log_published"]).to_csv(
        os.path.join(ROOT, "results/scenicplus_k562_gwps/scenicplus_vs_gwps_aligned_v3.csv"),
        index=False, float_format="%.8g")
    s5 = sc5[sc5.symbol != "SP1"]
    reev["pilot5"] = {}
    for scale in ("pub", "norm"):
        col = f"real_log_{scale}"
        r_all = pearson(sc5.pred_delta, sc5[col])
        r_no, p_no = stats.pearsonr(s5.pred_delta, s5[col])
        rho_no, prho_no = stats.spearmanr(s5.pred_delta, s5[col])
        reev["pilot5"][scale] = {"r_with_sp1": r_all, "r_without_sp1": float(r_no), "p_without_sp1": float(p_no),
                                  "ci95_without_sp1": fisher_ci(float(r_no), len(s5)),
                                  "spearman_without_sp1": float(rho_no), "p_spearman_without_sp1": float(prho_no),
                                  "n_without_sp1": int(len(s5))}
    check("published pilot 5 reproduced (-0.043)", abs(reev["pilot5"]["pub"]["r_without_sp1"] + 0.04290400622626654) < TOL,
          reev["pilot5"]["pub"]["r_without_sp1"], controls)

    # 6c. Head-to-head: top-K of each method in its own universe, as in scripts 05 and 08.
    v2g = gv3.rename(columns={"pred_delta": "pred"})
    topk_pub = pd.read_csv(os.path.join(ROOT, "results/gears_pilot/gears_vs_gwps_topk_v2.csv"))
    topk_sc = pd.read_csv(os.path.join(ROOT, "results/scenicplus_k562_gwps/scenicplus_vs_gwps_topk.csv"))
    h2h = []
    for k in (50, 100, 200, 500):
        row = {"k": k}
        for name, df, pred_col in (("gears", v2g, "pred"), ("scenicplus", sc5, "pred_delta")):
            for scale in ("pub", "norm"):
                real = set(df.nsmallest(k, f"real_log_{scale}").symbol)
                pred = set(df.nsmallest(k, pred_col).symbol)
                ov = len(real & pred)
                exp = k * k / len(df)
                row[f"{name}_{scale}"] = {"overlap": ov, "expected": exp, "fold": ov / exp,
                                          "p": float(hypergeom.sf(ov - 1, len(df), k, k)), "n": int(len(df))}
        h2h.append(row)
        pub_g = topk_pub[(topk_pub.k == k) & (topk_pub.direction == "DOWN")].overlap.iloc[0]
        pub_s = topk_sc[topk_sc.k == k].down_overlap.iloc[0]
        check(f"published head-to-head reproduced (k = {k})",
              row["gears_pub"]["overlap"] == pub_g and row["scenicplus_pub"]["overlap"] == pub_s,
              [row["gears_pub"]["overlap"], row["scenicplus_pub"]["overlap"]], controls)
    reev["head_to_head"] = {"per_k": h2h,
                           "gears_beats_in_all_norm": bool(all(r["gears_norm"]["fold"] > r["scenicplus_norm"]["fold"]
                                                                  for r in h2h))}

    # 6d. Pilot 3: A549, PANC-1 and HepG2/C3A signatures against the K562 KO, by symbol,
    # with duplicated symbols averaged as in 12_canonical_ground_truth.py.
    obs = {sc_: per_gene.groupby("symbol")[f"ko_sp1_{sc_}"].mean() for sc_ in ("pub", "norm")}
    cov_k562 = np.log10(per_gene.groupby("symbol")["ntc_mean_norm"].mean().clip(lower=1e-4))
    pub3 = pd.read_csv(os.path.join(ROOT, "results/scenicplus_official/canonical_ground_truth_correlations.tsv"),
                       sep="\t")
    enr3 = pd.read_csv(os.path.join(ROOT, "results/scenicplus_official/canonical_ground_truth_enrichment.tsv"),
                       sep="\t")
    reev["pilot3"], long3 = {}, []
    for line in LINES3 + ["K562"]:
        sig = pd.read_csv(os.path.join(ROOT, f"results/scenicplus_official/{line}_signature.csv")).set_index("gene")["delta_mean"]
        common = obs["pub"].index.intersection(sig.index)
        no = [x for x in common if x != "SP1"]
        res = {"n": int(len(common)), "n_without_sp1": int(len(no))}
        for sc_ in ("pub", "norm"):
            r_no, p_no = stats.pearsonr(sig.loc[no], obs[sc_].loc[no])
            res[sc_] = {"r_without_sp1": float(r_no), "p_without_sp1": float(p_no), "ci95": fisher_ci(float(r_no), len(no)),
                        "spearman_without_sp1": float(stats.spearmanr(sig.loc[no], obs[sc_].loc[no])[0])}
            er = pd.read_csv(os.path.join(ROOT, f"results/scenicplus_official/eregulons_official_{line}.tsv"), sep="\t")
            reg = set(er[er["TF"] == "SP1"]["target"]) & set(obs[sc_].index)
            down = set(obs[sc_][obs[sc_] < -0.1].index)
            ov = len(reg & down)
            exp = len(reg) * len(down) / len(obs[sc_])
            res[sc_]["regulon"] = {"size": len(reg), "down": len(down),
                                   "fraction_down": len(down) / len(obs[sc_]), "overlap": ov,
                                   "fold": ov / exp, "p": float(1 - hypergeom(len(obs[sc_]), len(reg), len(down)).cdf(ov - 1))
                                   if ov > 0 else 1.0}
        prow = pub3[(pub3.line == line) & (pub3.ground_truth == "canonical")].iloc[0]
        erow = enr3[(enr3.line == line)].iloc[0]
        check(f"published pilot 3 reproduced ({line})",
              abs(res["pub"]["r_without_sp1"] - prow.pearson_r_noSP1) < TOL and res["n"] == prow.n_common
              and res["pub"]["regulon"]["overlap"] == erow.overlap,
              [res["pub"]["r_without_sp1"], res["pub"]["regulon"]["overlap"]], controls)
        res["detrended"] = {sc_: detrended(obs[sc_].loc[no], sig.loc[no], cov_k562.loc[no].to_numpy())
                                for sc_ in ("pub", "norm")}
        reev["pilot3"][line] = res
        long3.append(pd.DataFrame({"line": line, "symbol": no, "pred": sig.loc[no].to_numpy(),
                                   "real_log_pub": obs["pub"].loc[no].to_numpy(),
                                   "real_log_norm": obs["norm"].loc[no].to_numpy(),
                                   "log10_ntc_mean_norm": cov_k562.loc[no].to_numpy()}))
    pd.concat(long3).to_csv(os.path.join(ROOT, "results/scenicplus_official/pilot3_vs_k562_aligned_v3.csv"),
                            index=False, float_format="%.8g")

    # 6e. Pilot 4: Nadig HepG2, whose comparator is already normalised for library
    # size. Same DE and same matching as 13_nadig_rank_correlation.py, with the
    # HepG2 covariate.
    de = pd.read_csv(os.path.join(ROOT, "results/scenicplus_official/crispr_nadig_hepg2_de.tsv"), sep="\t")
    de = de.dropna(subset=["gene"]).sort_values("pval").drop_duplicates(subset=["gene"], keep="first")
    de = de.merge(hepg2[["ensg", "ntc_mean_norm"]], on="ensg", how="left").set_index("gene")
    pub4 = pd.read_csv(os.path.join(ROOT, "results/scenicplus_official/nadig_rank_correlations.tsv"), sep="\t")
    reev["pilot4"] = {}
    for line in LINES3:
        sig = pd.read_csv(os.path.join(ROOT, f"results/scenicplus_official/{line}_signature.csv")).set_index("gene")["delta_mean"]
        common = sig.index.intersection(de.index)
        no = [x for x in common if x != "SP1"]
        r_no = pearson(sig.loc[no], de.loc[no, "log2FC"])
        prow = pub4[pub4.line == line].iloc[0]
        # The DE table read here is written by 11_crispr_validation_nadig_hepg2.py, and
        # nadig_rank_correlations.tsv by 13_nadig_rank_correlation.py, which recomputes
        # the DE. The tolerance is the one script 13 applies to the same comparison.
        check(f"published pilot 4 reproduced ({line})",
              abs(r_no - prow.pearson_r_noSP1) < TOL_NADIG and len(common) == prow.n_common,
              {"r": r_no, "dif": abs(r_no - prow.pearson_r_noSP1)}, controls)
        cov = np.log10(de.loc[no, "ntc_mean_norm"].clip(lower=1e-4)).to_numpy()
        okc = np.isfinite(cov)
        reev["pilot4"][line] = {"r_without_sp1": r_no, "n_without_sp1": len(no),
                                 "detrended": detrended(de.loc[no, "log2FC"].to_numpy()[okc],
                                                            sig.loc[no].to_numpy()[okc], cov[okc]),
                                 "genes_without_covariate": int((~okc).sum())}

    # --- 7. GEARS and pilot 5 without the expression trend ---------------------------------
    print("[7] Without the expression trend", flush=True)
    cov_g = np.log10(g["ntc_mean_norm"].clip(lower=1e-4)).to_numpy()
    cov_ctrl = np.log10(g["ctrl_mean"].clip(lower=1e-4)).to_numpy()
    deciles, pools = decile_pools(pd.Series(cov_g, index=g["key"]))
    no_trend = {"gears": {}, "pilot5": {}}
    for run in RUNS:
        x = g[pcol(run)].to_numpy()
        G100 = set(top_down(g, pcol(run), "key", PC.K_TOP))
        no_trend["gears"][run] = {
            scale: {"pearson": detrended(g[f"real_log_{scale}"].to_numpy(), x, cov_g),
                    "pearson_cov_ctrl_mean_gears": detrended(g[f"real_log_{scale}"].to_numpy(), x, cov_ctrl),
                    "top100_matched_null": matched_null(
                        G100, set(top_down(g, f"real_log_{scale}", "key", PC.K_TOP)),
                        deciles, pools, PC.SEED_MATCHED, PC.B_MATCHED)}
            for scale in ("pub", "norm")}
    s5k = s5.assign(key=s5.symbol)
    cov5 = np.log10(s5k["ntc_mean_norm"].clip(lower=1e-4)).to_numpy()
    dec5, pools5 = decile_pools(pd.Series(cov5, index=s5k["key"]))
    P100 = set(top_down(s5k, "pred_delta", "key", PC.K_TOP))
    for scale in ("pub", "norm"):
        no_trend["pilot5"][scale] = {
            "pearson": detrended(s5k[f"real_log_{scale}"].to_numpy(), s5k.pred_delta.to_numpy(), cov5),
            "top100_matched_null": matched_null(P100, set(top_down(s5k, f"real_log_{scale}", "key", PC.K_TOP)),
                                                   dec5, pools5, PC.SEED_MATCHED, PC.B_MATCHED)}

    # Negative results of pilots 3 and 5 that turn positive once the expression trend
    # is removed: the pilot 3 lines, and pilot 5, whose detrended correlation with
    # KO_norm has a 95% CI entirely above zero. This part does not depend on the FDR
    # family, which is recomputed in multiplicity_and_ci.py.
    reev["negatives_positive_after_detrending"] = sorted(
        [ln for ln in LINES3 if reev["pilot3"][ln]["detrended"]["norm"]["ci95"][0] > 0]
        + (["pilot5"] if no_trend["pilot5"]["norm"]["pearson"]["ci95"][0] > 0 else []))

    # --- 8. Primary tables of the paper with the normalised comparator -------------------
    # Same format as the tables computed with the unnormalised comparator, so that
    # paper_statistics.py reads both in the same way. With a pseudocount of 0.01 on
    # the normalised means (the 0.01-pseudocount comparator, norm_eps001), it also
    # computes the pseudocount sensitivity analysis reported in Limitations.
    print("[8] Primary tables with KO_norm", flush=True)
    x_norm = 2.0 ** per_gene["ko_sp1_norm"] * (per_gene["ntc_mean_norm"] + 1) - 1
    per_gene["ko_sp1_norm_eps001"] = np.log2((x_norm.clip(lower=0) + 0.01) / (per_gene["ntc_mean_norm"] + 0.01))
    obs_gt = {gt: per_gene.groupby("symbol")[col].mean()
              for gt, col in (("norm", "ko_sp1_norm"), ("norm_eps001", "ko_sp1_norm_eps001"),
                              ("pub", "ko_sp1_pub"))}
    corr_rows, enr_rows = [], []
    for gt in ("norm", "norm_eps001"):
        ob = obs_gt[gt]
        for line in ["K562"] + LINES3:
            sig = pd.read_csv(os.path.join(ROOT, f"results/scenicplus_official/{line}_signature.csv")).set_index("gene")["delta_mean"]
            common = ob.index.intersection(sig.index)
            no = [x for x in common if x != "SP1"]
            r, pr = stats.pearsonr(sig.loc[common], ob.loc[common])
            rho, prho = stats.spearmanr(sig.loc[common], ob.loc[common])
            r2, pr2 = stats.pearsonr(sig.loc[no], ob.loc[no])
            rho2, prho2 = stats.spearmanr(sig.loc[no], ob.loc[no])
            lo, hi = fisher_ci(float(r2), len(no))
            slo, shi = fisher_ci(float(rho2), len(no))
            corr_rows.append({"line": line, "ground_truth": gt, "n_common": len(common), "n_noSP1": len(no),
                              "pearson_r": r, "pearson_p": pr, "spearman_rho": rho, "spearman_p": prho,
                              "pearson_r_noSP1": r2, "pearson_p_noSP1": pr2,
                              "pearson_ci_lo_noSP1": lo, "pearson_ci_hi_noSP1": hi,
                              "spearman_rho_noSP1": rho2, "spearman_p_noSP1": prho2,
                              "spearman_ci_lo_noSP1": slo, "spearman_ci_hi_noSP1": shi})
            er = pd.read_csv(os.path.join(ROOT, f"results/scenicplus_official/eregulons_official_{line}.tsv"), sep="\t")
            reg = set(er[er["TF"] == "SP1"]["target"]) & set(ob.index)
            down = set(ob[ob < -0.1].index)
            ov, M = len(reg & down), len(ob)
            exp = len(reg) * len(down) / M
            enr_rows.append({"regulon_size": len(reg), "down_observed": len(down), "overlap": ov,
                             "expected_random": exp, "fold_vs_random": ov / exp,
                             "hypergeom_p": float(1 - hypergeom(M, len(reg), len(down)).cdf(ov - 1)) if ov > 0 else 1.0,
                             "line": line, "ground_truth": gt, "down_threshold_log2fc": -0.1, "universe": M})
    # The n_estimators sweep of pilot 5 with the same comparator. Its signatures are in
    # the repository, and its eRegulon is the one in eregulons_official_K562.tsv.
    gbm_dir = os.path.join(ROOT, "results/scenicplus_official/gbm_sensitivity")
    er5 = pd.read_csv(os.path.join(ROOT, "results/scenicplus_official/eregulons_official_K562.tsv"), sep="\t")
    for nd in sorted(os.listdir(gbm_dir)):
        sp = os.path.join(gbm_dir, nd, "sp1_ko_signature_scenicplus_official.csv")
        if not os.path.exists(sp):
            continue
        sig = pd.read_csv(sp).set_index("gene")["delta_mean"]
        ob = obs_gt["norm"]
        common = ob.index.intersection(sig.index)
        no = [x for x in common if x != "SP1"]
        r2, pr2 = stats.pearsonr(sig.loc[no], ob.loc[no])
        rho2, prho2 = stats.spearmanr(sig.loc[no], ob.loc[no])
        pd.DataFrame([{"line": "K562", "ground_truth": "norm", "n_common": len(common), "n_noSP1": len(no),
                       "pearson_r_noSP1": r2, "pearson_p_noSP1": pr2,
                       "spearman_rho_noSP1": rho2, "spearman_p_noSP1": prho2}]).to_csv(
            os.path.join(gbm_dir, nd, "canonical_ground_truth_correlations_norm.tsv"), sep="\t", index=False)
        reg = set(er5[er5["TF"] == "SP1"]["target"]) & set(ob.index)
        down = set(ob[ob < -0.1].index)
        ov, M = len(reg & down), len(ob)
        pd.DataFrame([{"regulon_size": len(reg), "down_observed": len(down), "overlap": ov,
                       "expected_random": len(reg) * len(down) / M,
                       "fold_vs_random": ov / (len(reg) * len(down) / M), "line": "K562",
                       "ground_truth": "norm", "universe": M}]).to_csv(
            os.path.join(gbm_dir, nd, "canonical_ground_truth_enrichment_norm.tsv"), sep="\t", index=False)
    corr_df, enr_df = pd.DataFrame(corr_rows), pd.DataFrame(enr_rows)
    for line in ["K562"] + LINES3:
        a = corr_df[(corr_df.line == line) & (corr_df.ground_truth == "norm")].pearson_r_noSP1.iloc[0]
        b = reev["pilot3"][line]["norm"]["r_without_sp1"]
        check(f"norm table consistent with the reevaluation ({line})", abs(a - b) < 1e-12, float(a), controls)
    corr_df.to_csv(os.path.join(ROOT, "results/scenicplus_official/canonical_ground_truth_correlations_norm.tsv"),
                   sep="\t", index=False)
    enr_df.to_csv(os.path.join(ROOT, "results/scenicplus_official/canonical_ground_truth_enrichment_norm.tsv"),
                  sep="\t", index=False)

    def topk_sets(df, col, k, direction):
        if direction == "DOWN":
            return set(df.nsmallest(k, col).symbol)
        if direction == "UP":
            return set(df.nlargest(k, col).symbol)
        return set(df.assign(a=df[col].abs()).nlargest(k, "a").symbol)

    def topk_row(df, real_col, pred_col, k, direction):
        ov = len(topk_sets(df, real_col, k, direction) & topk_sets(df, pred_col, k, direction))
        exp = k * k / len(df)
        return {"k": k, "direction": direction, "overlap": ov, "expected": exp, "fold": ov / exp,
                "p": float(hypergeom.sf(ov - 1, len(df), k, k))}

    # GEARS top-K as in script 05 (symbols, SP1 included, k up to 1,000 and three directions).
    tk = {sc_: pd.DataFrame([topk_row(gv3, f"real_log_{sc_}", "pred_delta", k, d)
                             for k in (50, 100, 200, 500, 1000) for d in ("DOWN", "UP", "ABS")])
          for sc_ in ("pub", "norm")}
    check("published GEARS top-K reproduced (all three directions)",
          (tk["pub"]["overlap"].to_numpy() == topk_pub["overlap"].to_numpy()).all(),
          int((tk["pub"]["overlap"].to_numpy() != topk_pub["overlap"].to_numpy()).sum()), controls)
    tk["norm"].to_csv(os.path.join(ROOT, "results/gears_pilot/gears_vs_gwps_topk_v3.csv"), index=False)
    # The training mean with the same calculation, for the column of Table 4.
    # K = 100 is the value used in T1. The other three K values are post hoc and do
    # not enter either test.
    tk_mb = pd.DataFrame([topk_row(gv3, "real_log_norm", "mbtrain_published", k, "DOWN")
                          for k in (50, 100, 200, 500)])
    _mb100 = int(tk_mb.loc[tk_mb["k"] == 100, "overlap"].iloc[0])
    check("top-100 of the mean training response in Table 4 equal to that of T1",
          _mb100 == t1["published"]["top100_mbtrain"]["overlap"], _mb100, controls)
    tk_mb.to_csv(os.path.join(TR, "mbtrain_vs_gwps_topk.csv"), index=False)
    # SCENIC+ top-K in the wide format of scenicplus_vs_gwps_topk.csv.
    wide = {}
    for sc_ in ("pub", "norm"):
        rows_w = []
        for k in (50, 100, 200, 500):
            dn = topk_row(sc5, f"real_log_{sc_}", "pred_delta", k, "DOWN")
            up = topk_row(sc5, f"real_log_{sc_}", "pred_delta", k, "UP")
            rows_w.append({"k": k, "down_overlap": dn["overlap"], "down_fold": dn["fold"], "down_p": dn["p"],
                           "up_overlap": up["overlap"], "up_fold": up["fold"], "up_p": up["p"],
                           "expected": dn["expected"]})
        wide[sc_] = pd.DataFrame(rows_w)
    check("published SCENIC+ top-K reproduced",
          (wide["pub"][["down_overlap", "up_overlap"]].to_numpy() == topk_sc[["down_overlap", "up_overlap"]].to_numpy()).all(),
          wide["pub"]["down_overlap"].tolist(), controls)
    wide["norm"].to_csv(os.path.join(ROOT, "results/scenicplus_k562_gwps/scenicplus_vs_gwps_topk_v3.csv"), index=False)

    # Multi-seed with the convention of script 11 (by symbol, SP1 included) and KO_norm.
    ms_rows = []
    for s in range(1, 6):
        sig = pd.read_csv(os.path.join(ROOT, PRED[f"seed_{s}"])).rename(
            columns={"gene_symbol": "symbol", "delta": "pred_delta"}).drop_duplicates("symbol")
        m = ref11.merge(sig[["symbol", "pred_delta"]], on="symbol", how="inner")
        r, rp = stats.pearsonr(m.pred_delta, m.real_log_norm)
        rho = stats.spearmanr(m.pred_delta, m.real_log_norm)[0]
        ov = len(set(m.nsmallest(100, "real_log_norm").symbol) & set(m.nsmallest(100, "pred_delta").symbol))
        exp = 100 * 100 / len(m)
        ms_rows.append({"seed": s, "n": len(m), "pearson_r": r, "pearson_p": rp, "spearman_rho": rho,
                        "top100_down_overlap": ov, "top100_down_fold": ov / exp,
                        "top100_down_p": float(hypergeom.sf(ov - 1, len(m), 100, 100))})
    pd.DataFrame(ms_rows).to_csv(os.path.join(ROOT, "results/gears_multiseed/multiseed_vs_real_v3.csv"), index=False)

    # Summary of the comparator, for Methods and Limitations.
    sub = g.assign(a=g["real_log_norm"].abs()).nlargest(200, "a")
    common_gt = obs_gt["norm"].index.intersection(obs_gt["norm_eps001"].index)
    comparator = {
        "l_ref": meta["controls"]["l_ref"]["value"],
        "library_sp1_over_ref": meta["controls"]["library_sp1_over_ref"]["value"],
        "pearson_umi_row_sum": meta["controls"]["pearson_umi_row_sum_unfiltered"]["value"],
        "external_validation": sens["external_validation"],
        "eb": {"r_norm": sens["t1"]["eb"]["r_norm"], "r_pub": sens["t1"]["eb"]["r_pub"]},
        "sd": {gt: float(ob.std()) for gt, ob in obs_gt.items()},
        "n_genes": int(len(obs_gt["norm"])),
        "spearman_agreement_norm_eps001": float(stats.spearmanr(obs_gt["norm"].loc[common_gt],
                                                              obs_gt["norm_eps001"].loc[common_gt])[0]),
        "spearman_agreement_norm_pub": float(stats.spearmanr(obs_gt["norm"].loc[common_gt],
                                                           obs_gt["pub"].loc[common_gt])[0]),
        "fraction_below_minus_0_1": {gt: float((ob < -0.1).mean()) for gt, ob in obs_gt.items()},
        "sign_agreement_top200_norm": {
            "gears": float((np.sign(sub.real_log_norm) == np.sign(sub.pred_delta)).mean() * 100),
            "mbtrain": float((np.sign(sub.real_log_norm) == np.sign(sub.mbtrain_published)).mean() * 100)},
    }
    with open(os.path.join(TR, "comparator_summary.json"), "w", encoding="utf-8") as f:
        json.dump(comparator, f, ensure_ascii=False, indent=2)

    # --- 9. Primary-run prediction without sampling noise (post hoc, script 15) ---------------
    nf_path = os.path.join(TR, "gears_published_noisefree.csv")
    sp_path = os.path.join(TR, "specificity_noisefree.csv")
    if os.path.exists(nf_path) and os.path.exists(sp_path):
        print("[9] Sensitivity analysis without sampling noise (post hoc)", flush=True)
        meta15 = json.load(open(os.path.join(TR, "run_metadata_15.json"), encoding="utf-8"))
        bad15 = [k for k, v in meta15["controls"].items() if not v["ok"]]
        check("script 15 controls", not bad15, {"failed": bad15, "job": meta15["slurm_job_id"]}, controls)
        nf = pd.read_csv(nf_path)[["gene_ensg", "delta_noisefree", "delta_published"]]
        gn = g.merge(nf, on="gene_ensg", how="left")
        d = float(np.max(np.abs(gn["delta_published"] - gn["pred_delta"])))
        check("the published prediction of script 15 is the one in the repository", d < TOL, d, controls)
        xg, xm = gn["delta_noisefree"].to_numpy(), gn["mbtrain_published"].to_numpy()
        dist = boot_delta_r(xg, xm, gn["real_log_norm"].to_numpy())
        lo, hi = np.quantile(dist, [(1 - PC.CI_LEVEL) / 2, 1 - (1 - PC.CI_LEVEL) / 2])
        NF100 = set(top_down(gn, "delta_noisefree", "key", PC.K_TOP))
        spn = pd.read_csv(sp_path)
        sens["noisefree"] = {
            "post_hoc": True,
            "r": pearson(xg, gn["real_log_norm"]), "r_mbtrain": pearson(xm, gn["real_log_norm"]),
            "delta_r": pearson(xg, gn["real_log_norm"]) - pearson(xm, gn["real_log_norm"]),
            "delta_r_ci95": [float(lo), float(hi)],
            "p_bootstrap_one_sided": float((1 + np.sum(dist <= 0)) / (PC.B_BOOT + 1)),
            "r_with_ko_pub": pearson(xg, gn["real_log_pub"]),
            "r_with_mbtrain": pearson(xg, xm),
            "top100": overlap_test(NF100, K100, n_g),
            "top100_mbtrain": t1["published"]["top100_mbtrain"]["overlap"],
            "specificity": {"raw": rank_of_sp1(spn, "noisefree__norm__raw"),
                              "centred": rank_of_sp1(spn, "noisefree__norm__cent")},
            "noise": meta15["controls"]["sampling_noise"]["value"],
            "job": meta15["slurm_job_id"],
        }
        print(f"  without noise: r {sens['noisefree']['r']:+.4f} vs {sens['noisefree']['r_mbtrain']:+.4f}, "
              f"Delta [{lo:+.4f}, {hi:+.4f}], top-100 {sens['noisefree']['top100']['overlap']}, "
              f"SP1 {sens['noisefree']['specificity']['raw']['rank']} and "
              f"{sens['noisefree']['specificity']['centred']['rank']}", flush=True)

    # --- 10. Mean of the six runs (post hoc diagnostic, outside the tests) -----------------
    # Averaging the runs removes sampling noise and part of the training variation, so
    # the reference is the mean of the six MB-train vectors, built the same way. Without
    # the profiles of the strong perturbations there is no rank of SP1.
    print("[10] Mean of the six runs (post hoc)", flush=True)
    xe = np.mean([g[pcol(r)].to_numpy() for r in RUNS], axis=0)
    xme = np.mean([g[f"mbtrain_{r}"].to_numpy() for r in RUNS], axis=0)
    dist = boot_delta_r(xe, xme, y)
    lo, hi = np.quantile(dist, [(1 - PC.CI_LEVEL) / 2, 1 - (1 - PC.CI_LEVEL) / 2])
    ge = g.assign(mean_gears=xe, mean_mbtrain=xme)
    sens["six_run_mean"] = {
        "post_hoc": True, "reference": "mean of the six MB-train",
        "r": pearson(xe, y), "r_mbtrain": pearson(xme, y), "delta_r": pearson(xe, y) - pearson(xme, y),
        "delta_r_ci95": [float(lo), float(hi)],
        "p_bootstrap_one_sided": float((1 + np.sum(dist <= 0)) / (PC.B_BOOT + 1)),
        "r_with_mbtrain": pearson(xe, xme),
        "top100": overlap_test(set(top_down(ge, "mean_gears", "key", PC.K_TOP)), K100, n_g),
        "top100_mbtrain": overlap_test(set(top_down(ge, "mean_mbtrain", "key", PC.K_TOP)), K100, n_g),
        "r_min_among_mbtrain": float(np.corrcoef([g[f"mbtrain_{r}"].to_numpy() for r in RUNS]).min()),
    }
    _e = sens["six_run_mean"]
    print(f"  mean: r {_e['r']:+.4f} vs {_e['r_mbtrain']:+.4f}, Delta [{lo:+.4f}, {hi:+.4f}], "
          f"top-100 {_e['top100']['overlap']} vs {_e['top100_mbtrain']['overlap']}", flush=True)

    out = {
        "description": "Trivial reference and specificity tests of pilot 6.",
        "constants": CONSTANTS,
        "cluster": {k: meta[k] for k in ("slurm_job_id", "start_utc", "end_utc", "packages")},
        # run_metadata.json is left out: its cluster paths are anonymised as
        # placeholders such as $STORE2, and its checks are already verified in section 0.
        "inputs_sha256_lf": {os.path.relpath(p, ROOT).replace(os.sep, "/"): sha256_lf(p) for p in
                               [os.path.join(TR, f) for f in ("k562_per_gene.csv", "gears_space_per_gene.csv",
                                                               "hepg2_per_gene.csv")]
                               + [os.path.join(ROOT, PRED[r]) for r in RUNS]},
        "controls": controls,
        "t1": t1, "t2": t2,
        "verdict": {"t1": v1, "t2": v2_},
        "sensitivities": sens, "reevaluations": reev, "detrended": no_trend,
    }
    with open(os.path.join(TR, "trivial_references.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2, default=float)
    print(f"[end] T1 passes: {v1['passes']}. T2 passes: {v2_['passes']}.", flush=True)


if __name__ == "__main__":
    main()
