"""Trivial references and specificity of pilot 6, cluster part.

Computes on CESGA everything that needs the Replogle GWPS pseudo-bulk, the GEARS
training data or the Nadig h5ad, and writes compact tables that script 14
evaluates locally. Nothing is decided here: no Delta r and no rank is computed.

Comparators, for each row p of the bulk and with a pseudocount of 1:
  KO_pub   log2(X_p + 1) - log2(X_NTC + 1), unnormalised
  KO_norm  the same after scaling each row to the median library size of the
           585 NTC rows, the primary comparator
  Z        Replogle's own normalised bulk, only as a sensitivity analysis

Outputs in OUT_DIR:
  k562_per_gene.csv                  8,248 genes: NTC means, SP1 KO on the
                                     three scales and screen means
  gears_space_per_gene.csv           ctrl_mean and MB-train of the six runs
  training_conditions.csv            partition of each condition in each run
  specificity_per_perturbation.csv.gz
                                     raw and centred Pearson correlation of each
                                     vector with each perturbation, on the three
                                     scales
  hepg2_per_gene.csv                 normalised mean of the Nadig HepG2 NTC cells
  run_metadata.json                  provenance of the run
And in DERIVED_DIR, the profiles of the strong perturbations on the three scales.

MB-train is the mean response of the training perturbations of each run.

Usage: python 13_trivial_references_and_specificity.py [--smoke]
  --smoke  200 perturbations plus SP1, without Nadig or MD5 of the large files
"""
import argparse
import hashlib
import json
import os
import pickle
import platform
import socket
import sys
from datetime import datetime, timezone
from importlib import metadata

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from test_constants import (PSEUDOCOUNT, SP1_ENSG, STRONG_AD_MIN,  # noqa: E402
                                 STRONG_CELLS_MIN, STRONG_FOLD_MAX)

STORE2 = os.environ.get("STORE2", "/path/to/STORE2")
INPUTS = os.environ.get("TRIVIAL_INPUTS", f"{STORE2}/grn_limits/inputs")
REPLOGLE = f"{STORE2}/crispr-validation/replogle_k562_gwps"
GWPS_BULK = os.environ.get("GWPS_BULK", f"{REPLOGLE}/K562_gwps_raw_bulk_01.h5ad")
GWPS_NORM_BULK = os.environ.get("GWPS_NORM_BULK", f"{REPLOGLE}/K562_gwps_normalized_bulk_01.h5ad")
GEARS_DIR = f"{INPUTS}/gears-data/replogle_k562_essential"
GEARS_PROCESSED = os.environ.get("GEARS_PROCESSED", f"{GEARS_DIR}/perturb_processed.h5ad")
SPLITS_DIR = f"{GEARS_DIR}/splits"
NADIG = os.environ.get("NADIG_HEPG2", f"{STORE2}/crispr-validation/nadig_jurkat_hepg2/"
                                      "GSE264667_hepg2_raw_singlecell_01.h5ad")
GEARS_ALIGNED = f"{INPUTS}/gears_pilot/gears_vs_gwps_aligned_v2.csv"
SCENIC_ALIGNED = f"{INPUTS}/repo/scenicplus_vs_gwps_aligned.csv"
OUT_DIR = os.environ.get("TRIVIAL_OUT_DIR", f"{STORE2}/grn_limits/results/trivial_references")
DERIVED_DIR = os.environ.get("TRIVIAL_DERIVED_DIR", f"{STORE2}/grn_limits/derived")

# Run -> (prediction, split). "published" is the primary run of the paper and
# seed_1 to seed_5 are the five seeded replicates.
RUNS = {"published": ("gears_pilot/sp1_ko_signature_gears.csv",
                      "replogle_k562_essential_simulation_20260422_0.75.pkl")}
for _s in range(1, 6):
    RUNS[f"seed_{_s}"] = (f"gears_multiseed/seed_{_s}/sp1_ko_signature_gears.csv",
                          f"replogle_k562_essential_simulation_{_s}_0.75.pkl")

# Expected counts: if they do not match, the inputs are not the ones used.
EXPECTED = {"n_rows": 11258, "n_ntc": 585, "n_genes": 8248, "n_train": 734,
            "n_aligned_gears": 4785, "n_aligned_scenic": 3003, "n_strong": 1962}
TOL_KO_PUB = 1e-6
TOL_CTRL = 1e-5


# --- Pure statistics (no cluster dependencies, can be tested locally) -----------
def corr_many(V, k):
    """Pearson correlation of each row of V (m, g) with the vector k (g,)."""
    Vc = V - V.mean(axis=1, keepdims=True)
    kc = k - k.mean()
    return (Vc @ kc) / np.sqrt((Vc ** 2).sum(axis=1) * (kc @ kc))


def partial_many(V, k, c):
    """Partial correlation of each row of V with k, controlling for c."""
    r_vk = corr_many(V, k)
    r_vc = corr_many(V, c)
    r_kc = corr_many(k[None, :], c)[0]
    return (r_vk - r_vc * r_kc) / np.sqrt((1 - r_vc ** 2) * (1 - r_kc ** 2))


def similarity_table(K, vectors, pos, target_pos, strong):
    """Raw and centred Pearson correlation of each vector with each row of K.

    K          (n, G) profiles, one row per perturbation
    vectors    (m, len(pos)) predictors over the columns pos of K
    pos        positions of K that make up the universe (SP1 already removed)
    target_pos position in K of the target gene of each row, or -1
    strong     mask of the rows that make up the centroid (SP1 already removed)

    The centroid of each row is the mean of the strong rows excluding itself. The
    target gene of each row is removed from its three correlations.
    """
    n = K.shape[0]
    S = K[strong].sum(axis=0, dtype=np.float64)
    n_s = int(strong.sum())
    where = np.full(K.shape[1], -1, dtype=np.int64)
    where[pos] = np.arange(len(pos))
    raw = np.empty((vectors.shape[0], n))
    cent = np.empty((vectors.shape[0], n))
    full = np.ones(len(pos), dtype=bool)
    for p in range(n):
        own = bool(strong[p])
        c = (S - K[p] * own) / (n_s - own)
        keep = full
        q = where[target_pos[p]] if target_pos[p] >= 0 else -1
        if q >= 0:
            keep = full.copy()
            keep[q] = False
        k = K[p, pos][keep].astype(np.float64)
        cc = c[pos][keep]
        V = vectors[:, keep]
        raw[:, p] = corr_many(V, k)
        cent[:, p] = partial_many(V, k, cc)
    return raw, cent


def file_digest(path, algo="md5", text=False):
    """Hash of the file. With text=True the CR is removed, so that a CSV checked
    out on Windows with core.autocrlf gives the same hash as on the cluster."""
    h = hashlib.new(algo)
    if text:
        with open(path, "rb") as f:
            h.update(f.read().replace(b"\r\n", b"\n"))
        return h.hexdigest()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


# --- Loading -----------------------------------------------------------------
def load_bulk(path):
    import anndata
    a = anndata.read_h5ad(path)
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    return a.obs.copy(), a.var.copy(), np.asarray(X, dtype=np.float32)


def log2fc_rows(X, ntc_mask):
    """log2(X_p + 1) - log2(X_NTC + 1) with the same float32 arithmetic as script 05."""
    x_ntc = X[ntc_mask].mean(axis=0)
    return np.log2(X + PSEUDOCOUNT) - np.log2(x_ntc + PSEUDOCOUNT), x_ntc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    t_start = datetime.now(timezone.utc)
    out_dir = os.path.join(OUT_DIR, "smoke") if args.smoke else OUT_DIR
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(DERIVED_DIR, exist_ok=True)
    controls = {}

    def check(name, ok, value):
        controls[name] = {"ok": bool(ok), "value": value}
        print(f"  [{'OK' if ok else 'FAIL'}] {name}: {value}", flush=True)
        if not ok:
            raise SystemExit(f"Check failed: {name} = {value}")

    # 1. Raw bulk ---------------------------------------------------------------
    print(f"[1] Raw bulk: {GWPS_BULK}", flush=True)
    obs, var, X = load_bulk(GWPS_BULK)
    rows = obs.index.astype(str).to_numpy()
    ensg = var.index.astype(str).to_numpy()
    symbol = var["gene_name"].astype(str).to_numpy()
    ntc = np.char.find(rows.astype(str), "non-targeting") >= 0
    sp1_rows = np.where(np.char.find(rows.astype(str), "_SP1_") >= 0)[0]
    check("rows", X.shape[0] == EXPECTED["n_rows"], X.shape[0])
    check("genes", X.shape[1] == EXPECTED["n_genes"], X.shape[1])
    check("NTC rows", ntc.sum() == EXPECTED["n_ntc"], int(ntc.sum()))
    check("one SP1 row", len(sp1_rows) == 1, rows[sp1_rows].tolist())
    sp1 = int(sp1_rows[0])
    lib = X.sum(axis=1, dtype=np.float64)
    # Scale check: a bulk normalised for sequencing depth would have a constant
    # row sum, so the row sums of the raw bulk must vary (CV > 0.01). The Pearson
    # correlation of the row sum with UMI_count_unfiltered is stored for
    # information only, because that field counts unfiltered cells and all genes.
    cv_lib = float(lib.std() / lib.mean())
    r_lib = float(np.corrcoef(lib, obs["UMI_count_unfiltered"].to_numpy())[0, 1])
    controls["pearson_umi_row_sum_unfiltered"] = {"ok": True, "value": r_lib}
    check("raw scale: CV of the row sum > 0.01", cv_lib > 0.01, cv_lib)

    # 2. KO_pub, checked against real_log of the GEARS and SCENIC+ tables -------
    print("[2] KO_pub", flush=True)
    ko_pub, x_ntc = log2fc_rows(X, ntc)
    pub = pd.read_csv(GEARS_ALIGNED)
    pub_sp1 = pd.Series(ko_pub[sp1], index=ensg).reindex(pub["ensg"].astype(str))
    d = float(np.nanmax(np.abs(pub_sp1.to_numpy() - pub["real_log"].to_numpy())))
    check("KO_pub reproduces the real_log of GEARS (4,785 genes)",
          d < TOL_KO_PUB and pub_sp1.notna().all() and len(pub) == EXPECTED["n_aligned_gears"], d)
    sym_unique = pd.Series(symbol).duplicated(keep=False).to_numpy()
    by_symbol = pd.Series(ko_pub[sp1][~sym_unique], index=symbol[~sym_unique])
    scen = pd.read_csv(SCENIC_ALIGNED)
    sc_sp1 = by_symbol.reindex(scen["symbol"].astype(str))
    d = float(np.nanmax(np.abs(sc_sp1.to_numpy() - scen["real_log"].to_numpy())))
    check("KO_pub reproduces the real_log of SCENIC+ (3,003 genes)",
          d < TOL_KO_PUB and sc_sp1.notna().all() and len(scen) == EXPECTED["n_aligned_scenic"], d)

    # 3. KO_norm ----------------------------------------------------------------
    print("[3] KO_norm", flush=True)
    l_ref = float(np.median(lib[ntc]))
    Xn = (X.astype(np.float64) * (l_ref / lib)[:, None])
    ko_norm, x_ntc_n = log2fc_rows(Xn, ntc)
    ko_norm = ko_norm.astype(np.float32)
    del Xn
    controls["l_ref"] = {"ok": True, "value": l_ref}
    controls["library_sp1_over_ref"] = {"ok": True, "value": float(lib[sp1] / l_ref)}
    print(f"  L_ref = {l_ref:.1f}, L_SP1 / L_ref = {lib[sp1] / l_ref:.4f}", flush=True)

    # 4. Strong set ------------------------------------------------------------
    fold = obs["fold_expr"].to_numpy(dtype=float)
    strong_all = (~ntc & (obs["anderson_darling_counts"].to_numpy() >= STRONG_AD_MIN)
                  & (obs["num_cells_filtered"].to_numpy() >= STRONG_CELLS_MIN)
                  & ((fold <= STRONG_FOLD_MAX) | np.isnan(fold)))
    check("strong set", strong_all.sum() == EXPECTED["n_strong"], int(strong_all.sum()))
    check("SP1 in the strong set", bool(strong_all[sp1]), bool(strong_all[sp1]))

    # 5. Replogle normalised bulk -----------------------------------------------
    print(f"[5] Normalised bulk: {GWPS_NORM_BULK}", flush=True)
    obs_z, var_z, Z = load_bulk(GWPS_NORM_BULK)
    same_rows = set(obs_z.index.astype(str)) == set(rows)
    same_genes = set(var_z.index.astype(str)) == set(ensg)
    check("normalised bulk with the same rows and genes", same_rows and same_genes,
          {"rows": bool(same_rows), "genes": bool(same_genes)})
    Z = pd.DataFrame(Z, index=obs_z.index.astype(str), columns=var_z.index.astype(str)).reindex(
        index=rows, columns=ensg).to_numpy(np.float32)
    # An undefined z (gene without variance in the controls) counts as no change.
    n_nonfinite = int((~np.isfinite(Z)).sum())
    controls["nonfinite_z_set_to_zero"] = {"ok": True, "value": n_nonfinite}
    Z[~np.isfinite(Z)] = 0.0

    # 6. GEARS training data and MB-train ----------------------------------------
    print(f"[6] GEARS: {GEARS_PROCESSED}", flush=True)
    import anndata
    import scipy.sparse as sp
    g = anndata.read_h5ad(GEARS_PROCESSED)
    cond = g.obs["condition"].astype(str).to_numpy()
    g_ensg = np.asarray(g.var_names.astype(str))
    g_symbol = (g.var["gene_name"].astype(str).to_numpy() if "gene_name" in g.var.columns else g_ensg)
    Xg = g.X
    ctrl_mask = cond == "ctrl"
    X_ctrl = Xg[ctrl_mask]
    ctrl_mean = (np.asarray(X_ctrl.mean(axis=0)).flatten() if sp.issparse(X_ctrl)
                 else np.asarray(X_ctrl).mean(axis=0))
    conds, inv = np.unique(cond, return_inverse=True)
    G = sp.csr_matrix((np.ones(len(cond)), (inv, np.arange(len(cond)))), shape=(len(conds), len(cond)))
    sums = G @ Xg
    sums = sums.toarray() if sp.issparse(sums) else np.asarray(sums)
    cond_means = sums / np.bincount(inv)[:, None]
    cond_index = {c: i for i, c in enumerate(conds)}

    preds, mbtrain, split_rows = {}, {}, []
    for run, (pred_rel, split_name) in RUNS.items():
        sig = pd.read_csv(os.path.join(INPUTS, pred_rel)).set_index("gene_ensg")
        sig = sig.reindex(g_ensg)
        dctrl = float(np.nanmax(np.abs(sig["ctrl_mean"].to_numpy() - ctrl_mean)))
        check(f"ctrl_mean reproduced ({run})", dctrl < TOL_CTRL and sig["ctrl_mean"].notna().all(), dctrl)
        preds[run] = sig["delta"].to_numpy(dtype=np.float64)
        with open(os.path.join(SPLITS_DIR, split_name), "rb") as f:
            split = pickle.load(f)
        train = list(split["train"])
        check(f"training conditions ({run})",
              len(train) == EXPECTED["n_train"] and all(c in cond_index for c in train), len(train))
        idx = [cond_index[c] for c in train]
        mbtrain[run] = cond_means[idx].mean(axis=0) - ctrl_mean
        for part, names in split.items():
            split_rows += [{"run": run, "condition": c, "set": part} for c in names]

    pd.DataFrame({"gene_ensg": g_ensg, "gene_symbol": g_symbol, "ctrl_mean": ctrl_mean,
                  **{f"mbtrain_{r}": v for r, v in mbtrain.items()}}).to_csv(
        os.path.join(out_dir, "gears_space_per_gene.csv"), index=False)
    pd.DataFrame(split_rows).to_csv(os.path.join(out_dir, "training_conditions.csv"), index=False)

    # 7. Universes and vectors --------------------------------------------------
    print("[7] Universes", flush=True)
    pos_of = {e: i for i, e in enumerate(ensg)}
    in_gwps = np.array([e in pos_of for e in g_ensg])
    check("GEARS genes in GWPS by Ensembl", in_gwps.sum() == EXPECTED["n_aligned_gears"], int(in_gwps.sum()))
    keep_g = in_gwps & (g_ensg != SP1_ENSG)
    pos_G = np.array([pos_of[e] for e in g_ensg[keep_g]])
    eb = -np.log10(np.clip(x_ntc_n[pos_G].astype(np.float64), 1e-4, None))
    names_G = ([f"gears_{r}" for r in RUNS] + [f"mbtrain_{r}" for r in RUNS] + ["eb"])
    V_G = np.vstack([preds[r][keep_g] for r in RUNS] + [mbtrain[r][keep_g] for r in RUNS] + [eb])

    sym_pos = pd.Series(np.arange(len(symbol))[~sym_unique], index=symbol[~sym_unique])
    scen = scen[scen["symbol"].astype(str) != "SP1"]
    pos_S = sym_pos.reindex(scen["symbol"].astype(str)).to_numpy().astype(int)
    V_S = scen["pred_delta"].to_numpy(dtype=np.float64)[None, :]

    target = np.array([r.rsplit("_", 1)[-1] for r in rows])
    target_pos = np.array([pos_of.get(t, -1) for t in target])
    pert = np.where(~ntc)[0]
    if args.smoke:
        pert = np.unique(np.concatenate([pert[:200], [sp1]]))
    strong_c = strong_all & (np.arange(len(rows)) != sp1)

    # 8. Specificity --------------------------------------------------------------
    table = pd.DataFrame({
        "row": rows[pert], "target_ensg": target[pert],
        "target_symbol": [r.split("_")[1] if r.count("_") >= 3 else "" for r in rows[pert]],
        "is_sp1": pert == sp1, "strong": strong_all[pert],
        "ad_counts": obs["anderson_darling_counts"].to_numpy()[pert],
        "n_cells": obs["num_cells_filtered"].to_numpy()[pert],
        "fold_expr": fold[pert], "library_size": lib[pert]})
    for scale, K in [("norm", ko_norm), ("pub", ko_pub), ("z", Z)]:
        print(f"[8] Specificity, scale {scale}", flush=True)
        Kp = K[pert]
        raw, cent = similarity_table(Kp, V_G, pos_G, target_pos[pert], strong_c[pert])
        for i, nm in enumerate(names_G):
            table[f"{nm}__{scale}__raw"] = raw[i]
            table[f"{nm}__{scale}__cent"] = cent[i]
        raw, cent = similarity_table(Kp, V_S, pos_S, target_pos[pert], strong_c[pert])
        table[f"scenicplus__{scale}__raw"] = raw[0]
        table[f"scenicplus__{scale}__cent"] = cent[0]
    table.to_csv(os.path.join(out_dir, "specificity_per_perturbation.csv.gz"), index=False,
                 float_format="%.7g", compression="gzip")

    # 9. Per-gene K562 table -------------------------------------------------------
    nonsp1 = ~ntc & (np.arange(len(rows)) != sp1)
    per_gene = pd.DataFrame({
        "ensg": ensg, "symbol": symbol, "ntc_mean_raw": x_ntc, "ntc_mean_norm": x_ntc_n,
        "ko_sp1_pub": ko_pub[sp1], "ko_sp1_norm": ko_norm[sp1], "z_sp1": Z[sp1],
        "mbgwps_all_pub": ko_pub[nonsp1].mean(axis=0, dtype=np.float64),
        "mbgwps_all_norm": ko_norm[nonsp1].mean(axis=0, dtype=np.float64),
        "mbgwps_strong_pub": ko_pub[strong_c].mean(axis=0, dtype=np.float64),
        "mbgwps_strong_norm": ko_norm[strong_c].mean(axis=0, dtype=np.float64),
        "mbgwps_strong_z": Z[strong_c].mean(axis=0, dtype=np.float64)})
    per_gene.to_csv(os.path.join(out_dir, "k562_per_gene.csv"), index=False, float_format="%.8g")
    keep_all = ensg != SP1_ENSG
    ext = {sc_name: {"all_genes": float(np.corrcoef(v[keep_all], Z[sp1][keep_all])[0, 1]),
                     "gears_universe": float(np.corrcoef(v[pos_G], Z[sp1][pos_G])[0, 1])}
           for sc_name, v in [("norm", ko_norm[sp1]), ("pub", ko_pub[sp1])]}
    controls["external_validation_pearson_with_z_sp1"] = {"ok": True, "value": ext}
    print(f"  Pearson of the SP1 KO with the Replogle normalised profile: {ext}", flush=True)
    if not args.smoke:
        np.savez_compressed(os.path.join(DERIVED_DIR, "strong_profiles.npz"),
                            rows=rows[strong_all], ensg=ensg, ko_norm=ko_norm[strong_all],
                            ko_pub=ko_pub[strong_all], z=Z[strong_all])

    # 10. Nadig HepG2 ------------------------------------------------------------------
    if not args.smoke:
        print(f"[10] Nadig HepG2: {NADIG}", flush=True)
        import scanpy as sc
        h = sc.read_h5ad(NADIG)
        nt = h[h.obs["gene"] == "non-targeting"].copy()
        del h
        sc.pp.normalize_total(nt, target_sum=1e4)
        m = np.asarray(nt.X.mean(axis=0)).flatten()
        pd.DataFrame({"ensg": nt.var_names.astype(str),
                      "symbol": nt.var["gene_name"].astype(str).to_numpy(),
                      "ntc_mean_norm": m}).to_csv(os.path.join(out_dir, "hepg2_per_gene.csv"),
                                                  index=False, float_format="%.8g")
        controls["ntc_cells_hepg2"] = {"ok": True, "value": int(nt.n_obs)}
        print(f"  HepG2 NTC: {nt.n_obs} cells", flush=True)

    # 11. Run metadata -----------------------------------------------------------------
    here = os.path.dirname(os.path.abspath(__file__))
    big = [GWPS_BULK, GWPS_NORM_BULK, GEARS_PROCESSED] + ([] if args.smoke else [NADIG])
    small = [GEARS_ALIGNED, SCENIC_ALIGNED] + [os.path.join(INPUTS, p) for p, _ in RUNS.values()] \
        + [os.path.join(SPLITS_DIR, s) for _, s in RUNS.values()]
    pkgs = {}
    for p in ["numpy", "pandas", "scipy", "anndata", "scanpy", "h5py"]:
        try:
            pkgs[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            pkgs[p] = None
    meta = {
        "script": os.path.basename(__file__),
        "script_sha256_lf": file_digest(__file__, "sha256", text=True),
        "test_constants_sha256_lf": file_digest(os.path.join(here, "test_constants.py"), "sha256", text=True),
        "git_commit": os.environ.get("GIT_COMMIT"), "git_dirty": os.environ.get("GIT_DIRTY"),
        "smoke": args.smoke, "host": socket.gethostname(), "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "slurm_partition": os.environ.get("SLURM_JOB_PARTITION"),
        "python": platform.python_version(), "packages": pkgs,
        "start_utc": t_start.isoformat(), "end_utc": datetime.now(timezone.utc).isoformat(),
        "large_inputs": {p: {"bytes": os.path.getsize(p), "md5": None if args.smoke else file_digest(p)}
                             for p in big},
        "small_inputs_sha256_lf": {p: file_digest(p, "sha256", text=True) for p in small},
        "parameters": {"pseudocount": PSEUDOCOUNT, "strong_ad_min": STRONG_AD_MIN,
                       "strong_cells_min": STRONG_CELLS_MIN, "strong_fold_max": STRONG_FOLD_MAX,
                       "n_perturbations_table": int(len(pert))},
        "controls": controls,
        "vectors": names_G + ["scenicplus"],
    }
    meta["outputs_sha256"] = {f: file_digest(os.path.join(out_dir, f), "sha256")
                              for f in sorted(os.listdir(out_dir)) if os.path.isfile(os.path.join(out_dir, f))
                              and f != "run_metadata.json"}
    with open(os.path.join(out_dir, "run_metadata.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, ensure_ascii=False, indent=2)
    print(f"[end] {out_dir}", flush=True)


if __name__ == "__main__":
    main()
