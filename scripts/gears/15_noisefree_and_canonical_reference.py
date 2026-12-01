"""Two post hoc sensitivity analyses of pilot 6, cluster part.

Neither enters the two tests.

1. Prediction without sampling noise. predict() in GEARS 0.1.2 averages 300
   control cells drawn at random with replacement (gears/utils.py:474), and the
   delta of 02_train_predict_sp1.py subtracts the mean of all control cells.
   This script loads the checkpoint of the primary run and repeats the same
   operation over all control cells, so the delta is the expectation of the
   primary-run prediction without that noise. Check: the difference between the
   primary-run prediction and the new one must have the size expected from
   sampling 300 cells.
2. Trivial reference for the canonical targets (Table 5). The top-200 by
   absolute value of the training mean against the four collections, with the
   same universe of 20,000 genes and the same file parsing as
   03_overlap_test_gears.py. Check: the top-200 of the primary-run prediction
   reproduces the overlaps of Table 5.

Reads from STORE2 the checkpoint, the GEARS data, the snapshot of the
collections and the profiles of the strong perturbations written by script 13.
Writes to OUT_DIR:
  gears_published_noisefree.csv
  specificity_noisefree.csv
  canonical_trivial_reference.tsv
  run_metadata_15.json
"""
import hashlib
import importlib.util
import json
import os
import platform
import socket
import sys
from datetime import datetime, timezone
from importlib import metadata

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from test_constants import SP1_ENSG  # noqa: E402

STORE2 = os.environ.get("STORE2", "/path/to/STORE2")
BASE = f"{STORE2}/grn_limits"
INPUTS = f"{BASE}/inputs"
DATA_DIR = f"{INPUTS}/gears-data"
DATASET_PATH = f"{DATA_DIR}/replogle_k562_essential"
CKPT = f"{INPUTS}/gears_pilot/model_checkpoint"
PUBLISHED = f"{INPUTS}/gears_pilot/sp1_ko_signature_gears.csv"
SNAPSHOT = f"{BASE}/canonical_snapshot_2026-04-22"
OUT_DIR = os.environ.get("TRIVIAL_OUT_DIR", f"{BASE}/results/trivial_references")
STRONG_NPZ = f"{BASE}/derived/strong_profiles.npz"
GEARS_SPACE = f"{OUT_DIR}/gears_space_per_gene.csv"
SPEC_STORED = f"{OUT_DIR}/specificity_per_perturbation.csv.gz"
CANON_PUBLISHED = f"{INPUTS}/repo/overlap_gears_vs_canonical.tsv"
SPLIT_SEED = 20260422           # split seed of the primary run
UNIVERSE_N = 20000              # as in 03_overlap_test_gears.py and Table 5
TOP = 200
BATCH = 300                     # batch size of predict()

# From docs/canonical_snapshot_2026-04-22.sha256 and docs/DATA.md
SNAPSHOT_SHA = {
    "trrust_rawdata.human.tsv": "9b909319ccc8e36588b5a1bd3640e0dfba03936c6fc154cc4304d742bec11bed",
    "collectri_sp1.tsv": "ff45d4aa9febcda84b1dae0af9e6fde5da5b463d4a46dadd45bc8bc1b9fa7971",
    "enrichr_ENCODE_ChEA.txt": "299fc1e69914e54490f748c21692d4e0d371d12934ef86066be1a70ee2abc6c6",
    "enrichr_TRANSFAC_JASPAR.txt": "f99290936d879b15dc98385b2885ea92bbca430e87d9ba96a74ab23a6be520bd",
}
EXPECTED_SIZES = {"TRRUST_v2": 472, "CollecTRI": 1335, "ENCODE_ChEA": 707, "TRANSFAC_JASPAR": 3133}


def sha256(path, text=False):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        data = f.read()
    h.update(data.replace(b"\r\n", b"\n") if text else data)
    return h.hexdigest()


# --- Canonical collections, parsed exactly as in 03_overlap_test_gears.py -------
def enrichr_sp1(path):
    out = set()
    with open(path) as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if parts[0].startswith("SP1 "):
                out |= set(g.split(",")[0] for g in parts[2:] if g)
    return out


def load_collections():
    trrust = pd.read_csv(f"{SNAPSHOT}/trrust_rawdata.human.tsv", sep="\t", header=None,
                         names=["TF", "target", "mode", "ref"])
    col = pd.read_csv(f"{SNAPSHOT}/collectri_sp1.tsv", sep="\t")
    src = "source_genesymbol" if "source_genesymbol" in col.columns else col.columns[0]
    tgt = "target_genesymbol" if "target_genesymbol" in col.columns else col.columns[1]
    return {"TRRUST_v2": set(trrust[trrust["TF"] == "SP1"]["target"]),
            "CollecTRI": set(col[col[src] == "SP1"][tgt]),
            "ENCODE_ChEA": enrichr_sp1(f"{SNAPSHOT}/enrichr_ENCODE_ChEA.txt"),
            "TRANSFAC_JASPAR": enrichr_sp1(f"{SNAPSHOT}/enrichr_TRANSFAC_JASPAR.txt")}


def top_abs(symbols, values, k=TOP):
    """Top-k by absolute value after removing repeated symbols, as in script 03."""
    d = pd.DataFrame({"gene_symbol": symbols, "v": values}).dropna()
    d = d.assign(a=d.v.abs()).sort_values("a", ascending=False, kind="mergesort")
    return set(d.drop_duplicates("gene_symbol").head(k)["gene_symbol"])


def overlap_row(sig, src, signature, canonical):
    from scipy import stats
    n = len(signature & canonical)
    exp = len(signature) * len(canonical) / UNIVERSE_N
    return {"signature": sig, "source": src, "signature_size": len(signature),
            "canonical_size": len(canonical), "overlap": n, "expected_random": exp,
            "fold_vs_random": n / exp,
            "hypergeom_p": float(stats.hypergeom.sf(n - 1, UNIVERSE_N, len(signature), len(canonical)))}


def main():
    t0 = datetime.now(timezone.utc)
    controls = {}

    def check(name, ok, value):
        controls[name] = {"ok": bool(ok), "value": value}
        print(f"  [{'OK' if ok else 'FAIL'}] {name}: {value}", flush=True)
        if not ok:
            raise SystemExit(f"Check failed: {name} = {value}")

    # 1. Prediction without sampling noise ----------------------------------------
    import torch
    from gears import GEARS, PertData
    from gears.utils import create_cell_graph_for_prediction
    from torch_geometric.data import DataLoader

    print("[1] GEARS: data, split and checkpoint of the primary run", flush=True)
    pd_obj = PertData(DATA_DIR)
    pd_obj.load(data_path=DATASET_PATH)
    pd_obj.prepare_split(split="simulation", seed=SPLIT_SEED)
    pd_obj.get_dataloader(batch_size=32, test_batch_size=128)
    model = GEARS(pd_obj, device="cpu")
    model.load_pretrained(CKPT)
    net = model.best_model.to("cpu").eval()

    adata = model.adata
    ctrl = adata[adata.obs["condition"] == "ctrl"]
    pert_idx = [int(np.where(np.array(model.pert_list) == "SP1")[0][0])]
    n_ctrl = ctrl.n_obs
    s1 = None
    s2 = None
    with torch.no_grad():
        for start in range(0, n_ctrl, BATCH):
            Xs = ctrl[start:start + BATCH].X.toarray()
            graphs = [create_cell_graph_for_prediction(x, pert_idx, ["SP1"]) for x in Xs]
            batch = next(iter(DataLoader(graphs, len(graphs), shuffle=False)))
            p = net(batch).detach().cpu().numpy().astype(np.float64)
            s1 = p.sum(axis=0) if s1 is None else s1 + p.sum(axis=0)
            s2 = (p ** 2).sum(axis=0) if s2 is None else s2 + (p ** 2).sum(axis=0)
    pred_all = s1 / n_ctrl
    var_cells = s2 / n_ctrl - pred_all ** 2
    X_ctrl = ctrl.X
    ctrl_mean = np.asarray(X_ctrl.mean(axis=0)).flatten()
    g_ensg = np.asarray(adata.var_names.astype(str))
    g_sym = adata.var["gene_name"].astype(str).to_numpy()

    pub = pd.read_csv(PUBLISHED).set_index("gene_ensg").reindex(g_ensg)
    d_ctrl = float(np.nanmax(np.abs(pub["ctrl_mean"].to_numpy() - ctrl_mean)))
    check("ctrl_mean of the published run", d_ctrl < 1e-5, d_ctrl)
    delta_nf = pred_all - ctrl_mean
    delta_pub = pub["delta"].to_numpy()
    z = (delta_pub - delta_nf) / np.sqrt(var_cells / BATCH)
    ok = np.isfinite(z)
    noise = {"control_cells": int(n_ctrl), "pearson_published_noisefree": float(np.corrcoef(delta_pub, delta_nf)[0, 1]),
             "mean_z2_published_vs_noisefree": float(np.mean(z[ok] ** 2)),
             "genes_with_finite_z": int(ok.sum())}
    controls["sampling_noise"] = {"ok": True, "value": noise}
    print(f"  {noise}", flush=True)
    pd.DataFrame({"gene_ensg": g_ensg, "gene_symbol": g_sym, "ctrl_mean": ctrl_mean,
                  "pred_all_ctrl": pred_all, "var_cells_pred": var_cells,
                  "delta_noisefree": delta_nf, "delta_published": delta_pub}).to_csv(
        f"{OUT_DIR}/gears_published_noisefree.csv", index=False, float_format="%.8g")

    # 2. Specificity of the noise-free prediction, with the function of script 13 -------
    print("[2] Specificity among the strong perturbations", flush=True)
    spec13 = importlib.util.spec_from_file_location("m13", os.path.join(HERE, "13_trivial_references_and_specificity.py"))
    m13 = importlib.util.module_from_spec(spec13)
    spec13.loader.exec_module(m13)
    npz = np.load(STRONG_NPZ, allow_pickle=True)
    rows = npz["rows"].astype(str)
    ensg = npz["ensg"].astype(str)
    K = npz["ko_norm"]
    pos_of = {e: i for i, e in enumerate(ensg)}
    keep = np.array([(e in pos_of) and (e != SP1_ENSG) for e in g_ensg])
    pos_G = np.array([pos_of[e] for e in g_ensg[keep]])
    target_pos = np.array([pos_of.get(r.rsplit("_", 1)[-1], -1) for r in rows])
    sp1 = np.array(["_SP1_" in r for r in rows])
    V = np.vstack([delta_nf[keep], delta_pub[keep]])
    raw, cent = m13.similarity_table(K, V, pos_G, target_pos, ~sp1)
    stored = pd.read_csv(SPEC_STORED)
    stored = stored[stored.strong].set_index("row").reindex(rows)
    d_raw = float(np.max(np.abs(raw[1] - stored["gears_published__norm__raw"].to_numpy())))
    d_cent = float(np.max(np.abs(cent[1] - stored["gears_published__norm__cent"].to_numpy())))
    check("the function of script 13 reproduces the published specificity", d_raw < 1e-6 and d_cent < 1e-6,
          {"raw": d_raw, "centred": d_cent})
    pd.DataFrame({"row": rows, "target_symbol": [r.split("_")[1] for r in rows], "is_sp1": sp1,
                  "noisefree__norm__raw": raw[0], "noisefree__norm__cent": cent[0]}).to_csv(
        f"{OUT_DIR}/specificity_noisefree.csv", index=False, float_format="%.7g")

    # 3. Canonical targets ---------------------------------------------------------------
    print("[3] Canonical targets", flush=True)
    for f, h in SNAPSHOT_SHA.items():
        check(f"snapshot {f}", sha256(f"{SNAPSHOT}/{f}") == h, sha256(f"{SNAPSHOT}/{f}")[:16])
    coll = load_collections()
    check("collection sizes", {k: len(v) for k, v in coll.items()} == EXPECTED_SIZES,
          {k: len(v) for k, v in coll.items()})
    gspace = pd.read_csv(GEARS_SPACE).set_index("gene_ensg").reindex(g_ensg)
    sigs = {"gears_published": top_abs(g_sym, delta_pub),
            "gears_noisefree": top_abs(g_sym, delta_nf),
            "mbtrain_published": top_abs(g_sym, gspace["mbtrain_published"].to_numpy())}
    rows_c = [overlap_row(s, src, sig, can) for s, sig in sigs.items() for src, can in coll.items()]
    canon = pd.DataFrame(rows_c)
    pubc = pd.read_csv(CANON_PUBLISHED, sep="\t").set_index("comparison")
    mine = canon[canon.signature == "gears_published"].set_index("source")["overlap"]
    ref = {src: int(pubc.loc[f"{src}__gears_top200", "overlap"]) for src in coll}
    check("the published top-200 reproduces Table 5", all(int(mine[s]) == ref[s] for s in coll),
          {"computed": mine.to_dict(), "published": ref})
    canon.to_csv(f"{OUT_DIR}/canonical_trivial_reference.tsv", sep="\t", index=False)
    print(canon.to_string(index=False), flush=True)

    # 4. Run metadata ---------------------------------------------------------------------
    pkgs = {}
    for p in ["numpy", "pandas", "scipy", "torch", "torch-geometric", "cell-gears", "anndata"]:
        try:
            pkgs[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            pkgs[p] = None
    meta = {"script": os.path.basename(__file__), "script_sha256_lf": sha256(__file__, text=True),
            "git_commit": os.environ.get("GIT_COMMIT"), "git_dirty": os.environ.get("GIT_DIRTY"),
            "host": socket.gethostname(), "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "python": platform.python_version(), "packages": pkgs,
            "start_utc": t0.isoformat(), "end_utc": datetime.now(timezone.utc).isoformat(),
            "inputs_sha256": {p: sha256(p) for p in [f"{CKPT}/model.pt", f"{CKPT}/config.pkl", PUBLISHED,
                                                       GEARS_SPACE, CANON_PUBLISHED]},
            "parameters": {"split_seed": SPLIT_SEED, "canonical_universe": UNIVERSE_N, "top": TOP,
                           "batch": BATCH, "device": "cpu"},
            "controls": controls,
            "outputs_sha256": {f: sha256(f"{OUT_DIR}/{f}") for f in
                               ["gears_published_noisefree.csv", "specificity_noisefree.csv",
                                "canonical_trivial_reference.tsv"]}}
    with open(f"{OUT_DIR}/run_metadata_15.json", "w", encoding="utf-8") as f:
        json.dump(meta, f, ensure_ascii=False, indent=2)
    print("[end]", flush=True)


if __name__ == "__main__":
    main()
