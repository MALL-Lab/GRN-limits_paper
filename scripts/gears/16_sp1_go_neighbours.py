"""Neighbours of SP1 in the GO graph that GEARS uses to represent a perturbation.

Post hoc diagnostic for the Discussion, outside the two tests. It tests one
explanation of the prediction, that the model borrows the response of general
transcription complexes, and refutes it.

GEARS 0.1.2 gives each perturbation the embedding produced by one SGConv layer
over the GO graph of go_essential_all.csv. In that graph each gene receives
edges from the k + 1 genes with the highest Jaccard index between their
annotations, the gene itself included (utils.get_similarity_network, with the
defaults num_similar_genes_go_graph = 20 and num_go_gnn_layers = 1, the values
used by scripts 02 and 10). What the model knows about SP1 comes from those 20
neighbours. This script lists them, intersects them with the training,
validation and test conditions of the six runs, and checks whether any of them
is one of the perturbations the prediction most resembles (specificity section
of script 14).

The full graph (339 MB) is in
$STORE2/grn_limits/inputs/gears-data/go_essential_all/, as GEARS
downloaded it from Harvard Dataverse (datafile 6934319). The repository holds
only the extract of the edges into SP1. --extract regenerates it from the full
CSV after checking its SHA-256.

    python scripts/gears/16_sp1_go_neighbours.py --extract <go_essential_all.csv>
    python scripts/gears/16_sp1_go_neighbours.py

Writes:
  results/trivial_references/sp1_go_edges.tsv (only with --extract)
  results/trivial_references/sp1_go_neighbours.json
"""
import argparse
import hashlib
import json
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
TR = os.path.join(ROOT, "results", "trivial_references")
EDGES = os.path.join(TR, "sp1_go_edges.tsv")
RUNS = ["published"] + [f"seed_{s}" for s in range(1, 6)]
K = 20                # default num_similar_genes_go_graph in GEARS 0.1.2
N_CLOSEST = 6        # perturbations that Results cites as most similar to the prediction
SHA_CSV = "99622d9215462e7bbea99a5f6c0b1e86febfef9f57226269418053484fcb3f9f"
SHA_TAR = "98a14a60e8b76f76fd172570d023a6036775f151604ec01340b3fec7d36693da"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def sha256_lf(path):
    """As in script 14: the extract lives in the repository and git may check it out with CRLF."""
    with open(path, "rb") as f:
        return hashlib.sha256(f.read().replace(b"\r\n", b"\n")).hexdigest()


def extract(csv):
    if sha256(csv) != SHA_CSV:
        raise SystemExit(f"{csv} is not the go_essential_all.csv in STORE2")
    go = pd.read_csv(csv)
    e = go[go["target"] == "SP1"].sort_values(["importance", "source"], ascending=[False, True])
    e.to_csv(EDGES, sep="\t", index=False, lineterminator="\n", float_format="%.10g")
    print(f"{len(e)} edges into SP1 -> {EDGES}")


def main():
    e = pd.read_csv(EDGES, sep="\t")
    tc = pd.read_csv(os.path.join(TR, "training_conditions.csv"))
    tr = json.load(open(os.path.join(TR, "trivial_references.json"), encoding="utf-8"))

    # The GEARS rule: nlargest(k + 1) by importance within each target, with the
    # self-edge of the gene included. A tie at the cut-off would make the
    # neighbourhood depend on the order of the file, and nothing could be claimed.
    top = e.nlargest(K + 1, "importance")
    cutoff = top["importance"].min()
    assert (e["importance"] == cutoff).sum() == (top["importance"] == cutoff).sum(), "tie at the cut-off"
    assert top.iloc[0]["source"] == "SP1" and top.iloc[0]["importance"] == 1.0
    neighbours = top[top["source"] != "SP1"]
    assert len(neighbours) == K

    gene_of = lambda c: c.split("+")[0]  # noqa: E731
    per_run = {}
    for run in RUNS:
        d = tc[tc["run"] == run]
        sets = {s: {gene_of(c) for c in d.loc[d["set"] == s, "condition"]} for s in ("train", "val", "test")}
        per_run[run] = {s: [g for g in neighbours["source"] if g in v] for s, v in sets.items()}
    in_screen = sorted({g for g in neighbours["source"] if g in {gene_of(c) for c in tc["condition"]}})

    closest = [g for g, _ in tr["sensitivities"]["t2"]["most_similar_published"]["raw"][:N_CLOSEST]]
    out = {
        "post_hoc": True,
        "source": {"file": "go_essential_all.csv", "sha256": SHA_CSV, "tar_sha256": SHA_TAR,
                   "dataverse_datafile": 6934319, "extract": "results/trivial_references/sp1_go_edges.tsv",
                   "extract_sha256_lf": sha256_lf(EDGES)},
        "k": K,
        "gnn_layers": 1,
        "n_edges_to_sp1": int(len(e)),
        "neighbours": [{"gene": g, "importance": float(i)} for g, i in zip(neighbours["source"], neighbours["importance"])],
        "importance_range": [float(neighbours["importance"].min()), float(neighbours["importance"].max())],
        "neighbours_perturbed_in_screen": in_screen,
        "per_run": per_run,
        "n_trained_neighbours": {run: len(v["train"]) for run, v in per_run.items()},
        "runs_with_trained_neighbour": [run for run, v in per_run.items() if v["train"]],
        "closest_in_specificity": closest,
        "closest_among_neighbours": [g for g in closest if g in set(neighbours["source"])],
        "closest_with_edge_to_sp1": [g for g in closest if g in set(e["source"])],
    }
    with open(os.path.join(TR, "sp1_go_neighbours.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
        f.write("\n")
    print(f"SP1 neighbours (k = {K}): {', '.join(neighbours['source'])}")
    print(f"perturbed in the screen: {in_screen}")
    print("neighbours in training, per run:", out["n_trained_neighbours"])
    print(f"closest perturbations with an edge into SP1: {out['closest_with_edge_to_sp1']}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--extract", metavar="CSV", help="regenerate the extract from the full graph")
    a = ap.parse_args()
    if a.extract:
        extract(a.extract)
    main()
