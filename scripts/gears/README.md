# GEARS: pilot 6

GEARS, trained on the Replogle K562 essential-gene screen, predicts the
transcriptome of an SP1 knockout zero-shot, and the prediction is scored against
the SP1 knockout measured in the Replogle genome-wide screen (GWPS). Two tests
decide how the prediction is read:

- **T1, trivial reference.** Does the prediction beat the mean response of the
  training perturbations? Difference of correlations with a bootstrap 95% CI,
  and the overlap of the top-100 downregulated genes.
- **T2, specificity.** Is SP1 in the top 5% of the 1,962 strong knockouts of the
  screen by similarity with the prediction, both raw and centred?

Each test passes if the primary run and at least four of the five seeded
replicates pass it. The prediction passes neither: it does not beat the mean of
the training perturbations and it is not specific to SP1. The other analyses
are sensitivity analyses, and some of them are post hoc.

## The pipeline, in order

Steps `01_` to `11_` ran on CESGA, and `02_` and `10_`, which train GEARS, need a
GPU. The `.sbatch` files are the ones used for the runs.

| step | what it does | output |
|---|---|---|
| `01_prepare_pertdata.py` | downloads and preprocesses the input dataset | `$GEARS_DATA_DIR/replogle_k562_essential` |
| `02_train_predict_sp1.py` | trains GEARS and predicts the SP1 KO signature | `sp1_ko_signature_gears.csv` |
| `03_overlap_test_gears.py` | overlap with the canonical target collections | `overlap_gears_vs_canonical.tsv` |
| `04_cross_check_plicamycin.py` | cross-check against the response to Plicamycin | `cross_check_plicamycin.tsv` |
| `05_validate_gears_vs_gwps.py` | correlation with the measured Replogle KO | `gears_vs_gwps_*_v2.csv` |
| `08_validate_scenicplus_vs_gwps.py` | the same for SCENIC+, the other side of the head-to-head | `results/scenicplus_k562_gwps/` |
| `10_train_predict_multiseed.py` | the five seeded replicates | `seed_<n>/` |
| `11_aggregate_multiseed.py` | aggregates the five replicates and gives their range | `multiseed_vs_real.csv`, `multiseed_pairwise.csv` |

Numbers `06`, `07` and `09` are not used.

## Trivial reference, specificity and drug

None of these needs a GPU. `scripts/run_all.py` runs the local ones. The two
CESGA scripts leave their `run_metadata*.json` (SLURM job, package versions and
input hashes) in `results/trivial_references/`, with their SLURM logs in its
`logs/`.

| step | where it runs | what it does | output |
|---|---|---|---|
| `12_drug_vs_ko_common_universe.py` | local | drug vs KO on the common gene universe, with both comparators | `results/gears_pilot/drug_vs_ko_common_universe*.json` |
| `13_trivial_references_and_specificity.py` | CESGA, `run_trivial_references.sbatch` | comparators, references and similarity with the strong perturbations, as compact tables | `results/trivial_references/` |
| `14_trivial_reference_tests.py` | local | T1, T2 and their verdict, the sensitivity analyses, and the top-K of the training mean for Table 4 | `trivial_references.json`, `mbtrain_vs_gwps_topk.csv` and the v3 tables |
| `15_noisefree_and_canonical_reference.py` | CESGA, `run_noisefree_canonical.sbatch` | prediction without sampling noise and trivial reference for the canonical targets, post hoc | `results/trivial_references/` |
| `16_sp1_go_neighbours.py` | local | SP1 neighbours in the GEARS GO graph, post hoc | `sp1_go_neighbours.json` |

The shared helpers are in `overlap_utils.py`, and the thresholds and seeds of
the two tests in `test_constants.py`.

## Where the input dataset comes from

`replogle_k562_essential` is not ours. It is distributed by the GEARS library
itself, which downloads it from Harvard Dataverse and preprocesses it.
`01_prepare_pertdata.py` only calls that download, and then checks the result
against the primary run (162,246 cells × 5,000 genes, 9,853 `pert_names` and
1,088 conditions, of which the split assigns 734 to training) and stops if they
differ. If GEARS changed the content under the same name, this would show up
when preparing the data and not after retraining.

## The primary run is not seeded

`02_` seeds the split and nothing else. There is no `torch.manual_seed` or
`np.random.seed`, so model initialisation varies between executions and **this
script does not reproduce the exact prediction of the primary run** (r = +0.191
with the normalised comparator, +0.368 with the unnormalised one).

The seeding is left out on purpose: adding it would suggest that the primary
run was deterministic, and it was not. `10_train_predict_multiseed.py` seeds all
three generators and produces the five replicates used in Results and
Limitations. With the normalised comparator their r ranges from +0.157 to
+0.255 (+0.272 to +0.430 with the unnormalised one). That is the route to a
reproducible number.

`02_` trains for five epochs by default (`GEARS_EPOCHS`), as in the primary run.

## Paths

Paths are read from the environment, as in
`scripts/celloracle_scenicplus/config.py`: `LUSTRE`, `STORE2`, `GEARS_DATA_DIR`,
`GEARS_OUT_DIR`, `GEARS_MULTISEED_DIR`, `GWPS_BULK`, `GEARS_ALIGNED` and
`SCENIC_K562_DIR`, and in 13 and 15 also `TRIVIAL_INPUTS`, `GWPS_NORM_BULK`,
`GEARS_PROCESSED`, `NADIG_HEPG2`, `TRIVIAL_OUT_DIR` and `TRIVIAL_DERIVED_DIR`.
The defaults are placeholders (`/path/to/LUSTRE`, `/path/to/STORE2`). On CESGA,
`LUSTRE` and `STORE2` are exported, so the paths resolve there to the ones used
for the paper.
