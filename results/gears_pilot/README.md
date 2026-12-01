# Pilot 6: GEARS, primary run

GEARS trained on the Replogle K562 essential-gene screen, which does not include
SP1 among its perturbations, and queried for the SP1 knockout. This folder holds
the prediction of the primary run, its alignment with the SP1 knockout measured
in the Replogle genome-wide screen, its overlap with curated SP1 targets, and
Plicamycin against the knockout over a common gene set. The five seeded
replicates are in `../gears_multiseed/`, and the two tests that decide how pilot
6 is read in `../trivial_references/`. Script paths are relative to
`scripts/gears/`. The conventions shared by all folders are in `../README.md`.

## The primary run

Job 6696189 (`run_gears_full.sbatch`) trained the model, predicted the SP1
knockout, and compared the prediction with the curated collections and with the
response to Plicamycin.

| file | contents | written by | used in |
|---|---|---|---|
| `sp1_ko_signature_gears.csv` | `gene_ensg`, `gene_symbol`, `ctrl_mean` (mean expression of the control cells), `sp1_ko_pred` (predicted expression), `delta` (`sp1_ko_pred` minus `ctrl_mean`, the prediction scored throughout) and `abs_delta`, for the 5,000 genes of the model | `02_train_predict_sp1.py`, job 6696189 | input of every analysis of pilot 6 through the aligned tables below, and Methods (5,000 genes, of which 4,785 align with the measurement) |
| `overlap_gears_vs_canonical.tsv` | One row per collection and signature, named `<collection>__gears_<set>`, with sets `top20` to `top500` by absolute change and `down50`, `up50`, `down100`, `up100`: `signature_size`, `canonical_size`, `overlap`, `pct_canonical`, `pct_signature`, `expected_random`, `fold_vs_random` and `hypergeom_p`, over 20,000 genes | `03_overlap_test_gears.py`, job 6696189 | Table 5 and Figure 2D (`top200`), Table S5 (`top100`, `down100` and `top200`), Table S4 |
| `cross_check_plicamycin.tsv` | Criteria 2 and 3 of pilot 1 applied to the GEARS prediction against Plicamycin in A549: `C2_overlap_real30_gears100`, `C2_pct_real_down`, `C2_fold_vs_random`, `C2_hypergeom_p`, `C2_passed`, `C3_top5_recovered`, `C3_passed`, `n_criteria_passed` | `04_cross_check_plicamycin.py`, job 6696189 | recorded by `paper_statistics.py`. No table or figure uses it |

`multiseed_metadata/` holds one `seed_<n>_run_metadata.txt` per seeded
replicate (n = 1 to 5), written by `10_train_predict_multiseed.py` as
`run_metadata.txt` in jobs 8847776_1 to 8847776_5. Each has `key=value` lines:
`seed`, `epochs`, `train_minutes`, `torch`, `device`, `n_pert_names_GO`,
`n_conditions` and `sp1_in_train`. `paper_statistics.py` reads the five, fails
if any of them has SP1 among the training conditions, and takes from them the
1,088 conditions that Results and Methods quote. The same five files are in
`../gears_multiseed/` as `run_metadata_seed<n>.txt`.

## Alignment with the measured knockout

| file | contents | written by | used in |
|---|---|---|---|
| `gears_vs_gwps_aligned_v2.csv` | The prediction aligned by Ensembl identifier with the measured knockout without library-size normalisation, 4,785 genes: `ensg`, `symbol`, the measured change as linear difference (`real_lin`), log2 fold-change (`real_log`) and z-score (`real_z`), and `gene_ensg`, `gene_symbol`, `pred_delta`, `ctrl_mean`, `sp1_ko_pred` | `05_validate_gears_vs_gwps.py`, no SLURM log | the correlation of +0.368 without the normalisation (Results, Discussion and Conclusions), and input of `12`, `13` and `14` |
| `gears_vs_gwps_correlations_v2.csv` | Pearson and Spearman of the prediction with each of the three measured changes (`metric`: `real_lin`, `real_log`, `real_z`) | `05_validate_gears_vs_gwps.py`, no SLURM log | not read by any script |
| `gears_vs_gwps_topk_v2.csv` | `k`, `direction`, `overlap`, `expected`, `fold`, `p`. Overlap of the K most changed predicted and measured genes, K from 50 to 1,000, for downregulated (`DOWN`), upregulated (`UP`) and absolute (`ABS`) changes, against the unnormalised knockout | `05_validate_gears_vs_gwps.py`, no SLURM log | read by `paper_statistics.py`, and by `14`, which checks that it reproduces it. No table or figure uses it |
| `gears_vs_gwps_aligned_v3.csv` | The same 4,785 genes with both measured changes (`real_log_pub` unnormalised, `real_log_norm` normalised for library size), the means of the non-targeting profiles (`ntc_mean_raw`, `ntc_mean_norm`), the SP1 profile in the pseudo-bulk normalised by Replogle et al. (`z_sp1`), the mean of all and of the strong perturbations of the screen (`mbgwps_*`), the predictions of the primary run (`pred_delta`) and of the five replicates (`pred_delta_seed_<n>`), and the mean training response of each run (`mbtrain_published`, `mbtrain_seed_<n>`) | `14_trivial_reference_tests.py`, local | Table 3, Figure 2A, Figure S1, Tables S1, S2 and S4, Results (pilot 6 and the head-to-head), Methods (alignment), and input of `12` with the normalised knockout |
| `gears_vs_gwps_topk_v3.csv` | The same as `gears_vs_gwps_topk_v2.csv` against the normalised knockout | `14_trivial_reference_tests.py`, local | Table 4, Figure 2C, Tables S2 and S4 |

## Plicamycin against the knockout over a common gene set

`12_drug_vs_ko_common_universe.py` compares the response to Plicamycin in A549
(`../celloracle_pilot/plicamycin_de.csv`), the SP1 knockout measured in K562 and
the GEARS prediction, over the genes present in all three. `scripts/run_all.py`
runs it twice: with the unnormalised knockout of `gears_vs_gwps_aligned_v2.csv`,
which writes the files without suffix, and with the normalised knockout of
`gears_vs_gwps_aligned_v3.csv`, which writes the files with `_norm`. Both runs
are local.

| file | contents | used in |
|---|---|---|
| `drug_vs_ko_common_universe_norm.json` | Normalised knockout. Main keys: `coverage` (gene counts, with `common_universe`, the common gene set), `tests` (every overlap test, as in the TSV below), `rule` (the rule for the drug comparison and whether it is met), `sensitivity` (with `expression_matched_null`, the null matched for baseline expression), `genes` (the shared genes and the top genes of each signature), `power` (the smallest overlap that reaches p < 0.01), `trivial_reference_expression` (baseline expression as a predictor) and `c2_original` (gene counts behind criterion C2 of `cross_check_plicamycin.tsv`) | Figure 3C, Results (the drug against the knockout), Methods (the rule) |
| `drug_vs_ko_common_universe.json` | The same with the unnormalised knockout | recorded by `paper_statistics.py` as a sensitivity analysis |
| `drug_vs_ko_common_universe_norm.tsv`, `drug_vs_ko_common_universe.tsv` | The `tests` block as a table: `k`, `drug_filter` (drug genes filtered at adjusted p < 0.1, unfiltered, or not applicable), `comparison` (GEARS against the knockout, GEARS against the drug, or the knockout against the drug), `overlap`, `size_a`, `size_b`, `expected`, `fold` with its 95% interval, `p` and `q_bh_primary` (Benjamini-Hochberg q over the primary tests) | not read by any script |

## Logs

`logs/` holds the SLURM output of job 6696189. Each log is the literal output of
its job. Cluster paths are masked as `$LUSTRE`, `$STORE2` and `$HOME`, and the
account name as `<user>`. Some of the messages the scripts printed when these
jobs ran are in Spanish.

| log | job | what it ran |
|---|---|---|
| `logs/gears_full_6696189.log`, `.err` | 6696189 | `run_gears_full.sbatch` on one A100 GPU: `02_train_predict_sp1.py`, `03_overlap_test_gears.py` and `04_cross_check_plicamycin.py` |

`paper_statistics.py` reads two values from them. From the `.log`, the shape of
the training data, 162,246 cells by 5,000 genes. From the `.err`, the five
perturbations that GEARS drops because their genes are not in its Gene Ontology
graph. With the 1,088 conditions the model can use, they make the 1,093
conditions quoted in Results and Methods. The `.log` also records the training
time of 39.8 minutes quoted in Methods. The `.err` shows that the job loads its
data split, seed 20260422 in `02_train_predict_sp1.py`, from an existing copy.
`../trivial_references/training_conditions.csv` lists that split.
