# Pilots 2 to 5: SCENIC+

Regulons and simulated SP1 knockouts from SCENIC+ 1.0a2, adapted to bulk ENCODE
chromatin accessibility, in four cell lines: A549, PANC-1 and HepG2/C3A with
transcriptomes from Tahoe-100M, and K562 with the non-targeting control cells of
the Replogle genome-wide screen. The same predictions are scored against curated
SP1 targets (pilot 2), against the SP1 knockout measured in K562 by Replogle et
al. (pilots 3 and 5) and against the one measured in HepG2 by Nadig et al.
(pilot 4). The SCENIC+ side of the head-to-head of pilot 5 with GEARS is in
`../scenicplus_k562_gwps/`. Script paths are relative to `scripts/`. The
conventions shared by all folders are in `../README.md`.

## Regulons and simulated knockouts

`celloracle_scenicplus/02_scenic_plus_official.py` ran once per line, in one
SLURM job each.

| line | job | job script |
|---|---|---|
| A549 | 6576400 | `celloracle_scenicplus/run_scenic_plus_official.sbatch` |
| PANC-1 | 6618585_0 | `celloracle_scenicplus/run_scenic_plus_official_array.sbatch` |
| HepG2/C3A | 6618585_1 | `celloracle_scenicplus/run_scenic_plus_official_array.sbatch` |
| K562 | 6699526 | `celloracle_scenicplus/run_scenic_plus_official_k562.sbatch` |

| file | contents | used in |
|---|---|---|
| `eregulons_official_A549.tsv`, `eregulons_official_PANC1.tsv`, `eregulons_official_HEPG2C3A.tsv`, `eregulons_official_K562.tsv` | `TF`, `target`, `importance`, `motif_hit`. For each factor with at least five targets, the targets with motif support and positive importance, up to the 200 of highest importance. The SP1 regulon reaches 200 targets in the four lines | Methods. The SP1 regulon enters the regulon enrichment of Table 2, through the two enrichment tables below, and pilot 2, through `overlap_test_official_A549.tsv` |
| `A549_signature.csv`, `PANC1_signature.csv`, `HEPG2C3A_signature.csv`, `K562_signature.csv` | `gene`, `delta_mean`. Mean simulated change of each gene in the control cells after setting SP1 to zero. The script writes it as `sp1_ko_signature_scenicplus_official.csv`. `K562_signature.csv` is identical to `../scenicplus_k562_gwps/sp1_ko_signature_scenicplus_official.csv` | Table 2 (pilot 3) and Limitations, through `canonical_ground_truth_correlations_norm.tsv`. Methods (pilot 4 with the fold-change clipped at ±1) |
| `tf2g_official_A549.tsv` | `TF`, `target`, `importance`, `regulation`, `rho`. Gradient-boosting importance and correlation of every pair of factor and gene in A549 | input of `celloracle_scenicplus/overlap_sensitivity.py`, which writes `overlap_sensitivity_A549.tsv` |

## Pilot 2: the A549 regulon against curated targets

Two local scripts write these files from the A549 files above and the four
curated collections, which they seed from `snapshots/canonical_2026-04-22/`
(see the README at the root of the repository).

| file | contents | written by | used in |
|---|---|---|---|
| `overlap_test_official_A549.tsv` | One row per collection and regulon size (`<collection>_full200`, `_top20`, `_top50`): `regulon_size`, `canonical_size`, `overlap`, the recovery `pct_canonical`, `pct_regulon`, `expected_random`, `fold_vs_random` and `hypergeom_p`, over 20,000 genes | `celloracle_scenicplus/overlap_test_official.py` | Results (pilot 2): recovery from 0.14% to 2.75%, and the enrichment in each collection |
| `overlap_sensitivity_A549.tsv` | The same test for the 20 to 2,889 SP1 targets of highest importance in `tf2g_official_A549.tsv`, without the motif filter: `test`, `regulon`, `canonical`, `overlap`, `pct_canon`, `fold`, `p` | `celloracle_scenicplus/overlap_sensitivity.py` | Results (pilot 2): the extended regulon of 2,889 targets reaches 22.67% at best |

## Pilots 3 and 5: scoring against the Replogle knockout

| file | contents | written by | used in |
|---|---|---|---|
| `canonical_ground_truth_correlations_norm.tsv` | One row per line (K562, A549, PANC1, HEPG2C3A) and comparator. `ground_truth` is `norm` (normalised for library size, pseudocount 1) or `norm_eps001` (the 0.01-pseudocount comparator). `n_common`, `n_noSP1`, Pearson and Spearman with SP1 (`pearson_r`, `spearman_rho`, with their p) and without it (`pearson_r_noSP1`, `spearman_rho_noSP1`, with p and 95% interval) | `gears/14_trivial_reference_tests.py`, local | Table 2 (pilot 3), Figure S1, Tables S1 and S4, Results, Limitations |
| `canonical_ground_truth_enrichment_norm.tsv` | Enrichment of the SP1 regulon of each line among the genes whose normalised fold-change is below `down_threshold_log2fc` (-0.1), over the `universe` of 8,246 measured genes: `regulon_size`, `down_observed`, `overlap`, `expected_random`, `fold_vs_random`, `hypergeom_p`, per `line` and `ground_truth` | `gears/14_trivial_reference_tests.py`, local | Table 2 (pilots 3 and 5), Table S4, Results, Limitations, Discussion |
| `canonical_ground_truth_correlations.tsv` | The same correlations against the knockout without library-size normalisation. `ground_truth` is `canonical` (pseudocount 1) or `legacy` (the 0.01-pseudocount comparator) | `celloracle_scenicplus/12_canonical_ground_truth.py`, job 8956321_0 | Limitations (pilots 3 and 5 without the normalisation) |
| `canonical_ground_truth_enrichment.tsv` | The regulon enrichment against the unnormalised knockout, pseudocount 1 | `celloracle_scenicplus/12_canonical_ground_truth.py`, job 8956321_0 | read by `paper_statistics.py`, and by `gears/14`, which checks that it reproduces it. No table or figure uses it |
| `canonical_vs_legacy_comparison.tsv` | Pearson and Spearman without SP1, and `n_common`, per line under the two pseudocounts of `canonical_ground_truth_correlations.tsv`, side by side | `celloracle_scenicplus/12_canonical_ground_truth.py`, job 8956321_0 | not read by any script |
| `pilot3_vs_k562_aligned_v3.csv` | `line`, `symbol`, `pred` (the `delta_mean` of the line), `real_log_pub`, `real_log_norm`, `log10_ntc_mean_norm`. The four signatures aligned by symbol with the K562 knockout, SP1 excluded | `gears/14_trivial_reference_tests.py`, local | not read by any script |

## Pilot 4: scoring against the Nadig knockout

| file | contents | written by | used in |
|---|---|---|---|
| `crispr_nadig_hepg2_de.tsv` | `ensg`, `gene`, `log2FC`, `pval`, `pval_adj`. Wilcoxon test of the SP1 knockout cells against the non-targeting cells of the Nadig HepG2 screen, 9,623 genes | `celloracle_scenicplus/11_crispr_validation_nadig_hepg2.py`, no SLURM log | Methods (share of genes below -0.1, and the correlations of pilot 4 with the fold-change clipped at ±1), and input of `gears/14` |
| `nadig_rank_correlations.tsv` | One row per line (HEPG2C3A, A549, PANC1): `n_common`, `n_noSP1`, `n_cells_sp1`, `n_cells_nt`, and Pearson and Spearman with and without SP1, with p values and 95% intervals | `celloracle_scenicplus/13_nadig_rank_correlation.py`, job 8956321_1 | Table 2 (pilot 4), Figure S1, Tables S1 and S4, Results |
| `nadig_regulon_enrichment.tsv` | Enrichment of the SP1 regulon of each line among the genes whose fold-change in the Nadig knockout is below `down_threshold` (-0.1): `regulon_size`, `down_observed`, `overlap`, `expected_random`, `fold_vs_random`, `hypergeom_p`, `line`, `n_cells_sp1`, `n_cells_nt` | `celloracle_scenicplus/14_nadig_regulon_enrichment.py`, job 9644979 | Table 2 (pilot 4), Table S4 |

## Other files

| file | contents | written by | used in |
|---|---|---|---|
| `atac_peak_counts.tsv` | `accession`, `cell_line`, `n_peaks`, `source`, `counted_on`, `command`. Number of peaks in the ENCODE file of each line | counted on the cluster with the command in the `command` column, not by a script of the repository | Methods (about 181,000 peaks in K562) |
| `overlap_test_official_K562.tsv` | A copy of `../scenicplus_k562_gwps/overlap_test_official_K562.tsv` | `celloracle_scenicplus/02_scenic_plus_official.py`, job 6699526 | not read by any script. The manuscript reads the copy in `../scenicplus_k562_gwps/` |
| `cross_line_signatures_correlation.tsv` | Pearson and Spearman between the signatures of A549, PANC-1 and HepG2/C3A over their 1,074 shared genes | `celloracle_scenicplus/09_cross_line_official.py`, local | not read by any script |
| `cross_line_top_genes_overlap.tsv` | Overlap between the same three signatures of their 30 most downregulated and 30 most upregulated genes | `celloracle_scenicplus/09_cross_line_official.py`, local | not read by any script |
| `cross_line_sp1_regulon_overlap.tsv` | Overlap between the SP1 regulons of the same three lines | `celloracle_scenicplus/09_cross_line_official.py`, local | not read by any script |

## `gbm_sensitivity/`: number of estimators in the pilot 5 simulation

Pilot 5 repeated with 1,000 (`n1000/`) and 5,000 (`n5000/`) estimators in the
gradient-boosting regressors that simulate the knockout, instead of the 200 of
the reported run. 5,000 is the default of the library. The parameter does not
enter network inference, and the regulon enrichment is the same in the three
runs. Each run has a retraining job, the array 9676967 of
`celloracle_scenicplus/run_gbm_sensitivity.sbatch` (task 0 for 1,000, task 1 for
5,000), and an evaluation job of
`celloracle_scenicplus/run_gbm_sensitivity_eval.sbatch` (9695951_0 for 1,000,
11134365_1 for 5,000). Both set `SCPLUS_N_ESTIMATORS`, which sends their
outputs to a `gbm_sensitivity/n<N>/` subfolder, apart from the files of the
reported run.

| file in `n1000/` and `n5000/` | contents | written by | used in |
|---|---|---|---|
| `sp1_ko_signature_scenicplus_official.csv` | `gene`, `delta_mean`. Simulated SP1 knockout of K562 with that number of estimators | `celloracle_scenicplus/02_scenic_plus_official.py`, job 9676967_0 or 9676967_1 | Table S3 (its correlation with the reported signature), Methods |
| `canonical_ground_truth_correlations_norm.tsv`, `canonical_ground_truth_enrichment_norm.tsv` | The K562 correlations without SP1 and the regulon enrichment against the normalised knockout | `gears/14_trivial_reference_tests.py`, local | Table S3, Methods |
| `canonical_ground_truth_correlations.tsv`, `canonical_ground_truth_enrichment.tsv`, `canonical_vs_legacy_comparison.tsv` | The K562 rows of the tables of the same name above, against the unnormalised knockout | `celloracle_scenicplus/12_canonical_ground_truth.py`, job 9695951_0 or 11134365_1 | not read by any script |
| `overlap_test_official_K562.tsv`, `overlap_test_official_K562_top20.tsv` | Overlap of the SP1 regulon with the curated collections, with the same content as the tables of the reported run in `../scenicplus_k562_gwps/` | `celloracle_scenicplus/02_scenic_plus_official.py`, job 9676967_0 or 9676967_1 | not read by any script |

## Logs

`logs/` and `gbm_sensitivity/n1000/logs/` and `gbm_sensitivity/n5000/logs/` hold
the SLURM output of the jobs above. Each log is the literal output of its job.
Cluster paths are masked as `$LUSTRE`, `$STORE2` and `$HOME`, and the account
name as `<user>`. Some of the messages the scripts printed when these jobs ran
are in Spanish. The scripts named in the table below are in
`scripts/celloracle_scenicplus/`.

| log | job | what it ran |
|---|---|---|
| `logs/scplus_official_6576400.log`, `.err` | 6576400 | A549: extraction from Tahoe-100M (`01_extract_a549.py`) and `02_scenic_plus_official.py` |
| `logs/scplus_official_6618585_0.log`, `.err` | 6618585_0 | PANC-1: `02_scenic_plus_official.py`. The job reads the expression matrix of the line written by `01_extract_a549.py` and does not repeat that step |
| `logs/scplus_official_6618585_1.log`, `.err` | 6618585_1 | HepG2/C3A: the same as PANC-1 |
| `logs/scplus_official_6699526.log`, `.err` | 6699526 | K562: extraction of the Replogle control cells (`01_extract_replogle_k562.py`) and `02_scenic_plus_official.py` |
| `logs/gt_canonical_8956321_0.log`, `.err` | 8956321_0 | `12_canonical_ground_truth.py` (`run_canonical_ground_truth.sbatch`, task 0). The `.err` is empty |
| `logs/gt_canonical_8956321_1.log`, `.err` | 8956321_1 | `13_nadig_rank_correlation.py` (`run_canonical_ground_truth.sbatch`, task 1). The `.err` is empty |
| `logs/nadig_enrich_9644979.log`, `.err` | 9644979 | `14_nadig_regulon_enrichment.py` (`run_nadig_enrichment.sbatch`) |
| `gbm_sensitivity/n1000/logs/gbm_sens_9676967_0.log`, `.err` | 9676967_0 | `02_scenic_plus_official.py` with 1,000 estimators |
| `gbm_sensitivity/n1000/logs/gbm_sens_eval_9695951_0.log` | 9695951_0 | `12_canonical_ground_truth.py` on the run with 1,000 estimators |
| `gbm_sensitivity/n5000/logs/gbm_sens_9676967_1.log`, `.err` | 9676967_1 | `02_scenic_plus_official.py` with 5,000 estimators |
| `gbm_sensitivity/n5000/logs/gbm_sens_eval_11134365_1.log` | 11134365_1 | `12_canonical_ground_truth.py` on the run with 5,000 estimators |

`paper_statistics.py` reads these values from the logs:

- From `scplus_official_6699526.log`, the 75,328 non-targeting cells from which
  the K562 network is inferred (Results and Methods), the wall-clock time and
  peak memory of the job (Methods) and the training time of the regressors
  (Table S3).
- From `nadig_enrich_9644979.log`, the 119 genes significant at FDR < 0.1 in
  the Nadig knockout (Results).
- From `gbm_sens_9676967_0.log` and `gbm_sens_9676967_1.log`, the training time
  of the regressors with 1,000 and 5,000 estimators (Table S3).
