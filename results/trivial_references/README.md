# Pilot 6: trivial reference, specificity and the normalised comparator

The files behind the two tests that decide how pilot 6 is read, and behind the
measured knockout normalised for library size that every comparison with the
Replogle knockout uses. The trivial reference test asks whether GEARS predicts
the knockout better than the mean response of its training perturbations. The
specificity test asks whether the prediction resembles the SP1 knockout more than
the other strong knockouts of the screen. Script paths are relative to
`scripts/gears/`, and the thresholds and seeds of the two tests are in
`test_constants.py`. The conventions shared by all folders are in
`../README.md`.

## Cluster part, script 13

`13_trivial_references_and_specificity.py` ran in job 11142722
(`run_trivial_references.sbatch`). It reads the Replogle genome-wide
pseudo-bulk, the GEARS training data and the Nadig HepG2 data, which are not
redistributed (see `docs/DATA.md`), and writes compact tables.

| file | contents | used in |
|---|---|---|
| `k562_per_gene.csv` | 8,248 genes of the Replogle pseudo-bulk: `ensg`, `symbol`, mean of the non-targeting profiles (`ntc_mean_raw`, `ntc_mean_norm`), the SP1 knockout without normalisation (`ko_sp1_pub`), normalised for library size (`ko_sp1_norm`) and in the pseudo-bulk normalised by Replogle et al. (`z_sp1`), and the mean of all and of the strong perturbations of the screen (`mbgwps_*`) | input of `14`, which builds from it every comparison with the normalised knockout, the `_v3` and `_norm` tables of the other folders |
| `gears_space_per_gene.csv` | The 5,000 genes of GEARS: `gene_ensg`, `gene_symbol`, `ctrl_mean`, and the mean training response of each run (`mbtrain_published`, `mbtrain_seed_1` to `mbtrain_seed_5`) | input of `14` and `15`, and through them of Tables 3, 4 and 5, Figures 2C, 2D and 3A, and Figure S1 |
| `training_conditions.csv` | `run`, `condition`, `set`. The set (`train`, `val` or `test`) of each of the 1,088 conditions in each of the six runs | Figure 1, Results and Methods (733 training perturbations plus the control, 82 for validation and 272 for testing), and input of `16` |
| `specificity_per_perturbation.csv.gz` | One row per perturbation of the screen, 10,673 in all: `target_symbol`, `is_sp1`, `strong` (strong phenotype by the criteria of Replogle et al., 1,962 rows), `ad_counts`, `n_cells`, `fold_expr` (expression of the target relative to the controls), `library_size`, and the Pearson correlation of each prediction or reference with the profile of that perturbation, as `<vector>__<scale>__raw` and `<vector>__<scale>__cent` (after partialling out the centroid of the strong perturbations). Vectors: `gears_<run>`, `mbtrain_<run>`, `eb`, `scenicplus`. Scales: `norm`, `pub`, `z` | Figure 3B, Table 3 (rank of SP1), Results and Methods (specificity test), Limitations (knockdown of SP1 in K562), and input of `14` |
| `hepg2_per_gene.csv` | `ensg`, `symbol`, `ntc_mean_norm`. Normalised mean of the non-targeting cells of the Nadig HepG2 screen, 9,624 genes | input of `14`, for pilot 4 after removing the trend with baseline expression |
| `run_metadata.json` | Provenance of job 11142722: `slurm_job_id`, package versions (`packages`), size and MD5 of the large inputs (`large_inputs`), SHA-256 of the small inputs and of the outputs, the parameters (`parameters`), the checks of the run (`controls`) and the list of vectors | `14` stops unless every check passed and the run was not a reduced test run, and takes from the checks the library sizes and the external validation written to `comparator_summary.json` |
| `inputs_store2_MANIFEST.sha256` | SHA-256 of the files in the cluster input directory of scripts 13 and 15, with paths relative to it | not written by a script, and not read by any script |

## Cluster part, script 15 (post hoc)

`15_noisefree_and_canonical_reference.py` ran in job 11151840
(`run_noisefree_canonical.sbatch`). Both of its analyses are post hoc.

| file | contents | used in |
|---|---|---|
| `gears_published_noisefree.csv` | The 5,000 genes of GEARS: `ctrl_mean`, the prediction of the primary run averaged over all the control cells (`pred_all_ctrl`), its variance across cells (`var_cells_pred`), the resulting change (`delta_noisefree`) and the change of the primary run (`delta_published`) | Methods and Limitations (the prediction without sampling noise), through `14` |
| `specificity_noisefree.csv` | The 1,962 strong perturbations: `row`, `target_symbol`, `is_sp1`, and the correlation of `delta_noisefree` with each, raw and centred (`noisefree__norm__raw`, `noisefree__norm__cent`) | Limitations (rank of SP1 without sampling noise), through `14` |
| `canonical_trivial_reference.tsv` | Overlap with the four curated collections of the 200 genes of largest absolute value of three vectors, over 20,000 genes. `signature` is `gears_published` (the primary run), `gears_noisefree` or `mbtrain_published` (the mean training response of the primary run). Columns `source`, `signature_size`, `canonical_size`, `overlap`, `expected_random`, `fold_vs_random`, `hypergeom_p` | Table 5 and Figure 2D (mean training response), Results |
| `run_metadata_15.json` | Provenance of job 11151840: `slurm_job_id`, `packages`, SHA-256 of the inputs (`inputs_sha256`) and outputs (`outputs_sha256`), `parameters`, and the checks of the run (`controls`), among them the size of the sampling noise (`sampling_noise`) | `14` stops unless every check passed, and takes from it the sampling noise quoted in Methods and Limitations |

## Local part, scripts 14 and 16

`scripts/run_all.py` runs both, and both read only files of the repository.

| file | contents | written by | used in |
|---|---|---|---|
| `trivial_references.json` | The two tests and their sensitivity analyses, with the keys listed below | `14_trivial_reference_tests.py` | Table 3, Figures 3A and 3B, Figure S1, Table S4, Results, Methods, Limitations, Discussion |
| `comparator_summary.json` | Summary of the normalised comparator over 8,246 genes: median library size of the non-targeting profiles (`l_ref`), library size of the SP1 profile relative to it, agreement with the pseudo-bulk normalised by Replogle et al. (`external_validation`), correlation of the baseline-expression predictor with each knockout (`eb`), standard deviation of the fold-change under each comparator (`sd`), Spearman agreement between comparators, and the share of genes below -0.1 (`fraction_below_minus_0_1`) | `14_trivial_reference_tests.py` | Methods (measured knockout signature) and Limitations (pseudocount) |
| `mbtrain_vs_gwps_topk.csv` | `k`, `direction`, `overlap`, `expected`, `fold`, `p`. Overlap of the K most downregulated genes of the mean training response of the primary run with the K most downregulated measured genes, normalised knockout, K = 50, 100, 200 and 500 | `14_trivial_reference_tests.py` | Table 4 and Figure 2C (mean training response) |
| `sp1_go_neighbours.json` | Post hoc. The 20 genes through which GEARS represents SP1 in its Gene Ontology graph (`neighbours`), those perturbed in the essential-gene screen, the set each run assigns them to (`per_run`, `n_trained_neighbours`), and whether the knockouts that the prediction resembles most have an edge to SP1 | `16_sp1_go_neighbours.py` | Discussion, Methods |
| `sp1_go_edges.tsv` | `source`, `target`, `importance`. The 612 edges that reach SP1 in the Gene Ontology graph of GEARS (`go_essential_all.csv`, Harvard Dataverse file 6934319), with their Jaccard index | `16_sp1_go_neighbours.py --extract`, from the full graph | input of `16` |

Keys of `trivial_references.json`:

- `constants`: the 14 thresholds and seeds of `test_constants.py`.
- `cluster`: job, start and end times, and packages of job 11142722.
- `inputs_sha256_lf`: SHA-256 of the input files.
- `controls`: the checks run before the tests.
- `t1`: the trivial reference test for each run, with the two correlations,
  their difference and its bootstrap 95% interval, the top-100 overlaps and an
  exact McNemar test.
- `t2`: the rank of SP1 among the 1,962 strong perturbations for each run, raw
  and centred.
- `verdict`: the outcome of each test over the primary run and the five
  replicates.
- `sensitivities`: the sensitivity analyses, among them the prediction without
  sampling noise and the average of the six runs.
- `reevaluations`: pilots 3 to 5, the head-to-head and the criterion of the
  replicates under the normalised comparator, with the unnormalised values
  alongside.
- `detrended`: correlations after removing the trend with baseline
  expression.

## Logs

`logs/` holds the SLURM output of jobs 11142722 and 11151840. Each log is the
literal output of its job. Cluster paths are masked as `$LUSTRE`, `$STORE2` and
`$HOME`, and the account name as `<user>`. Some of the messages the scripts
printed when these jobs ran are in Spanish.

| log | job | what it ran |
|---|---|---|
| `logs/trivial_refs_11142722.log`, `.err` | 11142722 | `13_trivial_references_and_specificity.py` (`run_trivial_references.sbatch`) |
| `logs/noisefree_canon_11151840.log`, `.err` | 11151840 | `15_noisefree_and_canonical_reference.py` (`run_noisefree_canonical.sbatch`) |

Both logs list the checks of their run, as in the `controls` block of the
corresponding `run_metadata*.json`.
