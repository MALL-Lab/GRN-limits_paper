# Pilot 6: the five seeded replicates of GEARS

Five repetitions of the training and prediction of the primary run, each with
its own seed for the data split, the model initialisation and the numpy and
torch generators. Script paths are relative to `scripts/gears/`. The conventions
shared by all folders are in `../README.md`.

| file | contents | written by | used in |
|---|---|---|---|
| `seed_<n>/sp1_ko_signature_gears.csv` (n = 1 to 5) | The prediction of replicate n, with the columns of `../gears_pilot/sp1_ko_signature_gears.csv` | `10_train_predict_multiseed.py`, job 8847776_n | input of `11`, `13` and `14`, and through them of Figure 3A, of the replicates in Results, of Limitations and of Discussion |
| `run_metadata_seed<n>.txt` | `key=value` lines of replicate n: `seed`, `epochs`, `train_minutes`, `torch`, `device`, `n_pert_names_GO`, `n_conditions`, `sp1_in_train` | `10_train_predict_multiseed.py`, job 8847776_n, as `run_metadata.txt` | not read by any script. It is identical to `../gears_pilot/multiseed_metadata/seed_<n>_run_metadata.txt`, which `paper_statistics.py` reads |
| `multiseed_vs_real_v3.csv` | One row per replicate: `seed`, `n` (4,784 genes matched by symbol), `pearson_r`, `pearson_p`, `spearman_rho`, and the overlap of the 100 most downregulated predicted and measured genes (`top100_down_overlap`, `top100_down_fold`, `top100_down_p`), against the knockout normalised for library size | `14_trivial_reference_tests.py`, local | Results (correlations of +0.157 to +0.255, and the robustness criterion) |
| `multiseed_vs_real.csv` | The same against the unnormalised knockout | `11_aggregate_multiseed.py`, no SLURM log | read by `paper_statistics.py`, and by `14`, which checks that it reproduces it. Results notes that on this measurement the five replicates meet the robustness criterion |
| `multiseed_pairwise.csv` | One row per pair of replicates: `pair`, `n`, `pearson_r` between the two predictions, and `top100_down_shared`, the genes shared by their 100 most downregulated | `11_aggregate_multiseed.py`, no SLURM log | Results (correlations of 0.28 to 0.74 between replicates), Limitations |

The robustness criterion asks every replicate for a Pearson correlation above
0.25 and a top-100 enrichment significant at p < 0.01 (Methods).

## Logs

`logs/` holds the SLURM output of the five array tasks of job 8847776
(`run_gears_multiseed.sbatch`), one per seed, each on one A100 GPU. Each log is
the literal output of its job. Cluster paths are masked as `$LUSTRE`, `$STORE2`
and `$HOME`, and the account name as `<user>`. Some of the messages the scripts
printed when these jobs ran are in Spanish.

| log | job | what it ran |
|---|---|---|
| `logs/gears_mseed_8847776_<n>.log`, `.err` (n = 1 to 5) | 8847776_n | `10_train_predict_multiseed.py` with seed n |

Each `.log` prints the number of conditions in the dataset, the check that SP1
is not among them, and the training time.
