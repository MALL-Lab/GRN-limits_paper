# Results

Derived result tables of the six pilots, the SLURM logs of the cluster jobs that
wrote them, and the accounting of those jobs. `scripts/run_all.py` reads these
files and regenerates every number, table and figure of the manuscript.
`paper/results/paper_statistics.json` records, next to each value, the file it
was read from. Each folder has its own README with every file, the script and
the job that wrote it, and where the manuscript uses it.

| folder | pilots | contents | used in the manuscript |
|---|---|---|---|
| [`celloracle_pilot/`](celloracle_pilot/README.md) | 1 | CellOracle SP1 knockout signatures of A549, NCI-H460 and SW480, their correlation with the response to each drug of Tahoe-100M, and the response to Plicamycin in A549 | Table 1, Figure 3C, Table S4, Results, Discussion |
| [`scenicplus_official/`](scenicplus_official/README.md) | 2 to 5 | SCENIC+ regulons and simulated SP1 knockouts of A549, PANC-1, HepG2/C3A and K562, their scoring against curated targets and against the Replogle and Nadig knockouts, and the sweep of the number of estimators of pilot 5 | Table 2, Figure S1, Tables S1, S3 and S4, Results, Methods, Limitations, Discussion |
| [`scenicplus_k562_gwps/`](scenicplus_k562_gwps/README.md) | 5 | the K562 prediction of pilot 5 aligned with the Replogle genome-wide knockout, its recovery of the most downregulated genes, and its overlap with curated targets | Tables 2, 4 and 5, Figures 2B, 2C and 2D, Figure S1, Tables S1 to S5, Results, Methods |
| [`gears_pilot/`](gears_pilot/README.md) | 6 | the GEARS prediction of the primary run, its alignment with the measured knockout, its overlap with curated targets, and Plicamycin against the knockout over a common gene set | Tables 3, 4 and 5, Figures 2A, 2C, 2D and 3C, Figure S1, Tables S1, S2, S4 and S5, Results, Methods, Limitations, Discussion, Conclusions |
| [`gears_multiseed/`](gears_multiseed/README.md) | 6 | the five seeded GEARS replicates | Figure 3A, Results, Limitations, Discussion |
| [`trivial_references/`](trivial_references/README.md) | 6, and the comparator of pilots 3 and 5 | the measured knockout normalised for library size, the mean training response, the similarity of each prediction with every knockout of the screen, and the two tests that decide how pilot 6 is read | Figure 1, Tables 3, 4 and 5, Figures 2C, 2D, 3A and 3B, Figure S1, Table S4, Results, Methods, Limitations, Discussion |
| `slurm_accounting.txt` | 2 to 6 | `sacct` records of the main cluster jobs behind these files | Methods |

Figure S1 and Tables S1 to S3 are in Additional file 2, Table S4 is in
Additional file 3 and Table S5 in Additional file 4.

## Conventions

**Comparator.** The measured effect of the SP1 knockout is a log2 fold-change of
the pseudo-bulk profiles of the Replogle genome-wide screen. Where a table exists
in two versions, the one with `_v3` or `_norm` in its name uses the profiles
normalised for library size. That is the comparator of every comparison with
this knockout in the manuscript. The one with `_v2`, or without a suffix, uses
the profiles without that normalisation, which the manuscript reports as a
sensitivity analysis. The aligned `_v3` tables carry both, as `real_log_norm` and
`real_log_pub`. There, and in `published_comparator_sensitivity` of
`paper/results/paper_statistics.json`, `pub` and `published` name the comparator
without that normalisation.

**Pseudocount.** The fold-change uses a pseudocount of 1. Some tables also give
the 0.01-pseudocount comparator, labelled `norm_eps001` in the normalised tables,
which Limitations uses, and `legacy` in the unnormalised ones, where the
pseudocount of 1 is labelled `canonical`. Outside the `ground_truth` column of
the `canonical_ground_truth_*` tables, canonical targets are the SP1 targets of
the four curated collections: TRRUST v2, CollecTRI, ENCODE-ChEA and
TRANSFAC/JASPAR.

**Runs of pilot 6.** In column names and JSON keys, `published` is the primary
run of GEARS and `seed_1` to `seed_5` are the five seeded replicates. `mbtrain`
is the mean response of the training perturbations, the trivial reference of
pilot 6, and `eb` is the predictor built from baseline expression alone.

## What `scripts/run_all.py` rewrites

The chain rewrites the files written by `scripts/gears/12`, `14` and `16`, which
read only files of the repository. The exception is
`trivial_references/sp1_go_edges.tsv`, which `16` writes only with `--extract`.
Every other file was written by a cluster job or by a script that runs outside
the chain, as each folder README states.

## Logs

The `logs/` subfolders hold the SLURM output of the jobs that wrote the files of
each folder: standard output in `.log` and standard error in `.err`. The number
in each file name is the SLURM job, followed by the array task where there is
one. Each log is the literal output of its job. Cluster paths are masked as
`$LUSTRE`, `$STORE2` and `$HOME`, and the account name as `<user>`. Some of the
messages the scripts printed when these jobs ran are in Spanish.
