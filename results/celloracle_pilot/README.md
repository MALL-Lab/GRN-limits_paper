# Pilot 1: CellOracle

CellOracle networks built from promoter motifs in three cell lines of
Tahoe-100M (A549, NCI-H460 and SW480), an in silico SP1 knockout in each, and the
comparison of that knockout with the measured response to Plicamycin and to
every drug with at least 100 cells in the same line. Script paths are relative to
`scripts/celloracle_scenicplus/`. The conventions shared by all folders are in
`../README.md`.

## `r2/`: per-line results of the three cell lines (A549, NCI-H460, SW480)

One subfolder per line: `A549/`, `H460/` (NCI-H460) and `SW480/`. Each line ran
the whole pipeline in a single SLURM job: 6474081 for A549
(`run_celloracle_a549.sbatch`), and the array 6474082 for NCI-H460 (task 0) and
SW480 (task 1) (`run_celloracle_crossline.sbatch`).

| file | contents | written by | used in |
|---|---|---|---|
| `per_drug_counts.csv` | `drug`, `n_cells`. Cells of each drug label, DMSO control included, in the expression matrix of the line after subsampling | `01_extract_a549.py` | not read by any script |
| `sp1_ko_signature.csv` | `gene`, `delta_mean`. Mean simulated change of each gene after the SP1 knockout, 3,008 genes in A549 and 3,009 in the other two lines | `03_validate_perturbation.py`, from the network fitted by `02_infer_grn.py` | input of `08_cross_line.py`, and through it Table 1 |
| `sp1_ko_vs_real_drugs.csv` | One row per drug with at least 100 cells, 378 per line: Pearson and Spearman correlation of the drug response with the signature (`pearson`, `spearman`), empirical p values from 1,000 permutations (`pearson_p_emp`, `spearman_p_emp`), Benjamini-Hochberg q values and rejection flags | `03_validate_perturbation.py` | input of `06_specificity.py` |
| `sp1_ko_vs_plicamycin.csv` | The Plicamycin row of the same comparison | `03_validate_perturbation.py` | Results: correlations of +0.08 in A549, -0.09 in NCI-H460 and -0.17 in SW480 |
| `specificity_plicamycin.csv` | Criterion 1. Fraction of the drugs without a known SP1 mechanism (`n_non_sp1_pool`, 367) whose correlation with the signature is at least that of Plicamycin (`top_pct_vs_non_sp1`), its complement (`percentile_vs_non_sp1`), `criterion_1_met` and `criterion_1_ambiguous` | `06_specificity.py` | Results: Plicamycin does not reach the top decile in any line |
| `gene_overlap_plicamycin.csv` | Criterion 2. Overlap of the 100 most downregulated predicted genes with the 30 most downregulated under Plicamycin at FDR < 0.1, with its expectation, enrichment, hypergeometric p, `criterion_2_met` and the shared genes | `05_gene_overlap.py` | Results: no line meets the criterion |
| `drug_annotation.csv` (A549 only) | `drug`, `n_cells`, `sp1_mechanism`, `sp1_related`, `rationale`, `source`. Curated SP1 mechanism of each of the 380 drug labels. The drugs with `sp1_mechanism` equal to `none` form the comparison pool of criterion 1 | `drug_annotation.py` | input of `06_specificity.py` |
| `specificity_ranking.csv` (A549 only) | Every drug of `sp1_ko_vs_real_drugs.csv` with its annotation, its rank and its rank within the comparison pool | `06_specificity.py` | not read by any script |

Criterion 3 asks that at least three of the five most downregulated predicted
genes are downregulated under Plicamycin, at a log2 fold-change below -0.1 and
FDR < 0.1. `07_verdict.py` evaluates it, and its outcome is printed with that of
the other two criteria at the end of each job log. The three criteria are those
of Additional file 1.

The two files at the top of `r2/` compare the three signatures. They were
written by `08_cross_line.py` from the signatures of the three lines. No SLURM
log is kept for that script.

| file | contents | used in |
|---|---|---|
| `cross_line_signatures_correlation.csv` | One row per pair of lines: `n_shared_genes`, `pearson`, `pearson_p`, `spearman`, `spearman_p` | Table 1, the heterogeneity across lines in Results, Discussion, Table S4 |
| `cross_line_gene_overlap.csv` | One row per pair of lines: overlap of the 100 most downregulated genes of each line, within the genes present in the three signatures, with `expected`, `enrichment`, `p_value` and the shared genes | Results (enrichment of 4.25 to 6.82, and the six genes shared by the three lines), Table S4 |

## Files at the top of the folder

| file | contents | written by | used in |
|---|---|---|---|
| `plicamycin_de.csv` | `gene`, `logfc`, `pval`, `padj`, `score`. Wilcoxon test of Plicamycin against DMSO in A549, with Scanpy, 33,967 genes | `05_gene_overlap.py`, job 6474081 | criteria 2 and 3 in A549, and the drug signature of `scripts/gears/12_drug_vs_ko_common_universe.py`, so Figure 3C and the comparison of the drug with the knockout in Results |
| `r2v2_drug_tf_matrix.csv` | `cell_line_id`, `cell_name`, `organ`, `tf`, `best_drug`, `n_cells`, `pattern`, `viable`. For each of the 50 cell lines of Tahoe-100M and 14 transcription factors, the candidate inhibitor with most cells, and whether it reaches 100 cells | `scan_lite_r2_v2.py`, no SLURM log | not read by any script |

## Logs

`logs/` holds the SLURM output of the three jobs above. Each log is the literal
output of its job. Cluster paths are masked as `$LUSTRE`, `$STORE2` and `$HOME`,
and the account name as `<user>`. Some of the messages the scripts printed when
these jobs ran are in Spanish.

| log | job | line | what it ran |
|---|---|---|---|
| `celloracle_a549_6474081.log`, `.err` | 6474081 | A549 | `run_celloracle_a549.sbatch`: `01_extract_a549.py`, `02_infer_grn.py`, `03_validate_perturbation.py`, `drug_annotation.py`, `05_gene_overlap.py`, `06_specificity.py` and `07_verdict.py` |
| `celloracle_crossline_6474082_0.log`, `.err` | 6474082_0 | NCI-H460 | `run_celloracle_crossline.sbatch`, the same seven steps |
| `celloracle_crossline_6474082_1.log`, `.err` | 6474082_1 | SW480 | `run_celloracle_crossline.sbatch`, the same seven steps |

The `.err` of jobs 6474081 and 6474082_0 opens with a traceback from the
CellOracle version check that the job script runs before the pipeline, a disk
I/O error of the genomepy cache. For that reason the version line of their
`.log` is empty. The seven steps that follow run to completion.
