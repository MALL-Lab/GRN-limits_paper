# Pilot 5 against the Replogle knockout: SCENIC+ in K562

The prediction of pilot 5, SCENIC+ inferred and simulated in K562, aligned gene
by gene with the SP1 knockout measured in K562 by the Replogle genome-wide
screen, and its overlap with curated SP1 targets. These files are the SCENIC+
side of the head-to-head with GEARS in Tables 4 and 5 and Figure 2. The regulons
and signatures of the four SCENIC+ lines, and the logs of their jobs, are in
`../scenicplus_official/`. Script paths are relative to `scripts/`. The
conventions shared by all folders are in `../README.md`.

| file | contents | written by | used in |
|---|---|---|---|
| `sp1_ko_signature_scenicplus_official.csv` | `gene`, `delta_mean`. Simulated SP1 knockout of K562, 3,003 genes. Identical to `../scenicplus_official/K562_signature.csv` | `celloracle_scenicplus/02_scenic_plus_official.py`, job 6699526 | Table S3 (reference for the signatures of the sweep of estimators), and input of `gears/08_validate_scenicplus_vs_gwps.py` |
| `scenicplus_vs_gwps_aligned.csv` | `symbol`, `real_log`, `pred_delta`. The signature aligned by symbol with the measured knockout without library-size normalisation, 3,003 genes | `gears/08_validate_scenicplus_vs_gwps.py`, no SLURM log | input of `gears/13` and of `gears/14`, which builds the `_v3` table from it |
| `scenicplus_vs_gwps_aligned_v3.csv` | `symbol`, `pred_delta`, `real_log_pub` (unnormalised), `real_log_norm` (normalised for library size) and `ntc_mean_norm`, the normalised mean of the non-targeting profiles | `gears/14_trivial_reference_tests.py`, local | Table 2 (pilot 5 correlations), Figure 2B, Figure S1, Tables S1, S2, S3 and S4, Results (pilot 5, and the measured values it shares with GEARS), Methods (alignment) |
| `scenicplus_vs_gwps_topk.csv` | One row per K (50, 100, 200, 500): overlap of the K most downregulated predicted and measured genes (`down_overlap`, `down_fold`, `down_p`), the same for upregulated genes (`up_overlap`, `up_fold`, `up_p`), and the `expected` overlap, against the unnormalised knockout | see below | read by `paper_statistics.py`, and by `gears/14`, which checks that it reproduces it. No table or figure uses it |
| `scenicplus_vs_gwps_topk_v3.csv` | The same against the normalised knockout | `gears/14_trivial_reference_tests.py`, local | Table 4, Figure 2C, Tables S2 and S4 |
| `overlap_test_official_K562.tsv` | One row per collection (`TRRUST_v2`, `CollecTRI`, `ENCODE_ChEA`, `TRANSFAC_JASPAR`): overlap of the 200 targets of the SP1 regulon with the SP1 targets of the collection over 20,000 genes, with `regulon_size`, `canonical_size`, `overlap`, `pct_canonical`, `pct_regulon`, `expected_random`, `fold_vs_random` and `hypergeom_p` | `celloracle_scenicplus/02_scenic_plus_official.py`, job 6699526 | Table 5, Figure 2D, Tables S4 and S5 |
| `overlap_test_official_K562_top20.tsv` | The same for the 20 targets of highest importance | `celloracle_scenicplus/02_scenic_plus_official.py`, job 6699526 | not read by any script |

`scenicplus_vs_gwps_topk.csv` holds the counts that
`gears/08_validate_scenicplus_vs_gwps.py` computes, in one row per K, while the
script writes one row per K and direction. `gears/14` recomputes them from
`scenicplus_vs_gwps_aligned.csv` and stops if they differ.

The 3,003 aligned genes are the universe of SCENIC+ in the top-K comparisons:
the expected overlaps in these tables and in Table 4 are computed inside it.
