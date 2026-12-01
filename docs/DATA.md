# Data sources

Every primary dataset used in the manuscript, with the identifier needed to
download exactly what was used. Sizes are those of the files on the compute
cluster, checked against the public record on 2026-10-30.

## Primary datasets

| dataset | identifier | licence | files used | size (bytes) | used in |
|---|---|---|---|---|---|
| Replogle et al. 2022, K562 genome-wide and essential-gene Perturb-seq | figshare+ [10.25452/figshare.plus.20029387.v1](https://doi.org/10.25452/figshare.plus.20029387.v1), published 2022-06-09 | CC BY 4.0 | `K562_gwps_raw_bulk_01.h5ad` (measured SP1 knockout for pilots 3, 5 and 6 and the head-to-head, normalised for library size before use, and the strong knockouts of the specificity test) | 374,587,922 | pilots 3, 5, 6 |
| | | | `K562_gwps_normalized_bulk_01.h5ad` (the authors' normalised pseudo-bulk, used only to check the library-size normalisation and as a sensitivity of the specificity test) | 374,587,922 | pilot 6 |
| | | | `K562_gwps_raw_singlecell_01.h5ad` (75,328 non-targeting control cells, baseline of pilot 5) | 65,830,941,948 | pilot 5 |
| | | | `K562_essential_raw_singlecell_01.h5ad` (origin of the GEARS training set) | 10,661,879,995 | pilot 6 |
| GEARS training set, `replogle_k562_essential` | Harvard Dataverse datafile [7458695](https://dataverse.harvard.edu/api/access/datafile/7458695), `replogle_k562_essential.zip`, published 2023-10-13, MD5 `84eed779531de88f83d3eb16a773a261` | as distributed by GEARS | downloaded by `scripts/gears/01_prepare_pertdata.py`, which checks 162,246 cells, 5,000 genes, 9,853 perturbation names and 1,088 conditions against the published run. The simulation split of every run assigns 734 of those conditions to training (733 perturbations and the control), 82 to validation and 272 to testing, listed in `results/trivial_references/training_conditions.csv` | 669,703,049 | pilot 6 |
| Nadig et al. 2025, HepG2 essential-gene Perturb-seq | GEO [GSE264667](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264667) | GEO terms | `GSE264667_hepg2_raw_singlecell_01.h5ad` | 5,614,460,941 | pilot 4 |
| Tahoe-100M | Hugging Face [tahoebio/Tahoe-100M](https://huggingface.co/datasets/tahoebio/Tahoe-100M), snapshot of 2026-03-29, preprint [10.1101/2025.02.20.639398](https://doi.org/10.1101/2025.02.20.639398) | CC0 1.0 | 3,388 parquet shards of `expression_data` plus `metadata/` | about 429 GB | pilots 1 to 4 |
| ENCODE ATAC-seq IDR peaks | ENCFF795ASF (A549), ENCFF182SSP (PANC-1), ENCFF518WNZ (HepG2/C3A), ENCFF948AFM (K562) | ENCODE data use policy | `.bed.gz`, peak counts in `results/scenicplus_official/atac_peak_counts.tsv` | | pilots 2 to 5 |
| cisTarget v10 hg38 SCREEN clustered databases | [resources.aertslab.org](https://resources.aertslab.org/cistarget/databases/homo_sapiens/hg38/screen/mc_v10_clust/) | as distributed by the Aerts lab | region- and gene-based rankings and scores, listed in `scripts/celloracle_scenicplus/download_scenicplus_data.sh` | about 47 GB | pilots 2 to 5 |

Verification notes:

- Replogle: the three file sizes match the figshare record byte for byte, and
  the MD5 of each file, computed on the cluster on 2026-10-30, is identical to
  the one figshare publishes (`4570b53c9d62ff6df281e622f0350060` for the bulk
  file, `4f1122ce1c7f13299a68df6459a266d3` for the essential single-cell file,
  `887e3e6a8c8df6eadf7a3030a53c9546` for the genome-wide single-cell file).
- Replogle normalised bulk: downloaded on 2026-10-30 from the same record
  (file 35773217). Its size and MD5 (`a3dfaa94ea8724217f5ecb1e14a5f0c8`),
  computed on the cluster, match the record. It is not the comparator of any
  primary test. Its SP1 profile correlates at Pearson 0.932 with the SP1 profile
  of the raw bulk after library-size normalisation, and at 0.861 without it,
  which is the external check of that normalisation.
- Tahoe-100M: the SHA-256 of `data/train-00000-of-03388.parquet` on the
  cluster, `50c176f5986283a54a9dddab232b291328b6a906b2f2651534618692e03714a1`,
  is identical to the LFS object of the same shard in the `tahoebio/Tahoe-100M`
  release on 2026-10-30, so the snapshot is the current release.
- GEARS: the download URL is the one hard-coded in the GEARS library for
  `replogle_k562_essential`. The dataset-level DOI is not exposed by the
  Dataverse file API, so the file identifier and MD5 are given instead.

## Curated collections of SP1 targets (pilot 2 and Table 5)

Four third-party collections, downloaded on 2026-04-22 by
`scripts/celloracle_scenicplus/overlap_test_official.py`. These resources are
updated in place by their maintainers, so the published percentages (2.75,
2.10, 0.99 and 0.14 for pilot 2) and the folds of Table 5 reproduce only with
these versions. Three of the four files are archived in
`snapshots/canonical_2026-04-22/`. The TRANSFAC/JASPAR library is not
redistributed because it is built in part from TRANSFAC, and only its hash is
recorded. The hashes of all four are in `docs/canonical_snapshot_2026-04-22.sha256`,
so a downloaded copy can be checked against what was used. The two overlap
scripts seed their cache from the snapshot and print, for each file, whether it
matches it.

| collection | source URL | licence | file | size (bytes) | SP1 targets |
|---|---|---|---|---|---|
| TRRUST v2 (release 2018-04-16) | https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv | CC BY-SA 4.0, stated on the TRRUST site | `trrust_rawdata.human.tsv` | 297,659 | 472 |
| CollecTRI, via OmniPath | https://omnipathdb.org/interactions?fields=sources,references&genesymbols=1&organisms=9606&resources=CollecTRI&license=academic | composite of 12 resources, served under OmniPath's academic licence filter | `collectri_sp1.tsv` | 11,003,596 | 1,335 |
| ENCODE and ChEA consensus TFs from ChIP-X | https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X | Enrichr library, described by its authors as open source and freely downloadable | `enrichr_ENCODE_ChEA.txt` | 599,958 | 707 |
| TRANSFAC and JASPAR PWMs | https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TRANSFAC_and_JASPAR_PWMs | Enrichr library, same statement, but built in part from TRANSFAC | `enrichr_TRANSFAC_JASPAR.txt` | 2,803,568 | 3,133 |

Citations requested by the maintainers: Han et al. 2018 (TRRUST), Müller-Dott
et al. 2023 (CollecTRI) and Türei et al. 2021 (OmniPath), Chen et al. 2013,
Kuleshov et al. 2016 and Xie et al. 2021 (Enrichr). All are cited in the
manuscript.
