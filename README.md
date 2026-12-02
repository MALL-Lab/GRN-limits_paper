# Neither network inference nor perturbation transfer predicts the specific effect of a transcription factor knockout

[![Code licence: MIT](https://img.shields.io/badge/Code_licence-MIT-yellow.svg)](LICENSE)
[![Results licence: CC BY 4.0](https://img.shields.io/badge/Results_licence-CC_BY_4.0-lightgrey.svg)](LICENSES/README.md)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24715329.svg)](https://doi.org/10.5281/zenodo.24715329)
[![Preprint](https://img.shields.io/badge/Preprint-Research_Square-lightgrey.svg)](https://doi.org/10.21203/rs.3.rs-11961451/v1)
![Funding](https://img.shields.io/badge/Funding-PID2024--162441OA--I00-C6007D)
[![MALL Lab](https://img.shields.io/badge/MALL-Lab-233452)](https://mall-lab.github.io/)

Code, derived results and manuscript sources of the manuscript

> Fernandez-Lozano C. Neither network inference nor perturbation transfer
> predicts the specific effect of a transcription factor knockout. Preprint,
> Research Square, 2026. DOI:
> [10.21203/rs.3.rs-11961451/v1](https://doi.org/10.21203/rs.3.rs-11961451/v1).

`CITATION.cff` gives how to cite it.

## What the study does

Gene regulatory networks inferred from single-cell data are routinely used to
predict what happens when a transcription factor is removed. This study holds
that prediction to the removal measured in the same cells. Six pilots of
increasing stringency target one factor, SP1. Pilots 1 to 5 infer the network
from observational data: CellOracle from promoters in pilot 1, and an
adaptation of SCENIC+ from transcriptome and chromatin in pilots 2 to 5, ending
with network, chromatin and validation data from the same cell line. Pilot 6
keeps that cell line and comparator and changes only the source of the training
signal: GEARS, trained on measured perturbations that never included SP1.

The comparator is the CRISPRi knockout of SP1 measured by genome-wide
Perturb-seq in K562. Two further tests decide how pilot 6 is read: whether its
prediction beats the mean response of its own training perturbations, and
whether it resembles the SP1 knockout more than the other strong knockouts of
the same screen. A putative pharmacological inhibitor of SP1, Plicamycin, is
compared with the knockout as well.

Observational inference failed in all five settings, including the one with
network, chromatin and validation data from the same cell line. The
perturbation-trained model correlated with the measured knockout but passed
neither of the two tests, and Plicamycin reproduced only part of the knockout.

## Reproduce every number, table and figure

No cluster, GPU or primary dataset is needed for this part. The derived result
tables are in `results/`, and everything the manuscript quotes is regenerated
from them:

```bash
python -m pip install -r env/requirements-paper.txt
python scripts/run_all.py
```

`run_all.py` chains eleven steps and stops at the first error:

| step | script | what it does |
|---|---|---|
| 1 | `scripts/gears/14_trivial_reference_tests.py` | the two tests of pilot 6, and the alignments of every prediction with the knockout normalised for library size |
| 2 | `scripts/gears/16_sp1_go_neighbours.py` | the neighbours of SP1 in the Gene Ontology graph through which GEARS represents it |
| 3 | `scripts/gears/12_drug_vs_ko_common_universe.py` | Plicamycin against the knockout over the genes shared by the three signatures, knockout without library-size normalisation |
| 4 | the same script with `--suffix _norm` | the same with the normalised knockout |
| 5 | `scripts/paper_statistics.py` | reads the result files and writes `paper/results/paper_statistics.json`, recording for every value the file it came from |
| 6 | `scripts/heterogeneity_and_mapping.py` | heterogeneity across cell lines and the gene identifier mapping |
| 7 | `scripts/power_analysis.py` | the smallest effect each negative test could resolve and its power |
| 8 | `scripts/multiplicity_and_ci.py` | the global Benjamini-Hochberg family, under two policies, and the confidence intervals |
| 9 | `scripts/make_supplementary.py` | writes `paper/latex/02_Article_Supplementary.tex`, the four Additional files |
| 10 | `scripts/make_figures.py` | the four figures in `paper/figures/`, from the JSON records only |
| 11 | `scripts/check_manuscript_numbers.py` | compares the LaTeX text, including the values printed inside the figures, with the data and fails on any mismatch |

The JSON records in `paper/results/`, the supplementary LaTeX file and the PNG
figures come out byte-identical to the versioned ones. The PDF figures can
differ by a few bytes between machines, because floating-point differences in
the plotted coordinates change the compressed stream, while the content is the
same. To compile the manuscript, with a TeX distribution that provides
`pdflatex` and `bibtex`:

```bash
cd paper && bash build_paper.sh      # writes paper/manuscript.pdf
```

Two further checks read only the LaTeX sources: `scripts/check_bibliography.py`
(every citation has an entry, every entry a DOI, no orphans) and
`scripts/check_crossrefs.py` (duplicate and undefined cross-references).

## Pilot 2 and the curated collections of SP1 targets

Two scripts outside the chain produce the recovery rates against four curated
collections (TRRUST v2, CollecTRI, ENCODE-ChEA and TRANSFAC/JASPAR):

```bash
python scripts/celloracle_scenicplus/overlap_test_official.py
python scripts/celloracle_scenicplus/overlap_sensitivity.py
```

These collections are updated in place by their maintainers, so the reported
figures reproduce only against the versions downloaded on 22 April 2026. Three
of the four are in `snapshots/canonical_2026-04-22/`. The fourth, the
TRANSFAC/JASPAR library of Enrichr, is built in part from TRANSFAC and is not
redistributed. The scripts seed their cache (`CANONICAL_CACHE`, by default
`.cache/canonical/`) from the snapshot, download what is missing, and print for
each file whether it is identical to the one the reported figures came from.
The checksums of all four are in `docs/canonical_snapshot_2026-04-22.sha256`.

## Layout

```
paper/        LaTeX sources (paper/latex/), figures, JSON records, build_paper.sh and manuscript.pdf
scripts/      the eleven-step chain, the checks of the manuscript and the two cluster pipelines:
              celloracle_scenicplus/  CellOracle and SCENIC+, pilots 1 to 5
              gears/                  GEARS, pilot 6, and the two tests that decide its reading
results/      derived result tables and the scheduler log of every job that produced them
env/          pinned environments: one per method on the cluster, and requirements-paper.txt
docs/         DATA.md (every dataset, identifier, size and checksum) and the snapshot checksums
snapshots/    the three redistributable curated collections, as downloaded
```

## Data

The primary datasets are public and are not redistributed: Tahoe-100M, the
Replogle et al. 2022 K562 Perturb-seq data, the Nadig et al. 2025 HepG2 data,
the GEARS training set, the ENCODE ATAC-seq peaks and the cisTarget databases.
`docs/DATA.md` lists each one with its persistent identifier, licence, the
exact files used, their sizes and the checksums checked against the public
record.

## The cluster pipelines

Network inference and model training ran on a SLURM cluster, on matrices of
several hundred gigabytes, and are not part of the single command above. What
is here is what is needed to run them again given the data and the compute:
the scripts, the job scripts, their parameters, and the scheduler log of every
job that produced a reported result, under `results/*/logs/`. The logs are the
verbatim output of each job, with the paths of the cluster replaced by
`$LUSTRE` (scratch), `$STORE2` (permanent storage) and `$HOME`, the variables the
cluster scripts read (`scripts/README.md` explains how to set them outside
CESGA). Three conda environments are pinned in `env/`
and built by the `00_setup_*.sh` scripts:

| environment | pilots | file |
|---|---|---|
| CellOracle 0.20.0, Python 3.10 | 1 | `env/requirements-celloracle.txt` |
| SCENIC+ 1.0a2, Python 3.11 | 2 to 5 | `env/requirements-scenicplus.txt` |
| GEARS with PyTorch 2.1.2 and CUDA 12.1, Python 3.10 | 6 | `env/requirements-gears.txt` |

`scripts/README.md` lists the environment variables the cluster scripts read.
None of them is needed to run the eleven-step chain.

## What is in `results/`

`results/README.md` gives one line per folder, and each folder has its own
README with every file, the script and job that produced it, and the table or
figure of the manuscript that uses it. `paper/results/paper_statistics.json`
records, next to every value, the file in `results/` it was read from.

## Licences

The code is released under the MIT licence (`LICENSE`). The results, figures,
manuscript sources and documentation are released under CC BY 4.0.
`LICENSES/README.md` lists which files fall under which licence. Two parts are
third-party material under their own terms: the LaTeX class and styles in
`paper/latex/theme/`, and the curated collections in `snapshots/`.
`THIRD_PARTY_NOTICES.md` lists each file, its origin and its licence.

## Funding and acknowledgements

Grant PID2024-162441OA-I00 funded by MICIU/AEI/10.13039/501100011033 and by
"ERDF/EU". This work was also supported by RePo-SUDOE, project reference
S1/1.1/P0033, co-financed by the Interreg Sudoe Programme through the European
Regional Development Fund (ERDF). This research project was made possible
through the access granted by the Galician Supercomputing Center (CESGA) to its
supercomputing infrastructure.

## Contact

Carlos Fernandez-Lozano, carlos.fernandez@udc.es, ORCID 0000-0003-0413-5677.
