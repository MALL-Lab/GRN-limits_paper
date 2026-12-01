# Scripts

## Regenerating the manuscript

Every number, table and figure of the manuscript is regenerated from the result
files in the repository with one command, on an ordinary machine:

```bash
python -m pip install -r env/requirements-paper.txt   # once
python scripts/run_all.py
```

`env/requirements-paper.txt` pins pandas, NumPy, SciPy, Matplotlib and PyMuPDF
for Python 3.12. `run_all.py` runs the eleven steps below in this order and
stops at the first error. They are listed to show what each one does, not to be
run one at a time: running only `paper_statistics.py`, for instance, rewrites
its JSON and leaves the other three JSON files, the supplementary material and
the figures stale.

```bash
python scripts/gears/14_trivial_reference_tests.py     # trivial reference, specificity, v3 tables and normalised TSVs
python scripts/gears/16_sp1_go_neighbours.py           # SP1 neighbours in the GEARS GO graph, needs gears/14
python scripts/gears/12_drug_vs_ko_common_universe.py  # drug against KO on the common universe, unnormalised comparator
python scripts/gears/12_drug_vs_ko_common_universe.py --aligned results/gears_pilot/gears_vs_gwps_aligned_v3.csv \
    --ko-col real_log_norm --suffix _norm               # the same with the normalised comparator
python scripts/paper_statistics.py                     # primary CSV/TSV files -> paper_statistics.json
python scripts/heterogeneity_and_mapping.py            # Cochran Q, I2 and identifier mapping
python scripts/power_analysis.py                       # power per pilot, needs paper_statistics.json
python scripts/multiplicity_and_ci.py                  # global FDR and intervals, needs the same JSON
python scripts/make_supplementary.py                   # Additional files 1 to 4, needs power and multiplicity
python scripts/make_figures.py                         # the four figures, from the JSON files
python scripts/check_manuscript_numbers.py             # checks the .tex against the data and fails on any mismatch
```

The first four steps, three GEARS scripts, read only files in the repository and
write the aligned tables and JSON files in `results/` that `paper_statistics.py`
reads. The four
JSON files go to `paper/results/`, the Additional files to
`paper/latex/02_Article_Supplementary.tex` and the figures to `paper/figures/`.
The last step compares the numbers in the main text and in the Additional files
with those JSON files, and the numbers printed inside the figures as well. It
reads the figures with PyMuPDF, and skips that part with a warning when PyMuPDF
is not installed.

The chain is deterministic. No output carries a timestamp, the bootstrap of
`gears/14_trivial_reference_tests.py` uses a fixed seed, and `make_figures.py`
writes the PDFs without a creation date. A rerun on unchanged inputs on the
same machine should therefore leave `git status` clean. On another machine the
PDF figures can differ in a few bytes of their compressed stream, with the
same content.

## Additional checks

Two more scripts check the LaTeX sources in `paper/latex/`. They are not part
of the chain.

| script | what it checks | outcome |
|---|---|---|
| `check_bibliography.py` | every citation in the main text has an entry in `references.bib`, every entry is cited, and every entry has a DOI | fails otherwise |
| `check_crossrefs.py` | in the main text and the Additional files, adjacent duplicate references such as "Figure 1 and Figure 1" and references to undefined labels, plus labels that nothing references | fails on the first two, warns on the third |

## Pilot 2 without the cluster

`celloracle_scenicplus/overlap_test_official.py` and
`celloracle_scenicplus/overlap_sensitivity.py` compute the pilot 2 results: the
overlap of the SCENIC+ SP1 regulon of A549 with four curated collections of SP1
targets, namely TRRUST v2, CollecTRI through OmniPath, and the Enrichr libraries
ENCODE and ChEA Consensus and TRANSFAC and JASPAR PWMs. They are not part of the
chain and run in the same environment. Their inputs
(`eregulons_official_A549.tsv` and `tf2g_official_A549.tsv`) and their outputs
(`overlap_test_official_A549.tsv` and `overlap_sensitivity_A549.tsv`) are
versioned in `results/scenicplus_official/`.

```bash
python scripts/celloracle_scenicplus/overlap_test_official.py
python scripts/celloracle_scenicplus/overlap_sensitivity.py
```

The collections are cached in `CANONICAL_CACHE`, by default `.cache/canonical/`
in the repository root, which is not versioned. Both scripts seed the cache
from `snapshots/canonical_2026-04-22/`, which holds three of the four
collections exactly as they were downloaded on 22 April 2026, and never
overwrite a file already in the cache. The fourth, the TRANSFAC and JASPAR
library, is not redistributed, so `overlap_test_official.py` downloads it from
Enrichr. Both scripts then check every collection against
`docs/canonical_snapshot_2026-04-22.sha256` and report, for each one, whether
it is identical to the snapshot. These databases are updated in place by their
maintainers, so the published values reproduce only when all four match.

`overlap_sensitivity.py` reads the four collections from the cache and
downloads nothing, so it runs after `overlap_test_official.py`. If a collection
cannot be obtained, `overlap_test_official.py` stops without writing a partial
table.

The curated collections are cached in three different ways across the
repository: the two scripts above use `CANONICAL_CACHE`,
`gears/03_overlap_test_gears.py` uses the fixed directory
`/tmp/gears_overlap_cache`, and `celloracle_scenicplus/02_scenic_plus_official.py`
obtains CollecTRI through decoupler, with the OmniPath API as a fallback.

## What needs the cluster

Network inference and model training run on the cluster. Their inputs are the
Tahoe-100M shards and the Replogle and Nadig h5ad files, hundreds of gigabytes
that are not in the repository. `docs/DATA.md` lists every dataset with the identifier needed to
download it. The `.sbatch` files in each folder are the SLURM job scripts.

- `celloracle_scenicplus/`: CellOracle and SCENIC+, pilots 1 to 5.
- `gears/`: GEARS, pilot 6. Training (`02_train_predict_sp1.py` and
  `10_train_predict_multiseed.py`) runs on a GPU node through
  `run_gears_full.sbatch` and `run_gears_multiseed.sbatch`. `13_` and `15_`,
  which prepare the inputs of the trivial reference tests, need only CPU. The
  folder has its own README with the order of its scripts.

### The three cluster environments

There is one environment per method, and they are incompatible with each other.
Each setup script creates a conda environment in `$STORE2/conda/` and installs
the main packages at the versions pinned in `env/requirements-<method>.txt`.
`STORE2` is the permanent storage of CESGA FinisTerrae III, where the analysis
ran, which defines it for every user. On another system it has to be set to a
permanent directory first, like `LUSTRE` for scratch (see the variables below).
Each setup script finishes by running `celloracle_scenicplus/check_env_pins.py`, which compares
the installed version of each package it is given with its pin and fails on any
difference.

```bash
bash scripts/celloracle_scenicplus/00_setup_env.sh            # CellOracle 0.20.0, Python 3.10.20
bash scripts/celloracle_scenicplus/00_setup_scenicplus_env.sh # SCENIC+, Python 3.11.8
bash scripts/gears/00_setup_gears_env.sh                      # GEARS, Python 3.10.20, PyTorch 2.1.2 with CUDA 12.1
```

They are run interactively, not through `sbatch`, and load the `cesga/system`
and `miniconda3` modules of the cluster they were written for. On another
cluster, those two module loads are replaced by however conda is loaded there.
`CELLORACLE_ENV` and `GEARS_ENV` change the install location of the first and
the third.

SCENIC+ and its dependencies pycisTopic and pycistarget are not on PyPI.
`00_setup_scenicplus_env.sh` clones the three repositories into
`$STORE2/scenicplus_src` and checks out the commit that
`env/requirements-scenicplus.txt` declares for each of them.

`env/requirements-gears.txt` cannot be installed with `pip install -r` as it
stands: `torch==2.1.2+cu121` is not on PyPI and needs the PyTorch index.
`00_setup_gears_env.sh` therefore installs torch and torchvision separately,
with an explicit `--index-url`.

## Environment variables read by the scripts

| variable | read by | purpose |
|---|---|---|
| `LUSTRE`, `STORE2` | the cluster scripts | roots of scratch and permanent storage. CESGA FinisTerrae III defines both for every user, and on another system they have to be set to a scratch and a permanent directory. Most scripts fall back to the placeholders `/path/to/LUSTRE` and `/path/to/STORE2`, but `01_extract_replogle_k562.py` and `11_crispr_validation_nadig_hepg2.py` in `celloracle_scenicplus/` require the ones they use |
| `CELL_LINE_NAME` | `celloracle_scenicplus/config.py`, imported by the `01_` to `08_` scripts and `drug_annotation.py` of that folder | cell line of the run, one of the keys of `CELL_LINE_MAP` in `config.py` (A549, H460, SW480, PANC1, HEPG2C3A and K562, plus aliases). A549 when unset |
| `SCPLUS_N_ESTIMATORS` | `celloracle_scenicplus/02_scenic_plus_official.py`, `12_canonical_ground_truth.py` | number of estimators of the gradient boosting regressors, 200 by default. Any other value writes to `gbm_sensitivity/n<N>/` |
| `GEARS_SEED` (required) | `gears/10_train_predict_multiseed.py` | seed of the replicate |
| `GEARS_EPOCHS` | `gears/02_`, `gears/10_` | training epochs, 5 by default |
| `GEARS_DATA_DIR` | `gears/01_`, `02_`, `10_` | GEARS input dataset |
| `GEARS_OUT_DIR` | `gears/02_`, `03_`, `05_` | outputs of the primary run |
| `GEARS_SIG` | `gears/03_`, `05_` | predicted SP1 knockout signature, by default in `GEARS_OUT_DIR` |
| `GEARS_MULTISEED_DIR` | `gears/10_`, `11_` | outputs of the seeded replicates |
| `GEARS_ALIGNED` | `gears/11_` | aligned table written by `gears/05_`, from which the measured knockout is read |
| `GWPS_BULK` | `gears/05_`, `08_`, `13_` | Replogle GWPS bulk h5ad |
| `GWPS_NORM_BULK`, `GEARS_PROCESSED`, `NADIG_HEPG2` | `gears/13_` | Replogle bulk normalised by its authors, GEARS training data and Nadig HepG2 h5ad |
| `TRIVIAL_INPUTS`, `TRIVIAL_DERIVED_DIR` | `gears/13_` | inputs of the trivial reference tests, and matrices derived from the strong knockouts |
| `TRIVIAL_OUT_DIR` | `gears/13_`, `15_` | compact outputs, versioned in `results/trivial_references/` |
| `SCENIC_K562_DIR`, `SCENIC_SIG` | `gears/08_` | SCENIC+ output directory for K562 and its SP1 knockout signature |
| `CANONICAL_CACHE` | `overlap_test_official.py`, `overlap_sensitivity.py` | cache of the curated collections (see above) |
| `EREGULONS_A549` | `overlap_test_official.py` | input eRegulons, by default the versioned file |
| `TF2G_A549` | `overlap_sensitivity.py` | input TF-to-gene table, by default the versioned file |
| `CELLORACLE_ENV`, `GEARS_ENV` | `00_setup_env.sh`, `00_setup_gears_env.sh` | install location of the environment |
