# Snapshot of the curated SP1 target collections, 22 April 2026

Three of the four third-party collections used by pilot 2 and by Table 5 of the
manuscript, exactly as downloaded on 2026-04-22. These resources are updated in
place by their maintainers, so the published percentages and folds reproduce
only against these files. Their SHA-256 checksums, and the checksum of the
fourth collection, are in `docs/canonical_snapshot_2026-04-22.sha256`.

| file | source | licence | SP1 targets |
|---|---|---|---|
| `trrust_rawdata.human.tsv` | TRRUST v2, https://www.grnpedia.org/trrust/data/trrust_rawdata.human.tsv | CC BY-SA 4.0 | 472 |
| `collectri_sp1.tsv` | CollecTRI through OmniPath, https://omnipathdb.org/interactions?fields=sources,references&genesymbols=1&organisms=9606&resources=CollecTRI&license=academic | composite, served under OmniPath's academic licence | 1,335 |
| `enrichr_ENCODE_ChEA.txt` | Enrichr library ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X, https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X | Enrichr, freely downloadable | 707 |

The fourth collection, the Enrichr library `TRANSFAC_and_JASPAR_PWMs` (3,133 SP1
targets), is built in part from TRANSFAC and is not redistributed here. The
scripts download it from https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=TRANSFAC_and_JASPAR_PWMs
and report whether the copy obtained matches the published checksum.

These files are third-party data and are not covered by the licences of this
repository. Please cite Han et al. 2018 (TRRUST), Muller-Dott et al. 2023 and
Turei et al. 2021 (CollecTRI, OmniPath), and Chen et al. 2013, Kuleshov et al.
2016 and Xie et al. 2021 (Enrichr) when using them.

`scripts/celloracle_scenicplus/overlap_test_official.py` and
`overlap_sensitivity.py` seed their cache (`CANONICAL_CACHE`, by default
`.cache/canonical/`) from this directory and print, for each file used, whether
it is identical to the snapshot.
