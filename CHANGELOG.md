# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.2.0] - 2026-12-13

Adds the summary steps of the Nextflow version of EVEREST
([everest_nf](https://github.com/agudeloromero/everest_nf)), so both pipelines
produce the same final tables.

### Added
- Contig statistics in the summaries: Length, Bases, Coverage, Reads and RPKM from
  BBMap, and GC content from BBMap covstats (`scr/bbmap_process.py`,
  `scr/merge_summary_bbmap.py`).
- `lca_taxonomic_rank_manual`: MMseqs2 "no rank" calls are given the lowest rank with
  a classified name (`scr/update_taxonomic_rank_manual.py`).
- Final cohort tables `EVEREST/Summary_stats/EVEREST_nt_summary.txt` and
  `EVEREST_aa_summary.txt` (`scr/everest_combine_summaries.py`).
- `SMK/08_Summary_stats.smk` and `envs/python.yml` to run these steps.
- Config options `run_virsorter` and `bbmap_coverage_reads`. The defaults keep the
  0.1.0 behaviour; `False` and `"dedup_norm"` match everest_nf.
- Optional Baltimore table v3 (ICTV 2024) in `config/config.yaml`.
- Tests on mock data (`tests/`), continuous integration, release workflow,
  `.gitignore` and this changelog.

### Changed
- Per-sample summaries are named `<sample>_summary_{nt,aa}.txt` and cohort tables
  `EVEREST_cohort_{nt,aa}.txt` (were `<sample>_{nt,aa}_summary_mmseqs2.txt` and
  `Summary_{nt,aa}_mmseqs2.txt`), as in everest_nf.
- The R summary scripts run both from Snakemake and from the command line, so the
  same scripts serve both pipelines.
- `CITATION.cff`: author list and ORCID iDs corrected.
- README: corrected the conda command (`conda env create`) and config path.

### Removed
- `SMK/08_Summary_contigs.smk` (never included in the workflow) and
  `SMK/05_Cleaning_contigs_GC_LC.smk` (GC now comes from BBMap covstats).
- `.DS_Store` from the repository.

## [0.1.0] - 2024-01-11

First release, archived on Zenodo (DOI
[10.5281/zenodo.10487446](https://doi.org/10.5281/zenodo.10487446)).

[Unreleased]: https://github.com/agudeloromero/EVEREST_meta/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/agudeloromero/EVEREST_meta/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/agudeloromero/EVEREST_meta/releases/tag/v0.1.0
