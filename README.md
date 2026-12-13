**EVEREST-meta (pipEline for Viral assEmbly and chaRactEriSaTion for METAgenomics)**

**This version, meta, is adapted for paired-end and single-end reads.**
[![CI](https://github.com/agudeloromero/EVEREST_meta/actions/workflows/ci.yml/badge.svg)](https://github.com/agudeloromero/EVEREST_meta/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/agudeloromero/EVEREST_meta)](https://github.com/agudeloromero/EVEREST_meta/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.10487445.svg)](https://doi.org/10.5281/zenodo.10487445)

The DOI above always points to the latest release. To cite a specific version use its version DOI (v0.2.0: [10.5281/zenodo.25150849](https://doi.org/10.5281/zenodo.25150849); v0.1.0: [10.5281/zenodo.10487446](https://doi.org/10.5281/zenodo.10487446)).

EVEREST is a snakemake pipeline for virus discovery, its main purpose is to characterise phage genomes isolates but can be also used for all the virome.

**Running EVEREST:**

1. Clone EVEREST repository.
```
(base)$ git clone --recursive https://github.com/agudeloromero/EVEREST_meta.git
```

2. Create everest environment
Creating conda environment for Snakemake and EVEREST from the file everest.yml, provided in this repository.
```
(base)$ conda env create -n everest -f everest.yml
(base)$ conda activate everest
(everest)$
```

3. Databases for EVEREST are available here: [https://zenodo.org/records/8404860](https://zenodo.org/records/8404860).

**How to run EVEREST:**

* Edit config/config.yaml file to point the input, output and databases directories.
* The databases include the human genome as a reference to get rid off those reads. However, this link can be changed by an alternative genome. Example of how to download other genomes of interest can be seen here [https://github.com/agudeloromero/Reference_Genomes](https://github.com/agudeloromero/Reference_Genomes).
```
$ conda activate everest
(everest)$ snakemake --use-conda -j 2 --keep-going
```
Input directory should contain the .fastq.gz files to analyse ( -j option have to be set depending on number of available cores).
Files are expected to be named as "name_R1" and "name_R2" plus extension. In case you need to rename then, please see this example (https://github.com/agudeloromero/rename_fastq_files).

4. Main outputs (from v0.2.0, same tables as [everest_nf](https://github.com/agudeloromero/everest_nf)):

| File | Content |
|---|---|
| `EVEREST/Summary/<sample>_summary_{nt,aa}.txt` | Per-sample MMseqs2 LCA taxonomy, Baltimore group and best hit |
| `EVEREST/Summary/EVEREST_cohort_{nt,aa}.txt` | All samples, taxonomy only (was `Summary_{nt,aa}_mmseqs2.txt` in v0.1.0) |
| `EVEREST/Summary_stats/EVEREST_{nt,aa}_summary.txt` | All samples, taxonomy + contig stats (Length, Bases, Coverage, Reads, RPKM, GC) + `lca_taxonomic_rank_manual` |

`lca_taxonomic_rank_manual` replaces MMseqs2 "no rank" calls with the lowest rank that has a classified name.

Options in `config/config.yaml` (defaults keep the v0.1.0 behaviour):
* `run_virsorter: True` – VirSorter2 before CheckV. `False` runs CheckV on all length-filtered contigs.
* `bbmap_coverage_reads: "raw"` – reads mapped to viral contigs for coverage/RPKM. `"dedup_norm"` uses the host-removed, deduplicated, normalised reads.
* `BALTIMORE` – Baltimore table; v2 (ICTV 2021) by default, v3 (ICTV 2024) available.

5. Summary files can be explored with everest shiny app:
[https://agudeloromero.shinyapps.io/everest/](https://agudeloromero.shinyapps.io/everest/)

**Testing**

`tests/run_tests.sh` runs the summary steps on small mock data and checks the result against `tests/expected`, then does a dry run of the whole workflow for every sequencing mode. It needs Snakemake, Python with pandas and R:
```
(everest)$ bash tests/run_tests.sh
```
The same tests run automatically on GitHub for every push and pull request.

**Versions and changes**

See [CHANGELOG.md](CHANGELOG.md). Releases are created by pushing a version tag (for example `v0.2.0`); each release is archived on Zenodo with its own DOI.
