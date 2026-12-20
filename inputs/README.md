# Source data

Run `python download_data.py --all` from the repository root to retrieve the cohort and Sandpiper files as well as the figure inputs.

## Cohort

The [source inventory](cohort/sources.tsv) records URLs, versions and checksums for the upstream files. The release includes the November 2024 Branchwater accession list, geographic assignments, and the run, study, sample and registry tables. See [Microbiome Repo v1.34.2](https://github.com/OlmLab/microbiome_repo-data/releases/tag/data-v1.34.2).

## Bacterial and archaeal profiles

The Sandpiper directory contains the specimen summary and three species abundance tables. The abundance profiles come from [Sandpiper v2.0.1](https://zenodo.org/records/20437114), GTDB R232, distributed with [Microbiome Repo v1.35.0](https://github.com/OlmLab/microbiome_repo-data/releases/tag/data-v1.35.0).

## Viral profiles

The [reference record](virome/reference_lock.json) documents the genome collections. The [parameter record](virome/parameter_lock.json) documents the profiling settings. The figure inputs include the filtered viral abundance matrix and taxonomy for all 7,033 retained vOTUs. The original sketch collection and joint reference index are external inputs.

## Third-party code

The [TwinsUK analysis script](twinsuk/2.1.Phage_species_ggraph_network_POSITIVE_SCRIPT.R) is included with its [MIT license](twinsuk/LICENSE). See the [original code](https://github.com/PanayiotisLouca/twinsuk-phageome-analysis/tree/41349dabc21ae532a775d6af1f2c4d69d6e1cc2a) and the [Figure 5 data notices](../visualization/fig5/rds/inputs/THIRD_PARTY_NOTICES.txt).
