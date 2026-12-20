# Gut Virome Atlas

## Code supplement

[Code and data](https://github.com/zhai199887/Microbiomap-analysis/releases/download/v1.2.0/Microbiomap-analysis-complete.zip) for “Integration of 135,002 samples reveals ecological links between the human gut virome and bacterial communities”.

### Processing

* [00_cohort.py](pipeline/00_cohort.py) identifies human gut shotgun metagenomes in the Sequence Read Archive and groups sequencing runs by sample.
* [01_sandpiper.py](pipeline/01_sandpiper.py) matches samples to Sandpiper and extracts bacterial and archaeal species profiles.
* [02_profile_viruses.py](pipeline/02_profile_viruses.py) combines the sketches for each sample and estimates the fraction of sample hash weight assigned to each viral operational taxonomic unit (vOTU).
* [03_viral_table.py](pipeline/03_viral_table.py) assembles the viral abundance matrix.
* [04_export_excel.py](pipeline/04_export_excel.py) filters bacterial species and vOTUs across the 135,002 samples with paired profiles. The [Zenodo dataset](https://zenodo.org/records/25444128) contains the full and filtered abundance matrices and [samples.csv](tables/matrices/samples.csv). The sample_key column links each sample to its abundance profiles.

### Analysis

* [Figure1.R](visualization/fig1/Figure1.R) calculates vOTU prevalence, richness and Shannon diversity and estimates the number of viral taxa detected as samples are added.
* [Figure2.R](visualization/fig2/Figure2.R) compares diversity across world regions, performs principal coordinates analysis and tests regional clustering by permuting the region labels.
* [Figure3.R](visualization/fig3/Figure3.R) fits mixed-effects models for regional differences in viral abundance and uses principal component analysis to identify the vOTUs that account for variation within each region.
* [Figure4.R](visualization/fig4/Figure4.R) compares viral diversity and phylogenetic structure across population groups and examines the genomic features of the infant and elderly clades.
* [Figure5.R](visualization/fig5/Figure5.R) compares viral and bacterial genera across age groups, clusters taxa by their age profiles and compares phages with their predicted bacterial hosts.
* [Figure6.R](visualization/fig6/Figure6.R) compares taxonomic and functional composition across countries and age groups and identifies KEGG orthologs shared by viruses and bacteria.
* [Figure7.R](visualization/fig7/Figure7.R) estimates the contributions of geography, industrialization, host characteristics and bacterial community composition to variation in the gut virome.

### Visualization

[Run_Figures.R](pipeline/Run_Figures.R) runs the seven figure scripts in order. Each script reads the saved results in the corresponding rds directory.

* [Figure1.R](visualization/fig1/Figure1.R) generates Figure 1, Figures S2–S3 and Table S2.
  * Figure 1 uses samples.csv, viruses_filtered.csv, votu_taxonomy_7033.csv and screening_flow.tsv from [tables/matrices](tables/matrices/).
  * The [Figure 1 data](visualization/fig1/rds/) include viral_profiles.rds, specimen_diversity.rds, rank_abundances.rds, rank_statistics.rds and votu_accumulation.rds.
* [Figure2.R](visualization/fig2/Figure2.R) generates Figure 2, Figures S4–S15 and Tables S3–S6.
  * The [Figure 2 data](visualization/fig2/rds/) include specimen_regions.rds, regional_shannon_resampling.rds, nmds.rds, regional_votu_gain.rds and db_bootstrap_results.rds.
* [Figure3.R](visualization/fig3/Figure3.R) generates Figure 3, Figures S16–S20 and Tables S7–S13.
  * The [Figure 3 data](visualization/fig3/rds/) include differential_abundance.rds and regional_variance_scores.rds. The estimates for phyla, classes, orders, genera and families are in [Tables S9–S13](visualization/fig3/).
* [Figure4.R](visualization/fig4/Figure4.R) generates Figure 4, Figures S21–S24 and Tables S14–S21.
  * The [Figure 4 data](visualization/fig4/rds/) include tree_display_selection.rds, diversity_group_statistics.rds and phylogenetic_structure_s22.rds. The annotations for panels G and H are in [functional_analysis](visualization/fig4/rds/functional_analysis/).
* [Figure5.R](visualization/fig5/Figure5.R) generates Figure 5, Figures S25–S28 and Tables S22–S31.
  * Bacterial abundances are read from bacteria_filtered.csv in [tables/matrices](tables/matrices/).
  * The [Figure 5 data](visualization/fig5/rds/) include age_viral_genus_LMM.rds, age_bacterial_genus_LMM.rds, age_temporal_subsets.rds and age_host_summary.rds.
* [Figure6.R](visualization/fig6/Figure6.R) generates Figure 6, Figures S29–S33 and Tables S32–S39.
  * The [Figure 6 data](visualization/fig6/rds/) include group_composition.rds, shared_ko_profiles.rds, viral_ko_breadth.rds and clade_functions.rds.
* [Figure7.R](visualization/fig7/Figure7.R) generates Figure 7, Figure S34 and Table S40.
  * The [Figure 7 data](visualization/fig7/rds/) include geographic_ordination.rds, population_tests.rds, variance_partitioning.rds and diversity_tables.rds.
