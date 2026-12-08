# *Amphibiicola*, a sister genus of *Akkermansia* from amphibian guts

Code, figures and supplementary tables for the manuscript

> Shadmani L, et al. *Amphibiicola*, a sister genus of *Akkermansia* from amphibian guts, reveals ancestral mucin-associated genes and lineage-specific gene loss. In preparation.

## Overview

*Amphibiicola* is a genus of Akkermansiaceae described from 105 metagenome-assembled genomes (MAGs) recovered from amphibian gut metagenomes. The study places it as the closest known sister lineage of *Akkermansia* and compares gene content across *Amphibiicola*, *Akkermansia* and other Akkermansiaceae genera, including mucin-associated carbohydrate-active enzymes, the oxidative pentose phosphate pathway and nitrogen regulation.

## Data availability

- Metagenomic reads and the 54 *Amphibiicola* MAGs generated in this study have been submitted to NCBI under BioProject PRJNA1515299 (BioSamples SAMN62902841 to SAMN62902894). The designated type genome, UHM1073.23039_R.bin.125, is associated with BioSample SAMN62902842 and SRA run SRR40286475.
- The other 51 *Amphibiicola* genomes are available from the Earth Hologenome Initiative catalog ([Gaun et al. 2025, *GigaScience* 14:giaf102](https://doi.org/10.1093/gigascience/giaf102)).
- The proposed names *Amphibiicola* gen. nov. and *Amphibiicola occulta* sp. nov. have been submitted to the SeqCode Registry ([seqco.de/r:k6dtdm83](https://seqco.de/r:k6dtdm83)).

## Taxonomy

- Reference genomes and taxonomic names: GTDB release r226 (GTDB-Tk v2.4.1).
- Updated classification: the 105 *Amphibiicola* genomes were also classified against GTDB release r232 (GTDB-Tk v2.8.0), released after the primary analyses, which assigns them to the placeholder genus CAZNVW01.

## Repository layout

- [`figures/`](figures): manuscript figures (PDF)
- [`tables/`](tables): Supplementary Tables S1 to S17 (TSV) and the supplementary workbook
- [`scripts/`](scripts): analysis scripts
- [`jobs/`](jobs): SLURM job scripts
- [`logs/`](logs): run logs
- [`docs/`](docs): full script index, checks behind statements in the manuscript, extra figures

Scripts in `scripts/` and `jobs/` share one numbered series. The number identifies a script; it is not a run order.

## Figures and tables

### Main figures

- **Figure 1.** Genus delimitation: pruned bac120 phylogeny with AAI and POCP matrices. File: [`Figure1_genus_delimitation.pdf`](figures/Figure1_genus_delimitation.pdf). Script: [`178_fig_delim58_panel_785.py`](scripts/178_fig_delim58_panel_785.py).
- **Figure 2.** Orthogroup occupancy and functional composition of the polarized sets. File: [`Figure2_orthogroup_polarity.pdf`](figures/Figure2_orthogroup_polarity.pdf). Script: [`80_fig_orthogroup_polarity.py`](scripts/80_fig_orthogroup_polarity.py).
- **Figure 3.** Prevalence of mucin-associated CAZyme families. File: [`Figure3_mucin_prevalence.pdf`](figures/Figure3_mucin_prevalence.pdf). Script: [`138_fig4_mucin_with_free.py`](scripts/138_fig4_mucin_with_free.py).
- **Figure 4.** Oxidative PPP and nitrogen regulatory gene prevalence. File: [`Figure4_ppp_nitrogen.pdf`](figures/Figure4_ppp_nitrogen.pdf). Script: [`217_fig4_ppp_nitrogen.py`](scripts/217_fig4_ppp_nitrogen.py).
- **Figure 5.** *Amphibiicola*-matching 16S rRNA variants across herpetofauna. File: [`Figure5_host_abundance.pdf`](figures/Figure5_host_abundance.pdf). Script: [`97_fig_host_abundance.py`](scripts/97_fig_host_abundance.py).

### Supplementary figures

- **Figure S1.** Collapsed 785-genome bac120 phylogeny. File: [`FigureS1_placement_785tip.pdf`](figures/FigureS1_placement_785tip.pdf). Script: [`176_figS2_785_render.py`](scripts/176_figS2_785_render.py).
- **Figure S2.** AAI against POCP for all pairs of genus-delimitation representatives. File: [`FigureS2_aai_pocp_scatter.pdf`](figures/FigureS2_aai_pocp_scatter.pdf). Script: [`136_fig_aai_pocp_scatter.py`](scripts/136_fig_aai_pocp_scatter.py).
- **Figure S3.** Count gene-content reconstruction on the species tree. File: [`FigureS3_count_reconstruction.pdf`](figures/FigureS3_count_reconstruction.pdf). Script: [`186_fig_s5_count_tree.py`](scripts/186_fig_s5_count_tree.py).
- **Figure S4.** *zwf*-*opcA* linkage across Akkermansiaceae. File: [`FigureS4_ppp_operon.pdf`](figures/FigureS4_ppp_operon.pdf). Script: [`190_fig_ppp_operon_v3.py`](scripts/190_fig_ppp_operon_v3.py).
- **Figure S5.** Chitin- and chitosan-associated CAZyme prevalence. File: [`FigureS5_chitin_panel.pdf`](figures/FigureS5_chitin_panel.pdf). Script: [`107_fig6_chitin_panel.py`](scripts/107_fig6_chitin_panel.py).

### Supplementary tables

- **Table S1.** Host animals. File: [`TableS1_host_metadata.tsv`](tables/TableS1_host_metadata.tsv). Scripts: [`175_build_table_s3_locality.py`](scripts/175_build_table_s3_locality.py), [`180_format_table_s3.py`](scripts/180_format_table_s3.py).
- **Table S2.** Genome quality and assembly statistics. File: [`TableS2_genome_quality.tsv`](tables/TableS2_genome_quality.tsv). Scripts: [`99_fix_table_s1_columns.py`](scripts/99_fix_table_s1_columns.py), [`140_add_n50_tableS1.py`](scripts/140_add_n50_tableS1.py), [`150_cluster_completeness_check.py`](scripts/150_cluster_completeness_check.py).
- **Table S3.** GUNC chimerism assessment. File: [`TableS3_chimerism.tsv`](tables/TableS3_chimerism.tsv). Script: [`181_format_table_s2.py`](scripts/181_format_table_s2.py).
- **Table S4.** ANI between CAZNVW01 and the *Amphibiicola* genomes. File: [`TableS4_caznvw01_ani_vs_105.tsv`](tables/TableS4_caznvw01_ani_vs_105.tsv). Script: [`179_build_table_s12.py`](scripts/179_build_table_s12.py).
- **Table S5.** 16S rRNA gene identity to *A. muciniphila*. File: [`TableS5_16S_identity_vs_Amuciniphila.tsv`](tables/TableS5_16S_identity_vs_Amuciniphila.tsv). Script: [`101_rrna16s_identity_vs_amuc.sh`](scripts/101_rrna16s_identity_vs_amuc.sh).
- **Table S6.** Genus-boundary metrics. File: [`TableS6_genus_boundary_metrics.tsv`](tables/TableS6_genus_boundary_metrics.tsv). Script: [`141_rebuild_tableS4.py`](scripts/141_rebuild_tableS4.py).
- **Table S7.** Polarity threshold sweep. File: [`TableS7_polarity_threshold_sweep.tsv`](tables/TableS7_polarity_threshold_sweep.tsv). Script: [`151_polarity_threshold_sweep.py`](scripts/151_polarity_threshold_sweep.py).
- **Table S8.** Single gains on the *Akkermansia* stem (Count). File: [`TableS8_count_single_gain.tsv`](tables/TableS8_count_single_gain.tsv). Script: [`184_build_table_s16.py`](scripts/184_build_table_s16.py).
- **Table S9.** GH16_3 prevalence. File: [`TableS9_gh16_3_prevalence.tsv`](tables/TableS9_gh16_3_prevalence.tsv). Script: [`187_format_tables_s7_s15.py`](scripts/187_format_tables_s7_s15.py).
- **Table S10.** Mucin-associated Pfam domains. File: [`TableS10_mucin_pfam.tsv`](tables/TableS10_mucin_pfam.tsv). Script: [`187_format_tables_s7_s15.py`](scripts/187_format_tables_s7_s15.py).
- **Table S11.** TBLASTN searches for oxidative PPP genes. File: [`TableS11_ppp_tblastn_hits.tsv`](tables/TableS11_ppp_tblastn_hits.tsv). Script: [`188_build_table_s8.py`](scripts/188_build_table_s8.py).
- **Table S12.** Orthogroups with NovInvenio candidate proteins. File: [`TableS12_novinvenio_orthogroups.tsv`](tables/TableS12_novinvenio_orthogroups.tsv). Script: [`219_build_table_s9.py`](scripts/219_build_table_s9.py).
- **Table S13.** Nitrogen-regulation and glutamine synthetase genes. File: [`TableS13_nitrogen_genes.tsv`](tables/TableS13_nitrogen_genes.tsv). Script: [`218_build_table_s10.py`](scripts/218_build_table_s10.py).
- **Table S14.** CAZy family prevalence by genus. File: [`TableS14_cazy_by_genus.tsv`](tables/TableS14_cazy_by_genus.tsv). Script: [`191_format_table_s6.py`](scripts/191_format_table_s6.py).
- **Table S15.** Amplicon samples with *Amphibiicola*-matching reads. File: [`TableS15_amplicon_positive_samples.tsv`](tables/TableS15_amplicon_positive_samples.tsv). Script: [`194_build_table_s17.py`](scripts/194_build_table_s17.py).
- **Table S16.** AAI of amphibian-derived *Akkermansia* to the Dali et al. references. File: [`TableS16_amphibian_akk_vs_dali_refs.tsv`](tables/TableS16_amphibian_akk_vs_dali_refs.tsv). Script: [`115_amph_akk_vs_dali.py`](scripts/115_amph_akk_vs_dali.py).
- **Table S17.** AAI of the tortoise genomes to the proposed type genome. File: [`TableS17_tortoise_aai_vs_type.tsv`](tables/TableS17_tortoise_aai_vs_type.tsv). Script: [`154_tortoise_aai_vs_type.sh`](jobs/154_tortoise_aai_vs_type.sh).
- **Tables S1 to S17 (workbook).** Workbook of the tables above. Its Table S2 sheet adds the GTDB r232 genus, placement RED and 16S provenance columns described in the legend; the other sheets differ from the TSV files in display only. File: [`Supplementary_Tables.xlsx`](tables/Supplementary_Tables.xlsx). Script: [`227_build_supplementary_workbook.py`](scripts/227_build_supplementary_workbook.py).

Some script names carry figure or table numbers from before the supplement was renumbered. [`docs/supplement_numbering.tsv`](docs/supplement_numbering.tsv) maps old to new names.

### Outgroup check of gene loss

The 1,047 orthogroups found in at most 5% of the representatives of both gut genera and in at least five free-living genera were checked against an outgroup family. Each protein of 77 Verrucomicrobiaceae genomes (12 genera) was assigned to the orthogroup of its best DIAMOND v0.9.14 hit (E-value at most 1e-10, identity at least 25%, alignment covering at least 50% of both sequences). An orthogroup was counted as present in the outgroup when proteins from at least two genera were assigned to it; 717 of the 1,047 were.

- Script: [`248_optionA_outgroup.py`](scripts/248_optionA_outgroup.py)
- SLURM job: [`249_run_optionA_outgroup.sbatch`](jobs/249_run_optionA_outgroup.sbatch)
- Summary: [`248_optionA_outgroup_summary.txt`](docs/checks/248_optionA_outgroup_summary.txt)
- Result for each orthogroup: [`og_outgroup_presence.tsv`](tables/og_outgroup_presence.tsv)

## Software

Analyses were run on the UC Riverside high-performance computing cluster under SLURM. Software and versions are listed in the manuscript Methods. Scripts use the file paths of that cluster and need to be edited to run elsewhere.

## Further documentation

- [`docs/script_index.md`](docs/script_index.md): every script with a one-line description, and notes on how this record was kept.
- [`docs/checks/`](docs/checks): checks behind statements in the manuscript, and analyses run but not reported.
- [`docs/extra_figures/`](docs/extra_figures): figures made during the analysis that are not in the manuscript.

## Contact

Leila Shadmani (lshad003@ucr.edu)
