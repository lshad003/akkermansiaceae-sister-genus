# *Amphibiicola*, a sister genus of *Akkermansia* from amphibian guts

Code, figures and supplementary tables for the manuscript

> Shadmani L, et al. *Amphibiicola*, a sister genus of *Akkermansia* from amphibian guts, reveals ancestral mucin-associated genes and lineage-specific gene loss. In preparation.

## Overview

*Amphibiicola* is a genus of Akkermansiaceae described from 105 metagenome-assembled genomes (MAGs) recovered from amphibian gut metagenomes. The study places it as the closest known sister lineage of *Akkermansia* and compares gene content across *Amphibiicola*, *Akkermansia* and other Akkermansiaceae genera, including mucin-associated carbohydrate-active enzymes, the oxidative pentose phosphate pathway and nitrogen regulation.

## Data availability

- The 54 *Amphibiicola* MAGs recovered in this study, and their sequencing reads: NCBI BioProject PRJNA1515299 (released on publication).
- The other 51 *Amphibiicola* MAGs: Earth Hologenome Initiative catalogue (ENA PRJEB76898).
- Reference genomes: GTDB release r226.

## Repository layout

| Folder | Contents |
|---|---|
| [`figures/`](figures) | Manuscript figures (PDF) |
| [`tables/`](tables) | Supplementary Tables S1 to S17 (TSV) and the supplementary workbook |
| [`scripts/`](scripts) | Analysis scripts |
| [`jobs/`](jobs) | SLURM job scripts |
| [`logs/`](logs) | Run logs |
| [`docs/`](docs) | Full script index, checks behind statements in the manuscript, extra figures |

Scripts in `scripts/` and `jobs/` share one numbered series. The number identifies a script; it is not a run order.

## Figures and tables

### Main figures

| Figure | File | Script | Content |
|---|---|---|---|
| Figure 1 | [`figures/Figure1_genus_delimitation.pdf`](figures/Figure1_genus_delimitation.pdf) | [`scripts/178_fig_delim58_panel_785.py`](scripts/178_fig_delim58_panel_785.py) | Genus delimitation: pruned bac120 phylogeny with AAI and POCP matrices |
| Figure 2 | [`figures/Figure2_orthogroup_polarity.pdf`](figures/Figure2_orthogroup_polarity.pdf) | [`scripts/80_fig_orthogroup_polarity.py`](scripts/80_fig_orthogroup_polarity.py) | Orthogroup occupancy and functional composition of the polarized sets |
| Figure 3 | [`figures/Figure3_mucin_prevalence.pdf`](figures/Figure3_mucin_prevalence.pdf) | [`scripts/138_fig4_mucin_with_free.py`](scripts/138_fig4_mucin_with_free.py) | Prevalence of mucin-associated CAZyme families |
| Figure 4 | [`figures/Figure4_ppp_nitrogen.pdf`](figures/Figure4_ppp_nitrogen.pdf) | [`scripts/217_fig4_ppp_nitrogen.py`](scripts/217_fig4_ppp_nitrogen.py) | Oxidative PPP and nitrogen regulatory gene prevalence |
| Figure 5 | [`figures/Figure5_host_abundance.pdf`](figures/Figure5_host_abundance.pdf) | [`scripts/97_fig_host_abundance.py`](scripts/97_fig_host_abundance.py) | *Amphibiicola*-matching 16S rRNA variants across herpetofauna |

### Supplementary figures

| Figure | File | Script | Content |
|---|---|---|---|
| Figure S1 | [`figures/FigureS1_placement_785tip.pdf`](figures/FigureS1_placement_785tip.pdf) | [`scripts/176_figS2_785_render.py`](scripts/176_figS2_785_render.py) | Collapsed 785-genome bac120 phylogeny |
| Figure S2 | [`figures/FigureS2_aai_pocp_scatter.pdf`](figures/FigureS2_aai_pocp_scatter.pdf) | [`scripts/136_fig_aai_pocp_scatter.py`](scripts/136_fig_aai_pocp_scatter.py) | AAI against POCP for all pairs of genus-delimitation representatives |
| Figure S3 | [`figures/FigureS3_count_reconstruction.pdf`](figures/FigureS3_count_reconstruction.pdf) | [`scripts/186_fig_s5_count_tree.py`](scripts/186_fig_s5_count_tree.py) | Count gene-content reconstruction on the species tree |
| Figure S4 | [`figures/FigureS4_ppp_operon.pdf`](figures/FigureS4_ppp_operon.pdf) | [`scripts/190_fig_ppp_operon_v3.py`](scripts/190_fig_ppp_operon_v3.py) | *zwf*-*opcA* linkage across Akkermansiaceae |
| Figure S5 | [`figures/FigureS5_chitin_panel.pdf`](figures/FigureS5_chitin_panel.pdf) | [`scripts/107_fig6_chitin_panel.py`](scripts/107_fig6_chitin_panel.py) | Chitin- and chitosan-associated CAZyme prevalence |

### Supplementary tables

| Table | File | Script | Content |
|---|---|---|---|
| S1 | [`tables/TableS1_host_metadata.tsv`](tables/TableS1_host_metadata.tsv) | [`scripts/175_build_table_s3_locality.py`](scripts/175_build_table_s3_locality.py), [`scripts/180_format_table_s3.py`](scripts/180_format_table_s3.py) | Host animals |
| S2 | [`tables/TableS2_genome_quality.tsv`](tables/TableS2_genome_quality.tsv) | [`scripts/99_fix_table_s1_columns.py`](scripts/99_fix_table_s1_columns.py), [`scripts/140_add_n50_tableS1.py`](scripts/140_add_n50_tableS1.py), [`scripts/150_cluster_completeness_check.py`](scripts/150_cluster_completeness_check.py) | Genome quality and assembly statistics |
| S3 | [`tables/TableS3_chimerism.tsv`](tables/TableS3_chimerism.tsv) | [`scripts/181_format_table_s2.py`](scripts/181_format_table_s2.py) | GUNC chimerism assessment |
| S4 | [`tables/TableS4_caznvw01_ani_vs_105.tsv`](tables/TableS4_caznvw01_ani_vs_105.tsv) | [`scripts/179_build_table_s12.py`](scripts/179_build_table_s12.py) | ANI between CAZNVW01 and the *Amphibiicola* genomes |
| S5 | [`tables/TableS5_16S_identity_vs_Amuciniphila.tsv`](tables/TableS5_16S_identity_vs_Amuciniphila.tsv) | [`scripts/101_rrna16s_identity_vs_amuc.sh`](scripts/101_rrna16s_identity_vs_amuc.sh) | 16S rRNA gene identity to *A. muciniphila* |
| S6 | [`tables/TableS6_genus_boundary_metrics.tsv`](tables/TableS6_genus_boundary_metrics.tsv) | [`scripts/141_rebuild_tableS4.py`](scripts/141_rebuild_tableS4.py) | Genus-boundary metrics |
| S7 | [`tables/TableS7_polarity_threshold_sweep.tsv`](tables/TableS7_polarity_threshold_sweep.tsv) | [`scripts/151_polarity_threshold_sweep.py`](scripts/151_polarity_threshold_sweep.py) | Polarity threshold sweep |
| S8 | [`tables/TableS8_count_single_gain.tsv`](tables/TableS8_count_single_gain.tsv) | [`scripts/184_build_table_s16.py`](scripts/184_build_table_s16.py) | Single gains on the *Akkermansia* stem (Count) |
| S9 | [`tables/TableS9_gh16_3_prevalence.tsv`](tables/TableS9_gh16_3_prevalence.tsv) | [`scripts/187_format_tables_s7_s15.py`](scripts/187_format_tables_s7_s15.py) | GH16_3 prevalence |
| S10 | [`tables/TableS10_mucin_pfam.tsv`](tables/TableS10_mucin_pfam.tsv) | [`scripts/187_format_tables_s7_s15.py`](scripts/187_format_tables_s7_s15.py) | Mucin-associated Pfam domains |
| S11 | [`tables/TableS11_ppp_tblastn_hits.tsv`](tables/TableS11_ppp_tblastn_hits.tsv) | [`scripts/188_build_table_s8.py`](scripts/188_build_table_s8.py) | TBLASTN searches for oxidative PPP genes |
| S12 | [`tables/TableS12_novinvenio_orthogroups.tsv`](tables/TableS12_novinvenio_orthogroups.tsv) | [`scripts/219_build_table_s9.py`](scripts/219_build_table_s9.py) | Orthogroups with NovInvenio candidate proteins |
| S13 | [`tables/TableS13_nitrogen_genes.tsv`](tables/TableS13_nitrogen_genes.tsv) | [`scripts/218_build_table_s10.py`](scripts/218_build_table_s10.py) | Nitrogen-regulation and glutamine synthetase genes |
| S14 | [`tables/TableS14_cazy_by_genus.tsv`](tables/TableS14_cazy_by_genus.tsv) | [`scripts/191_format_table_s6.py`](scripts/191_format_table_s6.py) | CAZy family prevalence by genus |
| S15 | [`tables/TableS15_amplicon_positive_samples.tsv`](tables/TableS15_amplicon_positive_samples.tsv) | [`scripts/194_build_table_s17.py`](scripts/194_build_table_s17.py) | Amplicon samples with *Amphibiicola*-matching reads |
| S16 | [`tables/TableS16_amphibian_akk_vs_dali_refs.tsv`](tables/TableS16_amphibian_akk_vs_dali_refs.tsv) | [`scripts/115_amph_akk_vs_dali.py`](scripts/115_amph_akk_vs_dali.py) | AAI of amphibian-derived *Akkermansia* to the Dali et al. references |
| S17 | [`tables/TableS17_tortoise_aai_vs_type.tsv`](tables/TableS17_tortoise_aai_vs_type.tsv) | [`jobs/154_tortoise_aai_vs_type.sh`](jobs/154_tortoise_aai_vs_type.sh) | AAI of the tortoise genomes to the proposed type genome |
| S1 to S17 | [`tables/Supplementary_Tables.xlsx`](tables/Supplementary_Tables.xlsx) | [`scripts/227_build_supplementary_workbook.py`](scripts/227_build_supplementary_workbook.py) | Workbook of the tables above, with display changes only |

Some script names carry figure or table numbers from before the supplement was renumbered. [`docs/supplement_numbering.tsv`](docs/supplement_numbering.tsv) maps old to new names.

## Software and reproduction

Analyses were run on the UC Riverside high-performance computing cluster under SLURM. Tools and versions are given in the manuscript Methods, and [`jobs/127_pin_tool_versions.sh`](jobs/127_pin_tool_versions.sh) records the versions installed on the cluster. Scripts keep the absolute cluster paths they were run with, and most begin with a header naming their inputs and output. They record how each result was produced; they are not a pipeline that runs end to end without the cluster data.

## Further documentation

- [`docs/script_index.md`](docs/script_index.md): every script with a one-line description, and notes on how this record was kept.
- [`docs/checks/`](docs/checks): checks behind statements in the manuscript, and analyses run but not reported.
- [`docs/extra_figures/`](docs/extra_figures): figures made during the analysis that are not in the manuscript.

## Contact

Leila Shadmani (lshad003@ucr.edu)
