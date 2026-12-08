# *Amphibiicola*: analysis record and script index

This is the full analysis record, moved here from the repository README on 7 December 2026. Paths are relative to the repository root.

This repository is the analysis record for the manuscript describing *Amphibiicola*, a genus of
Akkermansiaceae recovered from amphibian gut metagenomes and the closest known sister lineage of
*Akkermansia*. Results and numbers are reported in the manuscript. This record maps every figure and
supplementary table to the script that produced it and lists every script used.

## How to read this record

- Scripts are numbered in one series across `scripts/` and `jobs/`. New scripts are appended at the
  high end and existing numbers are never changed, so the number identifies a script; it is not a
  run order.
- Most scripts begin with their source path on the analysis cluster and their declared output.
  Scripts 98 to 128 and 167 to 173 were copied before these headers were used; their outputs are
  written by the code itself. Paths inside scripts are cluster paths, kept as run.
- Supplementary tables and figures were renumbered on 3 December 2026 to follow citation order in
  the manuscript. `docs/supplement_numbering.tsv` maps old to new file names. Scripts written before
  that date use the old names; for example, scripts 140 and 150 edit
  `tables/TableS1_genome_quality.tsv`, which is now Table S2.
- Script descriptions in the index are as recorded when each script was added. Descriptions written
  before the genus was named call it the candidate genus, and some cite supplementary tables by
  their old numbers. In NovInvenio scripts and tables, "candidate" is that tool's own term.
- Figures are kept as PDF. PNG files are not tracked.
- Analyses that were run but are not reported in the manuscript are recorded in `docs/checks/`.

## Main figures

| Figure | File | Built by | Content |
|---|---|---|---|
| Figure 1 | `figures/Figure1_genus_delimitation.pdf` | `scripts/178_fig_delim58_panel_785.py` | Genus delimitation: pruned bac120 phylogeny with AAI and POCP matrices |
| Figure 2 | `figures/Figure2_orthogroup_polarity.pdf` | `scripts/80_fig_orthogroup_polarity.py` | Orthogroup occupancy and functional composition of the polarized sets |
| Figure 3 | `figures/Figure3_mucin_prevalence.pdf` | `scripts/138_fig4_mucin_with_free.py` | Prevalence of mucin-associated CAZyme families |
| Figure 4 | `figures/Figure4_ppp_nitrogen.pdf` | `scripts/217_fig4_ppp_nitrogen.py` | Oxidative PPP and nitrogen regulatory gene prevalence |
| Figure 5 | `figures/Figure5_host_abundance.pdf` | `scripts/97_fig_host_abundance.py` | *Amphibiicola*-matching 16S rRNA variants across herpetofauna |

## Supplementary figures

| Figure | File | Built by | Content |
|---|---|---|---|
| Figure S1 | `figures/FigureS1_placement_785tip.pdf` | `scripts/176_figS2_785_render.py` | Collapsed 785-genome bac120 phylogeny |
| Figure S2 | `figures/FigureS2_aai_pocp_scatter.pdf` | `scripts/136_fig_aai_pocp_scatter.py` | AAI against POCP for all pairs of genus-delimitation representatives |
| Figure S3 | `figures/FigureS3_count_reconstruction.pdf` | `scripts/186_fig_s5_count_tree.py` | Count gene-content reconstruction on the species tree |
| Figure S4 | `figures/FigureS4_ppp_operon.pdf` | `scripts/190_fig_ppp_operon_v3.py` | *zwf*-*opcA* linkage across Akkermansiaceae |
| Figure S5 | `figures/FigureS5_chitin_panel.pdf` | `scripts/107_fig6_chitin_panel.py` | Chitin- and chitosan-associated CAZyme prevalence |

## Supplementary tables

| Table | File | Built by | Content |
|---|---|---|---|
| S1 | `tables/TableS1_host_metadata.tsv` | `scripts/175_build_table_s3_locality.py`, `scripts/180_format_table_s3.py` | Host animals |
| S2 | `tables/TableS2_genome_quality.tsv` | `scripts/99_fix_table_s1_columns.py` (a), `scripts/140_add_n50_tableS1.py`, `scripts/150_cluster_completeness_check.py` | Genome quality and assembly statistics (edited in place by each script) |
| S3 | `tables/TableS3_chimerism.tsv` | `scripts/181_format_table_s2.py` | GUNC chimerism assessment |
| S4 | `tables/TableS4_caznvw01_ani_vs_105.tsv` | `scripts/179_build_table_s12.py` | ANI between CAZNVW01 and the *Amphibiicola* genomes |
| S5 | `tables/TableS5_16S_identity_vs_Amuciniphila.tsv` | `scripts/101_rrna16s_identity_vs_amuc.sh` (a) | 16S rRNA gene identity to *A. muciniphila* |
| S6 | `tables/TableS6_genus_boundary_metrics.tsv` | `scripts/141_rebuild_tableS4.py` | Genus-boundary metrics |
| S7 | `tables/TableS7_polarity_threshold_sweep.tsv` | `scripts/151_polarity_threshold_sweep.py` (a) | Polarity threshold sweep |
| S8 | `tables/TableS8_count_single_gain.tsv` | `scripts/184_build_table_s16.py` | Single gains on the *Akkermansia* stem (Count) |
| S9 | `tables/TableS9_gh16_3_prevalence.tsv` | `scripts/187_format_tables_s7_s15.py` (a) | GH16_3 prevalence |
| S10 | `tables/TableS10_mucin_pfam.tsv` | `scripts/187_format_tables_s7_s15.py` | Mucin-associated Pfam domains |
| S11 | `tables/TableS11_ppp_tblastn_hits.tsv` | `scripts/188_build_table_s8.py` | TBLASTN searches for oxidative PPP genes |
| S12 | `tables/TableS12_novinvenio_orthogroups.tsv` | `scripts/219_build_table_s9.py` | Orthogroups with NovInvenio candidate proteins |
| S13 | `tables/TableS13_nitrogen_genes.tsv` | `scripts/218_build_table_s10.py` | Nitrogen-regulation and glutamine synthetase genes |
| S14 | `tables/TableS14_cazy_by_genus.tsv` | `scripts/191_format_table_s6.py` | CAZy family prevalence by genus |
| S15 | `tables/TableS15_amplicon_positive_samples.tsv` | `scripts/194_build_table_s17.py` | Amplicon samples with *Amphibiicola*-matching reads |
| S16 | `tables/TableS16_amphibian_akk_vs_dali_refs.tsv` | `scripts/115_amph_akk_vs_dali.py` (a) | AAI of amphibian-derived *Akkermansia* to the Dali et al. references |
| S17 | `tables/TableS17_tortoise_aai_vs_type.tsv` | `jobs/154_tortoise_aai_vs_type.sh` (a) | AAI of the tortoise genomes to the proposed type genome |
| S1 to S17 | `tables/Supplementary_Tables.xlsx` | `scripts/227_build_supplementary_workbook.py` | Workbook of the tables above, with display changes only |

(a) Matched to the table by the script's name and content; the script has no declared-output header.

## Supporting files

- `tables/r232_genus_calls.tsv`: GTDB-Tk r232 classification of the 105 genomes (`jobs/174_gtdbtk_r232_105.sh`).
- `tables/candidate_branch_loss.tsv`: branch-loss orthogroups (`scripts/157_candidate_branch_loss.py`).
- `tables/novinvenio_candidate_og_category.tsv`, `tables/novinvenio_full_genome_map.tsv`,
  `tables/novinvenio_full_samples.csv`: NovInvenio run inputs and overlap tables (scripts 167 to 173).
- `docs/checks/`: checks behind statements in the manuscript, and analyses not reported.
- `docs/extra_figures/`: figures made during the analysis that are not in the manuscript.
- `docs/supplement_numbering.tsv`: old to new supplementary file names.

## Software

Software and versions are given in the manuscript Methods. `jobs/127_pin_tool_versions.sh` records the versions installed on the
analysis cluster.

## Repository layout

    scripts/   analysis code (numbered series, see the index)
    jobs/      SLURM submission scripts (same numbered series)
    figures/   manuscript figures (PDF)
    tables/    supplementary tables S1 to S17, the supplementary workbook, supporting tables
    docs/      checks, extra figures, renumbering map

## Script index

Figure and table numbers in this index are those in use when each script was written. The current numbering is given in the Main figures, Supplementary figures and Supplementary tables sections above.


Generated from the build manifest (244 scripts).

| No. | File | Description |
|---|---|---|
| 1 | `scripts/01_check_akk_genus.py` | Genus composition of the Akkermansiaceae reference set |
| 2 | `scripts/02_resolve_akk_genus.py` | Genus calls resolved for amphibian Akkermansiaceae |
| 3 | `scripts/03_find_51_genus.py` | Genus field checked for the EHI subset |
| 4 | `scripts/04_check_51_gtdb_string.py` | GTDB taxonomy strings checked for the EHI subset |
| 5 | `scripts/05_recount_host_animals_corrected_unit.py` | Host animals recounted under the corrected animal unit |
| 6 | `scripts/06_verify_novel_qc.py` | Completeness and contamination verified for the candidate set |
| 7 | `scripts/07_reconcile_captivity.py` | Wild and captive status reconciled across metadata sources |
| 8 | `scripts/08_check_bac120_msa.py` | Reference-containing bac120 alignment confirmed as the placement input |
| 9 | `scripts/09_build_akk_placement_tree.py` | Placement alignment extracted |
| 10 | `scripts/10_rebuild_placement_tree.sh` | Placement tree inferred |
| 11 | `scripts/11_test_novel_akk_placement.py` | Monophyly, exclusion, and sister relationship tested |
| 12 | `jobs/12_run_iqtree_placement.sh` | Placement re-inferred by maximum likelihood with branch support |
| 13 | `scripts/13_read_iqtree_support2.py` | Support values decoded at the three key nodes |
| 14 | `scripts/14_compare_iqtree_fasttree.py` | Topology compared between the two inference methods |
| 15 | `scripts/15_fig1_akk_clades_iqtree.py` | Figure 1 tree and clade colour annotations |
| 16 | `jobs/16_run_aai_pocp.sh` | Identity and POCP calculation submitted |
| 17 | `scripts/17_aai_pocp.py` | Average amino acid identity and POCP computed by reciprocal search |
| 18 | `scripts/18_pocp_fixed.py` | POCP recomputed against a fixed reference |
| 19 | `scripts/19_pocp_calibrate.py` | POCP calibrated on known genus pairs |
| 20 | `scripts/20_pocp_stability.py` | POCP stability across alternative representatives |
| 21 | `scripts/21_novel_akk_ani.py` | Nucleotide identity triangle and species clustering |
| 22 | `scripts/22_novel_akk_control.py` | Screening floor measured on named reference genomes |
| 23 | `scripts/23_compute_novel_size_gc.py` | Genome size and GC computed from assemblies |
| 24 | `jobs/24_run_mimag_105.sh` | rRNA and tRNA features called for the candidate set |
| 25 | `scripts/25_verify_mimag_count2.py` | High-quality genome count verified against the MIMAG standard |
| 26 | `scripts/26_check_type_genome_median.py` | Type genome checked against the set median |
| 27 | `scripts/27_check_reduced_cluster.py` | Reduced-genome cluster characterized |
| 28 | `jobs/28_run_prodigal_199_array.sh` | Uniform gene calls, candidate and sister set |
| 29 | `jobs/29_run_prodigal_akkfam2.sh` | Uniform gene calls, family reference set |
| 30 | `jobs/30_run_prodigal_gtdbakk.sh` | Uniform gene calls, GTDB set |
| 31 | `jobs/31_run_prodigal_outgroups.sh` | Uniform gene calls, free-living outgroups |
| 32 | `scripts/32_pangenome_prep.py` | Group assignments and pooled proteins assembled |
| 33 | `jobs/33_run_ppanggolin.sh` | Pangenome partitioning |
| 34 | `scripts/34_ppang_analyze_id40.py` | Partitions summarized at the corrected identity threshold |
| 35 | `scripts/35_build_orthofinder_set.py` | Representative proteome set assembled |
| 36 | `jobs/36_run_orthofinder.sh` | Orthogroup inference |
| 37 | `scripts/37_orthogroup_polarity.py` | Orthogroups polarized against free-living outgroups |
| 38 | `scripts/38_extract_polarity_reps.py` | Representative proteins extracted for annotation |
| 39 | `jobs/39_run_eggnog_polarity.sh` | Functional annotation of the polarized orthogroups |
| 40 | `scripts/40_summarize_polarity_eggnog.py` | Annotated losses summarized by branch |
| 41 | `jobs/41_run_novel_genus_function.sh` | Functional panel submitted |
| 42 | `scripts/42_novel_genus_function.py` | Mucin family prevalence across groups |
| 43 | `scripts/43_build_mucin_matrix.py` | Mucin presence matrix assembled |
| 44 | `scripts/44_fig3_mucin_5group.py` | Figure 3 |
| 45 | `scripts/45_build_ppp_presence.py` | Oxidative pentose phosphate genes scored across collections |
| 46 | `scripts/46_fix_ppp_326.py` | Presence table rebuilt with corrected collection denominators |
| 47 | `scripts/47_check_akk_denominator.py` | Collection denominators verified against database directories |
| 48 | `scripts/48_measure_ppp_operon2.py` | Operon adjacency and intergenic gap measured |
| 49 | `scripts/49_check_ppp_strand.py` | Operon co-orientation checked |
| 50 | `scripts/50_fig_ppp_final.py` | Figure 2A |
| 51 | `scripts/51_fig_ppp_operon_final.py` | Figure 2B |
| 52 | `scripts/52_patch_census_v3.py` | Census patched to a uniform evidence filter |
| 53 | `scripts/53_gh75_verru_census_v3.py` | Family prevalence census under the uniform filter |
| 54 | `jobs/54_run_census_v3.sh` | Census submitted |
| 55 | `scripts/55_patch_join_v3.py` | Family join patched to the corrected census |
| 56 | `scripts/56_join_herptile_verru_family_v3.py` | Family assignments joined onto the census |
| 57 | `jobs/57_run_join_v3.sh` | Family join submitted |
| 58 | `scripts/58_chitin_panel_5groups.py` | Chitin panel prevalence across lineage-matched groups |
| 59 | `scripts/59_cazy_polarize_freeliving.py` | Enzyme families polarized against free-living outgroups |
| 60 | `scripts/60_cazy_by_freeliving_genus.py` | Family prevalence by free-living genus |
| 61 | `scripts/61_check_mag_vs_isolate.py` | Genome-quality explanation tested against assembly type |
| 62 | `scripts/62_fig_cazy_heatmap.py` | Enzyme family heatmap |
| 63 | `scripts/63_fig_cazy_panels.py` | Enzyme family panels |
| 64 | `scripts/64_tortoise_exclusion_aai.py` | Non-amphibian genomes excluded by amino acid identity to the type genome |
| 65 | `scripts/65_within_genus_aai.py` | Amino acid identity of every candidate genome to the type genome |
| 66 | `jobs/66_run_within_genus_aai.sh` | Within-genus identity calculation submitted |
| 67 | `scripts/67_build_cazy_per_genome_matrix.py` | Enzyme family presence assembled per genome from the annotation output |
| 68 | `scripts/68_reduced_cluster_cazy_loss.py` | Enzyme families lost in the reduced species cluster |
| 69 | `scripts/69_reduced_cluster_matched_null.py` | Loss overlap tested against a prevalence-matched null |
| 70 | `jobs/70_run_gunc_199.sh` | Chimerism screening submitted for the candidate and sister genomes |
| 71 | `scripts/71_gunc_audit_199.py` | Chimerism screening results audited by arm |
| 72 | `scripts/72_reduced_cluster_proportionality.py` | Enzyme repertoire of the reduced cluster tested against genome size |
| 73 | `scripts/73_fig1_render.py` | Placement figure rendered from the collapsed tree |
| 74 | `scripts/74_extract_polarity_reps_B.py` | Representative proteins extracted for the ancestral losses |
| 75 | `jobs/75_run_eggnog_polarity_B.sh` | Ancestral losses annotated functionally |
| 76 | `scripts/76_summarize_polarity_B.py` | Functional categories of the ancestral losses summarized |
| 77 | `scripts/77_extract_polarity_reps_any.py` | Representative proteins extracted for any polarity category |
| 78 | `jobs/78_run_eggnog_polarity_shared.sh` | Retained orthogroups annotated as the comparison background |
| 79 | `scripts/79_polarity_cog_enrichment.py` | Loss categories tested against the retained background |
| 80 | `scripts/80_fig_orthogroup_polarity.py` | Orthogroup occupancy figure |
| 81 | `scripts/81_type_genome_candidates.py` | Type genome candidates ranked against the description criteria |
| 82 | `scripts/82_check_novel_107_vs_105.py` | Candidate set counted before and after the non-amphibian exclusion |
| 83 | `scripts/83_step3_red_values.py` | Genus-level novelty confirmed from classifier RED values |
| 84 | `scripts/84_id_ppp_trio.py` | Pathway query proteins identified by sequence motif and length |
| 85 | `scripts/85_ppp_freeliving_per_gene.py` | Pathway prevalence per gene across the free-living genera |
| 86 | `scripts/86_ppp_operon_tee.py` | Operon adjacency, intergenic gap and co-orientation written to file |
| 87 | `scripts/87_pick_cluster_reps.py` | Species cluster representatives selected by completeness |
| 88 | `jobs/88_run_cluster_aai.sh` | Cluster-to-cluster identity searches submitted |
| 89 | `scripts/89_compute_cluster_aai.py` | Cluster-to-cluster identity matrix computed from reciprocal best hits |
| 90 | `scripts/90_host_range_test.py` | Host range tested against the full census and the independent EHI collection |
| 91 | `scripts/91_verify_hq_16s.py` | Ribosomal RNA of the high-quality genomes checked for provenance |
| 92 | `jobs/92_rebuild_ppp_akkermansia.sh` | Pathway search rerun against a genus-defined Akkermansia set with a positive control |
| 93 | `scripts/93_search_rurik_16s.sh` | Candidate 16S matched against an independent amplicon survey |
| 94 | `scripts/94_v4_control.sh` | Marker resolution between the candidate genus and Akkermansia confirmed |
| 95 | `scripts/95_rurik_relative_abundance.py` | Relative abundance of the genus by host order |
| 96 | `scripts/96_rurik_per_sample_table.py` | Per-sample abundance of the genus assembled from the amplicon survey |
| 97 | `scripts/97_fig_host_abundance.py` | Prevalence and abundance by host order figure |
| 98 | `scripts/98_build_table_s3_hosts.py` | TableS3: one row per animal for the 105 candidate genomes. |
| 99 | `scripts/99_fix_table_s1_columns.py` | Rename the type-genome column and add two derived columns to TableS1. |
| 100 | `scripts/100_build_table_s4_boundary.py` | TableS4: genus-boundary metrics for the 13 neighbouring Akkermansiaceae genera. |
| 101 | `scripts/101_rrna16s_identity_vs_amuc.sh` | no description in repo copy |
| 102 | `scripts/102_sister_pair_pocp.py` | Which of the 28 calibrated genus pairs are sisters in the bac120 tree? |
| 103 | `scripts/103_low_cluster_monophyly.py` | Do the five clusters below 65% AAI to the type genome form a clade in the bac120 tree? |
| 104 | `scripts/104_stage_novinvenio_set.py` | Stage 6 ingroup and 8 outgroup proteomes for the NovInvenio run. |
| 105 | `scripts/105_novinvenio_genome_map.py` | Map every novinvenio_set proteome to its source genome and stage the nucleotide FASTA. |
| 106 | `scripts/106_novinvenio_prefix_headers.py` | Re-emit every novinvenio_set proteome with the source genome prefixed onto each header. |
| 107 | `scripts/107_fig6_chitin_panel.py` | Figure S4: chitin- and chitosan-associated CAZyme prevalence across five lineage-matched groups. |
| 108 | `scripts/108_table_s6_and_gunc_check.py` | 1. Does removing the GUNC failures change the candidate CAZyme median or IQR? |
| 109 | `jobs/109_pgl_unified_search.sh` | no description in repo copy |
| 110 | `scripts/110_pgl_unified_breakdown.py` | no description in repo copy |
| 111 | `scripts/111_dali_refs_pick.py` | Pick one GTDB genome per Dali et al. Akkermansia reference species; report proteome availability. |
| 112 | `jobs/112_r232_new_genera_check.sh` | no description in repo copy |
| 113 | `jobs/113_caznvw_aai_placement.sh` | no description in repo copy |
| 114 | `jobs/114_caznvw_gtdbtk.sh` | no description in repo copy |
| 115 | `scripts/115_amph_akk_vs_dali.py` | AAI of amphibian-associated Akkermansia to the three Dali et al. clade references. |
| 116 | `jobs/116_ppp_tblastn_akkermansia.sh` | 1. queries: zwf, gnd, opcA, plus GH20 as a positive control |
| 117 | `scripts/117_check_novinvenio_ppp.sh` | no description in repo copy |
| 118 | `scripts/118_read_novinvenio.py` | no description in repo copy |
| 119 | `jobs/119_validate_651_novelty_candidates.sh` | STEP 1: protein search against all 331 Akkermansia proteomes |
| 120 | `jobs/120_sgl_prevalence.sh` | query: the SGL protein from the type genome |
| 121 | `jobs/121_sgl_tblastn.sh` | add GH20 as the positive control, same as job 116 |
| 122 | `scripts/122_rurik_host_join.py` | no description in repo copy |
| 123 | `jobs/123_pocp_rerun_diamond2.sh` | no description in repo copy |
| 124 | `jobs/124_pocp_type_anchor.sh` | no description in repo copy |
| 125 | `jobs/125_ppp_unified_diamond226.sh` | no description in repo copy |
| 126 | `jobs/126_fasttree_placement.sh` | no description in repo copy |
| 127 | `jobs/127_pin_tool_versions.sh` | no description in repo copy |
| 128 | `scripts/128_reduced_cluster_mwu_scipy.py` | no description in repo copy |
| 129 | `jobs/129_pgl_tblastn_candidate.sh` | TBLASTN of pgl orthogroup OG0001762 against all 105 candidate assemblies with GH20 positive control |
| 130 | `jobs/130_delim35_allvall.sh` | All-versus-all DIAMOND 2.2.6 across 35 delimitation genomes |
| 131 | `scripts/131_delim35_matrices.py` | AAI and POCP matrices for the 35-genome set |
| 132 | `jobs/132_delim58_allvall.sh` | All-versus-all DIAMOND 2.2.6 across 58 delimitation genomes |
| 133 | `scripts/133_delim58_matrices.py` | AAI and POCP matrices for the 58-genome set, best-hit POCP rule |
| 134 | `scripts/134_prune_delim58_tree.py` | bac120 tree rooted on outgroups then pruned to 58 tips |
| 135 | `scripts/135_fig_delim58_panel.py` | Figure 1, tree plus AAI and POCP heatmaps |
| 136 | `scripts/136_fig_aai_pocp_scatter.py` | Figure S3, AAI versus POCP across 1653 pairs |
| 137 | `scripts/137_pocp_stability_type.py` | POCP across six candidate genomes, type-genome anchored |
| 138 | `scripts/138_fig4_mucin_with_free.py` | Figure 3, mucin panel with free-living column |
| 139 | `scripts/139_fig_ppp_loss_v3.py` | Figure 4, PPP prevalence with pgl and SGL rows at 30 percent identity |
| 140 | `scripts/140_add_n50_tableS1.py` | N50_bp column added to Table S1 |
| 141 | `scripts/141_rebuild_tableS4.py` | Table S4 rebuilt from the 58-genome run |
| 142 | `jobs/142_caznvw_aai.sh` | RBH AAI of CAZNVW01 against the 17 candidate representatives and the Akkermansia reference |
| 143 | `jobs/143_mucin_panel_pfam.sh` | Pfam 38.2 hmmscan for sulfatase and peptidase domains across 105, 346 and 280 genomes |
| 144 | `scripts/144_mucin_pfam_prevalence.py` | Prevalence table for the mucin Pfam panel at E 1e-10 and coverage 0.30 |
| 145 | `jobs/145_ppp_unified_d3.sh` | Unified PPP search rerun over 7,631 proteomes from manifest_v2, DIAMOND 2.2.6 |
| 146 | `scripts/146_check_785_clade.py` | Reads the 785-tip tree and reports the clades containing CAZNVW01 |
| 147 | `scripts/147_audit_33_provenance.py` | Type-genome rows from the delim35 and delim58 matrices plus the TableS1 tRNA column |
| 148 | `scripts/148_blast_16s_refseq.sh` | BLASTN of the five verified full-length 16S sequences against NCBI 16S RefSeq |
| 149 | `scripts/149_pocp_completeness_check.py` | POCP to the type genome versus partner completeness and proteome size across the delim58 partners |
| 150 | `scripts/150_cluster_completeness_check.py` | Per species cluster completeness, raw and completeness-corrected size, and GC from TableS1 |
| 151 | `scripts/151_polarity_threshold_sweep.py` | Threshold sensitivity of the five orthogroup polarity categories over all 8,812 orthogroups |
| 152 | `scripts/152_gh16_3_subfamily_count.py` | GH16_3 subfamily prevalence across the candidate genus and the four Akkermansia host groups |
| 153 | `scripts/153_caznvw01_ani_vs_105.sh` | skani ANI of CAZNVW01 against the 105 candidate assemblies |
| 154 | `jobs/154_tortoise_aai_vs_type.sh` | AAI of the two tortoise bins against the proposed type genome, DIAMOND 2.2.6 reciprocal best hits |
| 155 | `jobs/155_annotate_ppp_queries.sh` | Pfam 38.2 confirmation of the zwf, gnd and OpcA query protein identities |
| 156 | `jobs/156_annotate_sgl_query.sh` | Pfam 38.2 confirmation of the SGL-family query protein identity |
| 157 | `scripts/157_candidate_branch_loss.py` | Mirror category: orthogroups consistent with loss on the candidate-genus branch |
| 158 | `scripts/158_fig_branch_loss_gene_trees.py` | Gene trees for three orthogroups consistent with loss on the Akkermansia branch |
| 159 | `scripts/159_build_count_inputs.py` | Paired Count inputs, run A without and run B with the candidate genus |
| 160 | `scripts/160_compare_count_gains.py` | Where Count places each gain in the paired runs |
| 161 | `scripts/161_map_cazy_to_gains.py` | Map the Gonzalez CAZyme families onto the Count gain nodes |
| 162 | `scripts/162_build_cazy_count_matrix.py` | Binary CAZy family matrix across the 60 representatives for the paired Count runs |
| 163 | `scripts/163_outgroup_breadth_test.py` | Matched outgroup-breadth test for the six CAZy families, narrow versus broad free-living sampling |
| 164 | `scripts/164_count_root_robustness.py` | Paired orthogroup Count comparison rerooted on Rubritalea as a root robustness check |
| 165 | `scripts/165_count_node_summary.py` | Families present and branch events at each focal node in the paired Count runs |
| 166 | `scripts/166_count_tipcount_control.py` | Tip-count control: Akkermansia subsampled to 17 representatives, 20 replicates |
| 167 | `scripts/167_novinvenio_full_stage.py` | Phase 1 NovInvenio staging: 17 NOVEL targets + 24 AKK discovery out-group. |
| 168 | `scripts/168_novinvenio_full.config` | NovInvenio run configuration file |
| 169 | `scripts/169_novinvenio_full_run.sbatch` | NovInvenio phase 1: 17 NOVEL DISCOVERY_TARGET vs 24 AKK DISCOVERY_OUT, novelty_discovery mode. |
| 170 | `scripts/170_fig_novinvenio_heatmap.py` | NovInvenio candidate heatmap for slides, 17 novel targets vs 24 Akkermansia. |
| 171 | `scripts/171_novinvenio_og_overlap.py` | Overlap between NovInvenio 17v24 candidates and the OrthoFinder polarity categories. |
| 172 | `scripts/172_novinvenio_singleton_check.py` | Are the unpolarized NovInvenio units disproportionately the 120 unclustered singletons? |
| 173 | `scripts/173_novinvenio_unit_split_audit.py` | Does NovInvenio split one gene across several units? |
| 174 | `jobs/174_gtdbtk_r232_105.sh` | GTDB-Tk 2.8.0 r232 classify_wf on the 105 candidate genomes plus CAZNVW01 as control |
| 175 | `scripts/175_build_table_s3_locality.py` | Table S3 v2: adds country, state_or_region, county and locality_source per animal; host_order Caudata for the 46 EHI rows |
| 176 | `scripts/176_figS2_785_render.py` | Fig S2 from the 785-tip IQ-TREE tree: one tip per species cluster with unsupported cluster-splitting nodes as polytomies, CAZNVW01 tip, Akkermansia by branch distance numbered as in Fig 2, all free-living genera |
| 177 | `scripts/177_prune_delim58_tree785.py` | Fig 2A tree: 785-tip IQ-TREE tree pruned to the 58 delim58 representatives; SH-aLRT/UFBoot at the three key nodes from the full tree |
| 178 | `scripts/178_fig_delim58_panel_785.py` | Fig 1: pruned 785-tip tree (A) with AAI (B) and POCP (C) matrices of the 58 representatives in tree order |
| 179 | `scripts/179_build_table_s12.py` | Table S12: skani ANI of CAZNVW01 against all 105 Amphibiicola genomes, with species cluster and source; 97 below the reporting threshold marked NA |
| 180 | `scripts/180_format_table_s3.py` | Table S3 final: formats the v2 table for publication (NA for missing values, readable dataset and locality labels, n_Amphibiicola_genomes, semicolon separators) |
| 181 | `scripts/181_format_table_s2.py` | Table S2 final: GUNC audit table with readable group and source labels (Amphibiicola, Akkermansia amphibian-derived; EHI, This study) |
| 182 | `scripts/182_check_33_r232.py` | Section 3.3 check: GTDB-Tk r232 genus assignment and RED for the 105 genomes, and the smallest 785-tree clade holding the five low-AAI species clusters |
| 183 | `scripts/183_check_count_nodes.py` | Count checks: Wagner parsimony node states and branch gains and losses for the paired runs with and without Amphibiicola, and placement of six mucin-associated CAZy families under both outgroup sets. The CAZy-family placements here come from the unfiltered tables; for those, use `docs/checks/count_cazy_full_comparison.txt` (scripts 224 and 225) |
| 184 | `scripts/184_build_table_s16.py` | Table S16: the 42 orthogroups whose only gain without Amphibiicola is on the Akkermansia stem, where that gain falls with Amphibiicola, and agreement under the Rubritalea root |
| 185 | `scripts/185_fig_count_schematic.py` | Earlier Fig S5 schematic, superseded by row 186 (tree version); not used in the manuscript |
| 186 | `scripts/186_fig_s5_count_tree.py` | Fig S5: Wagner parsimony orthogroup gains and losses with and without Amphibiicola on the pruned species trees, gut genera collapsed, counts computed from the wagner files |
| 187 | `scripts/187_format_tables_s7_s15.py` | Tables S7 and S15 final: readable group labels (Amphibiicola; Akkermansia and its host groups; free-living Akkermansiaceae); also writes results/tables_final/TableS15_gh16_3_prevalence.tsv |
| 188 | `scripts/188_build_table_s8.py` | Table S8: TBLASTN checks of the PPP absences, one row per genome; Akkermansia 154 (zwf, gnd, opcA job 116; SGL job 121) and Amphibiicola 105 (pgl job 129), each with the GH20 control |
| 189 | `scripts/189_check_akk_complete.py` | Assembly level and contig count of the Akkermansia genomes in the PPP search; the nine isolate genomes, six of them complete single-contig assemblies |
| 190 | `scripts/190_fig_ppp_operon_v3.py` | Fig S1: zwf and opcA linkage across Amphibiicola and free-living Akkermansiaceae; Latin genus names italic |
| 191 | `scripts/191_format_table_s6.py` | Table S6 CAZy family prevalence by genus, publication column names |
| 192 | `scripts/192_check_16s_section.py` | 16S section checks: prevalence, medians, maximum and host taxa by order, SILVA labels of the 29 variants, genome-animal overlap |
| 193 | `scripts/193_check_16s_section2.py` | 16S section follow-up: host-taxon count against host_summary.txt, STP248 genome animal in the amplicon set |
| 194 | `scripts/194_build_table_s17.py` | Table S17: the 277 amplicon samples with Amphibiicola-matching variants, host and collection metadata, genome-animal flag |
| 195 | `scripts/195_audit_animal_ids.py` | Audit of the 20 genome-contributing animals: genome catalogue record beside the amplicon metadata record |
| 196 | `scripts/196_novinvenio_candidate_units.py` | NovInvenio 17v24 candidate units: protein rows, distinct proteins, families, unclustered candidates, units, and protein length distributions |
| 197 | `scripts/197_novinvenio_gene_list.py` | NovInvenio 17v24 candidate gene list: 244 units with Swiss-Prot and Pfam (E <= 1e-5) names, Amphibiicola genome count, TBLASTN flag |
| 198 | `scripts/198_novinvenio_orthogroup_table.py` | NovInvenio candidates by OrthoFinder orthogroup: 118 orthogroups with best name, OrthoFinder occupancy, TBLASTN flags and status (supported, conflict, unpolarized) |
| 199 | `scripts/199_nitrogen_query_build.py` | Nitrogen-regulation search queries: representatives of the 11 NovInvenio units in the supported glnB, glnD and glnII orthogroups |
| 200 | `jobs/200_nitrogen_unified.sh` | Nitrogen-regulation search: glnB, glnD, glnII queries against the 7,631-proteome PPP manifest, DIAMOND 2.2.6 --more-sensitive, E <= 1e-5, GH20 control |
| 201 | `scripts/201_nitrogen_unified_report.py` | Nitrogen-regulation report: genomes with hits by group (Amphibiicola, Akkermansia, free-living) at >=30% identity, with >=50% coverage, and any hit |
| 202 | `scripts/202_nitrogen_query_audit.py` | Nitrogen search audit: searchable proteomes by group, and per-query length, Swiss-Prot, Pfam and hits by group |
| 203 | `scripts/203_nitrogen_panel_queries.sh` | Nitrogen panel queries: E. coli K-12 glnA, glnK, glnE, amtB, glnB, glnD fetched from UniProt with gene-name check |
| 204 | `jobs/204_nitrogen_panel.sh` | Nitrogen panel search: E. coli queries against the 7,631-proteome PPP manifest, DIAMOND 2.2.6 --more-sensitive, E <= 1e-5, GH20 control |
| 205 | `scripts/205_nitrogen_panel_report.py` | Nitrogen panel report: genomes with hits by group at >=30% identity, with >=50% coverage, and any hit, denominators from searchable proteomes |
| 206 | `scripts/206_gs_domain_hmms.sh` | Nitrogen domain search HMMs: Pfam Gln-synt_C, Gln-synt_N, GSIII_N, Glu_synthase, Glu_syn_central, ELFV_dehydrog, ELFV_dehydrog_N from InterPro with name and GA checks |
| 207 | `scripts/207_gs_domain_build_db.py` | Nitrogen domain search database: the 740 Akkermansiaceae proteomes (346 Akkermansia, 105 Amphibiicola, 289 free-living) |
| 208 | `jobs/208_gs_domain_search.sh` | Nitrogen domain search: hmmsearch 3.4 --cut_ga of the seven Pfam models against the 740 Akkermansiaceae proteomes |
| 209 | `scripts/209_gs_domain_report.py` | Nitrogen domain report: glutamine synthetase type I/II versus type III, GltB, glutamate dehydrogenase family by group; GlnII and PII cross-checks |
| 210 | `scripts/210_gs_inspect.py` | Glutamine synthetase inspection: repertoire per genome by group, protein lengths by class, and the 11 Akkermansia catalytic-domain-only proteins |
| 211 | `jobs/211_nitrogen_tblastn.sh` | Nitrogen TBLASTN: full-length Amphibiicola PII, GlnD, GlnII against the Table S8 set of 154 Akkermansia plus 105 Amphibiicola assemblies, E <= 1e-3, GH20 control |
| 212 | `scripts/212_nitrogen_tblastn_report.py` | Nitrogen TBLASTN report: genomes with hits by group at any hit, >=30% identity, and >=50% coverage; Akkermansia hits listed |
| 213 | `scripts/213_gs_ref_fetch.sh` | Glutamine synthetase references: reviewed bacterial glnA (type I) and glnII (type II), Q5LGP1 (type III, PDB 3O6X); P15623 and Q05650 relabeled type III |
| 214 | `scripts/214_gs_ref_classify.py` | Glutamine synthetase classification helper: extract GS proteins from the domain search; best-hit reference type by group and domain class |
| 215 | `jobs/215_gs_ref_classify.sh` | Glutamine synthetase classification: DIAMOND 2.2.6 --more-sensitive, E <= 1e-5, every GS protein against the type I, II and III references |
| 216 | `scripts/216_gs_ref_diagnose.py` | Diagnosis behind the relabel (run before it): GSIII_N-class proteins best-hit the only two typeI references of 600 aa or more, P15623 and Q05650 |
| 217 | `scripts/217_fig4_ppp_nitrogen.py` | Figure 4, two panels: A oxidative pentose phosphate pathway (as repo 139), B PII, GlnD, glutamine synthetase type II and type III, same genome columns |
| 218 | `scripts/218_build_table_s10.py` | Table S10: PII, GlnD, glutamine synthetase type II, type III and catalytic-only, E. coli panel and TBLASTN results, one row per Akkermansiaceae genome (740), from existing outputs |
| 219 | `scripts/219_build_table_s9.py` | Table S9: NovInvenio 17v24 candidates by OrthoFinder orthogroup (118), with name, status against the 24 Akkermansia representatives, representative counts and orthogroup category |
| 220 | `scripts/220_extract_cazy_domains.py` | Gene-tree test step 1: GH16_3, GH20, GH29, GH33, GH35 and GH95 domains from the 60 Count representatives (dbCAN E <= 1e-10, coverage >= 0.30); dbCAN files matched to representatives by protein ID and length; checks the repo 162 presence calls |
| 221 | `jobs/221_cazy_genetrees.sbatch` | Gene-tree test step 2: MAFFT 7.505 --auto, trimAl 1.5.1 -automated1, IQ-TREE 2.2.2.6 ModelFinder with 1,000 UFBoot and 1,000 SH-aLRT; one tree per family, SLURM array of 6 |
| 222 | `scripts/222_classify_cazy_genetrees.py` | Gene-tree test step 3: closest supported relatives (SH-aLRT >= 80, UFBoot >= 95) of each Akkermansia and Amphibiicola copy under two rootings; tree figures |
| 223 | `scripts/223_tabulate_genetrees.py` | Gene-tree test summary table; nested copies split by representative overlap |
| 224 | `scripts/224_rerun_cazy_count_filtered.py` | CAZy-family Count runs (paired runA/runB, outgroup breadth narrow/broad) rerun with presence filtered at dbCAN E <= 1e-10 and coverage >= 0.30 (genome-matched); original tables reproduced first; supersedes the unfiltered CAZy tables of repo 162 and 163 |
| 225 | `scripts/225_compare_cazy_count_full.py` | Full comparison of original and filtered CAZy-family Count runs, gains and losses untruncated, no root shortcut; stem and shared-ancestor states with parents |
| 226 | `scripts/226_validate_genetree_classify.py` | Validation of the gene-tree classification: six toy trees through the unmodified script, agreement with the classification table, nesting counted as distinct nodes (check, not reported in the manuscript) |
| 227 | `scripts/227_build_supplementary_workbook.py` | Supplementary workbook, Tables S1 to S17 from the repo TSVs (TSVs unchanged), with guarded workbook-only display fixes: S2 three columns dropped, 16S provenance relabelled, GTDB r232 genus and placement RED added, source labels; S4 source label; S5 header; S6 summary-row text; S7 column name. Final version after patch_workbook_s4_s6.py and patch_workbook_s2_red.py |
| 228 | `scripts/228_wilkie_overlap_test3.py` | Wilkie 2026 444-genome set parsed and compared against the placement tree |
| 229 | `scripts/229_aai_wilkie135_run.py` | AAI of the 135 host-associated Wilkie genomes absent from the tree, against the type genome |
| 230 | `jobs/230_run_aai_wilkie135.sh` | SLURM wrapper for the Wilkie AAI comparison |
| 231 | `scripts/231_ani_missing13.py` | skani ANI of the 13 catalogue-missing bins against the 105 |
| 232 | `scripts/232_verify_animal_count.py` | Animal count verified on biosamples and animals rather than genomes |
| 233 | `jobs/233_run_ppp_unified.sh` | Single DIAMOND database of 7,572 genomes for the pathway search |
| 234 | `scripts/234_ppp_unified_report.py` | Pathway presence by group from the single unified search, with the GH20 control |
| 235 | `jobs/235_run_ppp_baserate.sh` | Cross-bacterial search for the oxidative branch across 87 families |
| 236 | `scripts/236_ppp_baserate_report3.py` | Base rate of zwf and gnd across 3,902 bacterial genomes |
| 237 | `scripts/237_ppp_operon_allgenera3.py` | zwf and opcA linkage, spacing and order across every Akkermansiaceae genus |
| 238 | `scripts/238_operon_audit.py` | Intervening-CDS audit, reconciliation of the superseded 91 of 95, and contig-edge distances |
| 239 | `scripts/239_subunit_identify.py` | Sequence and local annotation evidence for the protein downstream of zwf |
| 240 | `scripts/240_operon_window_extract2.py` | Strand-aware gene window around the operon, one representative per genus |
| 241 | `scripts/241_operon_window_ortho2.py` | Reciprocal best-hit orthologue groups among the window proteins |
| 242 | `scripts/242_fig_ppp_loss_v2.py` | Pathway presence figure from the single unified search |
| 243 | `scripts/243_fig_ppp_operon_v3.py` | zwf and opcA arrangement by genus, drawn from the linkage table |
| 244 | `scripts/244_ms_check_section31.py` | Read-only checks behind the manuscript Section 3.1 edits (2026-11-16, v2: exact paths). |
| 245 | `scripts/245_check_gh46_freeliving.py` | GH46 prevalence in Amphibiicola, Akkermansia and the 280 free-living genomes (10 genera of repo 59); output `docs/checks/245_gh46_freeliving.txt` |
| 246 | `scripts/246_check_tree785_topology.py` | bac120 785-tip tree: sister relationships under the outgroup root and the UBA4581 root, Amphibiicola cluster order, C287 monophyly; tortoise bins; identity of GCF_040616545.1; output `docs/checks/246_tree785_topology.txt` |
| 247 | `scripts/247_check_lowaai_clusters.py` | AAI of each Amphibiicola species cluster to the type genome; the five clusters below 65%; output `docs/checks/247_lowaai_clusters.txt` |
| 248 | `scripts/248_optionA_outgroup.py` | Outgroup check of the polarity categories: Verrucomicrobiaceae proteins assigned to orthogroups by best DIAMOND hit; presence per category; output `docs/checks/248_optionA_outgroup_summary.txt` |
| 249 | `jobs/249_run_optionA_outgroup.sbatch` | SLURM job for 248 (prep, DIAMOND makedb and blastp, summary); outgroup presence for each orthogroup; output `tables/og_outgroup_presence.tsv` |
