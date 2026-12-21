# Where each figure and table comes from

Every panel and every numbered table of the manuscript, with the chunk of
[`../Analysis.Rmd`](../Analysis.Rmd) that produces it and the file it writes.
Paths are relative to the repository root.

## Main figures

| Paper | Chunk | Output | Contents |
| --- | --- | --- | --- |
| Figure 1 (A-C) | `figure-1` | `results/figures/Figure1_biomarker_models.pdf` | Linear models of qPCR telomere length, the Olive tail moment and predicted RNA age on region of residence, age, smoking, sex and BMI. One panel per outcome; predicted RNA age is z-standardised here, Table S3 has it in years |
| Figure 2A | `figure-2` | `results/figures/Figure2A_context_RAD52.pdf`, `..._IPO7.pdf`, `..._TERC.pdf` | Genomic context of each differentially methylated CpG, 10 kb either side, with its methylation difference. Assembled into one panel |
| Figure 2B | `figure-2b` | `results/figures/Figure2B_volcano.pdf` | Volcano plot of methylation difference against FDR over the 245 CpGs |
| Figure 3 (A-D) | `figure-3` | `results/figures/Figure3_mixtures_combined.pdf` | WQS weights, qgcomp weights, BKMR posterior inclusion probabilities and the selection grid, five outcomes, MRR and NMR combined |

## Supplementary figures

| Paper | Chunk | Output | Contents |
| --- | --- | --- | --- |
| Figure S1A | `figure-s1a` | `results/figures/FigureS1A_age_bars.pdf` | Mean chronological age and mean predicted RNA age per group |
| Figure S1B | `figure-s1b` | `results/figures/FigureS1B_telomere_vs_comet.pdf` | Olive tail moment against telomere length, z-scores, Spearman |
| Figure S1C | `figure-s1c` | `results/figures/FigureS1C_telomere_assays.pdf` | Telomere length by qPCR and by Q-FISH, z-scores, per group |
| Figure S2 | — | — | Representative Q-FISH micrographs (microscopy, not script-generated) |
| Figure S3 | — | — | Representative comet assay micrographs (microscopy, not script-generated) |
| Figure S4 | `figure-s4` | `results/figures/FigureS4_psf_nodes.pdf` | The 11 PSF nodes with p < 0.05, by group |
| Figure S5 | — | — | PSF values on the telomere maintenance pathway in the group-level profiles. Drawn from the pathway model with the `psf` package; the PSF scores themselves are an input to this repository (see the README, "What is not here") |
| Figure S6 | `figure-s6-s7` | `results/figures/FigureS6_mixture_weights_by_group.pdf` | Element weights of the three methods within each region of residence |
| Figure S7 | `figure-s6-s7` | `results/figures/FigureS7_mixture_selection_by_group.pdf` | Selection grids within each region of residence |

The panels of Figures 2A and S1 are assembled into one figure each in the
figure deck; the document writes them as separate PDFs.

## Supplementary tables

| Paper | Chunk | Output |
| --- | --- | --- |
| Table S1 | `table-s1` | `results/tables/TableS1_participants.csv` |
| Table S2 | — | Bisulfite primers and target regions: the laboratory design table. The coordinates it lists are the input file `data/coordinates.csv`, which the `methylation-regions` chunk reads |
| Table S3 | `figure-1` | `results/tables/TableS3_biomarker_models.csv` |
| Table S4 | `tables-s4-s9` | `results/tables/TableS4_effect_sizes_biomarkers.csv` |
| Table S5 | `table-s5` | `results/tables/TableS5_bisulfite_conversion_efficiency.csv` |
| Table S6 | `figure-2` | `results/tables/TableS6_differential_methylation_CpGs.csv` |
| Table S7 | `methylation-regions` | `results/tables/TableS7_region_differential_methylation.csv` |
| Table S8 | `psf-models` | `results/tables/TableS8_psf_node_models.csv` |
| Table S9 | `tables-s4-s9` | `results/tables/TableS9_effect_sizes_psf_nodes.csv` |
| Table S10 | `mixture-results` | `results/tables/TableS10_mixture_weights_combined.csv` |
| Table S11 | `mixture-results` | `results/tables/TableS11_mixture_weights_NMR.csv` |
| Table S12 | `mixture-results` | `results/tables/TableS12_mixture_weights_MRR.csv` |

## Results and Methods, no numbered table

Quantities the text reports, or analyses the Methods describe, that are not a
numbered figure or table.

| Output | Chunk | Contents |
| --- | --- | --- |
| `results/tables/mixture_analysis_sets.csv` | `mixture-input` | Participants per mixture model, overall and per group |
| `results/tables/mixture_effects_combined.csv` | `mixture-results` | Overall mixture effects: the WQS index coefficient and the qgcomp psi quoted in the Results |
| `results/tables/mixture_effects_by_group.csv` | `mixture-results` | The same within each region of residence |
| `results/tables/mixture_thresholds_combined.csv`, `mixture_thresholds_by_group.csv` | `mixture-results` | Each method's threshold and the elements above it |
| `results/tables/mixture_consensus_combined.csv`, `mixture_consensus_by_group.csv` | `mixture-results` | Consensus elements per outcome |
| `results/tables/telomere_assay_comparison.csv` | `figure-s1c` | Group comparison of each telomere assay and the agreement between them |
| `results/tables/element_concentrations.csv` | `table-s1` | Element concentrations by group, median (IQR), Wilcoxon with BH correction |
| `results/tables/psf_composite_model.csv` | `psf-models` | The composite PSF score described in the Methods |
| `results/tables/methylation_biomarker_correlations.csv` | `methods-correlations` | Methylation targets and the RAD52 node against telomere length and the Olive tail moment |
| `results/tables/rad52_measures_correlations.csv` | `methods-correlations` | The three RAD52 measures against each other |
| `results/tables/methyl_annot_df.csv` | `methylation-cpg` | The methylKit result with its ChIPseeker annotation, read back by `figure-2` |

## Files the document writes and reads back

The three steps that are run once, and the participant-level tables that carry
their result forward. Everything under `results/processed/`, and the input file
of the cluster job, holds one row per participant and stays out of the
repository.

| File | Written by | Read by |
| --- | --- | --- |
| `data/Bage.csv` | `rna-age` | `rna-age-merge` |
| `results/processed/processed_meth_data.csv` | `methylation-cpg` | `figure-2`, `table-s1`, `mixture-input`, `methods-correlations` |
| `results/tables/methyl_annot_df.csv` | `methylation-cpg` | `figure-2` |
| `results/processed/processed_region_meth_data.csv` | `methylation-regions` | `mixture-input`, `methods-correlations` |
| `results/processed/processed_psf_data.csv` | `preprocess` | `mixture-input`, `methods-correlations` |
| `results/processed/processed_exp_data.csv` | `preprocess` | `rna-age` |
| `results/processed/processed_metal_data.csv`, `processed_metal_zdata.csv` | `preprocess` | `mixture-input` |
| `results/processed/processed_demo_data.csv` | `rna-age-merge` | `methylation-cpg`, `methylation-regions` |
| `server/metal_mixture_input.csv` | `mixture-input` | the cluster job |
| `results/mixtures/**` | the cluster job | `mixture-results` |
