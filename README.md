# Metal exposure, telomere biology and genome maintenance in mining-region residents

Analysis code for the manuscript *"Mining region residents showed a coherent
pattern of molecular aging in blood with methylation changes in RAD52 gene and
distinct metal profiles"*.

The study compares 50 residents of the Kapan mining region (MRR) with 50
residents of Yerevan (NMR) on blood element concentrations and markers of
molecular aging: telomere length by qPCR and Q-FISH, DNA damage by the alkaline
comet assay, transcriptomic age, targeted bisulfite methylation of eleven
telomere maintenance genes, and pathway signal flow (PSF) scores of the telomere
maintenance pathway. The joint association of the 19 elements with each outcome
is estimated with weighted quantile sum regression, quantile g-computation and
Bayesian kernel machine regression.

## The analysis

**[`Analysis.Rmd`](Analysis.Rmd) is the whole analysis**, one R Markdown
document. Knitting it reproduces every figure and every supplementary table of
the paper. Its first page maps each one to the chunk that makes it, and
[`docs/figure_table_map.md`](docs/figure_table_map.md) repeats that map with the
output file names.

```bash
Rscript env/install_packages.R                        # once
Rscript -e 'rmarkdown::render("Analysis.Rmd")'        # from the repository root
```

| Paper | Chunk |
| --- | --- |
| Figure 1, Table S3 | `figure-1` |
| Figure 2A, 2B, Table S6 | `figure-2`, `figure-2b` |
| Figure 3 | `figure-3` |
| Figure S1 | `figure-s1a`, `figure-s1b`, `figure-s1c` |
| Figure S4, Table S8 | `figure-s4`, `psf-models` |
| Figures S6, S7, Tables S11, S12 | `figure-s6-s7`, `mixture-results` |
| Table S1 | `table-s1` |
| Tables S4, S9 | `tables-s4-s9` |
| Table S5 | `table-s5` |
| Table S7 | `methylation-regions` |
| Table S10 | `mixture-results` |

Three steps are written once and read back, because they are slow or not
deterministic: transcriptomic age (`rna-age`), the CpG methylation call set
(`methylation-cpg`) and the element-mixture models, which run on a cluster.
Their chunks carry `eval = FALSE`, and everything downstream reads the files
they wrote, so the figures and the tables always rest on the same numbers.

## What is in the repository

```
Analysis.Rmd        the analysis
results/figures/    the figures of the paper, as the document writes them
results/tables/     the supplementary tables and the other result tables
results/mixtures/   the cluster output of the mixture models (weights, PIPs)
server/             the mixture models as a Slurm batch job, with a README
shell/              reads to methylation calls (Trim Galore, Bismark, MethylDackel)
env/                package installation, and the session of the published models
docs/               figure and table map, input data schema
data/               input files: empty here, see DATA_AVAILABILITY.md
```

The figures, the supplementary tables and the cluster output are summary
results and are part of the repository, so the later sections of the document
can be re-run and checked without the participant-level data.

**No participant data is in the repository**, and none should be added:
`.gitignore` excludes `data/`, `results/processed/` and
`server/metal_mixture_input.csv`, which are the files that hold individual
records. The input files are available through dbGaP as described in
[`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md), and
[`docs/input_data_schema.md`](docs/input_data_schema.md) says what each of them
holds and what it must be called.

## The mixture models run on a cluster

WQS with 1000 bootstrap samples and 100 repetitions, and BKMR with 10,000
iterations, for eight outcomes and three participant sets, do not belong on a
laptop. The `mixture-input` chunk writes the input file, the job runs as
described in [`server/README.md`](server/README.md), and the `mixture-results`
chunk reads the output back from `results/mixtures/`. That output is in this
repository, so Figure 3 and Figures S6 and S7 can be redrawn without rerunning
the job.

## What is not here

- **Participant data.** See [`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md).
- **RNA-seq alignment and quantification.** Done in the earlier transcriptome
  study of this cohort (PMID 40023890); its count matrix is an input here, and
  the sequencing data are in dbGaP under phs003657.v1.p1.
- **The PSF scores themselves.** They are computed with the `psf` R package from
  the curated telomere maintenance mechanism pathway model of Nersisyan et al.
  (Front. Oncol. 2019), as the Methods describe, and arrive here as
  `data/tmm_psf_result_data.csv`. Supplementary Figure S5, the pathway drawn for
  the group-level profiles, comes from the same package.
- **Supplementary Table S2**, the bisulfite primers and target regions: a
  laboratory design table. Its coordinates are the input file
  `data/coordinates.csv`, which the region analysis reads.
- **Supplementary Figures S2 and S3**, representative Q-FISH and comet
  micrographs.

## Requirements

R 4.1 or later. `env/install_packages.R` installs everything; the main packages
are methylKit, ChIPseeker, Gviz, EnhancedVolcano and RNAAgeCalc (Bioconductor),
and gWQS, qgcomp, bkmr, caret, pwr, patchwork, readxl and ggplot2 (CRAN). The
figures need ggplot2 3.5.0 or later. The cluster job needs only gWQS, qgcomp,
bkmr and caret; the session of the published mixture models is in
`env/sessionInfo_cluster_mixtures.txt`.

Reproducibility rests on three things: one seed (2016) set at the top of the
document and in the cluster scripts, the write-once results described above, and
explicit participant sets — each model states which participants it uses, rather
than filtering implicitly.

## Citation

See [`CITATION.cff`](CITATION.cff). Code is released under the MIT licence
([`LICENSE`](LICENSE)).
