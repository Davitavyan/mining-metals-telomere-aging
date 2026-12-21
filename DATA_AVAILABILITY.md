# Data and code availability

Text for the manuscript, and the detail behind it.

## For the manuscript

> **Data availability.** The RNA sequencing data generated in our earlier study
> of this cohort are available in dbGaP under accession phs003657.v1.p1. The
> targeted bisulfite sequencing data and the participant-level measurements of
> this study (blood element concentrations, qPCR and Q-FISH telomere length,
> comet assay and the derived aging markers) have been deposited in dbGaP under
> accession phsXXXXXX; they are individual-level human data and are available
> through controlled access, under the terms of the consent given by the
> participants and the approval of the Ethics Committee of the Institute of
> Molecular Biology NAS RA (IRB00004079, approval #3/2022). Summary results are
> given in Supplementary Tables S1 to S12.
>
> **Code availability.** All analysis code is available at
> https://github.com/ORGANISATION/REPOSITORY (archived at
> https://doi.org/10.5281/zenodo.XXXXXXX). The repository contains the complete
> pipeline from methylation calling to every figure and table of this paper,
> with a map from each figure and table to the script that produces it. It
> contains no participant data; the input files it expects are described in
> `docs/input_data_schema.md` and are obtained from dbGaP as above.

Replace `phsXXXXXX`, the repository address and the Zenodo DOI before
submission. If the journal asks for one statement, the two paragraphs can be
joined; if it asks for a reporting-summary entry, the accession and the
repository address are the two facts it needs.

## What goes where

| Material | Where it goes | Access |
| --- | --- | --- |
| RNA sequencing of this cohort | dbGaP, phs003657.v1.p1 (already deposited, earlier study) | controlled |
| Targeted bisulfite sequencing reads | dbGaP, new accession | controlled |
| Participant-level measurements: elements, telomere length (qPCR and Q-FISH), comet assay, predicted RNA age, PSF scores, methylation matrices | dbGaP, with the reads above | controlled |
| Analysis code, this repository | GitHub, archived at Zenodo for a DOI | open |
| Summary results: group estimates, weights, FDR | Supplementary Tables S1 to S12 of the paper | open |

## Why no data in the repository

The participants consented to research use of their samples, not to public
release of individual-level data, and the combination of locality, age, sex,
BMI, smoking and a genome-wide marker set would be identifying in a cohort of
one hundred people from three localities. The repository therefore carries no
file with one row per participant: `.gitignore` excludes `data/`,
`results/processed/` and `server/metal_mixture_input.csv`, so no participant
record can be committed by accident.

What it does carry is the analysis and its results: `Analysis.Rmd` with every
model, threshold, filter and exclusion in it; the figures of the paper in
`results/figures/`; the supplementary tables in `results/tables/`; and the
cluster output of the mixture models — element weights and posterior inclusion
probabilities — in `results/mixtures/`. All of these are summary results,
published with the paper, and they let a reader redraw the figures and check
the tables without the participant-level data.

## Before the repository is made public

1. Replace the dbGaP accession, repository address and Zenodo DOI above and in
   `README.md` and `CITATION.cff`.
2. Confirm that `git status` is clean of anything under `data/`,
   `results/processed/` and `server/metal_mixture_input.csv`, and that the
   history holds none of them:
   `git log --all --name-only --pretty=format: | sort -u`.
3. Tag the commit the paper refers to, for example `v1.0.0`, and archive that
   tag on Zenodo to mint the DOI.
