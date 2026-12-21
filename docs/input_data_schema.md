# Input files

None of these files is distributed with this repository. They are the
individual-level data of the study and are available as described in
[`../DATA_AVAILABILITY.md`](../DATA_AVAILABILITY.md). This page documents what
each file holds, so that the pipeline can be run against the data once it has
been obtained. Put them in `data/` under the names below.

Participant identifiers are harmonised in the `preprocess` chunk of `Analysis.Rmd` by replacing the
letter prefix with `S`, so `ChV28` and `SV28` both become `S28`. Sequencing
identifiers (`3F_2A`, `3H-2A`) key the methylation and RNA-seq tables and are
mapped to participant identifiers through `samapleIDs.csv`.

## Tables

| File | One row per | Columns used |
| --- | --- | --- |
| `Dem_metal.csv` | recruited participant | `Sample.ID`; `Status` (`exposed` = MRR, `unexposed` = NMR); `Site` (1 = the NMR locality, 2-4 = the three MRR localities); `Age` (years); `Gender` (1 = male, 2 = female); `Smoking` (0 = no, 1 = yes); `BMI` (kg/m²); `Residence_time` (years). Columns past the eleventh are not read |
| `samapleIDs.csv` | recruited participant | the participant identifier, the RNA-seq identifier, the methylation identifier (`X` and `Methylation.data` after import) and the telomere identifier. Columns ending in `_level` are superseded by `Metal_data.xlsx` and are dropped |
| `Metal_data.xlsx` | participant × element | `SAMPLE_ID`, `ELEMENT`, `RESULT`, `ppm`. The panel is the set of elements in the file; `ppm` is the value the pipeline uses, averaged over repeated measurements of a participant |
| `mt_tel_final.csv` | participant | `Name`, `tel corrected` (relative telomere length by qPCR, ΔΔCt) |
| `comet_final.csv` | participant | `ID`, `comet_OliveMoment` (Olive tail moment), with `comet_tailDNA`, `comet_tailMoment`, `tail_length`, `comet_length` alongside |
| `FISH_TelLength.csv` | participant | `ID`, `LTL Average a.u.` (Q-FISH telomere fluorescence, arbitrary units) |
| `sample_ages.csv` | participant with RNA-seq | sequencing identifier and chronological age, for the RNAAgeCalc calibration |
| `Bage.csv` | participant with RNA-seq | sequencing identifier and `predicted_RNAAge`. Written once by the `rna-age` chunk of `Analysis.Rmd` and then frozen, because `RNAAgeCalc::predict_age()` does not return identical values on repeated runs |
| `tmm_psf_result_data.csv` | pathway node × participant | PSF scores of the 106 nodes of the telomere maintenance pathway, nodes in rows and participants in columns |
| `star-collected-uni-reads.tsv` | gene × participant | uniquely mapped read counts from STAR |
| `coordinates.csv` | amplicon | `Name` (gene and amplicon number), `Chromosome`, `Genomic coordinates` (start in column 5, end in column 6) and `CpG/region`, which numbers the targeted regions of a gene |

## Directories

| Directory | Files | Written by |
| --- | --- | --- |
| `data/methylkits/` | `<library>_sorted_CpG.methylKit`, per-base CpG methylation calls | `shell/bisulfite_preprocessing.sh` (MethylDackel `--methylKit`) |
| `data/bedgraphs/` | `<library>_sorted_CHG.bedGraph`, CHG calls for the conversion-efficiency estimate | `shell/bisulfite_preprocessing.sh` (MethylDackel `--CHG`) |

Library names carry the sequencing identifier (`3F-2A_S1_L002`); the lane and
sample suffix is stripped on import.

## Participants left out

the `preprocess` chunk of `Analysis.Rmd` drops two participants (`S44`, `S33`) and four comet-assay
records (`47`, `48`, `KC51`, `AV45M`). The set of all recruited participants,
which Figure 1, Figure S1 and Table S1 use, keeps the comet records of `47` and
`48`. Everything else follows from the data available for each analysis: each
model uses the participants with its outcome, the covariates and, for the
mixture models, all 19 elements.
