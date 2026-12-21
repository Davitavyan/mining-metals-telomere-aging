# data/

Empty on purpose. The input files are individual-level human data and are not
distributed with the code; see [`../DATA_AVAILABILITY.md`](../DATA_AVAILABILITY.md)
for how to obtain them and
[`../docs/input_data_schema.md`](../docs/input_data_schema.md) for what each
file holds and what it must be called.

Once the files are here, the pipeline runs from the repository root:

```bash
Rscript -e 'rmarkdown::render("Analysis.Rmd")'
```

Expected contents:

```
data/
  Dem_metal.csv              demographics, recruitment site, region of residence
  samapleIDs.csv             participant, RNA-seq and methylation identifiers
  Metal_data.xlsx            blood element concentrations (ICP-MS)
  mt_tel_final.csv           qPCR telomere length
  comet_final.csv            alkaline comet assay
  FISH_TelLength.csv         Q-FISH telomere length
  sample_ages.csv            chronological age, for the RNA-age calibration
  Bage.csv                   predicted RNA age (written once by the rna-age chunk)
  tmm_psf_result_data.csv    PSF scores of the telomere maintenance pathway
  star-collected-uni-reads.tsv   RNA-seq counts (STAR, uniquely mapped)
  coordinates.csv            amplicon design: the targeted regions
  methylkits/                per-base CpG calls, one file per library
  bedgraphs/                 CHG calls, for the conversion-efficiency estimate
```

`methylkits/` and `bedgraphs/` are produced from the sequencing reads by
[`../shell/bisulfite_preprocessing.sh`](../shell/bisulfite_preprocessing.sh).
