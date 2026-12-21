## ---------------------------------------------------------------------------
##  01_preprocess.R
##  Harmonises participant identifiers and assembles the analysis tables.
##
##  Two participant sets are built and kept apart, because the figures use
##  different ones:
##    coldata      participants with a sequencing identifier (methylation /
##                 RNA-seq keyed analyses; row names are sequencing IDs)
##    coldata_full every recruited participant (Figure 1, Figure S1 and
##                 Supplementary Table S1; row names are participant IDs)
##
##  Inputs   data/Dem_metal.csv, data/samapleIDs.csv, data/Metal_data.xlsx,
##           data/mt_tel_final.csv, data/comet_final.csv, data/FISH_TelLength.csv,
##           data/tmm_psf_result_data.csv, data/star-collected-uni-reads.tsv,
##           data/Bage.csv
##  Outputs  results/processed/processed_demo_data.csv
##           results/processed/processed_demo_full.csv
##           results/processed/processed_metal_data.csv
##           results/processed/processed_metal_zdata.csv
##           results/processed/processed_psf_data.csv
##           results/processed/processed_psf_data_participant.csv
##           results/processed/processed_exp_data.csv
##           results/processed/preprocessed.rds
## ---------------------------------------------------------------------------

source("R/00_setup.R")
library(readxl)

## --- demographics, recruitment site and participant identifiers -------------
## identifiers are harmonised by replacing the letter prefix with "S" (ChV28 -> S28)
dem_metal <- read.csv(file.path(raw_dir, "Dem_metal.csv"))
rownames(dem_metal) <- gsub("[A-Za-z]+", "S", dem_metal[, 1])
dem_metal <- dem_metal[, 1:11]

ids <- read.csv(file.path(raw_dir, "samapleIDs.csv"))
rownames(ids) <- gsub("[A-Za-z]+", "S", ids[, 1])
ids <- ids[, !grepl("_level$", colnames(ids))]   # superseded element columns

## --- blood element concentrations (ICP-MS), one row per participant x element
metal_long <- as.data.frame(read_excel(file.path(raw_dir, "Metal_data.xlsx"),
                                       col_types = c("text", "text", "text", "numeric", "numeric")))
metal_long$SAMPLE_ID <- sub("-\\d+$", "", metal_long$SAMPLE_ID)
metal_raw <- as.data.frame(tapply(metal_long$ppm, metal_long[, c("SAMPLE_ID", "ELEMENT")], mean))
rownames(metal_raw) <- gsub("[A-Za-z]+", "S", rownames(metal_raw))
stopifnot(!anyDuplicated(rownames(metal_raw)),
          setequal(metals, setdiff(colnames(metal_raw), "Hg")))   # panel = every element in the file

coldata <- merge(ids, dem_metal, by = "row.names", all = TRUE)
rownames(coldata) <- coldata$Row.names
coldata <- coldata[, -1]

## --- qPCR telomere length ---------------------------------------------------
tel <- read.csv(file.path(raw_dir, "mt_tel_final.csv"))
tel <- tel[!duplicated(tel$Name), ]
rownames(tel) <- gsub("[A-Za-z]+", "S", tel$Name)

## --- alkaline comet assay ---------------------------------------------------
comet <- read.csv(file.path(raw_dir, "comet_final.csv"))
comet <- comet[!(comet$ID %in% c("47", "48", "KC51", "AV45M")), ]
rownames(comet) <- gsub("[A-Za-z]+", "S", comet$ID)

## --- pathway signal flow scores (participants in columns in the source file) -
psf_raw <- as.data.frame(t(read.csv(file.path(raw_dir, "tmm_psf_result_data.csv"),
                                    header = FALSE, row.names = 1)))
rownames(psf_raw) <- gsub("[A-Za-z]+", "S", gsub("^.*_", "", psf_raw$Name))
psf_raw$Name <- NULL
psf_raw <- type.convert(psf_raw, as.is = TRUE)
colnames(psf_raw) <- paste0("PSF_", colnames(psf_raw))

## --- RNA-seq counts (STAR, uniquely mapped reads) ---------------------------
exp_raw <- t(read.csv(file.path(raw_dir, "star-collected-uni-reads.tsv"),
                      row.names = 1, sep = "\t"))
rownames(exp_raw) <- gsub("[A-Za-z]+", "S", gsub("^.*_", "", rownames(exp_raw)))
colnames(exp_raw) <- paste0("EXP_", colnames(exp_raw))

## --- Q-FISH telomere length -------------------------------------------------
fish <- read.csv(file.path(raw_dir, "FISH_TelLength.csv"))
rownames(fish) <- gsub("[A-Za-z]+", "S", fish$ID)

for (tab in list(metal_raw, psf_raw, tel, comet, exp_raw, fish)) {
  coldata <- merge(coldata, tab, by = "row.names", all = TRUE)
  rownames(coldata) <- coldata$Row.names
  coldata <- coldata[, !(colnames(coldata) %in% c("Row.names", "Name.x", "Name.y"))]
}

## withdrawn participants
coldata <- coldata[!(rownames(coldata) %in% c("S44", "S33")), ]

## Status arrives twice from the sample sheets
colnames(coldata)[colnames(coldata) == "Status.x"] <- "Status"
stopifnot("Status" %in% colnames(coldata))

## participant ID -> sequencing ID (column X, falling back to Methylation.data)
convertor <- coldata[, c("X", "Methylation.data")]
convertor$X[convertor$X == ""] <- convertor$Methylation.data[convertor$X == ""]

keep <- !is.na(convertor$X) & convertor$X != "" &
        !is.na(coldata$Demographic..metal.and.telomere.length.data)
coldata <- coldata[keep, ]
rownames(coldata) <- gsub("-", "_", convertor[rownames(coldata), "X"])

## numeric conversion. Only the elements are z-scored; age, BMI, telomere length,
## the Olive tail moment and Q-FISH stay in their measured units
for (v in c(metals, "Age", "BMI", "tel.corrected",
            "LTL.Average.a.u.", "comet_OliveMoment")) {
  coldata[, v] <- as.numeric(coldata[, v])
}
metal_z <- as.data.frame(scale(coldata[, metals]))

psf <- coldata[, grep("^PSF_", colnames(coldata))]
colnames(psf) <- sub("^PSF_", "", colnames(psf))

expr <- coldata[, grep("^EXP_", colnames(coldata))]
colnames(expr) <- sub("^EXP_", "", colnames(expr))

demo <- coldata[, c("Status", "Age", "Gender", "BMI", "Smoking",
                    "tel.corrected", "LTL.Average.a.u.", "comet_OliveMoment")]

## --- all recruited participants (Figure 1, Figure S1, Supplementary Table S1) -
## the comet table keeps two participants excluded above, so it is read again
comet_full <- read.csv(file.path(raw_dir, "comet_final.csv"))
comet_full <- comet_full[!(comet_full$ID %in% c("KC51", "AV45M")), ]
rownames(comet_full) <- gsub("[A-Za-z]+", "S", comet_full$ID)

coldata_full <- merge(ids, dem_metal, by = "row.names", all = TRUE)
rownames(coldata_full) <- coldata_full$Row.names
coldata_full <- coldata_full[, -1]

for (tab in list(tel, comet_full, fish)) {
  coldata_full <- merge(coldata_full, tab, by = "row.names", all = TRUE)
  rownames(coldata_full) <- coldata_full$Row.names
  coldata_full <- coldata_full[, !(colnames(coldata_full) %in% c("Row.names", "Name.x", "Name.y"))]
}

colnames(coldata_full)[colnames(coldata_full) == "Status.x"] <- "Status"
coldata_full$Status <- factor(coldata_full$Status, levels = c("unexposed", "exposed"))

for (v in c("Age", "BMI", "tel.corrected", "LTL.Average.a.u.", "comet_OliveMoment")) {
  coldata_full[, v] <- as.numeric(coldata_full[, v])
}

convertor_full <- coldata_full[, c("X", "Methylation.data")]
convertor_full$X[convertor_full$X == ""] <- convertor_full$Methylation.data[convertor_full$X == ""]
seq_id_full <- gsub("-", "_", convertor_full$X)

## PSF scores keyed by participant ID, participants with a complete profile:
## the row set of the PSF models (Supplementary Table S8, Figure S4)
psf_full <- na.omit(psf_raw)
colnames(psf_full) <- make.names(sub("^PSF_", "", colnames(psf_full)))

## --- transcriptomic age ------------------------------------------------------
## predicted_RNAAge is read back from data/Bage.csv, written once by 02_rna_age.R:
## RNAAgeCalc::predict_age() is not deterministic across runs, so the published
## values are frozen in that file and every figure reads them from it
bage <- read.csv(file.path(raw_dir, "Bage.csv"), row.names = 1)
demo_data <- merge(demo, bage["predicted_RNAAge"], by = "row.names", all.x = TRUE)
rownames(demo_data) <- demo_data$Row.names
demo_data <- demo_data[, -1]

demo_full <- coldata_full[, c("Status", "Age", "Gender", "BMI", "Smoking",
                              "tel.corrected", "LTL.Average.a.u.", "comet_OliveMoment")]
demo_full$predicted_RNAAge <- demo_data[seq_id_full, "predicted_RNAAge"]

## --- outputs -----------------------------------------------------------------
write.csv(demo_data, file.path(proc_dir, "processed_demo_data.csv"))
write.csv(demo_full, file.path(proc_dir, "processed_demo_full.csv"))
write.csv(psf,       file.path(proc_dir, "processed_psf_data.csv"))
write.csv(psf_full,  file.path(proc_dir, "processed_psf_data_participant.csv"))
write.csv(expr,      file.path(proc_dir, "processed_exp_data.csv"))
write.csv(metal_z,   file.path(proc_dir, "processed_metal_zdata.csv"))
write.csv(coldata[, metals], file.path(proc_dir, "processed_metal_data.csv"))   # measured units

## tables that later scripts need as objects rather than as flat files
saveRDS(list(dem_metal = dem_metal, metal_raw = metal_raw, coldata_full = coldata_full,
             demo_data = demo_data, demo_full = demo_full, psf_full = psf_full,
             seq_id_full = seq_id_full),
        file.path(proc_dir, "preprocessed.rds"))

cat("participants with a sequencing ID:", nrow(coldata),
    "| all recruited participants:", nrow(coldata_full),
    "| PSF profiles:", nrow(psf_full), "\n")
