## ---------------------------------------------------------------------------
##  05_psf_models.R
##  Region of residence and the pathway signal flow (PSF) scores of the
##  telomere maintenance mechanism pathway.
##
##  Each node is modelled with a linear model adjusted for age, sex, BMI and
##  smoking. Two kinds of node are taken out before the FDR correction:
##    degenerate  the score is constant across participants, so the coefficient
##                for region of residence is floating-point noise
##    duplicate   the score vector is identical to another node's (single-gene
##                nodes); one representative is tested and the others are
##                listed as its aliases
##  A composite score, the mean of the z-standardised scores of the tested
##  nodes, tests the pathway as a whole with a single model.
##
##  Inputs   results/processed/processed_psf_data_participant.csv,
##           results/processed/preprocessed.rds             (01_preprocess.R)
##  Outputs  results/tables/TableS8_psf_node_models.csv
##           results/tables/psf_composite_model.csv         (Methods)
##           results/processed/psf_fits.rds                 (used by 21, 31)
##  Paper    Supplementary Table S8; the 11 nodes with p < 0.05 are Figure S4
## ---------------------------------------------------------------------------

source("R/00_setup.R")

pre      <- readRDS(file.path(proc_dir, "preprocessed.rds"))
psf_full <- pre$psf_full

d <- cbind(psf_full, pre$coldata_full[rownames(psf_full), c("Status", covars)])
d$Status <- factor(d$Status, levels = c("unexposed", "exposed"))

psf_fit <- lapply(colnames(psf_full), function(g)
  lm(reformulate(c("Status", covars), g), data = d))
names(psf_fit) <- colnames(psf_full)

## --- node set: degenerate nodes dropped, duplicates collapsed ---------------
y_list <- lapply(psf_fit, function(f) model.response(model.frame(f)))
stopifnot("PSF models differ in row sets" = length(unique(lengths(y_list))) == 1)

degenerate <- names(y_list)[sapply(y_list, sd) < 1e-8]
cand       <- setdiff(names(y_list), degenerate)
y_key      <- sapply(y_list[cand], function(y) paste(signif(y, 10), collapse = ","))
rep_of     <- setNames(cand[match(y_key, y_key)], cand)
tested     <- cand[!duplicated(y_key)]

psf_models <- do.call(rbind, lapply(tested, function(g) {
  co <- summary(psf_fit[[g]])$coefficients
  if (!("Statusexposed" %in% rownames(co))) return(NULL)
  data.frame(node     = g,
             aliases  = paste(setdiff(names(rep_of)[rep_of == g], g), collapse = "; "),
             estimate = co["Statusexposed", "Estimate"],
             se       = co["Statusexposed", "Std. Error"],
             t        = co["Statusexposed", "t value"],
             p        = co["Statusexposed", "Pr(>|t|)"],
             n        = nobs(psf_fit[[g]]), row.names = NULL)
}))
psf_models$fdr <- p.adjust(psf_models$p, method = "BH")
psf_models     <- psf_models[order(psf_models$p), ]

## the nodes reported in Figure S4 are those with p < 0.05
stopifnot(setequal(psf_models$node[psf_models$p < 0.05], psf_report))

## --- pathway-level composite ------------------------------------------------
mf_comp <- model.frame(psf_fit[[tested[1]]])
mf_comp$PSF_composite <- rowMeans(sapply(y_list[tested], function(y) as.numeric(scale(y))))
comp_fit <- lm(reformulate(c("Status", covars), "PSF_composite"), data = mf_comp)
comp_co  <- summary(comp_fit)$coefficients
psf_composite <- data.frame(node     = "PSF composite (mean z of tested nodes)",
                            n_nodes  = length(tested),
                            estimate = comp_co["Statusexposed", "Estimate"],
                            se       = comp_co["Statusexposed", "Std. Error"],
                            t        = comp_co["Statusexposed", "t value"],
                            p        = comp_co["Statusexposed", "Pr(>|t|)"],
                            n        = nobs(comp_fit))

write.csv(psf_models,    file.path(tab_dir, "TableS8_psf_node_models.csv"), row.names = FALSE)
write.csv(psf_composite, file.path(tab_dir, "psf_composite_model.csv"),     row.names = FALSE)
saveRDS(list(fits = psf_fit, tested = tested, data = d),
        file.path(proc_dir, "psf_fits.rds"))

cat("PSF nodes:", length(y_list), "| degenerate removed:", length(degenerate),
    "| duplicates collapsed:", length(cand) - length(tested),
    "| tested:", nrow(psf_models), "| lowest FDR:", signif(min(psf_models$fdr), 3), "\n")
