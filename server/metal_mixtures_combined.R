## =============================================================================
##  metal_mixtures_combined.R
##  Element-mixture models, MRR and NMR participants together: weighted
##  quantile sum regression (gWQS), quantile g-computation (qgcomp) and
##  Bayesian kernel machine regression (bkmr).
##
##  These are the main models of the manuscript. Region of residence is not a
##  covariate and the participants are not stratified by it; the same models
##  fitted within one region at a time are in metal_mixtures_by_group.R.
##
##  All 19 elements enter every model and all models are adjusted for age,
##  sex, BMI and smoking. For each outcome the three methods use the same
##  participants: those with the outcome, all 19 elements and the covariates.
##
##  Run from a folder holding the input file and this script:
##      sbatch metal_mixtures_combined.sbatch
##  or  Rscript metal_mixtures_combined.R
##
##  Input    metal_mixture_input.csv   written by the `mixture-input` chunk of Analysis.Rmd
##  Outputs  results/<outcome>_WQS.csv, _qgcomp.csv, _PIP.csv   (8 outcomes)
##           results/mixture_effects.csv
##           results/<outcome>_WQS_diagnostics.pdf, sessionInfo.txt
##           results/<outcome>_WQS.rds, _bkmr.rds   (large; kept on the cluster)
##
##  Copy the csv files and mixture_effects.csv back into
##  results/mixtures/combined/ of the project, where the `mixture-results` chunk
##  reads them.
##
##  Selection thresholds written into the csv files (the `mixture-results` chunk
##  recomputes them the same way):
##    WQS     1 / number of elements
##    qgcomp  1 / number of elements in that direction, separately for + and -
##            (rescaled to one direction when the results are read back)
##    BKMR    PIP > 0.5, the median probability model
## =============================================================================

library(gWQS)      # >= 3.0.0: repeated holdout (rh), plan_strategy
library(qgcomp)    # bayes = TRUE uses arm::bayesglm
library(bkmr)
library(caret)     # findLinearCombos

stopifnot(packageVersion("gWQS") >= "3.0.0")

## gwqs() runs the 100 repetitions in parallel (forked workers), capped at the
## CPUs the scheduler gave the job
n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", Sys.getenv("SLURM_NTASKS", "32")))
options(mc.cores = n_cores)

out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)

covars   <- c("Age", "Smoking", "Gender", "BMI")
outcomes <- c("tel.corrected", "chr11_9384833", "chr12_949953", "chr3_169764968",
              "RAD52_region", "RAD52", "comet_OliveMoment", "RNAAge")

mix    <- read.csv("metal_mixture_input.csv", row.names = 1)
metals <- setdiff(colnames(mix), c("Status", covars, outcomes))   # every other column is an element
stopifnot(all(c("Status", covars, outcomes) %in% colnames(mix)), length(metals) > 1)

cat(format(Sys.time()), "| cores:", n_cores, "| participants:", nrow(mix), "\n")
cat("elements (", length(metals), "):", paste(metals, collapse = ", "), "\n")
cat("gWQS", format(packageVersion("gWQS")), "| qgcomp", format(packageVersion("qgcomp")),
    "| bkmr", format(packageVersion("bkmr")), "\n\n")

effects <- NULL

for (y in outcomes) {

  d     <- mix[complete.cases(mix[, c(y, metals, covars)]), ]
  mx    <- metals                                  # all 19 elements, none dropped
  stopifnot("an element is constant in these participants" =
              all(sapply(d[, mx], function(x) length(unique(x))) > 1))
  n_grp <- table(factor(d$Status, levels = c("unexposed", "exposed")))
  cat(format(Sys.time()), y, "| n =", nrow(d), "(NMR", n_grp[[1]], "/ MRR", n_grp[[2]], ") |",
      length(mx), "elements\n")
  n_info <- data.frame(outcome = y, n = nrow(d), n_NMR = n_grp[[1]], n_MRR = n_grp[[2]],
                       n_metals = length(mx))

  ## ---- 1. WQS: positive index, q = NULL (z-scores), 1000 bootstraps x 100 repetitions ----
  tryCatch({
    wq <- gwqs(as.formula(paste(y, "~ wqs +", paste(covars, collapse = " + "))),
               data = d[, c(y, mx, covars)], mix_name = mx, q = NULL, validation = 0,
               b = 1000, rh = 100, b1_pos = TRUE, family = "gaussian",
               seed = 2016, plan_strategy = "multicore")
    w <- wq$final_weights                          # mix_name, Estimate, 2.5%, 97.5%
    w$threshold <- 1 / length(mx)
    w$selected  <- w$Estimate > w$threshold
    write.csv(w, file.path(out_dir, paste0(y, "_WQS.csv")), row.names = FALSE)
    saveRDS(wq, file.path(out_dir, paste0(y, "_WQS.rds")))

    co <- summary(wq)$coefficients                 # mean over the repetitions, "2.5 %", "97.5 %"
    ci <- grep("%", colnames(co))
    effects <- rbind(effects, data.frame(n_info, method = "WQS",
                                         estimate  = co["wqs", 1],
                                         conf.low  = co["wqs", ci[1]],
                                         conf.high = co["wqs", ci[2]],
                                         p = NA, pos.size = NA, neg.size = NA))

    pdf(file.path(out_dir, paste0(y, "_WQS_diagnostics.pdf")))
    try(print(gwqs_scatterplot(wq)))
    try(print(gwqs_fitted_vs_resid(wq)))
    try(print(gwqs_boxplot(wq)))
    dev.off()
    cat(format(Sys.time()), "  WQS done\n")
  }, error = function(e) cat("  WQS FAILED for", y, ":", conditionMessage(e), "\n"))

  ## ---- 2. qgcomp: quartiles, Bayesian ridge ------------------------------------------
  ## Exposures are scored here and passed with q = NULL. Every element gets quartile
  ## scores (qgcomp::quantize); an element whose quartile cut-points all fall on one
  ## value (Al, about 90 % at the detection limit) would score 0 for everyone, so it is
  ## scored 1 = above / 0 = at the detection limit instead. All 19 elements enter.
  qz <- quantize(d[, mx], expnms = mx, q = 4)$data
  for (m in mx) if (length(unique(qz[[m]])) == 1) {
    qz[[m]] <- as.numeric(d[[m]] > min(d[[m]]))
    cat("  ", m, ": one quartile score -> detected / not detected (", sum(qz[[m]]), "detected )\n")
  }
  qd <- data.frame(d[, c(y, covars)], qz[, mx])
  tryCatch({
    qg <- qgcomp.glm.noboot(as.formula(paste(y, "~", paste(c(mx, covars), collapse = " + "))),
                            data = qd[, c(y, mx, covars)], expnms = mx,
                            family = gaussian(), bayes = TRUE, q = NULL)
    w <- data.frame(metal   = c(names(qg$pos.weights), names(qg$neg.weights)),
                    weights = c(qg$pos.weights, qg$neg.weights),
                    way     = rep(c("+", "-"), c(length(qg$pos.weights), length(qg$neg.weights))))
    w$cutoff      <- ifelse(w$way == "+", 1 / sum(w$way == "+"), 1 / sum(w$way == "-"))
    w$significant <- w$weights > w$cutoff
    write.csv(w, file.path(out_dir, paste0(y, "_qgcomp.csv")), row.names = FALSE)

    ci <- tail(matrix(qg$ci.coef, ncol = 2), 1)    # last term = psi1, the mixture effect
    effects <- rbind(effects, data.frame(n_info, method = "qgcomp",
                                         estimate  = tail(qg$coef, 1),
                                         conf.low  = ci[1], conf.high = ci[2],
                                         p         = c(tail(qg$pval, 1), NA)[1],
                                         pos.size  = c(qg$pos.size, NA)[1],
                                         neg.size  = c(qg$neg.size, NA)[1]))
    cat(format(Sys.time()), "  qgcomp done\n")
  }, error = function(e) cat("  qgcomp FAILED for", y, ":", conditionMessage(e), "\n"))

  ## ---- 3. BKMR: outcome split at its median, component-wise variable selection -------
  tryCatch({
    yb <- as.numeric(d[, y] > median(d[, y]))
    X  <- as.matrix(d[, covars])
    lc <- findLinearCombos(X)$remove
    if (!is.null(lc)) X <- X[, -lc, drop = FALSE]

    set.seed(123)
    bk  <- kmbayes(y = yb, Z = as.matrix(d[, mx]), X = X, iter = 10000,
                   verbose = FALSE, varsel = TRUE)
    pip <- ExtractPIPs(bk)                         # variable, PIP
    pip$threshold <- 0.5                           # median probability model
    pip$important <- pip$PIP > pip$threshold
    write.csv(pip, file.path(out_dir, paste0(y, "_PIP.csv")), row.names = FALSE)
    saveRDS(bk, file.path(out_dir, paste0(y, "_bkmr.rds")))
    cat(format(Sys.time()), "  BKMR done\n")
  }, error = function(e) cat("  BKMR FAILED for", y, ":", conditionMessage(e), "\n"))

  ## rewritten after every outcome, so a stopped job keeps what has finished
  rownames(effects) <- NULL
  write.csv(effects, file.path(out_dir, "mixture_effects.csv"), row.names = FALSE)
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat(format(Sys.time()), "all done\n")
