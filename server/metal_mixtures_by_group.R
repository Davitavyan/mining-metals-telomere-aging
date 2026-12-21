## =============================================================================
##  metal_mixtures_by_group.R
##  The models of metal_mixtures_combined.R, fitted within one region of
##  residence at a time. The region is given on the command line:
##      Rscript metal_mixtures_by_group.R exposed      (MRR)
##      Rscript metal_mixtures_by_group.R unexposed    (NMR)
##  An optional second argument fits one outcome only, which is how the array
##  job runs the eight outcomes of a region side by side.
##
##  Settings, seeds and thresholds are those of the combined run. The element
##  z-scores come from the input file and are therefore the pooled ones;
##  quartiles (qgcomp) and the median split (BKMR) are computed within the
##  region. Within a region a model has 21-37 participants for 19 elements and
##  four covariates, so qgcomp has about as many coefficients as participants
##  and rests on its Bayesian ridge prior: these results are exploratory next
##  to the combined models.
##
##  Run from the folder holding the input file and this script:
##      sbatch metal_mixtures_by_group.sbatch exposed
##      sbatch metal_mixtures_by_group.sbatch unexposed
##  or, one outcome per array task:
##      sbatch metal_mixtures_by_group_array.sbatch exposed
##
##  Input    metal_mixture_input.csv   written by the `mixture-input` chunk of Analysis.Rmd
##  Outputs  results/exposed_paper/    -> results/mixtures/exposed_paper/
##           results/unexposed_paper/  -> results/mixtures/unexposed_paper/
##           <outcome>_WQS.csv, _qgcomp.csv, _PIP.csv, mixture_effects.csv
##           (the .rds model objects are large and stay on the cluster)
## =============================================================================
library(gWQS)      # >= 3.0.0: repeated holdout (rh), plan_strategy
library(qgcomp)    # bayes = TRUE uses arm::bayesglm (installed with qgcomp)
library(bkmr)
library(caret)     # findLinearCombos

stopifnot(packageVersion("gWQS") >= "3.0.0")

## gwqs() runs the 100 repeated holdouts in parallel ("multicore" = forked workers);
## the workers are capped at the CPUs Slurm gave the job
## CPUs of the job: --cpus-per-task (one R process), else --ntasks, else 16
n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", Sys.getenv("SLURM_NTASKS", "16")))
options(mc.cores = n_cores)

## the exposure group to fit, and optionally one outcome (array jobs), from the command line
args <- commandArgs(trailingOnly = TRUE)
grp  <- args[1]
if (is.na(grp) || !grp %in% c("exposed", "unexposed"))
  stop("give the group: Rscript metal_mixtures_by_group.R exposed [outcome]   (or unexposed)")

out_dir <- file.path("results", paste0(grp, "_paper"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

covars   <- c("Age", "Smoking", "Gender", "BMI")
outcomes <- c("tel.corrected", "chr11_9384833", "chr12_949953", "chr3_169764968",
              "RAD52_region", "RAD52", "comet_OliveMoment", "RNAAge")

## one outcome (2nd argument, used by the array job) or all eight in turn
run_y <- if (length(args) >= 2) args[2] else outcomes
if (!all(run_y %in% outcomes)) stop("unknown outcome: ", paste(setdiff(run_y, outcomes), collapse = ", "))

mix    <- read.csv("metal_mixture_input.csv", row.names = 1)
metals <- setdiff(colnames(mix), c("Status", covars, outcomes))   # every other column is a metal
stopifnot(all(c("Status", covars, outcomes) %in% colnames(mix)), length(metals) > 1)
mix    <- mix[mix$Status == grp, ]                             # this group only

cat(format(Sys.time()), "| group:", grp, "| outcomes:", paste(run_y, collapse = ", "),
    "| cores:", n_cores, "| samples:", nrow(mix), "\n")
cat("metals (", length(metals), "):", paste(metals, collapse = ", "), "\n")
cat("gWQS", format(packageVersion("gWQS")), "| qgcomp", format(packageVersion("qgcomp")),
    "| bkmr", format(packageVersion("bkmr")), "\n\n")

for (y in run_y) {
  effects <- NULL

  ## one analysis set per outcome, shared by the three methods; all metals are used
  d     <- mix[complete.cases(mix[, c(y, metals, covars)]), ]
  mx    <- metals                                       # all 19 metals in every model, none dropped
  stopifnot("a metal is constant in these samples" = all(sapply(d[, mx], function(x) length(unique(x))) > 1))
  n_grp <- table(factor(d$Status, levels = c("unexposed", "exposed")))
  cat(format(Sys.time()), y, "| n =", nrow(d), "(NMR", n_grp[[1]], "/ MRR", n_grp[[2]], ") |",
      length(mx), "metals\n")
  n_info <- data.frame(group = grp, outcome = y, n = nrow(d), n_NMR = n_grp[[1]], n_MRR = n_grp[[2]],
                       n_metals = length(mx))

  ## ---- 1. WQS: positive index, q = NULL (z-scores), 1000 bootstraps x 100 holdouts ----
  tryCatch({
    wq <- gwqs(as.formula(paste(y, "~ wqs +", paste(covars, collapse = " + "))),
               data = d[, c(y, mx, covars)], mix_name = mx, q = NULL, validation = 0,
               b = 1000, rh = 100, b1_pos = TRUE, family = "gaussian",
               seed = 2016, plan_strategy = "multicore")
    w <- wq$final_weights                                # mix_name, Estimate, 2.5%, 97.5%
    w$threshold <- 1 / length(mx)
    w$selected  <- w$Estimate > w$threshold
    write.csv(w, file.path(out_dir, paste0(y, "_WQS.csv")), row.names = FALSE)
    saveRDS(wq, file.path(out_dir, paste0(y, "_WQS.rds")))

    co <- summary(wq)$coefficients                       # mean over the holdouts, "2.5 %", "97.5 %"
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

  ## ---- 2. qgcomp: quartiles, Bayesian ridge -----------------------------------------
  ## exposures scored here and passed with q = NULL. Quartile scores (qgcomp::quantize) for every
  ## metal; a metal whose quartile cut-points all fall on one value (Al: ~90% at the detection
  ## limit) would get score 0 for everyone, so it is scored 1 = above / 0 = at the detection
  ## limit instead. All 19 metals enter qgcomp.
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

    ci <- tail(matrix(qg$ci.coef, ncol = 2), 1)          # last term = psi1, the mixture effect
    effects <- rbind(effects, data.frame(n_info, method = "qgcomp",
                                         estimate  = tail(qg$coef, 1),
                                         conf.low  = ci[1], conf.high = ci[2],
                                         p         = c(tail(qg$pval, 1), NA)[1],
                                         pos.size  = c(qg$pos.size, NA)[1],
                                         neg.size  = c(qg$neg.size, NA)[1]))
    cat(format(Sys.time()), "  qgcomp done\n")
  }, error = function(e) cat("  qgcomp FAILED for", y, ":", conditionMessage(e), "\n"))

  ## ---- 3. BKMR: median-split outcome (median of this group), component-wise variable selection
  tryCatch({
    yb <- as.numeric(d[, y] > median(d[, y]))
    X  <- as.matrix(d[, covars])
    lc <- findLinearCombos(X)$remove
    if (!is.null(lc)) X <- X[, -lc, drop = FALSE]

    set.seed(123)
    bk  <- kmbayes(y = yb, Z = as.matrix(d[, mx]), X = X, iter = 10000,
                   verbose = FALSE, varsel = TRUE)
    pip <- ExtractPIPs(bk)                               # variable, PIP
    pip$threshold <- 0.5                                # median probability model, as when the results are read back
    pip$important <- pip$PIP > pip$threshold
    write.csv(pip, file.path(out_dir, paste0(y, "_PIP.csv")), row.names = FALSE)
    saveRDS(bk, file.path(out_dir, paste0(y, "_bkmr.rds")))
    cat(format(Sys.time()), "  BKMR done\n")
  }, error = function(e) cat("  BKMR FAILED for", y, ":", conditionMessage(e), "\n"))

  ## each outcome's effects in its own file (array tasks run side by side), then
  ## mixture_effects.csv rebuilt from all outcomes finished so far, in outcome order
  if (!is.null(effects)) {
    rownames(effects) <- NULL
    write.csv(effects, file.path(out_dir, paste0(y, "_effects.csv")), row.names = FALSE)
  }
  ef <- file.path(out_dir, paste0(outcomes, "_effects.csv"))
  ef <- ef[file.exists(ef)]
  if (length(ef)) write.csv(do.call(rbind, lapply(ef, read.csv)),
                            file.path(out_dir, "mixture_effects.csv"), row.names = FALSE)
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat(format(Sys.time()), "all done\n")
