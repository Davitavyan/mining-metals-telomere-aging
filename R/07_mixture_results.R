## ---------------------------------------------------------------------------
##  07_mixture_results.R
##  Reads the cluster output of the three mixture methods, applies the
##  selection thresholds and writes the three supplementary weight tables.
##
##  Thresholds, per outcome and per method
##    WQS     mean weight over the 100 repetitions > 1 / number of elements
##    qgcomp  one-direction weight > 1 / number of elements
##    BKMR    posterior inclusion probability > 0.5 (the median probability
##            model, which is also the prior inclusion probability of the
##            default prior)
##  An element above the threshold in at least two methods is a consensus
##  element. WQS was fitted with validation = 0, so its index coefficient is
##  descriptive rather than a test.
##
##  qgcomp weights in one direction: the cluster wrote positive and negative
##  weights, each scaled within its own direction. pos.size and neg.size (the
##  sums of |beta| per direction) are in mixture_effects.csv, so |beta_j| is
##  recovered as weight x size of its direction and rescaled over all elements,
##  which makes the weights sum to one as the WQS weights do. No refitting is
##  needed, and the direction of the joint effect stays in psi.
##
##  Inputs   results/mixtures/combined/        (cluster, MRR + NMR together)
##           results/mixtures/exposed_paper/   (cluster, MRR)
##           results/mixtures/unexposed_paper/ (cluster, NMR)
##  Outputs  results/tables/TableS10_mixture_weights_combined.csv
##           results/tables/TableS11_mixture_weights_NMR.csv
##           results/tables/TableS12_mixture_weights_MRR.csv
##           results/tables/mixture_effects_combined.csv   (psi, Results text)
##           results/tables/mixture_effects_by_group.csv
##           results/tables/mixture_thresholds*.csv, mixture_consensus*.csv
##           results/processed/mixture_weights.rds         (used by 12, 22)
##  Paper    Supplementary Tables S10, S11 and S12; the overall mixture effects
##           quoted in the Results
## ---------------------------------------------------------------------------

source("R/00_setup.R")

mix_files <- c(paste0(rep(names(outcomes), each = 3), c("_WQS.csv", "_qgcomp.csv", "_PIP.csv")),
               "mixture_effects.csv")
stopifnot("cluster results missing in results/mixtures/combined" =
            all(file.exists(file.path(mix_dir, mix_files))))
grp_ready <- all(sapply(grp_dir, function(p) all(file.exists(file.path(p, mix_files)))))

## |beta_j| / sum of |beta| over all elements, from the two sets of
## direction-scaled weights the cluster wrote
qg_one_dir <- function(qg, eq) {
  stopifnot("one qgcomp row in mixture_effects per outcome" = nrow(eq) == 1)
  size <- c(abs(eq$pos.size), abs(eq$neg.size))
  size[is.na(size)] <- 0                       # a direction with no elements
  b <- qg$weights * ifelse(qg$way == "+", size[1], size[2])
  b / sum(b)
}

## one row per outcome x method x element
read_weights <- function(dir, eff) {
  do.call(rbind, lapply(names(outcomes), function(y) {
    wq <- read.csv(file.path(dir, paste0(y, "_WQS.csv")), check.names = FALSE)
    qg <- read.csv(file.path(dir, paste0(y, "_qgcomp.csv")))
    pp <- read.csv(file.path(dir, paste0(y, "_PIP.csv")))
    eq <- eff[eff$method == "qgcomp" & eff$outcome == y, ]
    rbind(data.frame(outcome = y, method = "WQS", metal = wq$mix_name, value = wq$Estimate,
                     low = wq[["2.5%"]], high = wq[["97.5%"]], threshold = 1 / nrow(wq)),
          data.frame(outcome = y, method = "qgcomp", metal = qg$metal, value = qg_one_dir(qg, eq),
                     low = NA, high = NA, threshold = 1 / nrow(qg)),
          data.frame(outcome = y, method = "BKMR", metal = pp$variable, value = pp$PIP,
                     low = NA, high = NA, threshold = 0.5))
  }))
}

## --- MRR and NMR combined (the main models) --------------------------------
mix_eff <- read.csv(file.path(mix_dir, "mixture_effects.csv"))
mix_w   <- read_weights(mix_dir, mix_eff)
mix_w$selected <- mix_w$value > mix_w$threshold

## threshold and the elements above it, largest weight first
key <- paste(mix_w$outcome, mix_w$method)
thr_tab <- do.call(rbind, lapply(split(mix_w, factor(key, levels = unique(key))), function(k) {
  k <- k[order(-k$value), ]
  data.frame(Outcome = outcomes[[k$outcome[1]]], Method = k$method[1], n_metals = nrow(k),
             threshold = k$threshold[1], n_selected = sum(k$selected),
             selected = paste(k$metal[k$selected], collapse = ", "))
}))
rownames(thr_tab) <- NULL

n_sel <- aggregate(selected ~ outcome + metal, data = mix_w, FUN = sum)
cons_tab <- do.call(rbind, lapply(names(outcomes), function(y) {
  k <- n_sel[n_sel$outcome == y & n_sel$selected >= 2, ]
  k <- k[order(-k$selected, k$metal), ]
  data.frame(Outcome = outcomes[[y]],
             consensus = paste(ifelse(k$selected == 3, paste(k$metal, "(all 3)"), k$metal),
                               collapse = ", "))
}))

## --- within each region of residence ---------------------------------------
mix_w_g <- NULL; mix_eff_g <- NULL; thr_tab_g <- NULL; cons_tab_g <- NULL
if (grp_ready) {
  mix_w_g <- do.call(rbind, lapply(names(grp_dir), function(g) {
    eff_g <- read.csv(file.path(grp_dir[[g]], "mixture_effects.csv"))
    data.frame(group = group_lab[[g]], read_weights(grp_dir[[g]], eff_g))
  }))
  mix_w_g$selected <- mix_w_g$value > mix_w_g$threshold

  key <- paste(mix_w_g$group, mix_w_g$outcome, mix_w_g$method)
  thr_tab_g <- do.call(rbind, lapply(split(mix_w_g, factor(key, levels = unique(key))), function(k) {
    k <- k[order(-k$value), ]
    data.frame(Group = k$group[1], Outcome = outcomes[[k$outcome[1]]], Method = k$method[1],
               n_metals = nrow(k), threshold = k$threshold[1], n_selected = sum(k$selected),
               selected = paste(k$metal[k$selected], collapse = ", "))
  }))
  rownames(thr_tab_g) <- NULL

  n_sel_g <- aggregate(selected ~ group + outcome + metal, data = mix_w_g, FUN = sum)
  cons_g <- function(g, y) {
    k <- n_sel_g[n_sel_g$group == g & n_sel_g$outcome == y & n_sel_g$selected >= 2, ]
    k <- k[order(-k$selected, k$metal), ]
    paste(ifelse(k$selected == 3, paste(k$metal, "(all 3)"), k$metal), collapse = ", ")
  }
  cons_tab_g <- data.frame(Outcome = outcomes,
                           "MRR + NMR" = cons_tab$consensus[match(outcomes, cons_tab$Outcome)],
                           MRR = sapply(names(outcomes), function(y) cons_g("MRR", y)),
                           NMR = sapply(names(outcomes), function(y) cons_g("NMR", y)),
                           check.names = FALSE, row.names = NULL)

  mix_eff_g <- do.call(rbind, lapply(names(grp_dir), function(g)
    read.csv(file.path(grp_dir[[g]], "mixture_effects.csv"))))
  mix_eff_g$group <- group_lab[mix_eff_g$group]
} else {
  warning("by-group cluster results are missing; Tables S11 and S12 and ",
          "Figures S6 and S7 need them", call. = FALSE)
}

## --- supplementary weight tables (one row per outcome x element) ------------
mix_supp <- function(w, eff) {
  w$outcome <- as.character(w$outcome)
  w$metal   <- as.character(w$metal)
  pick <- function(m, cols, nm) setNames(w[w$method == m, c("outcome", "metal", cols)],
                                         c("outcome", "metal", nm))
  tab <- merge(merge(pick("WQS",    c("value", "low", "high", "selected"),
                          c("wqs", "wqs_low", "wqs_high", "wqs_sel")),
                     pick("qgcomp", c("value", "selected"), c("qg", "qg_sel")), all = TRUE),
               pick("BKMR", c("value", "threshold", "selected"), c("pip", "bk_thr", "bk_sel")),
               all = TRUE)
  tab$n_methods <- rowSums(tab[, c("wqs_sel", "qg_sel", "bk_sel")], na.rm = TRUE)
  eq <- eff[eff$method == "qgcomp", ]
  tab$n <- eq$n[match(tab$outcome, eq$outcome)]
  tab <- tab[order(match(tab$outcome, names(outcomes)), -tab$n_methods, tab$metal), ]
  data.frame(Outcome                   = unname(outcomes[tab$outcome]),
             n                         = tab$n,
             Element                   = tab$metal,
             "WQS weight"              = round(tab$wqs, 3),
             "WQS 2.5%"                = round(tab$wqs_low, 3),
             "WQS 97.5%"               = round(tab$wqs_high, 3),
             "WQS above threshold"     = tab$wqs_sel,
             "qgcomp weight"           = round(tab$qg, 3),
             "qgcomp above threshold"  = tab$qg_sel,
             "BKMR PIP"                = round(tab$pip, 3),
             "BKMR threshold"          = round(tab$bk_thr, 3),
             "BKMR above threshold"    = tab$bk_sel,
             "Methods above threshold" = tab$n_methods,
             Consensus                 = tab$n_methods >= 2,
             check.names = FALSE, row.names = NULL)
}

write.csv(mix_supp(mix_w, mix_eff),
          file.path(tab_dir, "TableS10_mixture_weights_combined.csv"), row.names = FALSE, na = "")
if (grp_ready) {
  write.csv(mix_supp(mix_w_g[mix_w_g$group == "NMR", ], mix_eff_g[mix_eff_g$group == "NMR", ]),
            file.path(tab_dir, "TableS11_mixture_weights_NMR.csv"), row.names = FALSE, na = "")
  write.csv(mix_supp(mix_w_g[mix_w_g$group == "MRR", ], mix_eff_g[mix_eff_g$group == "MRR", ]),
            file.path(tab_dir, "TableS12_mixture_weights_MRR.csv"), row.names = FALSE, na = "")
  write.csv(thr_tab_g,  file.path(tab_dir, "mixture_thresholds_by_group.csv"), row.names = FALSE)
  write.csv(cons_tab_g, file.path(tab_dir, "mixture_consensus_by_group.csv"),  row.names = FALSE)
  write.csv(mix_eff_g,  file.path(tab_dir, "mixture_effects_by_group.csv"),    row.names = FALSE)
}
write.csv(thr_tab,  file.path(tab_dir, "mixture_thresholds_combined.csv"), row.names = FALSE)
write.csv(cons_tab, file.path(tab_dir, "mixture_consensus_combined.csv"),  row.names = FALSE)
write.csv(mix_eff,  file.path(tab_dir, "mixture_effects_combined.csv"),    row.names = FALSE)

saveRDS(list(mix_w = mix_w, mix_w_g = mix_w_g, mix_eff = mix_eff, mix_eff_g = mix_eff_g,
             grp_ready = grp_ready),
        file.path(proc_dir, "mixture_weights.rds"))

print(cons_tab, row.names = FALSE)
