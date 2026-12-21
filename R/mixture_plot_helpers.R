## ---------------------------------------------------------------------------
##  mixture_plot_helpers.R
##  Panel builders shared by Figure 3 (12_figure3.R) and Supplementary
##  Figures S6 and S7 (22_figureS6_S7.R), so that the combined models and the
##  models within each region of residence are drawn the same way.
##
##    mix_row / mix_rows   rows A-C: one method, the outcomes side by side
##    sel_plot             the grid of elements above threshold, by method
##
##  Sourced, not run. Needs ggplot2 >= 3.5.0 (axes = "all" in facet_wrap).
## ---------------------------------------------------------------------------

library(ggplot2)

## order the elements inside each facet by value: largest on top, ties A-Z,
## missing values at the bottom. The y axis holds metal___outcome keys, which
## strip_id turns back into element names at drawing time.
order_within <- function(d, val) {
  d$y_id <- paste(d$metal, d$outcome, sep = "___")
  o <- order(d$outcome, val, as.character(d$metal),
             decreasing = c(FALSE, FALSE, TRUE), method = "radix", na.last = FALSE)
  d$y_id <- factor(d$y_id, levels = unique(d$y_id[o]))
  d
}
strip_id <- function(x) sub("___.*$", "", x)

theme_mix <- theme_minimal(base_size = 8) +
  theme(text                = element_text(colour = "black"),
        plot.title          = element_text(face = "bold", size = 9, margin = margin(b = 2)),
        plot.title.position = "panel",
        plot.margin         = margin(1, 4, 1, 0),
        plot.tag            = element_text(face = "bold", size = 20, hjust = 0, vjust = 1,
                                           margin = margin(r = -9)),   # overhangs the element names
        plot.tag.location   = "margin", plot.tag.position = "left",
        strip.text          = element_text(face = "bold", size = 8.5, colour = "grey10",
                                           margin = margin(2, 0, 2, 0)),
        axis.text.x         = element_text(size = 8.5, colour = "black", margin = margin(t = 1.5)),
        axis.text.y         = element_text(size = 8, colour = "black"),
        axis.title.x        = element_text(face = "bold.italic", size = 10.5, margin = margin(t = 1.5)),
        axis.line           = element_line(colour = "grey20", linewidth = 0.4),
        axis.ticks          = element_line(colour = "grey20", linewidth = 0.3),
        axis.ticks.length   = unit(2, "pt"),
        panel.grid.major.y  = element_blank(), panel.grid.minor = element_blank(),
        panel.spacing.x     = unit(12, "pt"),
        legend.position     = "none")

## one method, one row of facets; the dashed line is that method's threshold
mix_row <- function(d, t, outs, fill, tag, title, xlab, x_scale, digits = 3,
                    ci = FALSE, lab_pt = 8.5) {
  d <- order_within(d[d$outcome %in% outs, ], d$value[d$outcome %in% outs])
  d$sel <- factor(ifelse(d$selected, "above", "below"), levels = c("above", "below"))
  t <- t[t$outcome %in% outs & !is.na(t$threshold), ]
  p <- ggplot(d, aes(value, y_id)) + geom_col(aes(fill = sel), width = 0.7)
  if (ci) p <- p + geom_errorbar(aes(xmin = low, xmax = high), width = 0.3, colour = "grey45")
  p + geom_vline(data = t, aes(xintercept = threshold), linetype = "dashed") +
    geom_text(data = t, aes(x = threshold, y = -Inf,
                            label = formatC(threshold, format = "f", digits = digits)),
              hjust = -0.05, vjust = -0.4, size = lab_pt / .pt, inherit.aes = FALSE) +
    facet_wrap(~ outcome, nrow = 1, scales = "free_y", axes = "all", axis.labels = "all",
               labeller = as_labeller(outcomes)) +
    scale_y_discrete(labels = strip_id, expand = expansion(add = c(1.3, 0.6))) +
    x_scale +
    scale_fill_manual(values = c(above = fill, below = "grey80"), drop = FALSE) +
    labs(tag = tag, title = title, x = xlab, y = NULL) +
    theme_mix
}

## the three method rows of one block
mix_rows <- function(w, thr, outs, fill, tags, lab_pt = 8.5) {
  m <- function(x, meth) x[x$method == meth, ]
  ## weight axes: default breaks, every other one when there would be more than five
  few <- function(l) {
    b <- scales::extended_breaks()(l); b <- b[b >= l[1] & b <= l[2]]
    if (length(b) > 5) b[c(TRUE, FALSE)] else b
  }
  list(mix_row(m(w, "WQS"), m(thr, "WQS"), outs, fill, tags[1],
               "WQS weights, positive index (bars: mean, whiskers: 95% interval over 100 repetitions)",
               "WQS weight", scale_x_continuous(breaks = few), ci = TRUE, lab_pt = lab_pt),
       mix_row(m(w, "qgcomp"), m(thr, "qgcomp"), outs, fill, tags[2],
               "qgcomp weights, |beta| of each metal / sum of |beta| over all metals",
               "qgcomp weight", scale_x_continuous(breaks = few), lab_pt = lab_pt),
       mix_row(m(w, "BKMR"), m(thr, "BKMR"), outs, fill, tags[3],
               "BKMR posterior inclusion probabilities", "PIP",
               scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                                  labels = c("0", "0.5", "1")),
               digits = 2, lab_pt = lab_pt))
}

## which methods put each element above its threshold
code <- c(WQS = "W", qgcomp = "Q", BKMR = "B")

theme_sel <- theme_minimal(base_size = 13) +
  theme(text                 = element_text(colour = "black"),
        plot.title           = element_text(face = "bold", size = 15, margin = margin(l = 25, b = 3)),
        plot.subtitle        = element_text(size = 12.5, margin = margin(l = 25, b = 2)),
        plot.title.position  = "plot",
        plot.tag             = element_text(face = "bold", size = 20, hjust = 0, vjust = 1),
        plot.tag.location    = "plot", plot.tag.position = c(0, 0.983),
        panel.grid           = element_blank(),
        axis.text.x.top      = element_text(angle = 30, hjust = 0, vjust = 0, face = "bold",
                                            size = 18, colour = "grey30"),
        axis.text.y          = element_text(face = "bold", size = 17.5, colour = "grey30"),
        axis.line.y          = element_line(colour = "grey20", linewidth = 0.4),
        axis.ticks           = element_line(colour = "grey20", linewidth = 0.3),
        legend.position      = "bottom",
        legend.box.spacing   = unit(6, "pt"),
        legend.title         = element_text(face = "bold.italic", size = 17.5),
        legend.key.size      = unit(17.7, "pt"),
        legend.key.spacing.x = unit(5, "pt"),
        legend.text          = element_text(size = 17.5, margin = margin(l = 6)),
        plot.margin          = margin(4, 40, 4, 2))

## elements ordered by how often they are selected over the outcomes shown
sel_plot <- function(w, outs, tag, title, txt_pt = 17.5) {
  w <- w[w$outcome %in% outs, ]
  w$outcome <- as.character(w$outcome)
  w$metal   <- as.character(w$metal)
  n_sel     <- tapply(w$selected, w$metal, sum, na.rm = TRUE)
  metal_lev <- rev(names(n_sel)[order(-n_sel, names(n_sel))])
  sel_grid  <- expand.grid(outcome = outs, metal = metal_lev, stringsAsFactors = FALSE)
  cell <- paste(w$outcome, w$metal)
  key  <- paste(sel_grid$outcome, sel_grid$metal)
  sel_grid$label <- sapply(key, function(k) paste(code[w$method[cell == k & w$selected]], collapse = " "))
  n <- sapply(key, function(k) sum(w$selected[cell == k], na.rm = TRUE))
  sel_grid$n_methods <- factor(n, levels = 0:3)
  sel_grid$all3      <- n == 3
  sel_grid$face      <- ifelse(n == 3, "bold", "plain")
  sel_grid$outcome   <- factor(sel_grid$outcome, levels = outs)
  sel_grid$metal     <- factor(sel_grid$metal, levels = metal_lev)
  ggplot(sel_grid, aes(outcome, metal)) +
    geom_tile(aes(fill = n_methods), colour = "white", linewidth = 0.8) +
    geom_text(aes(label = label, colour = all3, fontface = face), size = txt_pt / .pt) +
    scale_fill_manual(values = c("0" = "grey97", "1" = "grey85", "2" = "grey62", "3" = "grey35"),
                      name = "Methods above threshold", drop = FALSE,
                      guide = guide_legend(override.aes = list(colour = NA))) +
    scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
    scale_x_discrete(labels = outcomes, position = "top") +
    labs(tag = tag, title = title, subtitle = "W = WQS, Q = qgcomp, B = BKMR", x = NULL, y = NULL) +
    theme_sel
}
