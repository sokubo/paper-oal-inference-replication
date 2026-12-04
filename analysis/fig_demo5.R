# fig_demo5.R -- Paper 3, version 1.6: Figure 1, the demonstration of the problem in Section 2 (2026-11-29 JST).
# The two cells of the demonstration are cells I (n = 500, p = 20) and II (n = 200, p = 50) of the battery
# (sim_battery5.R): the same replications, seeds and folds. The figure shows the coverage of nominal 95 percent
# intervals of the published-rule OAL-IPW pipeline, the naive OAL-IPW pipeline (gamma = 2) and OBS-thr (cross-fitted
# AIPW, stacked sandwich) with Y in the unit of the battery (c = 1) and in units ten times coarser (c = 0.1), read
# from the units check (units_check5.R, whose rows with c = 1 reproduce the battery). The IPW pipelines use the
# fixed-weight sandwich (cov_emp), OBS-thr the stacked sandwich (cov_stk), as in the main coverage table of
# Section 4. A combination flagged by the reading rules of the units check (failures in more than 5 percent of the
# replications, or degenerate sets) stops the script: none is expected at c = 1 or 0.1 for these arms and cells.
# 2026-11-30 (SO's decision 3): a second row, the published rule with its selection on Y standardized to unit variance
# (units-check arm oal_se_ipw_std; the estimate and its standard errors on Y). Its coverage is the same at every c, so
# its two circles coincide and carry one label. The figure is 0.55 inches taller for the fourth row.
# Usage (from analysis/): Rscript fig_demo5.R [directory with units5_table.csv and units5_selection.csv] [png file]
suppressMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
OUT <- if (length(args) >= 1) args[1] else "output"
PNG <- if (length(args) >= 2) args[2] else file.path("output", "fig1_demo.png")   # then copied to the figures folder of the paper
tab <- read.csv(file.path(OUT, "units5_table.csv"), comment.char = "#", stringsAsFactors = FALSE)
sel <- read.csv(file.path(OUT, "units5_selection.csv"), comment.char = "#", stringsAsFactors = FALSE)
CELLS <- c(I = "Cell I (n = 500, p = 20)", II = "Cell II (n = 200, p = 50)")
ARMS <- c(oal_se_ipw = "OAL-IPW, published rule", oal_se_ipw_std = "OAL-IPW, published rule, standardized Y",
          oal_ipw = "naive OAL-IPW (gamma = 2)", out_thr = "OBS-thr (AIPW)")
LAB_ARMS <- c(`OAL-IPW, published rule` = expression("OAL-IPW, published rule"),
              `OAL-IPW, published rule, standardized Y` = expression("OAL-IPW, published rule, standardized Y"),
              `naive OAL-IPW (gamma = 2)` = expression("naive OAL-IPW (" * gamma * " = 2)"),
              `OBS-thr (AIPW)` = expression("OBS-thr (AIPW)"))
IPW <- c("oal_ipw", "oal_se_ipw", "oal_se_ipw_std")
UNITS <- c(`1` = "Y in the unit of the battery (c = 1)", `0.1` = "Y in units ten times coarser (c = 0.1)")
one <- function(cl, a, cc, m) {
  v <- tab$value[tab$cell == cl & tab$arm == a & abs(tab$scale - cc) < 1e-12 & tab$measure == m]
  if (length(v) != 1 || !is.finite(v)) stop("no unique finite value: ", cl, " ", a, " ", cc, " ", m); v
}
flagged <- function(cl, a, cc) {
  r <- sel[sel$cell == cl & sel$arm == a & abs(sel$scale - cc) < 1e-12, ]
  if (nrow(r) != 1) stop("no unique selection row: ", cl, " ", a, " ", cc)
  isTRUE(r$flag_fails) || isTRUE(r$flag_degenerate)
}
rows <- list()
for (cl in names(CELLS)) for (a in names(ARMS)) for (u in names(UNITS)) {
  cc <- as.numeric(u)
  if (flagged(cl, a, cc)) stop("flagged by the reading rules: ", cl, " ", a, " c = ", u)
  rows[[length(rows) + 1]] <- data.frame(cell = CELLS[[cl]], arm = ARMS[[a]], unit = UNITS[[u]],
                                         cov = 100 * one(cl, a, cc, if (a %in% IPW) "cov_emp" else "cov_stk"))
}
d <- do.call(rbind, rows)
d$cell <- factor(d$cell, levels = unname(CELLS)); d$arm <- factor(d$arm, levels = rev(unname(ARMS)))
d$unit <- factor(d$unit, levels = unname(UNITS))
w <- reshape(d, idvar = c("cell", "arm"), timevar = "unit", direction = "wide")
names(w) <- c("cell", "arm", "c1", "c01")
# value labels: the battery's unit above the point and the coarser unit below it; a single label when they coincide
w$same <- abs(w$c1 - w$c01) < 0.05
lab <- rbind(data.frame(cell = w$cell, arm = w$arm, x = w$c1, txt = sprintf("%.1f", w$c1), pos = "above"),
             data.frame(cell = w$cell[!w$same], arm = w$arm[!w$same], x = w$c01[!w$same],
                        txt = sprintf("%.1f", w$c01[!w$same]), pos = "below"))
lab$nudge <- ifelse(lab$pos == "above", .27, -.27)
print(w[, c("cell", "arm", "c1", "c01")], row.names = FALSE)
COL <- c("#1b64be", "#84b9f3")   # one hue, two shades (dataviz reference ramp, steps 550 and 250; ordinal check passed)
names(COL) <- unname(UNITS)
SHP <- c(16, 1); SZ <- c(2.6, 4.2); STR <- c(.5, 1.3)
names(SHP) <- names(SZ) <- names(STR) <- unname(UNITS)
fig <- ggplot(d) +
  geom_vline(xintercept = 95, colour = "#0b0b0b", linetype = "dashed", linewidth = .3) +
  geom_segment(data = w, aes(x = c01, xend = c1, y = arm, yend = arm), colour = "#c9c8c1", linewidth = .9) +
  geom_point(aes(x = cov, y = arm, colour = unit, shape = unit, size = unit, stroke = unit)) +
  geom_label(data = lab, aes(x = x, y = as.numeric(arm) + nudge, label = txt), size = 2.7, colour = "#0b0b0b",
             fill = "#fcfcfb", label.size = 0, label.padding = unit(.06, "lines")) +   # masks the grid and the 95% line
  facet_wrap(~ cell, nrow = 1) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(.05, .04))) +
  scale_y_discrete(labels = LAB_ARMS) +
  scale_colour_manual(values = COL, name = NULL) + scale_shape_manual(values = SHP, name = NULL) +
  scale_size_manual(values = SZ, name = NULL) + scale_discrete_manual("stroke", values = STR, name = NULL) +
  labs(x = "Coverage of nominal 95% intervals, percent (dashed line: 95)", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", legend.text = element_text(size = 8),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = "#e1e0d9", linewidth = .3),
        plot.background = element_rect(fill = "#fcfcfb", colour = NA), text = element_text(colour = "#0b0b0b"),
        axis.text.y = element_text(colour = "#0b0b0b", size = 8.5, hjust = 0),
        strip.text = element_text(colour = "#52514e", face = "bold"), panel.spacing = unit(2, "lines"))
dir.create(dirname(PNG), showWarnings = FALSE, recursive = TRUE)
ggsave(PNG, fig, width = 7.5, height = 3.25, dpi = 200, bg = "#fcfcfb")
cat("wrote", PNG, "\n")
