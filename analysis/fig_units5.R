# fig_units5.R -- Paper 3, version 1.6: the figure of the units check (2026-11-27 JST).
# Dependence of the practitioner OAL pipelines on the units of Y, against OBS-thr. The design was fixed before
# drawing (record: v16/V16_PLAN.md, section 7.5): cells I (the baseline design), II (the cell of the demonstration in
# Section 2) and P1 (p = 100); top row: coverage of nominal 95 percent intervals (IPW arms: fixed-weight sandwich; AIPW
# arms: stacked sandwich, as in the main coverage table of Section 4); bottom row: share of replications whose
# selected set differs from the set at c = 1 (an AIPW arm differs if any fold differs); x axis: the factor c in
# Y_c = c * Y (c = 1 is the unit of the battery). Points flagged by the reading rules of section 7.2a (failures in
# more than 5 percent of the replications, or degenerate sets) are left out. All cells are in Web Appendix C.
# Usage (from analysis/): Rscript fig_units5.R [directory with units5_table.csv and units5_selection.csv] [png file]
suppressMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
OUT <- if (length(args) >= 1) args[1] else "output"
PNG <- if (length(args) >= 2) args[2] else file.path("output", "fig2_units.png")   # then copied to the figures folder of the paper
tab <- read.csv(file.path(OUT, "units5_table.csv"), comment.char = "#", stringsAsFactors = FALSE)
sel <- read.csv(file.path(OUT, "units5_selection.csv"), comment.char = "#", stringsAsFactors = FALSE)
SC <- 10^(-3:3)
CELLS <- c(I = "Cell I (n = 500, p = 20)", II = "Cell II (n = 200, p = 50)", P1 = "Cell P1 (n = 500, p = 100)")
ARMS <- c(out_thr = "OBS-thr (AIPW)",
          oal_ipw = "naive OAL-IPW (gamma = 2)", oal_wamd = "naive OAL selection, AIPW (gamma = 2)",
          oal_se_ipw = "OAL-IPW, published rule", oal_se = "OAL selection, AIPW, published rule")
# legend labels as plotmath (the Greek letter does not depend on the fonts of the machine)
LAB <- c(expression("OBS-thr (AIPW)"), expression("naive OAL-IPW (" * gamma * " = 2)"),
         expression("naive OAL selection, AIPW (" * gamma * " = 2)"), expression("OAL-IPW, published rule"),
         expression("OAL selection, AIPW, published rule"))
IPW <- c("oal_ipw", "oal_se_ipw")
one <- function(cl, a, cc, m) {
  v <- tab$value[tab$cell == cl & tab$arm == a & tab$scale == cc & tab$measure == m]
  if (length(v) != 1) stop("no unique value: ", cl, " ", a, " ", cc, " ", m); v
}
flagged <- function(cl, a, cc) {
  r <- sel[sel$cell == cl & sel$arm == a & sel$scale == cc, ]
  if (nrow(r) != 1) stop("no unique selection row: ", cl, " ", a, " ", cc)
  isTRUE(r$flag_fails) || isTRUE(r$flag_degenerate)
}
rows <- list()
for (cl in names(CELLS)) for (a in names(ARMS)) for (i in seq_along(SC)) {
  cc <- SC[i]; fl <- flagged(cl, a, cc)
  cov <- one(cl, a, cc, if (a %in% IPW) "cov_emp" else "cov_stk")
  chg <- sel$p_set_differs[sel$cell == cl & sel$arm == a & sel$scale == cc]
  rows[[length(rows) + 1]] <- data.frame(cell = CELLS[[cl]], arm = ARMS[[a]], lc = log10(cc), flagged = fl,
    panel = c("Coverage of 95% intervals", "Share: set differs from c = 1"),
    value = if (fl) c(NA, NA) else c(cov, if (cc == 1) NA else chg))   # the share is 0 at c = 1 by definition: not drawn
}
d <- do.call(rbind, rows)
d$cell <- factor(d$cell, levels = unname(CELLS)); d$arm <- factor(d$arm, levels = unname(ARMS))
d$panel <- factor(d$panel, levels = c("Coverage of 95% intervals", "Share: set differs from c = 1"))
# the lines of the lower row are broken at c = 1 (c < 1 and c > 1 drawn separately)
d$grp <- paste(d$arm, ifelse(d$panel == "Share: set differs from c = 1", ifelse(d$lc < 0, "lo", "hi"), "all"))
left_out <- unique(d[d$flagged, c("cell", "arm", "lc")])
cat("points left out (flags):", if (nrow(left_out)) paste(sprintf("%s / %s / c = 10^%d", left_out$cell, left_out$arm, left_out$lc), collapse = "; ") else "none", "\n")
COL <- c("#257de0", "#f47230", "#f47230", "#00b894", "#00b894")   # validated categorical slots 1-3 (dataviz reference palette)
LTY <- c("solid", "solid", "22", "solid", "22"); SHP <- c(16, 17, 2, 15, 0); LWD <- c(.95, .6, .6, .6, .6)
names(COL) <- names(LTY) <- names(SHP) <- names(LWD) <- unname(ARMS)
ref <- data.frame(panel = factor("Coverage of 95% intervals", levels = levels(d$panel)), y = .95)
fig <- ggplot(d, aes(x = lc, y = value, colour = arm, linetype = arm, shape = arm, linewidth = arm, group = grp)) +
  geom_vline(xintercept = 0, colour = "#c9c8c1", linewidth = .3) +
  geom_hline(data = ref, aes(yintercept = y), colour = "#0b0b0b", linetype = "dashed", linewidth = .3) +
  geom_line(na.rm = TRUE) + geom_point(size = 1.7, na.rm = TRUE) +
  facet_grid(panel ~ cell, switch = "y") +
  scale_x_continuous(breaks = -3:3, labels = c(expression(10^-3), expression(10^-2), expression(10^-1), "1", "10",
                                              expression(10^2), expression(10^3))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25), labels = c("0", ".25", ".50", ".75", "1")) +
  scale_colour_manual(values = COL, labels = LAB, name = NULL) + scale_linetype_manual(values = LTY, labels = LAB, name = NULL) +
  scale_shape_manual(values = SHP, labels = LAB, name = NULL) + scale_linewidth_manual(values = LWD, labels = LAB, name = NULL) +
  labs(x = expression("Factor " * italic(c) * " in " * italic(Y)[italic(c)] == italic(c) * italic(Y) * "   (" * italic(c) * " = 1: the unit of the battery)"), y = NULL) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", legend.key.width = unit(1.6, "lines"), legend.text = element_text(size = 8, hjust = 0),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e1e0d9", linewidth = .3),
        plot.background = element_rect(fill = "#fcfcfb", colour = NA), text = element_text(colour = "#0b0b0b"),
        strip.text = element_text(colour = "#52514e", face = "bold"), strip.placement = "outside",
        panel.spacing = unit(.9, "lines"))
dir.create(dirname(PNG), showWarnings = FALSE, recursive = TRUE)
ggsave(PNG, fig, width = 7.5, height = 5.2, dpi = 200, bg = "#fcfcfb")
cat("wrote", PNG, "\n")
