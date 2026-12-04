# apply_units3.R -- Paper 3, version 1.6: the RHC application with length of stay in hours, days and weeks
# (2026-11-26 JST). The design was written down before any result (record: v16/V16_PLAN.md, section 7.3).
#
# The functions and the data preparation are evaluated from apply_realdata3.R itself (its MD5 is checked): every
# top-level expression before the definition of run_outcome(), except the writeLines() call that writes the pool
# listing, so that no output file of apply_realdata3.R is touched. Length of stay (LOS, hospital days from study
# entry to discharge; n = 5,734 with a recorded discharge date) is analysed in hours (x 24), days (x 1) and weeks
# (x 1/7) on the main fold split of the application (seed 20260902, the seed of LOS in apply_realdata3.R). Every
# estimate and standard error is divided by the factor, so that all results are in days.
# Arms (the application's implementation, with propensity trimming at 0.05 in the AIPW refits and in the IPW):
#   out_thr     OBS-thr + cross-fitted AIPW (control: invariant to the units of Y by construction)
#   out_bic     OBS-bic + cross-fitted AIPW (control)
#   oal_wamd    naive OAL selection (gamma = 2, Shortreed-Ertefaie grid, wAMD) + cross-fitted AIPW
#   oal_se      selection by the published rule of Shortreed and Ertefaie (2017, p. 7): gamma = 2(3 - a) for
#               lambda_n = n^a on the same grid, weights |b_j|^{-gamma}, the same wAMD criterion + cross-fitted AIPW
#   oal_ipw     naive OAL + Hajek IPW (the application's practitioner pipeline)
#   oal_se_ipw  the published rule + Hajek IPW
#   oal_wamd_std, oal_se_std, oal_ipw_std, oal_se_ipw_std  (2026-11-29, V16_PLAN.md section 10.4) the same four
#               selections with Y standardized ((Y - mean)/sd on the sample selected on: the training fold for the AIPW
#               arms, the whole sample for the IPW arms) before selection; the refits and the Hajek estimate use Y
# The rows in days reproduce the LOS rows of output/applications3_table.csv for out_thr, out_bic, oal_wamd and
# oal_ipw; the script compares them (output/units3_rhc_check.txt).
# Outputs: output/units3_rhc_table.csv (unrounded), output/units3_rhc.txt (formatted, with the covariates whose
#          selection differs from that in days), output/units3_rhc_check.txt.

APPLY <- "apply_realdata3.R"; APPLY_MD5 <- "f642b417c8e66cb6b39d82bf9d82bfa2"   # the script of the v1.6 application run
# (2026-11-29, second revision: apply_realdata3.R computes the widened interval with both critical values, writes the
#  paired differences and has the arm-specific arm, none of which this script uses; the functions and the data
#  preparation evaluated here are unchanged. This script adds the four arms with Y standardized before selection.)
if (!file.exists(APPLY)) stop("run this script from analysis/ (apply_realdata3.R not found)")
if (unname(tools::md5sum(APPLY)) != APPLY_MD5) stop("apply_realdata3.R is not the version of the v1.6 application run")
ex <- parse(APPLY, keep.source = TRUE)
is_assign_to <- function(e, nm) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(nm))
stop_at <- which(vapply(ex, is_assign_to, TRUE, nm = "run_outcome"))
if (length(stop_at) != 1) stop("apply_realdata3.R: run_outcome() not found once")
skipped <- 0L
for (i in seq_len(stop_at - 1)) {
  e <- ex[[i]]
  if (is.call(e) && identical(e[[1]], as.name("writeLines"))) { skipped <- skipped + 1L; next }   # pool listing
  eval(e, globalenv())
}
if (skipped != 1L) stop("apply_realdata3.R: expected exactly one writeLines() call before run_outcome()")
for (nm in c("K", "TRIM", "pilot", "sel_thr", "sel_bic", "oal_floor", "sel_oal_wamd", "hajek", "refit_fold",
             "Zs", "D", "LOS")) if (!exists(nm, envir = globalenv(), inherits = FALSE)) stop("not defined: ", nm)

UNITS <- c(hours = 24, days = 1, weeks = 1 / 7)
SEED_LOS <- 20260902
GRID_A <- c(.49, .25, -.25, -.5, -.75, -1, -5, -10)   # exponents a of lambda_n = n^a, in sel_oal_wamd()'s order

tied_of <- function(crit) abs(crit - min(crit)) <= 1e-12 * max(1, abs(min(crit)))
n_tie_of <- function(crit) sum(tied_of(crit))
tie_set_of <- function(crit) paste(GRID_A[tied_of(crit)], collapse = "/")   # the grid values tied with the minimum of wAMD
# sel_oal_wamd() of the application, returning also the index k of the lambda chosen by wAMD, the number of grid
# values that glmnet did not reach (n_unfit), the number of grid values tied with the minimum of wAMD (n_tie) and
# whether k was reached; the body is otherwise unchanged
sel_oal_wamd_k <- sel_oal_wamd
local({
  bd <- body(sel_oal_wamd_k); last <- bd[[length(bd)]]
  if (!identical(last[[1]], as.name("list")) || !identical(names(last)[-1], c("sel", "e")))
    stop("sel_oal_wamd() does not end with list(sel = ..., e = ...)")
  bd[[length(bd)]] <- as.call(c(as.list(last), k = as.name("k"),
                                n_unfit = quote(length(lg) - length(fit$lambda)),
                                n_tie = quote(n_tie_of(crit)), tie_set = quote(tie_set_of(crit)),
                                reached = quote(k <= length(fit$lambda))))
  body(sel_oal_wamd_k) <<- bd
})
sel_oal_se <- function(Z, A, b) {
  # The published rule of Shortreed and Ertefaie (2017, p. 7), as sel_oal_se() of units_check5.R, with the wAMD
  # criterion of the application's sel_oal_wamd() (standard deviations + 1e-12): for each lambda_n = n^a of the grid,
  # gamma = 2(3 - a); weights |b_j|^{-gamma} (|b_j| floored at sqrt(eps_n)); glmnet gets lambda = (lambda_n / n) *
  # mean(w) for the weights divided by their maximum, because it rescales penalty.factor to sum to ncol(Z). A grid
  # value that glmnet does not reach is evaluated at the smallest lambda fitted (2 lambda_n), as predict() does for
  # sel_oal_wamd(); a grid value with no fitted lambda is skipped.
  n <- nrow(Z); lab <- log(pmax(abs(b), sqrt(oal_floor(n)))); sdz <- apply(Z, 2, sd) + 1e-12
  crit <- rep(Inf, length(GRID_A)); es <- vector("list", length(GRID_A)); sels <- vector("list", length(GRID_A))
  nreach <- rep(FALSE, length(GRID_A))
  for (k in seq_along(GRID_A)) {
    g <- 2 * (3 - GRID_A[k]); lw <- -g * lab; m <- max(lw); w <- exp(lw - m)
    lam <- n^GRID_A[k] / n * exp(m) * mean(w)
    fit <- tryCatch(suppressWarnings(glmnet(Z, A, family = "binomial", standardize = FALSE,
                                            penalty.factor = w, lambda = c(2 * lam, lam))),
                    error = function(x) NULL)
    if (!is.null(fit)) nreach[k] <- length(fit$lambda) == 2
    if (is.null(fit) || length(fit$lambda) == 0) next
    r <- tryCatch(list(e = as.vector(predict(fit, Z, s = lam, type = "response")),
                       sel = which(as.vector(coef(fit, s = lam))[-1] != 0)), error = function(x) NULL)
    if (is.null(r) || any(!is.finite(r$e))) next
    e <- pmin(pmax(r$e, .01), .99); ipw <- A / e + (1 - A) / (1 - e)
    w1 <- ipw * A; w0 <- ipw * (1 - A)
    smd <- abs(colSums(Z * w1) / sum(w1) - colSums(Z * w0) / sum(w0)) / sdz
    crit[k] <- sum(abs(b) * smd); es[[k]] <- e; sels[[k]] <- r$sel
  }
  if (!any(is.finite(crit))) stop("sel_oal_se: no lambda of the grid could be fitted")
  k <- which.min(crit)
  list(sel = sels[[k]], e = es[[k]], k = k, n_unfit = sum(!nreach), n_tie = n_tie_of(crit), tie_set = tie_set_of(crit),
       reached = nreach[k])
}

# --------------------------------------------------------------- analysis
keep <- !is.na(LOS); Z <- Zs[keep, , drop = FALSE]; A <- D[keep]; Y <- LOS[keep]; n <- nrow(Z); p <- ncol(Z)
set.seed(SEED_LOS); folds <- sample(rep(1:K, length.out = n))   # the main split of run_pipelines() for LOS
AIPW_U <- c("out_thr", "out_bic", "oal_wamd", "oal_se", "oal_wamd_std", "oal_se_std")
IPW_U <- c("oal_ipw", "oal_se_ipw", "oal_ipw_std", "oal_se_ipw_std")
OAL_A <- c("oal_wamd", "oal_se", "oal_wamd_std", "oal_se_std")   # = AIPW_U[-(1:2)], in that order
stopifnot(identical(AIPW_U[-(1:2)], OAL_A))
std_y <- function(y) (y - mean(y)) / sd(y)   # Y standardized on the sample selected on (arms *_std)
t0 <- Sys.time(); rows <- list(); selfreq <- list(); deadu <- list(); ipwsel <- list(); errs <- character(0)
note_err <- function(u, a, msg) errs <<- c(errs, sprintf("%s, %s: %s", u, a, gsub("[\r\n]+", " ", msg)))
for (u in names(UNITS)) {
  f <- UNITS[[u]]; Yu <- f * Y
  psi <- matrix(NA_real_, n, length(AIPW_U), dimnames = list(NULL, AIPW_U))
  corr <- matrix(0, n, length(AIPW_U), dimnames = list(NULL, AIPW_U))
  ntrim <- setNames(numeric(length(AIPW_U)), AIPW_U)
  selmat <- matrix(0, p, length(AIPW_U), dimnames = list(colnames(Z), AIPW_U))
  fo <- array(NA_real_, c(K, 4, length(OAL_A)), dimnames = list(NULL, c("a", "n_unfit", "n_tie", "reached"), OAL_A))
  fts <- matrix(NA_character_, K, length(OAL_A), dimnames = list(NULL, OAL_A))
  dead <- setNames(rep(FALSE, length(AIPW_U)), AIPW_U)   # an arm whose selection or refit fails in a fold is NA
  for (k in 1:K) {
    tr <- folds != k; te <- !tr; ntr <- sum(tr)
    pl <- pilot(Z[tr, ], A[tr], Yu[tr], "gaussian")
    pls <- pilot(Z[tr, ], A[tr], std_y(Yu[tr]), "gaussian")   # the pilot on standardized Y (arms *_std)
    try_sel <- function(expr, a) tryCatch(expr, error = function(x) { note_err(u, a, conditionMessage(x)); NULL })
    w <- list(oal_wamd = try_sel(sel_oal_wamd_k(Z[tr, ], A[tr], pl$b), "oal_wamd"),
              oal_se = try_sel(sel_oal_se(Z[tr, ], A[tr], pl$b), "oal_se"),
              oal_wamd_std = try_sel(sel_oal_wamd_k(Z[tr, ], A[tr], pls$b), "oal_wamd_std"),
              oal_se_std = try_sel(sel_oal_se(Z[tr, ], A[tr], pls$b), "oal_se_std"))
    s_bic <- try_sel(sel_bic(Z[tr, ], Yu[tr], "gaussian", unpen = cbind(A[tr])), "out_bic")
    sets <- list(out_thr = sel_thr(pl$t, ntr), out_bic = s_bic, oal_wamd = w$oal_wamd$sel, oal_se = w$oal_se$sel,
                 oal_wamd_std = w$oal_wamd_std$sel, oal_se_std = w$oal_se_std$sel)
    dead <- dead | c(out_thr = FALSE, out_bic = is.null(s_bic), oal_wamd = is.null(w$oal_wamd), oal_se = is.null(w$oal_se),
                     oal_wamd_std = is.null(w$oal_wamd_std), oal_se_std = is.null(w$oal_se_std))[AIPW_U]
    for (a in names(w)) if (!is.null(w[[a]])) {
      fo[k, , a] <- c(GRID_A[w[[a]]$k], w[[a]]$n_unfit, w[[a]]$n_tie, as.numeric(w[[a]]$reached)); fts[k, a] <- w[[a]]$tie_set }
    cache <- list()
    for (a in AIPW_U[!dead]) {
      S <- sets[[a]]; key <- paste0("S", paste(S, collapse = ","))
      if (is.null(cache[[key]])) cache[[key]] <- tryCatch(refit_fold(Z, A, Yu, tr, te, S, "gaussian"),
                                                          error = function(x) { note_err(u, a, paste("refit:", conditionMessage(x))); NULL })
      r <- cache[[key]]
      if (is.null(r)) { dead[a] <- TRUE; next }
      psi[te, a] <- r$psi; corr[tr, a] <- corr[tr, a] + r$corr; ntrim[a] <- ntrim[a] + r$ntrim
      selmat[S, a] <- selmat[S, a] + 1 / K
    }
  }
  est <- colMeans(psi); se_emp <- apply(psi, 2, sd) / sqrt(n)
  se_stk <- sqrt(colMeans(sweep(psi + corr, 2, est)^2) / n)
  msz <- colSums(selmat); trf <- ntrim / n
  est[dead] <- se_emp[dead] <- se_stk[dead] <- msz[dead] <- trf[dead] <- NA
  fm <- function(j) { x <- setNames(c(NA, NA, colMeans(fo[, j, ])), AIPW_U); x[dead] <- NA; x }
  fs <- function(v) { x <- setNames(c(NA, NA, apply(v, 2, paste, collapse = "|")), AIPW_U); x[dead] <- NA; x }
  rows[[paste(u, "aipw")]] <- data.frame(unit = u, factor = f, arm = AIPW_U, estimate = est / f, se_emp = se_emp / f,
                                         se_stk = se_stk / f, mean_size = msz, trim_frac = trf, a_chosen = fm("a"),
                                         n_unfit = fm("n_unfit"), n_tie = fm("n_tie"), reached = fm("reached"),
                                         a_folds = fs(matrix(fo[, "a", ], K)), tie_set = fs(fts), row.names = NULL)
  selfreq[[u]] <- selmat; deadu[[u]] <- dead
  # full-sample practitioner pipelines (as the oal_ipw row of run_pipelines(): trimming at TRIM, Hajek IPW)
  b <- pilot(Z, A, Yu, "gaussian")$b; bs <- pilot(Z, A, std_y(Yu), "gaussian")$b
  for (a in IPW_U) {
    w <- tryCatch(switch(a, oal_ipw = sel_oal_wamd_k(Z, A, b), oal_se_ipw = sel_oal_se(Z, A, b),
                         oal_ipw_std = sel_oal_wamd_k(Z, A, bs), oal_se_ipw_std = sel_oal_se(Z, A, bs)),
                  error = function(x) { note_err(u, a, conditionMessage(x)); NULL })
    if (is.null(w)) {
      rows[[paste(u, a)]] <- data.frame(unit = u, factor = f, arm = a, estimate = NA, se_emp = NA, se_stk = NA, mean_size = NA,
                                        trim_frac = NA, a_chosen = NA, n_unfit = NA, n_tie = NA, reached = NA,
                                        a_folds = NA_character_, tie_set = NA_character_, row.names = NULL)
      ipwsel[[paste(u, a)]] <- NA_character_; next
    }
    e <- pmin(pmax(w$e, TRIM), 1 - TRIM); h <- hajek(A, Yu, e)
    rows[[paste(u, a)]] <- data.frame(unit = u, factor = f, arm = a, estimate = h[1] / f, se_emp = h[2] / f, se_stk = NA,
                                      mean_size = length(w$sel), trim_frac = mean(w$e < TRIM | w$e > 1 - TRIM),
                                      a_chosen = GRID_A[w$k], n_unfit = w$n_unfit, n_tie = w$n_tie,
                                      reached = as.numeric(w$reached), a_folds = NA_character_, tie_set = w$tie_set, row.names = NULL)
    ipwsel[[paste(u, a)]] <- colnames(Z)[w$sel]
  }
}
tab <- do.call(rbind, rows); rownames(tab) <- NULL
tab <- tab[order(match(tab$arm, c(AIPW_U, IPW_U)), match(tab$unit, names(UNITS))), ]
tab$lo_emp <- tab$estimate - 1.96 * tab$se_emp; tab$hi_emp <- tab$estimate + 1.96 * tab$se_emp
tab$lo_stk <- tab$estimate - 1.96 * tab$se_stk; tab$hi_stk <- tab$estimate + 1.96 * tab$se_stk
write.csv(tab, "output/units3_rhc_table.csv", row.names = FALSE)

# rows in days against the application's LOS rows (written with 15 significant digits: compare at that precision)
chk <- "apply_units3.R: rows in days against the LOS rows of output/applications3_table.csv (same split and code)."
af <- "output/applications3_table.csv"
if (file.exists(af)) {
  ap <- read.csv(af, stringsAsFactors = FALSE); ap <- ap[ap$outcome == "length of stay (days)", ]
  dd <- tab[tab$unit == "days" & tab$arm %in% c("out_thr", "out_bic", "oal_wamd", "oal_ipw"), ]
  m <- merge(dd, ap, by = "arm", suffixes = c("", "_app"))
  cols <- c("estimate", "se_emp", "se_stk", "mean_size", "trim_frac"); nb <- 0L
  for (cl in cols) {
    v <- as.numeric(as.character(m[[cl]])); w <- m[[paste0(cl, "_app")]]
    bad <- !((is.na(v) & is.na(w)) | (!is.na(v) & !is.na(w) & v == w)); nb <- nb + sum(bad)
    if (any(bad)) chk <- c(chk, paste("differs:", cl, paste(m$arm[bad], collapse = " ")))
  }
  chk <- c(chk, sprintf("arms compared: %s; values compared: %d; values that differ: %d",
                        paste(m$arm, collapse = " "), nrow(m) * length(cols), nb))
} else chk <- c(chk, "output/applications3_table.csv not found: not compared.")
writeLines(chk, "output/units3_rhc_check.txt")

options(width = 220)
sink("output/units3_rhc.txt")
cat("apply_units3.R --", format(Sys.time(), "%Y-%m-%d %H:%M"), " (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
    "min )\n")
cat("RHC, length of stay (n =", n, ", p =", p, "), in hours (x 24), days and weeks (x 1/7); all results in days.\n")
cat("AIPW arms: selection in each training fold, se_emp = empirical, se_stk = stacked sandwich; mean_size over the 5 folds.\n")
cat("IPW arms: full sample, Hajek IPW with the fixed-weight sandwich SE. a_chosen: exponent a of the lambda chosen by wAMD\n")
cat("(mean over folds for the AIPW arms). n_unfit: grid values that glmnet did not reach. n_tie: grid values whose wAMD ties with\n")
cat("the minimum (which.min() then takes the largest lambda; with ties a_chosen is not identified; a tie of a = -5 and -10 only comes from\n")
cat("rounding in glmnet's interpolation for n above about 700 and is read as a <= -5). tie_set: the tied grid values (AIPW arms: per fold, |).\n")
cat("a_folds: the chosen a per fold. reached: the chosen value was reached.\n")
cat("An arm whose selection or refit fails is NA in that unit (messages below).\n\n")
print(format(tab, digits = 4), row.names = FALSE)
cat("\n"); cat(chk, sep = "\n")
cat("\nerrors of single arms:", if (length(errs)) "" else "none", "\n"); if (length(errs)) cat(errs, sep = "\n")
for (a in IPW_U) for (u in setdiff(names(UNITS), "days")) {
  s1 <- ipwsel[[paste("days", a)]]; s2 <- ipwsel[[paste(u, a)]]
  if (anyNA(s1) || anyNA(s2)) { cat(sprintf("\n%s, %s vs days: not compared (the arm failed)\n", a, u)); next }
  cat(sprintf("\n%s, %s vs days: selected %d vs %d; only in %s: %s; only in days: %s\n", a, u, length(s2), length(s1), u,
              if (length(setdiff(s2, s1))) paste(setdiff(s2, s1), collapse = ", ") else "none",
              if (length(setdiff(s1, s2))) paste(setdiff(s1, s2), collapse = ", ") else "none"))
}
for (a in AIPW_U) for (u in setdiff(names(UNITS), "days")) {
  if (deadu[[u]][a] || deadu[["days"]][a]) { cat(sprintf("\n%s, %s vs days: not compared (the arm failed)\n", a, u)); next }
  dfq <- selfreq[[u]][, a] - selfreq[["days"]][, a]; ch <- dfq[abs(dfq) > 1e-9]
  cat(sprintf("\n%s, %s vs days: fold frequencies differ for %d covariates%s\n", a, u, length(ch),
              if (length(ch)) paste0(": ", paste(sprintf("%s (%+.1f)", names(ch), ch), collapse = ", ")) else ""))
}
sink()
cat(readLines("output/units3_rhc.txt"), sep = "\n")
