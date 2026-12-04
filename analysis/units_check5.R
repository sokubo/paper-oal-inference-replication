# units_check5.R -- Paper 3, version 1.6: dependence of the practitioner OAL pipelines on the units of Y
# (2026-11-26 JST). The design was written down before any result (record: v16/V16_PLAN.md, section 7.2; the reading
# rules for failed and degenerate arms, the robust summaries and the records of ties were added after the
# independent check P3-G and before any result, section 7.2a).
#
# Every replication of the 11 main cells of sim_battery5.R -- the same replications, seeds and folds as the
# battery -- is analysed with Y replaced by Y_c = c * Y for c in SCALES = 10^(-3:3) (c = 1 is the unit of the
# battery, whose error SD is 2). Every estimate and standard error is divided by c, so that all results are in the
# units of Y and the target is TAU = 1 for every c.
# Arms
#   full-sample practitioner pipelines, Hajek IPW with the fixed-weight sandwich standard error:
#     oal_ipw     naive OAL: gamma = 2 (weights {max(b_j^2, eps_n)}^-1 from the raw pilot slopes), the
#                 Shortreed-Ertefaie lambda grid, wAMD tuning                         (= battery arm oal_ipw)
#     goal_ipw    OAL-EN: elastic net (mixing .5) with the same weights and tuning    (= battery arm goal_ipw)
#     oal_se_ipw  the published rule of Shortreed and Ertefaie (2017, p. 7): the same grid lambda_n = n^a, with
#                 gamma chosen for each lambda_n so that lambda_n n^{gamma/2 - 1} = n^2, i.e. gamma = 2(3 - a);
#                 weights |b_j|^{-gamma} (|b_j| floored at sqrt(eps_n)); the same wAMD criterion
#     oal_ipw_std, oal_se_ipw_std  (2026-11-29) the same two selections with Y standardized before selection (the pilot
#                 slopes, hence the adaptive weights and the wAMD criterion, are computed from (Y - mean Y)/sd Y on the
#                 sample selected on); the Hajek estimate and its SE use Y_c. Invariant to c up to rounding.
#   cross-fitted AIPW arms (selection in each training fold; empirical and stacked standard errors):
#     oal_wamd    naive OAL selection                                                 (= battery arm oal_wamd)
#     oal_se      selection by the published rule
#     oal_wamd_std, oal_se_std  (2026-11-29) the same selections with Y standardized within the training fold before
#                 selection; the refits use Y_c
#     out_thr     OBS-thr (control: invariant to the units of Y by construction)      (= battery arm out_thr)
#     out_bic     OBS-bic, the BIC-lasso variant of Remark 1 (control)                (= battery arm out_bic)
# The selectors, the refits, the summaries and the data-generating mechanisms are evaluated from sim_battery5.R
# itself (its MD5 is checked), so the rows with c = 1 reproduce the battery's rows of the same arms; the script
# compares them with output/battery5_table.csv and output/battery5_selection.csv when those files are present.
#
# Usage:   Rscript units_check5.R [n_main] [n_big] [cores] [cells]
#   Full size on the author's machine: Rscript units_check5.R 500 300 <cores>
# Outputs: output/units5_table.csv         (long: cell, design, n, p, scale, arm, measure, value, mcse; the measures of
#                                           summarise_cell() of the battery)
#          output/units5_selection.csv     (per cell, scale and arm: the selection summaries of summarise_cell(); the
#                                           same summaries over the replications in which the arm ran (suffix _ok);
#                                           robust summaries; the change relative to c = 1; ties; reading flags)
#          output/units5_summary.txt       (formatted)
#          output/units5_battery_check.txt (rows with c = 1 against the battery)
#          output/units5_errors.txt        (first error messages of replications lost as a whole, if any)
#          output/units5_arm_errors.txt    (first error messages of single arms at single scales, if any)
#          per-replication results and checkpoints: output/units5_cells_<md5-8>/<id>_R<reps>.rds
# Columns of the per-replication results: a_chosen = exponent a of the lambda chosen by wAMD (for the AIPW arms
# the mean over the five folds; a_folds lists the folds); n_tie = number of grid values whose wAMD ties with the
# minimum (which.min() then takes the largest lambda; for the AIPW arms the mean over folds) and tie_set = those grid
# values (for the AIPW arms one set per fold, separated by |); tie_folds = 1 for a fold with a counted tie (a tie of
# a = -5 and -10 only is not counted; see eff_tie() below); n_unfit = grid values of lambda that glmnet did not reach (it stops the path or returns an empty fit
# when it does not converge or the fitted probabilities saturate); reached = the chosen grid value was reached
# (for the AIPW arms, the share of folds); large = the selected set has more than a third of the observations of
# the sample it is fitted on (n_tr/3 in the folds, n/3 for the full sample; for the AIPW arms the mean size over
# the folds); an arm whose selection or refit fails is NA at that scale and counts in n_fail.

suppressMessages({ library(glmnet); library(parallel) })
invisible(requireNamespace("ctmle", quietly = TRUE))   # the battery loads this namespace too (same environment)
BATTERY <- "sim_battery5.R"; BATTERY_MD5 <- "48f0b40784c188ac9d0d050e9ce5202d"   # the script of the v1.6 battery run
# (2026-11-29, second revision: the battery script computes the widened intervals with both critical values and has a
#  new arm and a new cell, neither of which this script uses; the definitions read from it are unchanged. This script
#  adds the four arms with Y standardized before selection, V16_PLAN.md section 10.4)
if (!file.exists(BATTERY)) stop("run this script from analysis/ (sim_battery5.R not found)")
if (unname(tools::md5sum(BATTERY)) != BATTERY_MD5) stop("sim_battery5.R is not the version of the v1.6 battery run")
KEEP <- c("TAU", "K", "TRIM", "pilot", "t_n", "sel_thr", "sel_bic", "oal_floor", "oal_scale", "sel_oal_wamd",
          "hajek", "safe_solve", "refit_fold", "aipw_from_sets", "ARMS_AIPW", "summarise_cell", "lin_dgp", "bn",
          "CELL_DEFS")
found <- character(0)
for (e in parse(BATTERY, keep.source = FALSE)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) && as.character(e[[2]]) %in% KEEP) {
    eval(e, globalenv()); found <- c(found, as.character(e[[2]]))
  }
}
if (!setequal(found, KEEP) || anyDuplicated(found))
  stop("definitions read from sim_battery5.R: ", paste(found, collapse = " "))

args   <- commandArgs(trailingOnly = TRUE)
N_MAIN <- if (length(args) >= 1) as.integer(args[1]) else 500
N_BIG  <- if (length(args) >= 2) as.integer(args[2]) else 300
CORES  <- if (length(args) >= 3) as.integer(args[3]) else max(1L, detectCores())
CELLS  <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else NULL
SCALES <- 10^(-3:3)
MAIN_IDS <- c("I", "II", "III", "M", "P1", "P2", "C", "Bd", "H", "IV6", "HE")
AIPW_U <- c("out_thr", "out_bic", "oal_wamd", "oal_se", "oal_wamd_std", "oal_se_std")
IPW_U  <- c("oal_ipw", "goal_ipw", "oal_se_ipw", "oal_ipw_std", "oal_se_ipw_std")
OAL_U  <- c("oal_wamd", "oal_se", "oal_wamd_std", "oal_se_std")   # the AIPW arms whose selection is tuned by wAMD
std_y  <- function(y) (y - mean(y)) / sd(y)   # Y standardized on the sample selected on (arms *_std)
# exponents a of the Shortreed-Ertefaie grid lambda_n = n^a, in the order in which sel_oal_wamd() sorts its grid
# (decreasing lambda), so that its index k and the index of sel_oal_se() refer to the same a
GRID_A <- c(.49, .25, -.25, -.5, -.75, -1, -5, -10)
FAIL_SHARE <- .05    # reading rule (section 7.2a): an arm x scale with n_fail > 5 percent of the replications "fails"
LARGE_SHARE <- .5    # reading rule: an arm x scale whose set is large in at least half of the replications is "degenerate"
tied_of <- function(crit) abs(crit - min(crit)) <= 1e-12 * max(1, abs(min(crit)))
n_tie_of <- function(crit) sum(tied_of(crit))
tie_set_of <- function(crit) paste(GRID_A[tied_of(crit)], collapse = "/")   # the grid values tied with the minimum
# Reading of ties (section 7.2a, after P3-G2): a tie between a = -5 and a = -10 only is not counted as a tie. For n above about
# 700 (here cell III and the application) the battery's sel_oal_wamd() evaluates a = -10 at the solution of a = -5 (rounding
# in glmnet's interpolation), so the two values always tie there; which.min() then reports a = -5, read as "a <= -5".
eff_tie <- function(n_tie, tie_set) !is.na(n_tie) & n_tie > 1 & !(tie_set %in% "-5/-10")

# --------------------------------------------------------------- selectors
# sel_oal_wamd() of the battery, returning also the index k of the lambda chosen by wAMD, n_unfit (grid values that
# glmnet did not reach: it stops the path at the first lambda at which it does not converge and returns the larger
# ones; predict() then uses the smallest fitted lambda for the unreached values), n_tie (grid values tied with the
# minimum of wAMD) and reached (k is a reached value). The body is otherwise unchanged: only the returned list gains
# these elements.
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
  # Shortreed and Ertefaie (2017, p. 7): for each lambda_n = n^a of their grid, gamma = 2(3 - a), so that
  # lambda_n n^{gamma/2 - 1} = n^2; adaptive weights w_j = |b_j|^{-gamma} from the raw pilot slopes b, |b_j| floored
  # at sqrt(eps_n) (the floor that oal_scale() puts on b_j^2); objective: minus the sum log-likelihood plus
  # lambda_n sum_j w_j |alpha_j|. glmnet minimises the mean, and rescales penalty.factor to sum to ncol(Z), so it is
  # given lambda = (lambda_n / n) * mean(w); the weights are passed divided by their maximum (computed on the log
  # scale) to avoid overflow. The wAMD criterion and the clipping of the fitted propensities are those of
  # sel_oal_wamd(). A grid value that glmnet does not reach (it stops before it) is evaluated at the smallest lambda
  # fitted (here 2 lambda_n), as predict() does for sel_oal_wamd(); a grid value at which glmnet returns no usable fit
  # (an error, or the empty fit it returns when even the first lambda fails) is skipped. n_unfit counts the grid
  # values not reached, n_tie the grid values tied with the minimum of wAMD, reached tells whether the chosen grid
  # value was reached. n = size of the sample selected on.
  n <- nrow(Z); lab <- log(pmax(abs(b), sqrt(oal_floor(n)))); sdz <- apply(Z, 2, sd)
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

# ------------------------------------------------------------ one replication
sel_stats <- function(S, d) c(size = length(S), exact = as.numeric(setequal(S, d$Sstar)),
                              superset = as.numeric(all(d$Sstar %in% S)),
                              iv_excluded = as.numeric(!any(d$iv %in% S)),
                              bdry_retained = mean(d$bdry %in% S),
                              noise_count = sum(!(S %in% c(d$Sstar, d$iv))))
STAT_NA <- setNames(rep(NA_real_, 6), c("size", "exact", "superset", "iv_excluded", "bdry_retained", "noise_count"))
log_arm_error <- function(cid, seed, cc, arm, msg) {
  f <- "output/units5_arm_errors.txt"   # the first error messages of single arms (the arm is NA at that scale)
  if (!file.exists(f) || length(readLines(f)) < 200)
    cat(sprintf("%s %d scale=%g %s: %s\n", cid, seed, cc, arm, gsub("[\r\n]+", " ", msg)), file = f, append = TRUE)
}
one_rep_units <- function(seed, dgp, cid) {
  # as one_rep() of the battery up to the folds: set.seed(seed); data; folds
  set.seed(seed)
  d <- dgp(); Z <- d$Z; A <- d$A; Y <- d$Y; n <- nrow(Z)
  folds <- sample(rep(1:K, length.out = n))
  rows <- vector("list", length(SCALES))
  for (i in seq_along(SCALES)) {
    cc <- SCALES[i]; Yc <- cc * Y
    setlist <- vector("list", K); st <- vector("list", K); ntr_k <- numeric(K)
    fo <- array(NA_real_, c(K, 4, length(OAL_U)), dimnames = list(NULL, c("a", "n_unfit", "n_tie", "reached"), OAL_U))
    fts <- matrix(NA_character_, K, length(OAL_U), dimnames = list(NULL, OAL_U))
    failed <- matrix(FALSE, K, length(AIPW_U), dimnames = list(NULL, AIPW_U))
    try_sel <- function(expr, arm) tryCatch(expr, error = function(x) {
      log_arm_error(cid, seed, cc, paste0(arm, ", fold ", k), conditionMessage(x)); NULL })
    for (k in 1:K) {
      tr <- folds != k; Ztr <- Z[tr, , drop = FALSE]; Atr <- A[tr]; Ytr <- Yc[tr]; ntr <- sum(tr); ntr_k[k] <- ntr
      pl <- pilot(Ztr, Atr, Ytr)
      pls <- pilot(Ztr, Atr, std_y(Ytr))   # the pilot on standardized Y (arms *_std)
      # a selection that fails (an error) makes its arm fail at this scale; the other arms are unaffected
      s_bic <- try_sel(sel_bic(Ztr, Ytr, "gaussian", unpen = cbind(Atr)), "out_bic")
      w <- list(oal_wamd = try_sel(sel_oal_wamd_k(Ztr, Atr, pl$b), "oal_wamd"),
                oal_se = try_sel(sel_oal_se(Ztr, Atr, pl$b), "oal_se"),
                oal_wamd_std = try_sel(sel_oal_wamd_k(Ztr, Atr, pls$b), "oal_wamd_std"),
                oal_se_std = try_sel(sel_oal_se(Ztr, Atr, pls$b), "oal_se_std"))
      failed[k, ] <- c(out_thr = FALSE, out_bic = is.null(s_bic), oal_wamd = is.null(w$oal_wamd), oal_se = is.null(w$oal_se),
                       oal_wamd_std = is.null(w$oal_wamd_std), oal_se_std = is.null(w$oal_se_std))[AIPW_U]
      setlist[[k]] <- list(out_thr = sel_thr(pl$t, ntr), out_bic = s_bic, oal_wamd = w$oal_wamd$sel, oal_se = w$oal_se$sel,
                           oal_wamd_std = w$oal_wamd_std$sel, oal_se_std = w$oal_se_std$sel)[AIPW_U]
      for (a in OAL_U) if (!is.null(w[[a]])) {
        fo[k, , a] <- c(GRID_A[w[[a]]$k], w[[a]]$n_unfit, w[[a]]$n_tie, as.numeric(w[[a]]$reached)); fts[k, a] <- w[[a]]$tie_set }
      st[[k]] <- t(sapply(AIPW_U, function(a) if (failed[k, a]) STAT_NA else sel_stats(setlist[[k]][[a]], d)))
    }
    ok <- AIPW_U[!apply(failed, 2, any)]
    # the refits: all arms that selected in every fold together (as in the battery); if that fails, arm by arm
    fit <- if (length(ok)) tryCatch(aipw_from_sets(Z, A, Yc, folds, lapply(setlist, function(s) s[ok])),
                                    error = function(x) NULL) else NULL
    est <- se_emp <- se_stk <- ntrim <- setNames(rep(NA_real_, length(AIPW_U)), AIPW_U)
    if (!is.null(fit)) {
      est[ok] <- fit$est[ok]; se_emp[ok] <- fit$se_emp[ok]; se_stk[ok] <- fit$se_stk[ok]; ntrim[ok] <- fit$ntrim[ok]
    } else for (a in ok) {
      f1 <- tryCatch(aipw_from_sets(Z, A, Yc, folds, lapply(setlist, function(s) s[a])),
                     error = function(x) { log_arm_error(cid, seed, cc, a, paste("refit:", conditionMessage(x))); NULL })
      if (is.null(f1)) { failed[, a] <- TRUE; next }
      est[a] <- f1$est[a]; se_emp[a] <- f1$se_emp[a]; se_stk[a] <- f1$se_stk[a]; ntrim[a] <- f1$ntrim[a]
    }
    ran <- !apply(failed, 2, any) & is.finite(est)
    sel <- Reduce("+", st) / K; sel[!ran, ] <- NA
    smax <- sapply(AIPW_U, function(a) if (ran[a]) mean(vapply(setlist, function(s) length(s[[a]]), 0)) else NA_real_)
    key <- vapply(AIPW_U, function(a) if (ran[a]) paste(vapply(setlist, function(s) paste(s[[a]], collapse = ","), ""),
                                                         collapse = "|") else NA_character_, "")
    fold_mean <- function(j) { x <- setNames(rep(NA_real_, length(AIPW_U)), AIPW_U)
      for (a in OAL_U) if (ran[a]) x[a] <- mean(fo[, j, a]); x }
    a_folds <- tie_folds <- tie_sets <- setNames(rep(NA_character_, length(AIPW_U)), AIPW_U)
    for (a in OAL_U) if (ran[a]) {
      a_folds[a] <- paste(fo[, "a", a], collapse = ",")
      tie_folds[a] <- paste(as.integer(eff_tie(fo[, "n_tie", a], fts[, a])), collapse = ",")   # 1 = a fold with a counted tie
      tie_sets[a] <- paste(fts[, a], collapse = "|") }
    r1 <- data.frame(scale = cc, arm = AIPW_U, est = est / cc, se_emp = se_emp / cc, se_stk = se_stk / cc,
                     trim_frac = ntrim, sel[AIPW_U, , drop = FALSE], a_chosen = fold_mean("a"), n_unfit = fold_mean("n_unfit"),
                     n_tie = fold_mean("n_tie"), reached = fold_mean("reached"),
                     large = as.numeric(smax > mean(ntr_k) / 3), a_folds = a_folds, tie_folds = tie_folds, tie_set = tie_sets,
                     key = key, row.names = NULL)
    # full-sample practitioner pipelines (each arm on its own, as in the battery: an error gives NA)
    plf <- pilot(Z, A, Yc); plfs <- pilot(Z, A, std_y(Yc))
    r2 <- do.call(rbind, lapply(IPW_U, function(a) {
      v <- tryCatch({
        w <- switch(a, oal_ipw = sel_oal_wamd_k(Z, A, plf$b), goal_ipw = sel_oal_wamd_k(Z, A, plf$b, alpha = .5),
                    oal_se_ipw = sel_oal_se(Z, A, plf$b), oal_ipw_std = sel_oal_wamd_k(Z, A, plfs$b),
                    oal_se_ipw_std = sel_oal_se(Z, A, plfs$b))
        h <- hajek(A, Yc, w$e)
        list(num = c(est = h[1] / cc, se_emp = h[2] / cc, se_stk = NA, trim_frac = NA, sel_stats(w$sel, d),
                     a_chosen = GRID_A[w$k], n_unfit = w$n_unfit, n_tie = w$n_tie, reached = as.numeric(w$reached),
                     large = as.numeric(length(w$sel) > n / 3)),
             key = paste(w$sel, collapse = ","), tie_set = w$tie_set)
      }, error = function(x) { log_arm_error(cid, seed, cc, a, conditionMessage(x)); NULL })
      if (is.null(v)) v <- list(num = c(est = NA, se_emp = NA, se_stk = NA, trim_frac = NA, STAT_NA,
                                        a_chosen = NA, n_unfit = NA, n_tie = NA, reached = NA, large = NA), key = NA_character_,
                                tie_set = NA_character_)
      data.frame(scale = cc, arm = a, as.list(v$num), a_folds = NA_character_, tie_folds = NA_character_, tie_set = v$tie_set,
                 key = v$key, row.names = NULL)
    }))
    rows[[i]] <- rbind(r1, r2)
  }
  out <- do.call(rbind, rows); out$seed <- seed
  out
}

# -------------------------------------------------------------- summaries
as_battery_rows <- function(x) {
  # per-replication rows in the layout that summarise_cell() of the battery expects
  data.frame(arm = x$arm, est = x$est, se_emp = x$se_emp, se_stk = x$se_stk, trim_frac = x$trim_frac,
             size = x$size, exact = x$exact, superset = x$superset, iv_excluded = x$iv_excluded,
             bdry_retained = x$bdry_retained, noise_count = x$noise_count, oal_extra = NA_real_,
             oal_extra_n = NA_real_, thr_bdry = NA_real_, row.names = NULL)
}
a_dist <- function(a) if (length(a)) paste(sprintf("%g:%.3f", GRID_A, vapply(GRID_A, function(g) mean(abs(a - g) < 1e-9), 0)),
                                           collapse = ";") else NA_character_
change_summary <- function(res, design, n, p) {
  # per scale and arm, over the replications that ran: selection summaries that skip the replications in which the
  # arm failed (suffix _ok), robust summaries, the within-replication comparison with c = 1, ties and the flags
  ok <- !vapply(res, is.null, TRUE); df <- do.call(rbind, res[ok]); out <- list()
  for (a in unique(df$arm)) for (cc in SCALES) {
    x1 <- df[df$arm == a & df$scale == 1, ]; xc <- df[df$arm == a & df$scale == cc, ]
    m <- match(x1$seed, xc$seed); xc <- xc[m, ]
    fin <- is.finite(xc$est); both <- is.finite(x1$est) & fin
    dif <- abs(xc$est - x1$est)[both]
    sd1 <- sd(x1$est[is.finite(x1$est)])
    cov1e <- abs(x1$est - TAU) <= 1.96 * x1$se_emp; cove <- abs(xc$est - TAU) <= 1.96 * xc$se_emp
    cov1s <- abs(x1$est - TAU) <= 1.96 * x1$se_stk; covs <- abs(xc$est - TAU) <= 1.96 * xc$se_stk
    # chosen grid values: IPW arms over the replications without a tie; AIPW arms over the folds without a tie
    if (a %in% IPW_U) { et <- eff_tie(xc$n_tie, xc$tie_set); ach <- xc$a_chosen[fin & !et]; p_tie <- if (any(fin)) mean(et[fin]) else NA }
    else if (a %in% OAL_U) {
      spl <- function(v) unlist(lapply(v, function(s) as.numeric(strsplit(s, ",", fixed = TRUE)[[1]])))
      af <- spl(xc$a_folds[fin]); tf <- spl(xc$tie_folds[fin])
      ach <- af[tf == 0]; p_tie <- if (length(tf)) mean(tf) else NA
    } else { ach <- numeric(0); p_tie <- NA }
    out[[paste(a, cc)]] <- data.frame(design = design, n = n, p = p, scale = cc, arm = a,
      n_ok = sum(fin), mean_size_ok = if (any(fin)) mean(xc$size[fin]) else NA,
      p_exact_ok = if (any(fin)) mean(xc$exact[fin]) else NA, p_superset_ok = if (any(fin)) mean(xc$superset[fin]) else NA,
      p_iv_excluded_ok = if (any(fin)) mean(xc$iv_excluded[fin]) else NA,
      p_bdry_retained_ok = if (any(fin)) mean(xc$bdry_retained[fin]) else NA,
      mean_noise_ok = if (any(fin)) mean(xc$noise_count[fin]) else NA,
      p_large = if (any(fin)) mean(xc$large[fin]) else NA,
      median_bias = if (any(fin)) median(xc$est[fin]) - TAU else NA,
      median_abs_error = if (any(fin)) median(abs(xc$est[fin] - TAU)) else NA,
      n_both = sum(both), p_set_differs = if (any(both)) mean((xc$key != x1$key)[both]) else NA,
      mean_abs_change = if (any(both)) mean(dif) else NA, median_abs_change = if (any(both)) median(dif) else NA,
      max_abs_change = if (any(both)) max(dif) else NA, change_over_sd1 = if (any(both)) mean(dif) / sd1 else NA,
      p_cover_flip_emp = if (any(both)) mean((cove != cov1e)[both]) else NA,
      p_cover_flip_stk = if (all(is.na(x1$se_stk)) || !any(both)) NA else mean((covs != cov1s)[both]),
      mean_a_chosen = if (length(ach)) mean(ach) else NA, p_tie = p_tie, a_chosen_dist = a_dist(ach),
      mean_n_unfit = if (all(is.na(xc$n_unfit[fin]))) NA else mean(xc$n_unfit[fin], na.rm = TRUE),
      p_reached = if (all(is.na(xc$reached[fin]))) NA else mean(xc$reached[fin], na.rm = TRUE),
      row.names = NULL)
  }
  do.call(rbind, out)
}

# ------------------------------------------------------------------- run
dir.create("output", showWarnings = FALSE)
self_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ck_tag <- if (!is.na(self_file) && file.exists(self_file)) substr(unname(tools::md5sum(self_file)), 1, 8) else "untagged"
CK_DIR <- file.path("output", paste0("units5_cells_", ck_tag)); dir.create(CK_DIR, showWarnings = FALSE)
cat(sprintf("checkpoints: %s\n", CK_DIR))
defs <- Filter(function(cd) cd$id %in% MAIN_IDS, CELL_DEFS)
defs <- defs[order(vapply(defs, function(cd) cd$id == "P2", TRUE))]   # P2 (the slowest cell) last
if (!is.null(CELLS)) defs <- Filter(function(cd) cd$id %in% CELLS, defs)
t0 <- Sys.time(); tabs <- list(); sels <- list(); chg <- list(); n_lost <- c()
for (cd in defs) {
  R <- switch(cd$R, main = N_MAIN, big = N_BIG)
  ck <- file.path(CK_DIR, sprintf("%s_R%d.rds", cd$id, R))
  if (file.exists(ck)) {
    res <- readRDS(ck); cat(sprintf("[%s] reused checkpoint %s\n", cd$design, ck))
  } else {
    t1 <- Sys.time(); dgp <- cd$dgp(); cid <- cd$id
    res <- mclapply(cd$seed * 1000L + seq_len(R), function(s) tryCatch(one_rep_units(s, dgp, cid), error = function(e) {
      f <- "output/units5_errors.txt"   # the first error messages, for diagnosis (a replication lost as a whole is NULL)
      if (!file.exists(f) || length(readLines(f)) < 20) cat(cid, s, conditionMessage(e), "\n", file = f, append = TRUE)
      NULL }), mc.cores = CORES)
    saveRDS(res, ck)
    cat(sprintf("[%s] n=%d p=%d R=%d  %.1f min  (replications lost as a whole: %d)\n", cd$design, cd$n, cd$p, R,
                as.numeric(difftime(Sys.time(), t1, units = "mins")), sum(vapply(res, is.null, TRUE))))
  }
  n_lost[cd$id] <- sum(vapply(res, is.null, TRUE))
  for (cc in SCALES) {
    rs <- lapply(res, function(x) if (is.null(x)) NULL else as_battery_rows(x[x$scale == cc, ]))
    s <- summarise_cell(rs, cd$design, cd$n, cd$p, R)
    s$table$scale <- cc; s$selection$scale <- cc; s$table$cell <- cd$id; s$selection$cell <- cd$id
    s$table$R <- R; tabs[[paste(cd$id, cc)]] <- s$table; sels[[paste(cd$id, cc)]] <- s$selection
  }
  ch <- change_summary(res, cd$design, cd$n, cd$p); ch$cell <- cd$id; ch$R <- R; chg[[cd$id]] <- ch
}
tab <- do.call(rbind, tabs)
sel <- merge(do.call(rbind, sels), do.call(rbind, chg), by = c("cell", "design", "n", "p", "scale", "arm"), all = TRUE)
# reading flags (section 7.2a): "fails" when n_fail > FAIL_SHARE * R; "degenerate" when p_large >= LARGE_SHARE
nf <- tab[tab$measure == "n_fail", c("cell", "scale", "arm", "value")]; names(nf)[4] <- "n_fail"
sel <- merge(sel, nf, by = c("cell", "scale", "arm"), all.x = TRUE)
sel$flag_fails <- sel$n_fail > FAIL_SHARE * sel$R
sel$flag_degenerate <- !is.na(sel$p_large) & sel$p_large >= LARGE_SHARE
sel <- sel[order(match(sel$cell, MAIN_IDS), match(sel$arm, c(IPW_U, AIPW_U)), sel$scale), ]
tab <- tab[, c("cell", "design", "n", "p", "scale", "arm", "measure", "value", "mcse")]
total_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
hdr <- c(sprintf("# units_check5.R  run on %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
         sprintf("# n_reps: main cells %d, P2 %d; cores %d; total %.1f min; scales c = %s", N_MAIN, N_BIG, CORES,
                 total_min, paste(format(SCALES, scientific = TRUE), collapse = ", ")),
         "# Y_c = c * Y; estimates and SEs divided by c (units of Y; target TAU = 1). c = 1 is the battery's unit.",
         "# IPW arms (oal_ipw, goal_ipw, oal_se_ipw, oal_ipw_std, oal_se_ipw_std): full sample, Hajek IPW, se_emp = fixed-weight sandwich SE.",
         "# AIPW arms (out_thr, out_bic, oal_wamd, oal_se, oal_wamd_std, oal_se_std): selection in each training fold; se_emp, se_stk as in battery5.",
         "# *_std: the selection of the arm without the suffix, with Y standardized ((Y - mean)/sd on the sample selected on) before selection.",
         "# oal_se*: Shortreed-Ertefaie (2017, p. 7) rule gamma = 2(3 - a) for lambda_n = n^a; oal_ipw/goal_ipw/oal_wamd: gamma = 2.",
         "# Change columns compare each replication with itself at c = 1 (p_set_differs: an AIPW arm differs if any fold differs).",
         sprintf("# Flags (units5_selection.csv only): flag_fails = n_fail > %g x R; flag_degenerate = p_large >= %g (set larger than n_tr/3 or n/3).", FAIL_SHARE, LARGE_SHARE),
         "# p_tie: share of replications (IPW arms) or of folds (AIPW arms) whose wAMD minimum is tied over several grid values (a tie of",
         "#   a = -5 and -10 only is not counted: for n above about 700 the battery's selector evaluates a = -10 at the a = -5 solution);",
         "#   mean_a_chosen and a_chosen_dist are over the untied ones (a = -5 then includes those -5/-10 ties, read as a <= -5).",
         "# Selection columns without _ok are those of the battery's summarise_cell() (NA if the arm failed in any replication); the _ok",
         "#   columns are over the replications in which the arm ran (n_ok). median_bias, median_abs_error: over finite estimates.")
writeLines(hdr, "output/units5_table.csv")
suppressWarnings(write.table(tab, "output/units5_table.csv", sep = ",", row.names = FALSE, append = TRUE))
writeLines(hdr, "output/units5_selection.csv")
suppressWarnings(write.table(sel, "output/units5_selection.csv", sep = ",", row.names = FALSE, append = TRUE))

# rows with c = 1 against the battery (the same arms, seeds and code: the difference should be exactly zero)
chk <- c("units_check5.R: rows with c = 1 against output/battery5_table.csv and output/battery5_selection.csv",
         "(same arms, seeds, folds and code; values compared at the 15 significant digits with which the battery wrote them).")
read_bat <- function(f) read.csv(text = grep("^#", readLines(f), value = TRUE, invert = TRUE), stringsAsFactors = FALSE)
show17 <- function(m, cols) { op <- options(width = 250); on.exit(options(op))
  capture.output(print(data.frame(lapply(m[, cols], function(x) if (is.numeric(x)) formatC(x, digits = 17, format = "g") else x)),
                       row.names = FALSE)) }
if (file.exists("output/battery5_table.csv")) {
  bt <- read_bat("output/battery5_table.csv")
  # replications of the battery (n_reps + n_fail of out_thr) and of this run, per cell
  rb <- reshape(bt[bt$arm == "out_thr" & bt$measure %in% c("n_reps", "n_fail"), c("cell", "measure", "value")],
                idvar = "cell", timevar = "measure", direction = "wide")
  rb$R_bat <- rb$value.n_reps + rb$value.n_fail
  cells <- unique(tab$cell); same <- character(0)
  for (cid in cells) {
    Rb <- rb$R_bat[rb$cell == cid]; Ru <- unique(sel$R[sel$cell == cid])
    if (!length(Rb)) { chk <- c(chk, paste0(cid, ": not in the battery's table")); next }
    if (Rb != Ru) { chk <- c(chk, sprintf("%s: not compared (this run has %d replications, the battery %d)", cid, Ru, Rb)); next }
    if (n_lost[[cid]] > 0) chk <- c(chk, sprintf("%s: %d replications lost as a whole in this run (compared anyway; expect differences)", cid, n_lost[[cid]]))
    same <- c(same, cid)
  }
  u1 <- tab[tab$scale == 1 & tab$cell %in% same & tab$arm %in% c("oal_ipw", "goal_ipw", "oal_wamd", "out_thr", "out_bic"), ]
  m <- merge(u1, bt[, c("cell", "arm", "measure", "value")], by = c("cell", "arm", "measure"), suffixes = c("", "_bat"))
  m <- m[!(is.na(m$value) & is.na(m$value_bat)), ]
  d <- abs(as.numeric(as.character(m$value)) - m$value_bat); bad <- is.na(d) | d > 0
  chk <- c(chk, if (nrow(m)) sprintf("table: compared values %d (cells %s); max |difference| = %s; values that differ: %d",
                        nrow(m), paste(unique(m$cell), collapse = " "), format(max(d, na.rm = TRUE), digits = 3), sum(bad))
                else "table: nothing compared")
  if (any(bad)) { m$difference <- m$value - m$value_bat; chk <- c(chk, show17(head(m[bad, ], 40), c("cell", "arm", "measure", "value", "value_bat", "difference"))) }
  if (file.exists("output/battery5_selection.csv")) {
    bs <- read_bat("output/battery5_selection.csv")
    sc <- list(out_thr = c("mean_size", "p_exact_oracle", "p_superset_oracle", "p_iv_excluded", "p_bdry_retained", "mean_noise"))
    sc$out_bic <- sc$oal_wamd <- sc$out_thr; sc$oal_ipw <- sc$goal_ipw <- "mean_size"
    rows <- list()
    for (a in names(sc)) for (v in sc[[a]]) {
      x <- sel[sel$scale == 1 & sel$cell %in% same & sel$arm == a, c("cell", v)]
      y <- bs[bs$arm == a & bs$cell %in% same, c("cell", v)]
      if (!nrow(x) || !nrow(y)) next
      z <- merge(x, y, by = "cell", suffixes = c("", "_bat")); names(z)[2:3] <- c("value", "value_bat")
      z$arm <- a; z$measure <- v; rows[[paste(a, v)]] <- z
    }
    ms <- if (length(rows)) do.call(rbind, rows) else
      data.frame(cell = character(0), value = numeric(0), value_bat = numeric(0), arm = character(0), measure = character(0))
    ms <- ms[!(is.na(ms$value) & is.na(ms$value_bat)), ]
    ds <- abs(as.numeric(as.character(ms$value)) - ms$value_bat); bs_bad <- is.na(ds) | ds > 0
    chk <- c(chk, if (nrow(ms)) sprintf("selection: compared values %d; max |difference| = %s; values that differ: %d", nrow(ms),
                                        format(max(ds, na.rm = TRUE), digits = 3), sum(bs_bad))
                  else "selection: nothing compared")
    if (any(bs_bad)) { ms$difference <- ms$value - ms$value_bat; chk <- c(chk, show17(head(ms[bs_bad, ], 40), c("cell", "arm", "measure", "value", "value_bat", "difference"))) }
  } else chk <- c(chk, "output/battery5_selection.csv not found: selection not compared.")
} else chk <- c(chk, "output/battery5_table.csv not found: not compared.")
writeLines(chk, "output/units5_battery_check.txt")

# formatted summary
wide <- reshape(tab[, c("cell", "scale", "arm", "measure", "value")], idvar = c("cell", "scale", "arm"),
                timevar = "measure", direction = "wide")
names(wide) <- sub("^value\\.", "", names(wide))
old_width <- options(width = 250)
sink("output/units5_summary.txt")
cat(paste(hdr, collapse = "\n"), "\n\n"); cat(paste(chk, collapse = "\n"), "\n\n")
for (cid in unique(tab$cell)) {
  cat("==== cell", cid, ":", unique(tab$design[tab$cell == cid]), "\n")
  for (a in c(IPW_U, AIPW_U)) {
    w <- wide[wide$cell == cid & wide$arm == a, c("scale", "bias", "emp_sd", "rmse", "mean_se_emp", "mean_se_stk",
                                                  "cov_emp", "cov_stk")]
    s <- sel[sel$cell == cid & sel$arm == a, c("scale", "n_fail", "median_bias", "median_abs_error", "mean_size_ok",
                                               "p_exact_ok", "p_iv_excluded_ok", "mean_noise_ok", "p_large", "mean_a_chosen",
                                               "p_tie", "p_set_differs", "change_over_sd1", "p_cover_flip_emp",
                                               "flag_fails", "flag_degenerate")]
    cat("-- arm", a, "\n"); print(format(merge(w, s, by = "scale"), digits = 3), row.names = FALSE)
  }
  cat("\n")
}
sink(); options(old_width)
cat(sprintf("units5 done: %.1f min total\n", total_min))
