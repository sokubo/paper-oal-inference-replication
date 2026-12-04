# sim_battery5.R -- Paper 3, simulation battery for version 1.6 (2026-11-24).
#
# Changes from sim_battery4.R (scrutiny of 2026-11-24, record scrutiny1124/SCRUTINY_2026-11-24.md):
#  (1) The outcome arm thresholds the t-statistics of the full least-squares pilot (classical
#      standard errors) at t_n = sqrt(log n_tr), instead of the raw slopes at log(n_tr)/sqrt(n_tr).
#      The rule is invariant to the units of Y and of each Z_j; sqrt(log n) is the threshold at which
#      deleting Z_j alone from the full least-squares fit changes the Schwarz criterion (to first order).
#      The ridge pilot of the previous version (used when p > n_tr/3, i.e. in cell P2) is gone: every cell has
#      n_tr - p - 2 >= 108 (cell II: n_tr = 160, p = 50). In P2 this changes the raw pilot slopes behind the
#      practitioner pipelines (oal_wamd, oal_ipw, goal_ipw) as well.
#  (2) The fixed-tuning OAL arm uses the unit-free standardized pilot coefficients bt_j = t_j/sqrt(n_tr)
#      in its weights {max(bt_j^2, eps_n)}^{-1}, on covariates standardized within the training sample.
#      The practitioner pipelines (naive OAL with wAMD tuning, OAL-EN) keep the Shortreed-Ertefaie
#      weights built from the raw pilot slopes.
#  (3) The Gaussian "BIC" of sel_bic() was RSS + df log n (the BIC with the error variance set to 1);
#      it is now n log(RSS/n) + df log n. The binomial criterion (deviance + df log n) is unchanged.
#  (4) BCH double selection follows Belloni, Chernozhukov and Hansen (2014): the outcome step is the
#      lasso of Y on Z (reduced form, A not included), united with the lasso of A on Z.
#  (5) New least-squares arms (full sample, no cross-fitting), each with the classical standard error
#      (column se_emp) and the HC3 standard error (column se_stk): oracle set (oracle_ols), all
#      covariates (ols_full), post-double-selection least squares (ols_pds; the BCH estimator) and
#      least squares on the OBS-thr set (ols_obs).
#  (6) New cell HE (effect heterogeneity): Y(1) - Y(0) = 1 + Z1 (ATE 1) and a propensity intercept of 1, so that
#      least squares with an additive treatment term is biased while the per-arm refits of the AIPW arms are not.
#  (7) Boundary sequence: b_n = (log n)^kappa / sqrt(n), kappa in {1.5, 1.0, 0.5, 0.25},
#      n in {500, 2000, 8000, 32000}. With t_n = sqrt(log n) the rate of Definition 1,
#      sqrt(n) b_n / t_n -> infinity, holds for kappa > 1/2 and fails for kappa <= 1/2.
#      The realized coefficient-scale threshold of the boundary confounders, t_n * se_3 and t_n * se_4
#      averaged over folds, is recorded (thr_bdry) so that b_n can be reported in threshold units.
#      The boundary cells also run the least-squares arms oracle_ols, ols_full, ols_pds and ols_obs.
#  Data-generating mechanisms, seeds of the main cells, folds, refits, trimming and both variance
#  estimators are as in sim_battery4.R. Through (3), the initial outcome fit Q of the C-TMLE reference arm
#  changes as well (BIC-lasso selection of the outcome covariates).
#  Since 2026-11-25, OBS is the thresholded outcome arm alone (out_thr, out_bic; the fixed-tuning OAL arm adds
#  nothing to it, Remark A4 of the paper); the unions with that arm (oads_thr, oads_bic) are still computed to
#  document this, and ols_obs is least squares on the full-sample thresholded set.
#  Since 2026-11-24 (second revision), C-TMLE error messages go to output/ctmle5_errors.txt (the
#  previous version wrote output/ctmle_errors.txt), and the checkpoint folder carries the first 8 characters
#  of the MD5 of this script, so that a rerun after any change to the script starts afresh.
#  Since 2026-11-29 (second revision; V16_PLAN.md section 10.4):
#  (a) The widened intervals of Theorem 3 (columns cov_w1_stk, cov_w2_stk, width_w1_stk, width_w2_stk: bias
#      allowances of c_B = 1 and 2 stacked standard errors) keep the critical value 1.96 + c_B of the theorem, as in
#      the run of 2026-11-25. New columns cov_w1cv_stk, cov_w2cv_stk, width_w1cv_stk and width_w2cv_stk give the same
#      intervals with the bias-aware critical value cv(c_B) = sqrt(qchisq(.95, 1, ncp = c_B^2)), the .95 quantile of
#      |N(c_B, 1)| (2.646 and 3.645), which suffices when the bias is not random (a selected set that stabilizes).
#  (b) New arm out_thr_arm (Web Appendix C only): the thresholded outcome rule with arm-specific pilots. In each
#      training fold, Y is regressed on (1, Z) by least squares separately in the treated and in the controls (classical
#      standard errors), and Z_j is kept when |t_j| >= t_n = sqrt(log n_tr) in either arm. The same AIPW step. It runs
#      in every main cell except P2 (p = 200 exceeds the size of an arm), and needs at least one residual degree of
#      freedom in each arm of each fold (otherwise the arm is NA in that replication).
#  (c) New cell EM (effect modification with opposite slopes, Web Appendix C only): as cell I, but the outcome slope of
#      the strong confounder Z1 is -1.0 in the controls and +0.4 in the treated (Y(1) - Y(0) = 1 + 1.4 Z1, ATE 1) and the
#      propensity intercept is 1.5 (P(A = 1) about .71), so that the pooled least-squares slope of Z1 is close to zero
#      (about -0.004 in a sample of 400,000) although Z1 is a strong confounder in each arm; omitting Z1 biases the
#      AIPW estimate by about -0.36 (same large sample; with Z1 the bias is about 0.001).
#  The arm-specific selection and its AIPW fit use no random numbers and are computed separately from the other arms,
#  so that every other arm of every other cell reproduces the run of 2026-11-25 exactly.
#
# ADEMP summary (details in the paper's Web Appendix C).
#  Aims: coverage and width of the intervals of Theorem 2 (OBS-thr, stacked sandwich) inside the
#        separation class and in weak-signal settings; the BIC-lasso variant (OBS-bic); what the OAL arm
#        adds to the thresholded outcome-only rule; both variance estimators; least-squares baselines.
#  Data-generating mechanisms: Y = tau A + Z'beta + eps, A ~ Bern(expit(Z'alpha)),
#        tau = 1, alpha = (.8,.8,a3,a3,0,0,1,1,0,...), beta = (.6,.6,b3,b3,.6,.6,0,...):
#        Z1,Z2 strong confounders; Z3,Z4 "boundary" confounders (a3, b3 vary);
#        Z5,Z6 outcome-only predictors; Z7,Z8 instruments; the rest noise.
#        Designs: Gaussian independent (cells I, II, III, P1, P2, boundary sequence B*), Hermite-cubic
#        outcome misspecification (M), AR(1) correlated Gaussian (C, rho = .5), bounded Rademacher
#        covariates (Bd), heteroscedastic errors (H), instrument-heavy (IV6, six instruments).
#  Estimand: ATE tau = 1.
#  Methods: see ARMS below. Selection is done inside each training fold for the cross-fitted AIPW arms
#        and on the whole sample for the least-squares arms; t_n = sqrt(log n_tr) and the OAL
#        lambda_n = n_tr^{1/4} (sum-log-likelihood scale) use the size of the sample being selected on.
#  Performance: bias, empirical SD, RMSE, mean SE (emp, stk), SE/SD ratio, coverage of nominal
#        95 percent Wald intervals (emp, stk), mean width, fit failures, Monte Carlo SEs;
#        selection frequencies and the realized threshold of the boundary confounders.
#
# Usage:  Rscript sim_battery5.R [n_main] [n_big] [n_bdry] [cores] [cells]
#   Full size on the author's machine: Rscript sim_battery5.R 500 300 500 <cores>
# Outputs: output/battery5_table.csv (long: cell, design, n, p, arm, measure, value, mcse)
#          output/battery5_selection.csv, output/battery5_summary.txt; checkpoints output/battery5_cells_<md5-8>/

suppressMessages({ library(glmnet); library(parallel) })
TAU <- 1; K <- 5; TRIM <- 0.05
HAVE_CTMLE <- requireNamespace("ctmle", quietly = TRUE)

args   <- commandArgs(trailingOnly = TRUE)
N_MAIN <- if (length(args) >= 1) as.integer(args[1]) else 500
N_BIG  <- if (length(args) >= 2) as.integer(args[2]) else 300
N_BDRY <- if (length(args) >= 3) as.integer(args[3]) else 300
CORES  <- if (length(args) >= 4) as.integer(args[4]) else max(1L, detectCores())
CELLS  <- if (length(args) >= 5) strsplit(args[5], ",")[[1]] else NULL

# ---------------------------------------------------------------- selectors
pilot <- function(Z, A, Y) {
  # Full least-squares pilot of Y on (1, A, Z) with classical standard errors.
  # b: slopes of Z; se: their standard errors; t = b / se; bt = t / sqrt(n) (unit-free).
  n <- nrow(Z); W <- cbind(1, A, Z); k <- ncol(W)
  if (n - k < 10) stop("pilot: fewer than 10 residual degrees of freedom")
  XtXi <- solve(crossprod(W))
  cf <- as.vector(XtXi %*% crossprod(W, Y)); r <- as.vector(Y - W %*% cf)
  se <- sqrt(sum(r^2) / (n - k) * diag(XtXi))
  b <- cf[-(1:2)]; s <- se[-(1:2)]; t <- b / s
  list(b = b, se = s, t = t, bt = t / sqrt(n), type = "ols")
}
t_n <- function(n) sqrt(log(n))                       # threshold on the |t| scale
sel_thr <- function(t, n) which(abs(t) >= t_n(n))
pilot_arm <- function(Z, A, Y) {
  # Arm-specific least-squares pilots of Y on (1, Z) in the treated and in the controls, classical standard errors.
  # Returns the t-statistics of Z in each arm and the smallest residual degrees of freedom; stops when an arm has
  # no residual degree of freedom.
  tt <- lapply(c(0, 1), function(a) {
    i <- A == a; W <- cbind(1, Z[i, , drop = FALSE]); n <- nrow(W); k <- ncol(W)
    if (n - k < 1) stop("pilot_arm: an arm has no residual degree of freedom")
    XtXi <- solve(crossprod(W)); cf <- as.vector(XtXi %*% crossprod(W, Y[i])); r <- as.vector(Y[i] - W %*% cf)
    se <- sqrt(sum(r^2) / (n - k) * diag(XtXi))
    list(t = (cf / se)[-1], df = n - k)
  })
  list(t0 = tt[[1]]$t, t1 = tt[[2]]$t, df_min = min(tt[[1]]$df, tt[[2]]$df))
}
sel_thr_arm <- function(pa, n) which(abs(pa$t0) >= t_n(n) | abs(pa$t1) >= t_n(n))   # n = size of the training sample
sel_bic <- function(x, y, family, unpen = NULL) {
  if (is.null(unpen)) { X <- x; pf <- rep(1, ncol(x)); off <- 0 }
  else { X <- cbind(unpen, x); pf <- c(rep(0, ncol(unpen)), rep(1, ncol(x))); off <- ncol(unpen) }
  fit <- suppressWarnings(glmnet(X, y, family = family, nlambda = 40, penalty.factor = pf))
  n <- length(y); dev <- deviance(fit)
  # Gaussian: deviance(fit) is the residual sum of squares, so the BIC is n log(RSS/n) + df log n.
  # Binomial: deviance(fit) is -2 log-likelihood.
  bic <- if (family == "gaussian") n * log(dev / n) + fit$df * log(n) else dev + fit$df * log(n)
  cf <- as.vector(coef(fit, s = fit$lambda[which.min(bic)]))[-1]
  which(cf[(off + 1):length(cf)] != 0)
}
oal_floor <- function(n) min(1e-8, 1 / n)   # weight-denominator floor eps_n = min(1e-8, 1/n); equals 1e-8 for every n < 1e8 used here
oal_scale <- function(b, n) pmax(b^2, oal_floor(n))   # x_j * max(b_j^2, eps_n)  <=>  adaptive weight {max(b_j^2, eps_n)}^{-1}
sel_oal_fixed <- function(Z, A, bt) {
  # adaptive logistic lasso on covariates standardized within the sample, weights {max(bt_j^2, eps_n)}^{-1}
  # with bt_j = t_j / sqrt(n) the unit-free pilot coefficients; lambda_sum = n^{1/4}
  # (glmnet mean-log-likelihood scale: n^{1/4}/n = n^{-3/4}); n = size of the sample selected on
  n <- nrow(Z); Zc <- scale(Z)
  Zs <- sweep(Zc, 2, oal_scale(bt, n), "*"); lam <- n^(-0.75)
  fit <- suppressWarnings(glmnet(Zs, A, family = "binomial", standardize = FALSE,
                                 lambda = c(2 * lam, lam)))
  which(as.vector(coef(fit, s = lam))[-1] != 0)
}
sel_oal_wamd <- function(Z, A, b, alpha = 1) {
  # Shortreed-Ertefaie wAMD tuning over their lambda grid (practitioner default); weights from the raw
  # pilot slopes b, as in their paper (the covariates of every design are already on unit variance)
  n <- nrow(Z); p <- ncol(Z)
  Zs <- sweep(Z, 2, oal_scale(b, n), "*")
  lg <- sort(n^c(-10, -5, -1, -.75, -.5, -.25, .25, .49) / n, decreasing = TRUE)
  fit <- suppressWarnings(glmnet(Zs, A, family = "binomial", standardize = FALSE,
                                 lambda = lg, alpha = alpha))
  crit <- rep(Inf, length(lg)); es <- vector("list", length(lg))
  sdz <- apply(Z, 2, sd)
  for (k in seq_along(lg)) {
    e <- tryCatch(as.vector(predict(fit, Zs, s = lg[k], type = "response")),
                  error = function(x) NULL)
    if (is.null(e)) next
    e <- pmin(pmax(e, .01), .99); es[[k]] <- e; ipw <- A / e + (1 - A) / (1 - e)
    w1 <- ipw * A; w0 <- ipw * (1 - A)
    smd <- abs(colSums(Z * w1) / sum(w1) - colSums(Z * w0) / sum(w0)) / sdz
    crit[k] <- sum(abs(b) * smd)
  }
  k <- which.min(crit)
  list(sel = which(as.vector(coef(fit, s = lg[k]))[-1] != 0), e = es[[k]])
}
hajek <- function(A, Y, e) {
  ipw <- A / e + (1 - A) / (1 - e); X <- cbind(1, A)
  br <- solve(crossprod(X * sqrt(ipw))); bh <- br %*% crossprod(X * ipw, Y)
  r <- Y - X %*% bh; V <- br %*% crossprod(X * (ipw * as.vector(r))) %*% br
  c(bh[2], sqrt(V[2, 2]))
}

ols_hc <- function(Y, A, Zs) {
  # Least squares of Y on (1, A, Zs): coefficient of A, classical SE and HC3 SE.
  X <- cbind(1, A, Zs); n <- nrow(X); k <- ncol(X)
  XtXi <- solve(crossprod(X)); b <- as.vector(XtXi %*% crossprod(X, Y)); e <- as.vector(Y - X %*% b)
  h <- rowSums((X %*% XtXi) * X)
  V3 <- XtXi %*% crossprod(X * (e / (1 - h))) %*% XtXi
  c(b[2], sqrt(sum(e^2) / (n - k) * XtXi[2, 2]), sqrt(V3[2, 2]))
}

# ---------------------------------------------- cross-fitted AIPW, both SEs
safe_solve <- function(M, v) {
  out <- tryCatch(solve(M, v), error = function(e) NULL)
  if (is.null(out)) out <- MASS::ginv(M) %*% v
  out
}
refit_fold <- function(Z, A, Y, tr, te, S, trim = TRIM) {
  # Refit on training rows tr with set S, evaluate on test rows te.
  # Returns psi (test), and the stacked-sandwich correction for training rows.
  xtr <- cbind(1, Z[tr, S, drop = FALSE]); xte <- cbind(1, Z[te, S, drop = FALSE])
  Atr <- A[tr]; Ytr <- Y[tr]; Ate <- A[te]; Yte <- Y[te]
  d <- ncol(xtr); ntr <- nrow(xtr); nte <- nrow(xte)
  ps <- suppressWarnings(glm.fit(xtr, Atr, family = binomial()))
  g <- ps$coefficients; g[is.na(g)] <- 0
  b1 <- qr.coef(qr(xtr[Atr == 1, , drop = FALSE]), Ytr[Atr == 1]); b1[is.na(b1)] <- 0
  b0 <- qr.coef(qr(xtr[Atr == 0, , drop = FALSE]), Ytr[Atr == 0]); b0[is.na(b0)] <- 0
  # test-fold pseudo-observations
  eraw <- as.vector(plogis(xte %*% g)); trimmed <- eraw < trim | eraw > 1 - trim
  e <- pmin(pmax(eraw, trim), 1 - trim)
  m1 <- as.vector(xte %*% b1); m0 <- as.vector(xte %*% b0)
  psi <- m1 - m0 + Ate * (Yte - m1) / e - (1 - Ate) * (Yte - m0) / (1 - e)
  # D_k = test-fold mean of d psi / d theta, theta = (gamma, b1, b0)
  dg <- -(Ate * (Yte - m1) * (1 - e) / e + (1 - Ate) * (Yte - m0) * e / (1 - e))
  dg[trimmed] <- 0
  Dg <- colMeans(xte * dg)
  D1 <- colMeans(xte * (1 - Ate / e))
  D0 <- colMeans(-xte * (1 - (1 - Ate) / (1 - e)))
  # J_k = training mean of -dU/dtheta' (block diagonal), U_i training scores
  etr <- as.vector(plogis(xtr %*% g))
  Jg <- crossprod(xtr * sqrt(etr * (1 - etr))) / ntr
  J1 <- crossprod(xtr[Atr == 1, , drop = FALSE]) / ntr
  J0 <- crossprod(xtr[Atr == 0, , drop = FALSE]) / ntr
  vg <- safe_solve(Jg, Dg); v1 <- safe_solve(J1, D1); v0 <- safe_solve(J0, D0)
  Ug <- xtr * (Atr - etr)
  U1 <- xtr * (Atr * (Ytr - as.vector(xtr %*% b1)))
  U0 <- xtr * ((1 - Atr) * (Ytr - as.vector(xtr %*% b0)))
  corr <- as.vector(Ug %*% vg + U1 %*% v1 + U0 %*% v0) * (nte / ntr)
  list(psi = psi, corr = corr, ntrim = sum(trimmed))
}
aipw_from_sets <- function(Z, A, Y, folds, setlist) {
  # setlist[[k]] : named list of index sets (one per arm) for fold k
  n <- nrow(Z); arms <- names(setlist[[1]])
  psi <- matrix(NA_real_, n, length(arms), dimnames = list(NULL, arms))
  corr <- matrix(0, n, length(arms), dimnames = list(NULL, arms))
  ntrim <- setNames(numeric(length(arms)), arms)
  for (k in 1:K) {
    tr <- folds != k; te <- !tr; cache <- list()
    for (a in arms) {
      S <- setlist[[k]][[a]]; key <- paste0("S", paste(S, collapse = ","))
      if (is.null(cache[[key]])) cache[[key]] <- refit_fold(Z, A, Y, tr, te, S)
      r <- cache[[key]]
      psi[te, a] <- r$psi; corr[tr, a] <- corr[tr, a] + r$corr; ntrim[a] <- ntrim[a] + r$ntrim
    }
  }
  est <- colMeans(psi)
  se_emp <- apply(psi, 2, sd) / sqrt(n)
  phi <- psi + corr
  se_stk <- sqrt(colMeans(sweep(phi, 2, est)^2) / n)
  list(est = est, se_emp = se_emp, se_stk = se_stk, ntrim = ntrim / n)
}

# ------------------------------------------------------------------- C-TMLE
ctmle_arm <- function(Z, A, Y) {
  # Reference implementation (CRAN package ctmle), C-TMLE1 as in the package vignette: the
  # lambda sequence for the propensity lasso starts at the cv.glmnet minimiser and continues
  # towards less penalisation. Q is an initial estimator of our own choosing -- an unpenalized
  # least-squares refit on the BIC-lasso-selected covariates, additive in A (so Q1 - Q0 is
  # constant), fitted on the whole sample; it is NOT the arm-specific, separately fitted
  # treated/control refit that refit_fold uses for the cross-fitted AIPW arms. Y and Q are
  # rescaled to [0, 1] for the logistic fluctuation and the estimate is rescaled back.
  # Skipped where the package is unavailable
  # (RUN_V16_ON_MAC.md); the first error messages are written to output/ctmle5_errors.txt.
  if (!HAVE_CTMLE) return(c(NA_real_, NA_real_))
  tryCatch({
    W <- as.data.frame(Z); names(W) <- paste0("W", seq_len(ncol(Z)))
    SQ <- sel_bic(Z, Y, "gaussian", unpen = cbind(A))
    X1 <- cbind(1, A, Z[, SQ, drop = FALSE])
    qc <- qr.coef(qr(X1), Y); qc[is.na(qc)] <- 0
    Q <- cbind(as.vector(cbind(1, 0, Z[, SQ, drop = FALSE]) %*% qc),
               as.vector(cbind(1, 1, Z[, SQ, drop = FALSE]) %*% qc))
    lo <- min(Y, Q); hi <- max(Y, Q); rg <- hi - lo
    Ys <- (Y - lo) / rg; Qs <- (Q - lo) / rg
    cvg <- glmnet::cv.glmnet(x = Z, y = A, family = "binomial", nlambda = 20)
    lambdas <- cvg$lambda[which(cvg$lambda == cvg$lambda.min):length(cvg$lambda)]
    fit <- ctmle::ctmleGlmnet(Y = Ys, A = A, W = W, Q = Qs, lambdas = lambdas, ctmletype = 1,
                              family = "gaussian", gbound = TRIM, V = 5)
    c(fit$est * rg, sqrt(fit$var.psi) * rg)
  }, error = function(e) {
    f <- "output/ctmle5_errors.txt"
    if (!file.exists(f) || length(readLines(f)) < 20) cat(conditionMessage(e), "\n", file = f, append = TRUE)
    c(NA_real_, NA_real_)
  })
}

# --------------------------------------------------------------------- arms
ARMS_AIPW <- c("oracle", "full", "out_thr", "out_bic", "oal_fix", "oal_wamd",
               "oads_thr", "oads_bic", "trt_bic", "bch")
ARMS_OTHER <- c("oracle_ols", "ols_full", "ols_pds", "ols_obs", "oal_ipw", "goal_ipw", "ry2", "ctmle")
ARM_LABELS <- c(
  oracle = "oracle set + AIPW", full = "full set + AIPW",
  out_thr = "OBS-thr: thresholded outcome arm + AIPW", out_bic = "OBS-bic: outcome-only BIC-lasso + AIPW",
  oal_fix = "OAL arm alone (fixed lambda) + AIPW", oal_wamd = "naive OAL selection (wAMD) + AIPW",
  oads_thr = "thresholded arm + fixed-tuning OAL arm (union; Remark A4) + AIPW", oads_bic = "BIC-lasso arm + fixed-tuning OAL arm (union) + AIPW",
  trt_bic = "treatment-only BIC-lasso + AIPW", bch = "BCH double selection (reduced form + treatment) + AIPW",
  oracle_ols = "least squares on the oracle set (classical / HC3 SE)", ols_full = "least squares on all covariates (classical / HC3 SE)",
  ols_pds = "post-double-selection least squares, BCH (classical / HC3 SE)", ols_obs = "least squares on the OBS-thr set (classical / HC3 SE)",
  oal_ipw = "naive OAL + Hajek IPW (practitioner pipeline)",
  goal_ipw = "OAL-EN (elastic net) + Hajek IPW", ry2 = "RY-OBS v2 (exploratory randomisation variant)",
  ctmle = "C-TMLE (ctmle package)",
  out_thr_arm = "thresholded outcome arm with arm-specific pilots + AIPW (Web Appendix C)")

ry2_arm <- function(Z, A, Y, folds) {
  # Web Appendix D: selection on U = Y + W, estimation on V = Y - W, W ~ N(0, sigma_hat^2),
  # sigma_hat^2 = df-corrected residual variance of the full OLS of Y on (1, A, Z);
  # the OBS-bic union is selected once on (Z, A, U) and held fixed; the AIPW refits
  # use V and the same K folds (both variance estimators computed on V).
  n <- nrow(Z); p <- ncol(Z)
  ff <- if (p < n - 2) lm.fit(cbind(1, A, Z), Y) else lm.fit(cbind(1, A, Z[, seq_len(floor(n / 2)), drop = FALSE]), Y)
  sig <- sqrt(sum(ff$residuals^2) / max(ff$df.residual, 1))
  W <- rnorm(n, sd = sig); U <- Y + W; V <- Y - W
  pl <- pilot(Z, A, U)
  S <- sort(union(sel_bic(Z, U, "gaussian", unpen = cbind(A)), sel_oal_fixed(Z, A, pl$bt)))
  f <- aipw_from_sets(Z, A, V, folds, lapply(1:K, function(k) list(ry2 = S)))
  c(f$est, f$se_emp, f$se_stk, length(S))
}

one_rep <- function(seed, dgp, arms_aipw, arms_other, arm_pilot = FALSE) {
  set.seed(seed)
  d <- dgp(); Z <- d$Z; A <- d$A; Y <- d$Y; n <- nrow(Z); p <- ncol(Z)
  folds <- sample(rep(1:K, length.out = n))
  setlist <- vector("list", K); selstat <- vector("list", K); thr_k <- numeric(K)
  setlist_arm <- vector("list", K); selstat_arm <- vector("list", K); arm_ok <- arm_pilot
  for (k in 1:K) {
    tr <- folds != k; Ztr <- Z[tr, , drop = FALSE]; Atr <- A[tr]; Ytr <- Y[tr]; ntr <- sum(tr)
    pl <- pilot(Ztr, Atr, Ytr)
    thr_k[k] <- mean(t_n(ntr) * pl$se[d$bdry])      # realized coefficient-scale threshold of Z3, Z4
    s_thr <- sel_thr(pl$t, ntr)
    s_bic <- sel_bic(Ztr, Ytr, "gaussian", unpen = cbind(Atr))
    s_oal <- sel_oal_fixed(Ztr, Atr, pl$bt)
    s_trt <- if (any(c("trt_bic", "bch") %in% arms_aipw)) sel_bic(Ztr, Atr, "binomial") else integer(0)
    s_rf  <- if ("bch" %in% arms_aipw) sel_bic(Ztr, Ytr, "gaussian") else integer(0)   # BCH step 1: Y on Z
    s_wamd <- if ("oal_wamd" %in% arms_aipw) sel_oal_wamd(Ztr, Atr, pl$b)$sel else integer(0)
    all_sets <- list(oracle = d$Sstar, full = seq_len(p), out_thr = s_thr, out_bic = s_bic,
                     oal_fix = s_oal, oal_wamd = s_wamd, oads_thr = sort(union(s_thr, s_oal)),
                     oads_bic = sort(union(s_bic, s_oal)), trt_bic = s_trt,
                     bch = sort(union(s_rf, s_trt)))
    setlist[[k]] <- all_sets[arms_aipw]
    selstat[[k]] <- t(sapply(arms_aipw, function(a) {
      S <- all_sets[[a]]
      c(size = length(S), exact = as.numeric(setequal(S, d$Sstar)),
        superset = as.numeric(all(d$Sstar %in% S)),
        iv_excluded = as.numeric(!any(d$iv %in% S)),
        bdry_retained = mean(d$bdry %in% S),
        noise_count = sum(!(S %in% c(d$Sstar, d$iv))),
        oal_extra = switch(a, oads_thr = as.numeric(length(setdiff(s_oal, s_thr)) > 0),
                           oads_bic = as.numeric(length(setdiff(s_oal, s_bic)) > 0), NA_real_),
        oal_extra_n = switch(a, oads_thr = length(setdiff(s_oal, s_thr)),
                             oads_bic = length(setdiff(s_oal, s_bic)), NA_real_))
    }))
    if (arm_pilot) {   # the thresholded rule with arm-specific pilots (out_thr_arm); deterministic, no random numbers
      pa <- tryCatch(pilot_arm(Ztr, Atr, Ytr), error = function(e) NULL)
      if (is.null(pa)) arm_ok <- FALSE else {
        S <- sel_thr_arm(pa, ntr); setlist_arm[[k]] <- list(out_thr_arm = S)
        selstat_arm[[k]] <- c(size = length(S), exact = as.numeric(setequal(S, d$Sstar)),
                              superset = as.numeric(all(d$Sstar %in% S)), iv_excluded = as.numeric(!any(d$iv %in% S)),
                              bdry_retained = mean(d$bdry %in% S), noise_count = sum(!(S %in% c(d$Sstar, d$iv))),
                              oal_extra = NA_real_, oal_extra_n = NA_real_)
      }
    }
  }
  fit <- aipw_from_sets(Z, A, Y, folds, setlist)
  sel <- Reduce("+", selstat) / K
  out <- data.frame(arm = arms_aipw, est = fit$est, se_emp = fit$se_emp, se_stk = fit$se_stk,
                    trim_frac = fit$ntrim, sel, thr_bdry = mean(thr_k), row.names = NULL)
  if (arm_pilot) {     # computed apart from the other arms, so that their results do not depend on it
    fa <- if (arm_ok) tryCatch(aipw_from_sets(Z, A, Y, folds, setlist_arm), error = function(e) NULL) else NULL
    sa <- if (arm_ok) Reduce("+", selstat_arm) / K else setNames(rep(NA_real_, ncol(sel)), colnames(sel))
    if (!identical(names(sa), colnames(sel))) stop("out_thr_arm: selection statistics out of order")
    out <- rbind(out, data.frame(arm = "out_thr_arm", est = if (is.null(fa)) NA_real_ else unname(fa$est),
                                 se_emp = if (is.null(fa)) NA_real_ else unname(fa$se_emp),
                                 se_stk = if (is.null(fa)) NA_real_ else unname(fa$se_stk),
                                 trim_frac = if (is.null(fa)) NA_real_ else unname(fa$ntrim),
                                 as.data.frame(as.list(sa)), thr_bdry = mean(thr_k), row.names = NULL))
  }
  # full-sample (non-cross-fitted) arms
  oth <- lapply(arms_other, function(a) {
    v <- tryCatch(switch(a,
      oracle_ols = c(ols_hc(Y, A, d$ols_design(d, d$Sstar)), length(d$Sstar)),
      ols_full = c(ols_hc(Y, A, Z), p),
      ols_pds = { S <- sort(union(sel_bic(Z, Y, "gaussian"), sel_bic(Z, A, "binomial")))
        c(ols_hc(Y, A, Z[, S, drop = FALSE]), length(S)) },
      ols_obs = { pl <- pilot(Z, A, Y); S <- sort(sel_thr(pl$t, n))
        c(ols_hc(Y, A, Z[, S, drop = FALSE]), length(S)) },
      oal_ipw = { pl <- pilot(Z, A, Y); w <- sel_oal_wamd(Z, A, pl$b); c(hajek(A, Y, w$e), NA, length(w$sel)) },
      goal_ipw = { pl <- pilot(Z, A, Y); w <- sel_oal_wamd(Z, A, pl$b, alpha = .5); c(hajek(A, Y, w$e), NA, length(w$sel)) },
      ry2 = { r <- ry2_arm(Z, A, Y, folds); c(r[1], r[2], r[3], r[4]) },
      ctmle = c(ctmle_arm(Z, A, Y), NA, NA)), error = function(e) c(NA, NA, NA, NA))
    # v = (est, se_emp, se_stk, size); least-squares arms: se_emp = classical, se_stk = HC3
    data.frame(arm = a, est = v[1], se_emp = v[2], se_stk = v[3],
               trim_frac = NA_real_,
               size = v[4], exact = NA, superset = NA, iv_excluded = NA, bdry_retained = NA,
               noise_count = NA, oal_extra = NA, oal_extra_n = NA, thr_bdry = NA_real_)
  })
  rbind(out, do.call(rbind, oth))
}

summarise_cell <- function(res, design, n, p, R) {
  # res: list of per-rep data.frames (NULL for failed reps)
  ok <- !vapply(res, is.null, TRUE)
  df <- do.call(rbind, res[ok]); arms <- unique(df$arm)
  rows <- list(); sel <- list()
  for (a in arms) {
    x <- df[df$arm == a, ]
    est <- x$est; fin <- is.finite(est) & is.finite(x$se_emp)
    nf <- sum(!fin) + sum(!ok); est <- est[fin]; se1 <- x$se_emp[fin]; se2 <- x$se_stk[fin]
    m <- length(est)
    if (m < 2) {
      ms <- c("bias", "emp_sd", "rmse", "mean_se_emp", "mean_se_stk", "se_ratio_emp", "se_ratio_stk",
              "cov_emp", "cov_stk", "width_emp", "width_stk", "trim_frac", "n_fail", "n_reps")
      rows[[a]] <- data.frame(design = design, n = n, p = p, arm = a, measure = ms,
                              value = ifelse(ms == "n_fail", nf, ifelse(ms == "n_reps", m, NA)), mcse = NA)
      next }
    bias <- mean(est) - TAU; sd_e <- sd(est)
    cv1 <- sqrt(qchisq(.95, 1, ncp = 1)); cv2 <- sqrt(qchisq(.95, 1, ncp = 4))   # bias-aware cv(c_B), c_B = 1, 2
    cov1 <- mean(abs(est - TAU) <= 1.96 * se1)
    cov2 <- if (all(is.na(se2))) NA else mean(abs(est - TAU) <= 1.96 * se2)
    meas <- c(bias = bias, emp_sd = sd_e, rmse = sqrt(mean((est - TAU)^2)),
              mean_se_emp = mean(se1), mean_se_stk = if (all(is.na(se2))) NA else mean(se2),
              se_ratio_emp = mean(se1) / sd_e, se_ratio_stk = if (all(is.na(se2))) NA else mean(se2) / sd_e,
              cov_emp = cov1, cov_stk = cov2,
              width_emp = mean(2 * 1.96 * se1), width_stk = if (all(is.na(se2))) NA else mean(2 * 1.96 * se2),
              # widened intervals of Theorem 3: critical value 1.96 + c_B (the theorem) and cv(c_B) (bias-aware; valid
              # when the bias is not random, the corollary of the paper for a selected set that stabilizes)
              cov_w1_stk = if (all(is.na(se2))) NA else mean(abs(est - TAU) <= (1.96 + 1) * se2),
              cov_w2_stk = if (all(is.na(se2))) NA else mean(abs(est - TAU) <= (1.96 + 2) * se2),
              width_w1_stk = if (all(is.na(se2))) NA else mean(2 * (1.96 + 1) * se2),
              width_w2_stk = if (all(is.na(se2))) NA else mean(2 * (1.96 + 2) * se2),
              cov_w1cv_stk = if (all(is.na(se2))) NA else mean(abs(est - TAU) <= cv1 * se2),
              cov_w2cv_stk = if (all(is.na(se2))) NA else mean(abs(est - TAU) <= cv2 * se2),
              width_w1cv_stk = if (all(is.na(se2))) NA else mean(2 * cv1 * se2),
              width_w2cv_stk = if (all(is.na(se2))) NA else mean(2 * cv2 * se2),
              trim_frac = mean(x$trim_frac[fin]), n_fail = nf, n_reps = m)
    mcse <- c(bias = sd_e / sqrt(m), emp_sd = sd_e / sqrt(2 * (m - 1)),
              rmse = NA, mean_se_emp = sd(se1) / sqrt(m), mean_se_stk = if (all(is.na(se2))) NA else sd(se2) / sqrt(m),
              se_ratio_emp = NA, se_ratio_stk = NA,
              cov_emp = sqrt(cov1 * (1 - cov1) / m), cov_stk = if (is.na(cov2)) NA else sqrt(cov2 * (1 - cov2) / m),
              width_emp = NA, width_stk = NA, cov_w1_stk = NA, cov_w2_stk = NA, width_w1_stk = NA,
              width_w2_stk = NA, cov_w1cv_stk = NA, cov_w2cv_stk = NA, width_w1cv_stk = NA, width_w2cv_stk = NA,
              trim_frac = NA, n_fail = NA, n_reps = NA)
    rows[[a]] <- data.frame(design = design, n = n, p = p, arm = a, measure = names(meas),
                            value = unname(meas), mcse = unname(mcse[names(meas)]))
    sel[[a]] <- data.frame(design = design, n = n, p = p, arm = a,
                           mean_size = mean(x$size, na.rm = TRUE),
                           p_exact_oracle = mean(x$exact), p_superset_oracle = mean(x$superset),
                           p_iv_excluded = mean(x$iv_excluded), p_bdry_retained = mean(x$bdry_retained),
                           mean_noise = mean(x$noise_count),
                           p_oal_extra = mean(x$oal_extra), mean_oal_extra = mean(x$oal_extra_n),
                           mean_thr_bdry = mean(x$thr_bdry), n_reps = m)
  }
  list(table = do.call(rbind, rows), selection = do.call(rbind, sel))
}

run_cell <- function(design, dgp, n, p, R, seed, arms_aipw = ARMS_AIPW, arms_other = ARMS_OTHER, arm_pilot = FALSE) {
  t0 <- Sys.time()
  seeds <- seed * 1000L + seq_len(R)
  res <- mclapply(seeds, function(s) tryCatch(one_rep(s, dgp, arms_aipw, arms_other, arm_pilot),
                                              error = function(e) NULL), mc.cores = CORES)
  out <- summarise_cell(res, design, n, p, R)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("[%s] n=%d p=%d R=%d  %.1f min  (failed reps: %d)\n", design, n, p, R,
              el, sum(vapply(res, is.null, TRUE))))
  out$table$minutes <- el
  out
}

# --------------------------------------------------------------------- DGPs
lin_dgp <- function(n, p, a3, b3, sd_y = 2, design = "gauss", rho = .5,
                    alpha = NULL, beta = NULL, hetero = FALSE, nonlin = FALSE, a0 = 0, het = 0) {
  # a0: intercept of the propensity score; het: effect heterogeneity, Y(1) - Y(0) = TAU + het * Z1 (ATE = TAU)
  if (is.null(alpha)) alpha <- c(.8, .8, a3, a3, 0, 0, 1, 1, rep(0, p - 8))
  if (is.null(beta))  beta  <- c(.6, .6, b3, b3, .6, .6, 0, 0, rep(0, p - 8))
  Sstar <- which(beta != 0); iv <- which(beta == 0 & alpha != 0); bdry <- c(3, 4)
  chol_S <- if (design == "ar1") chol(rho^abs(outer(1:p, 1:p, "-"))) else NULL
  force(sd_y)
  function() {
    Z <- switch(design,
      gauss = matrix(rnorm(n * p), n, p),
      ar1   = matrix(rnorm(n * p), n, p) %*% chol_S,
      rademacher = matrix(sample(c(-1, 1), n * p, replace = TRUE), n, p))
    A <- rbinom(n, 1, plogis(a0 + Z %*% alpha))
    nl <- if (nonlin) 0.6 * (Z[, 1]^3 - 3 * Z[, 1] + Z[, 2]^3 - 3 * Z[, 2]) / sqrt(6) else 0
    sdv <- if (hetero) sd_y * exp(0.3 * (Z[, 1] + Z[, 2]) / sqrt(2) - 0.09) else sd_y
    Y <- TAU * A + het * A * Z[, 1] + as.vector(Z %*% beta) + nl + rnorm(n, sd = sdv)
    list(Z = Z, A = A, Y = Y, Sstar = Sstar, iv = iv, bdry = bdry, beta = beta,
         # design of the oracle least-squares fit: the oracle set, plus the Hermite-cubic term in cell M
         ols_design = if (nonlin) function(d, S) cbind(d$Z[, S, drop = FALSE],
           H = (d$Z[, 1]^3 - 3 * d$Z[, 1] + d$Z[, 2]^3 - 3 * d$Z[, 2]) / sqrt(6))
         else function(d, S) d$Z[, S, drop = FALSE])
  }
}
bn <- function(n, kappa) log(n)^kappa / sqrt(n)

CELL_DEFS <- list(
  list(id = "I",   design = "I (n=500,p=20)",          n = 500,  p = 20,  R = "main", seed = 801,
       dgp = function() lin_dgp(500, 20, .8, .6), arm_pilot = TRUE),
  list(id = "II",  design = "II (n=200,p=50)",         n = 200,  p = 50,  R = "main", seed = 802,
       dgp = function() lin_dgp(200, 50, .7, .25), arm_pilot = TRUE),
  list(id = "III", design = "III (n=2000,p=20, local boundary)", n = 2000, p = 20, R = "main", seed = 803,
       dgp = function() lin_dgp(2000, 20, 1, 3 / sqrt(2000)), arm_pilot = TRUE),
  list(id = "M",   design = "M (misspecified OM)",     n = 500,  p = 20,  R = "main", seed = 804,
       dgp = function() lin_dgp(500, 20, .8, .6, nonlin = TRUE), arm_pilot = TRUE),
  list(id = "P1",  design = "P1 (n=500,p=100)",        n = 500,  p = 100, R = "main", seed = 805,
       dgp = function() lin_dgp(500, 100, .7, .25), arm_pilot = TRUE),
  list(id = "P2",  design = "P2 (n=500,p=200)",        n = 500,  p = 200, R = "big",  seed = 806,
       dgp = function() lin_dgp(500, 200, .7, .25),
       arms_aipw = setdiff(ARMS_AIPW, "full")),   # a 201-parameter logistic refit on 400 obs. is degenerate
  list(id = "C",   design = "C (AR(1) rho=.5, n=500,p=20)", n = 500, p = 20, R = "main", seed = 807,
       dgp = function() lin_dgp(500, 20, .8, .6, design = "ar1"), arm_pilot = TRUE),
  list(id = "Bd",  design = "Bd (bounded Rademacher, n=500,p=20)", n = 500, p = 20, R = "main", seed = 808,
       dgp = function() lin_dgp(500, 20, NA, NA, design = "rademacher",
                                alpha = c(.4, .4, .4, .4, 0, 0, .6, .6, rep(0, 12)),
                                beta = c(.6, .6, .6, .6, .6, .6, 0, 0, rep(0, 12))), arm_pilot = TRUE),
  list(id = "H",   design = "H (heteroscedastic, n=500,p=20)", n = 500, p = 20, R = "main", seed = 809,
       dgp = function() lin_dgp(500, 20, .8, .6, hetero = TRUE), arm_pilot = TRUE),
  list(id = "IV6", design = "IV6 (six instruments, n=500,p=20)", n = 500, p = 20, R = "main", seed = 810,
       dgp = function() lin_dgp(500, 20, NA, NA,
                                alpha = c(.8, .8, .8, .8, 0, 0, rep(1, 6), rep(0, 8)),
                                beta = c(.6, .6, .6, .6, .6, .6, rep(0, 14))), arm_pilot = TRUE),
  list(id = "HE",  design = "HE (effect heterogeneity, n=500,p=20)", n = 500, p = 20, R = "main", seed = 811,
       dgp = function() lin_dgp(500, 20, .8, .6, a0 = 1, het = 1), arm_pilot = TRUE),   # tau(Z) = 1 + Z1, P(A = 1) about .64
  # EM (2026-11-29; Web Appendix C only): as cell I, but the slope of the strong confounder Z1 is -1.0 in the controls and
  # +0.4 in the treated (tau(Z) = 1 + 1.4 Z1, ATE 1) and the propensity intercept is 1.5, so that its pooled
  # least-squares slope is close to zero although it is a strong confounder in each arm
  list(id = "EM",  design = "EM (effect modification, opposite slopes, n=500,p=20)", n = 500, p = 20, R = "main", seed = 812,
       dgp = function() lin_dgp(500, 20, .8, NA, beta = c(-1.0, .6, .6, .6, .6, .6, 0, 0, rep(0, 12)), a0 = 1.5, het = 1.4),
       arm_pilot = TRUE))
BDRY_ARMS <- c("oracle", "full", "out_thr", "out_bic", "oal_fix", "oads_thr", "oads_bic", "bch")
for (nn in c(500, 2000, 8000, 32000)) for (kp in c(1.5, 1.0, 0.5, 0.25)) {
  CELL_DEFS[[length(CELL_DEFS) + 1]] <- local({
    nn <- nn; kp <- kp
    list(id = sprintf("B%d_k%.2f", nn, kp),
         design = sprintf("B (boundary seq., kappa=%.2f, b_n=%.3f)", kp, bn(nn, kp)),
         n = nn, p = 20, R = "bdry", seed = 900 + round(kp * 100) + nn %/% 1000,
         dgp = function() lin_dgp(nn, 20, 1, bn(nn, kp)),
         arms_aipw = BDRY_ARMS, arms_other = c("oracle_ols", "ols_full", "ols_pds", "ols_obs"))
  })
}

# ---------------------------------------------------------------------- run
dir.create("output", showWarnings = FALSE)
if (!is.null(CELLS)) CELL_DEFS <- Filter(function(cd) cd$id %in% CELLS, CELL_DEFS)
t0 <- Sys.time(); tabs <- list(); sels <- list()
# Per-cell checkpoints: a finished cell is stored in output/battery5_cells_<md5-8>/<id>_R<reps>.rds and
# reused on a rerun with the same replication count and the same script, so an interrupted run resumes
# where it stopped; <md5-8> is the start of the MD5 of this script file.
self_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
ck_tag <- if (!is.na(self_file) && file.exists(self_file)) substr(unname(tools::md5sum(self_file)), 1, 8) else "untagged"
CK_DIR <- file.path("output", paste0("battery5_cells_", ck_tag))
dir.create(CK_DIR, showWarnings = FALSE)
cat(sprintf("checkpoints: %s\n", CK_DIR))
for (cd in CELL_DEFS) {
  R <- switch(cd$R, main = N_MAIN, big = N_BIG, bdry = N_BDRY)
  ck <- file.path(CK_DIR, sprintf("%s_R%d.rds", cd$id, R))
  if (file.exists(ck)) {
    out <- readRDS(ck); cat(sprintf("[%s] reused checkpoint %s\n", cd$design, ck))
  } else {
    out <- run_cell(cd$design, cd$dgp(), cd$n, cd$p, R, cd$seed,
                    arms_aipw = if (is.null(cd$arms_aipw)) ARMS_AIPW else cd$arms_aipw,
                    arms_other = if (is.null(cd$arms_other)) ARMS_OTHER else cd$arms_other,
                    arm_pilot = isTRUE(cd$arm_pilot))
    saveRDS(out, ck)
  }
  out$table$cell <- cd$id; out$selection$cell <- cd$id
  tabs[[cd$id]] <- out$table; sels[[cd$id]] <- out$selection
}
tab <- do.call(rbind, tabs); sel <- do.call(rbind, sels)
tab <- tab[, c("cell", "design", "n", "p", "arm", "measure", "value", "mcse", "minutes")]
tab$arm_label <- ARM_LABELS[tab$arm]
total_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
hdr <- c(sprintf("# sim_battery5.R  run on %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
         sprintf("# n_reps: main cells %d, growing-p cells %d, boundary-sequence cells %d; cores %d; total %.1f min",
                 N_MAIN, N_BIG, N_BDRY, CORES, total_min),
         sprintf("# ctmle package available: %s%s", HAVE_CTMLE,
                 if (HAVE_CTMLE) "" else " -- C-TMLE arm written as NA (not run in this environment; see RUN_V16_ON_MAC.md)"),
         "# cell P2 omits the full-set arm (201-parameter logistic refit on 400 training observations is degenerate).",
         "# out_thr_arm (arm-specific pilots; every main cell but P2, and cell EM) and cell EM (opposite slopes of Z1) are reported in Web Appendix C only.",
         "# cov_w1_stk/cov_w2_stk, width_w1_stk/width_w2_stk: widened intervals of Theorem 3, critical value 1.96 + c_B (c_B = 1, 2); *cv*: bias-aware cv(c_B).",
         "# Boundary-sequence cells run the reduced arm set oracle/full/out_thr/out_bic/oal_fix/oads_thr/oads_bic/bch (+ oracle_ols, ols_full, ols_pds, ols_obs).",
         "# AIPW arms: se_emp = empirical variance of the AIPW pseudo-observations; se_stk = stacked sandwich (B.1) of Lemma A4.",
         "# Least-squares arms (oracle_ols, ols_full, ols_pds, ols_obs): se_emp = classical SE; se_stk = HC3 SE. ry2: as AIPW.",
         "# Outcome arm: |t_j| >= sqrt(log n_tr) on the full least-squares pilot (classical SE). Gaussian BIC = n log(RSS/n) + df log n.",
         "# Coverage of nominal 95 percent Wald intervals. mcse = Monte Carlo SE. thr_bdry: realized threshold t_n * se_j of Z3, Z4.")
writeLines(hdr, "output/battery5_table.csv")
suppressWarnings(write.table(tab, "output/battery5_table.csv", sep = ",", row.names = FALSE, append = TRUE))
writeLines(hdr, "output/battery5_selection.csv")
suppressWarnings(write.table(sel, "output/battery5_selection.csv", sep = ",", row.names = FALSE, append = TRUE))

# wide summary for reading
wide <- reshape(tab[, c("cell", "arm", "measure", "value")], idvar = c("cell", "arm"),
                timevar = "measure", direction = "wide")
names(wide) <- sub("^value\\.", "", names(wide))
sink("output/battery5_summary.txt")
cat(paste(hdr, collapse = "\n"), "\n\n")
for (cid in unique(wide$cell)) {
  cat("==== cell", cid, ":", unique(tab$design[tab$cell == cid]), "\n")
  w <- wide[wide$cell == cid, c("arm", "bias", "emp_sd", "rmse", "mean_se_emp", "mean_se_stk",
                                 "se_ratio_emp", "se_ratio_stk", "cov_emp", "cov_stk", "width_emp", "n_fail")]
  print(format(w, digits = 3), row.names = FALSE)
  s <- sel[sel$cell == cid, c("arm", "mean_size", "p_exact_oracle", "p_superset_oracle", "p_iv_excluded",
                              "p_bdry_retained", "mean_noise", "p_oal_extra", "mean_oal_extra", "mean_thr_bdry")]
  print(format(s, digits = 3), row.names = FALSE); cat("\n")
}
sink()
cat(sprintf("battery5 done: %.1f min total\n", total_min))
