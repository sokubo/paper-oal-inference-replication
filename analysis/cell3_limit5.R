# cell3_limit5.R -- the limit of Corollary 1' along the local sequence of cell III (version 1.6, 2026-11-30).
#
# Cell III of sim_battery5.R: n = 2000, p = 20, Z ~ N(0, I), A ~ Bernoulli{expit(Z'alpha)} with
# alpha = (0.8, 0.8, 1, 1, 0, 0, 1, 1, 0, ...), Y = A + Z'beta + eps with eps ~ N(0, 4) and
# beta = (0.6, 0.6, c/sqrt(n), c/sqrt(n), 0.6, 0.6, 0, ...), c = 3 (lin_dgp(2000, 20, 1, 3 / sqrt(2000))).
# At the base distribution P0 (beta_3 = beta_4 = 0) the thresholded rule selects S0 = supp(beta) = {1, 2, 5, 6} with
# probability tending to one along the sequence (Lemma A2), and the bias of the reduced pseudo-true AIPW target is
# linear in the two omitted outcome coefficients (Lemma A3), so the argument of Corollary 1' applies to both at once:
#   bias = (c / sqrt(n)) (Delta*_3 + Delta*_4),
#   Delta*_j = E[(e - e*) {(Z_j - q_1j) / e* + (Z_j - q_0j) / (1 - e*)}],
# with e* the logistic projection of e on x = (1, Z_S0) and q_aj the least-squares projection of Z_j on x given
# A = a (weights e and 1 - e), and the limiting coverage of the Wald interval with the stacked sandwich is
#   Phi(z - r) - Phi(-z - r),  r = c (Delta*_3 + Delta*_4) / sigma0,  sigma0^2 = Var_P0(phi*),
# where phi* is the corrected influence function of Lemma A4 at P0. At P0 the reduced outcome model is correctly
# specified, so the propensity correction vanishes (D_gamma = 0) and, with eps = Y - m_A(Z),
#   phi* = A eps {1/e* + k_1(x)} + (1 - A) eps {-1/(1 - e*) + k_0(x)},  k_a(x) = D_a' J_a^{-1} x,
#   D_1 = E[x (1 - e/e*)], J_1 = E[e x x'], D_0 = -E[x {1 - (1 - e)/(1 - e*)}], J_0 = E[(1 - e) x x'],
#   sigma0^2 = 4 E[e {1/e* + k_1}^2 + (1 - e) {1/(1 - e*) - k_0}^2].
# Exact reductions used (they follow from the independence and symmetry of the design): Z5, Z6 and Z9, ..., Z20 are
# independent of (e, Z1, ..., Z4, Z7, Z8), so their coefficients in e*, q_aj and k_a are zero; Z1 and Z2 enter e
# only through W = (Z1 + Z2)/sqrt(2), and the direction (Z1 - Z2)/sqrt(2) is independent of W and of e, so e*, q_aj
# and k_a are functions of x = (1, W) (the coefficients of Z1 and Z2 are equal). The remaining expectations are over
# (W, Z3, Z4, R) ~ N(0, I_4) with R = (Z7 + Z8)/sqrt(2), so that the linear index is 0.8 sqrt(2) W + Z3 + Z4 + sqrt(2) R;
# they are computed by tensor Gauss-Hermite quadrature (statmod::gauss.quad.prob), and the computation is repeated
# with fewer nodes to show that the reported digits do not depend on the number of nodes.
# Usage: Rscript cell3_limit5.R          Output: output/cell3_limit5.csv / .txt
suppressMessages(library(statmod))
dir.create("output", showWarnings = FALSE)
N_TOT <- 2000; C_LOC <- 3; SD_EPS <- 2; Z975 <- qnorm(.975)

limit_cell3 <- function(nq) {
  q <- gauss.quad.prob(nq, "normal")
  g <- expand.grid(w = seq_len(nq), z3 = seq_len(nq), z4 = seq_len(nq), r = seq_len(nq))
  W <- q$nodes[g$w]; Z3 <- q$nodes[g$z3]; Z4 <- q$nodes[g$z4]; R <- q$nodes[g$r]
  wt <- q$weights[g$w] * q$weights[g$z3] * q$weights[g$z4] * q$weights[g$r]
  E <- function(v) sum(wt * v)
  e <- plogis(0.8 * sqrt(2) * W + Z3 + Z4 + sqrt(2) * R)
  X <- cbind(1, W)
  gam <- c(0, 0)                                      # logistic projection of e on x: E[(e - expit(x'gam)) x] = 0
  for (it in 1:100) {
    es <- plogis(as.vector(X %*% gam))
    step <- solve(crossprod(X, X * (wt * es * (1 - es))), crossprod(X, wt * (e - es)))
    gam <- gam + as.vector(step)
    if (max(abs(step)) < 1e-14) break
  }
  es <- plogis(as.vector(X %*% gam))
  proj <- function(w, v) as.vector(X %*% solve(crossprod(X, X * (wt * w)), crossprod(X, wt * w * v)))
  delta <- function(zj) E((e - es) * ((zj - proj(e, zj)) / es + (zj - proj(1 - e, zj)) / (1 - es)))
  d3 <- delta(Z3); d4 <- delta(Z4)
  D1 <- as.vector(crossprod(X, wt * (1 - e / es)));  J1 <- crossprod(X, X * (wt * e))
  D0 <- -as.vector(crossprod(X, wt * (1 - (1 - e) / (1 - es)))); J0 <- crossprod(X, X * (wt * (1 - e)))
  k1 <- as.vector(X %*% solve(J1, D1)); k0 <- as.vector(X %*% solve(J0, D0))
  s0 <- SD_EPS * sqrt(E(e * (1 / es + k1)^2 + (1 - e) * (1 / (1 - es) - k0)^2))
  spsi <- SD_EPS * sqrt(E(e / es^2 + (1 - e) / (1 - es)^2))
  ratio <- C_LOC * (d3 + d4) / s0
  c(nodes = nq, gamma0 = gam[1], gamma_Z1 = gam[2] / sqrt(2), gamma_Z2 = gam[2] / sqrt(2),
    Delta3 = d3, Delta4 = d4, sigma0 = s0, sd_psi = spsi, ratio = ratio,
    coverage = pnorm(Z975 - ratio) - pnorm(-Z975 - ratio),
    bias_n = C_LOC * (d3 + d4) / sqrt(N_TOT), sd_n = s0 / sqrt(N_TOT), n = N_TOT, c = C_LOC)
}

main <- limit_cell3(40)
check <- limit_cell3(30)
dev <- max(abs(main[c("Delta3", "Delta4", "sigma0", "coverage")] - check[c("Delta3", "Delta4", "sigma0", "coverage")]))
stopifnot(dev < 1e-6, abs(main["Delta3"] - main["Delta4"]) < 1e-8)
v <- round(main, 8) + 0                       # 8 decimals (the digits do not depend on the platform); + 0 drops a sign of zero
out <- data.frame(quantity = names(main), value = sprintf("%.8f", v))
out <- rbind(out, data.frame(quantity = "change_with_30_nodes_below_1e-6", value = "TRUE"))
write.csv(out, "output/cell3_limit5.csv", row.names = FALSE, quote = FALSE)
capture.output({
  cat("cell3_limit5.R: the limit of Corollary 1' along the local sequence of cell III (beta_3 = beta_4 = 3/sqrt(n))\n")
  print(out, row.names = FALSE)
}, file = "output/cell3_limit5.txt")
print(out, row.names = FALSE)
