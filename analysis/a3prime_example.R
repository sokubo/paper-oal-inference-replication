# a3prime_example.R -- Paper 3, version 1.6 (2026-11-24): a design in which the functional remainder
# condition (A3') fails although the omitted weak outcome predictor has no treatment association
# (main text, the paragraph after Corollary 2).
# Z ~ N(0, Sigma) with Z1 independent of (Z2, Z3) and corr(Z2, Z3) = r; e(Z) = expit(0.5 + Z1 + Z2), so
# Z2 is an instrument; m_a(Z) = a + Z1 + beta3 Z3 (alpha3 = 0, tau = 1). With the selected set S = {1}
# (Z2 and Z3 omitted), the bias tau(e*_S, m*_S) - tau of the reduced AIPW functional is K beta3.
# K is computed from noise-free population samples of size N: the reduced propensity e*_S is the
# population logistic fit of the fractional response e(Z) on (1, Z1), and the reduced outcome models
# m*_{a,S} are the least-squares projections of m_a on (1, Z1) weighted by e(Z) (a = 1) and 1 - e(Z) (a = 0).
# For r = 0, condition (CM) holds for Z3 and K = 0 (Proposition A1').
# Usage: Rscript a3prime_example.R       Output: output/a3prime_example.txt
dir.create("output", showWarnings = FALSE)
N <- 4e6
K_of <- function(r, seed) {
  set.seed(seed)
  z1 <- rnorm(N); z2 <- rnorm(N); z3 <- r * z2 + sqrt(1 - r^2) * rnorm(N)
  e <- plogis(0.5 + z1 + z2); x <- cbind(1, z1)
  g <- suppressWarnings(glm.fit(x, e, family = quasibinomial()))$coefficients
  es <- as.vector(plogis(x %*% g))
  q1 <- as.vector(x %*% qr.coef(qr(x * sqrt(e)), z3 * sqrt(e)))           # projection of z3 within arm 1
  q0 <- as.vector(x %*% qr.coef(qr(x * sqrt(1 - e)), z3 * sqrt(1 - e)))   # projection of z3 within arm 0
  m1 <- 1 + z1 + z3; m0 <- z1 + z3; m1s <- 1 + z1 + q1; m0s <- z1 + q0      # beta3 = 1
  mean(m1s - m0s + e * (m1 - m1s) / es - (1 - e) * (m0 - m0s) / (1 - es)) - 1
}
out <- do.call(rbind, lapply(c(0.5, 0), function(r) {
  k <- sapply(1:3, function(s) K_of(r, 20261124 + s))
  data.frame(corr_Z2_Z3 = r, K_mean = mean(k), K_min = min(k), K_max = max(k), N = N, seeds = 3)
}))
txt <- c("# a3prime_example.R: bias of the reduced AIPW functional per unit beta3 (K), S = {1}",
         capture.output(print(format(out, digits = 4), row.names = FALSE)))
writeLines(txt, "output/a3prime_example.txt"); cat(txt, sep = "\n")
