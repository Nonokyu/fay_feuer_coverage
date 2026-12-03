# Common functions for the Fay-Feuer gamma interval of a weighted sum of Poisson counts,
# y = sum_k w_k x_k (x_k ~ Poisson(theta_k)), read by R/05_theory_checks.R with  source("R/A0_core.R").
# Base R only; defines functions only.
#
# Data layout: cells are grouped by distinct weight.  w : distinct weights, x : counts per distinct weight
# (vector, or matrix with one row per sample and one column per weight).  lim_G1 returns list(L, U) of the
# central 100(1 - alpha)% interval, i.e. each limit is a one-sided 100(1 - alpha/2)% limit.
#
# Fay-Feuer interval (Fay & Feuer 1997, Stat Med 16:791-801, eq. (11), p. 795; Fay & Kim 2017, eq. (5)):
#   L = gamma(mean y, var v) alpha/2 point (0 if y = 0);
#   U = gamma(mean y + wM, var v + wM^2) 1 - alpha/2 point, wM the largest weight (cells with zero counts included).
# k_as = (z^2 + 2)/3 and k_0 = -log(alpha/2)/(1 + z), z = qnorm(1 - alpha/2): the increments of Proposition 3.

z_of <- function(alpha) qnorm(1 - alpha / 2)
k_as <- function(alpha) (z_of(alpha)^2 + 2) / 3
k_0 <- function(alpha) -log(alpha / 2) / (1 + z_of(alpha))

# gamma quantile with given mean and variance (vectorized). Mean 0 is a point
# mass at 0; variance 0 with positive mean is a point mass at the mean (used only by limit calculations).
q_gamma_mv <- function(p, mean, var) {
  out <- numeric(max(length(p), length(mean), length(var)))
  mean <- rep_len(mean, length(out)); var <- rep_len(var, length(out)); p <- rep_len(p, length(out))
  pos <- mean > 0 & var > 0
  out[pos] <- qgamma(p[pos], shape = mean[pos]^2 / var[pos], scale = var[pos] / mean[pos])
  pm <- mean > 0 & var <= 0; out[pm] <- mean[pm]
  out
}
garwood_upper <- function(n, alpha) qgamma(1 - alpha / 2, n + 1)

as_count_matrix <- function(x, w) { if (is.null(dim(x))) matrix(x, nrow = 1) else x }
y_v <- function(x, w) { x <- as_count_matrix(x, w); list(y = drop(x %*% w), v = drop(x %*% w^2), X = rowSums(x), x = x) }

# ---- gamma-type limits with a general increment (a in the mean, b in the variance) ----------------
gamma_lower <- function(y, v, alpha) q_gamma_mv(alpha / 2, y, v)
gamma_upper_ab <- function(y, v, a, b, alpha) q_gamma_mv(1 - alpha / 2, y + a, v + b)

lim_G1 <- function(x, w, alpha, m = NULL) { s <- y_v(x, w); wM <- max(w)
  list(L = gamma_lower(s$y, s$v, alpha), U = gamma_upper_ab(s$y, s$v, wM, wM^2, alpha)) }
