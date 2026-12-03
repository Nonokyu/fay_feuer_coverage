# The gamma upper limit of Fay and Feuer (1997) with the largest weight as increment is not conservative
# in general: exact one-sided coverage for Y = r N1 + N2, N_j ~ Poisson(theta_j), weights r and 1, when
# the small-weight cell carries many events (c = r theta1 large, r c small) and the large-weight cell
# few (Supporting Information).
# Run from the repository root:  Rscript R/01_two_weight_exact.R   (base R only; about 8 minutes)
# The Poisson sums are truncated at mean -/+ 9 SD - 25 (N1) and at 80 (N2); the retained mass is
# printed. A Monte Carlo run at the worst point uses qgamma() instead of qchisq().
ALPHA <- 0.05
limits <- function(r, t1) {
  n1 <- max(0, floor(t1 - 9 * sqrt(t1) - 25)):ceiling(t1 + 9 * sqrt(t1) + 25)
  n2 <- 0:80
  y <- outer(r * n1, n2, `+`); v <- outer(r^2 * n1, n2, `+`)
  list(n1 = n1, n2 = n2,
       U = (v + 1) / (2 * (y + 1)) * qchisq(1 - ALPHA / 2, 2 * (y + 1)^2 / (v + 1)),
       L = ifelse(y > 0, v / (2 * y) * qchisq(ALPHA / 2, 2 * y^2 / v), 0))
}
coverage <- function(lim, r, t1, t2) {
  pr <- outer(dpois(lim$n1, t1), dpois(lim$n2, t2))
  mu <- r * t1 + t2
  c(upper = sum(pr[lim$U >= mu]), lower = sum(pr[lim$L <= mu]), mass = sum(pr))
}
t2s <- seq(0.5, 12, by = 0.05)
cfg <- data.frame(r = c(1e-4, 1e-3, 1e-3, 1e-2, 1e-2, 0.03, 0.1, 0.1), c = c(100, 100, 30, 30, 10, 10, 10, 30))
cat("one-sided coverage of the gamma limits (nominal", 1 - ALPHA / 2, "), weights r and 1, c = r * theta1,",
    "theta2 from", min(t2s), "to", max(t2s), "by 0.05\n")
worst <- NULL
for (i in seq_len(nrow(cfg))) {
  r <- cfg$r[i]; t1 <- cfg$c[i] / r
  lim <- limits(r, t1)
  res <- t(vapply(t2s, function(t2) coverage(lim, r, t1, t2), numeric(3)))
  j <- which.min(res[, "upper"])
  cat(sprintf("r = %-6g c = %-4g theta1 = %-8g: upper limit min %.4f at theta2 = %.2f, below nominal on %.2f of the grid; lower limit min %.4f; retained mass >= %.8f\n",
              r, cfg$c[i], t1, res[j, "upper"], t2s[j], mean(res[, "upper"] < 1 - ALPHA / 2), min(res[, "lower"]), min(res[, "mass"])))
  if (i == 1) worst <- c(r = r, t1 = t1, t2 = t2s[j], exact = unname(res[j, "upper"]))
}

# Why: with N2 = 0 and the small-weight sum nearly constant (= c), the upper limit is the 0.975 point of
# a gamma variable with mean c + 1 and variance about 1, close to c + 1 + 1.96, while the exact limit for
# theta2 from a zero count is -log(0.025) = 3.689.
cat(sprintf("\nupper limit minus y at N1 = theta1, N2 = 0 (r = %g, c = %g): %.3f; exact Poisson limit from a zero count: %.3f\n",
            cfg$r[1], cfg$c[1],
            { y <- cfg$c[1]; v <- cfg$r[1] * cfg$c[1]; (v + 1) / (2 * (y + 1)) * qchisq(0.975, 2 * (y + 1)^2 / (v + 1)) - y },
            -log(0.025)))

# Two-sided coverage of the 95% interval at the first configuration: the lower limit is conservative
# there, so the interval as a whole stays near 0.95 although the upper error exceeds 0.025.
r <- cfg$r[1]; t1 <- cfg$c[1] / r
lim <- limits(r, t1)
for (t2 in c(3, 3.15, 3.5)) {
  pr <- outer(dpois(lim$n1, t1), dpois(lim$n2, t2)); mu <- r * t1 + t2
  cat(sprintf("r = %g, theta1 = %g, theta2 = %.2f: two-sided coverage %.4f (upper error %.4f, lower error %.4f)\n",
              r, t1, t2, sum(pr[lim$L <= mu & mu <= lim$U]), sum(pr[lim$U < mu]), sum(pr[lim$L > mu])))
}

set.seed(20261201)
B <- 2e6
n1 <- rpois(B, worst["t1"]); n2 <- rpois(B, worst["t2"])
y <- worst["r"] * n1 + n2; v <- worst["r"]^2 * n1 + n2
U <- qgamma(0.975, shape = (y + 1)^2 / (v + 1), scale = (v + 1) / (y + 1))
mc <- mean(U >= worst["r"] * worst["t1"] + worst["t2"])
cat(sprintf("Monte Carlo at the worst point (r = %g, theta1 = %g, theta2 = %.2f; %g draws, qgamma): %.4f (SE %.4f); exact %.4f\n",
            worst["r"], worst["t1"], worst["t2"], B, mc, sqrt(mc * (1 - mc) / B), worst["exact"]))
