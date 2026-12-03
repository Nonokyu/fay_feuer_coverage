# Exact one- and two-sided coverage of the Fay-Feuer gamma limits for Y = r N1 + N2 (weights r and 1)
# at finite (r, c = r theta1), and how the worst case approaches the limits of R/02a_limit_two_weight.R
# (Supporting Information).
# Method: for each value n of N2 the limits are increasing in N1 (checked below against brute force),
# so P(U < mu) = sum_n P(N2 = n) P(N1 < N1*(n)), with N1*(n) the smallest N1 with U >= mu, found by a
# fixed-point step on x = r N1 and an exact integer adjustment. N1 is not truncated (ppois); N2 is
# truncated at qpois(1 - 1e-15, theta2) + 10 and the neglected mass is printed.
# Run from the repository root:  Rscript R/02b_finite_exact.R > output/02b_finite_exact.txt 2>&1
# Base R only; about 6 minutes.

ALPHA <- 0.05
upper_limit <- function(y, v, k = 1, alpha = ALPHA)
  qgamma(1 - alpha / 2, shape = (y + k)^2 / (v + k^2), scale = (v + k^2) / (y + k))
lower_limit <- function(y, v, alpha = ALPHA) {
  out <- numeric(length(y)); pos <- y > 0
  out[pos] <- qgamma(alpha / 2, shape = y[pos]^2 / v[pos], scale = v[pos] / y[pos])
  out
}
# smallest integer N1 >= 0 with U(r N1 + s, r^2 N1 + q) >= mu (vectorized over s, q)
threshold_upper <- function(r, s, q, mu, k = 1, alpha = ALPHA) {
  x <- pmax(0, mu - s)
  for (it in 1:5) x <- pmax(0, x + mu - upper_limit(x + s, r * x + q, k, alpha))
  N <- ceiling(x / r)
  repeat { bad <- upper_limit(r * N + s, r^2 * N + q, k, alpha) < mu; if (!any(bad)) break; N[bad] <- N[bad] + 1 }
  repeat { ok <- N > 0; ok[ok] <- upper_limit(r * (N[ok] - 1) + s[ok], r^2 * (N[ok] - 1) + q[ok], k, alpha) >= mu
           if (!any(ok)) break; N[ok] <- N[ok] - 1 }
  N
}
# largest integer N1 >= -1 with L(r N1 + s, r^2 N1 + q) <= mu (lower miss = P(N1 > N))
threshold_lower <- function(r, s, q, mu, alpha = ALPHA) {
  x <- pmax(0, mu - s)
  for (it in 1:5) x <- pmax(0, x + mu - lower_limit(x + s, r * x + q, alpha))
  N <- floor(x / r)
  repeat { bad <- N >= 0; bad[bad] <- lower_limit(r * N[bad] + s[bad], r^2 * N[bad] + q[bad], alpha) > mu
           if (!any(bad)) break; N[bad] <- N[bad] - 1 }
  repeat { ok <- lower_limit(r * (N + 1) + s, r^2 * (N + 1) + q, alpha) <= mu; if (!any(ok)) break; N[ok] <- N[ok] + 1 }
  N
}
n_max <- function(t2) qpois(1 - 1e-15, t2) + 10
miss_probs <- function(r, t1, t2, k = 1, alpha = ALPHA, lower = TRUE) {
  n <- 0:n_max(t2); p <- dpois(n, t2); mu <- r * t1 + t2
  up <- sum(p * ppois(threshold_upper(r, n, n, mu, k, alpha) - 1, t1))
  lo <- if (lower) sum(p * ppois(threshold_lower(r, n, n, mu, alpha), t1, lower.tail = FALSE)) else NA
  c(upper = up, lower = lo)
}
miss_upper <- function(t2, r, t1) miss_probs(r, t1, t2, lower = FALSE)[["upper"]]
# sup over theta2 of the upper miss: grid step 0.02 on [0.02, 60] plus 80 log-spaced points on
# [60, max(60, min(3 c, 1e4))], then the ten best local maxima refined on +-0.03 with step 0.0005
# (a lower bound for the sup; the miss has small jumps in theta2)
sup_upper <- function(r, t1, grid = c(seq(0.02, 60, by = 0.02),
                                      exp(seq(log(60), log(max(60, min(3 * r * t1, 1e4))), length.out = 81))[-1])) {
  m <- vapply(grid, miss_upper, numeric(1), r = r, t1 = t1)
  loc <- which(m >= c(-Inf, m[-length(m)]) & m >= c(m[-1], -Inf))
  loc <- head(loc[order(-m[loc])], 10)
  best <- c(m = max(m), t2 = grid[which.max(m)], grid_max = max(m), grid_t2 = grid[which.max(m)])
  for (j in loc) {
    fine <- seq(max(0.0005, grid[j] - 0.03), grid[j] + 0.03, by = 0.0005)
    mf <- vapply(fine, miss_upper, numeric(1), r = r, t1 = t1)
    if (max(mf) > best["m"]) best[c("m", "t2")] <- c(max(mf), fine[which.max(mf)])
  }
  best
}

t_start <- proc.time()
# ---- 1. Validation against brute force ---------------------------------------------------------
cat("== 1. Threshold method vs brute-force double sum (as in R/01_two_weight_exact.R) ==\n")
brute <- function(r, t1, t2s) {
  n1 <- max(0, floor(t1 - 9 * sqrt(t1) - 25)):ceiling(t1 + 9 * sqrt(t1) + 25); n2 <- 0:80
  y <- outer(r * n1, n2, `+`); v <- outer(r^2 * n1, n2, `+`)
  U <- (v + 1) / (2 * (y + 1)) * qchisq(1 - ALPHA / 2, 2 * (y + 1)^2 / (v + 1))
  L <- ifelse(y > 0, v / (2 * y) * qchisq(ALPHA / 2, 2 * y^2 / v), 0)
  mono <- all(apply(U, 2, diff) >= 0) && all(apply(L, 2, diff) >= 0)
  t(vapply(t2s, function(t2) { pr <- outer(dpois(n1, t1), dpois(n2, t2)); mu <- r * t1 + t2
    c(upper = sum(pr[U < mu]), lower = sum(pr[L > mu]), mono = mono) }, numeric(3)))
}
for (cf in list(c(1e-4, 1e6), c(1e-2, 1e3), c(0.1, 300), c(0.3, 10), c(0.3, 1))) {
  t2s <- c(0.3, 3, 3.15, 3.5, 11.5)
  b <- brute(cf[1], cf[2], t2s)
  f <- t(vapply(t2s, function(t2) miss_probs(cf[1], cf[2], t2), numeric(2)))
  cat(sprintf("r = %g, theta1 = %g: U and L increasing in N1 on the brute-force window: %s; max |difference| upper %.2e, lower %.2e\n",
              cf[1], cf[2], all(b[, 3] == 1), max(abs(b[, 1] - f[, 1])), max(abs(b[, 2] - f[, 2]))))
}
r <- 1e-4; t1 <- 1e6
for (t2 in c(3, 3.15, 3.5)) {
  m <- miss_probs(r, t1, t2)
  cat(sprintf("r = 1e-4, theta1 = 1e6, theta2 = %.2f: upper coverage %.6f, two-sided %.6f (upper miss %.6f, lower miss %.6f)\n",
              t2, 1 - m[1], 1 - sum(m), m[1], m[2]))
}

# ---- 2. Precision checks --------------------------------------------------------------------------
cat("\n== 2. Precision ==\n")
cornish_fisher_upper <- function(y, v, k = 1, alpha = ALPHA) {
  m <- y + k; s2 <- v + k^2; a <- m^2 / s2; z <- qnorm(1 - alpha / 2)
  g1 <- 2 / sqrt(a); g2 <- 6 / a
  w <- z + g1 / 6 * (z^2 - 1) + g2 / 24 * (z^3 - 3 * z) - g1^2 / 36 * (2 * z^3 - 5 * z)
  m + sqrt(s2) * w
}
for (cc in c(100, 1e3, 1e4, 1e6)) for (rr in c(1e-4, 1e-6)) {
  n <- 0:10; y <- cc + n; v <- rr * cc + n
  d <- max(abs(upper_limit(y, v) - cornish_fisher_upper(y, v)))
  cat(sprintf("c = %-6g r c = %-6g: max |qgamma - Cornish-Fisher (3 terms)| of U over n = 0..10: %.2e (shape >= %.3g)\n",
              cc, rr * cc, d, min((y + 1)^2 / (v + 1))))
}
for (lam in c(1e6, 1e8, 1e10)) {
  sd <- sqrt(lam)
  for (m in round(lam + c(-2, 0, 2) * sd)) {
    s <- sum(dpois(max(0, m - round(12 * sd)):m, lam))
    cat(sprintf("lambda = %g, m = lambda %+g sd: ppois %.12f, sum of dpois over [m - 12 sd, m] %.12f, difference %.1e\n",
                lam, round((m - lam) / sd), ppois(m, lam), s, ppois(m, lam) - s))
  }
}
cat(sprintf("neglected N2 mass with n_max = qpois(1 - 1e-15, theta2) + 10, theta2 in [0.002, 60]: max %.1e\n",
            max(vapply(seq(0.002, 60, by = 0.002), function(t) ppois(n_max(t), t, lower.tail = FALSE), numeric(1)))))

# ---- 3. Grid minimum vs refined infimum for the configurations of the two-weight table (panel A) -------------
cat("\n== 3. Configurations of R/01: grid minimum (theta2 = 0.5..12 by 0.05) vs refined infimum (theta2 0.02..60, log grid to min(3c, 1e4)) ==\n")
cfg <- data.frame(r = c(1e-4, 1e-3, 1e-3, 1e-2, 1e-2, 0.03, 0.1, 0.1), c = c(100, 100, 30, 30, 10, 10, 10, 30))
for (i in seq_len(nrow(cfg))) {
  r <- cfg$r[i]; t1 <- cfg$c[i] / r
  g <- seq(0.5, 12, by = 0.05); mg <- vapply(g, miss_upper, numeric(1), r = r, t1 = t1)
  s <- sup_upper(r, t1)
  cat(sprintf("r = %-6g c = %-4g: grid min coverage %.4f (theta2 %.2f); refined inf %.5f (theta2 %.3f)\n",
              r, cfg$c[i], 1 - max(mg), g[which.max(mg)], 1 - s["m"], s["t2"]))
}

# ---- 4. Map over (r, c): sup over theta2 of the upper miss ----------------------------------------
cat("\n== 4. sup over theta2 (0.02..60 by 0.02, then log grid to min(3c, 1e4)) of the upper miss, exact; nominal 0.025 ==\n")
h_c <- function(n, c) qgamma(0.975, shape = (c + n + 1)^2 / (n + 1), scale = (n + 1) / (c + n + 1)) - c
rs <- c(1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.3)
cs <- c(0.1, 0.3, 1, 3, 10, 30, 100, 1000, 1e4)
res <- matrix(NA, length(rs), length(cs), dimnames = list(paste0("r=", rs), paste0("c=", cs)))
arg <- res
for (i in seq_along(rs)) for (j in seq_along(cs)) {
  s <- sup_upper(rs[i], cs[j] / rs[i]); res[i, j] <- s["m"]; arg[i, j] <- s["t2"]
}
cat("sup upper miss (rows r, columns c):\n"); print(round(res, 5))
cat("theta2 at the sup:\n"); print(round(arg, 2))
cat("below nominal (sup > 0.025):\n"); print(ifelse(res > 0.025, "below", "-"), quote = FALSE)
cat("c-limit (r -> 0) sup for the same c:", sprintf("%.5f", vapply(cs, function(c) max(ppois(0:400, h_c(0:400, c))), numeric(1))), "\n")
cat("r c (tau^2) for each cell:\n"); print(signif(outer(rs, cs), 2))

# ---- 5. Two-sided coverage below 0.95 at finite configurations ------------------------------------
cat("\n== 5. inf over theta2 of the two-sided coverage (theta2 2.5..4 by 0.001 and 0.05..60 by 0.05) ==\n")
two_cfg <- data.frame(r = c(1e-4, 1e-5, 1e-6, 1e-7, 1e-5, 1e-6, 1e-5, 1e-6, 1e-4),
                      c = c(100, 100, 100, 1e3, 30, 30, 10, 10, 1e3))
best_two <- NULL
for (i in seq_len(nrow(two_cfg))) {
  r <- two_cfg$r[i]; t1 <- two_cfg$c[i] / r
  th <- sort(unique(c(seq(2.5, 4, by = 0.001), seq(0.05, 60, by = 0.05))))
  m <- t(vapply(th, function(t2) miss_probs(r, t1, t2), numeric(2)))
  j <- which.max(rowSums(m))
  cat(sprintf("r = %-6g c = %-5g theta1 = %-8g: two-sided %.5f at theta2 = %.3f (upper miss %.5f, lower miss %.5f); upper one-sided min %.5f\n",
              r, two_cfg$c[i], t1, 1 - sum(m[j, ]), th[j], m[j, 1], m[j, 2], 1 - max(m[, 1])))
  if (i == 3) best_two <- c(r = r, t1 = t1, t2 = th[j], up = unname(m[j, 1]), lo = unname(m[j, 2]))
}

# Monte Carlo check (independent path: rpois + the chi-square form of the limits as in Fay and Feuer)
set.seed(20261202)
B <- 2e6
n1 <- rpois(B, best_two["t1"]); n2 <- rpois(B, best_two["t2"])
y <- best_two["r"] * n1 + n2; v <- best_two["r"]^2 * n1 + n2
U <- (v + 1) / (2 * (y + 1)) * qchisq(1 - ALPHA / 2, 2 * (y + 1)^2 / (v + 1))
L <- ifelse(y > 0, v / (2 * y) * qchisq(ALPHA / 2, 2 * y^2 / v), 0)
mu <- best_two["r"] * best_two["t1"] + best_two["t2"]
mc_up <- mean(U < mu); mc_lo <- mean(L > mu); mc_two <- mean(L <= mu & mu <= U)
cat(sprintf("Monte Carlo (seed 20261202, %g draws) at r = %g, theta1 = %g, theta2 = %.3f: two-sided %.5f (SE %.5f), upper miss %.5f, lower miss %.5f; exact %.5f, %.5f, %.5f\n",
            B, best_two["r"], best_two["t1"], best_two["t2"], mc_two, sqrt(mc_two * (1 - mc_two) / B), mc_up, mc_lo,
            1 - best_two["up"] - best_two["lo"], best_two["up"], best_two["lo"]))
cat(sprintf("\nelapsed %.0f s\n", (proc.time() - t_start)[3]))
