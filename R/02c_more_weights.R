# Three or more weights: does any configuration exceed the two-weight limit sup exp(-(1 + z)) of the
# upper-limit miss? (Supporting Information)
# Limit model (small-weight cells with total mean c -> infinity and r c -> 0, as in R/02a): with the
# largest weight 1 (cell 2, mean theta2) and further cells j with weights w_j in (0, 1) and means theta_j,
#   miss = P( N2 + sum w_j N_j + 1 + z sqrt(N2 + sum w_j^2 N_j + 1) < theta2 + sum w_j theta_j ).
# For fixed (w_j, theta_j) the miss is, between breakpoints in theta2, sum_others P(others) P(N2 <= K(others)),
# which decreases in theta2; so its sup over theta2 is the max over breakpoints (right-limits), enumerated here.
# A finite configuration near the best one found is then computed exactly (threshold method of R/02b).
# Run from the repository root:  Rscript R/02c_more_weights.R > output/02c_more_weights.txt 2>&1
# Base R only; under 1 minute.

ALPHA <- 0.05; Z <- qnorm(1 - ALPHA / 2)
# extra cells: vectors w, th (may be empty). Returns c(sup, theta2 at sup).
sup_limit_model <- function(w, th, n2max = 30, bmax = 12, pmin = 1e-13) {
  if (length(w) == 0) { grid <- matrix(0, 1, 0); p <- 1 } else {
    ranges <- lapply(th, function(t) 0:(qpois(1 - pmin, t) + 2))
    grid <- as.matrix(expand.grid(ranges))
    p <- apply(grid, 1, function(n) prod(dpois(n, th)))
    keep <- p > pmin; grid <- grid[keep, , drop = FALSE]; p <- p[keep]
  }
  d <- sum(w * th)
  s <- if (length(w)) drop(grid %*% w) else 0; q <- if (length(w)) drop(grid %*% w^2) else 0
  n2 <- 0:n2max
  G <- outer(n2, seq_along(p), function(a, j) a + s[j] + 1 + Z * sqrt(a + q[j] + 1))  # increasing in n2
  b <- as.vector(G) - d; b <- sort(unique(b[b > 0 & b <= bmax]))
  if (!length(b)) return(c(sup = 0, t2 = NA))
  miss <- numeric(length(b))
  for (j in seq_along(p)) {
    K <- findInterval(b + d + 1e-12, G[, j]) - 1
    miss <- miss + p[j] * ifelse(K >= 0, ppois(pmax(K, 0), b), 0)
  }
  c(sup = max(miss), t2 = b[which.max(miss)])
}

t_start <- proc.time()
cat(sprintf("two-weight limit sup exp(-(1+z)) = %.6f; limit model with no extra cell: %.6f (theta2 %.4f)\n",
            exp(-(1 + Z)), sup_limit_model(numeric(0), numeric(0))[1], sup_limit_model(numeric(0), numeric(0))[2]))

cat("\n== One extra cell (weight w, mean theta3); breakpoints theta2 <= 30 ==\n")
ws <- seq(0.05, 0.95, by = 0.05)
ths <- c(0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30)
S <- matrix(NA, length(ws), length(ths), dimnames = list(paste0("w=", ws), paste0("t3=", ths)))
for (i in seq_along(ws)) for (j in seq_along(ths)) S[i, j] <- sup_limit_model(ws[i], ths[j], n2max = 60, bmax = 30)[1]
cat("sup over theta2 of the miss (rows w, columns theta3):\n"); print(round(S, 4))
ij <- which(S == max(S), arr.ind = TRUE)[1, ]
cat(sprintf("max over the grid %.6f at w = %g, theta3 = %g; exceeds exp(-(1+z)): %s\n",
            max(S), ws[ij[1]], ths[ij[2]], max(S) > exp(-(1 + Z))))

cat("\n== Two extra cells (weights w < w', means theta3, theta4); breakpoints theta2 <= 15 ==\n")
best <- c(sup = 0)
for (w in list(c(0.2, 0.5), c(0.2, 0.8), c(0.5, 0.8), c(0.1, 0.9)))
  for (t3 in c(0.1, 0.3, 1, 3)) for (t4 in c(0.1, 0.3, 1, 3)) {
    s <- sup_limit_model(w, c(t3, t4), n2max = 40, bmax = 15)
    if (s[1] > best[1]) best <- c(s, w = w, th = c(t3, t4))
  }
cat(sprintf("grid (64 configurations): max %.6f (w = %g, %g; theta3 = %g, theta4 = %g; theta2 %.4f)\n",
            best[1], best[3], best[4], best[5], best[6], best[2]))
set.seed(20261203)
rbest <- c(sup = 0)
for (it in 1:2000) {
  w <- sort(runif(2, 0.05, 0.95)); th <- exp(runif(2, log(0.02), log(5)))
  s <- sup_limit_model(w, th, n2max = 40, bmax = 15)
  if (s[1] > rbest[1]) rbest <- c(s, w = w, th = th)
}
cat(sprintf("random search (2000 configurations, seed 20261203): max %.6f (w = %.3f, %.3f; theta3 = %.3f, theta4 = %.3f; theta2 %.4f)\n",
            rbest[1], rbest[3], rbest[4], rbest[5], rbest[6], rbest[2]))

cat("\n== Three extra cells (random search, 400 configurations, same seed stream); breakpoints theta2 <= 10 ==\n")
rbest3 <- c(sup = 0)
for (it in 1:400) {
  w <- sort(runif(3, 0.05, 0.95)); th <- exp(runif(3, log(0.02), log(2)))
  s <- sup_limit_model(w, th, n2max = 25, bmax = 10)
  if (s[1] > rbest3[1]) rbest3 <- c(s, w = w, th = th)
}
cat(sprintf("max %.6f (w = %s; theta = %s; theta2 %.4f)\n", rbest3[1],
            paste(sprintf("%.3f", rbest3[3:5]), collapse = ", "), paste(sprintf("%.3f", rbest3[6:8]), collapse = ", "), rbest3[2]))

# ---- Exact finite check: weights r, w, 1 -----------------------------------------------------------
cat("\n== Exact finite check (weights r, w, 1; threshold method on N1, enumeration of N2, N3) ==\n")
upper_limit <- function(y, v) qgamma(1 - ALPHA / 2, shape = (y + 1)^2 / (v + 1), scale = (v + 1) / (y + 1))
threshold_upper <- function(r, s, q, mu) {
  x <- pmax(0, mu - s)
  for (it in 1:5) x <- pmax(0, x + mu - upper_limit(x + s, r * x + q))
  N <- ceiling(x / r)
  repeat { bad <- upper_limit(r * N + s, r^2 * N + q) < mu; if (!any(bad)) break; N[bad] <- N[bad] + 1 }
  repeat { ok <- N > 0; ok[ok] <- upper_limit(r * (N[ok] - 1) + s[ok], r^2 * (N[ok] - 1) + q[ok]) >= mu
           if (!any(ok)) break; N[ok] <- N[ok] - 1 }
  N
}
miss_three <- function(r, c, w, t3, t2) {
  n <- expand.grid(n2 = 0:(qpois(1 - 1e-15, t2) + 10), n3 = 0:(qpois(1 - 1e-15, t3) + 10))
  p <- dpois(n$n2, t2) * dpois(n$n3, t3)
  s <- n$n2 + w * n$n3; q <- n$n2 + w^2 * n$n3
  sum(p * ppois(threshold_upper(r, s, q, c + t2 + w * t3) - 1, c / r))
}
w <- ws[ij[1]]; t3 <- ths[ij[2]]
for (rc in list(c(1e-7, 1e4), c(1e-6, 100), c(1e-4, 100))) {
  th2 <- seq(0.02, 8, by = 0.01)
  m3 <- vapply(th2, function(t2) miss_three(rc[1], rc[2], w, t3, t2), numeric(1))
  m2 <- vapply(th2, function(t2) miss_three(rc[1], rc[2], w, 0, t2), numeric(1))
  cat(sprintf("r = %g, c = %g: with the extra cell (w = %g, theta3 = %g) max miss on theta2 = 0.02..8 by 0.01 %.5f (theta2 %.2f); without it %.5f (theta2 %.2f)\n",
              rc[1], rc[2], w, t3, max(m3), th2[which.max(m3)], max(m2), th2[which.max(m2)]))
}
# cross-check of the limit-model code against the exact finite computation where the extra cell matters
lm <- sup_limit_model(0.5, 1, n2max = 60, bmax = 30)
th2 <- sort(c(seq(0.02, 15, by = 0.02), seq(lm[2] - 0.1, lm[2] + 0.1, by = 0.001)))
mf <- vapply(th2, function(t2) miss_three(1e-9, 1e5, 0.5, 1, t2), numeric(1))
cat(sprintf("w = 0.5, theta3 = 1: limit-model sup %.5f (theta2 %.4f); exact at r = 1e-9, c = 1e5 (r c = 1e-4), max over theta2 grid %.5f (theta2 %.3f)\n",
            lm[1], lm[2], max(mf), th2[which.max(mf)]))
cat(sprintf("\nelapsed %.0f s\n", (proc.time() - t_start)[3]))
