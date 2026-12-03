# Dependence on the level alpha: exact sup over theta2 of the upper-limit miss for Y = r N1 + N2
# (weights r and 1) on a grid of (r, c = r theta1), at alpha = 0.10, 0.05, 0.01, 0.001
# (Supporting Information). Same theta2 search as R/02b_finite_exact.R (six refined local maxima).
# Difference from R/02b: at alpha <= 0.01 the upper limit is NOT increasing in N1 for small N2 -- it first
# decreases in x = r N1 (printed below) -- so the miss set {N1 : U < mu} is an integer interval
# [N_lo, N_hi) rather than {N1 < N_hi}. The code locates the minimum x_min(n) of U in x for each n
# (unimodality checked on a grid) and finds N_lo on the decreasing branch and N_hi on the increasing branch.
# Run from the repository root, one level set per run (outputs are separate files):
#   Rscript R/02d_levels_map.R 0.1,0.05 > output/02d_levels_map_a010_005.txt 2>&1
#   Rscript R/02d_levels_map.R 0.01     > output/02d_levels_map_a001.txt 2>&1
#   Rscript R/02d_levels_map.R 0.001    > output/02d_levels_map_a0001.txt 2>&1
# (run times are printed at the end of each output; each is under 15 minutes)
# Base R only.

args <- commandArgs(trailingOnly = TRUE)
levels <- if (length(args)) as.numeric(strsplit(args[1], ",")[[1]]) else c(0.10, 0.05, 0.01, 0.001)

upper_limit <- function(y, v, alpha)
  qgamma(1 - alpha / 2, shape = (y + 1)^2 / (v + 1), scale = (v + 1) / (y + 1))
u_of_x <- function(x, n, r, alpha) upper_limit(x + n, r * x + n, alpha)   # U as a function of x = r N1
# smallest integer N >= N0 with U(N) >= mu, assuming U increasing on N >= N0 (vectorized)
threshold_increasing <- function(r, n, mu, alpha, N0 = 0) {
  x <- pmax(r * N0, mu - n)
  for (it in 1:8) {                                   # Newton steps on x (derivative by a finite difference)
    u <- u_of_x(x, n, r, alpha); d <- (u_of_x(x + 1e-5, n, r, alpha) - u) / 1e-5
    x <- pmax(r * N0, x + (mu - u) / pmax(d, 0.05))
  }
  N <- pmax(N0, ceiling(x / r))
  repeat { bad <- u_of_x(r * N, n, r, alpha) < mu; if (!any(bad)) break; N[bad] <- N[bad] + 1 }
  repeat { ok <- N > N0; ok[ok] <- u_of_x(r * (N[ok] - 1), n[ok], r, alpha) >= mu
           if (!any(ok)) break; N[ok] <- N[ok] - 1 }
  N
}
# scalar version by integer bisection (U increasing on N >= N0; used next to the minimum, where U' ~ 0
# makes the fixed-point step of threshold_increasing slow)
threshold_bisect <- function(r, k, mu, alpha, N0) {
  if (u_of_x(r * N0, k, r, alpha) >= mu) return(N0)
  a <- N0; step <- max(1, ceiling(1 / r))
  b <- N0 + step; while (u_of_x(r * b, k, r, alpha) < mu) { a <- b; step <- 2 * step; b <- N0 + step }
  while (b - a > 1) { m <- a + (b - a) %/% 2; if (u_of_x(r * m, k, r, alpha) >= mu) b <- m else a <- m }
  b
}
# minimum of U in x on [0, 3] for each n (0 if U increases from x = 0 or the drop is below 1e-9;
# only n <= 10 are examined: on the grid check below the decrease occurs for n <= 2 only)
x_min_of <- function(n, r, alpha) vapply(n, function(k) {
  if (k > 10) return(0)
  o <- optimize(u_of_x, c(0, 3), n = k, r = r, alpha = alpha, tol = 1e-10)
  if (u_of_x(0, k, r, alpha) - o$objective > 1e-9) o$minimum else 0
}, numeric(1))
miss_upper <- function(t2, r, t1, alpha, xm) {
  n <- 0:(qpois(1 - 1e-15, t2) + 10); mu <- r * t1 + t2
  xmn <- xm[pmin(n + 1, length(xm))]
  mono <- xmn == 0
  out <- numeric(length(n))
  if (any(mono)) out[mono] <- ppois(threshold_increasing(r, n[mono], mu, alpha) - 1, t1)
  for (i in which(!mono)) {
    k <- n[i]; Nf <- floor(xmn[i] / r)
    if (u_of_x(r * (Nf + 1), k, r, alpha) >= mu && u_of_x(r * Nf, k, r, alpha) >= mu) next   # min over integers >= mu
    # N_lo: smallest N in [0, Nf] with U < mu (U decreasing there), else Nf + 1
    if (u_of_x(0, k, r, alpha) < mu) lo <- 0 else if (u_of_x(r * Nf, k, r, alpha) >= mu) lo <- Nf + 1 else {
      a <- 0; b <- Nf                                   # U(a) >= mu > U(b)
      while (b - a > 1) { m <- (a + b) %/% 2; if (u_of_x(r * m, k, r, alpha) >= mu) a <- m else b <- m }
      lo <- b
    }
    hi <- threshold_bisect(r, k, mu, alpha, N0 = Nf + 1)
    out[i] <- ppois(hi - 1, t1) - ppois(lo - 1, t1)
  }
  sum(dpois(n, t2) * out)
}
sup_upper <- function(r, t1, alpha) {
  xm <- x_min_of(0:200, r, alpha)
  grid <- c(seq(0.02, 60, by = 0.02), exp(seq(log(60), log(max(60, min(3 * r * t1, 1e4))), length.out = 81))[-1])
  m <- vapply(grid, miss_upper, numeric(1), r = r, t1 = t1, alpha = alpha, xm = xm)
  loc <- which(m >= c(-Inf, m[-length(m)]) & m >= c(m[-1], -Inf))
  loc <- head(loc[order(-m[loc])], 6)
  best <- c(m = max(m), t2 = grid[which.max(m)])
  for (j in loc) {
    fine <- seq(max(0.0005, grid[j] - 0.03), grid[j] + 0.03, by = 0.0005)
    mf <- vapply(fine, miss_upper, numeric(1), r = r, t1 = t1, alpha = alpha, xm = xm)
    if (max(mf) > best["m"]) best <- c(m = max(mf), t2 = fine[which.max(mf)])
  }
  best
}
h_c <- function(K, c, alpha) qgamma(1 - alpha / 2, shape = (c + K + 1)^2 / (K + 1), scale = (K + 1) / (c + K + 1)) - c

t_start <- proc.time()
rs <- c(1e-6, 1e-4, 1e-3, 0.01, 0.03, 0.05, 0.067, 0.1, 0.2, 0.3)
cs <- c(0.1, 0.3, 1, 3, 10, 30, 100, 1000)
for (alpha in levels) {
  cat(sprintf("\n== alpha = %g (nominal one-sided miss %g) ==\n", alpha, alpha / 2))
  # where U decreases in x = r N1, and unimodality on a grid
  xg <- seq(0, 30, by = 0.001)
  for (r in c(0, 0.01, 0.1, 0.3)) {
    info <- vapply(0:5, function(k) { u <- u_of_x(xg, k, r, alpha); d <- sign(diff(u)); d <- d[d != 0]
      sprintf("n=%d: %s", k, if (all(d > 0)) "increasing" else sprintf("decreasing to x=%.3f (drop %.4f), sign changes %d",
              xg[which.min(u)], u[1] - min(u), sum(diff(d) != 0))) }, character(1))
    cat(sprintf("U in x = r N1 on [0, 30] (step 0.001), r = %g: %s\n", r, paste(info, collapse = "; ")))
  }
  # brute-force check of the miss (double sum, N1 window mean -/+ 12 SD -/+ 30)
  brute <- function(r, t1, t2) {
    n1 <- max(0, floor(t1 - 12 * sqrt(t1) - 30)):ceiling(t1 + 12 * sqrt(t1) + 30); n2 <- 0:(qpois(1 - 1e-15, t2) + 10)
    U <- outer(r * n1, n2, function(a, b) upper_limit(a + b, r * a + b, alpha))
    sum(outer(dpois(n1, t1), dpois(n2, t2))[U < r * t1 + t2])
  }
  dmax <- 0
  for (cf in list(c(0.067, 1), c(0.01, 0.1), c(1e-3, 0.3), c(1e-4, 0.1), c(0.1, 3), c(0.3, 10))) {
    xm <- x_min_of(0:200, cf[1], alpha)
    for (t2 in c(2.5, 3.5, 4.5, 5.14, 5.3, 6, 7.5, 12))
      dmax <- max(dmax, abs(miss_upper(t2, cf[1], cf[2] / cf[1], alpha, xm) - brute(cf[1], cf[2] / cf[1], t2)))
  }
  cat(sprintf("max |method - brute force| over 6 (r, c) x 8 theta2: %.1e\n", dmax))
  if (alpha == 0.05) cat("check against R/02b (r = 1e-4, c = 100):", sprintf("%.5f", sup_upper(1e-4, 1e6, 0.05)["m"]), "(02b: 0.04098)\n")
  rr <- if (alpha == 0.05) c(0.05, 0.067, 0.2) else rs   # alpha = 0.05: only the r values not in R/02b
  res <- arg <- matrix(NA, length(rr), length(cs), dimnames = list(paste0("r=", rr), paste0("c=", cs)))
  for (i in seq_along(rr)) for (j in seq_along(cs)) {
    s <- sup_upper(rr[i], cs[j] / rr[i], alpha); res[i, j] <- s["m"]; arg[i, j] <- s["t2"]
  }
  cat("sup upper miss / (alpha/2) (rows r, columns c):\n"); print(round(res / (alpha / 2), 4))
  cat("theta2 at the sup:\n"); print(round(arg, 2))
  cat("below nominal (sup > alpha/2):\n"); print(ifelse(res > alpha / 2, "below", "-"), quote = FALSE)
  K <- 0:400
  cat("c-limit (r -> 0) sup / (alpha/2) for the same c:",
      sprintf("%.4f", vapply(cs, function(c) max(ppois(K, h_c(K, c, alpha))), numeric(1)) / (alpha / 2)),
      "; h_c increasing in n (K <= 400) for all these c:", all(vapply(cs, function(c) all(diff(h_c(K, c, alpha)) > 0), logical(1))), "\n")
  cat(sprintf("elapsed so far %.0f s\n", (proc.time() - t_start)[3]))
}
