# Limit characterization of the Fay-Feuer gamma limits for Y = r N1 + N2 (weights r and 1, w_M = 1)
# in the regime r -> 0, c = r theta1 -> infinity, r c -> 0 (Supporting Information).
# In this limit, U - c -> N2 + k + z sqrt(N2 + k^2) and L - c -> N2 - z sqrt(N2), so the one-sided
# miss probabilities become functions of theta2 alone (closed forms below). The script also covers the
# two intermediate limits: r -> 0 at fixed c (skewness kept, "c-limit") and c -> infinity at fixed
# r c = tau^2 ("tau-limit").
# Run from the repository root:  Rscript R/02a_limit_two_weight.R > output/02a_limit_two_weight.txt 2>&1
# Base R only; a few seconds.

z_of <- function(alpha) qnorm(1 - alpha / 2)

# ---- 1. Upper limit, full limit (c -> inf, r c -> 0), increment k --------------------------------
# g_k(n) = n + k + z sqrt(n + k^2); miss F_U(theta2) = P(g_k(N) < theta2), N ~ Poisson(theta2).
# g_k is increasing in n, so on (g_k(K), g_k(K+1)] F_U = P(N <= K), decreasing in theta2; hence
# sup F_U = max_K P(Poisson(g_k(K)) <= K) (approached as theta2 decreases to g_k(K)).
g_k <- function(n, z, k = 1) n + k + z * sqrt(n + k^2)
peaks_upper <- function(alpha, k = 1, Kmax = 1e5) {
  z <- z_of(alpha); K <- 0:Kmax
  ppois(K, g_k(K, z, k))
}
miss_upper_limit <- function(t2, alpha, k = 1) {
  z <- z_of(alpha); n <- 0:(ceiling(t2 + 20 * sqrt(t2) + 40))
  sum(dpois(n, t2)[g_k(n, z, k) < t2])
}
miss_lower_limit <- function(t2, alpha) {
  z <- z_of(alpha); n <- 0:(ceiling(t2 + 20 * sqrt(t2) + 40))
  sum(dpois(n, t2)[n - z * sqrt(n) > t2])
}

cat("== 1. Upper limit in the full limit (k = 1): sup over theta2 of the miss probability ==\n")
cat("alpha   z        1+z      -log(a/2)  K=0 peak exp(-(1+z))  sup      argmax K  theta2 at sup  sup/(a/2)\n")
for (alpha in c(0.3, 0.25, 0.2, 0.1, 0.05, 0.01, 0.001)) {
  z <- z_of(alpha); p <- peaks_upper(alpha)
  j <- which.max(p)
  cat(sprintf("%-7g %.5f  %.5f  %.5f    %.6f              %.6f %-9d %.5f        %.4f\n",
              alpha, z, 1 + z, -log(alpha / 2), exp(-(1 + z)), p[j], j - 1, g_k(j - 1, z), p[j] / (alpha / 2)))
}
p05 <- peaks_upper(0.05, Kmax = 10)
cat("alpha = 0.05, peaks P(Poisson(g(K)) <= K) for K = 0..6:", sprintf("%.6f", p05[1:7]), "\n")
cat("alpha = 0.05, peak positions g(K), K = 0..6:", sprintf("%.4f", g_k(0:6, z_of(0.05))), "\n")
cat("alpha = 0.05, check that the peaks decrease in K for K <= 1e5:", all(diff(peaks_upper(0.05)) < 0), "\n")

a0 <- uniroot(function(a) 1 + z_of(a) + log(a / 2), c(0.05, 0.5), tol = 1e-12)$root
cat(sprintf("alpha solving 1 + z = -log(alpha/2): %.5f (the K = 0 peak exceeds alpha/2 iff alpha < this)\n", a0))
as <- seq(0.001, 0.300, by = 0.001)
arg0 <- vapply(as, function(a) which.max(peaks_upper(a, Kmax = 2000)) == 1, logical(1))
cat(sprintf("largest alpha on the grid 0.001..0.300 (step 0.001) where the K = 0 peak is the sup (K <= 2000): %.3f\n",
            max(as[arg0 & cumprod(arg0) == 1])))
cat(sprintf("z = 1 at alpha = 2(1 - Phi(1)) = %.5f\n", 2 * (1 - pnorm(1))))
cat("alpha   sup over K<=1e5 minus alpha/2   argmax K   (positive = below nominal somewhere)\n")
for (alpha in c(0.25, 0.30, 0.31, 0.32, 0.33, 0.35, 0.40, 0.50)) {
  p <- peaks_upper(alpha); j <- which.max(p)
  cat(sprintf("%-7g %+.3e                       %d\n", alpha, p[j] - alpha / 2, j - 1))
}

# Large-K behaviour of the peaks (normal approximation with continuity and skewness corrections,
# a heuristic): P(Poisson(g_k(K)) <= K) ~ alpha/2 + phi(z) (z^2/3 + 2/3 - k) / sqrt(K + 1).
cat("\nlarge-K check of the peak expansion, sqrt(K+1) * (peak - alpha/2) vs phi(z)(z^2/3 + 2/3 - k):\n")
for (alpha in c(0.05, 0.01)) for (k in c(1, 1.5)) {
  z <- z_of(alpha); K <- c(1e2, 1e3, 1e4, 1e5, 1e6)
  v <- sqrt(K + 1) * (ppois(K, g_k(K, z, k)) - alpha / 2)
  cat(sprintf("alpha = %g, k = %g: %s   predicted %.5f\n", alpha, k,
              paste(sprintf("K=%g: %.5f", K, v), collapse = "  "), dnorm(z) * (z^2 / 3 + 2 / 3 - k)))
}

cat("\nfraction of theta2 in [0.5, 12] (grid step 0.001) where the limit miss exceeds alpha/2 (alpha = 0.05):",
    sprintf("%.3f", mean(vapply(seq(0.5, 12, by = 0.001), miss_upper_limit, numeric(1), alpha = 0.05) > 0.025)), "\n")

# ---- 2. Lower limit and two-sided coverage in the full limit -------------------------------------
# L - c -> h(N2) = N2 - z sqrt(N2); lower miss F_L(theta2) = P(h(N) > theta2). For theta2 > 0 the set
# {n : h(n) > theta2} is {n >= m} (h <= 0 for n <= z^2 and h increases for n >= z^2/4). Between consecutive
# breakpoints (the g(K) and h(m)), F_U = P(N <= K) and F_L = P(N >= m) with m >= K + 2, so
# d(F_U + F_L)/d theta2 = p(m-1) - p(K) changes sign at most once, from - to +: the sup of the two-sided miss
# is attained at a breakpoint (right-limit at g(K), left-limit at h(m)). These are enumerated below.
two_sided_endpoints <- function(alpha, Nmax = 30000) {
  z <- z_of(alpha); n <- 0:Nmax
  gv <- g_k(n, z); n0 <- ceiling(z^2 / 4); hn <- n[n >= n0]; hv <- hn - z * sqrt(hn)
  cand <- c(gv, hv[hv > 0]); right <- c(rep(TRUE, length(gv)), rep(FALSE, sum(hv > 0)))
  keep <- cand < 0.8 * Nmax; cand <- cand[keep]; right <- right[keep]
  K <- ifelse(right, findInterval(cand, gv), findInterval(cand, gv, left.open = TRUE)) - 1
  pu <- ifelse(K >= 0, ppois(pmax(K, 0), cand), 0)
  # index of the first h > t (right-limit) or h >= t (left-limit): m = hn[idx]
  idx <- ifelse(right, findInterval(cand, hv), findInterval(cand, hv, left.open = TRUE)) + 1
  pl <- ppois(hn[idx] - 1, cand, lower.tail = FALSE)
  data.frame(t = cand, pu = pu, pl = pl, cov = 1 - pu - pl)
}
cat("\n== 2. Lower limit and two-sided coverage in the full limit (k = 1), breakpoints up to theta2 = 24000 ==\n")
cat("alpha   sup lower miss (theta2)     inf two-sided coverage (theta2; upper miss, lower miss)\n")
for (alpha in c(0.1, 0.05, 0.01, 0.001)) {
  d <- two_sided_endpoints(alpha)
  jl <- which.max(d$pl); j2 <- which.min(d$cov)
  cat(sprintf("%-7g %.6f (%.1f)          %.6f (%.4f; %.6f, %.6f)\n", alpha, d$pl[jl], d$t[jl],
              d$cov[j2], d$t[j2], d$pu[j2], d$pl[j2]))
}
cat("two-sided coverage by theta2 range (min over breakpoints; share of breakpoints below 1 - alpha):\n")
for (alpha in c(0.1, 0.05)) {
  d <- two_sided_endpoints(alpha)
  for (rg in list(c(0, 10), c(10, 30), c(30, 100), c(100, 300), c(300, 1000), c(1000, 3000), c(3000, 10000), c(10000, 24000))) {
    s <- d[d$t > rg[1] & d$t <= rg[2], ]; j <- which.min(s$cov)
    cat(sprintf("   alpha = %g, theta2 in (%g, %g]: min %.6f at %.3f (upper %.5f, lower %.5f); share below %.3f\n",
                alpha, rg[1], rg[2], s$cov[j], s$t[j], s$pu[j], s$pl[j], mean(s$cov < 1 - alpha)))
  }
}

# ---- 3. General increment k (upper limit uses mean y + k, variance v + k^2) ----------------------
cat("\n== 3. Increment k in the full limit ==\n")
cat("k0 = -log(alpha/2)/(1+z) makes the K = 0 peak equal alpha/2; k_as = (z^2 + 2)/3 makes the large-K term vanish\n")
for (alpha in c(0.1, 0.05, 0.01, 0.001)) {
  z <- z_of(alpha); k0 <- -log(alpha / 2) / (1 + z); kas <- (z^2 + 2) / 3
  cat(sprintf("alpha = %g: k0 = %.4f, k_as = %.4f\n", alpha, k0, kas))
  for (k in c(1, k0, kas - 0.05, kas - 0.02, kas, kas + 0.02)) {
    p <- peaks_upper(alpha, k, Kmax = 1e5); j <- which.max(p)
    cat(sprintf("   k = %.4f: max over K <= 1e5 of the peak %.6f (ratio to alpha/2 %.4f) at K = %d\n",
                k, p[j], p[j] / (alpha / 2), j - 1))
  }
  for (Kmax in c(1e3, 1e4, 1e5)) {
    f <- function(k) max(peaks_upper(alpha, k, Kmax)) - alpha / 2
    ks <- uniroot(f, c(k0 - 0.01 * (f(k0 - 0.01) > 0), kas + 0.2), tol = 1e-6)$root
    cat(sprintf("   smallest k with all peaks K <= %g at or below alpha/2: %.4f\n", Kmax, ks))
  }
}

# ---- 4. c-limit: r -> 0 at fixed c (r c -> 0, gamma skewness kept) -------------------------------
# U - c -> h_c(N2) = Q_{1-a/2}(gamma with mean c + N2 + 1, variance N2 + 1) - c.
cat("\n== 4. c-limit (r -> 0 at fixed c), alpha = 0.05 ==\n")
h_c <- function(n, c, alpha = 0.05, k = 1)
  qgamma(1 - alpha / 2, shape = (c + n + k)^2 / (n + k^2), scale = (n + k^2) / (c + n + k)) - c
K <- 0:400; garwood <- qgamma(0.975, K + 1)
cat("c        sup miss  argmax K  theta2 at sup  h_c(0)    h_c increasing in n  h_c(K) < Garwood(K), K<=400\n")
for (c in c(0.01, 0.1, 0.3, 1, 3, 10, 30, 100, 1000, 1e4, 1e6)) {
  h <- h_c(K, c); p <- ppois(K, h); j <- which.max(p)
  cat(sprintf("%-8g %.6f  %-8d  %.4f         %.4f    %-19s  %s\n", c, p[j], j - 1, h[j], h[1],
              all(diff(h) > 0), all(h < garwood)))
}
cs <- 10^seq(-3, 6, by = 0.05)
M <- vapply(cs, function(c) h_c(0:50, c), numeric(51))
cat("h_c(n) decreasing in c for n = 0..50 on c = 10^(-3..6 by 0.05):", all(apply(M, 1, diff) < 0), "\n")

# ---- 5. tau-limit: c -> infinity at fixed r c = tau^2 --------------------------------------------
# r N1 - c -> tau Z (Z standard normal), v -> N2 + tau^2: miss = sum_n p(n) Phi((t2 - n - 1 - z sqrt(n + 1 + tau^2))/tau).
cat("\n== 5. tau-limit (c -> infinity at fixed r c = tau^2), alpha = 0.05 ==\n")
miss_tau <- function(t2, tau, alpha = 0.05, k = 1) {
  z <- z_of(alpha); n <- 0:(ceiling(t2 + 20 * sqrt(t2) + 40))
  sum(dpois(n, t2) * pnorm((t2 - n - k - z * sqrt(n + k^2 + tau^2)) / tau))
}
th_tau <- c(seq(0.5, 60, by = 0.005), seq(60.1, 400, by = 0.1))
cat("tau^2    sup miss (grid)  theta2 at sup   (theta2 grid 0.5..60 by 0.005, 60..400 by 0.1, then optimize)\n")
for (tau2 in c(1e-4, 1e-3, 0.01, 0.03, 0.1, 0.3, 0.5, 1, 2, 5)) {
  tau <- sqrt(tau2)
  m <- vapply(th_tau, miss_tau, numeric(1), tau = tau)
  j <- which.max(m)
  o <- optimize(miss_tau, c(th_tau[max(1, j - 1)], th_tau[min(length(th_tau), j + 1)]), tau = tau, maximum = TRUE)
  cat(sprintf("%-8g %.6f         %.4f\n", tau2, max(m[j], o$objective), ifelse(o$objective > m[j], o$maximum, th_tau[j])))
}
cat("large theta2 in the tau-limit: sqrt(theta2) (miss - 0.025) vs phi(z)(z^2/3 + 1/6 - 1) =",
    sprintf("%.5f", dnorm(z_of(0.05)) * (z_of(0.05)^2 / 3 + 1 / 6 - 1)), "\n")
for (tau2 in c(0.5, 2)) for (t2 in c(1e3, 1e4, 1e5))
  cat(sprintf("   tau^2 = %g, theta2 = %g: %.5f\n", tau2, t2, sqrt(t2) * (miss_tau(t2, sqrt(tau2)) - 0.025)))
