# Error-bounded verification of the moderate two-weight counterexample (Proposition 2 of the article).
# Supporting Information, Section S2.2.
#
# Configuration: Y = r N1 + N2 with r = 1/100, theta1 = 300 (c = r theta1 = 3), N1 ~ Poisson(theta1) and
# N2 ~ Poisson(theta2) independent. Upper limit U = p-quantile of the gamma law with mean y + 1 and variance
# v + 1, y = r n1 + n2, v = r^2 n1 + n2, p = 1 - alpha/2; mu = r theta1 + theta2 = E Y. Claims:
#   (a) alpha = 0.05, theta2 = 3.45 (mu = 6.45): P(U < mu) > 0.025, so the one-sided coverage of the 95%
#       upper limit is below 0.975;
#   (b) alpha = 0.01, theta2 = 4.35 (mu = 7.35): P(U < mu) > 0.01 = alpha, so the two-sided coverage of the 99%
#       interval is below 0.99 (and the one-sided coverage of the upper limit is below 0.995).
# Method (every lattice point of a window is decided separately; the monotone brackets of the proof of Proposition S2.1 are not
# used): at (n1, n2) the gamma law is b Gamma(a), a = (y + 1)^2/(v + 1), b = (v + 1)/(y + 1), and U < mu if
# and only if P(Gamma(a) <= x) > p, x = mu/b (the distribution function is continuous and strictly
# increasing). P(Gamma(a) <= x) decreases in a and increases in x, so a lower bound at (a_hi, x_lo) and an upper
# bound at (a_lo, x_hi) of the enclosures of a and x bound it (series (G), Lemma E2 of notes/error_bounds_R.tex). A point is a verified miss
# if the lower bound exceeds p, a verified non-miss if the upper bound is below p, and undecided otherwise.
# Lower bound of P(U < mu): sum over the verified misses of lower bounds of P(N1 = n1) P(N2 = n2).
# Upper bound: sum over the points that are not verified non-misses of upper bounds of the same products,
# plus P(N1 < window) + P(N1 > window) + P(N2 > window) (series (P)). Poisson probabilities: the enclosure of
# log p(n; lambda) (Lemma E2 of notes/error_bounds_R.tex) and the exponential of Lemma E3 of notes/error_bounds_R.tex; for N2 the bounds are taken over the two ends of
# the enclosure of theta2 (p(n; lambda) is monotone in lambda between integers). Sums of products follow
# Lemma E1 of notes/error_bounds_R.tex under its hypothesis (H) (no product is subnormal; checked).
# All decimal parameters are entered as quotients of integers. Printed bounds are rounded outwards.
# Assumption: (A1) (exp and log from basic operations, Lemma E3 of notes/error_bounds_R.tex). Known results: K4 (Section S1.1) (monotonicity of the gamma
# law in the shape), Lemmas E1, E2, E3 of notes/error_bounds_R.tex.
# Run from the repository root:  Rscript R/07e_rigor_moderate.R > output/07e_rigor_moderate.txt 2>&1
# Base R only. About 10 seconds.

source("R/07_rigor_lib.R")
t_start <- Sys.time()
cat(sprintf("assumptions: u = 2^-53; exp, log from basic operations (relative error <= 2^-47, used as eps_f = %g)\n", rig_eps_f))

r_iv <- iv_q(1, 100); th1 <- 300
n1_win <- 150:500; n2_win <- 0:40
cat(sprintf("configuration: r = 1/100, theta1 = %d; window n1 = %d..%d, n2 = %d..%d (%d lattice points)\n",
            th1, min(n1_win), max(n1_win), min(n2_win), max(n2_win), length(n1_win) * length(n2_win)))

# enclosures of the shape a and of x = mu/b at (n1, n2)
shape_x <- function(n1, n2, mu_iv) {
  Y1 <- iv_add(iv_add(iv_mul(r_iv, iv(n1)), iv(n2)), iv(1))
  V1 <- iv_add(iv_add(iv_mul(iv_mul(r_iv, r_iv), iv(n1)), iv(n2)), iv(1))
  list(a = iv_div(iv_mul(Y1, Y1), V1), x = iv_mul(mu_iv, iv_div(Y1, V1)))
}
# bounds of the Poisson probabilities: lambda an enclosure [lo, hi] containing no integer, or a point
pois_bounds <- function(n, lam_iv) {
  L1 <- rig_log_pmf(n, rep(lam_iv[1], length(n))); L2 <- rig_log_pmf(n, rep(lam_iv[2], length(n)))
  list(lo = pmin(rig_exp_dn(L1$lo), rig_exp_dn(L2$lo)), hi = pmax(rig_exp_up(L1$hi), rig_exp_up(L2$hi)))
}

run_claim <- function(label, a_num, a_den, th2_num, th2_den, thr_num, thr_den) {
  t0 <- Sys.time()
  th2 <- iv_q(th2_num, th2_den); mu_iv <- iv_add(iv_mul(r_iv, iv(th1)), th2)
  p_iv <- iv_sub(iv(1), iv_q(a_num, 2 * a_den)); thr <- iv_q(thr_num, thr_den)
  stopifnot(floor(th2[1]) == floor(th2[2]), floor(th2[1]) != th2[1])     # theta2's enclosure contains no integer
  cat(sprintf("\n== (%s) alpha = %g, theta2 = %g, mu = %g, p = %g ==\n", label, a_num / a_den, th2_num / th2_den,
              mu_iv[1], 1 - a_num / a_den / 2))
  np <- length(n1_win) * length(n2_win)
  cls <- integer(np); mg <- numeric(np); I1 <- integer(np); I2 <- integer(np); k <- 0
  for (n2 in n2_win) for (n1 in n1_win) {
    k <- k + 1; I1[k] <- n1; I2[k] <- n2
    sx <- shape_x(n1, n2, mu_iv)
    Plo <- rig_pgamma(sx$a[2], sx$x[1])[1]
    m_miss <- iv_sub(iv(Plo), iv(p_iv[2]))[1]
    if (m_miss > 0) { cls[k] <- 1L; mg[k] <- m_miss; next }              # verified: U < mu
    Phi <- rig_pgamma(sx$a[1], sx$x[2])[2]
    m_non <- iv_sub(iv(p_iv[1]), iv(Phi))[1]
    if (m_non > 0) { cls[k] <- 0L; mg[k] <- m_non } else { cls[k] <- 2L; mg[k] <- NA }   # 2: undecided
  }
  P1 <- pois_bounds(I1, iv(th1)); P2 <- pois_bounds(I2, th2)
  pr_lo <- P1$lo * P2$lo; pr_hi <- P1$hi * P2$hi                       # one rounding each
  stopifnot(all(pr_lo >= rig_pow2(-1022)))                              # Lemma E1 of notes/error_bounds_R.tex, hypothesis (H)
  miss <- cls == 1L; open_ <- cls != 0L
  lo <- rig_dn(sum(pr_lo[miss]), sum(miss))                             # Lemma E1 of notes/error_bounds_R.tex(b): gamma_{|M|}
  t1lo <- rig_plow_up(min(n1_win) - 1, th1); t1hi <- rig_pupp(max(n1_win) + 1, th1)$hi
  t2hi <- rig_pupp(max(n2_win) + 1, th2[2])$hi                         # increasing in theta2
  in_hi <- rig_up(sum(pr_hi[open_]), sum(open_))
  hi <- rig_up(in_hi + t1lo + t1hi + t2hi, 4)
  cat(sprintf("points: %d verified U < mu, %d verified U >= mu, %d undecided; smallest margin |P(G <= mu) - p| over the decided points >= %s (U < mu: >= %s)\n",
              sum(miss), sum(cls == 0L), sum(cls == 2L), rig_fdn(min(mg, na.rm = TRUE), 4, "e"), rig_fdn(min(mg[miss]), 4, "e")))
  cat(sprintf("outside the window: P(N1 <= %d) <= %s, P(N1 >= %d) <= %s, P(N2 >= %d) <= %s\n",
              min(n1_win) - 1, rig_fup(t1lo, 3, "e"), max(n1_win) + 1, rig_fup(t1hi, 3, "e"), max(n2_win) + 1, rig_fup(t2hi, 3, "e")))
  cat(sprintf("P(U < mu) in %s; one-sided coverage of the upper limit in %s\n", rig_fiv(c(lo, hi), 10),
              rig_fiv(iv_sub(iv(1), iv(lo, hi)), 10)))
  ok <- lo > thr[2]
  cat(sprintf("lower bound of P(U < mu) - %g >= %s\n", thr_num / thr_den, rig_fdn(iv_sub(iv(lo), thr)[1], 4, "e")))
  # check (not part of the proof): floating-point sums with qgamma and dpois over a wide range
  alpha <- a_num / a_den; t2 <- th2_num / th2_den; mu <- 3 + t2
  g <- expand.grid(n1 = 0:1000, n2 = 0:80); y <- g$n1 / 100 + g$n2; v <- g$n1 / 10000 + g$n2
  pr <- dpois(g$n1, th1) * dpois(g$n2, t2)
  U <- qgamma(1 - alpha / 2, shape = (y + 1)^2 / (v + 1), scale = (v + 1) / (y + 1))
  L <- numeric(length(y)); pos <- y > 0
  L[pos] <- qgamma(alpha / 2, shape = y[pos]^2 / v[pos], scale = v[pos] / y[pos])
  eu <- sum(pr[U < mu]); el <- sum(pr[L > mu])
  cat(sprintf("   check (qgamma, dpois): upper error %.10f, lower error %.7f, two-sided coverage %.7f; elapsed %.1f s\n",
              eu, el, 1 - eu - el, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  cat(sprintf("RESULT (%s): %s\n", label, if (ok) "verified" else "NOT verified"))
}
run_claim("a", 5, 100, 345, 100, 25, 1000)
run_claim("b", 1, 100, 435, 100, 1, 100)
cat(sprintf("\nelapsed %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
