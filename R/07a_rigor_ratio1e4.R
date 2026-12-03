# Error-bounded verification of the finite counterexample (ratio 1e4:1 configuration, Proposition S2.1;
# Supporting Information, Section S2.2).
#
# Configuration: Y = r N1 + N2, r = 1e-4, theta1 = 1e6, theta2 = 3.15, alpha = 0.05, mu = 103.15, p = 0.975.
# U(n1, n2) = Q_p of the gamma law with shape a = m^2/s^2 and scale b = s^2/m, m = r n1 + n2 + 1,
# s^2 = r^2 n1 + n2 + 1. "Miss" means U < mu, i.e. P(Gamma(a) <= mu/b) > p.
# For fixed n2 and 0 < r < 1, a is increasing and b is decreasing in n1 (the bracket argument in the proof of Proposition S2.1), and the
# gamma law increases stochastically in the shape and in the scale. Hence on an interval n1 in [n_j, n_k]:
#   P(Gamma(a(n1)) <= mu/b(n1)) >= P(Gamma(a(n_k)) <= mu/b(n_j))   (used to show a miss)
#   P(Gamma(a(n1)) <= mu/b(n1)) <= P(Gamma(a(n_j)) <= mu/b(n_k))   (used to show no miss)
# Parts:
#   (1) Proposition S2.1, lower bound: miss for every integer n1 in [0, theta1 + 1600] (N2 = 0), with 42 brackets;
#       lower bound e^{-3.15} (1 - theta1/(theta1 + 1600^2)) (Cantelli's inequality).
#   (2) Proposition S2.1, enclosure: miss for n1 in [theta1 + 1601, 1001708] (N2 = 0); no miss for n1 in [1001709, 1009025]
#       (N2 = 0) and for n1 in W = [990975, 1009025], 1 <= N2 <= 80; then
#       P(miss) in [e^{-3.15} P(N1 <= 1001708), same + P(N1 <= 990974) + P(N1 >= 1009026) + P(N2 >= 81)].
#   (3) the same enclosure without deciding the two boundary points n1 = 1001708, 1001709 (fallback).
# Probabilities: R/07_rigor_lib.R (no ppois/pgamma/qgamma in the bounds; pgamma/qgamma/ppois appear only in
# lines marked "check").
# Remaining assumption: (A1) IEEE 754 round-to-nearest for + - * / sqrt (exp, log, log1p are implemented
# from these operations, Lemma E3 of notes/error_bounds_R.tex; the error analysis uses eps_f = 1e-12 >= their proved error 2^-47).
# The decimal parameters r = 1e-4, mu = 103.15, p = 0.975 and theta2 = 3.15 are entered as quotients of
# integers and enclosed (iv_q); theta1 = 1000000 is an integer. Every printed bound and enclosure is rounded
# outwards (rig_fdn, rig_fup). Known results: K4 (Section S1.1) (stochastic order of the gamma law), Lemmas E1-E3 of notes/error_bounds_R.tex,
# Cantelli's inequality only for the lower bound of Proposition S2.1.
# Run from the repository root:  Rscript R/07a_rigor_ratio1e4.R > output/07a_rigor_ratio1e4.txt 2>&1
# Base R only. Under 1 second.

source("R/07_rigor_lib.R")
t_start <- Sys.time()
cat(sprintf("assumptions: u = 2^-53; exp, log, log1p from basic operations with relative error <= 2^-47, used as eps_f = %g\n", rig_eps_f))
st <- rig_selftest_elementary(); rig_selftest_fmt()   # the printing test stops on failure and prints nothing
cat(sprintf("   check: rig_exp, rig_log1p, rig_log against R's exp, log1p, log (60000 points each): max relative difference %.1e, %.1e, %.1e\n",
            st["exp"], st["log1p"], st["log"]))

r_iv <- iv_q(1, 10000); mu_iv <- iv_q(10315, 100)
p_iv <- iv_q(975, 1000); th2_iv <- iv_q(315, 100)
# enclosures of the shape a and of x = mu/b at (n1, n2)
shape_x <- function(n1, n2) {
  m <- iv_add(iv_mul(r_iv, iv(n1)), iv(n2 + 1))
  s2 <- iv_add(iv_mul(iv_mul(r_iv, r_iv), iv(n1)), iv(n2 + 1))
  list(a = iv_div(iv_mul(m, m), s2), x = iv_mul(mu_iv, iv_div(m, s2)))
}
# Cover the integers n_from..n_to by brackets [n, n2]; side = "miss": lower bound of P(G <= x) > p + need;
# side = "nomiss": upper bound of P(G <= x) < p - need. Returns the number of brackets and the smallest margin.
cover <- function(n_from, n_to, n2, side, need = 0, h0 = 1000) {
  n <- n_from; h <- h0; nbr <- 0; minm <- Inf
  while (n <= n_to) {
    repeat {
      nk <- min(n + h, n_to)
      if (side == "miss") {
        a <- shape_x(nk, n2)$a[2]; x <- shape_x(n, n2)$x[1]
        mg <- iv_sub(iv(rig_pgamma(a, x)[1]), iv(p_iv[2]))[1]       # lower bound of the margin
      } else {
        a <- shape_x(n, n2)$a[1]; x <- shape_x(nk, n2)$x[2]
        mg <- iv_sub(iv(p_iv[1]), iv(rig_pgamma(a, x)[2]))[1]
      }
      if (mg > need) break
      if (h == 0) stop(sprintf("bracket failed at n1 = %d, n2 = %d (%s)", n, n2, side))
      h <- floor(h / 2)
    }
    nbr <- nbr + 1; minm <- min(minm, mg); n <- nk + 1; h <- max(1, ceiling(h * 1.5))
  }
  c(brackets = nbr, min_margin = minm)
}

cat("\n== (1) ratio 1e4:1 configuration, lower bound: U(n1, 0) < mu for every integer n1 = 0..theta1 + 1600 ==\n")
c1 <- cover(0, 1001600, 0, "miss", need = 5e-4)
cat(sprintf("brackets: %d; smallest margin (lower bound of P(G <= mu) - 0.975 over the brackets): %s (> 0 suffices; brackets were chosen with margin > 5e-4)\n",
            c1["brackets"], rig_fdn(c1["min_margin"], 4, "e")))
sx <- shape_x(1001600, 0)
encl_pt <- function(sx) iv_sub(iv(rig_pgamma(sx$a[2], sx$x[1])[1], rig_pgamma(sx$a[1], sx$x[2])[2]), p_iv)   # P(G <= mu) - 0.975
cat(sprintf("   check: at n1 = 1001600 the enclosure of P(G <= mu) - 0.975 is %s; pgamma gives %.5e\n",
            rig_fiv(encl_pt(sx), 5, "e"),
            pgamma(103.15 * (1e-4 * 1001600 + 1) / (1e-8 * 1001600 + 1), (1e-4 * 1001600 + 1) * (1e-4 * 1001600 + 1) / (1e-8 * 1001600 + 1)) - 0.975))
e315 <- iv_exp(iv_neg(th2_iv))
cant <- iv_div(iv(1000000), iv_add(iv(1000000), iv(1600 * 1600)))
lb <- iv_mul(e315, iv_sub(iv(1), cant))
cat(sprintf("P(N2 = 0) = e^-3.15 in %s; Cantelli P(N1 > theta1 + 1600) <= %s\n", rig_fiv(e315, 10), rig_fup(cant[2], 10)))
cat(sprintf("lower bound of P(U < mu): %s (> 0.025); one-sided coverage <= %s\n", rig_fdn(lb[1], 7), rig_fup(iv_sub(iv(1), lb)[2], 7)))

cat("\n== (2) ratio 1e4:1 configuration, enclosure: the miss set inside the window, and the enclosure of P(U < mu) ==\n")
c2 <- cover(1001601, 1001708, 0, "miss", need = 0, h0 = 16)
cat(sprintf("N2 = 0, n1 = 1001601..1001708: miss at every n1 (%d brackets, smallest margin %s)\n", c2["brackets"], rig_fdn(c2["min_margin"], 4, "e")))
c3 <- cover(1001709, 1009025, 0, "nomiss", need = 0, h0 = 16)
cat(sprintf("N2 = 0, n1 = 1001709..1009025: no miss at any n1 (%d brackets, smallest margin %s)\n", c3["brackets"], rig_fdn(c3["min_margin"], 4, "e")))
nb <- 0; mm <- Inf
for (n2 in 1:80) { cc <- cover(990975, 1009025, n2, "nomiss", need = 0, h0 = 20000); nb <- nb + cc["brackets"]; mm <- min(mm, cc["min_margin"]) }
cat(sprintf("N2 = 1..80, n1 = 990975..1009025: no miss (%d brackets in total, smallest margin %s)\n", nb, rig_fdn(mm, 4, "e")))
cat("pointwise enclosures of P(G <= mu) - 0.975 near the boundary (check column: pgamma):\n")
for (n1 in 1001706:1001711) {
  en <- encl_pt(shape_x(n1, 0))
  m <- 1e-4 * n1 + 1; s2 <- 1e-8 * n1 + 1
  sg <- function(s) if (substr(s, 1, 1) == "-") s else paste0("+", s)
  cat(sprintf("   n1 = %d: [%s, %s]   check pgamma %+.4e, qgamma U - mu %+.4e\n", n1, sg(rig_fdn(en[1], 4, "e")), sg(rig_fup(en[2], 4, "e")),
              pgamma(103.15 * m / s2, m * m / s2) - 0.975, qgamma(0.975, m * m / s2, scale = s2 / m) - 103.15))
}
lam1 <- 1000000
encl <- function(Kmiss) {     # e^-3.15 P(N1 <= Kmiss), Kmiss > lam1: 1 - P(N1 >= Kmiss + 1)
  up <- rig_pupp(Kmiss + 1, lam1)
  iv_mul(e315, iv_sub(iv(1), iv(up$lo, up$hi)))
}
# P(N2 >= 81) increases in theta2 (its derivative is p(80; theta2) > 0): evaluated at the upper end of theta2
t_low <- rig_plow_up(990974, lam1); t_high <- rig_pupp(1009026, lam1)$hi; t_n2 <- rig_pupp(81, th2_iv[2])$hi
tails <- (t_low + t_high + t_n2) * (1 + 4 * rig_u)
cat(sprintf("tails: P(N1 <= 990974) <= %s, P(N1 >= 1009026) <= %s, P(N2 >= 81) <= %s; total <= %s\n",
            rig_fup(t_low, 3, "e"), rig_fup(t_high, 3, "e"), rig_fup(t_n2, 3, "e"), rig_fup(tails, 3, "e")))
mn <- encl(1001708)
pu <- c(mn[1], (mn[2] + tails) * (1 + 4 * rig_u))
cat(sprintf("P(U < mu) in %s; one-sided coverage in %s\n", rig_fiv(pu, 13), rig_fiv(iv_sub(iv(1), pu), 13)))
cat(sprintf("   check: exp(-3.15) * ppois(1001708, 1e6) = %.13f\n", exp(-3.15) * ppois(1001708, 1e6)))

cat("\n== (3) fallback: the same enclosure without deciding n1 = 1001708 and 1001709 ==\n")
pu3 <- c(encl(1001707)[1], (encl(1001709)[2] + tails) * (1 + 4 * rig_u))
cat(sprintf("P(U < mu) in %s (width about %.2e); one-sided coverage in %s\n", rig_fiv(pu3, 10), pu3[2] - pu3[1],
            rig_fiv(iv_sub(iv(1), pu3), 10)))

cat(sprintf("\nelapsed %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
