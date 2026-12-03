# Error-bounded verification of psi_p(a) < psi_p(1) for all a > 1 (Proposition S3.2; hence
# Theorem S2; Supporting Information, Section S2.2).
#
# Claim (alpha = 0.05, 0.01, 0.001): R(a) := P(Gamma(a) > a + t sqrt(a)) < alpha/2 for every a > 1,
# t = u0 - 1, u0 = log(2/alpha). Parts (Proposition S3.2):
#   (i)   1 < a <= 1 + eps_1: analytic; Lambda <= eps D + eps^2 E < 0 for 0 < eps <= eps_1. Checked here with
#         interval arithmetic: D, E enclosed, eps_1 = a_1 - 1 for the double a_1, and eps_1 E + D < 0.
#   (ii)  a_1 <= a <= A: brackets [a_i, a_{i+1}]; R(a) <= P(Gamma(a_{i+1}) > a_i + t sqrt(a_i)) by K4 (Section S1.1);
#         the right side is bounded above by 1 - (lower bound of P(a_{i+1}, x)), x a lower bound of a_i + t sqrt(a_i).
#   (iii) a >= A: Lemma S1.2(a) with the Berry-Esseen constant C = 0.7975 of van Beek (1972) in place of the bound of K2 (Section S1.1): R(a) <= 1 - Phi(t) + C sqrt(15)/sqrt(a); 1 - Phi(t) from
#         the error-bounded Phi (and, as an alternative, Mills' inequality K6 (Section S1.1)).
# Probabilities: R/08_rigor_lib.R (no pgamma/pnorm in the bounds; pgamma appears only in lines marked "check").
# Remaining assumptions: (A1) (exp and log from basic operations, Lemma E3 of notes/error_bounds_R.tex; eps_f = 1e-12 >= their proved
# error 2^-47); the Berry-Esseen bound C rho/(sigma^3 sqrt(n)) with C = 0.7975 (van Beek 1972; a larger bound than that of K2 (Section S1.1)) (entered as 7975/10000); K4 (Section S1.1), K5 (Section S1.1). alpha is entered as a quotient of
# integers. Printed bounds and enclosures are rounded outwards (rig_fdn, rig_fup).
# Run from the repository root:  Rscript R/08d_rigor_fixed_c.R > output/08d_rigor_fixed_c.txt 2>&1
# Base R only. About 10 seconds.

source("R/08_rigor_lib.R")
t_start <- Sys.time()
cat(sprintf("assumptions: u = 2^-53; exp, log from basic operations (relative error <= 2^-47, used as eps_f = %g); Berry-Esseen constant C = 0.7975\n", rig_eps_f))
C_iv <- iv_q(7975, 10000)
fx6 <- function(v) if (v == floor(v)) sprintf("%.6f", v) else rig_fdn(v, 6)   # a_1, eps_1: exact if an integer, else rounded down

for (al in list(c(5, 100), c(1, 100), c(1, 1000))) {
  t0 <- Sys.time(); alpha <- al[1] / al[2]                      # alpha: printing and checks only
  tgt <- iv_q(al[1], 2 * al[2])                                 # alpha/2 enclosed
  two_a <- 2 * al[2] / al[1]; stopifnot(two_a == floor(two_a), two_a * al[1] == 2 * al[2])   # 2/alpha = 40, 200, 2000 exactly
  u0 <- iv_log(iv(two_a)); t_iv <- iv_sub(u0, iv(1))
  cat(sprintf("\n== alpha = %g: u0 in %s, t in %s ==\n", alpha, rig_fiv(u0, 12), rig_fiv(t_iv, 12)))
  # (i)
  D <- iv_add(iv_sub(iv_sub(iv_add(iv_log(u0), iv_euler), iv(1)), iv_div(t_iv, iv(2))), iv_div(iv(1), u0))
  E <- iv_add(iv_div(t_iv, iv(8)), iv_div(iv_add(iv(1), iv_div(t_iv, iv(2))), u0))
  a1 <- 1 + min(0.9 * (-mean(D) / mean(E)), 1); eps1 <- a1 - 1                     # a1 - 1 is exact
  chk_i <- iv_add(iv_mul(iv(eps1), E), D)
  cat(sprintf("(i)   D in %s, E in %s; eps_1 >= %s (a_1 >= %s), eps_1 E + D <= %s < 0: %s\n",
              rig_fiv(D, 6), rig_fiv(E, 6), fx6(eps1), fx6(a1), rig_fup(chk_i[2], 6), chk_i[2] < 0 && eps1 <= 1))
  # (iii)
  ph_t <- rig_pnorm(t_iv[1]); tailPhi <- 1 - ph_t[1] + 2 * rig_u              # >= 1 - Phi(t)
  A0 <- C_iv[2] * sqrt(15) / (tgt[1] - tailPhi); A <- 1.01 * A0 * A0   # candidate; verified below
  repeat {
    rhs <- tailPhi + iv_div(iv_mul(C_iv, iv_sqrt(iv(15))), iv_sqrt(iv(A)))[2]
    if (rhs < tgt[1]) break
    A <- A * 1.001
  }
  phi_t <- iv_div(iv_exp(iv_neg(iv_div(iv_mul(t_iv, t_iv), iv(2)))), iv_sqrt(iv_mul(iv(2), iv_pi)))
  mills <- iv_div(phi_t, t_iv)[2]
  Am0 <- C_iv[2] * sqrt(15) / (tgt[1] - mills); A_m <- 1.01 * Am0 * Am0   # information only
  cat(sprintf("(iii) 1 - Phi(t) <= %s (Mills: %s); for a >= A, A <= %s: 1 - Phi(t) + C sqrt(15)/sqrt(a) <= %s < alpha/2 (with Mills, candidate A = %s)\n",
              rig_fup(tailPhi, 6, "e"), rig_fup(mills, 6, "e"), rig_fup(A, 5, "e"), rig_fup(rhs, 7), rig_fup(A_m, 5, "e")))
  # (ii)
  a <- a1; h <- 1e-3; nst <- 0; min_gap <- Inf; min_gap_chk <- Inf; loss <- 0; maxterm <- 0
  while (a < A) {
    repeat {
      an <- a + h
      x <- iv_add(iv(a), iv_mul(t_iv, iv_sqrt(iv(a))))[1]
      P <- rig_pgamma(an, x)
      Qhi <- 1 - P[1] + 2 * rig_u
      if (Qhi < tgt[1]) break
      h <- h / 2; if (h < 1e-12) stop("bracket failed at a = ", a)
    }
    min_gap <- min(min_gap, iv_div(iv_sub(iv(tgt[1]), iv(Qhi)), tgt)[1])   # lower bound of (alpha/2 - Qhi)/(alpha/2)
    qc <- pgamma(a + mean(t_iv) * sqrt(a), an, lower.tail = FALSE)                     # check
    min_gap_chk <- min(min_gap_chk, (alpha / 2 - qc) / (alpha / 2)); loss <- max(loss, (Qhi - qc) / (alpha / 2))
    maxterm <- max(maxterm, P[3])
    a <- an; nst <- nst + 1; h <- h * 1.5
  }
  cat(sprintf("(ii)  %d brackets on [a_1, a_end], a_end >= %s; smallest relative gap (alpha/2 - upper bound)/(alpha/2) >= %s; series terms <= %d\n",
              nst, rig_fdn(a, 4, "e"), rig_fdn(min_gap, 4, "e"), maxterm))
  cat(sprintf("      check: the same brackets with pgamma give the smallest gap %.4e; largest (bound - pgamma)/(alpha/2) = %.2e\n",
              min_gap_chk, loss))
  cat(sprintf("RESULT alpha = %g: %s (%.1f s)\n", alpha,
              if (chk_i[2] < 0 && eps1 <= 1 && rhs < tgt[1] && min_gap > 0) "verified" else "NOT verified",
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
cat(sprintf("\nelapsed %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
