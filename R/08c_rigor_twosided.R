# Error-bounded verification of the infimum of the limiting two-sided coverage (Theorem S1;
# Supporting Information, Section S2.2).
#
# Claim (alpha = 0.05, 0.01, 0.001): sup_{theta > 0} {F_U(theta) + F_L(theta)} = T(z) := e^{-(1+z)} +
# P(Poisson(1+z) >= m*), approached as theta decreases to 1 + z, where F_U(theta) = P_theta(N <= K(theta)),
# K(theta) = #{n : g(n) < theta} - 1, g(n) = n + 1 + z sqrt(n + 1), F_L(theta) = P_theta(N >= m(theta)),
# m(theta) = min{n : h(n) > theta}, h(n) = n - z sqrt(n), m* = m(1+z).
# z is known only as an enclosure [z_lo, z_hi] (rig_z_enclose). To keep the argument valid for every z in it,
# the breakpoints are replaced by g_lo(n) <= g(n) and h_hi(n) >= h(n) (for all z in the enclosure), and
#   F_U + F_L <= B(theta) := P_theta(N <= K_hi(theta)) + P_theta(N >= m_lo(theta)),
#   K_hi(theta) = #{n : g_lo(n) < theta} - 1,  m_lo(theta) = min{n : h_hi(n) > theta}.
# Between consecutive points of {g_lo(n)} u {h_hi(n)}, (K_hi, m_lo) is constant with m_lo >= K_hi + 2, so B is
# quasi-convex there (Lemma S1.6) and its supremum is a one-sided limit at an end point: the right
# limit at a g_lo point (F_U jumps up) or the left limit at an h_hi point (F_L jumps down); both if they coincide.
# This removes any dependence on the order of nearly coincident breakpoints.
# The piece starting at g_lo(0) contains 1 + z; on it K = 0 and m = m*, checked for every z in the enclosure, and
# e^{-theta} + P_theta(N >= m*) is decreasing (theta^{m*-1}/(m*-1)! < 1 there), so its supremum over
# theta > 1 + z is T(z) (approached, not attained). Every other one-sided limit up to Theta (and the left limit
# at the first breakpoint beyond Theta) must be < T_lo, a lower bound of T(z); for theta >= Theta the bound of
# Lemma S1.7 with the Berry-Esseen constant C = 0.7975 of van Beek (1972) in place of the bound of K2 (Section S1.1), evaluated with the error-bounded Phi, must be < T_lo.
# Probabilities: R/08_rigor_lib.R (no ppois/pnorm in the bounds; ppois appears only in lines marked "check").
# Remaining assumptions: (A1) (exp and log from basic operations, Lemma E3 of notes/error_bounds_R.tex; eps_f = 1e-12 >= their proved
# error 2^-47); the Berry-Esseen bound C rho/(sigma^3 sqrt(n)) with C = 0.7975 (van Beek 1972; a larger bound than that of K2 (Section S1.1)), entered as 7975/10000. alpha is entered as a quotient of integers.
# Printed bounds and enclosures are rounded outwards (rig_fdn, rig_fup).
# Run from the repository root:  Rscript R/08c_rigor_twosided.R > output/08c_rigor_twosided.txt 2>&1
# Base R only. About 2 minutes (most of it at alpha = 0.05).

source("R/08_rigor_lib.R")
t_start <- Sys.time()
cat(sprintf("assumptions: u = 2^-53; exp, log from basic operations (relative error <= 2^-47, used as eps_f = %g); Berry-Esseen constant C = 0.7975\n", rig_eps_f))
C_iv <- iv_q(7975, 10000)

run_level <- function(a_num, a_den, Theta) {
  t0 <- Sys.time(); alpha <- a_num / a_den                  # alpha: printing and checks only
  zi <- rig_z_enclose(a_num, a_den); zl <- zi[1]; zh <- zi[2]
  Nmax <- ceiling(Theta + 12 * sqrt(Theta) + 60)
  n <- 0:Nmax
  g_lo <- (n + 1 + zl * sqrt(n + 1)) * (1 - 6 * rig_u)
  hn <- n[n > zl * zl / 4 & n >= 1]
  w <- zl * sqrt(hn); hc <- hn - w
  h_hi <- hc + 3 * rig_u * w + 2 * rig_u * abs(hc) + 1e-300          # upper bound of h(n) for z >= z_lo
  stopifnot(all(diff(h_hi) > 0))
  wl <- zh * sqrt(hn); h_lo <- (hn - wl) - 3 * rig_u * wl - 2 * rig_u * abs(hn - wl)   # lower bound for z <= z_hi
  # the piece containing 1 + z: K = 0 needs g_lo(1) > theta on it; m* from h_hi/h_lo
  m1 <- hn[which(h_hi > 1 + zh)[1]]                          # candidate m*
  hp <- h_hi[hn == m1 - 1]                                    # empty if m1 - 1 <= z^2/4 (then h(m1 - 1) <= 0)
  ok_m <- (if (length(hp)) hp < 1 + zl else TRUE) && h_lo[hn == m1] > 1 + zh
  # merged breakpoints up to Theta (and the first beyond)
  gB <- g_lo[g_lo <= Theta]; hB <- h_hi[h_hi > 0 & h_hi <= Theta]   # theta > 0 only
  nxt <- min(g_lo[g_lo > Theta], h_hi[h_hi > Theta])
  bp <- sort(unique(c(gB, hB)))
  b2 <- bp[bp > g_lo[1]][1]                                   # right end of the top piece
  top_piece_ok <- ok_m && g_lo[2] >= b2 && b2 > 1 + zh
  m0 <- hn[which(h_hi > g_lo[1])[1]]                         # m_lo on (g_lo(0), 1 + z]: there F_U = 0
  val0 <- rig_pupp(m0, (1 + zh) * (1 + 2 * rig_u))$hi         # F_L <= P_theta(N >= m0) <= its value at 1 + z_hi
  dec <- iv_div(iv_exp(iv_mul(iv(m1 - 1), iv_log(iv(b2)))), iv(rig_fact18[m1]))  # b2^{m1-1}/(m1-1)!
  # one-sided limits to evaluate: right limits at g_lo points except g_lo(0); left limits at h_hi points;
  # plus the left limit at the first breakpoint beyond Theta
  isg <- bp %in% gB; ish <- bp %in% hB
  tr <- bp[isg & bp > g_lo[1]]; tl <- c(bp[ish], g_lo[1], nxt)   # incl. the left limit at g_lo(0)
  Kr <- findInterval(tr, g_lo) - 1; mr <- hn[findInterval(tr, h_hi) + 1]                 # g_lo <= t, first h_hi > t
  Kl <- findInterval(tl, g_lo, left.open = TRUE) - 1; ml <- hn[findInterval(tl, h_hi, left.open = TRUE) + 1]  # g_lo < t, first h_hi >= t
  tt <- c(tr, tl); KK <- c(Kr, Kl); mm <- c(mr, ml)
  stopifnot(all(mm >= KK + 2))
  B <- numeric(length(tt)); okK <- KK >= 0
  B[okK] <- rig_plow_up(KK[okK], tt[okK])
  B <- B + rig_pupp(mm, tt)$hi
  # T(z) for z in [z_lo, z_hi]: e^{-(1+z)} decreasing, P_{1+z}(N >= m*) = 1 - P_{1+z}(N <= m* - 1) increasing in z
  eT <- iv_exp(iv_neg(iv_add(iv(1), iv(zl, zh))))
  pl_lo <- rig_plow_finite(m1 - 1, (1 + zl) * (1 - 2 * rig_u)); pl_hi <- rig_plow_finite(m1 - 1, (1 + zh) * (1 + 2 * rig_u))
  T_lo <- eT[1] + (1 - pl_lo[2]) - 2 * rig_u; T_hi <- eT[2] + (1 - pl_hi[1]) + 2 * rig_u
  # Lemma S1.7 for theta >= Theta (b0 increasing in z; arguments enclosed)
  sT <- iv_sqrt(iv(Theta))
  b0 <- iv_add(iv_sub(iv_div(iv_mul(iv(zh), iv(zh)), iv(2)), iv(1)), iv_div(iv_mul(iv(zh), iv_add(iv(1), iv(zh))), sT))
  x1 <- iv_add(iv_neg(iv(zl)), iv_div(iv(max(b0[2], 0)), sT))
  x2 <- iv_sub(iv(zl), iv_div(iv(1), sT))
  tb <- rig_pnorm(x1[2])[2] + (1 - rig_pnorm(x2[1])[1]) + iv_div(iv_mul(iv_mul(iv(2), C_iv), iv_sqrt(iv(5))), sT)[2] + 4 * rig_u
  # checks (not part of the proof): the same quantities with ppois at the computed z
  z0 <- qnorm(1 - alpha / 2); top_pp <- exp(-(1 + z0)) + ppois(m1 - 1, 1 + z0, lower.tail = FALSE)
  others_pp <- ifelse(okK, ppois(pmax(KK, 0), tt), 0) + ppois(mm - 1, tt, lower.tail = FALSE)
  cat(sprintf("\n== alpha = %g, Theta = %.0f ==\n", alpha, Theta))
  cat(sprintf("z in %s; m* = %d (the same for every z in the enclosure: %s); top piece (1 + z, b2), b2 >= %s: K = 0 and decreasing (b2^{m*-1}/(m*-1)! <= %s < 1): %s\n",
              rig_fiv(zi, 15), m1, ok_m, rig_fdn(b2, 6), rig_fup(dec[2], 4), top_piece_ok && dec[2] < 1))
  cat(sprintf("T(z) = e^{-(1+z)} + P(Poisson(1+z) >= m*) in %s; infimum of the two-sided coverage 1 - T in %s\n",
              rig_fiv(c(T_lo, T_hi), 9), rig_fiv(iv_sub(iv(1), iv(T_lo, T_hi)), 9)))
  j <- which.max(B)
  cat(sprintf("one-sided limits evaluated: %d (breakpoints <= Theta: %d g_lo, %d h_hi); largest upper bound %s at theta = %.4f (K = %d, m = %d); T_lo - largest >= %s\n",
              length(tt), length(gB), length(hB), rig_fup(B[j], 7), tt[j], KK[j], mm[j], rig_fdn(iv_sub(iv(T_lo), iv(B[j]))[1], 4, "e")))
  cat(sprintf("large-theta bound for theta >= Theta: %s; T_lo - bound >= %s\n", rig_fup(tb, 7), rig_fdn(iv_sub(iv(T_lo), iv(tb))[1], 4, "e")))
  cat(sprintf("theta in (h_prev, 1 + z]: F_U + F_L <= P(Poisson(1 + z_hi) >= %d) <= %s\n", m0, rig_fup(val0, 3, "e")))
  cat(sprintf("RESULT alpha = %g: %s\n", alpha, if (top_piece_ok && dec[2] < 1 && max(B) < T_lo && tb < T_lo && val0 < T_lo) "verified" else "NOT verified"))
  cat(sprintf("   check (ppois at z = qnorm): top %.7f, largest other one-sided limit %.7f; max (bound - ppois) %.2e; elapsed %.1f s\n",
              top_pp, max(others_pp), max(B - others_pp), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
run_level(1, 100, 40369)
run_level(1, 1000, 80125)
run_level(5, 100, 484931)
cat(sprintf("\nelapsed %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
