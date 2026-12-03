# Error-bounded verification of sup F_U = e^{-(1+z)} for alpha in [1e-4, 0.10] (Theorem 2;
# Supporting Information, Section S2.2).
#
# Claim: D_K(z) := pi_K(z) - e^{-(1+z)} < 0 for every K >= 1 and every z in [z(0.10), z(1e-4)], where
# pi_K(z) = P(Poisson(g(K)) <= K), g(K) = K + 1 + z sqrt(K + 1).
# Parts of the proof and where they are checked here:
#   K = 1      analytic (Section S2.2): D_1 < 0 <=> q(z) = log(3 + sqrt(2) z) - 1 - (sqrt(2) - 1) z < 0;
#              q is concave, so q(z_start) < 0 and q'(z_start) < 0 suffice (two interval evaluations).
#   K >= K_c   Berry-Esseen bound C rho/sqrt(n), C = 0.7975 (van Beek 1972): pi_K <= 1 - Phi(z) + C rho/sqrt(K + 1), rho = 12/e - 2, and
#              f(z) = e^{-(1+z)} - (1 - Phi(z)) is smallest at an end of the z range (analytic part of the proof of Theorem 2, Section S1.4);
#              f at the ends from the error-bounded Phi (no pnorm), and also from Mills' inequality (K6 (Section S1.1)).
#   2 <= K < K_c   finite computation: at grid points z_i, an upper bound M_i of max_K D_K(z_i) < 0, and
#              dD_K/dz <= e^{-(1+z)} covers [z_i, z_i + h_i], h_i = |M_i|/(2 E_i), E_i >= e^{-(1+z_i)}.
# The ends of the z range are enclosures of Phi^{-1}(0.95) and Phi^{-1}(1 - 5e-5) (rig_z_enclose); the grid
# starts below the lower enclosure and ends above the upper one, so it covers the true range.
# Probabilities: R/08_rigor_lib.R (no ppois/pnorm in the bounds; ppois appears only in lines marked "check").
# Remaining assumptions: (A1) (exp and log from basic operations, Lemma E3 of notes/error_bounds_R.tex; eps_f = 1e-12 >= their proved
# error 2^-47); the Berry-Esseen bound C rho/(sigma^3 sqrt(n)) with C = 0.7975 (van Beek 1972; a larger bound than that of K2 (Section S1.1), so the finite ranges here contain those of the SI), entered as 7975/10000. Printed bounds are rounded outwards.
# Run from the repository root:  Rscript R/08b_rigor_sup.R > output/08b_rigor_sup.txt 2>&1
# Base R only. About 35 seconds.

source("R/08_rigor_lib.R")
t_start <- Sys.time()
cat(sprintf("assumptions: u = 2^-53; exp, log from basic operations (relative error <= 2^-47, used as eps_f = %g); Berry-Esseen constant C = 0.7975\n", rig_eps_f))
zA <- rig_z_enclose(1, 10); zB <- rig_z_enclose(1, 10000)
z_start <- zA[1]; z_end <- zB[2]
cat(sprintf("z(0.10) in %s, z(1e-4) in %s; verified range %s\n",
            rig_fiv(zA, 12), rig_fiv(zB, 12), rig_fiv(c(z_start, z_end), 12)))

cat("\n== K = 1 (analytic) ==\n")
zs <- iv(z_start); s2 <- iv_sqrt(iv(2))
q_iv <- iv_sub(iv_sub(iv_log(iv_add(iv(3), iv_mul(s2, zs))), iv(1)), iv_mul(iv_sub(s2, iv(1)), zs))
qd_iv <- iv_sub(iv_div(s2, iv_add(iv(3), iv_mul(s2, zs))), iv_sub(s2, iv(1)))
cat(sprintf("q(z_start) in %s, q'(z_start) in %s: both negative (%s), so D_1 < 0 for all z >= z_start\n",
            rig_fiv(q_iv, 7), rig_fiv(qd_iv, 7), q_iv[2] < 0 && qd_iv[2] < 0))

cat("\n== K >= K_c (Berry-Esseen) ==\n")
C_iv <- iv_q(7975, 10000)
rho_iv <- iv_sub(iv_div(iv(12), iv_exp(iv(1))), iv(2))
f_at <- function(z) {          # enclosure of f(z) = e^{-(1+z)} - (1 - Phi(z)), and the Mills lower bound
  e <- iv_exp(iv_neg(iv_add(iv(1), iv(z))))
  ph <- rig_pnorm(z)
  f <- iv_sub(e, iv_sub(iv(1), iv(ph[1], ph[2])))
  phi <- iv_div(iv_exp(iv_neg(iv_div(iv_mul(iv(z), iv(z)), iv(2)))), iv_sqrt(iv_mul(iv(2), iv_pi)))
  fm <- iv_sub(e, iv_div(phi, iv(z)))
  list(f = f, mills = fm)
}
fa <- f_at(z_start); fb <- f_at(z_end)
f_lo <- min(fa$f[1], fb$f[1]); fm_lo <- min(fa$mills[1], fb$mills[1])
cat(sprintf("f(z_start) >= %s, f(z_end) >= %s (Mills only: %s, %s); rho = 12/e - 2 in %s\n",
            rig_fdn(fa$f[1], 8), rig_fdn(fb$f[1], 8), rig_fdn(fa$mills[1], 7), rig_fdn(fb$mills[1], 7), rig_fiv(rho_iv, 7)))
Kc_of <- function(fl) {
  K <- ceiling((C_iv[2] * rho_iv[2] / fl) * (C_iv[2] * rho_iv[2] / fl))   # candidate only; verified below
  repeat { b <- iv_div(iv_mul(C_iv, rho_iv), iv_sqrt(iv(K + 1))); if (b[2] < fl) return(K); K <- K + 1 }
}
Kc <- Kc_of(f_lo); Kc_m <- Kc_of(fm_lo)
b_Kc <- iv_div(iv_mul(C_iv, rho_iv), iv_sqrt(iv(Kc + 1)))[2]   # upper bound at K_c; the bound decreases in K
stopifnot(b_Kc < f_lo, rig_fup(b_Kc, 8) < rig_fdn(f_lo, 8))    # the printed chain itself is a valid inequality
cat(sprintf("C rho/sqrt(K + 1) <= %s < min f for all K >= K_c = %d (with Mills' inequality instead of Phi: K_c = %d)\n",
            rig_fup(b_Kc, 8), Kc, Kc_m))

cat("\n== 2 <= K <= K_c (finite computation on an adaptive z grid) ==\n")
K <- 2:Kc; sq <- sqrt(K + 1)
z <- z_start; npt <- 0; worst <- -Inf; worst_z <- NA; worst_K <- NA; chk <- 0; minabs <- Inf
repeat {
  lam_lo <- (K + 1 + z * sq) * (1 - 6 * rig_u)                 # lower bound of g(K) at this z
  pi_up <- rig_plow_up(K, lam_lo)                               # upper bound of pi_K(z)
  E_lo <- rig_exp_dn(-(1 + z)) * (1 - 2 * rig_u * (2 + z)); E_hi <- rig_exp_up(-(1 + z)) * (1 + 2 * rig_u * (2 + z))
  j <- which.max(pi_up); M <- pi_up[j] - E_lo
  if (!(M < 0)) stop(sprintf("failed at z = %.10f, K = %d", z, K[j]))
  M_up <- iv_sub(iv(pi_up[j]), iv(E_lo))[2]; stopifnot(M_up < 0)  # upper bound of pi_up - E_lo (for printing)
  npt <- npt + 1; minabs <- min(minabs, -M_up)
  ratio_up <- iv_div(iv(M_up), iv(E_hi))[2]                       # >= D_K/e^{-(1+z)} since M_up < 0
  if (ratio_up > worst) { worst <- ratio_up; worst_z <- z; worst_K <- K[j] }
  chk <- max(chk, max(abs(pi_up / ppois(K, K + 1 + z * sq) - 1)))              # check against ppois
  if (z >= z_end) break
  h <- (-M) / (2 * E_hi) * (1 - 1e-9)
  zn <- z + h
  if (zn - z > h) zn <- z + h * (1 - 1e-6)                    # zn - z is exact (Sterbenz)
  stopifnot(zn - z <= h)                                        # the next point is within the covered interval
  z <- if (zn >= z_end) z_end else zn                           # the last point is z_end itself (z_end <= z + h)
}
cat(sprintf("grid points: %d (the last at z_end); every point z_i covers [z_i, z_i + h_i] with h_i = |M_i|/(2 E_i)\n", npt))
cat(sprintf("largest upper bound of max_{2<=K<=K_c} D_K(z_i)/e^{-(1+z_i)}: %s (z = %.5f, K = %d); smallest |M_i|: %s\n",
            rig_fup(worst, 5), worst_z, worst_K, rig_fdn(minabs, 3, "e")))
cat(sprintf("   check: max relative difference between the upper bounds of pi_K and ppois over all points: %.2e\n", chk))

cat(sprintf("\nelapsed %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
