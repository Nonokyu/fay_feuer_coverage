# Numerical values for the statements of the paper (Fay-Feuer interval only), computed in floating point with
# the distribution functions of R: Theorems 1-3 and Proposition 3 (peaks of the joint limit, alpha_0, alpha_1,
# alpha_2, the two-sided infimum of Table 1, the Garwood limit and k_as), with floating-point versions of the
# finite computations of Proposition S2.1 (ratio 1e4:1 configuration), Theorem 2, Theorem S1 and
# Proposition S3.2 (hence Theorem S2). Result and table numbers appear only in comments.
# These values are not part of the proofs. The computer-assisted proofs are the ball-arithmetic computations
# of py/arb_*.py (Supporting Information, Appendix S2); R/08a-R/08e are an independent check of them in base R
# with its own error analysis (notes/error_bounds_R.tex).
# The Berry-Esseen bounds are those of the SI: 0.33477 (beta3 + 0.429)/sqrt(n) (Korolev and Shevtsova 2012,
# Theorem 1), with beta3 = 12/e - 2 for exponential summands, beta3 <= sqrt(15) for gamma summands and
# beta3 <= sqrt(5) for Poisson summands.
# No random numbers are used. Each section prints the values quoted in the paper (section labels == T1a. etc.).
# Run from the repository root:  Rscript R/06_theory_checks.R > output/06_theory_checks.txt 2>&1
# Base R only. A few seconds.

source("R/A0_core.R")            # z_of, k_as, k_0, q_gamma_mv, garwood_upper
t_start <- Sys.time()
# Berry-Esseen bound for n i.i.d. summands with mean 0, variance 1 and E|X|^3 = beta3 (Korolev and Shevtsova
# 2012, Theorem 1): sup_x |P(S_n <= x sqrt(n)) - Phi(x)| <= BE_C (beta3 + BE_A) / sqrt(n).
BE_C <- 0.33477; BE_A <- 0.429
g_k <- function(n, z, k = 1) n + k + z * sqrt(n + k^2)
rho_exp <- 12 / exp(1) - 2       # E|E - 1|^3 for E ~ Exp(1)
EG <- -digamma(1)                # Euler's constant
B_exp <- BE_C * (rho_exp + BE_A)  # sums of standard exponential variables (beta3 = rho_exp)
B15 <- BE_C * (sqrt(15) + BE_A)   # gamma variables, beta3 <= sqrt(15)
B5 <- BE_C * (sqrt(5) + BE_A)     # Poisson variables, beta3 <= sqrt(5)
cat(sprintf("constants: Berry-Esseen %.5f (beta3 + %.3f)/sqrt(n); E|Exp(1) - 1|^3 = 12/e - 2 = %.6f (numerical integral %.6f); B = %.8f (exponential), %.8f (gamma), %.8f (Poisson); Euler gamma = %.10f\n",
            BE_C, BE_A, rho_exp, integrate(function(x) abs(x - 1)^3 * exp(-x), 0, Inf, rel.tol = 1e-12)$value, B_exp, B15, B5, EG))

# ======================================================================================================
cat("\n== T1a. K = 0 peak: exp(-k(1+z)) > alpha/2 iff k(1+z) < -log(alpha/2); for k = 1 the root alpha_0 ==\n")
a0 <- uniroot(function(a) 1 + z_of(a) + log(a / 2), c(0.1, 0.3), tol = 1e-14)$root
cat(sprintf("alpha_0 (1 + z = -log(alpha/2)) = %.6f, z there = %.6f; 2(1 - Phi(1)) = %.6f\n", a0, z_of(a0), 2 * pnorm(-1)))
hz <- function(z) -pnorm(z, lower.tail = FALSE, log.p = TRUE) - 1 - z
zz <- seq(0, 6, by = 0.001)
cat(sprintf("h(z) = -log(1 - Phi(z)) - 1 - z: h(0) = %.6f, h(1) = %.6f, sign changes on [0, 6] (step 0.001): %d\n",
            hz(0), hz(1), sum(diff(sign(hz(zz))) != 0)))

# ======================================================================================================
cat("\n== T1b. sup_K P(Poisson(g(K)) <= K) = exp(-(1+z)) for all alpha in [1e-4, 0.10] (k = 1) ==\n")
# D_K(z) = P(Poisson(g_K(z)) <= K) - exp(-(1+z)), K >= 1. dD_K/dz = -p(K; g) sqrt(K+1) + exp(-(1+z)) <= exp(-(1+z)).
# BE: P(Poisson(g(K)) <= K) = P(Gamma(K+1) > K+1 + z sqrt(K+1)) <= 1 - Phi(z) + B_exp / sqrt(K+1).
alpha_lo <- 1e-4; alpha_hi <- 0.10
z_lo <- z_of(alpha_hi); z_hi <- z_of(alpha_lo)
fz <- function(z) exp(-(1 + z)) - pnorm(z, lower.tail = FALSE)
f_min <- min(fz(z_lo), fz(z_hi))
Kc <- floor((B_exp / f_min)^2)    # smallest K with B_exp / sqrt(K+1) < f_min
stopifnot(B_exp / sqrt(Kc + 1) < f_min, B_exp / sqrt(Kc) >= f_min)
cat(sprintf("z range [%.6f, %.6f]; f(z) = exp(-(1+z)) - (1 - Phi(z)) at the ends %.6f, %.6f; finite range K = 1..%d\n",
            z_lo, z_hi, fz(z_lo), fz(z_hi), Kc))
zgrid <- seq(z_lo, z_hi, length.out = 2001)
cat(sprintf("check f'(z) = phi(z) - exp(-(1+z)) changes sign at most once on the range (grid of 2001): %d sign change(s); min f on grid %.6f\n",
            sum(diff(sign(dnorm(zgrid) - exp(-(1 + zgrid)))) != 0), min(fz(zgrid))))
K <- 1:Kc; z <- z_lo; nstep <- 0; worst <- -Inf; worst_z <- NA; worst_K <- NA
repeat {
  D <- ppois(K, g_k(K, z)) - exp(-(1 + z)); j <- which.max(D); M <- D[j]
  if (M >= 0) { cat(sprintf("FAILED at z = %.6f (K = %d, D = %.3e)\n", z, K[j], M)); break }
  if (M / exp(-(1 + z)) > worst) { worst <- M / exp(-(1 + z)); worst_z <- z; worst_K <- K[j] }
  h <- 0.5 * (-M) / exp(-(1 + z)); nstep <- nstep + 1
  if (z + h >= z_hi) break
  z <- z + h
}
cat(sprintf("adaptive z grid: %d points; largest max_K D_K(z)/exp(-(1+z)) over the grid %.5f (z = %.5f, alpha = %.5f, K = %d); every point covers [z, z + h] with h = |max D|/(2 exp(-(1+z)))\n",
            nstep, worst, worst_z, 2 * pnorm(-worst_z), worst_K))
cat(sprintf("tail K >= %d: B_exp / sqrt(K+1) <= %.8f < %.8f = min f(z) on the whole range\n", Kc, B_exp / sqrt(Kc + 1), f_min))
for (al in c(0.10, 0.05, 0.01, 0.001, 1e-4)) {
  zz1 <- z_of(al); D <- ppois(1:10, g_k(1:10, zz1))
  cat(sprintf("   alpha = %-6g: exp(-(1+z)) = %.6f, peaks K = 1, 2, 3: %.6f %.6f %.6f\n", al, exp(-(1 + zz1)), D[1], D[2], D[3]))
}

# ======================================================================================================
cat("\n== T1c. large-K peaks: sqrt(K+1) (P(Poisson(g_k(K)) <= K) - alpha/2) vs phi(z)(z^2/3 + 2/3 - k) ==\n")
for (al in c(0.3, 0.05, 0.01)) for (k in c(1, k_as(al))) {
  zz1 <- z_of(al); KK <- c(1e2, 1e4, 1e6, 1e8)
  v <- sqrt(KK + 1) * (ppois(KK, g_k(KK, zz1, k)) - al / 2)
  cat(sprintf("alpha = %-5g k = %.4f: %s   predicted %.6f\n", al, k,
              paste(sprintf("K=%g: %.6f", KK, v), collapse = "  "), dnorm(zz1) * (zz1^2 / 3 + 2 / 3 - k)))
}

cat("\n== T1d. alpha between alpha_0 and 2(1 - Phi(1)): a peak above alpha/2 exists (k = 1), K <= 2e6 ==\n")
KK <- 0:2e6
for (al in c(0.20, 0.22, 0.25, 0.28, 0.30, 0.31, 0.315, 0.317, 0.3173, 0.318, 0.32, 0.33, 0.35, 0.40)) {
  zz1 <- z_of(al); ex <- ppois(KK, g_k(KK, zz1)) - al / 2
  pos <- which(ex > 0)
  cat(sprintf("alpha = %-6g z = %.5f: max excess %+.3e at K = %d; smallest K with excess > 0: %s\n", al, zz1, max(ex),
              KK[which.max(ex)], if (length(pos)) as.character(KK[pos[1]]) else "none"))
}

# ======================================================================================================
cat("\n== T2. finite counterexample r = 1e-4, theta1 = 1e6, theta2 = 3.15, alpha = 0.05 ==\n")
r <- 1e-4; t1 <- 1e6; t2 <- 3.15; alpha <- 0.05; mu <- r * t1 + t2
U_tw <- function(n1, n2) { y <- r * n1 + n2; v <- r^2 * n1 + n2; m <- y + 1; s2 <- v + 1
  qgamma(1 - alpha / 2, shape = m^2 / s2, scale = s2 / m) }
F_mu <- function(n1, n2) { y <- r * n1 + n2; v <- r^2 * n1 + n2; m <- y + 1; s2 <- v + 1
  pgamma(mu, shape = m^2 / s2, scale = s2 / m) }
n1w <- 0:(t1 + 3000); U0 <- U_tw(n1w, 0)
first_bad <- n1w[which(U0 >= mu)[1]]
tt <- 1600                       # margin: U(n1, 0) stays at least about 0.01 below mu on 0..theta1 + tt
cat(sprintf("N2 = 0: first n1 with U(n1, 0) >= mu = %.2f is %d; we use t = %d (U < mu on n1 = 0..theta1 + t)\n", mu, first_bad, tt))
sel <- n1w <= t1 + tt
cat(sprintf("   min margin mu - U over n1 = 0..theta1 + t: %.6f (at n1 = %d); second route min P(G <= mu) - 0.975 = %.3e\n",
            min(mu - U0[sel]), n1w[sel][which.min(mu - U0[sel])], min(F_mu(n1w[sel], 0) - 0.975)))
cat(sprintf("   U increasing in n1 on 0..theta1 + t: %s\n", all(diff(U0[sel]) > 0)))
cant <- t1 / (t1 + tt^2)
lb <- exp(-t2) * (1 - cant)
cat(sprintf("   P(N2 = 0) = exp(-3.15) = %.6f; Cantelli P(N1 > theta1 + t) <= %.6f; lower bound on the miss %.6f (> 0.025), coverage <= %.6f\n",
            exp(-t2), cant, lb, 1 - lb))
cat(sprintf("   N2 = 1 at N1 = theta1: U - mu = %.4f (g(1) = %.4f > theta2)\n", U_tw(t1, 1) - mu, g_k(1, z_of(alpha))))
# enclosure of the exact value
sd1 <- sqrt(t1); lo1 <- floor(t1 - 9 * sd1 - 25); hi1 <- ceiling(t1 + 9 * sd1 + 25); n2max <- 80
n1 <- lo1:hi1; n2 <- 0:n2max
UU <- outer(n1, n2, U_tw)
pr <- outer(dpois(n1, t1), dpois(n2, t2))
S <- sum(pr[UU < mu])
x_lo <- t1 - lo1; x_hi <- hi1 - t1
tail1 <- exp(-x_lo^2 / (2 * t1)) + exp(-(x_hi + 1)^2 / (2 * (t1 + (x_hi + 1) / 3)))
tail2 <- exp(-t2) * (exp(1) * t2 / (n2max + 1))^(n2max + 1)
band <- sum(pr[abs(UU - mu) < 1e-8 * mu])
cat(sprintf("   truncated sum: N1 in [%d, %d], N2 <= %d: miss sum S = %.10f; retained mass %.15f\n", lo1, hi1, n2max, S, sum(pr)))
cat(sprintf("   tail bounds: P(N1 outside) <= %.3e (exponential tail bounds; floating point), P(N2 > %d) <= %.3e; mass with |U - mu| < 1e-8 mu: %.3e\n",
            tail1, n2max, tail2, band))
cat(sprintf("   enclosure of the miss: [%.10f, %.10f]; one-sided coverage in [%.10f, %.10f]\n",
            S - band, S + tail1 + tail2 + band, 1 - S - tail1 - tail2 - band, 1 - S + band))
cat(sprintf("   miss by N2: N2 = 0: %.8f, N2 >= 1: %.3e\n", sum(pr[, 1][UU[, 1] < mu]), S - sum(pr[, 1][UU[, 1] < mu])))

# ======================================================================================================
cat("\n== T3a. c-limit reduction: h_c(K) = K+1 + sqrt(K+1) psi((c+K+1)^2/(K+1)), u(K) = K+1 + sqrt(K+1) psi(K+1) ==\n")
psi <- function(a, p) (qgamma(p, a) - a) / sqrt(a)
p <- 0.975; mx <- 0
for (cc in c(0.01, 1, 100, 1e4)) for (KK in c(0, 1, 10, 1000)) {
  h1 <- q_gamma_mv(p, cc + KK + 1, KK + 1) - cc
  h2 <- KK + 1 + sqrt(KK + 1) * psi((cc + KK + 1)^2 / (KK + 1), p)
  mx <- max(mx, abs(h1 - h2) / max(1, h1))
}
cat(sprintf("max relative difference of the two formulas (16 points): %.2e; u(K) formula vs qgamma at K = 0..5: %.2e\n", mx,
            max(abs(garwood_upper(0:5, 0.05) - (1:6 + sqrt(1:6) * psi(1:6, p))))))

cat("\n== T3b. psi_p(a) < psi_p(1) for all a > 1 (hence h_c(0) < u(0) for every c > 0) ==\n")
# R(a) = P(Gamma(a) > a + t sqrt(a)), t = psi_p(1) = u0 - 1, u0 = -log(alpha/2); claim R(a) < exp(-u0) for a > 1.
for (al in c(0.05, 0.01, 0.001)) {
  u0 <- -log(al / 2); t <- u0 - 1; target <- al / 2
  Dc <- log(u0) + EG - 1 - t / 2 + 1 / u0; Ec <- t / 8 + (1 + t / 2) / u0
  eps0 <- -Dc / Ec; a1 <- 1 + min(0.9 * eps0, 1)
  A <- 1.01 * (B15 / (target - pnorm(t, lower.tail = FALSE)))^2
  cat(sprintf("alpha = %g: u0 = %.6f, t = %.6f; D = %.6f, E = %.6f; analytic part covers 1 < a <= %.6f (eps0 = %.6f)\n",
              al, u0, t, Dc, Ec, a1, eps0))
  # bracket: for a in [a_i, a_{i+1}], R(a) <= P(Gamma(a_{i+1}) > a_i + t sqrt(a_i))
  a <- a1; h <- 1e-3; nst <- 0; min_gap <- Inf
  while (a < A) {
    repeat {
      b <- pgamma(a + t * sqrt(a), a + h, lower.tail = FALSE)
      if (b < target) break
      h <- h / 2
      if (h < 1e-12) stop("bracket failed at a = ", a)
    }
    min_gap <- min(min_gap, (target - b) / target)
    a <- a + h; nst <- nst + 1; h <- h * 1.5
  }
  cat(sprintf("   bracket steps on [%.4f, %.4e]: %d; min relative gap (alpha/2 - bracket)/(alpha/2) = %.3e\n", a1, A, nst, min_gap))
  cat(sprintf("   BE tail a >= %.4e: 1 - Phi(t) + B15/sqrt(a) <= %.7f < alpha/2 = %.7f\n", A,
              pnorm(t, lower.tail = FALSE) + B15 / sqrt(A), target))
  aa <- c(1 + 1e-6, 1.001, 1.01, 1.1, 1.5, 2, 4, 101^2)
  cat(sprintf("   R(a)/(alpha/2) at a = %s: %s\n", "1+1e-6, 1.001, 1.01, 1.1, 1.5, 2, 4, 101^2",
              paste(sprintf("%.6f", pgamma(aa + t * sqrt(aa), aa, lower.tail = FALSE) / target), collapse = " ")))
  E1 <- integrate(function(x) exp(-x) / x, u0, Inf, rel.tol = 1e-12)$value
  cat(sprintf("   exact R'(1) = exp(-u0)(log u0 + gamma - 1 - t/2) + E1(u0) = %.6e; numerical (R(1+1e-5) - R(1))/1e-5 = %.6e\n",
              exp(-u0) * (log(u0) + EG - 1 - t / 2) + E1,
              (pgamma(1 + 1e-5 + t * sqrt(1 + 1e-5), 1 + 1e-5, lower.tail = FALSE) - pgamma(1 + t, 1, lower.tail = FALSE)) / 1e-5))
}

cat("\n== T3c. is psi_p decreasing on a >= 1? (grid a = 10^(0..6 by 0.001)); this is the general-K statement h_c(K) < u(K) ==\n")
ag <- 10^seq(0, 6, by = 0.001)
for (al in c(0.30, 0.25, 0.21, 0.20, 0.15, 0.10, 0.05, 0.01, 0.001)) {
  ps <- psi(ag, 1 - al / 2); d <- diff(ps)
  u0 <- -log(al / 2); t <- u0 - 1
  R1 <- exp(-u0) * (log(u0) + EG - 1 - t / 2) + integrate(function(x) exp(-x) / x, u0, Inf, rel.tol = 1e-12)$value
  cat(sprintf("alpha = %-5g: psi(1) = %.6f, psi(1e6) = %.6f, z = %.6f; increments > 0 on the grid: %d; first a with increment > 0: %s; psi(a) >= psi(1) for some a > 1: %s; R'(1) = %+.4e\n",
              al, ps[1], ps[length(ps)], z_of(al), sum(d > 0), if (any(d > 0)) sprintf("%.4g", ag[which(d > 0)[1]]) else "none",
              any(ps[-1] >= ps[1]), R1))
}
cat("check of the c-limit for all c through K = 0 at alpha = 0.05: h_c(0) for c = 1e-6, 1e-3, 1, 1e3, 1e6:",
    sprintf("%.6f", vapply(c(1e-6, 1e-3, 1, 1e3, 1e6), function(cc) q_gamma_mv(0.975, cc + 1, 1) - cc, numeric(1))),
    " u(0) =", sprintf("%.6f", -log(0.025)), "\n")

# ======================================================================================================
cat("\n== T4. Garwood upper limit u(n) - (n + 1 + z sqrt(n + 1)) -> (z^2 - 1)/3 ==\n")
for (al in c(0.05, 0.01)) {
  zz1 <- z_of(al); nn <- c(0, 1, 10, 100, 1e4, 1e6, 1e8)
  cat(sprintf("alpha = %g: (z^2-1)/3 = %.6f; n = %s: %s\n", al, (zz1^2 - 1) / 3, paste(nn, collapse = ", "),
              paste(sprintf("%.6f", garwood_upper(nn, al) - (nn + 1 + zz1 * sqrt(nn + 1))), collapse = " ")))
  cat(sprintf("   N2 = 0 in the full limit: U - y -> k(1 + z) = %.6f (k = 1); exact limit u(0) = -log(alpha/2) = %.6f; k_0 = %.6f, k_as = %.6f\n",
              1 + zz1, -log(al / 2), k_0(al), k_as(al)))
}
yy <- 1e8; for (vv in c(1e-4, 1e-2)) cat(sprintf("finite check: y = 1e8, v = %g: U - y = %.6f (1 + z = %.6f)\n", vv,
                                                q_gamma_mv(0.975, yy + 1, vv + 1) - yy, 1 + z_of(0.05)))

# ======================================================================================================
cat("\n== T5. two-sided coverage in the full limit: inf over theta2, with a Berry-Esseen tail ==\n")
two_sided <- function(alpha, Theta) {
  z <- z_of(alpha); Nmax <- ceiling(Theta + 12 * sqrt(Theta) + 60)
  n <- 0:Nmax; gv <- g_k(n, z); hn <- n[n > z^2]; hv <- hn - z * sqrt(hn)
  cg <- gv[gv <= Theta]; ch <- hv[hv <= Theta]
  # right limits at g(K): K = #{g <= t} - 1, m = first h > t; left limits at h(m): K = #{g < t} - 1, m = first h >= t
  Kr <- findInterval(cg, gv) - 1; mr <- hn[findInterval(cg, hv) + 1]
  Kl <- findInterval(ch, gv, left.open = TRUE) - 1; ml <- hn[findInterval(ch, hv, left.open = TRUE) + 1]
  tt <- c(cg, ch); KK <- c(Kr, Kl); mm <- c(mr, ml)
  pu <- ifelse(KK >= 0, ppois(pmax(KK, 0), tt), 0); pl <- ppois(mm - 1, tt, lower.tail = FALSE)
  j <- which.max(pu + pl)
  list(sup = pu[j] + pl[j], t = tt[j], pu = pu[j], pl = pl[j], npts = length(tt))
}
tail_bound <- function(alpha, Theta) {
  z <- z_of(alpha); b0 <- z^2 / 2 - 1 + z * (1 + z) / sqrt(Theta)
  pnorm(-z + max(b0, 0) / sqrt(Theta)) + pnorm(z - 1 / sqrt(Theta), lower.tail = FALSE) + 2 * B5 / sqrt(Theta)
}
# Theta: the values of SI Table S1 (also used by py/arb_twosided.py); the tail bound for theta2 >= Theta must be
# below the sup found on theta2 <= Theta.
Theta_of <- c(`0.05` = 484931, `0.01` = 40369, `0.001` = 80125)
for (al in c(0.05, 0.01, 0.001)) {
  Theta <- Theta_of[[as.character(al)]]
  rr <- two_sided(al, Theta)
  stopifnot(tail_bound(al, Theta) < rr$sup)
  cat(sprintf("alpha = %g: Theta = %.0f (tail bound %.6f there); breakpoints %d; sup two-sided miss %.7f at theta2 = %.6f (upper %.7f, lower %.7f); inf coverage %.7f\n",
              al, Theta, tail_bound(al, Theta), rr$npts, rr$sup, rr$t, rr$pu, rr$pl, 1 - rr$sup))
  zz1 <- z_of(al); mstar <- min(which((0:200) - zz1 * sqrt(0:200) > 1 + zz1)) - 1
  cat(sprintf("   closed form at theta2 = 1 + z: exp(-(1+z)) + P(Poisson(1+z) >= m*) = %.7f, m* = %d; exp(-(1+z)) - alpha = %+.6f\n",
              exp(-(1 + zz1)) + ppois(mstar - 1, 1 + zz1, lower.tail = FALSE), mstar, exp(-(1 + zz1)) - al))
}
a2 <- uniroot(function(a) exp(-(1 + z_of(a))) - a, c(0.01, 0.3), tol = 1e-14)$root
cat(sprintf("alpha_2 solving exp(-(1+z)) = alpha: %.6f (z = %.6f)\n", a2, z_of(a2)))
a2b <- uniroot(function(a) { z <- z_of(a); m <- min(which((0:500) - z * sqrt(0:500) > 1 + z)) - 1
  exp(-(1 + z)) + ppois(m - 1, 1 + z, lower.tail = FALSE) - a }, c(0.05, 0.1), tol = 1e-12)$root
cat(sprintf("alpha solving exp(-(1+z)) + P(Poisson(1+z) >= m*) = alpha (search in [0.05, 0.1]): %.6f\n", a2b))


# ======================================================================================================
cat("\n== T6. joint limit with the increment k = k_as: largest peak over K <= 1e6 ==\n")
KK <- 0:1e6
for (al in c(0.10, 0.05, 0.01, 0.001)) {
  zz1 <- z_of(al); pk <- ppois(KK, g_k(KK, zz1, k_as(al))); j <- which.max(pk)
  cat(sprintf("alpha = %-5g k = k_as: max_{K <= 1e6} peak/(alpha/2) = %.6f at K = %d; (K+1)(peak - alpha/2) at K = 1e2, 1e4, 1e6: %s\n",
              al, pk[j] / (al / 2), KK[j],
              paste(sprintf("%.5f", (c(1e2, 1e4, 1e6) + 1) * (pk[c(1e2, 1e4, 1e6) + 1] - al / 2)), collapse = " ")))
}

cat(sprintf("\nelapsed %.1f s\n", as.numeric(difftime(Sys.time(), t_start, units = "secs"))))
