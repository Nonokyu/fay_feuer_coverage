# Error-bounded evaluation of the probabilities used by the computer-assisted proofs, the independent base-R check of Supporting Information, Section S2.1 (error analysis: notes/error_bounds_R.tex).
# Read by R/07a_rigor_ratio1e4.R, R/07b_rigor_sup.R, R/07c_rigor_twosided.R, R/07d_rigor_fixed_c.R and R/07e_rigor_moderate.R; not run alone.
#
# Every function returns a LOWER or an UPPER bound (or an enclosure [lo, hi]) of the exact mathematical value
# at the given double-precision arguments. The R distribution functions (ppois, dpois, pgamma, qgamma, pnorm,
# qnorm, lgamma) and the R mathematical library (exp, log, log1p, ^, the constant pi) are not used in any
# bound; qnorm is used only to propose a candidate for z = Phi^{-1}(p), which is then enclosed by
# rig_z_enclose() with the error-bounded Phi, and log10 only to propose the exponent of a printed number.
#
# Assumption (notes/error_bounds_R.tex, Section 1):
#   (A1) +, -, *, / and sqrt on doubles are IEEE 754 binary64 operations rounded to nearest: the computed
#        result is the exact result if that is a double, and otherwise x(1 + delta) + eta with |delta| <= u =
#        2^-53 and |eta| <= 2^-1075 (eta = 0 unless the result is subnormal). floor, ceiling, abs, unary minus
#        and comparisons are exact. Overflow is excluded by checks (rig_chk: every intermediate sum and result
#        is finite). Lemma E1 of notes/error_bounds_R.tex gives relative error bounds for chains of products
#        and quotients and for sums of non-negative terms under the hypothesis (H) that no product or quotient
#        has a subnormal result; it counts, for each term, its own roundings plus the additions it passes
#        through, so it holds for any order of summation (sum, cumprod, extended-precision accumulation
#        included). (H) is enforced by run-time checks or by truncation at 2^-900 (rig_ratio_sum,
#        rig_plow_finite, rig_pgamma, rig_pnorm); the only recursions in which subnormal values can occur
#        (rig_dml for tiny d, and the series inside rig_exp and rig_log, Lemma E3 of notes/error_bounds_R.tex) have factors <= 1 and are
#        covered by the absolute bound of Lemma E1 of notes/error_bounds_R.tex(c). The tail products last * q/(1 - q) of the series (G)
#        and (P) can underflow; their rounding errors are covered by the explicit term rig_tail_abs(q). The
#        amounts 1e-300 added per term to some sums are slack beyond what the proofs need (sums of doubles
#        with a subnormal result are exact).
# exp, log and log1p of the R library are not used (Lemma E3 of notes/error_bounds_R.tex): rig_exp,
# rig_log and rig_log1p below use only (A1) operations, and their relative error is at most
# eps_impl = 64 u = 2^-47 (about 7.1e-15) on the domains checked at run time. The error analysis of the
# functions that call them uses eps_f = 1e-12 >= eps_impl (environment variable RIGOR_EPS_F; any value
# >= eps_impl is valid, smaller values are refused).
# Numbers in the code: integer literals below 2^53 are read exactly by R; decimal parameters of the problem
# (0.05, 3.15, 1e-4, 0.7975, ...) are entered as quotients of integers and enclosed (iv_q); other decimal
# literals are tuning constants or candidates whose exact value does not matter (notes/error_bounds_R.tex, Section 1).
# Known results used (notes/error_bounds_R.tex): Lemma E1 of notes/error_bounds_R.tex (rounding of sums and products, proved there),
# Lemma E2 of notes/error_bounds_R.tex (1/(12x + 1) < omega(x) < 1/(12x) for log Gamma, x >= 1, proved there from Stirling's formula),
# the series of exp, atanh, arctan, Phi, and the incomplete gamma function.
#
# Conventions: gam(n) >= n u/(1 - n u), with two extra roundings and a factor 1.01 so that one more rounding
# of the inflation itself is absorbed. "mag" = sum of absolute values of the terms of a computed sum.

# ==== exact constants ======================================================================================
rig_half <- 1 / 2                                       # exact: the quotient is a double
rig_pow2_tab <- local({                                 # 2^k for k = -1022..1023 at index k + 1023, by repeated
  v <- numeric(2046); v[1023] <- 1                      # doubling and halving from 1 (every value is a normal
  for (i in 1:1023) v[1023 + i] <- v[1022 + i] * 2      # double, so every operation is exact)
  for (i in 1:1022) v[1023 - i] <- v[1024 - i] / 2
  v
})
rig_pow2 <- function(k) rig_pow2_tab[k + 1023]          # k integer-valued in [-1022, 1023]
rig_u <- rig_pow2(-53)                                  # = 2^-53 exactly
rig_eps_impl <- 64 * rig_u                              # = 2^-47: proved bound of Lemma E3 of notes/error_bounds_R.tex
rig_eps_f <- as.numeric(Sys.getenv("RIGOR_EPS_F", "1e-12"))
stopifnot(is.finite(rig_eps_f), rig_eps_f >= rig_eps_impl)   # the analysis is valid for any eps_f >= eps_impl
stopifnot(1e-300 >= rig_pow2(-1000))                    # the literal 1e-300 is large enough for its role (A1)
rig_gam <- function(n) { v <- (n + 2) * rig_u; 1.01 * v / (1 - v) }
rig_up <- function(x, n) x * (1 + rig_gam(n))        # x >= 0 computed with <= n roundings -> upper bound
rig_dn <- function(x, n) x * (1 - rig_gam(n))        # x >= 0 computed with <= n roundings -> lower bound
rig_chk <- function(...) { for (x in list(...)) stopifnot(all(is.finite(x))); invisible(TRUE) }
# absolute term for a tail product last * q / (1 - q) * f, f >= 1 the inflation: the callers check that q is 0 or
# normal and q <= 1 - 2^-20 (so f <= 1 + 1e-6 + 2^-30 < 1.03), so only the three operations can add an eta
# (<= 2^-1075 each), amplified by at most 1.03/(1 - q), 1.03 and 1; 2^-1022 (2 + 1/(1 - q)) exceeds their sum
# (Lemma E1 of notes/error_bounds_R.tex and the remark after it)
rig_tail_abs <- function(q) rig_pow2(-1022) * (2 + 1 / (1 - q))

# ==== fixed-point integers for the constants log 2 and pi (exact arithmetic, proof of Lemma E3 of notes/error_bounds_R.tex) =============
# A number is a vector of 7 limbs v[1..7], value v[1] + sum_{i>=2} v[i] 2^{-20(i-1)}, 0 <= v[i] < 2^20 (i >= 2).
# Every limb operation involves integers below 2^53, so it is exact under (A1); quotients are checked.
rig_fp_L <- 7; rig_fp_B <- 1048576                     # 2^20
fp_int <- function(n) c(n, rep(0, rig_fp_L - 1))
fp_norm_chk <- function(A) { stopifnot(all(A == floor(A)), all(A >= 0), all(A[-1] < rig_fp_B), A[1] < 1073741824); A }   # 2^30
fp_mul <- function(A, m) {                             # A * m, m a positive integer below 2^20
  carry <- 0
  for (i in rig_fp_L:2) { cur <- A[i] * m + carry; carry <- floor(cur / rig_fp_B); A[i] <- cur - carry * rig_fp_B }
  A[1] <- A[1] * m + carry; fp_norm_chk(A)
}
fp_add <- function(A, B) {
  carry <- 0
  for (i in rig_fp_L:2) { cur <- A[i] + B[i] + carry; carry <- if (cur >= rig_fp_B) 1 else 0; A[i] <- cur - carry * rig_fp_B }
  A[1] <- A[1] + B[1] + carry; fp_norm_chk(A)
}
fp_sub <- function(A, B) {                             # A - B for A >= B
  borrow <- 0
  for (i in rig_fp_L:2) { cur <- A[i] - B[i] - borrow; borrow <- if (cur < 0) 1 else 0; A[i] <- cur + borrow * rig_fp_B }
  A[1] <- A[1] - B[1] - borrow; fp_norm_chk(A)
}
fp_div <- function(A, d, up) {                         # floor (up = FALSE) or ceiling (up = TRUE) of A/d on the grid
  rem <- 0                                             # 2^-120; d a positive integer below 2^12
  for (i in 1:rig_fp_L) {
    cur <- rem * rig_fp_B + A[i]; q <- floor(cur / d)
    while (q * d > cur) q <- q - 1
    while ((q + 1) * d <= cur) q <- q + 1
    A[i] <- q; rem <- cur - q * d
  }
  if (up && rem > 0) A <- fp_add(A, c(rep(0, rig_fp_L - 1), 1))
  fp_norm_chk(A)
}
# log 2 = 2 atanh(1/3) = sum_{j>=0} 2/((2j+1) 3^{2j+1}); positive terms; tail after j = J at most
# 9/8 times the term J + 1. Lower bound: floors and truncation; upper bound: ceilings plus the tail bound.
fp_ln2 <- function(up, J = 37) {
  T <- fp_div(fp_int(2), 3, up); S <- T
  for (j in 1:J) { T <- fp_div(T, 9, up); S <- fp_add(S, fp_div(T, 2 * j + 1, up)) }
  if (up) S <- fp_add(S, fp_div(fp_mul(fp_div(fp_div(T, 9, TRUE), 2 * J + 3, TRUE), 9), 8, TRUE))
  S
}
# arctan x = sum_{j>=0} [x^{4j+1}/(4j+1) - x^{4j+3}/(4j+3)] (Gregory's series, paired; every pair is positive);
# 0 <= arctan x - (sum of the pairs j <= J) <= x^{4J+5}/(4J+5) (alternating series with decreasing terms).
# x = 1/2: pair_j = (12j+11)/(2^{4j+3}(4j+1)(4j+3)); x = 1/3: pair_j = (32j+26)/(3^{4j+3}(4j+1)(4j+3)).
fp_atan_inv <- function(n, up, J) {                    # arctan(1/n), n = 2 or 3
  c0 <- if (n == 2) c(12, 11) else c(32, 26); P <- fp_int(1)
  for (i in 1:3) P <- fp_div(P, n, up)                 # 1/n^3
  S <- fp_int(0)
  for (j in 0:J) {
    if (j > 0) for (i in 1:4) P <- fp_div(P, n, up)    # 1/n^{4j+3}
    S <- fp_add(S, fp_div(fp_div(fp_mul(P, c0[1] * j + c0[2]), 4 * j + 1, up), 4 * j + 3, up))
  }
  if (up) { R <- fp_int(1); for (i in 1:(4 * J + 5)) R <- fp_div(R, n, TRUE); S <- fp_add(S, fp_div(R, 4 * J + 5, TRUE)) }
  S
}
fp_pi <- function(up) fp_mul(fp_add(fp_atan_inv(2, up, 31), fp_atan_inv(3, up, 20)), 4)   # pi = 4(atan 1/2 + atan 1/3)

rig_const <- local({
  B <- rig_fp_B
  l_lo <- fp_ln2(FALSE); l_hi <- fp_ln2(TRUE)
  stopifnot(l_lo[1] == 0, all(l_lo[1:5] == l_hi[1:5]))            # limbs 6-7 < 2^-80: log 2 - (ln2_hi + ln2_lo) in [0, 2^-80)
  ln2_hi <- (l_lo[2] * B + l_lo[3]) / rig_pow2(40)                 # 40 significant bits (exact)
  ln2_lo <- (l_lo[4] * B + l_lo[5]) / rig_pow2(80)                 # exact; 0 <= ln2_lo < 2^-40
  p_lo <- fp_pi(FALSE); p_hi <- fp_pi(TRUE)
  stopifnot(p_lo[1] == 3, all(fp_sub(p_hi, p_lo)[1:6] == 0))       # limbs 1-6 of the width zero: width < 2^-100
  t51 <- p_lo[2] * rig_pow2(31) + p_lo[3] * rig_pow2(11) + floor(p_lo[4] / rig_pow2(9))   # 51 fraction bits
  bit <- floor(p_lo[4] / rig_pow2(8)) - 2 * floor(p_lo[4] / rig_pow2(9))                  # the 52nd bit
  pi_d <- 3 + (t51 + bit) / rig_pow2(51)                           # |pi - pi_d| <= 2^-52 + 2^-100 <= u pi
  list(ln2_hi = ln2_hi, ln2_lo = ln2_lo, pi = pi_d)
})
rig_ln2_hi <- rig_const$ln2_hi; rig_ln2_lo <- rig_const$ln2_lo
rig_inv_ln2 <- 1 / (rig_ln2_hi + rig_ln2_lo)             # only used to choose k in rig_exp
rig_pi <- rig_const$pi                                   # double with |rig_pi - pi| <= u pi (proof of Lemma E3 of notes/error_bounds_R.tex)

# ==== elementary functions from (A1) operations (Lemma E3 of notes/error_bounds_R.tex) ======================
# Relative errors (proved in Lemma E3 of notes/error_bounds_R.tex): rig_exp <= 35 u, rig_log <= 38 u, rig_log1p <= 41 u; all
# <= eps_impl = 64 u. Domains (checked; the call stops otherwise): rig_exp -700 < x < 700; rig_log x a
# positive normal double (x >= 2^-1022); rig_log1p d > -1 with d = 0 or |d| >= 2^-1000. Vectorized.
rig_atanh2 <- function(t) {                             # 2 atanh(t) for the double t, |t| <= 3/16
  a <- abs(t); stopifnot(all(a <= 3 / 16))
  a2 <- a * a; p <- a; S <- a                           # term j: a (a2)^j/(2j+1); 2j+1 roundings; <= J+1-j additions
  for (j in 1:12) { p <- p * a2; S <- S + p / (2 * j + 1) }   # J = 12 terms after the first: gamma_{2J+2}
  ifelse(t < 0, -2 * S, 2 * S)                          # doubling and negation exact
}
rig_exp <- function(x) {
  stopifnot(is.numeric(x), all(is.finite(x)), all(x > -700), all(x < 700))   # result normal
  k <- floor(x * rig_inv_ln2 + rig_half)                # any integer k works; |r| is checked below
  r <- (x - k * rig_ln2_hi) - k * rig_ln2_lo            # k * ln2_hi, k * ln2_lo and x - k * ln2_hi exact (|k| <= 1010; proof of Lemma E3 of notes/error_bounds_R.tex)
  a <- abs(r); stopifnot(all(a <= 3 / 8))
  t <- rep(1, length(a)); s <- t                        # e^a = sum_{j<=16} a^j/j! + tail; term j: 2j roundings,
  for (j in 1:16) { t <- t * a / j; s <- s + t }        # N - j + 1 additions: gamma_{2N+1}
  e <- ifelse(r < 0, 1 / s, s)
  e * rig_pow2_tab[k + 1023]                            # scaling by 2^k exact (the result is normal)
}
rig_log <- function(x) {
  stopifnot(is.numeric(x), all(is.finite(x)), all(x >= rig_pow2(-1022)))
  e <- findInterval(x, rig_pow2_tab) - 1023              # 2^e <= x < 2^{e+1} (comparisons only)
  m <- x / rig_pow2_tab[e + 1023]                        # exact, m in [1, 2)
  stopifnot(all(m >= 1), all(m < 2))
  big <- m > 1.4                                         # branch only (tuning constant)
  m[big] <- m[big] / 2; e[big] <- e[big] + 1             # exact; m in [0.7, 1.4]
  lm <- rig_atanh2((m - 1) / (m + 1))                    # m - 1 exact (Sterbenz); log m = 2 atanh((m-1)/(m+1))
  (e * rig_ln2_hi + e * rig_ln2_lo) + lm                 # e * ln2_hi exact; e = 0 gives lm exactly
}
rig_log1p <- function(d) {
  stopifnot(is.numeric(d), all(is.finite(d)), all(d > -1), all(d == 0 | abs(d) >= rig_pow2(-1000)))
  out <- numeric(length(d))
  sm <- d >= -1 / 4 & d <= 3 / 8                         # log(1 + d) = 2 atanh(d/(2 + d)), |d/(2 + d)| <= 3/16
  if (any(sm)) out[sm] <- rig_atanh2(d[sm] / (2 + d[sm]))
  if (any(!sm)) out[!sm] <- rig_log(1 + d[!sm])          # |log(1 + d)| >= 0.2876 here; 1 + d has one rounding
  out
}

# ---- error-bounded exponential: bounds at the double L -----------------------------------------------------
rig_exp_ok <- function(L) stopifnot(all(is.finite(L)), all(L > -700), all(L < 700))   # domain of rig_exp
rig_exp_up <- function(L) { rig_exp_ok(L); rig_exp(L) * (1 + rig_eps_f + 4 * rig_u) }   # upper bound of e^L
rig_exp_dn <- function(L) { rig_exp_ok(L); rig_exp(L) * (1 - rig_eps_f - 4 * rig_u) }   # lower bound of e^L
# absolute error bound of a sum of terms, each computed with <= 1 elementary function and <= 3 roundings
rig_sum_err <- function(mag, nterms) mag * (rig_eps_f + (nterms + 4) * rig_u) * 1.01

# ---- scalar interval arithmetic with outward widening ----------------------------------------------------
# An interval is c(lo, hi). Each endpoint operation is rounded to nearest (A1) or has relative error
# <= eps_f (Lemma E3 of notes/error_bounds_R.tex); widening by 2u (resp. eps_f + 2u) relative, plus 1e-300 absolute, gives an enclosure.
iv <- function(lo, hi = lo) c(lo, hi)
iv_wid <- function(lo, hi, rel) c(lo - abs(lo) * rel - 1e-300, hi + abs(hi) * rel + 1e-300)
iv_add <- function(a, b) iv_wid(a[1] + b[1], a[2] + b[2], 2 * rig_u)
iv_sub <- function(a, b) iv_wid(a[1] - b[2], a[2] - b[1], 2 * rig_u)
iv_mul <- function(a, b) { v <- c(a[1] * b[1], a[1] * b[2], a[2] * b[1], a[2] * b[2]); iv_wid(min(v), max(v), 2 * rig_u) }
iv_div <- function(a, b) { stopifnot(b[1] > 0 || b[2] < 0); v <- c(a[1] / b[1], a[1] / b[2], a[2] / b[1], a[2] / b[2]); iv_wid(min(v), max(v), 2 * rig_u) }
iv_sqrt <- function(a) { stopifnot(a[1] >= 0); iv_wid(sqrt(a[1]), sqrt(a[2]), 2 * rig_u) }
iv_exp <- function(a) { rig_exp_ok(a); iv_wid(rig_exp(a[1]), rig_exp(a[2]), rig_eps_f + 2 * rig_u) }
iv_log <- function(a) { stopifnot(a[1] > 0, is.finite(a[2])); l <- rig_log(a); iv_wid(l[1], l[2], 0) + c(-1, 1) * (abs(l) * (rig_eps_f + 2 * rig_u) + 1e-300) }
iv_neg <- function(a) c(-a[2], -a[1])
iv_q <- function(num, den) iv_div(iv(num), iv(den))    # the rational num/den (integer literals) enclosed
iv_pi <- c(rig_pi - rig_pow2(-51), rig_pi + rig_pow2(-51))   # |pi - rig_pi| < 2^-51; both ends exact doubles
iv_euler <- c(iv_q(57721566490153, 100000000000000)[1], iv_q(57721566490154, 100000000000000)[2])
                                                        # Euler's constant 0.57721566490153286... (K5 (Section S1.1))

# ---- d - log1p(d) ------------------------------------------------------------------------------------------
# Value and absolute error bound at the double d > -1 (vectorized).
rig_dml <- function(d) {
  v <- numeric(length(d)); e <- numeric(length(d))
  sm <- abs(d) < 0.01
  if (any(sm)) {                      # d - log1p(d) = sum_{k>=2} (-1)^k d^k / k; 30 terms; remainder <= |d|^31/(31(1-|d|))
    ds <- d[sm]; pw <- ds; s <- 0; mag <- 0
    for (k in 2:31) { pw <- pw * ds; tk <- pw / k * (if (k %% 2 == 0) 1 else -1); s <- s + tk; mag <- mag + abs(tk) }
    v[sm] <- s     # term k: k roundings (k - 1 products, 1 division); <= 29 additions; mag itself <= 30 more
    e[sm] <- mag * rig_gam(3 * 31 + 31) + abs(pw) * 2 / (31 * (1 - abs(ds))) + 30 * 1e-300   # pw = d^31 (rounded; factor 2 covers it)
  }
  if (any(!sm)) {
    dl <- d[!sm]; l1 <- rig_log1p(dl)
    v[!sm] <- dl - l1
    e[!sm] <- abs(l1) * (rig_eps_f + rig_u) + (abs(dl) + abs(l1)) * 2 * rig_u
  }
  list(v = v, e = e)
}

# ---- log of the Poisson probability p(n; lam) = e^-lam lam^n / n! -----------------------------------------
# Enclosure [lo, hi] at integer n >= 0 and double lam > 0 (vectorized). n >= 19 uses
#   log p = -n (d - log1p d) - log(2 pi n)/2 - omega(n),  d = lam/n - 1,  1/(12n+1) < omega(n) < 1/(12n) (Lemma E2 of notes/error_bounds_R.tex);
# n <= 18 uses n! exactly (n! < 2^53 is exact in double).
rig_fact18 <- cumprod(c(1, 1:18))                     # 0!, ..., 18! (exact)
rig_log_pmf <- function(n, lam) {
  lo <- hi <- numeric(length(n))
  z0 <- n == 0
  lo[z0] <- -lam[z0]; hi[z0] <- -lam[z0]
  s1 <- n >= 1 & n <= 18
  if (any(s1)) {
    nn <- n[s1]; ll <- lam[s1]
    T1 <- nn * rig_log(ll); T3 <- rig_log(rig_fact18[nn + 1]); L <- T1 - ll - T3
    e <- rig_sum_err(abs(T1) + ll + abs(T3), 3) + 2 * rig_u * abs(L)
    lo[s1] <- L - e; hi[s1] <- L + e
  }
  s2 <- n >= 19
  if (any(s2)) {
    nn <- n[s2]; ll <- lam[s2]
    d <- ll / nn - 1
    ed <- rig_u * (1 + 2 * abs(d))                     # error of the computed d
    q <- rig_dml(d)
    stopifnot(all(1 + d - ed > 0))
    eq <- q$e + (abs(d) + ed) / (1 + d - ed) * ed * 1.01   # |(d - log1p d)'| = |d'|/(1 + d') <= (|d| + ed)/(1 + d - ed) on [d - ed, d + ed]
    T1 <- nn * q$v
    T2 <- rig_half * rig_log(2 * rig_pi * nn)
    L <- -T1 - T2
    mu_lo <- 1 / (12 * nn + 1) * (1 - 3 * rig_u); mu_hi <- 1 / (12 * nn) * (1 + 3 * rig_u)
    e <- nn * eq + rig_u * abs(T1) * 2 + abs(T2) * (rig_eps_f + 3 * rig_u) + 3 * rig_u + 4 * rig_u * (abs(L) + mu_hi)
    lo[s2] <- L - mu_hi - e; hi[s2] <- L - mu_lo + e
  }
  stopifnot(all(lam > 0), all(hi > -700), all(lo > -700))   # the probabilities used here never underflow
  rig_chk(lo, hi)
  list(lo = lo, hi = hi)
}

# ---- sums of ratio recursions, vectorized with a sorted prefix -------------------------------------------
# term_0 = 1, term_j = term_{j-1} * ratio(j); returns the sum of term_0..term_J and term_J for each element.
rig_ratio_sum <- function(J, ratio_fun) {
  n <- length(J); o <- order(-J); Jo <- J[o]
  cnt <- if (max(Jo) > 0) rev(cumsum(rev(tabulate(Jo[Jo > 0], max(Jo))))) else integer(0)
  S <- rep(1, n); tm <- rep(1, n)
  if (max(Jo) > 0) for (j in seq_len(max(Jo))) {
    a <- seq_len(cnt[j])
    tm[a] <- tm[a] * ratio_fun(o[a], j)
    S[a] <- S[a] + tm[a]
  }
  Sx <- numeric(n); Tx <- numeric(n); Sx[o] <- S; Tx[o] <- tm
  rig_chk(Sx, Tx)
  # no underflow (Lemma E1 of notes/error_bounds_R.tex, hypothesis (H)): every ratio is <= 1 in both callers, so the computed terms do not
  # increase, every term and every ratio is >= the last term, and the last term is checked to be normal
  stopifnot(all(Tx >= rig_pow2(-1022)))
  list(S = Sx, last = Tx)
}

# ---- Poisson lower tail P(N <= K), lam > K: upper bound ---------------------------------------------------
# P(N <= K) = p(K; lam) sum_{j>=0} prod_{i<j} (K - i)/lam. The first J terms are summed; the rest is at most
# term_J q/(1 - q), q = (K - J)/lam, because the ratios decrease. Term j has <= 2j roundings (the integer
# K - i is exact; one division, one product per step) and passes through <= J additions: gamma_{3J} (Lemma E1 of notes/error_bounds_R.tex).
# No term is subnormal: rig_ratio_sum checks the smallest term (Lemma E1 of notes/error_bounds_R.tex, hypothesis (H)).
rig_plow_up <- function(K, lam, jmult = 5) {
  stopifnot(all(lam > K), all(K >= 0))
  out <- numeric(length(K))
  k0 <- K == 0
  out[k0] <- rig_exp_up(-lam[k0])
  if (any(!k0)) {
    KK <- K[!k0]; ll <- lam[!k0]
    J <- pmin(KK, ceiling(jmult * sqrt(KK)) + 30)
    r <- rig_ratio_sum(J, function(idx, j) (KK[idx] - j + 1) / ll[idx])
    q <- (KK - J) / ll; stopifnot(all(q == 0 | q >= rig_pow2(-1022)), all(q <= 1 - rig_pow2(-20)))   # q = 0 exactly when J = K
    tail <- ifelse(J < KK, r$last * q / (1 - q) * (1 + rig_gam(2 * J + 8) + 4 * rig_u / (1 - q)) + rig_tail_abs(q), 0)
    S_up <- rig_up(r$S, 3 * J + 4) + tail + (J + 1) * 1e-300
    lp <- rig_log_pmf(KK, ll)
    out[!k0] <- rig_up(rig_exp_up(lp$hi) * S_up, 2)
  }
  out
}

# ---- Poisson upper tail P(N >= m), m > lam (m >= 1): upper and lower bounds -------------------------------
# P(N >= m) = p(m; lam) sum_{j>=0} prod_{i=1}^{j} lam/(m + i); tail after J terms <= term_J q/(1 - q),
# q = lam/(m + J + 1). The truncated sum alone is a lower bound.
rig_pupp <- function(m, lam, jmult = 5) {
  stopifnot(all(m > lam), all(m >= 1))
  J <- ceiling(jmult * sqrt(m)) + 30
  r <- rig_ratio_sum(J, function(idx, j) lam[idx] / (m[idx] + j))
  q <- lam / (m + J + 1); stopifnot(all(q >= rig_pow2(-1022)), all(q <= 1 - rig_pow2(-20)))
  tail <- r$last * q / (1 - q) * (1 + rig_gam(2 * J + 8) + 4 * rig_u / (1 - q)) + rig_tail_abs(q)
  lp <- rig_log_pmf(m, lam)
  out <- list(lo = rig_dn(rig_exp_dn(lp$lo) * (rig_dn(r$S, 3 * J + 4) - (J + 1) * 1e-300), 2),
              hi = rig_up(rig_exp_up(lp$hi) * (rig_up(r$S, 3 * J + 4) + tail + (J + 1) * 1e-300), 2))
  rig_chk(out$lo, out$hi)
  out
}

# ---- Poisson lower tail by the finite sum, any lam (small K): enclosure ------------------------------------
# P(N <= K) = e^-lam sum_{k=0}^K lam^k/k!, terms by t_k = t_{k-1} lam/k (2 roundings each). Scalar K, lam.
rig_plow_finite <- function(K, lam) {
  t <- 1; S <- 1; tmin <- 1
  if (K >= 1) for (k in 1:K) { tl <- t * lam; t <- tl / k; S <- S + t; tmin <- min(tmin, tl, t) }
  rig_chk(S)
  stopifnot(tmin >= rig_pow2(-1022))                    # no intermediate is subnormal (Lemma E1 of notes/error_bounds_R.tex, hypothesis (H))
  c(rig_dn(rig_exp_dn(-lam) * (rig_dn(S, 3 * K + 2) - (K + 1) * 1e-300), 2),
    rig_up(rig_exp_up(-lam) * (rig_up(S, 3 * K + 2) + (K + 1) * 1e-300), 2))
}

# ---- log Gamma(a + 1), real a > 0: enclosure ---------------------------------------------------------------
# Shift y = a + m >= 300 (m >= 0 integer): log Gamma(a+1) = log Gamma(y+1) - sum_{j=1}^m log(a + j),
# log Gamma(y+1) = (y + 1/2) log y - y + log(2 pi)/2 + omega(y), Lemma E2 of notes/error_bounds_R.tex for omega. The computed y = fl(a + m)
# may differ from a + m by u y; log Gamma(y + 1) changes by at most log(y + 1) u y.
rig_lgamma1 <- function(a) {
  stopifnot(length(a) == 1, a > 0)
  m <- if (a >= 300) 0 else ceiling(300 - a)
  y <- a + m
  T1 <- (y + rig_half) * rig_log(y); T3 <- rig_half * rig_log(2 * rig_pi)
  sh <- if (m > 0) rig_log(a + 1:m) else 0
  v <- T1 - y + T3 - sum(sh)
  mag <- abs(T1) + y + T3 + sum(abs(sh))
  e <- rig_sum_err(mag, m + 4) + (if (m > 0) rig_log(y + 1) * rig_u * y * 2 else 0) + 4 * rig_u * abs(v)
  rig_chk(v, e)
  c(v + 1 / (12 * y + 1) * (1 - 3 * rig_u) - e, v + 1 / (12 * y) * (1 + 3 * rig_u) + e)
}

# ---- log of the prefactor x^a e^-x / Gamma(a + 1): enclosure ----------------------------------------------
rig_log_pref <- function(a, x) {
  if (a >= 300) {     # = -a (d - log1p d) - log(2 pi a)/2 - omega(a), d = x/a - 1 (avoids cancellation for large a)
    d <- x / a - 1; ed <- rig_u * (1 + 2 * abs(d)); stopifnot(1 + d - ed > 0)
    q <- rig_dml(d); eq <- q$e + (abs(d) + ed) / (1 + d - ed) * ed * 1.01
    T1 <- a * q$v; T2 <- rig_half * rig_log(2 * rig_pi * a); L <- -T1 - T2
    e <- a * eq + 2 * rig_u * abs(T1) + abs(T2) * (rig_eps_f + 3 * rig_u) + 3 * rig_u + 4 * rig_u * (abs(L) + 1)
    rig_chk(L, e)
    c(L - 1 / (12 * a) * (1 + 3 * rig_u) - e, L - 1 / (12 * a + 1) * (1 - 3 * rig_u) + e)
  } else {
    lg <- rig_lgamma1(a); T1 <- a * rig_log(x); L <- T1 - x
    e <- rig_sum_err(abs(T1) + x, 2) + 2 * rig_u * abs(L)
    rig_chk(L, e)
    c(L - lg[2] - e - 2 * rig_u * abs(L - lg[2]), L - lg[1] + e + 2 * rig_u * abs(L - lg[1]))
  }
}

# ---- regularized lower incomplete gamma P(a, x) = P(Gamma(a) <= x): enclosure ------------------------------
# P(a, x) = x^a e^-x / Gamma(a+1) * sum_{k>=0} x^k / ((a+1)...(a+k)); all terms positive, so the truncated
# sum is a lower bound; after the last term t_N the remainder is <= t_N q/(1 - q), q = x/(a + N + 1) < 1.
# Roundings (Lemma E1 of notes/error_bounds_R.tex): the ratio x/(a + k0 + j) has 3 (a + k0, + j, the division); term k is a product of k
# ratios and k products (cumprod and the factor `last`), so <= 4k roundings; it passes through <= N additions
# (block sum and the running sum), so S has gamma_{5N} (used: 5N + 5). The last term has <= 4N roundings.
# Overflow is excluded by rig_chk (the terms can be huge when x is far above a; then the call stops).
# No subnormal number enters (Lemma E1 of notes/error_bounds_R.tex, hypothesis (H)): in each block only the terms before the first index at
# which the ratio, the partial product (cumprod) or the term falls below 2^-900 are kept; the series is then
# truncated there, and the remainder after the last kept term t_{k0} is <= t_{k0} q/(1 - q), q = x/(a + k0 + 1)
# < 1 (checked). The product last * q/(1 - q) may underflow; rig_tail_abs(q) covers it. N counts all computed
# terms (whole blocks), an over-count for the rounding bounds.
# Scalar a, x > 0.
rig_pgamma <- function(a, x, kmax = 2e7) {
  stopifnot(length(a) == 1, length(x) == 1, is.finite(a), is.finite(x), a > 0, x > 0)
  lp <- rig_log_pref(a, x)
  S <- 1; last <- 1; k0 <- 0; N <- 0; thr <- rig_pow2(-900)
  repeat {
    B <- 4096; r <- x / (a + k0 + 1:B); cp <- cumprod(r); tr <- last * cp
    ok <- r >= thr & cp >= thr & tr >= thr
    nk <- if (all(ok)) B else which(!ok)[1] - 1         # terms k0 + 1, ..., k0 + nk are kept
    if (nk > 0) { tr <- tr[seq_len(nk)]; rig_chk(tr); S <- S + sum(tr); last <- tr[nk] }
    k0 <- k0 + nk; N <- N + B
    rig_chk(S)
    if (nk < B) break                                     # truncated: the remainder is bounded below
    if ((last < 1e-18 * S && x / (a + k0 + 1) < 0.99) || N >= kmax) break
  }
  q <- x / (a + k0 + 1); stopifnot(q <= 1 - rig_pow2(-20), q >= rig_pow2(-1022))   # q: 3 roundings
  tail <- last * q / (1 - q) * (1 + rig_gam(4 * N + 10) + 8 * rig_u / (1 - q)) + rig_tail_abs(q)
  lo <- rig_dn(rig_exp_dn(lp[1]) * (rig_dn(S, 5 * N + 5) - (N + 1) * 1e-300), 2)
  hi <- rig_up(rig_exp_up(lp[2]) * (rig_up(S, 5 * N + 5) + tail + (N + 1) * 1e-300), 2)
  rig_chk(lo, hi, tail)
  c(lo = max(0, lo), hi = min(1, hi), nterm = N)
}

# ---- standard normal distribution function: enclosure ------------------------------------------------------
# For x >= 0: Phi(x) = 1/2 + phi(x) sum_{k>=0} x^(2k+1) / (1 * 3 * ... * (2k+1)); terms positive, the
# ratio x^2/(2k+3) decreases, so the remainder after the term t_K is <= t_K q/(1 - q), q = x^2/(2K+3).
# phi(x) = exp(-x^2/2)/sqrt(2 pi): the argument has error <= u x^2/2, so the relative error of the exponential
# is <= eps_f + 1.01 u x^2/2. Phi(-x) = 1 - Phi(x). Scalar x, x = 0 or 2^-20 <= |x| <= 12.
# No subnormal number enters (Lemma E1 of notes/error_bounds_R.tex, hypothesis (H)): the loop stops at the first term t_k < 2^-900 after
# the terms have started to decrease (y^2 < 2k + 3); then every product t y^2 (t >= 2^-900, y^2 >= 2^-40) and
# quotient is >= 2^-951. The remainder after the last computed term t_k is <= t_k q/(1 - q), q = y^2/(2k + 3).
rig_pnorm <- function(x) {
  stopifnot(length(x) == 1, abs(x) <= 12, x == 0 || abs(x) >= rig_pow2(-20))
  y <- abs(x); y2 <- y * y; K <- 600
  # term k: y2 (1 rounding, shared) and per step a product and a division (2k + 1 is exact): <= 3k roundings;
  # it passes through <= K additions, so S has gamma_{4K} (Lemma E1 of notes/error_bounds_R.tex; used: 4K + 4, also when the loop stops early)
  t <- y; S <- y; kk <- K
  for (k in 1:K) { t <- t * y2 / (2 * k + 1); S <- S + t; if (t < rig_pow2(-900) && y2 < 2 * k + 3) { kk <- k; break } }
  rig_chk(S, t)
  q <- y2 / (2 * kk + 3); stopifnot(q < 0.5)            # tail product: t >= 2^-951 and q >= 2^-51, or both 0: no eta
  S_lo <- rig_dn(S, 4 * K + 4) - (K + 1) * 1e-300
  S_hi <- rig_up(S, 4 * K + 4) + t * q / (1 - q) * (1 + rig_gam(3 * K + 10) + 8 * rig_u / (1 - q)) + (K + 1) * 1e-300
  rig_exp_ok(-y2 / 2)
  ph <- rig_exp(-y2 / 2) / sqrt(2 * rig_pi); rel <- rig_eps_f + 1.01 * rig_u * y2 / 2 + 6 * rig_u
  lo <- rig_half + ph * (1 - rel) * S_lo * (1 - 3 * rig_u); hi <- rig_half + ph * (1 + rel) * S_hi * (1 + 3 * rig_u)
  r <- c(lo - 2 * rig_u, hi + 2 * rig_u)
  if (x < 0) r <- c(1 - r[2] - 2 * rig_u, 1 - r[1] + 2 * rig_u)
  pmin(pmax(r, 0), 1)
}

# ---- enclosure of z = Phi^{-1}(p) ---------------------------------------------------------------------------
# p = 1 - alpha/2 with alpha = a_num/a_den (integers), enclosed in p_iv. qnorm only proposes z0.
rig_z_enclose <- function(a_num, a_den) {
  p_iv <- iv_sub(iv(1), iv_q(a_num, 2 * a_den))
  z0 <- qnorm(1 - a_num / a_den / 2)
  for (dlt in c(1e-13, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4)) {   # any delta works: it is verified
    if (rig_pnorm(z0 - dlt)[2] < p_iv[1] && rig_pnorm(z0 + dlt)[1] > p_iv[2]) return(c(z0 - dlt, z0 + dlt))
  }
  stop("z enclosure failed")
}

# ---- outward-rounded decimal printing (notes/error_bounds_R.tex, Section 1) -----------------------------------------------
# rig_fmt(x, digits, "dn") prints a decimal number <= x, rig_fmt(x, digits, "up") a decimal number >= x, for
# the double x: N = floor (or ceiling) of an enclosure of x 10^digits (fixed style) or x 10^(digits - E)
# (scientific style), computed with iv_mul; the digits of the integer N are produced by exact integer
# division. Only exact operations and (A1) are used; log10 proposes the exponent E, which is then corrected.
rig_pow10_iv <- function(k) {                           # enclosure of 10^k (integer k)
  p <- iv(1)
  if (k > 0 && k <= 22) { v <- 1; for (i in seq_len(k)) v <- v * 10; return(iv(v)) }   # 10^k = 2^k 5^k, 5^k < 2^53:
  if (k > 0) for (i in seq_len(k)) p <- iv_mul(p, iv(10))                              # a double, so each product is exact
  if (k < 0) for (i in seq_len(-k)) p <- iv_div(p, iv(10))
  p
}
rig_int_str <- function(N) {                             # N: non-negative integer-valued double below 2^52
  stopifnot(N >= 0, N == floor(N), N < rig_pow2(52))
  if (N == 0) return("0")
  dg <- character(0)
  while (N > 0) {
    q <- floor(N / 10)
    while (q * 10 > N) q <- q - 1
    while ((q + 1) * 10 <= N) q <- q + 1
    dg <- c(as.character(N - q * 10), dg); N <- q
  }
  paste(dg, collapse = "")
}
rig_fmt <- function(x, digits, dir, style = "f") {
  stopifnot(length(x) == 1, is.finite(x), dir %in% c("dn", "up"), style %in% c("f", "e"))
  if (style == "f") {
    y <- iv_mul(iv(x), rig_pow10_iv(digits))
    N <- if (dir == "dn") floor(y[1]) else ceiling(y[2])
    s <- rig_int_str(abs(N))
    if (digits > 0) {
      if (nchar(s) <= digits) s <- paste0(strrep("0", digits + 1 - nchar(s)), s)
      s <- paste0(substr(s, 1, nchar(s) - digits), ".", substr(s, nchar(s) - digits + 1, nchar(s)))
    }
    return(paste0(if (N < 0) "-" else "", s))
  }
  if (x == 0) return(paste0("0.", strrep("0", digits), "e+00"))
  neg <- x < 0; ax <- abs(x)
  stopifnot(digits <= 15, ax >= rig_pow2(-960))                      # refused below 2^-960 (10^(digits-E) finite)
  d2 <- if (neg) (if (dir == "dn") "up" else "dn") else dir          # round |x| the other way for x < 0
  lo10 <- 1; for (i in seq_len(digits)) lo10 <- lo10 * 10; hi10 <- lo10 * 10     # 10^digits, 10^(digits+1)
  E <- floor(log10(ax))                                              # candidate exponent
  for (it in 1:400) {                                                # lower E until N >= 10^digits
    y <- iv_mul(iv(ax), rig_pow10_iv(digits - E))
    N <- if (d2 == "dn") floor(y[1]) else ceiling(y[2])
    if (N >= lo10) break
    E <- E - 1
  }
  while (N >= hi10) {                                                # too many digits: exact integer division by 10,
    q <- floor(N / 10)                                               # rounded in the same direction, and E + 1
    while (q * 10 > N) q <- q - 1
    while ((q + 1) * 10 <= N) q <- q + 1
    N <- if (d2 == "dn" || q * 10 == N) q else q + 1
    E <- E + 1
  }
  stopifnot(N >= lo10, N < hi10)
  s <- rig_int_str(N)
  paste0(if (neg) "-" else "", substr(s, 1, 1), if (digits > 0) "." else "", substr(s, 2, nchar(s)),
         "e", if (E < 0) "-" else "+", formatC(abs(E), width = 2, flag = "0"))
}
rig_fdn <- function(x, digits, style = "f") rig_fmt(x, digits, "dn", style)   # printed value <= x
rig_fup <- function(x, digits, style = "f") rig_fmt(x, digits, "up", style)   # printed value >= x
rig_fiv <- function(a, digits, style = "f") sprintf("[%s, %s]", rig_fdn(a[1], digits, style), rig_fup(a[2], digits, style))

# ---- comparison of rig_exp, rig_log, rig_log1p with R's exp, log, log1p (a check, not a proof) -----------
rig_selftest_elementary <- function(n = 20000, seed = 20261202) {
  set.seed(seed)
  x <- c(runif(n, -699, 699), runif(n, -1, 1), runif(n, -1e-8, 1e-8))
  ex <- max(abs(rig_exp(x) / exp(x) - 1))
  d <- c(runif(n, -0.999, 3), runif(n, -1e-6, 1e-6), -0.25, 0.375, 0.01, -0.01)
  el <- max(abs(rig_log1p(d) / log1p(d) - 1))
  y <- c(exp(runif(n, -700, 700)), runif(n, 0.5, 2), 1 + runif(n, -1e-9, 1e-9))
  y <- y[y != 1]
  elog <- max(abs(rig_log(y) / log(y) - 1))
  c(exp = ex, log1p = el, log = elog)
}

# ---- self-test of the outward-rounded printing (a check: stops on failure, prints nothing) ----------------
rig_selftest_fmt <- function() {
  # the double 1e-5 is 1.00000000000000008e-5
  stopifnot(rig_fdn(1e-5, 7, "e") == "1.0000000e-05", rig_fup(-1e-5, 7, "e") == "-1.0000000e-05",
            rig_fup(1e-5, 7, "e") == "1.0000001e-05", rig_fdn(-1e-5, 7, "e") == "-1.0000001e-05",
            rig_fup(9.99996, 4, "e") == "1.0000e+01", rig_fdn(0.04285212686704018, 10) == "0.0428521268",
            inherits(try(rig_fdn(rig_pow2(-1014), 3, "e"), silent = TRUE), "try-error"))   # tiny values refused
  for (v in c(1e-5, 1e-6, 1e-280, 2.5e-7, 1e300, 0.1, 123456.789)) for (dg in c(0, 3, 7, 12)) {
    a <- rig_fdn(v, dg, "e"); b <- rig_fup(v, dg, "e")
    stopifnot(as.numeric(a) <= v * (1 + 4 * rig_u), as.numeric(b) >= v * (1 - 4 * rig_u))   # loose check of direction
  }
  invisible(TRUE)
}
