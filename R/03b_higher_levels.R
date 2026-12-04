# The configurations calibrated to public data (Section 6 and Appendix S3 of the Supporting Information) at the 95%, 99% and
# 99.9% levels.  Companion of R/03_realistic_example.R, which computes the 95% level only (part C there on
# the grid theta_M = 2, 3, 4, 6); that script is not changed.
#
# Fay-Feuer gamma interval for y = sum w_i x_i, v = sum w_i^2 x_i, x_i ~ Poisson(theta_i) independent:
#   upper U = p-quantile of the gamma law with mean y + w_M and variance v + w_M^2, p = 1 - alpha / 2;
#   lower L = (alpha / 2)-quantile of the gamma law with mean y and variance v (L = 0 when y = 0).
# The miss events are evaluated through the gamma distribution function instead of the quantile:
#   U < mu  <=>  P(G_U > mu) < alpha / 2,   L > mu  <=>  P(G_L <= mu) < alpha / 2,
# which gives the same indicator as qgamma() up to rounding (part 1 counts disagreements on random points)
# and lets one set of draws serve all levels.  Weights are rescaled so that w_M = 1 (the interval is
# scale-equivariant).
#
# Parts
#   0  settings.
#   1  agreement of the distribution-function form with the quantile form of R/03_realistic_example.R.
#   B  Table II of Fay and Feuer (1997) (Michigan births 1950-64, birth order 5+, six maternal-age groups;
#      standard = births of all orders; data/fay1997_table2.csv), alpha = 0.05, 0.01, 0.001:
#      (i)  rates of the original simulation (under 20: the all-order rate 136 / 319933; other groups: the
#           observed order-5+ rates), all numbers of births multiplied by k;
#      (ii) one common rate in all six groups (an assumption), theta_M varied.
#      Method E: exact enumeration over the stratum with the largest weight (support from qpois(1e-13) to
#      qpois(1 - 1e-13)), Monte Carlo over the other strata; the error given the Monte Carlo strata is
#      averaged and its SE is the between-draw SD / sqrt(B).  Method P: plain Monte Carlo over all strata.
#   C  the 180 age-adjusted mortality configurations of R/03_realistic_example.R, part C (10 populations x
#      3 sex categories x 3 standards x 2 rate patterns; same data and processing), alpha = 0.05, 0.01, 0.001,
#      each configuration scaled so that theta_M runs over a grid: at alpha = 0.01 and 0.001 the 15 points
#      TH_C; at alpha = 0.05 the union of TH_C and theta_M = 2 to 7 by 0.05 (108 points).  Screening by
#      method P (one set of draws per point serves all levels).  The two families are decided separately:
#      (a) alpha = 0.01, 0.001 on TH_C: every configuration whose screening estimate exceeds nominal by more
#      than 2 SE at some theta_M of TH_C, at either level, is recomputed with new independent draws and a
#      larger B at every theta_M of TH_C; (b) alpha = 0.05 on the 108 points: every configuration whose
#      screening estimate exceeds nominal by more than 2 SE at some of the 108 points is recomputed in the
#      same way at all 108 points.  Only the recomputed values decide whether a configuration lies above
#      nominal (by more than 3 SE at some theta_M of the grid of the level).  The draws at the points of
#      TH_C and the seeds of family (a) are those of the version with alpha = 0.01 and 0.001 only, so the
#      results at these two levels are unchanged by the addition of alpha = 0.05.
#   Throughout, "ratio" is the upper one-sided error divided by its nominal value alpha / 2, and the
#   computations use the Poisson model of the original simulation.
#
# Reproducibility: every task (one value of k, one value of theta_M, one configuration, ...) sets its own
# seed, base seed of the part + task index, with RNGkind("Mersenne-Twister", "Inversion", "Rejection"),
# so the results do not depend on the number of worker processes or on the scheduling.
# Data and sources: data/README.md.  Base R only (package parallel).
# Run from the repository root:  Rscript R/03b_higher_levels.R [workers] > output/03b_higher_levels.txt 2>&1
# Optional argument: number of worker processes (default min(4, cores)).  The run time is printed.

source("R/A0_data_check.R")   # stops with instructions if a data file is missing (data/README.md)
need_data(c("data/fay1997_table2.csv", "data/standard_populations.csv", "data/wb_population_2020.csv",
            "data/gho_lifetable_2019.csv", "data/kwt_population_2022.csv"))
args <- commandArgs(trailingOnly = TRUE)
CORES <- if (length(args)) as.integer(args[1]) else min(4L, parallel::detectCores())
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
options(width = 220)
t_start <- proc.time()[["elapsed"]]
elapsed <- function() sprintf("[elapsed %.0f s]", proc.time()[["elapsed"]] - t_start)
pmap <- function(X, FUN) {
  res <- parallel::mclapply(X, FUN, mc.cores = CORES, mc.preschedule = FALSE)
  if (any(vapply(res, inherits, TRUE, "try-error"))) { print(res[vapply(res, inherits, TRUE, "try-error")]); stop("a task failed") }
  res
}

ALPHAS_B <- c(0.05, 0.01, 0.001)
ALPHAS_C <- c(0.05, 0.01, 0.001)
K_GRID <- c(1, 5, 10, 15, 20, 22, 24, 25, 26, 28, 30, 35, 40, 50, 60, 68, 70, 85, 100, 102, 150, 200, 300, 500, 1000)
B_E <- 1e5                         # method E, part B
K_CHECK_P <- c(25, 30, 50, 100, 1000); B_P <- 4e6    # method P checks in part B (i)
TH_COMMON <- c(seq(2, 12, by = 0.25), 15, 20, 30, 50)
TH_C <- c(3, 3.5, 4, 4.5, 5, 5.5, 6, 7, 8, 9, 10, 12, 15, 20, 30)     # part C, all levels
TH_FINE <- setdiff(round(seq(2, 7, by = 0.05), 2), TH_C)               # part C, alpha = 0.05 only (93 points)
TH_U <- sort(c(TH_C, TH_FINE))                                         # grid of part C at alpha = 0.05 (108 points)
B_SCREEN <- 5e5; B_RECHECK <- 4e6
SEED <- c(check = 30000, Bi_E = 31000, Bi_P = 32000, Bii = 33000, C_screen = 1000000, C_recheck = 2000000,
          C_screen_fine = 3000000, C_recheck_fine = 4000000)

## ---------------------------------------------------------------- coverage functions
# Miss indicators of the upper and lower limits for matrices y, v (w_M = 1).
miss_upper_S <- function(y, v, mu) pgamma(mu, shape = (y + 1)^2 / (v + 1), scale = (v + 1) / (y + 1), lower.tail = FALSE)
miss_lower_F <- function(y, v, mu) {
  out <- y; out[] <- 1; pos <- y > 0      # y = 0: L = 0 <= mu, never a miss
  out[pos] <- pgamma(mu, shape = y[pos]^2 / v[pos], scale = v[pos] / y[pos])
  out
}

# Method E: enumerate stratum M exactly, Monte Carlo (B draws) over the others.  Returns, per level, the upper
# error, lower error and two-sided coverage with SEs (between-draw SD / sqrt(B)).
cov_enum <- function(w, th, B, alphas, seed, chunk = 2000) {
  set.seed(seed)
  M <- which.max(w); w <- w / w[M]
  xs <- qpois(1e-13, th[M]):qpois(1 - 1e-13, th[M]); pE <- dpois(xs, th[M])
  D <- setdiff(seq_along(th), M)
  yD <- vD <- numeric(B)
  for (i in D) { x <- rpois(B, th[i]); yD <- yD + w[i] * x; vD <- vD + w[i]^2 * x }
  mu <- sum(w * th); na <- length(alphas)
  up <- lo <- two <- matrix(0, B, na)
  for (s in seq(1, B, by = chunk)) {
    b <- s:min(B, s + chunk - 1)
    y <- outer(yD[b], xs, `+`); v <- outer(vD[b], xs, `+`)
    Su <- miss_upper_S(y, v, mu); Fl <- miss_lower_F(y, v, mu)
    for (j in seq_len(na)) {
      mu_m <- Su < alphas[j] / 2; ml <- Fl < alphas[j] / 2
      up[b, j] <- mu_m %*% pE; lo[b, j] <- ml %*% pE; two[b, j] <- (!mu_m & !ml) %*% pE
    }
  }
  se <- function(m) apply(m, 2, sd) / sqrt(B)
  list(up = colMeans(up), up_se = se(up), lo = colMeans(lo), lo_se = se(lo), two = colMeans(two), two_se = se(two),
       mass = sum(pE), n_enum = length(xs))
}

# Method P: plain Monte Carlo over all strata, in chunks.  SEs binomial.
cov_mc <- function(w, th, B, alphas, seed, lower = TRUE, chunk = 1e6) {
  set.seed(seed)
  w <- w / max(w); mu <- sum(w * th); na <- length(alphas)
  nu <- nl <- nt <- numeric(na)
  for (s in seq(1, B, by = chunk)) {
    m <- min(chunk, B - s + 1); y <- v <- numeric(m)
    for (i in seq_along(th)) { x <- rpois(m, th[i]); y <- y + w[i] * x; v <- v + w[i]^2 * x }
    Su <- miss_upper_S(y, v, mu); Fl <- if (lower) miss_lower_F(y, v, mu) else NULL
    for (j in seq_len(na)) {
      mu_m <- Su < alphas[j] / 2; nu[j] <- nu[j] + sum(mu_m)
      if (lower) { ml <- Fl < alphas[j] / 2; nl[j] <- nl[j] + sum(ml); nt[j] <- nt[j] + sum(!mu_m & !ml) }
    }
  }
  bse <- function(p) sqrt(p * (1 - p) / B)
  out <- list(up = nu / B, up_se = bse(nu / B))
  if (lower) out <- c(out, list(lo = nl / B, lo_se = bse(nl / B), two = nt / B, two_se = bse(nt / B)))
  out
}

## ---------------------------------------------------------------- data (copied from R/03_realistic_example.R)
ff <- read.csv("data/fay1997_table2.csv")
s_ff <- ff$births_all_orders / sum(ff$births_all_orders); n_ff <- ff$births_order5plus
w_ff <- s_ff / n_ff; M_ff <- which.max(w_ff); r_ff <- w_ff / w_ff[M_ff]
lam_ff <- ff$cases_order5plus / n_ff
lam_ff[M_ff] <- ff$cases_all_orders[M_ff] / ff$births_all_orders[M_ff]   # rate of the original simulation for under 20
th_ff <- n_ff * lam_ff

std <- read.csv("data/standard_populations.csv", colClasses = c(age = "character"))
agg17 <- function(x) c(x[1] + x[2], x[3:17], x[18] + x[19])          # 00 + 01-04, ..., 80-84 + 85+
stds <- list(US2000 = agg17(std$us2000_std_million), WHO = agg17(std$who2000_2025_std_million),
             ESP2013 = agg17(std$esp2013_std_million))
stds <- lapply(stds, function(x) x / sum(x))
wbp <- read.csv("data/wb_population_2020.csv", colClasses = c(age = "character"))
lt <- read.csv("data/gho_lifetable_2019.csv", colClasses = c(age = "character"))
ages17 <- c("00-04", "05-09", "10-14", "15-19", "20-24", "25-29", "30-34", "35-39", "40-44", "45-49",
            "50-54", "55-59", "60-64", "65-69", "70-74", "75-79", "80+")
pop17 <- function(iso, sex) {
  x <- wbp[wbp$iso3 == iso & (sex == "both" | wbp$sex == sex), ]
  vapply(ages17, function(a) sum(x$population[x$age == a]), 0)
}
rate17 <- function(iso, sex) {           # nLx-weighted means to merge 00-01 + 01-04 and 80-84 + 85PLUS
  x <- lt[lt$iso3 == iso & lt$sex == sex, ]
  m <- setNames(x$nMx, x$age); L <- setNames(x$nLx, x$age)
  merge <- function(a) sum(m[a] * L[a]) / sum(L[a])
  c(merge(c("00-01", "01-04")), m[ages17[2:16]], merge(c("80-84", "85PLUS")))
}
isos <- c("QAT", "ARE", "KWT", "BHR", "OMN", "SAU", "MDV", "USA", "JPN", "KWT-nonKuwaiti")
kwt <- read.csv("data/kwt_population_2022.csv")
pop17_kwt <- function(sex) {             # non-Kuwaiti population, December 2022; <1 + 1-4 merged
  x <- switch(sex, male = kwt$nonkuwaiti_male, female = kwt$nonkuwaiti_female,
              both = kwt$nonkuwaiti_male + kwt$nonkuwaiti_female)
  setNames(c(x[1] + x[2], x[3:18]), ages17)
}
FLAT_RATE <- 1e-3                        # constant-rate pattern, as in R/03_realistic_example.R
cfgs <- list()
for (iso in isos) for (sex in c("both", "male", "female")) for (sn in names(stds)) for (pat in c("allcause", "flat")) {
  n <- if (iso == "KWT-nonKuwaiti") pop17_kwt(sex) else pop17(iso, sex)
  lam <- if (pat != "allcause") rep(FLAT_RATE, 17) else rate17(if (iso == "KWT-nonKuwaiti") "KWT" else iso, sex)
  s <- stds[[sn]]; w <- s / n; r <- w / max(w); M <- which.max(w); rho <- s * lam / (s[M] * lam[M])
  cfgs[[length(cfgs) + 1]] <- list(iso = iso, sex = sex, std = sn, pattern = pat, n = n, lam = lam, w = w, M = M,
                                   r2 = sort(r, decreasing = TRUE)[2], kc = sum(rho[-M]), kV = sum((r * rho)[-M]),
                                   unit = n * lam / (n[M] * lam[M]))   # expected counts at theta_M = 1
}

## ---------------------------------------------------------------- 0: settings
cat("== 0. Settings ==\n")
cat(sprintf("worker processes: %d; RNG: Mersenne-Twister / Inversion / Rejection; seed of a task = base seed of its part + task index\n", CORES))
cat("base seeds:", paste(names(SEED), format(SEED, scientific = FALSE, trim = TRUE), sep = " = ", collapse = ", "), "\n")
cat("task index: k or theta_M position (B); in C, configurations are numbered in the loop order population, sex, standard, pattern:\n")
cat("  theta_M in TH_C: base seed C_screen or C_recheck + 100 * configuration + position in TH_C (1-15; as before alpha = 0.05 was added);\n")
cat("  other theta_M (alpha = 0.05 only): base seed C_screen_fine or C_recheck_fine + 1000 * configuration + position in TH_FINE (1-93)\n")
cat(sprintf("B(i):  alpha = %s; k = %s; method E with B = %g draws per k (the same draws serve the three levels);\n",
            paste(ALPHAS_B, collapse = ", "), paste(K_GRID, collapse = " "), B_E))
cat(sprintf("       method P checks at k = %s with B = %g each (new draws)\n", paste(K_CHECK_P, collapse = " "), B_P))
cat(sprintf("B(ii): alpha = %s; theta_M = 2 to 12 by 0.25 and %s; method E with B = %g per theta_M\n",
            paste(ALPHAS_B, collapse = ", "), paste(tail(TH_COMMON, 4), collapse = ", "), B_E))
cat(sprintf("C:     alpha = %s; TH_C = theta_M %s (all levels); TH_FINE = theta_M 2 to 7 by 0.05 not in TH_C (%d points, alpha = 0.05 only);\n",
            paste(ALPHAS_C, collapse = ", "), paste(TH_C, collapse = " "), length(TH_FINE)))
cat(sprintf("       screening by method P with B = %g per point (upper limit only; one set of draws serves all levels);\n", B_SCREEN))
cat("       (a) alpha = 0.01, 0.001 on TH_C: recheck of every configuration whose screening estimate exceeds alpha/2 by more than 2 SE\n")
cat(sprintf("       at some theta_M of TH_C (at either level) by method P with B = %g per point and new draws, at all %d theta_M of TH_C;\n", B_RECHECK, length(TH_C)))
cat(sprintf("       (b) alpha = 0.05 on the union of TH_C and TH_FINE (%d points): the same with the screening and the recheck at all %d points;\n", length(TH_U), length(TH_U)))
cat("       a configuration counts as above nominal at a level when its recheck estimate exceeds alpha/2 by more than 3 SE at some\n")
cat("       theta_M of the grid of that level\n")
cat("ratio = upper one-sided error / (alpha / 2); SE of the ratio = SE of the error / (alpha / 2)\n\n")

## ---------------------------------------------------------------- 1: agreement check
cat("== 1. Miss indicators from the distribution function vs the quantile form (qgamma, as in R/03_realistic_example.R) ==\n")
set.seed(SEED[["check"]]); nd_u <- nd_l <- ntot <- 0
for (a in ALPHAS_B) for (rep in 1:20) {
  th <- sample(K_GRID, 1) * th_ff; w <- w_ff / w_ff[M_ff]
  x <- vapply(th, function(t) rpois(5e4, t), numeric(5e4)); y <- drop(x %*% w); v <- drop(x %*% w^2); mu <- sum(w * th)
  U <- qgamma(1 - a / 2, shape = (y + 1)^2 / (v + 1), scale = (v + 1) / (y + 1))
  L <- numeric(length(y)); pos <- y > 0; L[pos] <- qgamma(a / 2, shape = y[pos]^2 / v[pos], scale = v[pos] / y[pos])
  nd_u <- nd_u + sum((U < mu) != (miss_upper_S(y, v, mu) < a / 2)); nd_l <- nd_l + sum((L > mu) != (miss_lower_F(y, v, mu) < a / 2))
  ntot <- ntot + length(y)
}
cat(sprintf("Table II weights, k drawn from the grid of B(i), 3 levels x 20 replicates x 5e4 points = %d points: disagreements upper %d, lower %d\n\n",
            ntot, nd_u, nd_l))

## ---------------------------------------------------------------- B(i): Table II, original rates, scale k
cat("== B. Table II of Fay and Feuer (1997): Michigan 1950-64, birth order 5+, standard = births of all orders ==\n")
print(data.frame(age = ff$maternal_age, births = n_ff, std_share = round(s_ff, 5), r = signif(r_ff, 3),
                 rate_per100k = round(lam_ff * 1e5, 1), expected_k1 = round(th_ff, 3)), row.names = FALSE)
tot5 <- sum(n_ff)
rho_ff <- s_ff * lam_ff / (s_ff[M_ff] * lam_ff[M_ff])
cat(sprintf("total births of order 5+: %d; at the original rates kappa_c = c / theta_M = %.3f, kappa_V = V / theta_M = %.5f\n\n",
            tot5, sum(rho_ff[-M_ff]), sum((r_ff * rho_ff)[-M_ff])))

cat(sprintf("== B(i). Rates of the original simulation, all numbers of births multiplied by k; method E (B = %g) ==\n", B_E))
resBi <- pmap(seq_along(K_GRID), function(j) cov_enum(w_ff, K_GRID[j] * th_ff, B_E, ALPHAS_B, SEED[["Bi_E"]] + j))
cat(sprintf("smallest retained mass of the enumerated stratum: %.15f\n", min(vapply(resBi, `[[`, 0, "mass"))))
summ_exceed <- function(xs, ratio, se, lab) {
  ex <- ratio - 1 > 3 * se
  if (!any(ex)) return(sprintf("no grid value with ratio above 1 by more than 3 SE; largest ratio %.3f (SE %.3f) at %s = %g",
                               max(ratio), se[which.max(ratio)], lab, xs[which.max(ratio)]))
  first <- min(which(ex)); last <- max(which(ex))
  sprintf("ratio above 1 by more than 3 SE at %d of %d grid values; smallest %s %g, largest %s %g, %s; largest ratio %.3f (SE %.3f) at %s = %g",
          sum(ex), length(xs), lab, xs[first], lab, xs[last],
          if (all(ex[first:last])) "every grid value in between" else paste("not at", paste(xs[first:last][!ex[first:last]], collapse = " ")),
          max(ratio), se[which.max(ratio)], lab, xs[which.max(ratio)])
}
for (j in seq_along(ALPHAS_B)) {
  a <- ALPHAS_B[j]
  cat(sprintf("-- alpha = %g (nominal upper error %g) --\n", a, a / 2))
  tab <- data.frame(k = K_GRID, theta_M = round(K_GRID * th_ff[M_ff], 3),
                    c = round(K_GRID * sum(r_ff[-M_ff] * th_ff[-M_ff]), 2), V = round(K_GRID * sum(r_ff[-M_ff]^2 * th_ff[-M_ff]), 4),
                    births_5plus = format(K_GRID * tot5, big.mark = ","),
                    upper_err = sprintf("%.6f", vapply(resBi, function(z) z$up[j], 0)),
                    ratio = sprintf("%.3f", vapply(resBi, function(z) z$up[j], 0) / (a / 2)),
                    ratio_se = sprintf("%.3f", vapply(resBi, function(z) z$up_se[j], 0) / (a / 2)),
                    lower_err = sprintf("%.6f", vapply(resBi, function(z) z$lo[j], 0)),
                    two_sided = sprintf("%.5f", vapply(resBi, function(z) z$two[j], 0)),
                    two_se = sprintf("%.5f", vapply(resBi, function(z) z$two_se[j], 0)))
  print(tab, row.names = FALSE)
  ratio <- vapply(resBi, function(z) z$up[j], 0) / (a / 2); se <- vapply(resBi, function(z) z$up_se[j], 0) / (a / 2)
  cat(sprintf("summary alpha = %g: %s; largest SE of the ratio %.4f\n", a, summ_exceed(K_GRID, ratio, se, "k"), max(se)))
}
cat(sprintf("method P checks (B = %g, new draws; upper error ratio (SE), two-sided coverage):\n", B_P))
resBp <- pmap(seq_along(K_CHECK_P), function(j) cov_mc(w_ff, K_CHECK_P[j] * th_ff, B_P, ALPHAS_B, SEED[["Bi_P"]] + j))
for (j in seq_along(K_CHECK_P)) {
  e <- resBi[[match(K_CHECK_P[j], K_GRID)]]; p <- resBp[[j]]
  cat(sprintf("  k %4g:", K_CHECK_P[j]))
  for (i in seq_along(ALPHAS_B)) cat(sprintf("  alpha %g: P %.3f (%.3f) E %.3f (%.3f) diff/SE %+.1f;",
                                             ALPHAS_B[i], p$up[i] / (ALPHAS_B[i] / 2), p$up_se[i] / (ALPHAS_B[i] / 2),
                                             e$up[i] / (ALPHAS_B[i] / 2), e$up_se[i] / (ALPHAS_B[i] / 2),
                                             (p$up[i] - e$up[i]) / sqrt(p$up_se[i]^2 + e$up_se[i]^2)))
  cat("\n")
}
cat(elapsed(), "\n\n")

## ---------------------------------------------------------------- B(ii): common rate
rho_c <- s_ff / s_ff[M_ff]
cat("== B(ii). Same weights, one common rate in all six groups (an assumption, a hypothetical outcome); method E ==\n")
cat(sprintf("kappa_c = %.3f, kappa_V = %.5f; expected count of group i = theta_M * births_i / births_M; rate = theta_M / %d births\n",
            sum(rho_c[-M_ff]), sum((r_ff * rho_c)[-M_ff]), n_ff[M_ff]))
resBii <- pmap(seq_along(TH_COMMON), function(j) cov_enum(w_ff, n_ff * TH_COMMON[j] / n_ff[M_ff], B_E, ALPHAS_B, SEED[["Bii"]] + j))
tab <- data.frame(theta_M = TH_COMMON, rate_per100k = round(TH_COMMON / n_ff[M_ff] * 1e5, 0),
                  c = round(TH_COMMON * sum(rho_c[-M_ff]), 2), V = round(TH_COMMON * sum((r_ff * rho_c)[-M_ff]), 3))
for (j in seq_along(ALPHAS_B)) {
  a <- ALPHAS_B[j]
  tab[[sprintf("ratio_%g", a)]] <- sprintf("%.3f (%.3f)", vapply(resBii, function(z) z$up[j], 0) / (a / 2),
                                           vapply(resBii, function(z) z$up_se[j], 0) / (a / 2))
}
tab$two_sided_0.001 <- sprintf("%.5f", vapply(resBii, function(z) z$two[3], 0))
print(tab, row.names = FALSE)
for (j in seq_along(ALPHAS_B)) {
  a <- ALPHAS_B[j]
  ratio <- vapply(resBii, function(z) z$up[j], 0) / (a / 2); se <- vapply(resBii, function(z) z$up_se[j], 0) / (a / 2)
  cat(sprintf("summary alpha = %g: %s; largest SE of the ratio %.4f\n", a, summ_exceed(TH_COMMON, ratio, se, "theta_M"), max(se)))
}
cat(elapsed(), "\n\n")

## ---------------------------------------------------------------- C: 180 age-adjusted configurations
cat("== C. 180 age-adjusted mortality configurations (populations, rates and standards as in R/03_realistic_example.R, part C) ==\n")
cat("alpha = 0.05 in R/03_realistic_example.R, part C (theta_M = 2, 3, 4, 6, method P, B = 1e5) is superseded here by the grid of 108 points\n")
cat("scale = factor relative to one year of the tabulated population at the stated theta_M (constant-rate pattern: at a rate of 1e-3)\n")
nU <- length(TH_U); nA <- length(ALPHAS_C)
in_C <- TH_U %in% TH_C
grid_ok <- vapply(ALPHAS_C, function(a) if (a == 0.05) rep(TRUE, nU) else in_C, logical(nU))   # nU x nA: point in the grid of the level
task_seed <- function(base, cj, u) if (in_C[u]) SEED[[base]] + 100 * cj + match(TH_U[u], TH_C) else
  SEED[[paste0(base, "_fine")]] + 1000 * cj + match(TH_U[u], TH_FINE)
scr <- pmap(seq_along(cfgs), function(j) {
  x <- cfgs[[j]]
  m <- t(vapply(seq_len(nU), function(u) unlist(cov_mc(x$w, x$unit * TH_U[u], B_SCREEN, ALPHAS_C, task_seed("C_screen", j, u), lower = FALSE)),
                numeric(2 * nA)))      # columns: up (levels), up_se (levels)
  m[cbind(!grid_ok, !grid_ok)] <- NA   # points outside the grid of a level are not used
  m
})
flag <- vapply(scr, function(m) vapply(seq_len(nA), function(i) any(m[, i] - ALPHAS_C[i] / 2 > 2 * m[, nA + i], na.rm = TRUE), TRUE), logical(nA))
fam_a <- which(apply(flag[ALPHAS_C != 0.05, , drop = FALSE], 2, any)); fam_b <- which(flag[ALPHAS_C == 0.05, ])
cat(sprintf("screening: flagged (estimate above alpha/2 by more than 2 SE at some theta_M of the grid of the level) at %s; rechecked: (a) %d on TH_C, (b) %d on the %d points\n",
            paste(sprintf("alpha = %g: %d", ALPHAS_C, rowSums(flag)), collapse = ", "), length(fam_a), length(fam_b), nU))
jobs <- unique(rbind(expand.grid(u = which(in_C), c = fam_a), expand.grid(u = seq_len(nU), c = fam_b)))
jobs <- jobs[order(jobs$c, jobs$u), ]
rck_list <- pmap(seq_len(nrow(jobs)), function(q) {
  x <- cfgs[[jobs$c[q]]]
  cov_mc(x$w, x$unit * TH_U[jobs$u[q]], B_RECHECK, ALPHAS_C, task_seed("C_recheck", jobs$c[q], jobs$u[q]))
})
rck <- list()                          # per configuration: matrices nU x nA, NA where not rechecked for that level
for (cj in sort(unique(jobs$c))) {
  qs <- which(jobs$c == cj); us <- jobs$u[qs]
  use <- matrix(FALSE, nU, nA); if (cj %in% fam_a) use[, ALPHAS_C != 0.05] <- grid_ok[, ALPHAS_C != 0.05]
  if (cj %in% fam_b) use[, ALPHAS_C == 0.05] <- TRUE
  g <- function(f) { out <- matrix(NA_real_, nU, nA); out[us, ] <- t(vapply(qs, function(q) rck_list[[q]][[f]], numeric(nA))); out[!use] <- NA; out }
  rck[[as.character(cj)]] <- list(up = g("up"), up_se = g("up_se"), lo = g("lo"), two = g("two"), two_se = g("two_se"))
}
cat(elapsed(), "\n")
conf <- matrix(FALSE, nA, length(cfgs))
for (cj in sort(unique(jobs$c))) { z <- rck[[as.character(cj)]]
  conf[, cj] <- vapply(seq_len(nA), function(i) any(z$up[, i] - ALPHAS_C[i] / 2 > 3 * z$up_se[, i], na.rm = TRUE), TRUE) }
lab <- function(x) sprintf("%s %s %s %s (M = %s)", x$iso, x$sex, x$std, x$pattern, ages17[x$M])
scale_at <- function(x, tm) tm / (x$n[x$M] * x$lam[x$M])
for (i in seq_len(nA)) {
  a <- ALPHAS_C[i]; gi <- which(grid_ok[, i])
  cat(sprintf("-- C, alpha = %g (%d theta_M): configurations whose recheck exceeds alpha/2 by more than 3 SE at some theta_M: %d of %d --\n",
              a, length(gi), sum(conf[i, ]), length(cfgs)))
  for (cj in which(conf[i, ])) {
    x <- cfgs[[cj]]; z <- rck[[as.character(cj)]]; ratio <- z$up[gi, i] / (a / 2); se <- z$up_se[gi, i] / (a / 2); km <- which.max(ratio)
    ex <- ratio - 1 > 3 * se
    cat(sprintf("  %s: second largest r %.3f, kappa_c %.2f, kappa_V %.4f, population of stratum M %d; largest ratio %.3f (SE %.3f) at theta_M = %g, scale %.4g; above by > 3 SE at %d of %d theta_M\n",
                lab(x), x$r2, x$kc, x$kV, round(x$n[x$M]), ratio[km], se[km], TH_U[gi][km], scale_at(x, TH_U[gi][km]), sum(ex), length(gi)))
    if (length(gi) <= 20) {
      cat("    theta_M:", sprintf("%7g", TH_U[gi]), "\n")
      cat("    ratio  :", sprintf("%7.3f", ratio), "\n")
      cat("    SE     :", sprintf("%7.3f", se), "\n")
      cat("    scale  :", sprintf("%7.3g", scale_at(x, TH_U[gi])), "\n")
      cat("    two-sd :", sprintf("%7.4f", z$two[gi, i]), "\n")
    } else {                            # alpha = 0.05: the points above nominal by more than 3 SE and the maximum
      sh <- sort(unique(c(which(ex), km)))
      cat("    theta_M:", sprintf("%7g", TH_U[gi][sh]), "\n")
      cat("    ratio  :", sprintf("%7.3f", ratio[sh]), "\n")
      cat("    SE     :", sprintf("%7.3f", se[sh]), "\n")
      cat("    two-sd :", sprintf("%7.4f", z$two[gi, i][sh]), "\n")
    }
  }
  oth <- which(!conf[i, ])
  sr <- vapply(oth, function(cj) max(scr[[cj]][gi, i]) / (a / 2), 0)
  o <- oth[which.max(sr)]; m <- scr[[o]][gi, , drop = FALSE]; km <- which.max(m[, i])
  cat(sprintf("  largest screening ratio among the other %d: %.3f (SE %.3f) at theta_M = %g, %s", length(oth), m[km, i] / (a / 2),
              m[km, nA + i] / (a / 2), TH_U[gi][km], lab(cfgs[[o]])))
  if (!is.null(rck[[as.character(o)]]) && !all(is.na(rck[[as.character(o)]]$up[gi, i]))) { z <- rck[[as.character(o)]]; zu <- z$up[gi, i]; zs <- z$up_se[gi, i]
    cat(sprintf("; its recheck at that theta_M %.3f (SE %.3f), largest recheck ratio %.3f (SE %.3f) at theta_M = %g",
                zu[km] / (a / 2), zs[km] / (a / 2), max(zu) / (a / 2), zs[which.max(zu)] / (a / 2), TH_U[gi][which.max(zu)])) }
  cat("\n")
  if (any(!is.na(unlist(lapply(rck, function(z) z$up[gi, i]))))) {
    rr <- vapply(rck, function(z) if (all(is.na(z$up[gi, i]))) NA_real_ else max(z$up[gi, i]) / (a / 2), 0)
    ob <- names(rr)[which.max(rr)]; z <- rck[[ob]]; ku <- which.max(z$up[gi, i])
    cat(sprintf("  largest recheck ratio over all rechecked configurations: %.3f (SE %.3f) at theta_M = %g, %s\n", rr[[ob]],
                z$up_se[gi, i][ku] / (a / 2), TH_U[gi][ku], lab(cfgs[[as.integer(ob)]])))
  }
  kv <- vapply(cfgs, `[[`, 0, "kV")
  q <- function(v) if (length(v)) sprintf("%.4f / %.4f / %.4f", min(v), median(v), max(v)) else "none"
  cat(sprintf("  kappa_V (min / median / max): above nominal %s; others %s\n", q(kv[conf[i, ]]), q(kv[!conf[i, ]])))
}
cat("-- C, full table sorted by kappa_V: screening maximum of the ratio over the grid of the level (theta_M at the maximum, SE); recheck maximum\n")
cat("   if rechecked at that level; 'yes' = recheck above alpha/2 by more than 3 SE at some theta_M --\n")
ft <- do.call(rbind, lapply(seq_along(cfgs), function(cj) {
  x <- cfgs[[cj]]; m <- scr[[cj]]
  row <- data.frame(pop = x$iso, sex = x$sex, std = x$std, pattern = x$pattern, M = ages17[x$M], r_2nd = round(x$r2, 3),
                    kappa_c = round(x$kc, 2), kappa_V = round(x$kV, 4))
  for (i in seq_len(nA)) {
    a <- ALPHAS_C[i]; km <- which.max(m[, i])
    row[[sprintf("scr_%g", a)]] <- sprintf("%.2f(%g,%.2f)", m[km, i] / (a / 2), TH_U[km], m[km, nA + i] / (a / 2))
    z <- rck[[as.character(cj)]]
    row[[sprintf("rck_%g", a)]] <- if (!is.null(z) && !all(is.na(z$up[, i]))) { kr <- which.max(z$up[, i])
      sprintf("%.2f(%g,%.2f)", z$up[kr, i] / (a / 2), TH_U[kr], z$up_se[kr, i] / (a / 2)) } else "-"
    row[[sprintf("above_%g", a)]] <- if (conf[i, cj]) "yes" else ""
  }
  row
}))
print(ft[order(ft$kappa_V), ], row.names = FALSE)
cat(sprintf("\n[total elapsed %.0f s]\n", proc.time()[["elapsed"]] - t_start))
