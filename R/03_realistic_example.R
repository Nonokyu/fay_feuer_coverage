# Does the gamma upper limit of Fay and Feuer (1997) fall below its one-sided nominal level (0.975) in
# realistic directly standardized rates with three or more strata?  (Supporting Information,
# Appendix S3.)
#
# Notation in rate terms.  Stratum i has person-years (or births) n_i, standard share s_i, rate lambda_i;
# theta_i = n_i lambda_i, w_i = s_i / n_i, M = argmax w_i.  Relative to M:
#   r_i = w_i / w_M = (s_i / s_M)(n_M / n_i),   rho_i = s_i lambda_i / (s_M lambda_M)  (share of the
#   standardized rate relative to stratum M).  In units of w_M the other strata have mean
#   c = sum_{i != M} r_i theta_i = theta_M * sum rho_i  and variance  V = sum r_i^2 theta_i = theta_M * sum r_i rho_i.
#   Scaling every n_i by k (population size x years) keeps r_i and rho_i fixed and multiplies theta_M,
#   c and V by k, so  kappa_c = sum rho_i  and  kappa_V = sum r_i rho_i  are scale-free.
#
# Sections
#   A  two-weight screen: minimum one-sided coverage of the upper limit for given (c, V), exact
#      (Poisson sums as in R/01_two_weight_exact.R).
#   B  Fay and Feuer (1997) Table II (Michigan births 1950-64, birth order 5+, six maternal-age strata;
#      data/fay1997_table2.csv): weights and coverage (i) under the authors' simulation rates,
#      (ii) with the under-20 expected count varied (an assumption), (iii) with all cells scaled.
#      Coverage by exact enumeration of the high-weight cells and Monte Carlo over the rest (method E),
#      checked against plain Monte Carlo (method P).
#   C  age-standardized all-cause mortality and a flat rate: 9 national populations (World Bank 2020,
#      17 groups to 80+) plus the non-Kuwaiti population of Kuwait (CSB, Dec 2022) x 3 sexes x 3 standards (US 2000, WHO 2000-2025, ESP 2013) x 2 rate
#      patterns, theta_M scanned; method P.
#
# Data and sources: data/README.md.  Base R only.
# Run from the repository root:  Rscript R/03_realistic_example.R > output/03_realistic_example.txt
# Running time: about 12 minutes (Apple silicon laptop, R 4.4).  Seeds are fixed per section.

source("R/A0_data_check.R")   # stops with instructions if a data file is missing (data/README.md)
need_data(c("data/fay1997_table2.csv", "data/standard_populations.csv", "data/wb_population_2020.csv",
            "data/gho_lifetable_2019.csv", "data/kwt_population_2022.csv"))
ALPHA <- 0.05
options(width = 160)

gamma_upper <- function(y, v, wm, alpha = ALPHA)
  qgamma(1 - alpha / 2, shape = (y + wm)^2 / (v + wm^2), scale = (v + wm^2) / (y + wm))
gamma_lower <- function(y, v, alpha = ALPHA) {
  out <- numeric(length(y)); pos <- y > 0
  out[pos] <- qgamma(alpha / 2, shape = y[pos]^2 / v[pos], scale = v[pos] / y[pos])
  out
}

# Method P: plain Monte Carlo over all strata.
coverage_mc <- function(w, th, B) {
  y <- v <- numeric(B)
  for (i in seq_along(th)) { x <- rpois(B, th[i]); y <- y + w[i] * x; v <- v + w[i]^2 * x }
  mu <- sum(w * th); U <- gamma_upper(y, v, max(w)); L <- gamma_lower(y, v)
  p <- c(upper = mean(U >= mu), lower = mean(L <= mu), two = mean(U >= mu & L <= mu))
  list(p = p, se = sqrt(p * (1 - p) / B))
}

# Method E: exact enumeration over the strata in E (support 0..qpois(1 - 1e-12)), Monte Carlo over the
# rest; the reported SE is the between-draw SD of the conditional coverage / sqrt(B).
coverage_enum <- function(w, th, E, B, chunk = 2000) {
  g <- as.matrix(expand.grid(lapply(E, function(i) 0:qpois(1 - 1e-12, th[i]))))
  pE <- Reduce(`*`, lapply(seq_along(E), function(j) dpois(g[, j], th[E[j]])))
  yE <- drop(g %*% w[E]); vE <- drop(g %*% w[E]^2)
  D <- setdiff(seq_along(th), E)
  if (length(D) == 0) B <- 1
  yD <- vD <- numeric(B)
  for (i in D) { x <- rpois(B, th[i]); yD <- yD + w[i] * x; vD <- vD + w[i]^2 * x }
  mu <- sum(w * th); wm <- max(w)
  res <- matrix(0, B, 3)
  for (s in seq(1, B, by = chunk)) {
    b <- s:min(B, s + chunk - 1)
    y <- outer(yD[b], yE, `+`); v <- outer(vD[b], vE, `+`)
    U <- matrix(gamma_upper(y, v, wm), nrow = length(b)); L <- matrix(gamma_lower(y, v), nrow = length(b))
    res[b, 1] <- (U >= mu) %*% pE; res[b, 2] <- (L <= mu) %*% pE; res[b, 3] <- (U >= mu & L <= mu) %*% pE
  }
  p <- colMeans(res); names(p) <- c("upper", "lower", "two")
  list(p = p, se = if (B > 1) apply(res, 2, sd) / sqrt(B) else c(0, 0, 0), mass = sum(pE))
}

fmt_cov <- function(cv) sprintf("upper %.4f (SE %.5f)  lower %.4f (SE %.5f)  two-sided %.4f (SE %.5f)",
                                cv$p[1], cv$se[1], cv$p[2], cv$se[2], cv$p[3], cv$se[3])

t_start <- proc.time()[["elapsed"]]

## ---------------------------------------------------------------- A: two-weight screen
cat("== A. Two-weight screen: Y = r N1 + N2 with c = r theta1 and V = r^2 theta1 (units of w_M = 1) ==\n")
cat("exact Poisson sums; theta2 = theta_M from 0.5 to 12 by 0.05; minimum one-sided coverage of the upper limit",
    "(theta_M at the minimum) and minimum two-sided coverage\n")
exact_two <- function(r, t1, t2s) {
  n1 <- max(0, floor(t1 - 9 * sqrt(t1) - 25)):ceiling(t1 + 9 * sqrt(t1) + 25); n2 <- 0:80
  y <- outer(r * n1, n2, `+`); v <- outer(r^2 * n1, n2, `+`)
  U <- gamma_upper(y, v, 1); L <- matrix(gamma_lower(y, v), nrow = length(n1))
  out <- t(vapply(t2s, function(t2) {
    pr <- outer(dpois(n1, t1), dpois(n2, t2)); mu <- r * t1 + t2
    c(sum(pr[U >= mu]), sum(pr[L <= mu & U >= mu]), sum(pr))
  }, numeric(3)))
  out
}
t2s <- seq(0.5, 12, by = 0.05)
cs <- c(0.5, 1, 2, 5, 10, 30); Vs <- c(0.005, 0.01, 0.02, 0.05, 0.1, 0.2)
tabA <- matrix("", length(cs), length(Vs), dimnames = list(paste0("c=", cs), paste0("V=", Vs)))
massA <- 1
for (i in seq_along(cs)) for (j in seq_along(Vs)) {
  r <- Vs[j] / cs[i]; t1 <- cs[i]^2 / Vs[j]
  ex <- exact_two(r, t1, t2s); k <- which.min(ex[, 1]); massA <- min(massA, ex[, 3])
  tabA[i, j] <- sprintf("%.4f(%.2f)/%.4f", ex[k, 1], t2s[k], min(ex[, 2]))
}
print(noquote(tabA))
cat(sprintf("cell entries: min upper one-sided coverage (theta_M at min) / min two-sided coverage; retained mass >= %.8f\n\n", massA))

## ---------------------------------------------------------------- B: Fay and Feuer Table II
cat("== B. Fay and Feuer (1997) Table II: Michigan 1950-64, birth order 5+, standard = all birth orders ==\n")
ff <- read.csv("data/fay1997_table2.csv")
s <- ff$births_all_orders / sum(ff$births_all_orders); n <- ff$births_order5plus
w <- s / n * 1e5                        # per 100,000 live births, as in the paper
r <- w / max(w); M <- which.max(w)
lam_ff <- ff$cases_order5plus / n; lam_ff[1] <- 136 / 319933   # authors' simulation rates (paper p. 799)
th_ff <- n * lam_ff
rho <- s * lam_ff / (s[M] * lam_ff[M])
print(data.frame(age = ff$maternal_age, births = n, std_share = round(s, 5), weight_per100k = round(w, 3),
                 r = signif(r, 3), rate_per100k = round(lam_ff * 1e5, 1), expected = round(th_ff, 3)), row.names = FALSE)
cat(sprintf("other strata in units of w_M: c = %.3f, V = %.4f, events %.0f\n",
            sum(r[-M] * th_ff[-M]), sum(r[-M]^2 * th_ff[-M]), sum(th_ff[-M])))
E <- which(r >= 0.01)                    # enumerated exactly in method E
cat("method E enumerates strata:", paste(ff$maternal_age[E], collapse = ", "), "\n")

set.seed(20261202)
cat("(i) authors' setting (under-20 expected count", sprintf("%.3f", th_ff[M]), "):\n")
cat("  E (B = 20000):  ", fmt_cov(coverage_enum(w, th_ff, E, 2e4)), "\n")
cat("  P (B = 2e6):    ", fmt_cov(coverage_mc(w, th_ff, 2e6)), "\n")

cat("(ii) under-20 expected count theta_M varied, other strata at the authors' rates (assumption):\n")
cat("  coarse grid, method E with B = 20000:\n")
thMs <- c(1, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12)
for (tm in thMs) {
  th <- th_ff; th[M] <- tm
  cat(sprintf("  theta_M %5.2f (rate %6.0f per 100k): %s\n", tm, tm / n[M] * 1e5, fmt_cov(coverage_enum(w, th, E, 2e4))))
}
thMs <- seq(2, 9, by = 0.05)
resB <- t(vapply(thMs, function(tm) { th <- th_ff; th[M] <- tm; coverage_enum(w, th, M, 4000)$p }, numeric(3)))
below <- thMs[resB[, 1] < 0.975]
kB <- which.min(resB[, 1]); tmB <- thMs[kB]
cat(sprintf("  fine grid theta_M = 2 to 9 by 0.05 (method E enumerating under-20 only, B = 4000 each): min upper %.4f at theta_M = %.2f; upper < 0.975 at %d of %d grid points (%s); min two-sided %.4f at theta_M = %.2f\n",
            resB[kB, 1], tmB, length(below), length(thMs), paste(below, collapse = " "), min(resB[, 3]), thMs[which.min(resB[, 3])]))
th <- th_ff; th[M] <- tmB
cat(sprintf("  check at theta_M = %.2f (rate %.0f per 100k) with method E (B = 1e5): %s\n", tmB, tmB / n[M] * 1e5, fmt_cov(coverage_enum(w, th, E, 1e5))))
cat(sprintf("  check at theta_M = %.2f with method P (B = 4e6):                 %s\n", tmB, fmt_cov(coverage_mc(w, th, 4e6))))
cat(sprintf("  c = %.3f, V = %.4f there (units of w_M)\n", sum(r[-M] * th[-M]), sum(r[-M]^2 * th[-M])))
cat("(iii) all cells scaled by k (population x years), authors' rates (theta_M = k * 0.139); method E enumerating under-20 only, B = 10000:\n")
for (k in c(1, 5, 10, 20, 25, 30, 40, 60)) {
  th <- k * th_ff
  cv <- coverage_enum(w, th, M, 1e4)      # only the under-20 stratum enumerated here
  cat(sprintf("  k %3g: theta_M %.2f, c %.1f, V %.3f: %s\n", k, th[M], sum(r[-M] * th[-M]), sum(r[-M]^2 * th[-M]), fmt_cov(cv)))
}
cat(sprintf("scale-free indices at the authors' rates: kappa_c = sum rho = %.3f, kappa_V = sum r*rho = %.5f\n",
            sum(rho[-M]), sum((r * rho)[-M])))
cat("(iii-b) finer scan of k, same method and rates:\n")
ks <- seq(20, 120, by = 2)
resK <- t(vapply(ks, function(k) coverage_enum(w, k * th_ff, M, 4000)$p, numeric(3)))
kk <- which.min(resK[, 1])
cat(sprintf("  min upper %.4f at k = %g (theta_M %.2f); upper < 0.975 at k = %s; min two-sided %.4f\n",
            resK[kk, 1], ks[kk], ks[kk] * th_ff[M],
            if (any(resK[, 1] < 0.975)) paste(ks[resK[, 1] < 0.975], collapse = " ") else "none", min(resK[, 3])))
cat(sprintf("  check at k = %g with method P (B = 2e6): %s\n", ks[kk], fmt_cov(coverage_mc(w, ks[kk] * th_ff, 2e6))))
cat(sprintf("(iii-c) larger k, method P (B = 1e6 each); births of order 5+ in Table II: %d, so k = 68 means %.3g births:\n",
            sum(n), 68 * sum(n)))
for (k in c(68, 102, 200, 500, 1000)) {
  th <- k * th_ff
  cat(sprintf("  k %5g: theta_M %7.2f, c %7.1f, V %6.2f: %s\n", k, th[M], sum(r[-M] * th[-M]), sum(r[-M]^2 * th[-M]), fmt_cov(coverage_mc(w, th, 1e6))))
}
cat("(iv) components of V (units of w_M^2) at theta_M = 3.5 with the other strata at the authors' rates, and under a flat rate:\n")
cat(sprintf("  V from 20-24 alone at the authors' rate: %.4f; from 25+ : %.4f\n",
            r[2]^2 * th_ff[2], sum(r[3:6]^2 * th_ff[3:6])))
cat(sprintf("  flat rate (all strata equal, theta_M = 3.5): c = %.2f, V = %.3f\n",
            sum(r[-M] * n[-M] * 3.5 / n[M]), sum(r[-M]^2 * n[-M] * 3.5 / n[M])))
cat(sprintf("[elapsed %.0f s]\n\n", proc.time()[["elapsed"]] - t_start))

## ---------------------------------------------------------------- C: age-standardized mortality
cat("== C. Age-standardized rates: World Bank 2020 populations (17 groups, top 80+), WHO GHO 2019 life tables ==\n")
cat("KWT-nonKuwaiti: non-Kuwaiti population of Kuwait, December 2022 (data/kwt_population_2022.csv), with the GHO 2019 rates of Kuwait (assumption)\n")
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
pop17_kwt <- function(sex) {             # non-Kuwaiti population, December 2022 (CSB via GLMM); <1 + 1-4 merged
  x <- switch(sex, male = kwt$nonkuwaiti_male, female = kwt$nonkuwaiti_female,
              both = kwt$nonkuwaiti_male + kwt$nonkuwaiti_female)
  setNames(c(x[1] + x[2], x[3:18]), ages17)
}
thMs_C <- c(2, 3, 4, 6)
set.seed(20261203)
resC <- NULL
for (iso in isos) for (sex in c("both", "male", "female")) for (sn in names(stds)) for (pat in c("allcause", "flat")) {
  n <- if (iso == "KWT-nonKuwaiti") pop17_kwt(sex) else pop17(iso, sex)
  lam <- if (pat != "allcause") rep(1e-3, 17) else rate17(if (iso == "KWT-nonKuwaiti") "KWT" else iso, sex)
  s <- stds[[sn]]; w <- s / n; r <- w / max(w); M <- which.max(w)
  rho <- s * lam / (s[M] * lam[M])
  minup <- 1; at <- NA; mintwo <- 1
  for (tm in thMs_C) {
    th <- n * lam * tm / (n[M] * lam[M])
    cv <- coverage_mc(w, th, 1e5)
    if (cv$p[1] < minup) { minup <- cv$p[1]; at <- tm }
    mintwo <- min(mintwo, cv$p[3])
  }
  r2 <- sort(r, decreasing = TRUE)[2]
  resC <- rbind(resC, data.frame(iso, sex, std = sn, pattern = pat, M = ages17[M], r_2nd = round(r2, 3),
                                 kappa_c = round(sum(rho[-M]), 2), kappa_V = round(sum((r * rho)[-M]), 4),
                                 min_upper = round(minup, 4), at_thetaM = at, min_two = round(mintwo, 4)))
}
resC <- resC[order(resC$kappa_V), ]
cat("one-sided upper coverage by method P (B = 1e5 per point, SE about 0.0005) at theta_M =", thMs_C,
    "(all strata scaled together); kappa_V = V / theta_M, kappa_c = c / theta_M\n")
print(resC, row.names = FALSE)
cat(sprintf("configurations with min upper < 0.975: %d of %d\n", sum(resC$min_upper < 0.975), nrow(resC)))
cat("refinement of the six configurations with the lowest min_upper: theta_M from 1 to 12 by 0.25, method P with B = 2e5 per point,\n",
    "then the minimum rechecked with B = 2e6 (new draws)\n")
cfg_n <- function(x) if (x$iso == "KWT-nonKuwaiti") pop17_kwt(x$sex) else pop17(x$iso, x$sex)
cfg_lam <- function(x) if (x$pattern != "allcause") rep(1e-3, 17) else rate17(if (x$iso == "KWT-nonKuwaiti") "KWT" else x$iso, x$sex)
low <- resC[order(resC$min_upper), ][1:6, ]
for (j in seq_len(nrow(low))) {
  x <- low[j, ]; n <- cfg_n(x); lam <- cfg_lam(x); s <- stds[[x$std]]; w <- s / n; M <- which.max(w)
  tms <- seq(1, 12, by = 0.25)
  up <- vapply(tms, function(tm) coverage_mc(w, n * lam * tm / (n[M] * lam[M]), 2e5)$p[1], 0)
  tm <- tms[which.min(up)]
  cv <- coverage_mc(w, n * lam * tm / (n[M] * lam[M]), 2e6)
  cat(sprintf("  %s %s %s %s (M = %s): scan min upper %.4f at theta_M = %.2f; recheck %s\n",
              x$iso, x$sex, x$std, x$pattern, x$M, min(up), tm, fmt_cov(cv)))
}
best <- resC[1, ]
cat(sprintf("smallest kappa_V: %s %s %s %s (M = %s); kappa_V = %.4f, i.e. V = %.3f at theta_M = 3.5\n",
            best$iso, best$sex, best$std, best$pattern, best$M, best$kappa_V, 3.5 * best$kappa_V))
cat(sprintf("  kappa_V would have to shrink by a factor %.0f to reach V = 0.05 at theta_M = 3.5 (section A: below nominal for c >= 5 at V = 0.05)\n",
            best$kappa_V * 3.5 / 0.05))
cat(sprintf("  range of kappa_V over the %d configurations: %.3f to %.3f; range of the second largest r: %.3f to %.3f\n",
            nrow(resC), min(resC$kappa_V), max(resC$kappa_V), min(resC$r_2nd), max(resC$r_2nd)))
n <- if (best$iso == "KWT-nonKuwaiti") pop17_kwt(best$sex) else pop17(best$iso, best$sex)
lam <- if (best$pattern != "allcause") rep(1e-3, 17) else rate17(if (best$iso == "KWT-nonKuwaiti") "KWT" else best$iso, best$sex)
s <- stds[[best$std]]; w <- s / n; r <- w / max(w); M <- which.max(w)
th <- n * lam * 3.5 / (n[M] * lam[M]); rho <- s * lam / (s[M] * lam[M])
j2 <- order(r, decreasing = TRUE)[2]   # public version only: no table of the derived death rates
cat(sprintf("  stratum with the second largest r in this configuration (theta_M = 3.5): %s, r = %.3f, r^2 theta = %.3f\n",
            ages17[j2], r[j2], r[j2]^2 * th[j2]))
cat(sprintf("[elapsed %.0f s]\n\n", proc.time()[["elapsed"]] - t_start))

cat(sprintf("\n[total elapsed %.0f s]\n", proc.time()[["elapsed"]] - t_start))
