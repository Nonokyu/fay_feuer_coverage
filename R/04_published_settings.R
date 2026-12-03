# Exact coverage of the Fay-Feuer gamma interval (method G1 of Ng, Filardo and Zheng 2008) in the
# simulation settings of Ng et al. (2008, Comput Stat Data Anal 52:3501-3516, section 3.1, p. 3507):
# settings 7-9 (weights 0.75 and 0.05 x 5, all expected counts theta) as a function of theta, and
# settings 1-3 (weights {6,6,6,5,4,4}/31, expected counts lambda_i) at the published values and along
# a common scale factor (Supporting Information).
# Cells with equal weights are merged (their counts enter y, v and mu only through the sum).
# The limits depend on the data only, so in settings 7-9 the upper miss P(U < theta) is, between
# consecutive values of U on the lattice, the probability of a fixed set. Where that set is a down-set
# (U increasing in each count) the probability decreases in theta; U is not monotone at the 99% level
# for N_A = 0 and N_B = 0..2 (printed below), so the decrease is checked numerically inside each
# interval that matters. The sup is approached at right-limits theta -> U(a, b)+, and the theta-set
# where the upper miss exceeds alpha/2 is a union of intervals (b_j, t_j) found by root finding.
# Run from the repository root:  Rscript R/04_published_settings.R > output/04_published_settings.txt 2>&1
# Base R only; about 10 minutes.

upper_limit <- function(y, v, wm, alpha) {
  out <- (v + wm^2) / (2 * (y + wm)) * qchisq(1 - alpha / 2, 2 * (y + wm)^2 / (v + wm^2))
  out
}
lower_limit <- function(y, v, alpha) ifelse(y > 0, v / (2 * y) * qchisq(alpha / 2, 2 * y^2 / pmax(v, 1e-300)), 0)

# ---- Settings 7-9 structure: N_A ~ Pois(theta) weight 0.75, N_B ~ Pois(5 theta) weight 0.05 ---------
WA <- 0.75; WB <- 0.05; THMAX <- 50
na <- 0:(qpois(1 - 1e-15, THMAX) + 10); nb <- 0:(qpois(1 - 1e-15, 5 * THMAX) + 10)
Y <- outer(WA * na, WB * nb, `+`); V <- outer(WA^2 * na, WB^2 * nb, `+`)
lims <- lapply(c(0.10, 0.05, 0.01), function(a) list(alpha = a, U = upper_limit(Y, V, WA, a), L = lower_limit(Y, V, a)))
cat("== Settings 7-9 structure (weights 0.75 and 0.05 x 5, all cells theta; mu = theta) ==\n")
cat(sprintf("lattice N_A = 0..%d, N_B = 0..%d; neglected mass at theta = %d: %.1e (miss_at uses a window with all but 1e-14 of the mass per cell)\n", max(na), max(nb), THMAX,
            1 - ppois(max(na), THMAX) * ppois(max(nb), 5 * THMAX)))
for (l in lims) cat(sprintf("alpha = %.2f: U increasing in N_A and N_B: %s; L increasing in N_A and N_B: %s\n", l$alpha,
                            all(diff(l$U) > 0) && all(t(diff(t(l$U))) > 0),
                            all(diff(l$L) >= 0) && all(t(diff(t(l$L))) >= 0)))

for (l in lims) {
  ib <- which(t(diff(t(l$U))) <= 0, arr.ind = TRUE); ia <- which(diff(l$L) < 0, arr.ind = TRUE)
  if (nrow(ib)) cat(sprintf("alpha = %.2f: U decreases in N_B at (N_A, N_B) = %s\n", l$alpha,
                            paste(sprintf("(%d, %d->%d)", na[ib[, 1]], nb[ib[, 2]], nb[ib[, 2]] + 1), collapse = " ")))
  if (nrow(ia)) cat(sprintf("alpha = %.2f: L decreases from N_A = %s to N_A + 1 at %d lattice points, N_B = %d..%d, largest decrease %.2e\n",
                            l$alpha, paste(unique(na[ia[, 1]]), collapse = ","), nrow(ia), min(nb[ia[, 2]]), max(nb[ia[, 2]]), -min(diff(l$L))))
}
# miss probabilities at theta (lattice window carrying all but 1e-14 of the mass)
miss_at <- function(theta, l) {
  ia <- seq_len(min(length(na), qpois(1 - 1e-14, theta) + 6)); ib <- seq_len(min(length(nb), qpois(1 - 1e-14, 5 * theta) + 6))
  pr <- outer(dpois(na[ia], theta), dpois(nb[ib], 5 * theta))
  c(upper = sum(pr[l$U[ia, ib] < theta]), lower = sum(pr[l$L[ia, ib] > theta]))
}
# upper miss with the set {U <= cut} evaluated at theta: rows where U is increasing in N_B use
# findInterval; other rows are summed directly
upper_set_prob <- function(theta, cut, U, mono_row) {
  pa <- dpois(na, theta); keep <- pa > 1e-17
  out <- 0
  for (i in which(keep)) {
    pb <- if (mono_row[i]) { k <- findInterval(cut, U[i, ]) - 1; if (k >= 0) ppois(k, 5 * theta) else 0 }
          else sum(dpois(nb, 5 * theta)[U[i, ] <= cut])
    out <- out + pa[i] * pb
  }
  out
}
exceed_intervals <- function(l, lo = 0.01, hi = 40) {
  a2 <- l$alpha / 2; mono_row <- apply(l$U, 1, function(u) all(diff(u) > 0))
  b <- sort(unique(l$U[l$U > lo & l$U < hi]))
  pk <- vapply(b, function(t) upper_set_prob(t, t, l$U, mono_row), numeric(1))     # right-limit values (peaks)
  out <- NULL; nonmono <- 0; checked <- 0
  for (j in which(pk > 0.8 * a2)) {
    nxt <- if (j < length(b)) b[j + 1] else hi
    f <- function(t) upper_set_prob(t, b[j], l$U, mono_row) - a2
    inner <- vapply(seq(b[j], nxt, length.out = 12)[-1], f, numeric(1))
    checked <- checked + 1; if (any(diff(c(pk[j] - a2, inner)) > 1e-15)) nonmono <- nonmono + 1
    if (pk[j] <= a2) next
    end <- if (f(nxt) > 0) nxt else uniroot(f, c(b[j], nxt), tol = 1e-10)$root
    out <- rbind(out, c(start = b[j], end = end, peak = pk[j]))
  }
  cat(sprintf("   (level %.0f%%: %d breakpoints in (%g, %g); decrease inside the interval checked at 11 points for %d intervals with peak > 0.8 alpha/2: %d not decreasing)\n",
              100 * (1 - l$alpha), length(b), lo, hi, checked, nonmono))
  # merge intervals that touch
  if (!is.null(out)) {
    m <- out[1, , drop = FALSE]
    for (i in seq_len(nrow(out))[-1]) {
      k <- nrow(m)
      if (out[i, "start"] <= m[k, "end"] + 1e-12) { m[k, "end"] <- max(m[k, "end"], out[i, "end"]); m[k, "peak"] <- max(m[k, "peak"], out[i, "peak"]) }
      else m <- rbind(m, out[i, ])
    }
    out <- m
  }
  list(intervals = out, sup = max(pk), sup_at = b[which.max(pk)])
}

cat("\n-- Ng et al. theta = 2, 4, 10 (settings 7, 8, 9): exact miss in % (Left = lower limit above theta, Right = upper limit below theta)\n")
cat("level  theta  Left%    Right%   coverage%   binomial SE of Right at 10,000 reps (%)\n")
for (l in lims) for (th in c(2, 4, 10)) {
  m <- miss_at(th, l)
  cat(sprintf("%3.0f%%   %-5g  %6.3f   %6.3f   %7.3f     %.3f\n", 100 * (1 - l$alpha), th, 100 * m["lower"], 100 * m["upper"],
              100 * (1 - sum(m)), 100 * sqrt(m["upper"] * (1 - m["upper"]) / 1e4)))
}

# G1 rows of Ng et al. (2008), Tables 4 and 5 (transcribed from the PDF): Left%, Right% for settings 7, 8, 9
ng <- data.frame(level = rep(c(90, 95, 99), each = 3), theta = rep(c(2, 4, 10), 3),
                 left = c(2.07, 2.75, 3.52, 1.13, 1.26, 1.44, 0.20, 0.23, 0.30),
                 right = c(0.00, 1.94, 3.83, 0.00, 1.82, 2.11, 0.00, 0.00, 0.46))
cat("\n-- comparison with Ng et al. G1 (Tables 4-5, transcribed); z = (Ng - exact) / SE, SE = sqrt(p(1-p)/10000) at the exact p\n")
cat("level theta | Left: Ng  exact   z    | Right: Ng  exact   z\n")
zl <- zr <- numeric(0)
for (i in seq_len(nrow(ng))) {
  l <- lims[[match(ng$level[i], c(90, 95, 99))]]; m <- 100 * miss_at(ng$theta[i], l)
  sel <- 100 * sqrt(m["lower"] / 100 * (1 - m["lower"] / 100) / 1e4); ser <- 100 * sqrt(m["upper"] / 100 * (1 - m["upper"] / 100) / 1e4)
  z1 <- (ng$left[i] - m["lower"]) / sel; z2 <- if (ser > 0) (ng$right[i] - m["upper"]) / ser else NA
  zl <- c(zl, z1); zr <- c(zr, z2)
  cat(sprintf("%3d%%  %-4g  |       %5.2f %6.3f %5.2f |        %5.2f %6.3f %s\n", ng$level[i], ng$theta[i], ng$left[i], m["lower"], z1,
              ng$right[i], m["upper"], if (is.na(z2)) "  (SE 0)" else sprintf("%5.2f", z2)))
}
cat(sprintf("sum of z^2: Left %.2f (9 values; chi-square 9 df upper 5%% point %.2f), Right %.2f (%d values with SE > 0); Left values with Ng below exact: %d of 9\n",
            sum(zl^2), qchisq(0.95, 9), sum(zr^2, na.rm = TRUE), sum(!is.na(zr) & is.finite(zr)), sum(zl < 0)))

cat("\n-- theta where the upper miss exceeds alpha/2 (theta in (0.01, 40); exact intervals between lattice breakpoints)\n")
ex <- list()
for (l in lims) {
  e <- exceed_intervals(l); ex[[as.character(l$alpha)]] <- e
  cat(sprintf("level %.0f%%: sup of the upper miss %.4f%% (nominal %.2f%%, ratio %.3f), approached as theta -> %.4f+\n",
              100 * (1 - l$alpha), 100 * e$sup, 50 * l$alpha, e$sup / (l$alpha / 2), e$sup_at))
  if (is.null(e$intervals)) cat("   no theta with upper miss above alpha/2\n") else {
    cat(sprintf("   %d interval(s), total length %.4f:\n", nrow(e$intervals), sum(e$intervals[, "end"] - e$intervals[, "start"])))
    for (i in seq_len(nrow(e$intervals)))
      cat(sprintf("   (%.4f, %.4f)  peak %.4f%%\n", e$intervals[i, 1], e$intervals[i, 2], 100 * e$intervals[i, 3]))
  }
}

cat("\n-- two-sided coverage: inf over theta (grid 0.01..15 by 0.001 and 15..40 by 0.01, plus right-limits at U and left-limits at L breakpoints below 15)\n")
for (l in lims) {
  bu <- sort(unique(l$U[l$U > 0.01 & l$U < 15])); bl <- sort(unique(l$L[l$L > 0.01 & l$L < 15]))
  th <- sort(c(seq(0.01, 15, by = 0.001), seq(15.01, 40, by = 0.01), bu + 1e-9, bl - 1e-9))
  m <- t(vapply(th, miss_at, numeric(2), l = l))
  j <- which.max(rowSums(m)); below <- th[rowSums(m) > l$alpha]
  cat(sprintf("level %.0f%%: inf two-sided coverage %.4f%% at theta = %.4f (upper %.4f%%, lower %.4f%%); points below nominal: %d of %d%s\n",
              100 * (1 - l$alpha), 100 * (1 - sum(m[j, ])), th[j], 100 * m[j, 1], 100 * m[j, 2], length(below), length(th),
              if (length(below)) sprintf(" (theta from %.3f to %.3f)", min(below), max(below)) else ""))
  cat(sprintf("   sup lower miss %.4f%% at theta = %.4f\n", 100 * max(m[, 2]), th[which.max(m[, 2])]))
}

# Monte Carlo check: six separate cells (no merging), qgamma form, at the 99% sup point
set.seed(20261204)
l <- lims[[3]]; e <- ex[["0.01"]]; th <- e$sup_at + 1e-6
B <- 2e6
cnt <- sapply(1:6, function(i) rpois(B, th)); w <- c(0.75, rep(0.05, 5))
y <- drop(cnt %*% w); v <- drop(cnt %*% w^2)
U <- qgamma(0.995, shape = (y + 0.75)^2 / (v + 0.75^2), scale = (v + 0.75^2) / (y + 0.75))
mc <- mean(U < th)
cat(sprintf("\nMonte Carlo (seed 20261204, %g draws, six separate cells, qgamma) at theta = %.4f+1e-6, 99%%: upper miss %.4f%% (SE %.4f%%); exact %.4f%%\n",
            B, e$sup_at, 100 * mc, 100 * sqrt(mc * (1 - mc) / B), 100 * miss_at(th, l)["upper"]))

# ---- Settings 1-3: weights {6,6,6,5,4,4}/31, expected counts lambda_i ---------------------------
cat("\n== Settings 1-3 (weights {6,6,6,5,4,4}/31; equal weights merged: 6/31 x (l1+l2+l3), 5/31 x l4, 4/31 x (l5+l6)) ==\n")
lam <- list(s1 = c(1, 1, 2, 4, 5, 7), s2 = c(0.5, 0.5, 1, 2, 2.5, 3.5), s3 = c(2.5, 2.5, 5, 10, 12.5, 17.5))
wts <- c(6, 5, 4) / 31
exact_three <- function(th3, alpha) {
  r <- lapply(th3, function(t) 0:(qpois(1 - 1e-13, t) + 5))
  g <- as.matrix(expand.grid(r))
  p <- as.vector(outer(outer(dpois(r[[1]], th3[1]), dpois(r[[2]], th3[2])), dpois(r[[3]], th3[3])))  # expand.grid order
  y <- drop(g %*% wts); v <- drop(g %*% wts^2); mu <- sum(wts * th3)
  U <- upper_limit(y, v, max(wts), alpha); L <- lower_limit(y, v, alpha)
  c(lower = sum(p[L > mu]), upper = sum(p[U < mu]), mass = sum(p))
}
cat("setting level  Left%    Right%   coverage%  (mu = sum w theta; retained mass)\n")
for (s in names(lam)) {
  th3 <- c(sum(lam[[s]][1:3]), lam[[s]][4], sum(lam[[s]][5:6]))
  for (a in c(0.10, 0.05, 0.01)) {
    m <- exact_three(th3, a)
    cat(sprintf("%-7s %3.0f%%   %6.3f   %6.3f   %7.3f    (mu = %.3f; mass %.12f)\n", s, 100 * (1 - a), 100 * m["lower"],
                100 * m["upper"], 100 * (1 - m["lower"] - m["upper"]), sum(wts * th3), m["mass"]))
  }
}
ng13 <- c(3.81, 3.28, 1.82, 1.40, 0.36, 0.24, 3.33, 2.37, 1.68, 1.12, 0.37, 0.12, 4.03, 3.74, 1.97, 1.86, 0.34, 0.33)
cat("Ng et al. G1 (Tables 1-2, transcribed), Left%/Right% in the same order (s1 90/95/99, s2, s3):\n")
for (k in 1:9) cat(sprintf("   %s %s: Ng %.2f / %.2f\n", names(lam)[(k - 1) %/% 3 + 1], c("90%", "95%", "99%")[(k - 1) %% 3 + 1], ng13[2 * k - 1], ng13[2 * k]))
cat("\n-- settings 1-3 shape scaled by s (lambda_i = s * lambda_i of setting 1), s = 0.02..5 by 0.01 (grid only)\n")
ss <- seq(0.02, 5, by = 0.01)
base <- c(4, 4, 12)
for (a in c(0.10, 0.05, 0.01)) {
  m <- t(vapply(ss, function(s) exact_three(s * base, a)[1:2], numeric(2)))
  cat(sprintf("level %.0f%%: max upper miss %.4f%% at s = %.2f (nominal %.2f%%); s with upper miss above nominal: %d of %d; min two-sided coverage %.4f%% at s = %.2f\n",
              100 * (1 - a), 100 * max(m[, 2]), ss[which.max(m[, 2])], 50 * a, sum(m[, 2] > a / 2), length(ss),
              100 * (1 - max(rowSums(m))), ss[which.max(rowSums(m))]))
}
