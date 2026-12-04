# Assumption-free check of the finite-configuration values that the article reports from the
# threshold method of R/02b_finite_exact.R (alpha = 0.05: U and L increasing in N1) and the interval method
# of R/02d_levels_map.R (alpha = 0.10, 0.05, 0.01, 0.001: {N1 : U < mu} an integer interval for each N2).
# Each value is recomputed by a double sum over a window: the Poisson probabilities of ALL lattice points
# (n1, n2) of the window are added, U and L are evaluated at every point (chi-square form of R/01), and no
# monotonicity, interval structure or early stopping is used. The true error lies in
# [S, S + (1 - retained mass)], S the sum over the miss points of the window; the outside mass is computed
# with ppois. Values compared (with the output lines of the recorded values):
#   A  two-weight table (Table S2 of the Supporting Information), panel A, refined minima of the upper one-sided coverage (output/02b_finite_exact.txt l. 32-39).
#      (The grid minima, the share below 0.975 and "Lower, min" of panel A come from the double sum of R/01.)
#   B  two-weight table, panel B (02b l. 89-92, 95): two-sided coverage, upper and lower errors at the reported theta2,
#      and "Upper, min" (minimum of the upper coverage over the same theta2 grid), plus the whole grid.
#   F  maps by level (Figure 2 of the article): maximum over the search grid of the upper error ratio, 4 levels x 10 r x 8 c
#      (alpha = 0.05 rows r = 1e-6 ... 0.3 of R/02b: 02b l. 44-52 and 55-63; other rows and levels: R/02d).
#   X  The moderate configuration example of Section 3 (Proposition 2) (r = 0.01, c = 3, alpha = 0.05: 0.02916) and an independently computed point
#      (r = 0.01, theta1 = 300, theta2 = 3.44: 0.0289210428).
#   S  81-cell map (SI Section S3.1): the 81 cells of R/02b (02b l. 44-52, 55-63).
# The recorded outputs print the maximizing theta2 to 2 decimals (3 in panel A), fewer than the search
# step 0.0005. For each cell the script rebuilds the search grid of R/02b/R/02d (coarse grid and the +-0.03
# refinement around every coarse point near the printed theta2), keeps the points that round to the printed
# theta2 (the refinement neighbourhood), evaluates the structural method (functions copied from R/02b and
# R/02d) at all of them, and takes as theta2* the point with the largest value among those that reproduce
# the recorded value to its printed digits. The double sum is evaluated at theta2* (direct masks) and on the
# whole neighbourhood (sorted partial sums per column; no structure of U is used).
# Structural assumptions are checked on every window: U and L nondecreasing in n1 for each n2; U
# quasi-convex in n1 (no decrease after an increase), which makes {n1 : U < mu} an interval for every mu;
# L <= U; and {n1 : U < mu} an interval for each n2 at every evaluated mu.
# Run from the repository root:  Rscript R/02e_direct_check.R > output/02e_direct_check.txt 2>&1
# Optional argument: number of worker processes (default min(4, cores); package parallel of base R).
# Base R only; the run time is printed at the end.

args <- commandArgs(trailingOnly = TRUE)
CORES <- if (length(args)) as.integer(args[1]) else min(4L, parallel::detectCores())
K_SD <- 8; K_ADD <- 20          # window: mean -/+ 8 SD -/+ 20 for N1 and (lower end) N2; N2 upper end qpois(1 - 1e-15) + 10
CHUNK <- 2e6                    # lattice points per block (memory bound)
t_start <- proc.time()

# ---- recorded outputs -------------------------------------------------------------------------------------
rl <- function(file, ln, rx) {
  s <- readLines(file.path("output", file), warn = FALSE)[ln]
  if (is.na(s) || !grepl(rx, s, perl = TRUE)) stop(sprintf("output/%s line %d does not match /%s/", file, ln, rx))
  s
}
row_nums <- function(s) as.numeric(strsplit(trimws(sub("^r=\\S+", "", s)), "\\s+")[[1]])
row_r <- function(s) as.numeric(sub("^r=(\\S+).*$", "\\1", s))
read_map <- function(file, val_lines, th_lines) {
  v <- lapply(val_lines, function(ln) rl(file, ln, "^r=[0-9.e-]+\\s+[0-9]"))
  t <- lapply(th_lines, function(ln) rl(file, ln, "^r=[0-9.e-]+\\s+[0-9]"))
  r <- sapply(v, row_r); stopifnot(all(r == sapply(t, row_r)))
  list(r = r, val = t(sapply(v, row_nums)), th = t(sapply(t, row_nums)), val_lines = val_lines, th_lines = th_lines)
}
F02B <- "02b_finite_exact.txt"; F02D <- c(`0.1` = "02d_levels_map_a010_005.txt", `0.05` = "02d_levels_map_a010_005.txt",
                                          `0.01` = "02d_levels_map_a001.txt", `0.001` = "02d_levels_map_a0001.txt")
invisible(rl(F02B, 43, "^\\s+c=0\\.1\\s+c=0\\.3\\s+c=1\\s+c=3\\s+c=10\\s+c=30\\s+c=100\\s+c=1000\\s+c=10000\\s*$"))
MAP_B <- read_map(F02B, 44:52, 55:63); CS_B <- c(0.1, 0.3, 1, 3, 10, 30, 100, 1000, 1e4)
MAP_D <- list(`0.1` = read_map(F02D[["0.1"]], 10:19, 22:31), `0.05` = read_map(F02D[["0.05"]], 56:58, 61:63),
              `0.01` = read_map(F02D[["0.01"]], 10:19, 22:31), `0.001` = read_map(F02D[["0.001"]], 10:19, 22:31))
for (a in names(MAP_D)) invisible(rl(F02D[[a]], c(`0.1` = 8, `0.05` = 54, `0.01` = 8, `0.001` = 8)[[a]], "^sup upper miss / \\(alpha/2\\)"))
CS_D <- c(0.1, 0.3, 1, 3, 10, 30, 100, 1000)
R_FIG <- c(1e-6, 1e-4, 1e-3, 0.01, 0.03, 0.05, 0.067, 0.1, 0.2, 0.3)

# ---- structural methods: copied from R/02b_finite_exact.R (prefix b_) and R/02d_levels_map.R (prefix d_) ----
# Identical to those scripts except the names and the explicit default alpha = 0.05 of R/02b.
b_upper_limit <- function(y, v, k = 1, alpha = 0.05)
  qgamma(1 - alpha / 2, shape = (y + k)^2 / (v + k^2), scale = (v + k^2) / (y + k))
b_lower_limit <- function(y, v, alpha = 0.05) {
  out <- numeric(length(y)); pos <- y > 0
  out[pos] <- qgamma(alpha / 2, shape = y[pos]^2 / v[pos], scale = v[pos] / y[pos])
  out
}
b_threshold_upper <- function(r, s, q, mu, k = 1, alpha = 0.05) {
  x <- pmax(0, mu - s)
  for (it in 1:5) x <- pmax(0, x + mu - b_upper_limit(x + s, r * x + q, k, alpha))
  N <- ceiling(x / r)
  repeat { bad <- b_upper_limit(r * N + s, r^2 * N + q, k, alpha) < mu; if (!any(bad)) break; N[bad] <- N[bad] + 1 }
  repeat { ok <- N > 0; ok[ok] <- b_upper_limit(r * (N[ok] - 1) + s[ok], r^2 * (N[ok] - 1) + q[ok], k, alpha) >= mu
           if (!any(ok)) break; N[ok] <- N[ok] - 1 }
  N
}
b_threshold_lower <- function(r, s, q, mu, alpha = 0.05) {
  x <- pmax(0, mu - s)
  for (it in 1:5) x <- pmax(0, x + mu - b_lower_limit(x + s, r * x + q, alpha))
  N <- floor(x / r)
  repeat { bad <- N >= 0; bad[bad] <- b_lower_limit(r * N[bad] + s[bad], r^2 * N[bad] + q[bad], alpha) > mu
           if (!any(bad)) break; N[bad] <- N[bad] - 1 }
  repeat { ok <- b_lower_limit(r * (N + 1) + s, r^2 * (N + 1) + q, alpha) <= mu; if (!any(ok)) break; N[ok] <- N[ok] + 1 }
  N
}
b_n_max <- function(t2) qpois(1 - 1e-15, t2) + 10
b_miss_probs <- function(r, t1, t2, k = 1, alpha = 0.05, lower = TRUE) {
  n <- 0:b_n_max(t2); p <- dpois(n, t2); mu <- r * t1 + t2
  up <- sum(p * ppois(b_threshold_upper(r, n, n, mu, k, alpha) - 1, t1))
  lo <- if (lower) sum(p * ppois(b_threshold_lower(r, n, n, mu, alpha), t1, lower.tail = FALSE)) else NA
  c(upper = up, lower = lo)
}
d_upper_limit <- function(y, v, alpha)
  qgamma(1 - alpha / 2, shape = (y + 1)^2 / (v + 1), scale = (v + 1) / (y + 1))
d_u_of_x <- function(x, n, r, alpha) d_upper_limit(x + n, r * x + n, alpha)
d_threshold_increasing <- function(r, n, mu, alpha, N0 = 0) {
  x <- pmax(r * N0, mu - n)
  for (it in 1:8) {
    u <- d_u_of_x(x, n, r, alpha); d <- (d_u_of_x(x + 1e-5, n, r, alpha) - u) / 1e-5
    x <- pmax(r * N0, x + (mu - u) / pmax(d, 0.05))
  }
  N <- pmax(N0, ceiling(x / r))
  repeat { bad <- d_u_of_x(r * N, n, r, alpha) < mu; if (!any(bad)) break; N[bad] <- N[bad] + 1 }
  repeat { ok <- N > N0; ok[ok] <- d_u_of_x(r * (N[ok] - 1), n[ok], r, alpha) >= mu
           if (!any(ok)) break; N[ok] <- N[ok] - 1 }
  N
}
d_threshold_bisect <- function(r, k, mu, alpha, N0) {
  if (d_u_of_x(r * N0, k, r, alpha) >= mu) return(N0)
  a <- N0; step <- max(1, ceiling(1 / r))
  b <- N0 + step; while (d_u_of_x(r * b, k, r, alpha) < mu) { a <- b; step <- 2 * step; b <- N0 + step }
  while (b - a > 1) { m <- a + (b - a) %/% 2; if (d_u_of_x(r * m, k, r, alpha) >= mu) b <- m else a <- m }
  b
}
d_x_min_of <- function(n, r, alpha) vapply(n, function(k) {
  if (k > 10) return(0)
  o <- optimize(d_u_of_x, c(0, 3), n = k, r = r, alpha = alpha, tol = 1e-10)
  if (d_u_of_x(0, k, r, alpha) - o$objective > 1e-9) o$minimum else 0
}, numeric(1))
d_miss_upper <- function(t2, r, t1, alpha, xm) {
  n <- 0:(qpois(1 - 1e-15, t2) + 10); mu <- r * t1 + t2
  xmn <- xm[pmin(n + 1, length(xm))]
  mono <- xmn == 0
  out <- numeric(length(n))
  if (any(mono)) out[mono] <- ppois(d_threshold_increasing(r, n[mono], mu, alpha) - 1, t1)
  for (i in which(!mono)) {
    k <- n[i]; Nf <- floor(xmn[i] / r)
    if (d_u_of_x(r * (Nf + 1), k, r, alpha) >= mu && d_u_of_x(r * Nf, k, r, alpha) >= mu) next
    if (d_u_of_x(0, k, r, alpha) < mu) lo <- 0 else if (d_u_of_x(r * Nf, k, r, alpha) >= mu) lo <- Nf + 1 else {
      a <- 0; b <- Nf
      while (b - a > 1) { m <- (a + b) %/% 2; if (d_u_of_x(r * m, k, r, alpha) >= mu) a <- m else b <- m }
      lo <- b
    }
    hi <- d_threshold_bisect(r, k, mu, alpha, N0 = Nf + 1)
    out[i] <- ppois(hi - 1, t1) - ppois(lo - 1, t1)
  }
  sum(dpois(n, t2) * out)
}
# search grid of sup_upper() in R/02b and R/02d, and the +-0.03 refinement around a coarse point
search_grid <- function(r, t1) c(seq(0.02, 60, by = 0.02), exp(seq(log(60), log(max(60, min(3 * r * t1, 1e4))), length.out = 81))[-1])
fine_of <- function(g) seq(max(0.0005, g - 0.03), g + 0.03, by = 0.0005)
neighbourhood <- function(r, t1, t_print, h) {
  G <- search_grid(r, t1); near <- G[abs(G - t_print) <= 0.03 + h]
  x <- c(G, unlist(lapply(near, fine_of))); sort(unique(x[abs(x - t_print) <= h]))
}

# ---- items (one per reported value or row) ------------------------------------------------------------------
items <- list()
add <- function(...) items[[length(items) + 1]] <<- list(...)
# A: two-weight table, panel A, refined minima (02b section 3; same sup_upper as the 02b map)
for (ln in 32:39) {
  s <- rl(F02B, ln, "^r = [0-9.e-]+\\s+c = [0-9]+\\s*: grid min coverage .* refined inf [0-9.]+ \\(theta2 [0-9.]+\\)$")
  r <- as.numeric(sub("^r = (\\S+).*$", "\\1", s)); cc <- as.numeric(sub("^.*c = ([0-9]+).*$", "\\1", s))
  cov <- as.numeric(sub("^.*refined inf ([0-9.]+) .*$", "\\1", s)); th <- as.numeric(sub("^.*\\(theta2 ([0-9.]+)\\)$", "\\1", s))
  add(block = "A", kind = "cand", method = "02b", alpha = 0.05, r = r, c = cc, t1 = cc / r, t_print = th, h = 0.0005 + 1e-9,
      rec = 1 - cov, tol = 0.5e-5 + 1e-12, rec_txt = sprintf("cov %.5f", cov), below = cov < 0.975, src = sprintf("02b l.%d", ln))
}
# B: two-weight table, panel B (02b section 5, rows used by R/06c)
TH_B <- sort(unique(c(seq(2.5, 4, by = 0.001), seq(0.05, 60, by = 0.05))))
for (ln in c(89, 90, 91, 92, 95)) {
  s <- rl(F02B, ln, "^r = [0-9.e-]+\\s+c = [0-9]+\\s+theta1 = [0-9.e+]+\\s+: two-sided ")
  g <- function(rx) as.numeric(sub(rx, "\\1", s))
  r <- g("^r = (\\S+).*$"); cc <- g("^.*c = ([0-9]+) .*$")
  add(block = "B", kind = "B", method = "02b", alpha = 0.05, r = r, c = cc, t1 = cc / r, t_rep = g("^.*at theta2 = ([0-9.]+) .*$"),
      two = g("^.*two-sided ([0-9.]+) at.*$"), up = g("^.*upper miss ([0-9.]+),.*$"), lo = g("^.*lower miss ([0-9.]+)\\).*$"),
      one = g("^.*upper one-sided min ([0-9.]+)$"), grid = TH_B, src = sprintf("02b l.%d", ln))
}
# F: maps by level (and S: 81-cell map)
for (a in c(0.1, 0.05, 0.01, 0.001)) for (i in seq_along(R_FIG)) for (j in seq_along(CS_D)) {
  r <- R_FIG[i]; cc <- CS_D[j]
  if (a == 0.05 && r %in% MAP_B$r) {
    k <- which(MAP_B$r == r); v <- MAP_B$val[k, j]; th <- MAP_B$th[k, j]
    add(block = "F", kind = "cand", method = "02b", alpha = a, r = r, c = cc, t1 = cc / r, t_print = th, h = 0.005 + 1e-9,
        rec = v, tol = 0.5e-5 + 1e-12, rec_txt = sprintf("%.5f", v), below = v > 0.025, src = sprintf("02b l.%d/%d", MAP_B$val_lines[k], MAP_B$th_lines[k]))
  } else {
    M <- MAP_D[[as.character(a)]]; k <- which(M$r == r); v <- M$val[k, j]; th <- M$th[k, j]
    add(block = "F", kind = "cand", method = "02d", alpha = a, r = r, c = cc, t1 = cc / r, t_print = th, h = 0.005 + 1e-9,
        rec = v * a / 2, tol = 0.5e-4 * a / 2 + 1e-12, rec_txt = sprintf("ratio %.4f", v), below = v > 1,
        src = sprintf("%s l.%d/%d", sub("_levels_map", "", sub(".txt", "", F02D[[as.character(a)]])), M$val_lines[k], M$th_lines[k]))
  }
}
for (i in seq_along(MAP_B$r)) for (j in seq_along(CS_B)) {
  r <- MAP_B$r[i]; cc <- CS_B[j]; v <- MAP_B$val[i, j]
  add(block = "S", kind = "cand", method = "02b", alpha = 0.05, r = r, c = cc, t1 = cc / r, t_print = MAP_B$th[i, j], h = 0.005 + 1e-9,
      rec = v, tol = 0.5e-5 + 1e-12, rec_txt = sprintf("%.5f", v), below = v > 0.025, src = sprintf("02b l.%d/%d", MAP_B$val_lines[i], MAP_B$th_lines[i]))
}
# X: an independently computed point (not a maximizer)
add(block = "X", kind = "pt", method = "none", alpha = 0.05, r = 0.01, c = 3, t1 = 300, t_pt = 3.44, expect = 0.0289210428)
for (k in seq_along(items)) if (items[[k]]$kind == "cand") items[[k]]$cand <- with(items[[k]], neighbourhood(r, t1, t_print, h))

# ---- one job per (alpha, r, theta1): structural values, then the double sum over the window -------------------
lattice <- function(alpha, r, t1, pts, grid, lo_grid) {
  n1 <- max(0, floor(t1 - K_SD * sqrt(t1) - K_ADD)):ceiling(t1 + K_SD * sqrt(t1) + K_ADD)
  th <- c(pts, grid)
  n2 <- max(0, floor(min(th) - K_SD * sqrt(min(th)) - K_ADD)):(qpois(1 - 1e-15, max(th)) + 10)
  p1 <- dpois(n1, t1); m1 <- length(n1); m2 <- length(n2)
  out1 <- (if (n1[1] > 0) ppois(n1[1] - 1, t1) else 0) + ppois(n1[m1], t1, lower.tail = FALSE)
  mu_p <- r * t1 + pts; mu_g <- r * t1 + grid; np <- length(pts); ng <- length(grid)
  Fu_p <- Fl_p <- matrix(0, m2, np); Fu_g <- matrix(0, m2, ng); Fl_g <- if (lo_grid) matrix(0, m2, ng) else NULL
  first <- matrix(Inf, m2, np); last <- matrix(-Inf, m2, np); cnt <- matrix(0, m2, np)
  lastU <- lastL <- rep(NA_real_, m2); inc_seen <- rep(FALSE, m2)
  monoU <- monoL <- qcU <- rep(0, m2); magU <- magL <- magQ <- rep(0, m2); LgtU <- 0
  B <- max(1000, floor(CHUNK / m2))
  for (s in seq(1, m1, by = B)) {
    idx <- s:min(m1, s + B - 1); a <- n1[idx]; pc <- p1[idx]
    for (k in seq_len(m2)) {
      y <- r * a + n2[k]; v <- r^2 * a + n2[k]                                # as outer(r * n1, n2, `+`) in R/01
      U <- (v + 1) / (2 * (y + 1)) * qchisq(1 - alpha / 2, 2 * (y + 1)^2 / (v + 1))
      L <- numeric(length(y)); pos <- y > 0; L[pos] <- v[pos] / (2 * y[pos]) * qchisq(alpha / 2, 2 * y[pos]^2 / v[pos])
      # structural checks along n1 (blocks joined through the last value of the previous block)
      dU <- diff(c(lastU[k], U)); dL <- diff(c(lastL[k], L)); if (is.na(lastU[k])) { dU <- dU[-1]; dL <- dL[-1] }
      negU <- dU < 0; monoU[k] <- monoU[k] + sum(negU); if (any(negU)) magU[k] <- max(magU[k], -dU[negU])
      negL <- dL < 0; monoL[k] <- monoL[k] + sum(negL); if (any(negL)) magL[k] <- max(magL[k], -dL[negL])
      fp <- if (inc_seen[k]) 0 else { w <- which(dU > 0); if (length(w)) w[1] else Inf }
      viol <- negU & seq_along(dU) > fp; qcU[k] <- qcU[k] + sum(viol); if (any(viol)) magQ[k] <- max(magQ[k], -dU[viol])
      if (is.finite(fp)) inc_seen[k] <- TRUE
      LgtU <- LgtU + sum(L > U); lastU[k] <- U[length(U)]; lastL[k] <- L[length(L)]
      # direct masks at the reported theta2
      for (j in seq_len(np)) {
        m <- U < mu_p[j]; Fu_p[k, j] <- Fu_p[k, j] + sum(pc[m]); Fl_p[k, j] <- Fl_p[k, j] + sum(pc[L > mu_p[j]])
        w <- which(m); if (length(w)) { first[k, j] <- min(first[k, j], idx[w[1]]); last[k, j] <- max(last[k, j], idx[w[length(w)]]); cnt[k, j] <- cnt[k, j] + length(w) }
      }
      # neighbourhood / grid: partial sums of p1 in the order of U (resp. L); same sums, no structure used
      if (ng) {
        o <- order(U); Fu_g[k, ] <- Fu_g[k, ] + c(0, cumsum(pc[o]))[findInterval(mu_g, U[o], left.open = TRUE) + 1]
        if (lo_grid) { o <- order(L); tl <- rev(cumsum(rev(pc[o]))); Fl_g[k, ] <- Fl_g[k, ] + c(tl, 0)[findInterval(mu_g, L[o]) + 1] }
      }
    }
  }
  out_of <- function(t2) { o2 <- (if (n2[1] > 0) ppois(n2[1] - 1, t2) else 0) + ppois(n2[m2], t2, lower.tail = FALSE); out1 + o2 - out1 * o2 }
  mix <- function(F, t2s) if (length(t2s)) colSums(outer(n2, t2s, dpois) * F) else numeric(0)
  list(up_p = mix(Fu_p, pts), lo_p = mix(Fl_p, pts), up_g = mix(Fu_g, grid), lo_g = if (lo_grid) mix(Fl_g, grid) else NULL,
       out_p = vapply(pts, out_of, 0), out_g = vapply(grid, out_of, 0),
       int_viol = colSums((cnt > 0) & (last - first + 1 != cnt)), npts_lattice = m1 * m2, m1 = m1, m2 = m2,
       chk = list(cols = m2, monoU = sum(monoU > 0), magU = max(magU), maxn2U = if (any(monoU > 0)) max(n2[monoU > 0]) else NA,
                  magU_gt10 = max(c(0, magU[n2 > 10])), monoL = sum(monoL > 0), magL = max(magL), qcU = sum(qcU > 0), magQ = max(magQ),
                  LgtU = LgtU, intv = sum((cnt > 0) & (last - first + 1 != cnt)), intv_cols = m2 * np),
       sum_p1_err = sum(p1) - (1 - out1))
}
run_job <- function(job) {
  t0 <- proc.time()[3]; alpha <- job$alpha; r <- job$r; t1 <- job$t1
  xm <- if (any(vapply(job$items, function(it) it$method == "02d", TRUE))) d_x_min_of(0:200, r, alpha) else NULL
  sval <- function(method, t2) if (method == "02b") b_miss_probs(r, t1, t2, alpha = alpha, lower = FALSE)[["upper"]] else d_miss_upper(t2, r, t1, alpha, xm)
  its <- job$items; pts <- numeric(0); grid <- numeric(0); lo_grid <- FALSE
  for (k in seq_along(its)) {
    it <- its[[k]]
    if (it$kind == "cand") {
      sv <- vapply(it$cand, function(t) sval(it$method, t), 0); ok <- abs(sv - it$rec) <= it$tol
      j <- if (any(ok)) which(ok)[which.max(sv[ok])] else which.max(sv)
      it$t2 <- it$cand[j]; it$s_val <- sv[j]; it$s_nbr <- sv; it$match <- any(ok); it$nbr_exceeds <- max(sv) > it$rec + it$tol
      pts <- c(pts, it$t2); grid <- c(grid, it$cand)
    } else if (it$kind == "B") {
      sm <- t(vapply(it$grid, function(t) b_miss_probs(r, t1, t, alpha = alpha), numeric(2)))
      jr <- which(abs(it$grid - it$t_rep) < 1e-9); ju <- which.max(sm[, 1])
      it$s_grid <- sm; it$s_rep <- sm[jr, ]; it$t2u <- it$grid[ju]; it$s_upmax <- sm[ju, 1]; it$s_two_arg <- it$grid[which.max(rowSums(sm))]
      pts <- c(pts, it$t_rep, it$t2u); grid <- c(grid, it$grid); lo_grid <- TRUE
    } else pts <- c(pts, it$t_pt)
    its[[k]] <- it
  }
  pts <- unique(pts); grid <- unique(grid)
  lat <- lattice(alpha, r, t1, pts, grid, lo_grid)
  at_p <- function(t) which(pts == t)[1]; at_g <- function(t) match(t, grid)
  for (k in seq_along(its)) {
    it <- its[[k]]
    if (it$kind == "cand") {
      jp <- at_p(it$t2); it$d_val <- lat$up_p[jp]; it$d_out <- lat$out_p[jp]; it$d_int <- lat$int_viol[jp]
      g <- lat$up_g[at_g(it$cand)]; it$d_nbr_max <- max(g); it$nbr_diff <- max(abs(g - it$s_nbr)); it$sort_vs_mask <- abs(lat$up_g[at_g(it$t2)] - it$d_val)
      it$d_nbr_out <- max(lat$out_g[at_g(it$cand)])
    } else if (it$kind == "B") {
      jr <- at_p(it$t_rep); ju <- at_p(it$t2u)
      it$d_up <- lat$up_p[jr]; it$d_lo <- lat$lo_p[jr]; it$d_out <- lat$out_p[jr]; it$d_upu <- lat$up_p[ju]; it$d_outu <- lat$out_p[ju]
      it$d_int <- max(lat$int_viol[c(jr, ju)])
      gi <- at_g(it$grid); gu <- lat$up_g[gi]; gl <- lat$lo_g[gi]
      it$grid_diff_up <- max(abs(gu - it$s_grid[, 1])); it$grid_diff_lo <- max(abs(gl - it$s_grid[, 2])); it$grid_out <- max(lat$out_g[gi])
      it$d_two_min <- 1 - max(gu + gl); it$d_two_arg <- it$grid[which.max(gu + gl)]; it$d_upmax <- max(gu); it$d_upmax_arg <- it$grid[which.max(gu)]
      it$sort_vs_mask <- max(abs(gu[match(it$t_rep, it$grid)] - it$d_up), abs(gl[match(it$t_rep, it$grid)] - it$d_lo))
    } else { jp <- at_p(it$t_pt); it$d_val <- lat$up_p[jp]; it$d_out <- lat$out_p[jp]; it$d_int <- lat$int_viol[jp] }
    it$s_grid <- NULL; its[[k]] <- it
  }
  list(alpha = alpha, r = r, t1 = t1, items = its, chk = lat$chk, size = lat$npts_lattice, m1 = lat$m1, m2 = lat$m2,
       sum_p1_err = lat$sum_p1_err, time = proc.time()[3] - t0)
}
key <- vapply(items, function(it) sprintf("%g|%.17g|%.17g", it$alpha, it$r, it$t1), "")
jobs <- lapply(split(seq_along(items), factor(key, levels = unique(key))), function(ix)
  list(alpha = items[[ix[1]]]$alpha, r = items[[ix[1]]]$r, t1 = items[[ix[1]]]$t1, items = items[ix]))
est <- vapply(jobs, function(j) (2 * K_SD * sqrt(j$t1) + 2 * K_ADD + 1) *
  (max(vapply(j$items, function(it) max(c(it$cand, it$grid, it$t_pt)), 0)) + 30), 0)
jobs <- jobs[order(-est)]

cat("== 0. Settings ==\n")
cat(sprintf("window: N1 in mean -/+ %d SD -/+ %d; N2 from max(0, min theta2 - %d SD - %d) to qpois(1 - 1e-15, max theta2) + 10; blocks of <= %g points; %d worker processes\n",
            K_SD, K_ADD, K_SD, K_ADD, CHUNK, CORES))
cat(sprintf("%d items (cells or rows), %d jobs (alpha, r, theta1), each one window\n", length(items), length(jobs)))
# the chi-square form of R/01 and the qgamma forms of R/02b and R/02d give the same U and L
set.seed(1); chk_n <- 0; chk_b <- 0; chk_d <- 0; chk_l <- 0; rel <- 0
for (cf in list(c(1e-6, 1e8), c(1e-4, 1e6), c(0.01, 300), c(0.3, 1))) for (a in c(0.1, 0.05, 0.01, 0.001)) {
  r <- cf[1]; t1 <- cf[2]; N <- round(t1 + sqrt(t1) * rnorm(2000)); N <- pmax(N, 0); n <- sample(0:40, 2000, TRUE)
  y <- r * N + n; v <- r^2 * N + n
  U01 <- (v + 1) / (2 * (y + 1)) * qchisq(1 - a / 2, 2 * (y + 1)^2 / (v + 1)); pos <- y > 0
  L01 <- numeric(length(y)); L01[pos] <- v[pos] / (2 * y[pos]) * qchisq(a / 2, 2 * y[pos]^2 / v[pos])
  chk_n <- chk_n + length(y); chk_b <- chk_b + sum(U01 != b_upper_limit(y, v, alpha = a)); chk_l <- chk_l + sum(L01 != b_lower_limit(y, v, alpha = a))
  chk_d <- chk_d + sum(U01 != d_u_of_x(r * N, n, r, a))
  rel <- max(rel, abs(U01 / b_upper_limit(y, v, alpha = a) - 1), abs(U01 / d_u_of_x(r * N, n, r, a) - 1), abs(L01[pos] / b_lower_limit(y, v, alpha = a)[pos] - 1))
}
cat(sprintf("U and L, chi-square form of R/01 vs qgamma forms, %d random lattice points (4 configurations x 4 levels): U differs from R/02b in %d, from R/02d (v = r (r N1) + n) in %d; L differs from R/02b in %d; largest relative difference %.1e (rounding)\n",
            chk_n, chk_b, chk_d, chk_l, rel))

res <- parallel::mclapply(jobs, run_job, mc.cores = CORES, mc.preschedule = FALSE)
if (any(vapply(res, inherits, TRUE, "try-error"))) { print(res[vapply(res, inherits, TRUE, "try-error")]); stop("a job failed") }
its <- unlist(lapply(res, `[[`, "items"), recursive = FALSE)
blk <- function(b) its[vapply(its, function(it) it$block == b, TRUE)]
ord <- function(L, keys) L[do.call(order, lapply(keys, function(k) vapply(L, function(it) as.numeric(it[[k]]), 0)))]
cat(sprintf("lattice points summed (all jobs): %.3g; largest window %d x %d (r = %g, theta1 = %g)\n", sum(vapply(res, `[[`, 0, "size")),
            res[[which.max(vapply(res, `[[`, 0, "size"))]]$m1, res[[which.max(vapply(res, `[[`, 0, "size"))]]$m2,
            res[[which.max(vapply(res, `[[`, 0, "size"))]]$r, res[[which.max(vapply(res, `[[`, 0, "size"))]]$t1))
cat(sprintf("max |sum of dpois over the N1 window - (1 - outside mass by ppois)|: %.1e\n", max(abs(vapply(res, `[[`, 0, "sum_p1_err")))))

cmp <- list()                      # block, value label, structural, double, outside mass, reported-below flag, lower-bound miss, threshold
reg <- function(block, struct, dbl, out, below, thr, lab) cmp[[length(cmp) + 1]] <<- list(block = block, s = struct, d = dbl, out = out, below = below, thr = thr, lab = lab)
fmt_line <- function(it, tag) sprintf("%-2s a=%-5g r=%-6g c=%-5g th1=%-9.4g th2*=%-11.6f %-14s struct %.10f double %.10f diff %+.1e 1-mass %.1e%s",
  tag, it$alpha, it$r, it$c, it$t1, it$t2, it$rec_txt, it$s_val, it$d_val, it$d_val - it$s_val, it$d_out,
  paste0(if (!it$match) " RECORDED VALUE NOT REPRODUCED" else "", if (it$nbr_exceeds) sprintf(" (a neighbourhood point not in the search grid gives struct %.10f, double %.10f)", max(it$s_nbr), it$d_nbr_max) else "",
         if (it$d_int > 0) sprintf(" NON-INTERVAL miss set in %d columns", it$d_int) else ""))
nbr_note <- function(L) {
  cat(sprintf("  neighbourhood points per cell: %d to %d; recorded value reproduced by the structural method at a neighbourhood point: %d of %d; ",
              min(vapply(L, function(it) length(it$cand), 0)), max(vapply(L, function(it) length(it$cand), 0)), sum(vapply(L, `[[`, TRUE, "match")), length(L)))
  cat(sprintf("max over the neighbourhoods of |double - structural| %.1e; |sorted partial sums - direct mask| at theta2* %.1e; neighbourhood max above the recorded value: %d\n",
              max(vapply(L, `[[`, 0, "nbr_diff")), max(vapply(L, `[[`, 0, "sort_vs_mask")), sum(vapply(L, `[[`, TRUE, "nbr_exceeds"))))
}

cat("\n== 1. Two-weight table, panel A: refined minimum of the upper one-sided coverage, alpha = 0.05 (struct = R/02b threshold method; values are upper errors = 1 - coverage) ==\n")
cat("  (grid minima, share below 0.975 and 'Lower, min' of panel A are from the double sum of R/01 and are not recomputed)\n")
for (it in blk("A")[order(match(vapply(blk("A"), `[[`, "", "src"), sprintf("02b l.%d", 32:39)))]) {
  cat(fmt_line(it, "A"), "\n"); reg("A", it$s_val, it$d_val, it$d_out, it$below, 0.025, sprintf("A r=%g c=%g", it$r, it$c))
}
nbr_note(blk("A"))

cat("\n== 2. Two-weight table, panel B: alpha = 0.05, theta2 grid [2.5, 4] by 0.001 and [0.05, 60] by 0.05 (struct = R/02b threshold method) ==\n")
for (it in blk("B")[order(match(vapply(blk("B"), `[[`, "", "src"), sprintf("02b l.%d", c(89, 90, 91, 92, 95))))]) {
  sd2 <- sum(it$s_rep); dd2 <- it$d_up + it$d_lo
  cat(sprintf("B  r=%-6g c=%-5g th1=%-9.4g reported theta2 %.3f (%s): two-sided rec %.5f struct %.10f double %.10f diff %+.1e | upper rec %.5f struct %.10f double %.10f diff %+.1e | lower rec %.5f struct %.10f double %.10f diff %+.1e | 1-mass %.1e%s\n",
              it$r, it$c, it$t1, it$t_rep, it$src, it$two, 1 - sd2, 1 - dd2, sd2 - dd2, it$up, it$s_rep[1], it$d_up, it$d_up - it$s_rep[1],
              it$lo, it$s_rep[2], it$d_lo, it$d_lo - it$s_rep[2], it$d_out, if (it$d_int > 0) " NON-INTERVAL" else ""))
  cat(sprintf("   Upper, min: rec %.5f; struct min coverage %.10f at theta2 %.3f; double %.10f there (diff %+.1e, 1-mass %.1e); whole grid: |double - struct| max upper %.1e lower %.1e, 1-mass max %.1e; minimum two-sided by double sum %.10f at theta2 %.3f (struct: at %.3f); max upper error by double sum at theta2 %.3f\n",
              it$one, 1 - it$s_upmax, it$t2u, 1 - it$d_upu, it$s_upmax - it$d_upu, it$d_outu, it$grid_diff_up, it$grid_diff_lo, it$grid_out,
              it$d_two_min, it$d_two_arg, it$s_two_arg, it$d_upmax_arg))
  chk_rec <- c(abs(1 - sd2 - it$two), abs(it$s_rep[1] - it$up), abs(it$s_rep[2] - it$lo), abs(1 - it$s_upmax - it$one)) <= 0.5e-5 + 1e-12
  if (!all(chk_rec)) cat("   RECORDED VALUE NOT REPRODUCED by the structural method:", which(!chk_rec), "\n")
  reg("B", sd2, dd2, it$d_out, it$two < 0.95, 0.05, sprintf("B two-sided r=%g c=%g", it$r, it$c))
  reg("B", it$s_rep[[1]], it$d_up, it$d_out, FALSE, 0.025, sprintf("B upper r=%g c=%g", it$r, it$c))
  reg("B", it$s_rep[[2]], it$d_lo, it$d_out, FALSE, 0.025, sprintf("B lower r=%g c=%g", it$r, it$c))
  reg("B", it$s_upmax, it$d_upu, it$d_outu, it$one < 0.975, 0.025, sprintf("B upper min r=%g c=%g", it$r, it$c))
}

cat("\n== 3. Maps by level: maximum over the search grid of the upper error, at theta2* (values are upper errors; rec = printed value of the source) ==\n")
for (a in c(0.1, 0.05, 0.01, 0.001)) {
  L <- ord(Filter(function(it) it$alpha == a, blk("F")), c("r", "c"))
  cat(sprintf("-- alpha = %g (nominal %g); struct = %s --\n", a, a / 2, if (a == 0.05) "R/02b threshold method (r in R/02b) and R/02d (r = 0.05, 0.067, 0.2)" else "R/02d interval method"))
  for (it in L) { cat(fmt_line(it, "F"), "\n"); reg(sprintf("F%g", a), it$s_val, it$d_val, it$d_out, it$below, a / 2, sprintf("F a=%g r=%g c=%g", a, it$r, it$c)) }
  nbr_note(L)
}

cat("\n== 4. Examples ==\n")
ex <- Filter(function(it) it$r == 0.01 && it$c == 3, blk("S"))[[1]]
cat(sprintf("moderate configuration example (r = 0.01, c = 3, theta1 = %g, alpha = 0.05): recorded %s at theta2 %.2f; theta2* = %.4f; struct %.10f; double sum %.10f (diff %+.1e, 1-mass %.1e); ratio %.4f\n",
            ex$t1, ex$rec_txt, ex$t_print, ex$t2, ex$s_val, ex$d_val, ex$d_val - ex$s_val, ex$d_out, ex$d_val / 0.025))
au <- blk("X")[[1]]
cat(sprintf("independently computed point (r = 0.01, theta1 = 300, theta2 = 3.44, alpha = 0.05): double sum %.10f (independent value 0.0289210428; difference %+.1e; 1-mass %.1e); reproduced to 10 digits: %s\n",
            au$d_val, au$d_val - au$expect, au$d_out, abs(au$d_val - au$expect) < 5e-11))
reg("X", NA, au$d_val, au$d_out, au$d_val > 0.025, 0.025, "X point")

cat("\n== 5. 81-cell map: maximum over the search grid of the upper error, alpha = 0.05, 81 cells of R/02b (struct = threshold method) ==\n")
for (it in ord(blk("S"), c("r", "c"))) { cat(fmt_line(it, "S"), "\n"); reg("S", it$s_val, it$d_val, it$d_out, it$below, 0.025, sprintf("S r=%g c=%g", it$r, it$c)) }
nbr_note(blk("S"))
cat("cells covered: all 81 (largest window: r = 1e-7, c = 1e4, theta1 = 1e11)\n")

cat("\n== 6. Structural assumptions on the windows used (every n2 column of every window) ==\n")
for (a in c(0.1, 0.05, 0.01, 0.001)) {
  R <- Filter(function(x) x$alpha == a, res); C <- lapply(R, `[[`, "chk"); sm <- function(f) sum(vapply(C, `[[`, 0, f)); mx <- function(f) max(c(0, vapply(C, function(x) if (is.na(x[[f]])) 0 else x[[f]], 0)))
  cat(sprintf("alpha = %-5g: %d windows, %d columns (n2 values), %.3g lattice points | U not nondecreasing in n1: %d columns (largest decrease %.2e; largest n2 with a decrease %s; largest decrease for n2 > 10: %.2e) | L not nondecreasing: %d columns (largest decrease %.2e) | U not quasi-convex (decrease after an increase): %d columns (largest %.2e) | points with L > U: %d | miss set {n1 : U < mu} not an interval at an evaluated mu: %d of %d (column, mu) pairs\n",
              a, length(R), sm("cols"), sum(vapply(R, `[[`, 0, "size")), sm("monoU"), mx("magU"), if (sm("monoU") > 0) format(mx("maxn2U")) else "none", mx("magU_gt10"),
              sm("monoL"), mx("magL"), sm("qcU"), mx("magQ"), sm("LgtU"), sm("intv"), sm("intv_cols")))
}
cat("job times (s), five largest:", paste(sprintf("r=%g th1=%g a=%g %.0f", vapply(res, `[[`, 0, "r"), vapply(res, `[[`, 0, "t1"), vapply(res, `[[`, 0, "alpha"),
                                                     vapply(res, `[[`, 0, "time"))[order(-vapply(res, `[[`, 0, "time"))][1:5], collapse = "; "), "\n")

cat("\n== Summary ==\n")
s <- vapply(cmp, `[[`, 0, "s"); d <- vapply(cmp, `[[`, 0, "d"); o <- vapply(cmp, `[[`, 0, "out"); b <- vapply(cmp, `[[`, TRUE, "below")
thr <- vapply(cmp, `[[`, 0, "thr"); bl <- vapply(cmp, `[[`, "", "block"); has_s <- !is.na(s)
cat(sprintf("values compared (structural vs double sum): %d (two-weight table A: %d, B: %d; maps by level: %d; 81-cell map: %d); the 56 map cells at alpha = 0.05 with r in R/02b are also 81-cell map cells; plus the independently computed point\n",
            sum(has_s), sum(bl == "A"), sum(bl == "B"), sum(grepl("^F", bl)), sum(bl == "S")))
cat(sprintf("largest |double - structural|: overall %.1e", max(abs(d - s)[has_s])))
for (g in c("A", "B", "F0.1", "F0.05", "F0.01", "F0.001", "S")) cat(sprintf("; %s %.1e", g, max(abs(d - s)[bl == g])))
cat("\n")
cat(sprintf("largest (1 - retained mass) at the compared points: %.1e; over all neighbourhood and grid points: %.1e\n", max(o),
            max(c(vapply(its, function(it) if (!is.null(it$d_nbr_out)) it$d_nbr_out else 0, 0), vapply(its, function(it) if (!is.null(it$grid_out)) it$grid_out else 0, 0)))))
cat(sprintf("neighbourhood points (rounding to the printed theta2) with a structural value above the recorded maximum: %d cells\n", sum(vapply(Filter(function(it) it$kind == "cand", its), `[[`, TRUE, "nbr_exceeds"))))
cat(sprintf("recorded values reproduced by the structural method at theta2*: %d of %d cells, %d of %d panel B rows\n",
            sum(vapply(Filter(function(it) it$kind == "cand", its), `[[`, TRUE, "match")), sum(vapply(its, function(it) it$kind == "cand", TRUE)),
            sum(vapply(blk("B"), function(it) all(c(abs(1 - sum(it$s_rep) - it$two), abs(it$s_rep[1] - it$up), abs(it$s_rep[2] - it$lo), abs(1 - it$s_upmax - it$one)) <= 0.5e-5 + 1e-12), TRUE)), length(blk("B"))))
conf <- b & has_s; marg <- d - thr
cat(sprintf("reported undercoverage (value above alpha/2, or two-sided miss above alpha): %d values; confirmed by the double sum's lower bound S (sum over miss points alone) > threshold: %d; smallest margin S - threshold %.2e\n",
            sum(conf), sum(conf & marg > 0), min(marg[conf])))
nb <- !b & has_s & bl %in% c("A", "F0.1", "F0.05", "F0.01", "F0.001", "S")
cat(sprintf("values reported at or within nominal (maxima and refined minima): %d; double sum upper bound S + (1 - mass) at or below the threshold: %d; largest S + (1 - mass) - threshold %.2e\n",
            sum(nb), sum(nb & d + o <= thr), max((d + o - thr)[nb])))
tot <- Reduce(function(x, y) Map(`+`, x, y), lapply(res, function(x) x$chk[c("cols", "monoU", "monoL", "qcU", "LgtU", "intv", "intv_cols")]))
cat(sprintf("structural checks over all %d windows (%d columns): U decreasing somewhere in n1: %d columns; L decreasing: %d; U not quasi-convex: %d; L > U: %d points; non-interval miss sets at evaluated mu: %d of %d\n",
            length(res), tot$cols, tot$monoU, tot$monoL, tot$qcU, tot$LgtU, tot$intv, tot$intv_cols))
cat(sprintf("\nelapsed %.0f s (%d worker processes)\n", (proc.time() - t_start)[3], CORES))
