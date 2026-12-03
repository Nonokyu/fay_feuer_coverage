# The limits table and the two-weight table of the article, LaTeX tabular fragments (booktabs).
# File names and labels describe the content, not the table number (the limits table is Table 1
# of the main text and the two-weight table is Table S2 of the Supporting Information):
#   tables/table_limits.tex      limiting supremum of the upper error, k_0, k_as and the limiting
#                                                two-sided infimum by level, with the level of support of each entry
#   tables/table_two_weight.tex  Panel A: one-sided coverage in the two-weight family, alpha = 0.05
#                                                (8 rows); Panel B: finite configurations with two-sided coverage
#                                                below 0.95
# Sources: output/01_two_weight_exact.txt lines 2-9; output/02b_finite_exact.txt lines 32-39, 89-98;
# output/02a_limit_two_weight.txt lines 6-9, 36, 60, 70, 80, 90; output/06_theory_checks.txt lines 94, 96, 98.
# Checks against the Supporting Information and the two-sided infimum (proved).
# Run from the repository root:  Rscript R/07c_stat_tables.R > tables/logs/07c_stat_tables_log.txt 2>&1
# Base R only; under a second.

source("R/07_stat_helpers.R")
tex_pow <- function(x) {
  if (x < 1e4) return(format(round(x), big.mark = ","))
  e <- floor(log10(x) + 1e-9); m <- x / 10^e
  if (abs(m - 1) < 1e-9) sprintf("$10^{%d}$", e) else sprintf("$%g \\times 10^{%d}$", signif(m, 3), e)
}

# ================================ two-weight table ================================
cat("== Two-weight table (finite configurations) ==\n")
A <- do.call(rbind, lapply(2:9, function(ln) {
  s <- read_out_line("01_two_weight_exact.txt", ln, "^r = [0-9.e-]+\\s+c = [0-9]+\\s+theta1 = [0-9.e+]+\\s+: upper limit min")
  s2 <- read_out_line("02b_finite_exact.txt", 30 + ln, "^r = [0-9.]+\\s+c = [0-9]+\\s+: grid min coverage")
  if (grab(s, "^r = ([0-9.e-]+)") != grab(s2, "^r = ([0-9.e-]+)") || grab(s, "min ([0-9.]+) at") != grab(s2, "grid min coverage ([0-9.]+)")) stop("01 and 02b disagree at line ", ln)
  data.frame(r = grab(s, "^r = ([0-9.e-]+)"), c = grab(s, "c = ([0-9]+)"), th1 = grab(s, "theta1 = ([0-9.e+]+)"), up = grab(s, "upper limit min ([0-9.]+)"),
             up_t = grab(s, "at theta2 = ([0-9.]+)"), frac = grab(s, "below nominal on ([0-9.]+) of the grid"), lo = grab(s, "lower limit min ([0-9.]+)"),
             inf = grab(s2, "refined inf ([0-9.]+)"), inf_t = grab(s2, "refined inf [0-9.]+ \\(theta2 ([0-9.]+)\\)"))
}))
check_value("two-weight A: upper min on the grid", A$up, c(0.9590, 0.9695, 0.9648, 0.9747, 0.9732, 0.9775, 0.9793, 0.9788), 0, "recorded value")
check_value("two-weight A: theta2 at the grid min", A$up_t, c(3.15, 6.75, 3.25, 11.25, 5.30, 11.45, 11.50, 11.50), 0, "recorded value")
check_value("two-weight A: share below nominal", A$frac, c(0.42, 0.46, 0.39, 0.11, 0.17, 0, 0, 0), 0, "recorded value")
check_value("two-weight A: lower min", A$lo, c(0.9886, 0.9899, 0.9874, 0.9877, 0.9852, 0.9848, 0.9838, 0.9805), 0, "recorded value")
check_value("two-weight A: refined inf (recorded value quotes rows 1, 2, 7, 8)", A$inf[c(1, 2, 7, 8)], c(0.95902, 0.96947, 0.97789, 0.97686), 0, "recorded value")
# Panel B: rows of 02b lines 89-97 (r = 1e-4 c = 100 for comparison; 1e-5, 1e-6 at c = 100; 1e-7 at c = 1000; 1e-5 at c = 10)
B_LINES <- c(89, 90, 91, 92, 95)
B <- do.call(rbind, lapply(B_LINES, function(ln) {
  s <- read_out_line("02b_finite_exact.txt", ln, "^r = [0-9.e-]+\\s+c = [0-9]+\\s+theta1 = [0-9.e+]+\\s+: two-sided ")
  data.frame(r = grab(s, "^r = ([0-9.e-]+)"), c = grab(s, "c = ([0-9]+)"), th1 = grab(s, "theta1 = ([0-9.e+]+)"), two = grab(s, "two-sided ([0-9.]+) at"),
             t2 = grab(s, "at theta2 = ([0-9.]+)"), up = grab(s, "upper miss ([0-9.]+)"), lo = grab(s, "lower miss ([0-9.]+)"), one = grab(s, "upper one-sided min ([0-9.]+)"))
}))
F63 <- rbind(c(1e-4, 100, 0.95248, 57.45, 0.02823, 0.01929), c(1e-5, 100, 0.94865, 3.044, 0.04717, 0.00417), c(1e-6, 100, 0.94643, 2.997, 0.04979, 0.00378),
             c(1e-7, 1000, 0.94608, 2.989, 0.05021, 0.00371), c(1e-5, 10, 0.94532, 4.950, 0.04186, 0.01281))
check_value("two-weight B: rows (r, c, two-sided inf, theta2, upper, lower)", as.vector(as.matrix(B[, c("r", "c", "two", "t2", "up", "lo")])), as.vector(F63), 0, "recorded value table")
mc <- read_out_line("02b_finite_exact.txt", 98, "^Monte Carlo \\(seed 20261202, 2e\\+06 draws\\) at r = 1e-06")
check_value("two-weight B: Monte Carlo check at r = 1e-6: 0.94624 (SE 0.00016) vs exact 0.94643", c(grab(mc, "two-sided ([0-9.]+) \\(SE"), grab(mc, "exact ([0-9.]+),")), c(0.94624, 0.94643), 0, "recorded value")
bodyA <- lapply(seq_len(nrow(A)), function(i) with(A[i, ], row_tex(tex_r(r), format(c), tex_pow(th1),
  bold_if(sprintf("%.4f", up), up < 0.975), sprintf("%.2f", up_t), bold_if(sprintf("%.5f", inf), inf < 0.975), sprintf("%.3f", inf_t), sprintf("%.2f", frac), sprintf("%.4f", lo))))
hdrB <- list("\\multicolumn{9}{l}{\\textit{B. Two-sided coverage, $\\alpha = 0.05$ (nominal 0.95)}}",
             "$r$ & $c$ & $\\theta_S$ & Min & $\\theta_M$ & Upper error & Lower error & Upper, min &")
bodyB <- lapply(seq_len(nrow(B)), function(i) with(B[i, ], row_tex(tex_r(r), format(c), tex_pow(th1),
  bold_if(sprintf("%.5f", two), two < 0.95), sprintf("%.3f", t2), sprintf("%.5f", up), sprintf("%.5f", lo), bold_if(sprintf("%.5f", one), one < 0.975), "")))
write_tabular("table_two_weight.tex", "lllrrrrrr",
  c("\\multicolumn{9}{l}{\\textit{A. One-sided coverage, $\\alpha = 0.05$ (nominal 0.975)}} \\\\",
    "& & & \\multicolumn{2}{c}{Upper, grid $\\theta_M \\le 12$} & \\multicolumn{2}{c}{Upper, refined} & & \\\\",
    "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
    "$r$ & $c = r\\theta_S$ & $\\theta_S$ & Min & $\\theta_M$ & Min & $\\theta_M$ & Share $< 0.975$ & Lower, min \\\\"),
  c(bodyA, hdrB, bodyB), midrules_after = c(8, 10),
  comment = "Generated by R/07c_stat_tables.R from output/01_two_weight_exact.txt lines 2-9 and output/02b_finite_exact.txt lines 32-39 (A), 89-92, 95 (B). Bold: below nominal.")

# ================================ limits table ================================
cat("\n== Limits table ==\n")
al <- c(0.1, 0.05, 0.01, 0.001)
LIM <- do.call(rbind, lapply(seq_along(al), function(i) {
  a <- al[i]
  v <- line_numbers(read_out_line("02a_limit_two_weight.txt", 5 + i, sprintf("^%s\\s+[0-9.]+\\s+[0-9.]+", gsub(".", "\\.", as.character(a), fixed = TRUE))))
  sk <- read_out_line("02a_limit_two_weight.txt", c(60, 70, 80, 90)[i], sprintf("^alpha = %s: k0 = ", as.character(a)))
  if (a == 0.1) inf2 <- line_numbers(read_out_line("02a_limit_two_weight.txt", 36, "^0\\.1\\s+0\\.049621"))[4]
  else inf2 <- grab(read_out_line("06_theory_checks.txt", c(`0.05` = 94, `0.01` = 96, `0.001` = 98)[as.character(a)], sprintf("^alpha = %s: Theta = ", as.character(a))), "inf coverage ([0-9.]+)")
  data.frame(alpha = a, z = v[2], z1 = v[3], nlog = v[4], peak0 = v[5], sup = v[6], K = v[7], ratio = v[9],
             k0 = grab(sk, "k0 = ([0-9.]+)"), kas = grab(sk, "k_as = ([0-9.]+)"), inf2 = inf2)
}))
check_value("limits: sup = K = 0 peak = exp(-(1+z))", c(LIM$sup, LIM$peak0), rep(exp(-LIM$z1), 2), 5e-7, "supremum of the joint limit, closed form")
check_value("limits: sup", LIM$sup, c(0.071016, 0.051821, 0.027992, 0.013698), 0, "recorded value table")
check_value("limits: ratio (1.42, 2.07, 5.60, 27.4)", round(LIM$ratio, c(2, 2, 2, 1)), c(1.42, 2.07, 5.60, 27.4), 0, "recorded value table")
check_value("limits: k0, k_as from output and from the formulas", c(LIM$k0, LIM$kas), c(round(k_0(al), 4), round(k_as(al), 4)), 0, "recorded value")
check_value("limits: k0, k_as (recorded values)", c(LIM$k0, LIM$kas), c(1.1327, 1.2463, 1.4817, 1.7716, 1.5685, 1.9472, 2.8783, 4.2759), 0, "recorded value")
check_value("limits: two-sided inf", LIM$inf2, c(0.900001, 0.9446899, 0.9719141, 0.9863021), 0, "two-sided infimum, proved")
mk <- function(s, m) paste0(s, "$^{\\mathrm{", m, "}}$")
bodyLIM <- lapply(seq_len(nrow(LIM)), function(i) with(LIM[i, ], row_tex(format(alpha), sprintf("%.3f", z), sprintf("%.3f", nlog),
  mk(sprintf("%.6f", sup), "c"), sprintf("%.3f", ratio + 1e-9), sprintf("%.4f", k0), sprintf("%.4f", kas),
  if (alpha == 0.1) mk(sprintf("%.6f", inf2), "n") else mk(bold_if(sprintf("%.7f", inf2), inf2 < 1 - alpha), "c"))))
write_tabular("table_limits.tex", "lrrrrrrr",
  c("$\\alpha$ & $z$ & $-\\log(\\alpha/2)$ & $\\sup_{\\theta_M} F_U = e^{-(1+z)}$ & Ratio & $k_0$\\,$^{\\mathrm{a}}$ & $k_{\\mathrm{as}}$\\,$^{\\mathrm{a}}$ & Two-sided coverage \\\\"),
  bodyLIM, comment = paste("Generated by R/07c_stat_tables.R from output/02a_limit_two_weight.txt lines 6-9, 36, 60, 70, 80, 90 and output/06_theory_checks.txt lines 94, 96, 98.",
                          "Marks: a analytic (closed form); c computer-assisted (sup: Theorem 2, alpha in [1e-4, 0.10]; two-sided coverage: proved infimum, Theorem S1); n numerical only, smallest value found (theta_M <= 24000). Bold: below 1 - alpha."))
check_summary()
