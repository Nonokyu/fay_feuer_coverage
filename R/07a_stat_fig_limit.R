# Main-text figure of the limiting upper error (Figure 1 of the article; the journal file
# name Nonomiya_Fig1 carries the number, as Stat requires). Other file and label names describe the content.
# Limiting upper error of the Fay-Feuer upper limit in the joint
# limit (c -> inf, tau^2 = r c -> 0) of the two-weight family, alpha = 0.05:
#   F_U(theta2) = P{g(N) < theta2},  g(n) = n + 1 + z sqrt(n + 1),  N ~ Poisson(theta2).
# Between breakpoints the error equals P(N <= K) and decreases in theta2; it is drawn piecewise (no vertical
# segments at the jumps); circles mark the peaks (right limits, approached but not attained), K = 0..6.
# Black only. Checks against output/02a_limit_two_weight.txt.
# Run from the repository root:  Rscript R/07a_stat_fig_limit.R > figures/logs/07a_stat_fig_limit_log.txt 2>&1
# Output: figures/Nonomiya_Fig1.pdf and .eps. Base R only; about 1 s.

source("R/07_stat_helpers.R")
alpha <- 0.05; a2 <- alpha / 2; z <- z_of(alpha); TH_MAX <- 40
n <- 0:200; g <- n + 1 + z * sqrt(n + 1); g <- g[g < TH_MAX]
pieces_x <- list(c(0, g[1]), NA); pieces_y <- list(c(0, 0), NA)
for (K in seq_along(g) - 1) {
  lo <- g[K + 1]; hi <- if (K + 2 <= length(g)) g[K + 2] else TH_MAX
  x <- unique(c(lo, seq(lo, hi, by = 0.005), hi)); pieces_x <- c(pieces_x, list(x, NA)); pieces_y <- c(pieces_y, list(ppois(K, x), NA))
}
X <- unlist(pieces_x); Yv <- unlist(pieces_y); peak <- ppois(seq_along(g) - 1, g)

cat("== checks ==\n")
s7 <- line_numbers(read_out_line("02a_limit_two_weight.txt", 7, "^0\\.05\\s+1\\.95996"))
check_value("sup = exp(-(1+z)) (02a line 7)", max(peak), s7[6], 5e-7, "recorded value: 0.051821")
check_value("sup = exp(-(1+z)) analytically", max(peak), exp(-(1 + z)), 1e-15, "supremum of the joint limit, closed form")
check_value("theta2 at the sup = 1 + z (02a line 7)", g[which.max(peak)], s7[8], 5e-6, "recorded value: 2.960")
check_value("peaks K = 0..6 (02a line 10)", peak[1:7], tail(line_numbers(read_out_line("02a_limit_two_weight.txt", 10, "^alpha = 0\\.05, peaks")), 7), 5e-7, "recorded value")
check_value("peak positions g(K), K = 0..6 (02a line 11)", g[1:7], tail(line_numbers(read_out_line("02a_limit_two_weight.txt", 11, "^alpha = 0\\.05, peak positions")), 7), 5e-5, "02a")
check_value("peaks decrease in K over the plotted range (02a line 12 states it for K <= 1e5)", as.numeric(all(diff(peak) < 0)), 1, 0, "recorded value")

draw <- function() {
  par(mar = c(3.2, 3.6, 0.6, 0.6), mgp = c(2.1, 0.6, 0), tcl = -0.3, las = 1)
  plot(NA, xlim = c(0, TH_MAX), ylim = c(0, 0.056), xaxs = "i", yaxs = "i", axes = FALSE,
       xlab = expression("Expected count of the largest-weight cell, " * theta[M]), ylab = "Limiting upper error")
  axis(1, at = seq(0, 40, 10)); axis(2, at = seq(0, 0.05, 0.01)); box()
  abline(h = a2, lty = 2, lwd = 0.9); abline(h = exp(-(1 + z)), lty = 3, lwd = 0.9)
  lines(X, Yv, lwd = 1.1)
  points(g[1:7], peak[1:7], pch = 1, cex = 0.8)
  legend("bottomright", bty = "n", cex = 1,
         legend = c(expression("Upper error (" * alpha == 0.05 * ")"), expression("Peak: right limit at " * theta[M] %down% g(K)),
                    "Nominal 0.025", expression(e^{-(1+z)} == 0.0518)),
         lty = c(1, NA, 2, 3), lwd = c(1.1, NA, 0.9, 0.9), pch = c(NA, 1, NA, NA), pt.cex = 0.8)
}
stat_figure("Nonomiya_Fig1", 12, 7.5, draw)
check_summary()
