# Main-text figure of the finite two-weight maps by level (Figure 2 of the article; the
# journal file name Nonomiya_Fig2 carries the number, as Stat requires). Other file and label names describe the content.
# Upper error ratio of the Fay-Feuer upper limit in finite
# two-weight configurations Y = r N1 + N2 (w_M = 1, c = r theta1), four levels, on the common grid
# r in {1e-6, 1e-4, 1e-3, 0.01, 0.03, 0.05, 0.067, 0.1, 0.2, 0.3} x c in {0.1, 0.3, 1, 3, 10, 30, 100, 1000}
# Entry: sup over theta2 of P(U < mu) divided by alpha/2, by direct
# summation of Poisson probabilities (threshold method of R/02b and R/02d), approached from below on a theta2
# grid (theta2 <= max(60, min(3c, 1e4)) = max(60, 3c) for these c <= 1000).
# Sources:
#   alpha = 0.10:  output/02d_levels_map_a010_005.txt lines 9-19 (ratios), 33-43 (below flags), 44 (c-limit)
#   alpha = 0.05:  output/02b_finite_exact.txt lines 43-52 (sup; divided by 0.025), rows r = 1e-6 ... 0.3 and
#                  c = 0.1 ... 1000; output/02d_levels_map_a010_005.txt lines 55-58 (r = 0.05, 0.067, 0.2), 69 (c-limit)
#   alpha = 0.01:  output/02d_levels_map_a001.txt lines 9-19, 33-43, 44
#   alpha = 0.001: output/02d_levels_map_a0001.txt lines 9-19, 33-43, 44
# Black and white only, no tints: white cells, the value printed in each cell; values above 1 in bold, hatched
# (45-degree black lines, 0.35 pt, white knockout behind the number) inside a thick frame.
# Checks: the Supporting Information (tables and the statements on the regions).
# Run from the repository root:  Rscript R/06b_stat_fig_maps.R > figures/logs/06b_stat_fig_maps_log.txt 2>&1
# Output: figures/Nonomiya_Fig2.pdf and .eps. Base R only; about 1 s.

source("R/06_stat_helpers.R")
R_ALL <- c(1e-6, 1e-4, 1e-3, 0.01, 0.03, 0.05, 0.067, 0.1, 0.2, 0.3)
C_ALL <- c(0.1, 0.3, 1, 3, 10, 30, 100, 1000)
rlab_of <- function(s) as.numeric(sub("^r=(\\S+).*$", "\\1", s))
read_block <- function(file, header_line, first, last) {           # ratio table of 02d: header with c, rows r
  h <- read_out_line(file, header_line, "^\\s+c=0\\.1\\s+c=0\\.3\\s+c=1\\s+c=3\\s+c=10\\s+c=30\\s+c=100\\s+c=1000\\s*$")
  rows <- lapply(first:last, function(ln) read_out_line(file, ln, "^r=[0-9.e-]+\\s+[0-9]"))
  m <- t(sapply(rows, function(s) line_numbers(sub("^r=\\S+", "", s)))); rownames(m) <- sapply(rows, rlab_of); m
}
read_flags <- function(file, first, last) {
  rows <- lapply(first:last, function(ln) read_out_line(file, ln, "^r=[0-9.e-]+\\s+(below|-)"))
  m <- t(sapply(rows, function(s) strsplit(trimws(sub("^r=\\S+", "", s)), "\\s+")[[1]] == "below")); rownames(m) <- sapply(rows, rlab_of); m
}
climit <- function(file, line) line_numbers(sub("^.*same c:", "", sub(";.*$", "", read_out_line(file, line, "^c-limit \\(r -> 0\\) sup / \\(alpha/2\\) for the same c: "))))

M <- list(); FL <- list(); CL <- list()
# alpha = 0.10, 0.01, 0.001 from 02d
for (spec in list(list(a = "0.1", f = "02d_levels_map_a010_005.txt"), list(a = "0.01", f = "02d_levels_map_a001.txt"), list(a = "0.001", f = "02d_levels_map_a0001.txt"))) {
  M[[spec$a]] <- read_block(spec$f, 9, 10, 19); FL[[spec$a]] <- read_flags(spec$f, 34, 43); CL[[spec$a]] <- climit(spec$f, 44)
}
# alpha = 0.05: 02b (sup, 9 x 9 grid) and 02d (three added r)
h <- read_out_line("02b_finite_exact.txt", 43, "^\\s+c=0\\.1\\s+c=0\\.3\\s+c=1\\s+c=3\\s+c=10\\s+c=30\\s+c=100\\s+c=1000\\s+c=10000\\s*$")
b02 <- t(sapply(44:52, function(ln) line_numbers(sub("^r=\\S+", "", read_out_line("02b_finite_exact.txt", ln, "^r=[0-9.e-]+\\s+0\\.0")))))
rownames(b02) <- sapply(44:52, function(ln) rlab_of(read_out_line("02b_finite_exact.txt", ln, "^r=")))
f02 <- t(sapply(66:74, function(ln) strsplit(trimws(sub("^r=\\S+", "", read_out_line("02b_finite_exact.txt", ln, "^r=\\S+\\s+(below|-)"))), "\\s+")[[1]] == "below"))
rownames(f02) <- rownames(b02)
d05 <- read_block("02d_levels_map_a010_005.txt", 55, 56, 58); fd05 <- read_flags("02d_levels_map_a010_005.txt", 66, 68)
m05 <- rbind(b02[, 1:8] / 0.025, d05); fl05 <- rbind(f02[, 1:8], fd05)
M[["0.05"]] <- m05[as.character(R_ALL), ]; FL[["0.05"]] <- fl05[as.character(R_ALL), ]; CL[["0.05"]] <- climit("02d_levels_map_a010_005.txt", 69)
for (a in names(M)) { M[[a]] <- M[[a]][as.character(R_ALL), ]; FL[[a]] <- FL[[a]][as.character(R_ALL), ] }

# ---- checks ---------------------------------------------------------------------------------------------
cat("== checks ==\n")
check_value("02b and 02d use the same check point: r = 1e-4, c = 100 sup 0.04098 (02d line 53)",
            c(b02["1e-04", 7], grab(read_out_line("02d_levels_map_a010_005.txt", 53, "^check against R/02b"), "c = 100\\): ([0-9.]+)")), c(0.04098, 0.04098), 0, "recorded value")
for (a in names(M)) {
  check_value(sprintf("alpha = %s: grid 10 x 8, rows and columns as planned", a), c(dim(M[[a]]), as.numeric(rownames(M[[a]]))), c(10, 8, R_ALL), 0, "figure grid")
  check_value(sprintf("alpha = %s: 'below' flags agree with ratio > 1", a), as.numeric(all(FL[[a]] == (M[[a]] > 1))), 1, 0, "02b/02d")
  check_value(sprintf("alpha = %s: every cell at or below the c-limit value of its column", a), as.numeric(all(sweep(M[[a]], 2, CL[[a]] + 1e-4, "<="))), 1, 0, "recorded value")
}
# recorded value (alpha = 0.05, sup) and 8.2 (ratios) excerpts
F64 <- rbind(`0.001` = c(0.02568, 0.03156, 0.03801, 0.03053, 0.02756), `0.01` = c(0.02473, 0.02776, 0.02703, 0.02615, 0.02593),
             `0.03` = c(0.02408, 0.02447, 0.02257, 0.02508, 0.02521), `0.1` = c(0.02371, 0.02216, 0.02211, 0.02408, 0.02467),
             `0.3` = c(0.02362, 0.02207, 0.02190, 0.02366, 0.02458))
check_value("alpha = 0.05: recorded value excerpt (c = 0.1, 1, 10, 100, 1000)", as.vector(M[["0.05"]][rownames(F64), c(1, 3, 5, 7, 8)] * 0.025), as.vector(F64), 1e-12, "recorded value")
F82 <- list(c("0.1", "1e-06", 1.0094, 1.1224, 1.2403, 1.3365, 1.3699, 1.3138), c("0.1", "0.001", 0.9923, 1.0410, 1.0929, 1.0915, 0.9795, 0.9915),
            c("0.1", "0.01", 0.9789, 0.9487, 0.9269, 0.9049, 0.9569, 0.9864), c("0.05", "0.067", 0.9530, 0.8957, 0.8723, 0.8889, 0.9733, 0.9922),
            c("0.01", "0.067", 1.0974, 1.4025, 1.4528, 1.2553, 1.1888, 1.0695), c("0.01", "0.1", 1.0625, 1.2388, 1.1925, 1.1268, 1.1147, 1.0369),
            c("0.01", "0.2", 0.9548, 0.9322, 0.8618, 0.9563, 0.9887, 0.9969), c("0.001", "0.1", 1.1051, 2.7447, 3.2933, 2.4942, 1.6230, 1.1783),
            c("0.001", "0.3", 1.0557, 1.2353, 1.0950, 1.1210, 1.0286, 1.0071))
for (e in F82) check_value(sprintf("alpha = %s, r = %s: recorded value excerpt (c = 0.1, 1, 3, 10, 100, 1000)", e[1], e[2]),
                           M[[e[1]]][e[2], c(1, 3, 4, 5, 7, 8)], as.numeric(e[3:8]), 0, "recorded value table")
reg <- function(a) M[[a]] > 1
check_value("alpha = 0.10: below for r <= 1e-4 (all c) and r = 0.001 at c = 1..30 only", c(all(reg("0.1")[1:2, ]), which(reg("0.1")[3, ]), any(reg("0.1")[4:10, ])), c(1, 3, 4, 5, 6, 0), 0, "recorded value")
check_value("alpha = 0.05: below for r <= 1e-3 (all c), r = 0.01 from c = 0.3, r = 0.03 from c = 100; none for r >= 0.05",
            c(all(reg("0.05")[1:3, ]), which(reg("0.05")[4, ])[1], which(reg("0.05")[5, ]), any(reg("0.05")[6:10, ])), c(1, 2, 7, 8, 0), 0, "recorded value")
check_value("alpha = 0.01: below for r <= 0.1 (all c), not for r = 0.2, 0.3", c(all(reg("0.01")[1:8, ]), any(reg("0.01")[9:10, ])), c(1, 0), 0, "recorded value")
check_value("alpha = 0.001: below everywhere (r <= 0.3)", as.numeric(all(reg("0.001"))), 1, 0, "recorded value")
check_value("alpha = 0.01: largest ratio 5.3297 at r = 1e-6, c = 100", c(max(M[["0.01"]]), which(M[["0.01"]] == max(M[["0.01"]]), arr.ind = TRUE)), c(5.3297, 1, 7), 0, "recorded value")
check_value("c-limit ratios at c = 1000: 1.4195, 2.0709, 5.5879, 27.3059", sapply(c("0.1", "0.05", "0.01", "0.001"), function(a) CL[[a]][8]), c(1.4195, 2.0709, 5.5879, 27.3059), 0, "recorded value")
near1 <- min(abs(unlist(M) - 1)); cat(sprintf("closest value to 1: |ratio - 1| = %.5f\n", near1))

# ---- figure -----------------------------------------------------------------------------------------------
fmt_cell <- function(v) if (v >= 10) sprintf("%.1f", v) else if (abs(v - 1) < 0.0005) sprintf("%.4f", v) else if (abs(v - 1) < 0.01) sprintf("%.3f", v) else sprintf("%.2f", v)
R_LAB <- c(expression(10^-6), expression(10^-4), "0.001", "0.01", "0.03", "0.05", "0.067", "0.1", "0.2", "0.3")
C_LAB <- c("0.1", "0.3", "1", "3", "10", "30", "100", "1000")
draw_map <- function(m, title, xlab, ylab) {
  nr <- nrow(m); nc <- ncol(m)
  plot(NA, xlim = c(0.5, nc + 0.5), ylim = c(0.5, nr + 0.5), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
  over <- m > 1
  for (i in seq_len(nr)) for (j in seq_len(nc)) if (over[i, j]) {
    rect(j - 0.5, i - 0.5, j + 0.5, i + 0.5, density = 20, angle = 45, lwd = 0.35, border = NA, col = "black")
    rect(j - 0.40, i - 0.21, j + 0.40, i + 0.21, col = "white", border = NA)
  }
  abline(h = seq(0.5, nr + 0.5), v = seq(0.5, nc + 0.5), lwd = 0.3)
  for (i in seq_len(nr)) for (j in seq_len(nc)) text(j, i, fmt_cell(m[i, j]), font = if (over[i, j]) 2 else 1, cex = 0.92)
  for (i in seq_len(nr)) for (j in seq_len(nc)) if (over[i, j]) {
    if (i == 1 || !over[i - 1, j]) segments(j - 0.5, i - 0.5, j + 0.5, i - 0.5, lwd = 2.2)
    if (i == nr || !over[i + 1, j]) segments(j - 0.5, i + 0.5, j + 0.5, i + 0.5, lwd = 2.2)
    if (j == 1 || !over[i, j - 1]) segments(j - 0.5, i - 0.5, j - 0.5, i + 0.5, lwd = 2.2)
    if (j == nc || !over[i, j + 1]) segments(j + 0.5, i - 0.5, j + 0.5, i + 0.5, lwd = 2.2)
  }
  axis(1, at = seq_len(nc), labels = C_LAB, lwd = 0, lwd.ticks = 0.6, mgp = c(2, 0.45, 0))
  axis(2, at = seq_len(nr), labels = R_LAB, lwd = 0, lwd.ticks = 0.6, las = 1, mgp = c(2, 0.5, 0))
  if (xlab) mtext(expression("Mean of the small-weight sum, " * c == r * theta[S]), side = 1, line = 2.1)
  if (ylab) mtext("Weight ratio r", side = 2, line = 2.8)
  panel_label(title)
}
draw <- function() {
  layout(matrix(c(1, 2, 3, 4, 5, 5), 3, byrow = TRUE), heights = c(1, 1, 0.14))
  par(cex = 1, mar = c(3.3, 4.0, 1.6, 0.6), tcl = -0.25)      # layout() with three rows would shrink the text; keep 8 pt
  lv <- c("0.1", "0.05", "0.01", "0.001"); nm <- c("90%", "95%", "99%", "99.9%")
  for (k in 1:4) draw_map(M[[lv[k]]], bquote(bold(.(paste0("(", letters[k], ") ", nm[k], " interval, "))) * alpha == .(as.numeric(lv[k]))),
                          xlab = k >= 3, ylab = k %in% c(1, 3))
  par(mar = c(0, 4.0, 0, 0.6), cex = 1); plot.new()
  rect(0.005, 0.25, 0.045, 0.85, density = 20, angle = 45, lwd = 0.35, border = NA, col = "black")
  rect(0.007, 0.37, 0.043, 0.73, col = "white", border = NA)
  rect(0.005, 0.25, 0.045, 0.85, lwd = 2.2)
  text(0.025, 0.55, "1.23", font = 2, cex = 0.92)
  text(0.06, 0.70, adj = 0, "Bold, hatched, in a thick frame: ratio above 1 (one-sided coverage of the upper limit below nominal).")
  text(0.06, 0.30, adj = 0, expression("Entry: ratio = " * max[theta[M]] * " (upper error)" / (alpha/2) * " over the search grid of " * theta[M] * ", direct summation of Poisson probabilities."))
}
stat_figure("Nonomiya_Fig2", 17, 18, draw)
check_summary()
