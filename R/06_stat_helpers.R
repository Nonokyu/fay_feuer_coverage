# Helpers for the figures and tables of the article: R/06a, R/06b and R/06c.
# Self-contained. The
# statistical functions are the definitions used by R/01-R/04 (Fay-Feuer limits in the chi-square form of
# Fay and Feuer 1997, eq. (11); gamma quantile with given mean and variance; Garwood limits).
# Reading of output/ and the checks of recorded values: read_out_line, check_value.
# Base R only.

OUT <- "output"
STAT_FIG <- "figures"
STAT_TAB <- "tables"

# ---- statistics --------------------------------------------------------------------------------------
z_of <- function(alpha) qnorm(1 - alpha / 2)
k_as <- function(alpha) (z_of(alpha)^2 + 2) / 3                       # required increment (Proposition 3)
k_0 <- function(alpha) -log(alpha / 2) / (1 + z_of(alpha))            # increment that removes the K = 0 peak
q_gamma_mv <- function(p, mean, var) {                                # gamma quantile with mean and variance
  n <- max(length(p), length(mean), length(var)); out <- numeric(n)
  p <- rep_len(p, n); mean <- rep_len(mean, n); var <- rep_len(var, n)
  pos <- mean > 0 & var > 0
  out[pos] <- qgamma(p[pos], shape = mean[pos]^2 / var[pos], scale = var[pos] / mean[pos])
  pm <- mean > 0 & var <= 0; out[pm] <- mean[pm]
  out
}
# Fay-Feuer limits (Fay and Feuer 1997, eq. (11)) in the chi-square form of R/01 and R/04
ff_upper <- function(y, v, wm, alpha) (v + wm^2) / (2 * (y + wm)) * qchisq(1 - alpha / 2, 2 * (y + wm)^2 / (v + wm^2))
ff_lower <- function(y, v, alpha) ifelse(y > 0, v / (2 * y) * qchisq(alpha / 2, 2 * y^2 / pmax(v, 1e-300)), 0)
garwood_upper <- function(n, alpha) qgamma(1 - alpha / 2, n + 1)

# ---- reading output files and checks against docs --------------------------------
read_out_line <- function(file, line, regex) {
  path <- file.path(OUT, file); x <- readLines(path, warn = FALSE)
  if (length(x) < line) stop(sprintf("%s has %d lines; line %d was requested", path, length(x), line))
  s <- x[line]
  if (!grepl(regex, s, perl = TRUE)) stop(sprintf("%s line %d does not match /%s/:\n  %s", path, line, regex, s))
  s
}
line_numbers <- function(s) as.numeric(regmatches(s, gregexpr("[-+]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?", s))[[1]])
grab <- function(s, regex) {
  m <- regmatches(s, regexec(regex, s, perl = TRUE))[[1]]
  if (length(m) < 2) stop(sprintf("pattern /%s/ not found in:\n  %s", regex, s))
  as.numeric(m[2])
}
CHECK_LOG <- new.env(); CHECK_LOG$n <- 0
check_value <- function(label, value, expected, tol, source_doc) {
  ok <- length(value) == length(expected) && isTRUE(all(abs(value - expected) <= tol))
  cat(sprintf("%-6s %-78s value %-14s docs %-14s tol %-8s (%s)\n", if (ok) "OK" else "FAIL", label,
              paste(signif(value, 8), collapse = ","), paste(signif(expected, 8), collapse = ","),
              paste(unique(signif(tol, 3)), collapse = ","), source_doc))
  CHECK_LOG$n <- CHECK_LOG$n + 1
  if (!ok) stop("check failed: ", label)
  invisible(ok)
}
check_summary <- function() cat(sprintf("\nchecks: %d, all passed\n", CHECK_LOG$n))

# ---- LaTeX tabular fragments (booktabs) ----------------------------------------------------------------
write_tabular <- function(file, colspec, header_lines, body_rows, midrules_after = integer(0), comment = NULL) {
  dir.create(STAT_TAB, showWarnings = FALSE, recursive = TRUE)
  con <- file(file.path(STAT_TAB, file), "w"); on.exit(close(con))
  if (!is.null(comment)) writeLines(paste("%", comment), con)
  writeLines(c(sprintf("\\begin{tabular}{%s}", colspec), "\\toprule", header_lines, "\\midrule"), con)
  for (i in seq_along(body_rows)) { writeLines(paste(body_rows[[i]], "\\\\"), con); if (i %in% midrules_after) writeLines("\\midrule", con) }
  writeLines(c("\\bottomrule", "\\end{tabular}"), con)
}
row_tex <- function(...) paste(c(...), collapse = " & ")
bold_if <- function(s, cond) ifelse(cond, paste0("\\textbf{", s, "}"), s)
tex_r <- function(x) if (x < 0.001) sprintf("$10^{%d}$", round(log10(x))) else format(x)

# ---- figures: the same drawing as vector PDF (LaTeX) and EPS (submission), fonts embedded -------------
# Black only (no tints, no grey: author guidelines of Stat, "Tints are not acceptable"); Arial 8 pt.
stat_figure <- function(base, width_cm, height_cm, draw, pointsize = 8) {
  dir.create(STAT_FIG, showWarnings = FALSE, recursive = TRUE)
  pdf_file <- file.path(STAT_FIG, paste0(base, ".pdf")); eps_file <- file.path(STAT_FIG, paste0(base, ".eps"))
  cairo_pdf(pdf_file, width = width_cm / 2.54, height = height_cm / 2.54, pointsize = pointsize, family = "Arial")
  draw(); invisible(dev.off())
  cairo_ps(eps_file, width = width_cm / 2.54, height = height_cm / 2.54, pointsize = pointsize, family = "Arial", onefile = FALSE)
  draw(); invisible(dev.off())
  check_fonts(pdf_file); check_eps(eps_file)
}
fonts_of_pdf <- function(path) {
  x <- system2("pdffonts", shQuote(path), stdout = TRUE); rows <- x[-(1:2)]
  emb <- vapply(strsplit(trimws(rows), "\\s+"), function(f) f[length(f) - 4], character(1))
  list(text = x, n = length(rows), all_embedded = length(rows) > 0 && all(emb == "yes"))
}
check_fonts <- function(path) {
  if (!nzchar(Sys.which("pdffonts"))) stop("pdffonts (poppler) not found")
  f <- fonts_of_pdf(path); cat(paste(f$text, collapse = "\n"), "\n")
  check_value(sprintf("%s: all %d fonts embedded (pdffonts)", basename(path), f$n), as.numeric(f$all_embedded), 1, 0, "Stat guidelines; font check")
}
check_eps <- function(path) {
  x <- readLines(path, n = 400, warn = FALSE)
  hdr <- grepl("^%!PS-Adobe-3\\.0 EPSF-3\\.0", x[1]); needed <- any(grepl("^%%DocumentNeededResources", x))
  res <- sum(grepl("^%%BeginResource: font", readLines(path, warn = FALSE)))
  # second route: convert with Ghostscript to PDF and list the fonts
  gs_ok <- NA
  if (nzchar(Sys.which("gs"))) {
    tmp <- tempfile(fileext = ".pdf")
    system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-dEPSCrop", "-sDEVICE=pdfwrite", paste0("-o", shQuote(tmp)), shQuote(path)), stdout = FALSE, stderr = FALSE)
    gs_ok <- file.exists(tmp) && fonts_of_pdf(tmp)$all_embedded
  }
  check_value(sprintf("%s: EPSF header, %d embedded font resources, none needed from the printer, fonts embedded after gs", basename(path), res),
              c(hdr, res > 0, !needed, isTRUE(gs_ok)), c(1, 1, 1, 1), 0, "Stat guidelines: .eps")
}
panel_label <- function(s) mtext(s, side = 3, line = 0.3, adj = 0, font = 2, cex = 1)
