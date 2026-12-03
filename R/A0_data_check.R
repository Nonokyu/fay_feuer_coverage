# Check that the data files a script needs are present in data/, and stop with instructions if not.
# Read by R/03_realistic_example.R, R/03b_higher_levels.R and R/05_table2_tau_limit.R with
# source("R/A0_data_check.R").
# Three of the data files are not distributed with this repository (their terms of redistribution were not
# confirmed); data/README.md describes how to obtain and format them.
need_data <- function(files) {
  miss <- files[!file.exists(files)]
  if (length(miss)) {
    cat("This script needs the following data file(s), which are not distributed with this repository:\n",
        paste0("  ", miss, "\n"),
        "Obtain them from their sources as described in data/README.md (section \"Files not distributed\"),\n",
        "save them under these names, and run the script again. The recorded output of this script is in output/.\n",
        sep = "")
    quit(save = "no", status = 3)
  }
  invisible(TRUE)
}
