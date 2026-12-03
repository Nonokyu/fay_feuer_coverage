# Fay and Feuer (1997) Table II structure scaled by k (Supporting Information): value of the
# tau-limit formula (c -> infinity at fixed tau^2 = V, weights in units of w_M),
#   miss = sum_n p(n; theta_M) Phi((theta_M - n - 1 - z sqrt(n + 1 + tau^2)) / tau),
# at theta_M = k * theta_M(1), tau^2 = V(k), with the weights and authors' rates of R/03_realistic_example.R.
# The formula treats the other strata as a normal sum with variance tau^2 and ignores the gamma skewness
# (exact only as c -> infinity); it is compared with the Monte Carlo values of output/03 (iii-c).
# Run from the repository root:  Rscript R/05_table2_tau_limit.R > output/05_table2_tau_limit.txt 2>&1
# Base R only; under a second.

source("R/A0_data_check.R")   # stops with instructions if a data file is missing (data/README.md)
need_data("data/fay1997_table2.csv")
ff <- read.csv("data/fay1997_table2.csv")
s <- ff$births_all_orders / sum(ff$births_all_orders); n <- ff$births_order5plus
w <- s / n; r <- w / max(w); M <- which.max(w)
lam <- ff$cases_order5plus / n; lam[1] <- 136 / 319933      # authors' simulation rates, as in R/03
th1 <- n * lam
z <- qnorm(0.975)
miss_tau <- function(t2, tau) {
  nn <- 0:(ceiling(t2 + 20 * sqrt(t2) + 40))
  sum(dpois(nn, t2) * pnorm((t2 - nn - 1 - z * sqrt(nn + 1 + tau^2)) / tau))
}
cat(sprintf("theta_M at k = 1: %.6f; c / theta_M = %.3f, V / theta_M = %.5f (R/03: kappa_c 15.690, kappa_V 0.10094)\n",
            th1[M], sum(r[-M] * th1[-M]) / th1[M], sum(r[-M]^2 * th1[-M]) / th1[M]))
cat("k      theta_M   c        tau^2 = V   tau-limit miss   coverage   (alpha = 0.05, value at theta_M, not a sup)\n")
for (k in c(68, 102, 200, 500, 1000)) {
  th <- k * th1; tau2 <- sum(r[-M]^2 * th[-M])
  m <- miss_tau(th[M], sqrt(tau2))
  cat(sprintf("%-6g %-9.2f %-8.1f %-11.3f %.5f          %.4f\n", k, th[M], sum(r[-M] * th[-M]), tau2, m, 1 - m))
}
