# V1d cell selection, run before any planner computation on these cells (specification E1, section 7).
# Rule fixed here: load = alpha * kappa / delta_dt; cells split into load tertiles; 3 cells drawn per tertile
# with seed 20261209. Primary comparison: random vs fixed (the contrast with the largest analytic gap and the
# one tested at finite sample in Study 2); the other three schemes vs fixed are reported as secondary.
# Usage: Rscript V1d_selection.R <source repo> <output csv>
a <- commandArgs(TRUE)
g <- read.csv(file.path(a[1], "analitico/out/c13g_cells.csv"))
g$load <- g$alpha * g$kappa / g$delta_dt
g$tertile <- cut(g$load, quantile(g$load, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = 1:3)
set.seed(20261209)
pick <- do.call(rbind, lapply(split(g, g$tertile), function(d) d[sort(sample(nrow(d), 3)), ]))
write.csv(pick[, c("cell", "delta_dt", "kappa", "beta", "alpha", "load", "tertile")], a[2], row.names = FALSE)
print(pick[, c("cell", "delta_dt", "kappa", "beta", "alpha", "load", "tertile")], row.names = FALSE)
