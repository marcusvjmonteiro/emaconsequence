# V1c, V1d, V1e of specification E1 (section 7). Usage: Rscript run_validation.R <source repo> <results dir>
# The source repository is read only for its frozen result files; no Study 2 output is read.
suppressMessages(library(emaconsequence))
a <- commandArgs(TRUE); src <- a[1]; out <- a[2]
schemes <- c("fixed", "jitter", "random", "twolag", "eventcont")
paper <- function(T = 100) setNames(lapply(schemes, ema_schedule_paper, T = T), schemes)
log <- character()
say <- function(...) { m <- sprintf(...); log <<- c(log, m); cat(m, "\n") }
t0 <- Sys.time()

# V1c: pilot cell against estudo2/fisher_info_results.csv
ref <- read.csv(file.path(src, "estudo2/fisher_info_results.csv"))
p <- m3_elicit(plogis(-0.5), plogis(0.5), log(2) / 0.5, 0.7)
cmp <- compare_schedules(paper(), p, n_hist = 2000, n_boot = 50, seed = 20261209)
v <- merge(ref, cmp$table, by.x = "scheme", by.y = "schedule")
v1c <- data.frame(scheme = v$scheme, T_ref = v$T_reg, T_planner = v$n_regular,
                  se_alpha_ref = v$se_alpha.x, se_alpha = v$se_alpha.y, se_logdelta_ref = v$se_logdelta.x,
                  se_logdelta = v$se_logdelta.y, cor_ref = v$cor_alpha_logdelta.x, cor = v$cor_alpha_logdelta.y)
v1c$rel_se_alpha <- abs(v1c$se_alpha / v1c$se_alpha_ref - 1)
v1c$rel_se_logdelta <- abs(v1c$se_logdelta / v1c$se_logdelta_ref - 1)
v1c$abs_cor <- abs(v1c$cor - v1c$cor_ref)
v1c$pass <- v1c$rel_se_alpha <= 0.05 & v1c$rel_se_logdelta <= 0.05 & v1c$abs_cor <= 0.03
write.csv(v1c, file.path(out, "V1c.csv"), row.names = FALSE)
say("V1c: %d of %d schemes pass (max rel SE(alpha) %.4f, max rel SE(log delta) %.4f, max abs cor %.4f) -> %s",
    sum(v1c$pass), nrow(v1c), max(v1c$rel_se_alpha), max(v1c$rel_se_logdelta), max(v1c$abs_cor),
    if (all(v1c$pass)) "PASS" else "FAIL")

# V1d: 9 C13g cells chosen before computing (V1d_selection.R)
cells <- read.csv(file.path(out, "V1d_cells.csv"))
g <- read.csv(file.path(src, "analitico/out/c13g_cells.csv"))
rows <- list()
for (i in seq_len(nrow(cells))) {
  cc <- g[g$cell == cells$cell[i], ]
  pp <- m3_elicit(plogis(cc$beta), plogis(cc$beta + cc$alpha), log(2) / cc$delta_dt, cc$kappa)
  r <- compare_schedules(paper(), pp, n_hist = 400, n_boot = 400, seed = 20261209 + cc$cell)$table
  for (s in schemes[-1]) {
    k <- r[r$schedule == s, ]
    c13 <- cc[[paste0("se_alpha_", s)]] / cc$se_alpha_fixed
    rows[[length(rows) + 1]] <- data.frame(cell = cc$cell, load = cells$load[i], scheme = s,
      primary = s == "random", ratio_c13g = c13, ratio_planner = k$rel_se_alpha, lo = k$rel_lo, hi = k$rel_hi,
      covered = k$rel_lo <= c13 & c13 <= k$rel_hi, sign_agrees = sign(k$rel_se_alpha - 1) == sign(c13 - 1))
  }
}
v1d <- do.call(rbind, rows)
write.csv(v1d, file.path(out, "V1d.csv"), row.names = FALSE)
pr <- v1d[v1d$primary, ]
say("V1d (primary, random vs fixed): interval covers C13g in %d of 9 cells; sign agrees in %d of 9 -> %s",
    sum(pr$covered), sum(pr$sign_agrees), if (sum(pr$covered) >= 8 && all(pr$sign_agrees)) "PASS" else "FAIL")
se <- v1d[!v1d$primary, ]
say("V1d (secondary, jitter/twolag/eventcont vs fixed): covered %d of %d; sign agrees %d of %d (reported, not a gate)",
    sum(se$covered), nrow(se), sum(se$sign_agrees), nrow(se))

# V1e: layer 2b at about 100 signals against analitico/out/c15_curves.csv
cur <- read.csv(file.path(src, "analitico/out/c15_curves.csv"))
cur <- cur[cur$scheme %in% schemes & cur$signals >= 95 & cur$signals <= 105, ]
rows <- list()
for (j in seq_len(nrow(cur))) {
  b <- prompts_needed(ema_schedule_paper(cur$scheme[j], cur$T_reg[j]), p, budgets = cur$T_reg[j],
                      n_persons = 2000, seed = 20261209 + j)
  rows[[j]] <- data.frame(scheme = cur$scheme[j], T_reg = cur$T_reg[j], spearman_c15 = cur$spearman[j],
                          spearman_planner = b$curve$spearman_alpha, R_c15 = cur$R[j], R_planner = b$curve$R_alpha)
}
v1e <- do.call(rbind, rows)
v1e$abs_diff <- abs(v1e$spearman_planner - v1e$spearman_c15)
v1e$pass <- v1e$abs_diff <= 0.02
write.csv(v1e, file.path(out, "V1e.csv"), row.names = FALSE)
say("V1e: %d of %d schemes within 0.02 (max abs diff %.4f) -> %s", sum(v1e$pass), nrow(v1e), max(v1e$abs_diff),
    if (all(v1e$pass)) "PASS" else "FAIL")
say("elapsed: %.1f min; R %s; emaconsequence %s", as.numeric(difftime(Sys.time(), t0, units = "mins")),
    getRversion(), packageVersion("emaconsequence"))
writeLines(log, file.path(out, "summary.txt"))
