# Reports (specification E1, section 6). Order: identification and region first, then precision, then
# predicted reliability. Every number carries its provenance: "analytic" (expected information, asymptotic),
# "approximate" (Laplace), "simulated" (full Bayesian fits). The words "power", "adequate" and
# "significant" are not used.

.fmt <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))

# Half-life precision factor; above 100 the half-life is not estimable in any practical sense.
.hl <- function(x) ifelse(is.na(x), "NA", ifelse(x > 100, ">100", formatC(x, format = "f", digits = 2)))

.region_message <- function(region) {
  out <- sum(!region$inside_validated_box)
  msg <- character()
  if (out > 0) msg <- c(msg, sprintf(paste(
    "%d of %d grid points lie outside the parameter box where the source study validated the calculus",
    "(delta*gap in [0.25, 1], kappa in [0.4, 1], beta in [-1.5, 0.5], alpha in [0.5, 1.5]); results there are",
    "extrapolations."), out, nrow(region)))
  hi <- region$load >= 2
  if (any(hi)) msg <- c(msg, sprintf(paste(
    "%d grid point(s) have load index alpha*kappa/(delta*gap) >= 2. In the source study every case where",
    "the expected-information ordering of schedules failed to predict the finite-sample ordering had load",
    "above 2 (none below 1.6). This is a post hoc observation, not a tested threshold: check those points",
    "with simulate_recovery()."), sum(hi)))
  msg
}

#' @export
print.ema_check <- function(x, ...) {
  t <- x$table
  cat("Design check (analytic; ", x$n_hist, " simulated histories per point)\n\n", sep = "")
  for (s in unique(t$schedule)) {
    k <- t[t$schedule == s, ]
    cat(sprintf("%s  [evidence: %s]\n", s, k$evidence[1]))
    if (any(!k$identified)) cat(sprintf("  NOT IDENTIFIED at %d of %d points (reciprocal condition < 1e-8).\n",
                                        sum(!k$identified), nrow(k)))
    if (any(k$single_lag, na.rm = TRUE)) cat(paste(
      "  All consequences are seen at a single lag: alpha and delta cannot be separated (Prop. 1).\n"))
    cat(sprintf("  prompts/person %s; consequences/person %s (10th pct %s)\n",
                .fmt(mean(k$prompts), 1), .fmt(mean(k$consequences), 1), .fmt(min(k$consequences_p10), 0)))
    if (any(k$near_ceiling, na.rm = TRUE)) cat(sprintf(paste(
      "  Near ceiling at %d point(s): mean choice probability shortly after a consequence > 0.9;",
      "precision is limited by saturation there.\n"), sum(k$near_ceiling, na.rm = TRUE)))
    if (any(k$probe_outside_share > 0.05, na.rm = TRUE)) cat(sprintf(
      "  %s of event-triggered prompts fall outside the waking window.\n",
      paste0(round(100 * max(k$probe_outside_share, na.rm = TRUE)), "%")))
  }
  m <- .region_message(t[!duplicated(t$point), ])
  if (length(m)) cat("\n", paste(strwrap(m, prefix = "  "), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @export
print.ema_comparison <- function(x, ...) {
  t <- x$table
  cat(sprintf("Schedule comparison (analytic, per person; matched on %s prompts; reference: %s)\n",
              x$match, x$reference))
  cat(sprintf("%d grid point(s), %d histories each, %d bootstrap resamples\n\n", nrow(x$grid), x$n_hist, x$n_boot))
  agg <- do.call(rbind, lapply(split(t, t$schedule), function(k) data.frame(
    schedule = k$schedule[1], prompts = .fmt(mean(k$prompts), 1),
    se_alpha = paste0(.fmt(min(k$se_alpha)), "-", .fmt(max(k$se_alpha))),
    rel_se_alpha = paste0(.fmt(min(k$rel_se_alpha), 2), "-", .fmt(max(k$rel_se_alpha), 2)),
    halflife_x = paste0(.hl(min(k$halflife_factor)), "-", .hl(max(k$halflife_factor))),
    cor = .fmt(mean(k$cor_alpha_logdelta), 2), CV = .fmt(mean(k$CV), 2),
    worst_loss = .fmt(max(k$loss_vs_best), 2), evidence = k$evidence[1])))
  agg <- agg[match(x$robust$schedule, agg$schedule), ]
  print(agg, row.names = FALSE, right = FALSE)
  cat("\nRanges are over the grid. halflife_x: the half-life is known within a factor exp(SE(log delta));\n")
  cat("\">100\" means the half-life is not estimable with that schedule at some point of the grid.\n")
  cat(sprintf("Robust choice (smallest worst-case SE(alpha) relative to the best schedule at each point): %s\n",
              x$robust_choice))
  if (length(unique(x$orderings$ordering)) > 1)
    cat("The ordering of schedules changes across the grid; see $orderings and $table.\n")
  m <- .region_message(x$region)
  if (length(m)) cat("\n", paste(strwrap(m, prefix = "  "), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @export
print.ema_budget <- function(x, ...) {
  cat(sprintf("Predicted reliability (approximate; %d simulated persons per budget and point)\n", x$n_persons))
  cat(sprintf("Target Spearman for alpha: %.2f\n\n", x$target))
  n <- x$needed
  for (i in seq_len(nrow(n))) cat(sprintf("  point %d: %s\n", n$point[i],
    if (is.na(n$budget_for_target[i])) "target not reached within the budgets evaluated" else
      sprintf("about %s %s (%s answered prompts per person)", .fmt(n$budget_for_target[i], 0), x$unit,
              .fmt(n$prompts_for_target[i], 0))))
  cat("\n", paste(strwrap(x$calibration_note, prefix = "  "), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @export
print.ema_recovery <- function(x, ...) {
  cat(sprintf("Simulated recovery (full Bayesian fits; N = %d, %d replication(s) per schedule)\n\n", x$N, x$R))
  s <- x$summary
  s$value <- paste0(.fmt(s$mean), " (MCSE ", .fmt(s$mcse), ")")
  print(stats::reshape(s[, c("schedule", "measure", "value")], idvar = "measure", timevar = "schedule",
                       direction = "wide"), row.names = FALSE, right = FALSE)
  cat("\nSpearman and coverage are unconditional: a fit that did not converge counts as 0.\n")
  invisible(x)
}

#' @export
summary.ema_comparison <- function(object, ...) object$table

#' @export
summary.ema_check <- function(object, ...) object$table

#' @export
summary.ema_budget <- function(object, ...) object$curve

#' @export
summary.ema_recovery <- function(object, ...) object$summary

#' Plot a schedule comparison or a reliability curve
#'
#' @param x An `ema_comparison` or `ema_budget`.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
plot.ema_comparison <- function(x, ...) {
  t <- x$table
  sch <- x$robust$schedule
  op <- graphics::par(mar = c(5, 9, 3, 1)); on.exit(graphics::par(op))
  rng <- range(c(t$rel_lo, t$rel_hi, t$rel_se_alpha), na.rm = TRUE)
  graphics::plot(NA, xlim = rng, ylim = c(0.5, length(sch) + 0.5), yaxt = "n", ylab = "",
                 xlab = sprintf("SE(alpha) relative to %s (grid points; 95%% bootstrap intervals)", x$reference),
                 main = "Expected precision of person-level alpha (analytic)")
  graphics::axis(2, at = seq_along(sch), labels = sch, las = 1)
  graphics::abline(v = 1, col = "grey60", lty = 2)
  pts <- sort(unique(t$point)); off <- if (length(pts) > 1) seq(-0.25, 0.25, length.out = length(pts)) else 0
  for (j in seq_along(sch)) for (i in seq_along(pts)) {
    k <- t[t$schedule == sch[j] & t$point == pts[i], ]
    y <- j + off[i]
    graphics::segments(k$rel_lo, y, k$rel_hi, y, col = "grey40")
    graphics::points(k$rel_se_alpha, y, pch = 19, cex = 0.6)
  }
  invisible(x)
}

#' @rdname plot.ema_comparison
#' @export
plot.ema_budget <- function(x, ...) {
  cc <- x$curve
  graphics::plot(cc$budget, cc$spearman_alpha, type = "n", ylim = c(0, 1), xlab = x$unit,
                 ylab = "Predicted Spearman (alpha)", main = "Predicted reliability of person-level alpha (approximate)")
  for (p in unique(cc$point)) {
    k <- cc[cc$point == p, ]; k <- k[order(k$budget), ]
    graphics::lines(k$budget, k$spearman_alpha, col = "grey40")
  }
  graphics::abline(h = x$target, lty = 2, col = "grey60")
  graphics::mtext("Optimistic by about 0.05 at the one cell where it was checked.", side = 3, line = 0.2, cex = 0.8)
  invisible(x)
}

#' Open the planner in a browser
#'
#' A Shiny front end for layers 1, 2 and 2b. Layer 3 is not run from the app.
#'
#' @param ... Passed to [shiny::runApp()].
#' @return Called for its side effect.
#' @examples
#' \dontrun{
#' run_app()
#' }
#' @export
run_app <- function(...) {
  if (!requireNamespace("shiny", quietly = TRUE)) stop("run_app() needs the package shiny", call. = FALSE)
  shiny::runApp(system.file("shiny", package = "emaconsequence", mustWork = TRUE), ...)
}
