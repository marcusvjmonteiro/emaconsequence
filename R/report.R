# Reports (specification E1, section 6). Order: identification and region first, then precision, then
# predicted reliability. Every number carries its provenance: "analytic" (expected information, asymptotic),
# "approximate" (Laplace), "simulated" (full Bayesian fits). The words "power", "adequate" and
# "significant" are not used.

.fmt <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))

.assumptions <- function() paste(
  "Model M3 (regime R1): at each answered prompt that finds the person in the choice situation, the log-odds",
  "of the target behaviour is beta plus, for each earlier occurrence followed by the consequence, a jump alpha",
  "that decays exponentially at rate delta in clock time (half-life log(2)/delta), overnight included unless",
  "night_decay = FALSE. Consequences are recorded without error; no saturation; beta constant over the study;",
  "person-level alpha, log delta and beta are normal.")

.wrap <- function(x, prefix = "") paste(strwrap(x, prefix = prefix), collapse = "\n")

.translate <- function(params) {
  rng <- function(v, d = 2) if (length(v) == 1) format(round(v, d)) else
    sprintf("%s to %s", format(round(v[1], d)), format(round(v[2], d)))
  g <- m3_grid(params, 2)
  c(sprintf("alpha = %s (choice probability p0 = %s with no recent consequence; p1 = %s right after one)",
            rng(range(g$alpha)), rng(params$p0), rng(params$p1)),
    sprintf("delta = %s per hour (half-life %s h); beta = %s; kappa = %s", rng(range(g$delta), 3),
            rng(params$half_life), rng(range(g$beta)), rng(params$kappa)),
    if (all(lengths(params[c("p0", "p1", "half_life", "kappa")]) == 1))
      "All four quantities were given as single values: the comparison holds for those values only.")
}

.header <- function(params) {
  cat(.wrap(.assumptions()), "\n", sep = "")
  cat(paste(.translate(params), collapse = "\n"), "\n\n", sep = "")
}

.extrap_label <- "extrapolation: computed with the same model, not validated by the paper's checks"

# Half-life precision factor; above 100 the half-life is not estimable in any practical sense.
.hl <- function(x) ifelse(is.na(x), "NA", ifelse(x > 100, ">100", formatC(x, format = "f", digits = 2)))

.region_message <- function(region) {
  out <- sum(!region$inside_validated_box)
  msg <- character()
  if (out > 0) msg <- c(msg, sprintf(paste(
    "%d of %d grid points lie outside the parameter box of the paper's analytic validation",
    "(delta*gap in [0.25, 1], kappa in [0.4, 1], beta in [-1.5, 0.5], alpha in [0.5, 1.5]); rows marked",
    "\"extrapolation\": computed with the same model, not validated by the paper's checks."), out, nrow(region)))
  msg <- c(msg, sprintf(paste(
    "Load index alpha*kappa/(delta*gap) over the grid: %s to %s. Post hoc summary from a grid of 81 cells; in",
    "that grid and in 16 new cells, event-triggered probes never lost to a fixed schedule when load < 2. Load >= 2",
    "is not a failure prediction. The index ignores beta."), .fmt(min(region$load), 2), .fmt(max(region$load), 2)))
  msg
}

#' @export
print.ema_check <- function(x, ...) {
  t <- x$table
  cat("Design check (analytic; ", x$n_hist, " simulated histories per point)\n\n", sep = "")
  .header(x$params)
  for (s in unique(t$schedule)) {
    k <- t[t$schedule == s, ]
    cat(sprintf("%s  [evidence: %s]\n", s, k$evidence[1]))
    if (any(!k$identified)) cat(sprintf("  NOT IDENTIFIED at %d of %d points (reciprocal condition < 1e-8).\n",
                                        sum(!k$identified), nrow(k)))
    if (any(k$single_lag, na.rm = TRUE)) cat(paste(
      "  All consequences are seen at a single lag: alpha and delta cannot be separated (Prop. 1).\n"))
    d <- x$schedules[[s]]$days
    cat(sprintf("  answered prompts/person %s%s; occurrences/person %s; consequences/person %s (10th pct %s)\n",
                .fmt(mean(k$prompts), 1),
                if (is.finite(d) && mean(k$probes) > 0) sprintf(" (of which event-triggered %s, %s per day)",
                  .fmt(mean(k$probes), 1), .fmt(mean(k$probes) / d, 1)) else "",
                .fmt(mean(k$occurrences), 1), .fmt(mean(k$consequences), 1), .fmt(min(k$consequences_p10), 0)))
    if (any(is.finite(k$ceiling_p)))
      cat(sprintf("  mean choice probability within half a half-life after a consequence: %s to %s\n",
                  .fmt(min(k$ceiling_p, na.rm = TRUE), 2), .fmt(max(k$ceiling_p, na.rm = TRUE), 2)))
    if (any(k$near_ceiling, na.rm = TRUE)) cat(sprintf(paste(
      "  At %d point(s) it exceeds 0.9 (a reporting convention): after consequences the target behaviour is near",
      "certain; prompts placed right after consequences carry little information (Bernoulli ceiling).\n"),
      sum(k$near_ceiling, na.rm = TRUE)))
    if (any(k$probe_outside_share > 0.05, na.rm = TRUE)) cat(sprintf(
      "  %s of event-triggered prompts fall outside the waking window: the burden and the information of this design are overstated.\n",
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
  .header(x$params)
  agg <- do.call(rbind, lapply(split(t, t$schedule), function(k) data.frame(
    schedule = k$schedule[1], prompts = .fmt(mean(k$prompts), 1),
    se_alpha = paste0(.fmt(min(k$se_alpha)), "-", .fmt(max(k$se_alpha))),
    rel_se_alpha = paste0(.fmt(min(k$rel_se_alpha), 2), "-", .fmt(max(k$rel_se_alpha), 2)),
    halflife_x = paste0(.hl(min(k$halflife_factor)), "-", .hl(max(k$halflife_factor))),
    probes = .fmt(mean(k$probes), 1),
    cor = .fmt(mean(k$cor_alpha_logdelta), 2), CV = .fmt(mean(k$CV), 2),
    worst_loss = .fmt(max(k$loss_vs_best), 2), evidence = k$evidence[1])))
  agg <- agg[match(x$robust$schedule, agg$schedule), ]
  print(agg, row.names = FALSE, right = FALSE)
  cat("\nRanges are over the grid. halflife_x: the half-life is known within a factor exp(SE(log delta));\n")
  cat("\">100\" means the half-life is not estimable with that schedule at some point of the grid.\n")
  cat(sprintf("Robust choice (smallest worst-case SE(alpha) relative to the best schedule at each point): %s\n",
              x$robust_choice))
  if (any(x$table$extrapolation)) cat("Some rows are outside the validated region or use a schedule type without evidence: see $table$extrapolation.\n")
  if (length(unique(x$orderings$ordering)) > 1)
    cat("The ordering of schedules changes across the grid; see $orderings and $table.\n")
  m <- .region_message(x$region)
  if (length(m)) cat("\n", paste(strwrap(m, prefix = "  "), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @export
print.ema_budget <- function(x, ...) {
  cat(sprintf("Predicted reliability (approximate; %d simulated persons per budget and point)\n\n", x$n_persons))
  .header(x$params)
  cat(sprintf("Target Spearman for alpha: %.2f\n\n", x$target))
  n <- x$needed
  for (i in seq_len(nrow(n))) cat(sprintf("  point %d: %s\n", n$point[i],
    if (is.na(n$budget_for_target[i])) "target not reached within the budgets evaluated" else
      sprintf("about %s %s (%s answered prompts per person)", .fmt(n$budget_for_target[i], 0), x$unit,
              .fmt(n$prompts_for_target[i], 0))))
  cat("  (Predictions for log delta are in $curve; they are less validated than those for alpha.)\n")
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
