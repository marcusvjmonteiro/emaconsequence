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

# Level 2 of record R2: stated once per report, with the reasons per schedule.
.not_covered_message <- function(schedules) {
  m <- character()
  for (nm in names(schedules)) {
    r <- .not_covered(schedules[[nm]])
    if (length(r)) m <- c(m, sprintf("%s: %s.", nm, paste(r, collapse = "; ")))
  }
  if (!length(m)) return(character())
  c("Not covered by the paper's checks (no analytic or finite-sample check of the paper includes these features):", m,
    "The numbers are computed with the same model and are not wrong for that reason; simulated recovery (layer 3) is the remedy.")
}

# Half-life precision factor; above 100 the half-life is not estimable in any practical sense.
.hl <- function(x) ifelse(is.na(x), "NA", ifelse(x > 100, ">100", formatC(x, format = "f", digits = 2)))

# Region and load message, one line per schedule (audit 2026-12-09, I4). `region` has columns schedule,
# inside_validated_box, load. Wording of C4 as fixed in specification E1, section 4.1 (M1: symbols restored).
.region_message <- function(region) {
  msg <- character()
  for (s in unique(region$schedule)) {
    r <- region[region$schedule == s, ]
    out <- sum(!r$inside_validated_box)
    msg <- c(msg, sprintf("%s: %d of %d grid points outside the validated box; load index %s to %s%s.", s, out,
                          nrow(r), .fmt(min(r$load), 2), .fmt(max(r$load), 2),
                          if (any(r$load < 0)) " (negative because alpha < 0: the index is not defined there)" else ""))
  }
  c(msg, paste(
    "Validated box of the paper's analytic checks: delta*gap in [0.25, 1], kappa in [0.4, 1], beta in [-1.5, 0.5],",
    "alpha in [0.5, 1.5]; gap = mean interval between answered prompts within the day."),
    paste0("Rows marked ", .sym("\u2020", "+"), ": ", .extrap_label, "."),
    paste(
    "Load index alpha*kappa/(delta*gap): post hoc summary from a grid of 81 cells; in that grid and in 16 new",
    sprintf("cells, event-triggered probes never lost to a fixed schedule when load < 2. Load %s 2 is not a failure",
            .sym("\u2265", ">=")), sprintf("prediction. The index ignores %s.", .sym("\u03b2", "beta"))))
}

# Symbols with an ASCII fallback for locales without UTF-8.
.utf8 <- function() isTRUE(l10n_info()[["UTF-8"]])
.sym <- function(u, a) if (.utf8()) u else a
.dagger <- function(x) ifelse(x, .sym("\u2020", "+"), "")

#' @export
print.ema_check <- function(x, ..., .header_ = TRUE, .region_ = TRUE) {
  t <- x$table
  if (.header_) {
    cat("Design check (analytic; ", x$n_hist, " simulated histories per point)\n\n", sep = "")
    .header(x$params)
  }
  for (s in unique(t$schedule)) {
    k <- t[t$schedule == s, ]
    cat(sprintf("%s%s  [evidence: %s]\n", s, if (any(k$extrapolation)) paste0(" ", .dagger(TRUE)) else "", k$evidence[1]))
    d <- x$schedules[[s]]$days
    cat(sprintf("  answered prompts/person %s%s; occurrences/person %s; consequences/person %s (10th pct %s)\n",
                .fmt(mean(k$prompts), 1),
                if (is.finite(d) && mean(k$probes) > 0) sprintf(" (of which event-triggered %s, %s per day)",
                  .fmt(mean(k$probes), 1), .fmt(mean(k$probes) / d, 1)) else "",
                .fmt(mean(k$occurrences), 1), .fmt(mean(k$consequences), 1), .fmt(min(k$consequences_p10), 0)))
    if (any(!k$identified)) cat(sprintf("  NOT IDENTIFIED at %d of %d points (reciprocal condition < 1e-8).\n",
                                        sum(!k$identified), nrow(k)))
    if (any(k$practically_unseparable, na.rm = TRUE)) cat(sprintf(paste(
      "  alpha and delta practically not separable with this design at %d of %d points",
      "(|cor(alpha, log delta)| > 0.99 or lag CV < 0.05; thresholds chosen after seeing the pilot-cell results).\n"),
      sum(k$practically_unseparable, na.rm = TRUE), nrow(k)))
    if (any(k$single_lag, na.rm = TRUE)) cat(paste(
      "  All consequences are seen at a single lag: alpha and delta cannot be separated (Prop. 1).\n"))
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
  if (.region_) .print_region(t, x$schedules)
  invisible(x)
}

.print_region <- function(region, schedules = NULL) {
  m <- c(.region_message(region), if (!is.null(schedules)) .not_covered_message(schedules))
  cat("\n", paste(vapply(m, function(z) paste(strwrap(z, prefix = "  "), collapse = "\n"), ""), collapse = "\n"),
      "\n", sep = "")
}

#' @export
print.ema_comparison <- function(x, ..., .header_ = TRUE, .region_ = TRUE) {
  t <- x$table
  cat(sprintf("Schedule comparison (analytic, per person; matched on %s prompts; reference: %s)\n",
              x$match, x$reference))
  cat(sprintf("%d grid point(s), %d histories each, %d bootstrap resamples\n\n", nrow(x$grid), x$n_hist, x$n_boot))
  if (.header_) .header(x$params)
  rng <- function(v, d = 3) if (all(!is.finite(v))) "NA" else
    paste0(.fmt(min(v, na.rm = TRUE), d), "-", .fmt(max(v, na.rm = TRUE), d), if (any(!is.finite(v))) " (NA)" else "")
  agg <- do.call(rbind, lapply(split(t, t$schedule), function(k) data.frame(
    schedule = paste0(k$schedule[1], .dagger(any(k$extrapolation))),
    regular = paste0(min(k$n_regular), if (max(k$n_regular) > min(k$n_regular)) paste0("-", max(k$n_regular)) else "",
                     if (!all(k$matched)) " (UNMATCHED)" else ""),
    days = if (all(is.na(k$days_run))) "-" else rng(k$days_run, 1),
    prompts = .fmt(mean(k$prompts), 1),
    se_alpha = rng(k$se_alpha),
    se_alpha_tau = rng(k$se_alpha_over_tau, 2),
    rel_se_alpha = rng(k$rel_se_alpha, 2),
    halflife_x = paste0(.hl(min(k$halflife_factor)), "-", .hl(max(k$halflife_factor))),
    probes = .fmt(mean(k$probes), 1),
    cor = .fmt(mean(k$cor_alpha_logdelta), 2), CV = .fmt(mean(k$CV), 2),
    worst_loss = .fmt(max(k$loss_vs_best), 2), evidence = k$evidence[1])))
  agg <- agg[match(x$robust$schedule, sub("(\u2020|\\+)$", "", agg$schedule)), ]
  print(agg, row.names = FALSE, right = FALSE)
  cat("\nRanges are over the grid. regular/days: scheduled regular prompts and days after budget matching.\n")
  cat("se_alpha_tau = SE(alpha) / between-person SD of alpha: near or above 1, persons cannot be told apart on alpha.\n")
  cat("halflife_x: the half-life is known within a factor exp(SE(log delta));\n")
  cat("\">100\" means the half-life is not estimable with that schedule at some point of the grid.\n")
  cat(sprintf("Robust choice (smallest worst-case SE(alpha) relative to the best schedule at each point): %s\n",
              x$robust_choice))
  if (any(!x$table$matched)) cat("UNMATCHED: some schedules could not reach the reference budget; their SEs are at a different budget.\n")
  if (length(x$no_schedule_identified)) cat(sprintf(
    "No schedule is identified at grid point(s) %s: left out of the robust choice.\n",
    paste(x$no_schedule_identified, collapse = ", ")))
  if (any(x$robust$not_identified_points > 0)) cat(sprintf("Not identified at some points (infinite loss there): %s\n",
    paste(x$robust$schedule[x$robust$not_identified_points > 0], collapse = ", ")))
  if (length(unique(x$orderings$ordering)) > 1)
    cat("The ordering of schedules changes across the grid; see $orderings and $table.\n")
  if (any(t$practically_unseparable, na.rm = TRUE)) cat(sprintf(paste(
    "Practically not separable (|cor(alpha, log delta)| > 0.99 or lag CV < 0.05; reported, not treated as infinite loss): %s.\n"),
    paste(unique(t$schedule[t$practically_unseparable]), collapse = ", ")))
  if (.region_) .print_region(x$region, x$schedules)
  invisible(x)
}

#' @export
print.ema_budget <- function(x, ..., .header_ = TRUE) {
  cat(sprintf("Predicted reliability (approximate; %d simulated persons per budget and point)\n\n", x$n_persons))
  if (.header_) .header(x$params)
  cat(sprintf("Target Spearman for alpha: %.2f\n\n", x$target))
  n <- x$needed
  for (i in seq_len(nrow(n))) cat(sprintf("  point %d: %s\n", n$point[i],
    if (is.na(n$budget_for_target[i])) "target not reached within the budgets evaluated" else
      sprintf("%s %s %s (%s answered prompts per person)",
              if (isTRUE(n$at_or_below[i])) "at most" else "about", .fmt(n$budget_for_target[i], 0), x$unit,
              .fmt(n$prompts_for_target[i], 0))))
  cat("  (Predictions for log delta are in $curve; they are less validated than those for alpha.)\n")
  cat("\n", paste(strwrap(x$calibration_note, prefix = "  "), collapse = "\n"), "\n", sep = "")
  invisible(x)
}

#' @export
print.ema_recovery <- function(x, ...) {
  cat(sprintf("Simulated recovery (full Bayesian fits; N = %d, %d replication(s) per schedule)\n", x$N, x$R))
  if (!is.null(x$n_regular)) cat(sprintf("Matched on %s prompts (reference %s); regular prompts: %s\n", x$match,
    x$reference, paste(names(x$n_regular), x$n_regular, sep = " ", collapse = ", ")))
  cat("\n")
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
  graphics::mtext("Upper guide, not a forecast: higher than observed by 0.02 to 0.16 at the one parameter point checked.", side = 3, line = 0.2, cex = 0.8)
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

#' Full planner report in the order of the specification
#'
#' Prints, in order: model assumptions; counts; identification and ceiling; schedule comparison; budget; and
#' the validation status and region check. Any of the three inputs can be `NULL`.
#'
#' @param check An `ema_check` from [check_design()].
#' @param comparison An `ema_comparison` from [compare_schedules()].
#' @param budget An `ema_budget` from [prompts_needed()].
#' @return The inputs, invisibly, as a list.
#' @export
ema_report <- function(check = NULL, comparison = NULL, budget = NULL) {
  first <- Filter(Negate(is.null), list(check, comparison, budget))
  if (!length(first)) stop("give at least one of check, comparison, budget", call. = FALSE)
  cat("== 1. Model assumptions ==\n"); .header(first[[1]]$params)
  if (!is.null(check)) {
    cat("== 2-3. Counts, identification and ceiling (analytic) ==\n")
    print(check, .header_ = FALSE, .region_ = FALSE); cat("\n")
  }
  if (!is.null(comparison)) {
    cat("== 4. Schedule comparison (analytic) ==\n")
    print(comparison, .header_ = FALSE, .region_ = FALSE); cat("\n")
  }
  if (!is.null(budget)) {
    cat("== 5. Budget (approximate) ==\n")
    print(budget, .header_ = FALSE); cat("\n")
  }
  cat("== 6. Validation status and region ==\n")
  src <- if (!is.null(comparison)) comparison else check
  if (!is.null(src)) {
    tb <- src$table
    for (s in unique(tb$schedule)) cat(sprintf("  %s: %s\n", s, tb$evidence[tb$schedule == s][1]))
    .print_region(if (!is.null(comparison)) comparison$region else check$table, src$schedules)
  }
  invisible(list(check = check, comparison = comparison, budget = budget))
}
