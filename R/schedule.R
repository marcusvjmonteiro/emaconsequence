# Prompt schedules (specification E1, section 3.2). Time unit: hours from the start of the study.

.types_day <- c("fixed", "stratified", "random", "jitter", "custom")

#' Define an EMA prompt schedule
#'
#' @param days Number of study days.
#' @param prompts_per_day Scheduled prompts per day.
#' @param window Waking window in clock hours, `c(start, end)`, e.g. `c(9, 21)`.
#' @param type One of:
#'   * `"fixed"`: equally spaced prompts, one at the centre of each of `prompts_per_day` equal blocks;
#'   * `"stratified"`: one prompt uniformly at random within each block (common "semi-random" EMA);
#'   * `"random"`: `prompts_per_day` prompts uniformly at random in the window (a Poisson process with
#'     the daily count fixed);
#'   * `"jitter"`: the fixed prompts each displaced uniformly by up to 25% of the gap, so that consecutive
#'     gaps vary by up to about 50%;
#'   * `"custom"`: the prompt times in `times`.
#' @param probe_lag Optional lag in hours of an extra prompt after each occurrence of the target behaviour
#'   reported at a regular prompt (event-triggered prompt). `NULL` for none.
#' @param night_decay If `TRUE` (default) the effect of a consequence keeps decaying overnight in clock time.
#'   If `FALSE` the night is removed from the time axis (no forgetting during sleep).
#' @param opportunity Probability in (0, 1] that a regular prompt is answered and finds the person in the
#'   choice situation. Implemented by independent thinning of regular prompts.
#' @param probe_opportunity Probability in (0, 1] that an event-triggered prompt is answered and finds the
#'   person in the choice situation (default: the same as `opportunity`). A thinned probe does not happen and
#'   carries no choice. Set it to 1 to reproduce the source study, where every probe was answered (a warning is
#'   given when it exceeds `opportunity`). It is fixed when the schedule is made: changing `opportunity` in the
#'   object afterwards does not change it; build a new schedule instead.
#' @param times For `type = "custom"`: prompt times in hours from the start of the study (clock time).
#' @param label Optional name shown in reports.
#' @details Event-triggered prompts are scheduled by the event loop of the source study's generator (a
#'   planner copy that adds `probe_opportunity`; identical to the frozen generator when it is 1), which does
#'   not know the waking window. Probes falling outside the window are kept, and their share, measured in
#'   clock time from the triggering prompt, is reported by [check_design()]. With `night_decay = FALSE` a probe
#'   that would fall after the end of the window is placed at the start of the next waking window on the
#'   decay axis; it still counts as outside the window. Missed prompts are modelled as "no choice opportunity" (thinning). A missed prompt at
#'   which the behaviour did occur unrecorded is outside the model (regime R2 of the source study).
#' @return An object of class `ema_schedule`.
#' @examples
#' ema_schedule(days = 14, prompts_per_day = 5, type = "stratified")
#' ema_schedule(days = 14, prompts_per_day = 5, type = "stratified", probe_lag = 0.25)
#' @export
ema_schedule <- function(days, prompts_per_day, window = c(9, 21), type = "fixed", probe_lag = NULL,
                         night_decay = TRUE, opportunity = 1, probe_opportunity = opportunity, times = NULL,
                         label = NULL) {
  type <- match.arg(type, .types_day)
  if (!is.numeric(opportunity) || length(opportunity) != 1 || opportunity <= 0 || opportunity > 1)
    stop("`opportunity` must be one number in (0, 1]", call. = FALSE)
  if (!is.numeric(probe_opportunity) || length(probe_opportunity) != 1 || probe_opportunity <= 0 ||
      probe_opportunity > 1)
    stop("`probe_opportunity` must be one number in (0, 1]", call. = FALSE)
  if (!is.null(probe_lag) && probe_opportunity > opportunity)
    warning(sprintf(paste("probe_opportunity (%g) is above opportunity (%g): event-triggered prompts are assumed",
                          "to be answered more often than regular ones, which favours the probe design."),
                    probe_opportunity, opportunity), call. = FALSE)
  if (!is.null(probe_lag) && (!is.numeric(probe_lag) || length(probe_lag) != 1 || probe_lag <= 0))
    stop("`probe_lag` must be NULL or one positive number of hours", call. = FALSE)
  if (type == "custom") {
    if (is.null(times) || !is.numeric(times) || length(times) < 2 || any(!is.finite(times)) || any(times < 0))
      stop("`type = \"custom\"` needs `times`: at least two non-negative prompt times in hours", call. = FALSE)
    times <- sort(times)
    if (any(diff(times) <= 0)) stop("custom `times` must be distinct", call. = FALSE)
    days <- max(1, ceiling(max(times) / 24)); prompts_per_day <- length(times) / days
    window <- c(NA_real_, NA_real_)
  } else {
    if (!is.numeric(days) || length(days) != 1 || days < 1 || days != round(days))
      stop("`days` must be a positive whole number", call. = FALSE)
    if (!is.numeric(prompts_per_day) || length(prompts_per_day) != 1 || prompts_per_day < 1 ||
        prompts_per_day != round(prompts_per_day))
      stop("`prompts_per_day` must be a positive whole number", call. = FALSE)
    if (!is.numeric(window) || length(window) != 2 || window[1] < 0 || window[2] > 24 || window[1] >= window[2])
      stop("`window` must be c(start, end) in clock hours with 0 <= start < end <= 24", call. = FALSE)
  }
  if (is.null(label)) label <- paste0(type, if (!is.null(probe_lag)) sprintf("+probe%gh", probe_lag) else "")
  structure(list(days = days, prompts_per_day = prompts_per_day, window = window, type = type,
                 probe_lag = probe_lag, night_decay = night_decay, opportunity = opportunity,
                 probe_opportunity = probe_opportunity, times = times, label = label, unit = "hours"),
            class = "ema_schedule")
}

#' Schedules of the source study (no day structure)
#'
#' Reproduces the schedules of Studies 1 and 2 of the source study exactly, through the frozen `make_times`
#' (time unit = one prompt interval `dt`). Used for validation and to compare with the paper.
#'
#' @param scheme One of `"fixed"`, `"jitter"`, `"random"`, `"twolag"`, `"eventcont"`, `"paired"`.
#' @param T Number of regular prompts.
#' @param dt Prompt interval (default 1).
#' @param pair_gap For `"paired"` only.
#' @return An object of class `ema_schedule`.
#' @examples
#' ema_schedule_paper("eventcont", T = 61)
#' @export
ema_schedule_paper <- function(scheme, T, dt = 1, pair_gap = NULL) {
  scheme <- match.arg(scheme, c("fixed", "jitter", "random", "twolag", "eventcont", "paired"))
  if (scheme == "paired" && is.null(pair_gap))
    stop("`scheme = \"paired\"` needs `pair_gap` (the source study used 8 * dt / (delta * dt))", call. = FALSE)
  probe <- switch(scheme, twolag = 2.5 * dt, eventcont = 0.2 * dt, NULL)
  structure(list(days = NA_real_, prompts_per_day = NA_real_, window = c(NA_real_, NA_real_), type = "paper",
                 scheme = scheme, T = T, dt = dt, pair_gap = pair_gap, probe_lag = probe, night_decay = TRUE,
                 opportunity = 1, probe_opportunity = 1, times = NULL, label = paste0("paper:", scheme),
                 unit = "dt"),
            class = "ema_schedule")
}

#' Number of scheduled regular prompts of a schedule
#' @param schedule An `ema_schedule`.
#' @return An integer.
#' @export
n_regular <- function(schedule) {
  if (schedule$type == "paper") return(as.integer(schedule$T))
  if (schedule$type == "custom") return(length(schedule$times))
  as.integer(schedule$days * schedule$prompts_per_day)
}

#' Mean interval between consecutive prompts within a day
#' @param schedule An `ema_schedule`.
#' @return Hours (or `dt` units for paper schedules).
#' @export
mean_gap <- function(schedule) {
  if (schedule$type == "paper") return(schedule$dt)
  if (schedule$type == "custom") {
    d <- diff(schedule$times); return(stats::median(d[d < 12]))
  }
  diff(schedule$window) / schedule$prompts_per_day
}

# Clock times of the regular prompts of one person (random draws use the current RNG stream).
.clock_times <- function(s) {
  if (s$type == "custom") return(s$times)
  L <- diff(s$window); k <- s$prompts_per_day; g <- L / k
  one_day <- function() switch(s$type,
    fixed = s$window[1] + (seq_len(k) - 0.5) * g,
    stratified = s$window[1] + (seq_len(k) - 1 + stats::runif(k)) * g,
    random = sort(stats::runif(k, s$window[1], s$window[2])),
    jitter = s$window[1] + (seq_len(k) - 0.5 + stats::runif(k, -0.25, 0.25)) * g)
  unlist(lapply(seq_len(s$days) - 1, function(d) 24 * d + one_day()))
}

# Map clock time to the decay axis: clock time itself, or awake time when the night is removed.
.decay_axis <- function(s, clock) {
  if (isTRUE(s$night_decay) || s$type %in% c("custom", "paper")) return(clock)
  d <- floor(clock / 24); h <- clock - 24 * d
  d * diff(s$window) + (h - s$window[1])
}

# Inverse map (decay axis -> clock), used to report probes outside the window.
.clock_from_axis <- function(s, x) {
  if (isTRUE(s$night_decay) || s$type %in% c("custom", "paper")) return(x)
  L <- diff(s$window); d <- floor(x / L)
  24 * d + s$window[1] + (x - d * L)
}

#' Regular prompt times of one simulated person
#'
#' Draws one realisation of the schedule (random types use the current RNG stream), applies the opportunity
#' thinning, and returns times on the decay axis.
#'
#' @param schedule An `ema_schedule`.
#' @param n_reg Optional number of scheduled regular prompts (budget matching): the first `n_reg` prompts of
#'   the schedule, adding days at the end when `n_reg` exceeds the prompts of the defined days (not possible
#'   for `custom`).
#' @return Numeric vector of prompt times.
#' @export
schedule_times <- function(schedule, n_reg = NULL) {
  s <- schedule
  if (s$type == "paper") {
    Tn <- if (is.null(n_reg)) s$T else n_reg
    return(frozen_fn("make_times")(Tn, s$dt, s$scheme, pair_gap = s$pair_gap))
  }
  if (!is.null(n_reg) && s$type != "custom") s$days <- .days_for(s, n_reg)
  t <- .clock_times(s)
  if (!is.null(n_reg)) t <- t[seq_len(min(length(t), n_reg))]
  if (s$opportunity < 1) t <- t[stats::runif(length(t)) < s$opportunity]
  .decay_axis(s, t)
}

#' @export
print.ema_schedule <- function(x, ...) {
  if (x$type == "paper") {
    cat(sprintf("Schedule of the source study: %s, %d regular prompts, interval dt = %g%s\n", x$scheme, x$T, x$dt,
                if (!is.null(x$probe_lag)) sprintf(", probe at %g dt after each occurrence", x$probe_lag) else ""))
    return(invisible(x))
  }
  if (x$type == "custom") cat(sprintf("Custom schedule: %d prompts over %d day(s)\n", length(x$times), x$days))
  else cat(sprintf("Schedule '%s': %d days x %d prompts/day, window %g:00-%g:00, type %s\n", x$label, x$days,
                   x$prompts_per_day, x$window[1], x$window[2], x$type))
  if (!is.null(x$probe_lag)) cat(sprintf("  event-triggered prompt %g h after each reported occurrence\n", x$probe_lag))
  cat(sprintf("  opportunity (answered and in the situation): %g%s; overnight decay: %s\n", x$opportunity,
              if (!is.null(x$probe_lag)) sprintf(" (event-triggered prompts: %g)", .probe_opp(x)) else "",
              if (isTRUE(x$night_decay)) "yes" else "no"))
  invisible(x)
}

# probe_opportunity of a schedule (objects made before the option existed default to 1, the source study).
.probe_opp <- function(s) if (is.null(s$probe_opportunity)) 1 else s$probe_opportunity

# Number of days a day schedule needs to hold n_reg scheduled regular prompts (budget matching may lengthen
# a study; audit 2026-12-09, finding B2).
.days_for <- function(s, n_reg) max(s$days, ceiling(n_reg / s$prompts_per_day))
