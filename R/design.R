# Layers 1 and 2 (specification E1, sections 4.1-4.2).

# Box of the analytic validation of the source study (C13g grid) and evidence status of each schedule type.
.validated_box <- list(delta_dt = c(0.25, 1), kappa = c(0.4, 1), beta = c(-1.5, 0.5), alpha = c(0.5, 1.5))

.evidence <- function(s) {
  probe <- !is.null(s$probe_lag)
  ty <- if (s$type == "paper") s$scheme else s$type
  if (s$type == "paper") {
    return(switch(ty,
      fixed = "analytic + finite-sample (Studies 1-2)", random = "analytic + finite-sample (Study 2)",
      eventcont = "analytic + finite-sample (Study 2)", twolag = "analytic + finite-sample (Studies 1-2)",
      jitter = "analytic + finite-sample (Study 1)", paired = "not identified (Study 1, arm 1)"))
  }
  if (ty %in% c("stratified", "custom")) return("no evidence yet (computed with the same calculus)")
  if (ty == "fixed" && probe) return("analytic + finite-sample at one cell (as eventcont/twolag, no night)")
  if (ty == "random" && probe) return("analytic only (C13g G7, no night)")
  if (ty %in% c("fixed", "random")) return("analytic + finite-sample at one cell (Study 2, no night)")
  if (ty == "jitter") return("analytic only (day jitter differs from the paper's jitter)")
  "no evidence yet"
}

# Practical identification (record R1, 2026-12-09): thresholds fixed after the audit saw cor = 0.9998 for paired
# and 0.74-0.89 for the paper's schemes at the pilot cell (post hoc; stated in E1).
.practical_unseparable <- function(cor, cv)
  (is.finite(cor) & abs(cor) > 0.99) | (is.finite(cv) & cv < 0.05)

# Record R2 (2026-12-09). Level 1, "extrapolation": outside the C13g box, or a schedule type without finite-sample
# evidence. Level 2, "not covered": day structure, or thinning (opportunity / probe_opportunity < 1), which no
# check of the paper covered; reported once per report, not per row.
.finite_evidence <- function(s) {
  if (s$type == "paper") return(s$scheme %in% c("fixed", "random", "eventcont", "twolag", "jitter"))
  ty <- s$type; probe <- !is.null(s$probe_lag)
  (ty == "fixed") || (ty == "random" && !probe)
}
.not_covered <- function(s) {
  reasons <- character()
  if (s$type != "paper") reasons <- c(reasons, "day structure (night gap)")
  if (s$opportunity < 1) reasons <- c(reasons, "opportunity < 1")
  if (!is.null(s$probe_lag) && s$probe_opportunity < 1) reasons <- c(reasons, "probe_opportunity < 1")
  reasons
}

.region_flags <- function(grid, schedule) {
  # Delta t is the mean interval between answered regular prompts within the day: the scheduled gap divided by
  # the opportunity (thinning lengthens the interval between choice opportunities).
  ddt <- grid$delta * mean_gap(schedule) / schedule$opportunity
  b <- .validated_box
  inside <- ddt >= b$delta_dt[1] - 1e-9 & ddt <= b$delta_dt[2] + 1e-9 &
    grid$kappa >= b$kappa[1] - 1e-9 & grid$kappa <= b$kappa[2] + 1e-9 &
    grid$beta >= b$beta[1] - 1e-9 & grid$beta <= b$beta[2] + 1e-9 &
    grid$alpha >= b$alpha[1] - 1e-9 & grid$alpha <= b$alpha[2] + 1e-9
  data.frame(delta_dt = ddt, load = grid$alpha * grid$kappa / ddt, inside_validated_box = inside)
}

.as_schedule_list <- function(schedules) {
  if (inherits(schedules, "ema_schedule")) schedules <- list(schedules)
  if (!is.list(schedules) || !all(vapply(schedules, inherits, logical(1), "ema_schedule")))
    stop("`schedules` must be an ema_schedule or a list of them", call. = FALSE)
  nm <- names(schedules); if (is.null(nm)) nm <- rep("", length(schedules))
  nm[nm == ""] <- vapply(schedules[nm == ""], function(s) s$label, character(1))
  if (anyDuplicated(nm)) nm <- make.unique(nm)
  names(schedules) <- nm
  schedules
}


#' Layer 1: identification, counts, ceiling and region checks
#'
#' Fast checks of a design, at every point of the parameter grid.
#'
#' @param schedules An `ema_schedule` or a named list of them.
#' @param params An `m3_params` object from [m3_elicit()].
#' @param n_hist Simulated histories per schedule and grid point.
#' @param grid_n Points per ranged quantity (see [m3_grid()]).
#' @param seed Master seed; recorded in the result.
#' @return An object of class `ema_check`, with a data frame `table` (one row per schedule and grid point).
#' @details Columns of `table`:
#'   * `prompts`, `occurrences`, `consequences`, `consequences_p10`: expected answered prompts,
#'     occurrences of the target behaviour and consequences per person (mean; for consequences also the 10th
#'     percentile across simulated histories, all at the population values, so it reflects the randomness of
#'     a history but not between-person differences);
#'   * `rcond`: reciprocal condition number of the scaled expected information of (beta, alpha, log delta);
#'     `identified` is `rcond >= 1e-8` (threshold fixed in the specification);
#'   * `single_lag`: TRUE when the lag dispersion of the (alpha, log delta) block is zero (Prop. 1 of the
#'     source study: alpha and delta cannot be separated);
#'   * `ceiling_p`: mean choice probability at prompts within half a half-life after a consequence;
#'     `near_ceiling` is `ceiling_p > 0.9` (a reporting convention, fixed in the specification);
#'   * `load`: post hoc load index alpha * kappa / (delta * mean gap); never used to choose a schedule;
#'   * `inside_validated_box`: whether the point lies inside the parameter box of the analytic validation;
#'   * `probe_outside_share`: share of event-triggered prompts falling outside the waking window;
#'   * `extrapolation`: TRUE outside the validated box or for a schedule type without evidence.
#' @examples
#' \donttest{
#' p <- m3_elicit(p0 = 0.38, p1 = 0.62, half_life = 1.4, kappa = 0.7)
#' check_design(ema_schedule(14, 5, type = "stratified"), p, n_hist = 100)
#' }
#' @export
check_design <- function(schedules, params, n_hist = 200L, grid_n = 3L, seed = 1L) {
  schedules <- .as_schedule_list(schedules)
  stopifnot(inherits(params, "m3_params"))
  grid <- m3_grid(params, grid_n)
  rows <- list()
  .with_seed(seed, for (nm in names(schedules)) {
    s <- schedules[[nm]]
    reg <- .region_flags(grid, s)
    for (i in seq_len(nrow(grid))) {
      pt <- grid[i, ]
      ei <- .expected_info(s, pt, n_hist)
      sc <- .se_cor(ei$I)
      rows[[length(rows) + 1]] <- data.frame(
        schedule = nm, point = pt$point, prompts = ei$signals, probes = ei$probes,
        occurrences = ei$occurrences, consequences = ei$consequences, consequences_p10 = ei$consequences_p10,
        rcond = .rcond_scaled(ei$I), identified = .rcond_scaled(ei$I) >= 1e-8,
        single_lag = is.finite(ei$cv) && ei$cv < 1e-8,
        cor_alpha_logdelta = sc[["cor"]], lag_cv = ei$cv,
        practically_unseparable = .practical_unseparable(sc[["cor"]], ei$cv),
        ceiling_p = ei$ceiling_p, near_ceiling = is.finite(ei$ceiling_p) && ei$ceiling_p > 0.9,
        load = reg$load[i], delta_dt = reg$delta_dt[i], inside_validated_box = reg$inside_validated_box[i],
        probe_outside_share = ei$probe_outside_share, evidence = .evidence(s),
        extrapolation = !reg$inside_validated_box[i] || !.finite_evidence(s),
        not_covered = length(.not_covered(s)) > 0, stringsAsFactors = FALSE)
    }
  })
  structure(list(table = do.call(rbind, rows), grid = grid, params = params, schedules = schedules,
                 n_hist = n_hist, seed = seed, call = match.call()), class = "ema_check")
}

#' Layer 2: compare schedules by expected precision of person-level parameters
#'
#' For each schedule and each point of the parameter grid, computes the expected per-person Fisher
#' information of (beta, alpha, log delta) by simulation, and from it the asymptotic standard errors, the
#' alpha-delta ridge correlation, and the two levers of precision (exposure W and lag dispersion CV).
#' Schedules are compared at equal expected answered prompts per person (default) or at equal scheduled
#' regular prompts.
#'
#' @inheritParams check_design
#' @param reference Name of the reference schedule for relative SEs (default: the first schedule of type
#'   `fixed` without probes, otherwise the first).
#' @param match `"answered"` (equal expected answered prompts, the rule of the source study: schedules with
#'   event-triggered prompts get fewer regular prompts) or `"regular"` (the probe is extra burden).
#' @param n_boot Bootstrap resamples of histories for the intervals of the relative SE.
#' @return An object of class `ema_comparison` with data frames `table` (one row per schedule and point:
#'   regular prompts and days actually run after budget matching, whether the budget was `matched`, SEs of
#'   alpha (also relative to the between-person SD `tau_alpha`: values near or above 1 mean that persons
#'   cannot be told apart on alpha), log delta and the half-life in hours by the delta method (NA when
#'   SE(log delta) > 0.5; use `halflife_factor`), the alpha-log delta correlation, W, CV, relative SE of alpha
#'   with a bootstrap interval, each schedule's own load index and region check, and the `extrapolation`
#'   flag), `robust` (worst-case loss per schedule over the grid, with the number of points where it is not
#'   identified or not matched), `no_schedule_identified` (grid points where no schedule is identified; left
#'   out of the robust choice, with a warning), and the robust choice (NA if no point can rank schedules).
#' @details The robust choice is the schedule whose largest ratio SE(alpha) / (smallest SE(alpha) at that
#'   point), over all grid points, is smallest (minimax relative loss). A schedule that is not identified at a
#'   point has an infinite loss there. With `match = "answered"` a schedule is shortened or lengthened (days,
#'   or `T`) to the reference's expected answered prompts; a custom schedule cannot be lengthened, and a
#'   warning names any schedule left unmatched. It is reported with the full table
#'   because the ordering of schedules can change across the grid.
#'
#'   All quantities are asymptotic and per person ("analytic" in the reports): they do not include the
#'   finite-sample behaviour of a Bayesian fit. Use [simulate_recovery()] for that.
#' @examples
#' \donttest{
#' p <- m3_elicit(p0 = 0.38, p1 = 0.62, half_life = 1.4, kappa = 0.7)
#' s <- list(fixed = ema_schedule(14, 5, type = "fixed"),
#'           stratified = ema_schedule(14, 5, type = "stratified"))
#' compare_schedules(s, p, n_hist = 100, n_boot = 50)
#' }
#' @export
compare_schedules <- function(schedules, params, reference = NULL, match = c("answered", "regular"),
                              n_hist = 400L, n_boot = 200L, grid_n = 3L, seed = 1L) {
  match <- match.arg(match)
  schedules <- .as_schedule_list(schedules)
  stopifnot(inherits(params, "m3_params"))
  if (is.null(reference)) reference <- .default_reference(schedules)
  if (!reference %in% names(schedules)) stop("`reference` must be one of the schedule names", call. = FALSE)
  grid <- m3_grid(params, grid_n)
  rows <- list(); boots <- list()
  .with_seed(seed, for (i in seq_len(nrow(grid))) {
    pt <- grid[i, ]
    # budget: expected answered prompts of the reference schedule without probes
    sref <- schedules[[reference]]
    budget <- if (is.null(sref$probe_lag)) n_regular(sref) * sref$opportunity else
      mean(vapply(seq_len(200), function(h) nrow(simulate_history(sref, pt$beta, pt$alpha, pt$delta, pt$kappa)),
                  numeric(1)))
    for (nm in names(schedules)) {
      s <- schedules[[nm]]
      # the reference keeps the design as written (independent check 2026-12-09, B2-E5)
      n_reg <- if (match == "answered" && nm != reference && (!is.null(s$probe_lag) || s$opportunity < 1 ||
                                           n_regular(s) * s$opportunity != budget))
        .calibrate_n_reg(s, pt, budget) else NULL
      matched <- match == "regular" || is.null(n_reg) || isTRUE(attr(n_reg, "matched"))
      ei <- .expected_info(s, pt, n_hist, n_reg)
      sc <- .se_cor(ei$I)
      # bootstrap of SE(alpha) over histories
      bs <- vapply(seq_len(n_boot), function(b) {
        k <- sample.int(n_hist, n_hist, replace = TRUE)
        .se_cor(apply(ei$infos[k, , , drop = FALSE], c(2, 3), mean))[["se_alpha"]]
      }, numeric(1))
      boots[[paste(i, nm)]] <- bs
      rows[[length(rows) + 1]] <- data.frame(
        schedule = nm, point = pt$point, n_regular = if (is.null(n_reg)) n_regular(s) else as.integer(n_reg),
        days_run = .days_run(s, if (is.null(n_reg)) n_regular(s) else n_reg), matched = matched,
        prompts = ei$signals, probes = ei$probes, consequences = ei$consequences,
        se_alpha = sc[["se_alpha"]], se_alpha_over_tau = sc[["se_alpha"]] / params$tau_alpha,
        se_logdelta = sc[["se_logdelta"]],
        halflife_factor = exp(sc[["se_logdelta"]]), cor_alpha_logdelta = sc[["cor"]],
        # delta method; NA when SE(log delta) > 0.5, where it misleads (audit, I8): use halflife_factor
        se_halflife = if (is.finite(sc[["se_logdelta"]]) && sc[["se_logdelta"]] <= 0.5)
          log(2) / pt$delta * sc[["se_logdelta"]] else NA_real_,
        practically_unseparable = .practical_unseparable(sc[["cor"]], ei$cv),
        W = ei$W, CV = ei$cv, se_alpha_mcse = stats::sd(bs), evidence = .evidence(s),
        stringsAsFactors = FALSE)
    }
  })
  tab <- do.call(rbind, rows)
  # region and load per schedule, with each schedule's own interval (audit 2026-12-09, I4)
  region <- do.call(rbind, lapply(names(schedules), function(nm)
    cbind(schedule = nm, point = grid$point, .region_flags(grid, schedules[[nm]]), stringsAsFactors = FALSE)))
  k <- match(paste(tab$schedule, tab$point), paste(region$schedule, region$point))
  tab$delta_dt <- region$delta_dt[k]
  tab$load <- region$load[k]
  tab$inside_validated_box <- region$inside_validated_box[k]
  tab$extrapolation <- !tab$inside_validated_box | !vapply(tab$schedule, function(nm) .finite_evidence(schedules[[nm]]), logical(1))
  tab$not_covered <- vapply(tab$schedule, function(nm) length(.not_covered(schedules[[nm]])) > 0, logical(1))
  # relative SE against the reference, with percentile bootstrap intervals (independent histories)
  tab$rel_se_alpha <- tab$rel_lo <- tab$rel_hi <- NA_real_
  for (i in seq_len(nrow(grid))) {
    ref <- boots[[paste(i, reference)]]
    se_ref <- tab$se_alpha[tab$point == grid$point[i] & tab$schedule == reference]
    for (nm in names(schedules)) {
      j <- which(tab$point == grid$point[i] & tab$schedule == nm)
      r <- boots[[paste(i, nm)]] / ref
      tab$rel_se_alpha[j] <- tab$se_alpha[j] / se_ref
      tab$rel_lo[j] <- unname(stats::quantile(r, 0.025, na.rm = TRUE))
      tab$rel_hi[j] <- unname(stats::quantile(r, 0.975, na.rm = TRUE))
    }
  }
  # ordering per point and minimax relative loss
  tab$rank_alpha <- stats::ave(ifelse(is.finite(tab$se_alpha), tab$se_alpha, Inf), tab$point,
                               FUN = function(x) rank(x, ties.method = "min"))
  # a schedule that is not identified at a point (SE NA) loses infinitely there; NA rows are never dropped
  # from the worst case (audit 2026-12-09, B3)
  se_inf <- ifelse(is.finite(tab$se_alpha), tab$se_alpha, Inf)
  # a point where no schedule is identified cannot rank schedules: its loss is NA and it is left out of the
  # worst case, reported in `no_schedule_identified` and warned about (independent check 2026-12-09, B3-E1:
  # Inf / Inf gave NaN for every schedule and the robust choice fell to the first one listed)
  tab$loss_vs_best <- stats::ave(se_inf, tab$point, FUN = function(x)
    if (all(!is.finite(x))) rep(NA_real_, length(x)) else x / min(x))
  none_pts <- sort(unique(tab$point[is.na(tab$loss_vs_best)]))
  wc <- tapply(tab$loss_vs_best, tab$schedule, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE))
  robust <- data.frame(schedule = names(wc), worst_case_loss = unname(wc),
                       not_identified_points = unname(tapply(!is.finite(tab$se_alpha), tab$schedule, sum)[names(wc)]),
                       unmatched_points = unname(tapply(!tab$matched, tab$schedule, sum)[names(wc)]),
                       stringsAsFactors = FALSE)
  robust <- robust[order(robust$worst_case_loss, na.last = TRUE), ]
  rownames(robust) <- NULL
  if (any(!tab$matched)) warning(sprintf(paste(
    "Budget not matched for %s: the schedule cannot reach the reference's expected answered prompts.",
    "Its SEs are at a different budget; see $table$matched."),
    paste(unique(tab$schedule[!tab$matched]), collapse = ", ")), call. = FALSE)
  if (length(none_pts)) warning(sprintf(paste(
    "No schedule is identified at grid point(s) %s; those points are left out of the robust choice.",
    "Narrow the range or change the schedules there."), paste(none_pts, collapse = ", ")), call. = FALSE)
  orderings <- tapply(seq_len(nrow(tab)), tab$point, function(k)
    paste(tab$schedule[k][order(se_inf[k])], collapse = " < "))
  structure(list(table = tab, robust = robust,
                 robust_choice = if (all(is.na(robust$worst_case_loss))) NA_character_ else robust$schedule[1],
                 no_schedule_identified = none_pts,
                 orderings = data.frame(point = as.integer(names(orderings)), ordering = unname(orderings)),
                 grid = grid, region = region, params = params,
                 schedules = schedules, reference = reference, match = match, n_hist = n_hist, n_boot = n_boot,
                 seed = seed, call = match.call()), class = "ema_comparison")
}

# Run `expr` with a seed and restore the caller's random stream afterwards (audit 2026-12-09, M2).
.with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  expr
}

# Default reference: the first schedule of type fixed without probes, else the first (audit, M8).
.default_reference <- function(schedules) {
  isfix <- vapply(schedules, function(s) (identical(s$type, "fixed") || identical(s$scheme, "fixed")) &&
                    is.null(s$probe_lag), logical(1))
  if (any(isfix)) names(schedules)[which(isfix)[1]] else names(schedules)[1]
}

# Days actually run by a day schedule with n_reg regular prompts (NA for paper and custom schedules).
.days_run <- function(s, n_reg) if (s$type %in% c("paper", "custom")) NA_real_ else n_reg / s$prompts_per_day
