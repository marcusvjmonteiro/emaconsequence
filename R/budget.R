# Layer 2b: predicted reliability of person-level estimates against budget (specification E1, section 4.3).
# Laplace approximation (b) of C15 of the source study: persons drawn from the population, each contributes
# the conditional information of their own history at their own values; the posterior covariance is
# approximated by (I_h + P)^-1 with P the precision of the population distribution, treated as known.

.pop_cov <- function(params) {
  S <- diag(c(params$tau_beta, params$tau_alpha, params$tau_logdelta)^2)
  S[2, 3] <- S[3, 2] <- params$rho * params$tau_alpha * params$tau_logdelta
  S
}

.spearman_from_R <- function(R) 6 / pi * asin(sqrt(pmax(R, 0)) / 2)

# Predicted reliability for one schedule at one parameter point (Laplace approximation (b)).
.laplace_point <- function(schedule, pt, params, n_persons) {
  S <- .pop_cov(params); P <- solve(S); Lc <- t(chol(S))
  pv <- matrix(NA_real_, n_persons, 2); ns <- numeric(n_persons)
  for (k in seq_len(n_persons)) {
    z <- drop(Lc %*% stats::rnorm(3))
    b <- pt$beta + z[1]; a <- pt$alpha + z[2]; d <- exp(log(pt$delta) + z[3])
    r <- simulate_history(schedule, b, a, d, pt$kappa)
    I <- person_info(r$time, r$y, r$mark, b, a, d)$info
    C <- solve(I + P)
    pv[k, ] <- c(C[2, 2], C[3, 3]); ns[k] <- nrow(r)
  }
  Ra <- 1 - mean(pv[, 1]) / params$tau_alpha^2
  Rd <- 1 - mean(pv[, 2]) / params$tau_logdelta^2
  c(prompts = mean(ns), R_alpha = Ra, spearman_alpha = .spearman_from_R(Ra),
    R_logdelta = Rd, spearman_logdelta = .spearman_from_R(Rd))
}

# Interpolate on log prompts the budget at which `y` first reaches `target` (as C15 of the source study).
.cross <- function(x, y, target) {
  lx <- log(x)
  for (i in seq_len(length(y) - 1)) {
    if (is.finite(y[i]) && is.finite(y[i + 1]) && y[i] < target && target <= y[i + 1])
      return(exp(lx[i] + (target - y[i]) / (y[i + 1] - y[i]) * (lx[i + 1] - lx[i])))
  }
  if (length(y) && is.finite(y[1]) && y[1] >= target) return(x[1])
  NA_real_
}

#' Layer 2b: how many days (or prompts) for a target reliability
#'
#' Predicts the reliability of person-level alpha and log delta, and the Spearman correlation between true
#' and estimated values it implies, as the study gets longer.
#'
#' @param schedule An `ema_schedule`.
#' @param params An `m3_params` object.
#' @param budgets Study lengths to evaluate: days for day schedules, regular prompts `T` for
#'   [ema_schedule_paper()] schedules.
#' @param target Target Spearman correlation for alpha (default 0.70, the threshold registered in the
#'   source study).
#' @param n_persons Simulated persons per budget and grid point.
#' @inheritParams check_design
#' @return An object of class `ema_budget` with `curve` (one row per point and budget) and `needed`
#'   (interpolated budget per point; `NA` when the target is not reached within the largest budget;
#'   `at_or_below = TRUE` when it is already reached at the smallest budget, so the budget needed is at most
#'   that one).
#' @details This is an approximation: it treats the population distribution as known, ignores
#'   non-convergence and the non-normality of the posterior. At the two cells of the source study where it
#'   was checked against full Bayesian fits (100 people, about 100 and about 300 prompts each; seven
#'   comparisons), it was higher than the observed Spearman by 0.02 to 0.16 (mean 0.07) when fits that
#'   did not converge count as zero, and by 0.02 to 0.06 (mean 0.03) among converged fits. The gap was
#'   smallest (0.02) where every fit converged. Both cells share one parameter point, with no night gap and
#'   every prompt answered; the offset is not known for other parameter values, day schedules, missed
#'   prompts or other numbers of people. The curve is an upper guide, not a forecast; this note is printed
#'   with every result. The reference numbers
#'   are in `system.file("validation", "study2_reference.csv", package = "emaconsequence")`.
#' @examples
#' \donttest{
#' p <- m3_elicit(p0 = 0.38, p1 = 0.62, half_life = 1.4, kappa = 0.7)
#' prompts_needed(ema_schedule(14, 5, type = "random"), p, budgets = c(7, 14, 28), n_persons = 100)
#' }
#' @export
prompts_needed <- function(schedule, params, budgets = c(7, 14, 21, 28, 42, 56, 84), target = 0.70,
                           n_persons = 400L, grid_n = 3L, seed = 1L) {
  stopifnot(inherits(schedule, "ema_schedule"), inherits(params, "m3_params"))
  if (schedule$type == "custom") stop("prompts_needed() needs a schedule with a length (days or T)", call. = FALSE)
  budgets <- sort(unique(budgets))
  grid <- m3_grid(params, grid_n)
  rows <- list()
  .with_seed(seed, for (i in seq_len(nrow(grid))) for (B in budgets) {
    s <- schedule
    if (s$type == "paper") s$T <- B else s$days <- B
    r <- .laplace_point(s, grid[i, ], params, n_persons)
    rows[[length(rows) + 1]] <- data.frame(point = grid$point[i], budget = B, t(r))
  })
  curve <- do.call(rbind, rows)
  needed <- do.call(rbind, lapply(split(curve, curve$point), function(cc) {
    cc <- cc[order(cc$prompts), ]
    pr <- .cross(cc$prompts, cc$spearman_alpha, target)
    bd <- if (is.na(pr)) NA_real_ else exp(stats::approx(log(cc$prompts), log(cc$budget), log(pr), rule = 2)$y)
    # reached already at the smallest budget: the needed budget is at most that one (audit, M3)
    data.frame(point = cc$point[1], prompts_for_target = pr, budget_for_target = bd,
               at_or_below = is.finite(cc$spearman_alpha[1]) && cc$spearman_alpha[1] >= target)
  }))
  structure(list(curve = curve, needed = needed, target = target, grid = grid, params = params,
                 schedule = schedule, n_persons = n_persons, seed = seed,
                 unit = if (schedule$type == "paper") "regular prompts (T)" else "days",
                 calibration_note = .calibration_note(), call = match.call()),
            class = "ema_budget")
}

.calibration_note <- function() paste(
  "Checked against full Bayesian fits at two cells only (100 people, about 100 and about 300 prompts each;",
  "seven comparisons), this approximation was higher than the observed Spearman of alpha by 0.02 to 0.16",
  "(mean 0.07) when fits that did not converge count as zero, and by 0.02 to 0.06 among converged fits (six",
  "comparisons). Most of the gap is fits that fail to converge, which it ignores; it was smallest where",
  "every fit converged. Both cells share one parameter point (beta -0.5, alpha 1, delta * gap 0.5, kappa 0.7)",
  "with no night gap and every prompt answered; the offset is not known for other parameter values,",
  "schedules with a day structure, missed prompts, or other numbers of people, so the curve is an upper",
  "guide, not a forecast.")
