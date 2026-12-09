# Elicitation: user-unit quantities -> M3 parameters (specification E1, section 3.1).
# Time unit of the whole package: hours.

.z90 <- stats::qnorm(0.95)   # 1.645: a 90% range spans 2 * 1.645 SD of a normal

.check_prob <- function(x, nm) {
  if (!is.numeric(x) || any(!is.finite(x)) || any(x <= 0 | x >= 1))
    stop(sprintf("`%s` must be probabilities strictly between 0 and 1", nm), call. = FALSE)
}
.check_kappa <- function(x) {
  if (!is.numeric(x) || any(!is.finite(x)) || any(x <= 0 | x > 1))
    stop("`kappa` must be proportions in (0, 1]", call. = FALSE)
}
.check_pos <- function(x, nm) {
  if (!is.numeric(x) || any(!is.finite(x)) || any(x <= 0))
    stop(sprintf("`%s` must be positive numbers", nm), call. = FALSE)
}
.check_range <- function(x, nm) {
  if (length(x) == 2 && x[1] > x[2]) stop(sprintf("`%s` range must be given as c(low, high)", nm), call. = FALSE)
  if (!length(x) %in% c(1, 2)) stop(sprintf("`%s` must be one value or a range c(low, high)", nm), call. = FALSE)
}

#' Translate what a researcher can say into M3 parameters
#'
#' All inputs are on the scale a researcher can reason about. Population-level quantities (`p0`, `p1`,
#' `half_life`, `kappa`) may be a single value or a range `c(low, high)`; a range is evaluated on a grid
#' (see [m3_grid()]). Between-person spreads are given as the interval that holds 90% of people.
#'
#' @param p0 Probability of choosing the target behaviour at a prompt when no recent consequence is present.
#'   Sets \eqn{\beta = \mathrm{logit}(p_0)}.
#' @param p1 Probability of choosing the target behaviour at a prompt arriving *almost immediately* after one
#'   consequence, before any forgetting. It is not the probability over a typical day.
#'   Sets \eqn{\alpha = \mathrm{logit}(p_1) - \mathrm{logit}(p_0)}.
#' @param half_life Hours after which the effect of one consequence has halved. Sets
#'   \eqn{\delta = \log 2 / h} (per hour).
#' @param kappa Proportion of occurrences of the target behaviour that are followed by the consequence, in (0, 1].
#' @param p1_spread,half_life_spread,p0_spread Optional `c(low, high)`: the range holding 90% of people, at the
#'   population values of the other quantities (for `p1_spread`, at the value of `p0` given; when `p0` is a
#'   range, the conversion is done once, at `p0` as given, not per grid point). Converted to the person-level SDs \eqn{\tau_\alpha},
#'   \eqn{\tau_{\log\delta}}, \eqn{\tau_\beta}. If `NULL`, the values of the source study are used
#'   (0.25, 0.5, 0.2).
#' @param rho Correlation between person-level \eqn{\alpha} and \eqn{\log\delta}.
#' @return An object of class `m3_params`.
#' @examples
#' m3_elicit(p0 = 0.3, p1 = 0.6, half_life = 2, kappa = 0.7)
#' m3_elicit(p0 = 0.3, p1 = c(0.5, 0.7), half_life = c(1, 4), kappa = 0.7,
#'           half_life_spread = c(0.5, 6))
#' @export
m3_elicit <- function(p0, p1, half_life, kappa, p1_spread = NULL, half_life_spread = NULL, p0_spread = NULL,
                      rho = 0) {
  .check_prob(p0, "p0"); .check_prob(p1, "p1"); .check_pos(half_life, "half_life"); .check_kappa(kappa)
  for (nm in c("p0", "p1", "half_life", "kappa")) .check_range(get(nm), nm)
  if (!is.numeric(rho) || length(rho) != 1 || abs(rho) >= 1) stop("`rho` must be one number in (-1, 1)", call. = FALSE)
  tau_alpha <- 0.25; tau_logdelta <- 0.5; tau_beta <- 0.2
  if (!is.null(p1_spread)) {
    .check_prob(p1_spread, "p1_spread"); .check_range(p1_spread, "p1_spread")
    if (length(p1_spread) != 2) stop("`p1_spread` must be c(low, high)", call. = FALSE)
    tau_alpha <- (stats::qlogis(p1_spread[2]) - stats::qlogis(p1_spread[1])) / (2 * .z90)
  }
  if (!is.null(half_life_spread)) {
    .check_pos(half_life_spread, "half_life_spread"); .check_range(half_life_spread, "half_life_spread")
    if (length(half_life_spread) != 2) stop("`half_life_spread` must be c(low, high)", call. = FALSE)
    tau_logdelta <- (log(half_life_spread[2]) - log(half_life_spread[1])) / (2 * .z90)
  }
  if (!is.null(p0_spread)) {
    .check_prob(p0_spread, "p0_spread"); .check_range(p0_spread, "p0_spread")
    if (length(p0_spread) != 2) stop("`p0_spread` must be c(low, high)", call. = FALSE)
    tau_beta <- (stats::qlogis(p0_spread[2]) - stats::qlogis(p0_spread[1])) / (2 * .z90)
  }
  if (any(c(tau_alpha, tau_logdelta, tau_beta) <= 0)) stop("spreads must have low < high", call. = FALSE)
  structure(list(p0 = p0, p1 = p1, half_life = half_life, kappa = kappa,
                 tau_alpha = tau_alpha, tau_logdelta = tau_logdelta, tau_beta = tau_beta, rho = rho),
            class = "m3_params")
}

#' Model-scale parameters for one point (no ranges)
#'
#' @param p0,p1,half_life,kappa Single values, as in [m3_elicit()].
#' @return A named list with `beta`, `alpha`, `delta` (per hour), `kappa`.
#' @examples
#' m3_point(0.38, 0.62, log(2) / 0.5, 0.7)
#' @export
m3_point <- function(p0, p1, half_life, kappa) {
  list(beta = stats::qlogis(p0), alpha = stats::qlogis(p1) - stats::qlogis(p0), delta = log(2) / half_life,
       kappa = kappa)
}

#' Inverse of the elicitation for one point
#'
#' @param beta,alpha,delta,kappa Model-scale values (`delta` per hour).
#' @return A named list with `p0`, `p1`, `half_life`, `kappa`.
#' @examples
#' m3_user_units(-0.5, 1, 0.5, 0.7)
#' @export
m3_user_units <- function(beta, alpha, delta, kappa) {
  list(p0 = stats::plogis(beta), p1 = stats::plogis(beta + alpha), half_life = log(2) / delta, kappa = kappa)
}

.grid_values <- function(x, n, log_scale = FALSE, logit_scale = FALSE) {
  if (length(x) == 1) return(x)
  if (log_scale) return(exp(seq(log(x[1]), log(x[2]), length.out = n)))
  if (logit_scale) return(stats::plogis(seq(stats::qlogis(x[1]), stats::qlogis(x[2]), length.out = n)))
  seq(x[1], x[2], length.out = n)
}

#' Grid of parameter points spanned by the ranges of an `m3_params` object
#'
#' Ranged quantities get `n` points: `p0`, `p1` and `kappa` equally spaced on the logit scale (`kappa` on the
#' linear scale when its range reaches 1), `half_life` on the log scale. Fixed quantities get one point.
#'
#' @param params An `m3_params` object.
#' @param n Points per ranged quantity (default 3).
#' @return A data frame with one row per point, in user units and model units.
#' @examples
#' m3_grid(m3_elicit(0.3, c(0.5, 0.7), c(1, 4), 0.7))
#' @export
m3_grid <- function(params, n = 3) {
  stopifnot(inherits(params, "m3_params"))
  g <- expand.grid(p0 = .grid_values(params$p0, n, logit_scale = TRUE),
                   p1 = .grid_values(params$p1, n, logit_scale = TRUE),
                   half_life = .grid_values(params$half_life, n, log_scale = TRUE),
                   kappa = .grid_values(params$kappa, n, logit_scale = all(params$kappa < 1)))
  g$beta <- stats::qlogis(g$p0)
  g$alpha <- stats::qlogis(g$p1) - stats::qlogis(g$p0)
  g$delta <- log(2) / g$half_life
  g$point <- seq_len(nrow(g))
  g[, c("point", "p0", "p1", "half_life", "kappa", "beta", "alpha", "delta")]
}

#' @export
print.m3_params <- function(x, ...) {
  rng <- function(v, d = 2) if (length(v) == 1) format(round(v, d)) else
    sprintf("%s to %s", format(round(v[1], d)), format(round(v[2], d)))
  cat("M3 parameters (elicited)\n")
  cat(sprintf("  baseline probability p0:            %s\n", rng(x$p0)))
  cat(sprintf("  probability just after consequence: %s\n", rng(x$p1)))
  cat(sprintf("  half-life of the effect (hours):    %s\n", rng(x$half_life)))
  cat(sprintf("  share of occurrences with consequence (kappa): %s\n", rng(x$kappa)))
  cat(sprintf("  person-level SDs: tau_alpha = %.3f, tau_logdelta = %.3f, tau_beta = %.3f; rho = %.2f\n",
              x$tau_alpha, x$tau_logdelta, x$tau_beta, x$rho))
  invisible(x)
}
