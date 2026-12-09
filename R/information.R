# Expected Fisher information of (beta, alpha, log delta) per person (R port of analitico/fim_m3.py of the
# source study; verified against it in tests V1b-V1c). Regime R1, no saturation.
#
# For a prompt at time t with earlier occurrences of mark 1 at lags D_k > 0:
#   L = beta + alpha * s0, s0 = sum exp(-delta D_k), s1 = sum D_k exp(-delta D_k)
#   g = dL/dtheta = (1, s0, -alpha * delta * s1); information of the prompt = p(1-p) g g^T.
# The sum over prompts of one simulated history, averaged over histories, is the expected information
# (information equality; checked by Monte Carlo in the source study, C16 T5).

#' Simulate one person's history under a schedule
#'
#' Thin wrapper around the frozen generator of the source study (`simulate_person`, tag study2-v1).
#'
#' @param schedule An `ema_schedule`.
#' @param beta,alpha,delta,kappa Model-scale values (`delta` per time unit of the schedule).
#' @param n_reg Optional number of scheduled regular prompts (budget matching).
#' @return The frozen generator's data frame: `time`, `y`, `mark`, `logit`, `h`, `is_extra`.
#' @export
simulate_history <- function(schedule, beta, alpha, delta, kappa, n_reg = NULL) {
  times <- schedule_times(schedule, n_reg)
  frozen_fn("simulate_person")(list(beta = beta, alpha = alpha, delta = delta, kappa = kappa, hbar = Inf), times,
                               extra_lag = schedule$probe_lag)
}

#' Per-prompt quantities of the information calculus for one history
#'
#' @param time,y,mark Columns of a simulated history.
#' @param beta,alpha,delta Values at which the information is evaluated.
#' @return A list with `L`, `p`, `g` (n x 3), `s0`, `s1`, `s2`.
#' @export
signal_terms <- function(time, y, mark, beta, alpha, delta) {
  ev <- time[y == 1 & mark == 1]
  n <- length(time)
  if (length(ev)) {
    D <- outer(time, ev, "-")
    vis <- D > 0
    Dv <- ifelse(vis, D, 0)
    e <- ifelse(vis, exp(-delta * Dv), 0)
    s0 <- rowSums(e); s1 <- rowSums(Dv * e); s2 <- rowSums(Dv * Dv * e)
  } else {
    s0 <- s1 <- s2 <- numeric(n)
  }
  L <- beta + alpha * s0
  p <- stats::plogis(L)
  g <- cbind(1, s0, -alpha * delta * s1)
  list(L = L, p = p, g = g, s0 = s0, s1 = s1, s2 = s2)
}

#' Conditional information and score of one history
#'
#' @inheritParams signal_terms
#' @return A list with `info` (3 x 3), `score` (length 3) and the per-prompt `terms`.
#' @export
person_info <- function(time, y, mark, beta, alpha, delta) {
  st <- signal_terms(time, y, mark, beta, alpha, delta)
  w <- st$p * (1 - st$p)
  info <- crossprod(st$g * w, st$g)
  score <- drop(crossprod(st$g, y - st$p))
  dimnames(info) <- list(c("beta", "alpha", "logdelta"), c("beta", "alpha", "logdelta"))
  list(info = info, score = score, terms = st)
}

# Expected information at one parameter point: average over n_hist simulated histories.
# Also returns the pieces needed by the reports: exposure W and lag dispersion CV (Prop. 2 of the source
# study), the ceiling diagnostic, probe placement and counts.
.expected_info <- function(schedule, pt, n_hist, n_reg = NULL, ceiling_window = NULL) {
  infos <- array(NA_real_, c(n_hist, 3, 3))
  nsig <- nocc <- ncons <- nprobe <- nprobe_out <- numeric(n_hist)
  U <- W <- vector("list", n_hist)
  pc <- vector("list", n_hist)
  if (is.null(ceiling_window)) ceiling_window <- 0.5 * log(2) / pt$delta
  for (h in seq_len(n_hist)) {
    r <- simulate_history(schedule, pt$beta, pt$alpha, pt$delta, pt$kappa, n_reg)
    st <- signal_terms(r$time, r$y, r$mark, pt$beta, pt$alpha, pt$delta)
    w <- st$p * (1 - st$p)
    infos[h, , ] <- crossprod(st$g * w, st$g)
    nsig[h] <- nrow(r); nocc[h] <- sum(r$y == 1); ncons[h] <- sum(r$y == 1 & r$mark == 1)
    nprobe[h] <- sum(r$is_extra)
    if (nprobe[h] > 0 && schedule$type %in% .types_day && schedule$type != "custom") {
      ck <- .clock_from_axis(schedule, r$time[r$is_extra]) %% 24
      nprobe_out[h] <- sum(ck < schedule$window[1] | ck > schedule$window[2])
    }
    m <- st$s0 > 0
    U[[h]] <- st$s1[m] / st$s0[m]; W[[h]] <- (w * st$s0^2)[m]
    # ceiling: prompts within `ceiling_window` after the latest occurrence with consequence
    ev <- r$time[r$y == 1 & r$mark == 1]
    if (length(ev)) {
      last <- vapply(r$time, function(t) { e <- ev[ev < t]; if (length(e)) t - max(e) else Inf }, numeric(1))
      pc[[h]] <- st$p[last <= ceiling_window]
    }
  }
  I <- apply(infos, c(2, 3), mean)
  dimnames(I) <- list(c("beta", "alpha", "logdelta"), c("beta", "alpha", "logdelta"))
  Uc <- unlist(U); Wc <- unlist(W)
  if (length(Wc) && sum(Wc) > 0) {
    mu <- stats::weighted.mean(Uc, Wc); cv <- sqrt(stats::weighted.mean((Uc - mu)^2, Wc)) / mu
  } else { mu <- NA_real_; cv <- NA_real_ }
  list(I = I, infos = infos, signals = mean(nsig), occurrences = mean(nocc), consequences = mean(ncons),
       consequences_p10 = unname(stats::quantile(ncons, 0.1)), probes = mean(nprobe),
       probe_outside_share = if (sum(nprobe)) sum(nprobe_out) / sum(nprobe) else NA_real_,
       W = sum(Wc) / n_hist, mean_lag = mu, cv = cv,
       ceiling_p = if (length(unlist(pc))) mean(unlist(pc)) else NA_real_)
}

# SEs and correlation from an information matrix; NA when singular.
.se_cor <- function(I) {
  C <- tryCatch(solve(I), error = function(e) NULL)
  if (is.null(C) || any(diag(C) <= 0)) return(c(se_beta = NA, se_alpha = NA, se_logdelta = NA, cor = NA))
  se <- unname(sqrt(diag(C)))
  c(se_beta = se[[1]], se_alpha = se[[2]], se_logdelta = se[[3]], cor = C[2, 3] / (se[2] * se[3]))
}

# Reciprocal condition number of the information after scaling to unit diagonal.
.rcond_scaled <- function(I) {
  d <- sqrt(diag(I)); if (any(!is.finite(d)) || any(d <= 0)) return(0)
  ev <- eigen(I / outer(d, d), symmetric = TRUE, only.values = TRUE)$values
  max(min(ev), 0) / max(ev)
}

# Number of scheduled regular prompts whose expected answered prompts (regular + probes) reach `target`.
# Same rule as calibrate_T of the source study: the smallest n_reg with mean signals >= target. Without probes
# the expectation is n_reg * opportunity exactly. With probes: one simulated pass at the full schedule gives the
# ratio signals / n_reg, the search starts from the implied value and steps by one prompt.
.calibrate_n_reg <- function(schedule, pt, target, n_hist = 200) {
  n_full <- n_regular(schedule)
  if (is.null(schedule$probe_lag)) return(min(n_full, ceiling(target / schedule$opportunity - 1e-9)))
  mean_sig <- function(n) mean(vapply(seq_len(n_hist), function(i)
    nrow(simulate_history(schedule, pt$beta, pt$alpha, pt$delta, pt$kappa, n)), numeric(1)))
  m_full <- mean_sig(n_full)
  if (m_full < target) return(n_full)
  n <- min(n_full, max(1L, as.integer(round(n_full * target / m_full))))
  if (mean_sig(n) >= target) {
    while (n > 1L && mean_sig(n - 1L) >= target) n <- n - 1L
  } else {
    repeat { n <- n + 1L; if (n >= n_full || mean_sig(n) >= target) break }
  }
  n
}
