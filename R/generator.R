# Planner-side copy of the event loop of the frozen generator (`simulate_person`, tag study2-v1), extended with
# one option: event-triggered prompts (probes) can be thinned like regular prompts (`probe_opportunity`).
# The frozen file is not edited. With probe_opportunity = 1 this function draws the same random numbers in the
# same order as the frozen one and returns an identical data frame (test-generator-identity.R). With
# probe_opportunity < 1, one extra uniform is drawn each time a probe would be scheduled (after the mark draw);
# a thinned probe does not happen, so it carries no choice (the R1 semantics of thinned regular prompts).
# Audit 2026-12-09, finding B1.
.simulate_person_po <- function(p, times, extra_lag = NULL, probe_opportunity = 1) {
  if (is.null(p$kappa)) p$kappa <- 0.7
  if (is.null(p$hbar)) p$hbar <- Inf
  h <- 0; pending <- 0; t_last <- NA_real_
  advance <- function(t) {
    if (is.na(t_last)) { t_last <<- t }
    else if (t > t_last) {
      h <<- max(-p$hbar, min(p$hbar, h + pending)) * exp(-p$delta * (t - t_last))
      pending <<- 0; t_last <<- t
    }
  }
  jump <- function(k) if (k == 1) p$alpha else 0
  reg <- sort(as.numeric(times)); ir <- 1L; ext <- numeric(0)
  cap <- 2L * length(reg) + 5L
  o_t <- numeric(cap); o_y <- integer(cap); o_k <- integer(cap); o_L <- numeric(cap); o_h <- numeric(cap)
  o_x <- logical(cap); n <- 0L
  repeat {
    has_r <- ir <= length(reg); has_e <- length(ext) > 0
    if (!has_r && !has_e) break
    if (has_r && (!has_e || reg[ir] <= min(ext))) { t <- reg[ir]; ir <- ir + 1L; is_extra <- FALSE }
    else { k <- which.min(ext); t <- ext[k]; ext <- ext[-k]; is_extra <- TRUE }
    advance(t)
    L <- p$beta + h
    y <- as.integer(stats::runif(1) < stats::plogis(L)); mk <- -1L
    n <- n + 1L; o_t[n] <- t; o_h[n] <- h; o_L[n] <- L; o_x[n] <- is_extra
    if (y == 1L) {
      mk <- as.integer(stats::runif(1) < p$kappa)
      pending <- pending + jump(mk)
      if (!is.null(extra_lag) && !is_extra &&
          (probe_opportunity >= 1 || stats::runif(1) < probe_opportunity)) ext <- c(ext, t + extra_lag)
    }
    o_y[n] <- y; o_k[n] <- mk
  }
  idx <- seq_len(n)
  data.frame(time = o_t[idx], y = o_y[idx], mark = o_k[idx], logit = o_L[idx], h = o_h[idx], is_extra = o_x[idx])
}
