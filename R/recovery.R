# Layer 3: simulated recovery with the frozen Bayesian model (specification E1, section 4.4).
# Uses, unchanged, the frozen generator, the Stan program m3_hier_r1.stan, the data builder and priors
# (stan_data.R), the fitting and convergence helpers (fit_models.R) and the per-fit measures (fit_one in
# pilot.R) of the source study, so that its output is directly comparable with Studies 1 and 2.

.frozen_fit_env <- function() {
  for (p in c("cmdstanr", "posterior"))
    if (!requireNamespace(p, quietly = TRUE))
      stop("simulate_recovery() needs the packages cmdstanr and posterior, and an installed CmdStan", call. = FALSE)
  env <- new.env(parent = globalenv())
  for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot.R"))
    sys.source(system.file("frozen", f, package = "emaconsequence", mustWork = TRUE), envir = env,
               keep.source = FALSE)
  env
}

#' Simulate one panel of persons under a schedule
#'
#' Reproduces the random stream of the source study's `simulate_panel` (same seed formula, same order of
#' draws), but takes any schedule. With an [ema_schedule_paper()] schedule and the source study's values it
#' returns exactly the panel of the source study (test V3).
#'
#' @param schedule An `ema_schedule`.
#' @param N Persons.
#' @param mu_beta,mu_alpha,mu_delta Population means (`mu_delta` per time unit of the schedule).
#' @param tau_beta,tau_alpha,tau_logdelta,rho Person-level SDs and correlation of alpha and log delta.
#' @param kappa Share of occurrences with consequence.
#' @param master_seed,cell_id,rep Seed components (formula of the source study).
#' @param n_reg Optional number of scheduled regular prompts (budget matching, as in [compare_schedules()]).
#' @return A data frame with one row per answered prompt, as the source study's `simulate_panel`.
#' @export
simulate_panel_schedule <- function(schedule, N, mu_beta, mu_alpha, mu_delta, tau_beta, tau_alpha, tau_logdelta,
                                    rho = 0, kappa, master_seed = 1L, cell_id = 1L, rep = 1L, n_reg = NULL) {
  set.seed((master_seed * 1000003 + cell_id * 10007 + rep) %% 2147483647)
  pop <- frozen_fn("draw_population")(N, mu_alpha, tau_alpha, log(mu_delta), tau_logdelta, rho, mu_beta, tau_beta)
  po <- .probe_opp(schedule)
  parts <- vector("list", N)
  for (i in seq_len(N)) {
    p <- list(beta = pop$beta[i], alpha = pop$alpha[i], delta = exp(pop$log_delta[i]), kappa = kappa, hbar = Inf)
    r <- .simulate_person_po(p, schedule_times(schedule, n_reg), extra_lag = schedule$probe_lag,
                             probe_opportunity = po)
    r$cell_id <- cell_id; r$rep <- rep; r$person <- i - 1L
    r$alpha_true <- p$alpha; r$delta_true <- p$delta; r$beta_true <- p$beta
    parts[[i]] <- r
  }
  do.call(rbind, parts)
}

#' Layer 3: simulated recovery of person-level parameters by the full Bayesian model
#'
#' Generates `R` replications of the design for each schedule, fits the hierarchical M3 of the source study
#' with CmdStan, and summarises the same measures as Study 2 of the source study, with Monte Carlo SEs.
#' This is slow (minutes to hours per replication, depending on N and prompts).
#'
#' @param schedules An `ema_schedule` or a named list of them.
#' @param params An `m3_params` object with single values (no ranges).
#' @param N Persons per replication.
#' @param R Replications per schedule.
#' @param chains,iter_warmup,iter_sampling,adapt_delta Sampler settings (defaults: those of Study 2).
#' @param master_seed Master seed.
#' @param match,reference Budget matching, as in [compare_schedules()] (default: equal expected answered
#'   prompts, the rule of Study 2 of the source study).
#' @param stan_cache Directory where the Stan program is compiled.
#' @param verbose Print progress.
#' @return An object of class `ema_recovery` with `fits` (one row per schedule, replication and measure) and
#'   `summary` (per schedule and measure: mean, MCSE, number of replications).
#' @details Measures (as registered for Study 2 of the source study):
#'   convergence = location rule (R-hat <= 1.01, bulk and tail ESS >= 400 for the population means,
#'   divergences <= 0.5%); `alpha_spearman` and `logdelta_spearman` are unconditional (a fit that did not
#'   converge counts as 0); `*_ind_coverage` is the share of persons whose 95% interval contains the true
#'   value (unconditional, non-converged = 0); `ridge_mean_person_cor` is the mean person-level posterior
#'   correlation of alpha and log delta over converged fits. The prior of the population mean of
#'   log delta is centred on the elicited value, with the SDs of the source study.
#' @examples
#' \dontrun{
#' p <- m3_elicit(p0 = 0.38, p1 = 0.62, half_life = 1.4, kappa = 0.7)
#' simulate_recovery(ema_schedule(14, 5, type = "random"), p, N = 30, R = 2,
#'                   chains = 2, iter_warmup = 300, iter_sampling = 300)
#' }
#' @export
simulate_recovery <- function(schedules, params, N = 100L, R = 20L, chains = 4L, iter_warmup = 1000L,
                              iter_sampling = 2000L, adapt_delta = 0.95, master_seed = 20261209L,
                              match = c("answered", "regular"), reference = NULL,
                              stan_cache = file.path(tempdir(), "emaconsequence_stan"), verbose = TRUE) {
  match <- match.arg(match)
  schedules <- .as_schedule_list(schedules)
  if (chains * iter_sampling < 1000)
    warning(sprintf(paste("%d post-warmup draws in total: the convergence rule (bulk and tail ESS >= 400) will",
                          "rarely be met, and non-converged fits count as 0."), chains * iter_sampling), call. = FALSE)
  stopifnot(inherits(params, "m3_params"))
  if (any(lengths(params[c("p0", "p1", "half_life", "kappa")]) > 1))
    stop("simulate_recovery() needs single values; run it at chosen points of the range", call. = FALSE)
  env <- .frozen_fit_env()
  dir.create(stan_cache, recursive = TRUE, showWarnings = FALSE)
  stan_file <- file.path(stan_cache, "m3_hier_r1.stan")
  file.copy(system.file("frozen", "m3_hier_r1.stan", package = "emaconsequence", mustWork = TRUE), stan_file,
            overwrite = TRUE)
  mods <- list(m3 = cmdstanr::cmdstan_model(stan_file, quiet = TRUE), m3_is_rs = FALSE)
  pt <- m3_point(params$p0, params$p1, params$half_life, params$kappa)
  # budget matching as in layer 2 and Study 2 (calibrated T; audit 2026-12-09, I2)
  if (is.null(reference)) reference <- .default_reference(schedules)
  if (!reference %in% names(schedules)) stop("`reference` must be one of the schedule names", call. = FALSE)
  n_regs <- .with_seed(master_seed, {
    sref <- schedules[[reference]]
    budget <- if (is.null(sref$probe_lag)) n_regular(sref) * sref$opportunity else
      mean(vapply(seq_len(200), function(h) nrow(simulate_history(sref, pt$beta, pt$alpha, pt$delta, pt$kappa)),
                  numeric(1)))
    lapply(stats::setNames(names(schedules), names(schedules)), function(nm) { s <- schedules[[nm]]
      if (match == "answered" && nm != reference && (!is.null(s$probe_lag) || s$opportunity < 1 ||
                                                              n_regular(s) * s$opportunity != budget))
      .calibrate_n_reg(s, pt, budget, n_hist = 400) else NULL })
  })
  unmatched <- names(Filter(function(n) !is.null(n) && !isTRUE(attr(n, "matched")), n_regs))
  if (length(unmatched)) warning(sprintf("Budget not matched for %s.", paste(unmatched, collapse = ", ")), call. = FALSE)
  out <- list()
  for (k in seq_along(schedules)) {
    nm <- names(schedules)[k]; s <- schedules[[k]]
    dt <- mean_gap(s)
    cfg <- list(dt = dt, prior_dt_guess = pt$delta * dt, mu_alpha = pt$alpha, beta = pt$beta,
                tau_beta = params$tau_beta, tau_alpha = params$tau_alpha, tau_logdelta = params$tau_logdelta,
                rho = params$rho, delta_dt = pt$delta * dt, N = N,
                fit = list(chains = chains, iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                           adapt_delta = adapt_delta))
    for (rep in seq_len(R)) {
      t0 <- Sys.time()
      panel <- simulate_panel_schedule(s, N, pt$beta, pt$alpha, pt$delta, params$tau_beta, params$tau_alpha,
                                       params$tau_logdelta, params$rho, pt$kappa, master_seed, k, rep,
                                       n_reg = n_regs[[nm]])
      per <- panel[!duplicated(panel$person), c("person", "alpha_true", "delta_true")]
      per <- per[order(per$person), ]
      truth_ind <- list(alpha = per$alpha_true, delta = per$delta_true)
      truth_pop <- list(mu_beta = pt$beta, mu_alpha = pt$alpha, mu_logdelta = log(pt$delta),
                        tau_beta = params$tau_beta, tau_alpha = params$tau_alpha,
                        tau_logdelta = params$tau_logdelta, rho = params$rho)
      seed <- as.integer((master_seed * 1000003 + k * 10007 + rep) %% 2147483647)
      base <- data.frame(cell_id = k, arm = nm, rep = rep, seed = seed, scheme = nm, N = N,
                         n_signals = nrow(panel) / N, n_occ = mean(tapply(panel$y == 1, panel$person, sum)),
                         n_regular = if (is.null(n_regs[[nm]])) n_regular(s) else as.integer(n_regs[[nm]]),
                         stringsAsFactors = FALSE)
      rows <- env$fit_one(cfg, "M3", panel, truth_pop, truth_ind, NA_real_, base, mods, seed)
      out[[length(out) + 1]] <- rows
      if (verbose) message(sprintf("[%s] %s rep %d/%d: %.0f s, converged (location rule): %s", format(Sys.time(), "%H:%M:%S"),
                                   nm, rep, R, as.numeric(difftime(Sys.time(), t0, units = "secs")),
                                   rows$converged_loc[1]))
    }
  }
  fits <- do.call(rbind, out)
  structure(list(fits = fits, summary = .summarise_recovery(fits), params = params, schedules = schedules,
                 N = N, R = R, master_seed = master_seed, match = match, reference = reference,
                 n_regular = vapply(names(schedules), function(nm) if (is.null(n_regs[[nm]])) n_regular(schedules[[nm]])
                                    else as.integer(n_regs[[nm]]), integer(1)),
                 call = match.call()), class = "ema_recovery")
}

.summarise_recovery <- function(fits) {
  key <- unique(fits[, c("scheme", "rep", "converged_loc", "converged", "error")])
  key$ok <- as.logical(key$converged_loc) & !nzchar(key$error)
  key$ok_strict <- as.logical(key$converged) & !nzchar(key$error)
  res <- list()
  for (s in unique(key$scheme)) {
    k <- key[key$scheme == s, ]
    val <- function(est) {
      v <- fits$estimate[fits$scheme == s & fits$estimand == est][match(k$rep, fits$rep[fits$scheme == s & fits$estimand == est])]
      ifelse(k$ok & is.finite(v), v, 0)
    }
    add <- function(measure, x) res[[length(res) + 1]] <<- data.frame(schedule = s, measure = measure,
      mean = mean(x), mcse = if (length(x) > 1) stats::sd(x) / sqrt(length(x)) else NA_real_, n = length(x))
    p <- mean(k$ok); add("convergence_rate", as.numeric(k$ok)); res[[length(res)]]$mcse <- sqrt(p * (1 - p) / nrow(k))
    p2 <- mean(k$ok_strict); add("convergence_rate_strict (secondary)", as.numeric(k$ok_strict))
    res[[length(res)]]$mcse <- sqrt(p2 * (1 - p2) / nrow(k))
    for (e in c("alpha_spearman", "logdelta_spearman", "alpha_ind_coverage", "logdelta_ind_coverage")) add(e, val(e))
    # ridge: population posterior correlation of (mu_alpha, mu_logdelta), the H3 measure of Study 2, and the
    # mean person-level posterior correlation; both over converged fits (audit 2026-12-09, I2)
    for (e in c("ridge_cor_mu", "ridge_mean_person_cor")) {
      rc <- fits$estimate[fits$scheme == s & fits$estimand == e]
      rr <- fits$rep[fits$scheme == s & fits$estimand == e]
      rc <- rc[rr %in% k$rep[k$ok]]
      if (length(rc)) add(paste0(e, " (converged fits)"), rc)
    }
  }
  do.call(rbind, res)
}
