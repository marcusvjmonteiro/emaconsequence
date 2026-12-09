# Pilot engine (Sprint 3). Requires m3_generator.R, stan_data.R, fit_models.R sourced.
# One replication = one simulated panel (per arm) fitted with M3, C1, C2, C3; results in tidy rows.

rep_seed <- function(cfg, cell_id, rep) as.integer((cfg$master_seed * 1000003 + cell_id * 10007 + rep) %% 2147483647)

arm_scheme <- function(arm, rep) arm$schemes[(rep - 1L) %% length(arm$schemes) + 1L]

sim_arm <- function(cfg, arm, rep) {
  sch <- arm_scheme(arm, rep)
  Tn <- if (length(arm$T) > 1) arm$T[[sch]] else arm$T
  panel <- simulate_panel(cfg$master_seed, arm$cell_id, rep, N = cfg$N, T = Tn, dt = cfg$dt, scheme = sch,
                          mu_alpha = cfg$mu_alpha, tau_alpha = cfg$tau_alpha, delta_dt = cfg$delta_dt,
                          tau_logdelta = cfg$tau_logdelta, rho = cfg$rho, beta = cfg$beta, tau_beta = cfg$tau_beta,
                          kappa = cfg$kappa)
  list(panel = panel, scheme = sch)
}

row_ <- function(base, method, level, estimand, truth = NA, estimate = NA, se = NA, lo = NA, hi = NA, extra = NA) {
  truth <- as.numeric(truth)[1]; estimate <- as.numeric(estimate)[1]; se <- as.numeric(se)[1]; lo <- as.numeric(lo)[1]; hi <- as.numeric(hi)[1]
  cbind(base, data.frame(method = method, level = level, estimand = estimand, truth = truth, estimate = estimate,
                         se = se, lo = lo, hi = hi, covered = if (is.na(lo) || is.na(truth)) NA else as.integer(lo <= truth && truth <= hi),
                         extra = extra, stringsAsFactors = FALSE))
}

pop_rows <- function(fit, base, method, vars, truths) {
  out <- list()
  for (v in vars) {
    d <- as.numeric(fit$draws(v, format = "draws_matrix"))
    out[[length(out) + 1]] <- row_(base, method, "population", v, truths[[v]], mean(d), sd(d), quantile(d, 0.025, names = FALSE), quantile(d, 0.975, names = FALSE))
  }
  do.call(rbind, out)
}

fit_one <- function(cfg, method, panel, truth_pop, truth_ind, u1, base, mods, seed) {
  f <- cfg$fit
  t0 <- Sys.time()
  rows <- NULL; diag <- list(max_rhat = NA, min_ess_bulk = NA, min_ess_tail = NA, n_div = NA, frac_div = NA, converged = FALSE, converged_loc = FALSE, err = "")
  res <- tryCatch(withCallingHandlers({
    if (method == "M3") {
      sd_ <- build_stan_data_m3(panel, default_priors(cfg$dt, cfg$prior_dt_guess))
      # m3_hier_r1_rs (same model, reduce_sum) needs grainsize; threads_per_chain (default 1) is computational only
      if (isTRUE(mods$m3_is_rs)) sd_$grainsize <- 10L
      fit <- fit_model(mods$m3, sd_, chains = f$chains, iter_warmup = f$iter_warmup, iter_sampling = f$iter_sampling,
                       seed = seed, adapt_delta = f$adapt_delta,
                       threads_per_chain = if (isTRUE(mods$m3_is_rs)) (if (is.null(f$threads_per_chain)) 1L else as.integer(f$threads_per_chain)) else NULL)
      cr <- convergence_report(fit, POP_PARS)
      rows <- pop_rows(fit, base, method, POP_PARS, truth_pop)
      A <- fit$draws("alpha_p", format = "draws_matrix"); D <- fit$draws("logdelta_p", format = "draws_matrix")
      for (nm in c("alpha", "logdelta")) {
        M <- if (nm == "alpha") A else D; tr <- if (nm == "alpha") truth_ind$alpha else log(truth_ind$delta)
        pm <- colMeans(M); lo <- apply(M, 2, quantile, 0.025); hi <- apply(M, 2, quantile, 0.975)
        rows <- rbind(rows,
          row_(base, method, "individual", paste0(nm, "_spearman"), NA, suppressWarnings(cor(tr, pm, method = "spearman"))),
          row_(base, method, "individual", paste0(nm, "_ind_coverage"), NA, mean(lo <= tr & tr <= hi)),
          row_(base, method, "individual", paste0(nm, "_shrinkage"), NA, sd(pm) / sd(tr)),
          # Study 2 (Amendment 4): normalized RMSE of the posterior means (RMSE / SD of the true values). Added row only.
          row_(base, method, "individual", paste0(nm, "_nrmse"), NA, sqrt(mean((pm - tr)^2)) / sd(tr)))
      }
      rm_ <- ridge_metrics(fit, sd_)
      rows <- rbind(rows, row_(base, method, "ridge", "ridge_cor_mu", NA, rm_$cor_mu),
                    row_(base, method, "ridge", "ridge_sd_mu_logdelta", NA, rm_$sd_ratio_mu_logdelta * sd_$prior_mu_logdelta_sd),
                    row_(base, method, "ridge", "ridge_mean_person_cor", NA, rm_$mean_person_cor))  # Study 2: added row only
      sw <- fit$summary(POP_PARS); wi <- which.min(sw$ess_bulk)
      rows <- rbind(rows, row_(base, method, "diag", paste0("worst_ess_bulk_", sw$variable[wi]), NA, sw$ess_bulk[wi]),
                    row_(base, method, "diag", paste0("worst_rhat_", sw$variable[which.max(sw$rhat)]), NA, max(sw$rhat)))
      # Amendment 1 (2026-12-05): criterion 3 uses the location parameters; the strict all-parameter rule stays in `converged`
      sl <- sw[sw$variable %in% c("mu_beta", "mu_alpha", "mu_logdelta"), ]
      cr$converged_loc <- all(sl$rhat <= 1.01) && all(sl$ess_bulk >= 400) && all(sl$ess_tail >= 400) && cr$frac_div <= 0.005
      cr
    } else if (method %in% c("C1", "C3")) {
      K <- if (method == "C1") 1L else cfg$c3_lags
      sd_ <- build_stan_data_lag(panel, K = K)
      if (method == "C1" && base$arm[1] == "arm1") {
        # single-lag arm: only the 2nd signal of each block has a probe at lag u1 behind it; zero the regressor at 1st signals
        pos <- ave(seq_len(sd_$M), sd_$pid, FUN = seq_along)
        sd_$X[, 1] <- sd_$X[, 1] * as.numeric(pos %% 2 == 0)
      }
      fit <- fit_model(mods$lag, sd_, chains = f$chains, iter_warmup = f$iter_warmup, iter_sampling = f$iter_sampling,
                       seed = seed, adapt_delta = f$adapt_delta)
      pars <- c("mu_b0", "mu_b", "tau_b0", "tau_b")
      cr <- convergence_report(fit, pars)
      s <- fit$summary("mu_b")
      for (k in seq_len(K)) {
        d <- as.numeric(fit$draws(sprintf("mu_b[%d]", k), format = "draws_matrix"))
        tr <- if (method == "C1" && k == 1 && !is.na(u1)) u1 else NA_real_   # Delta(u1) only defined in arm 1
        rows <- rbind(rows, row_(base, method, "population", sprintf("lag%d_effect", k), tr, mean(d), sd(d),
                                 quantile(d, 0.025, names = FALSE), quantile(d, 0.975, names = FALSE)))
      }
      cr
    } else if (method == "C2") {
      sd_ <- build_stan_data_ar1(panel)
      fit <- fit_model(mods$ar1, sd_, chains = f$chains, iter_warmup = f$iter_warmup, iter_sampling = f$iter_sampling,
                       seed = seed, adapt_delta = f$adapt_delta)
      pars <- c("mu_a", "mu_phi", "mu_g", "tau_a", "tau_phi", "tau_g")
      cr <- convergence_report(fit, pars)
      rows <- pop_rows(fit, base, method, c("mu_phi", "mu_g"), list(mu_phi = NA, mu_g = NA))
      cr
    }
  }, error = function(e) {
    cl <- vapply(sys.calls(), function(x) substr(paste(deparse(x), collapse = " "), 1, 50), "")
    diag$tb <<- paste(utils::tail(cl, 8), collapse = " > ")
  }), error = function(e) { diag$err <<- paste(conditionMessage(e), "|", diag$tb); NULL })
  if (!is.null(res)) diag <- modifyList(diag, list(max_rhat = res$max_rhat, min_ess_bulk = res$min_ess_bulk,
                                                    min_ess_tail = res$min_ess_tail, n_div = res$n_div, frac_div = res$frac_div,
                                                    converged = isTRUE(res$converged),
                                                    converged_loc = if (!is.null(res$converged_loc)) isTRUE(res$converged_loc) else isTRUE(res$converged)))
  if (is.null(rows)) rows <- row_(base, method, "fit", "fit_failed", NA, NA)
  rows$max_rhat <- diag$max_rhat; rows$min_ess_bulk <- diag$min_ess_bulk; rows$min_ess_tail <- diag$min_ess_tail
  rows$n_div <- diag$n_div; rows$frac_div <- diag$frac_div; rows$converged <- diag$converged; rows$converged_loc <- diag$converged_loc
  rows$error <- diag$err
  rows$runtime_s <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  rows
}

# One (arm, replication): simulate, fit the four methods, return tidy rows. Seed per (cell, rep).
run_replication <- function(cfg, arm_name, rep, mods) {
  arm <- cfg$arms[[arm_name]]
  sm <- sim_arm(cfg, arm, rep)
  panel <- sm$panel
  seed <- rep_seed(cfg, arm$cell_id, rep)
  per <- panel[!duplicated(panel$person), c("person", "alpha_true", "delta_true")]
  per <- per[order(per$person), ]
  truth_ind <- list(alpha = per$alpha_true, delta = per$delta_true)
  truth_pop <- list(mu_beta = cfg$beta, mu_alpha = cfg$mu_alpha, mu_logdelta = log(cfg$delta_dt / cfg$dt),
                    tau_beta = cfg$tau_beta, tau_alpha = cfg$tau_alpha, tau_logdelta = cfg$tau_logdelta, rho = cfg$rho)
  u1 <- if (arm_name == "arm1") mean(per$alpha_true * exp(-per$delta_true * cfg$dt)) else NA_real_  # E[Delta(u1)], u1 = dt
  occ <- mean(tapply(panel$y == 1, panel$person, sum))
  base <- data.frame(cell_id = arm$cell_id, arm = arm_name, rep = rep, seed = seed, scheme = sm$scheme, N = cfg$N,
                     n_signals = nrow(panel) / cfg$N, n_occ = occ, stringsAsFactors = FALSE)
  do.call(rbind, lapply(cfg$methods, function(m) fit_one(cfg, m, panel, truth_pop, truth_ind, u1, base, mods, seed)))
}

# Idempotent: skips (arm, rep) files that already exist in out_dir.
run_pilot <- function(cfg, out_dir, rep_from = 1L, rep_to = cfg$R, mods = NULL, stan_dir = "stan") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(mods)) mods <- compile_models(stan_dir)
  for (rep in rep_from:rep_to) for (arm_name in names(cfg$arms)) {
    f <- file.path(out_dir, sprintf("%s_rep%03d.csv", arm_name, rep))
    if (file.exists(f)) next
    t0 <- Sys.time()
    res <- run_replication(cfg, arm_name, rep, mods)
    write.csv(res, paste0(f, ".tmp"), row.names = FALSE); file.rename(paste0(f, ".tmp"), f)
    cat(sprintf("[%s] %s rep %d done in %.0f s (converged: %s)\n", format(Sys.time(), "%H:%M:%S"), arm_name, rep,
                as.numeric(difftime(Sys.time(), t0, units = "secs")),
                paste(unique(res[, c("method", "converged")])$converged, collapse = "/")))
    errs <- unique(res$error[nzchar(res$error)])
    if (length(errs)) cat("   ERROR:", substr(errs[1], 1, 300), "\n")
  }
  invisible(out_dir)
}
