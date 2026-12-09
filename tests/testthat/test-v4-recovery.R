# V4: layer 3 runs end to end and returns every measure (no numerical claim). Needs CmdStan; slow.
test_that("simulate_recovery runs end to end", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr"); skip_if_not_installed("posterior")
  skip_if(inherits(try(cmdstanr::cmdstan_version(), silent = TRUE), "try-error"), "CmdStan not installed")
  skip_if(!nzchar(Sys.getenv("EMACONSEQUENCE_RUN_STAN")), "set EMACONSEQUENCE_RUN_STAN=1 to run the Stan test")
  p <- m3_elicit(0.38, 0.62, 1.4, 0.7)
  expect_warning(r <- simulate_recovery(list(random = ema_schedule(5, 6, type = "random")), p, N = 30, R = 1,
                                        chains = 2, iter_warmup = 300, iter_sampling = 300, verbose = FALSE),
                 "post-warmup draws")
  expect_s3_class(r, "ema_recovery")
  for (m in c("convergence_rate", "alpha_spearman", "logdelta_spearman", "alpha_ind_coverage",
              "logdelta_ind_coverage")) expect_true(m %in% r$summary$measure, info = m)
  expect_true(all(c("alpha_spearman", "ridge_mean_person_cor") %in% r$fits$estimand))
  expect_output(print(r), "Simulated recovery")
})
