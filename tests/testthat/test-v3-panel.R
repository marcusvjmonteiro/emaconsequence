# V3: with a schedule of the source study, simulate_panel_schedule returns exactly the frozen panel.
test_that("panels are identical to the frozen simulate_panel", {
  sp <- emaconsequence:::frozen_fn("simulate_panel")
  for (sc in c("fixed", "jitter", "random", "twolag", "eventcont")) {
    a <- sp(20261128, 3, 2, N = 12, T = 40, dt = 1, scheme = sc, mu_alpha = 1, tau_alpha = 0.25,
            delta_dt = 0.5, tau_logdelta = 0.5, rho = 0, beta = -0.5, tau_beta = 0.2, kappa = 0.7)
    b <- simulate_panel_schedule(ema_schedule_paper(sc, 40), N = 12, mu_beta = -0.5, mu_alpha = 1,
                                 mu_delta = 0.5, tau_beta = 0.2, tau_alpha = 0.25, tau_logdelta = 0.5, rho = 0,
                                 kappa = 0.7, master_seed = 20261128, cell_id = 3, rep = 2)
    expect_identical(b, a, info = sc)
  }
})
