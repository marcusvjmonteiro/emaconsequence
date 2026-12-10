# Regression tests for the findings of the audit of 2026-12-09 (claude/p2-auditoria-emaconsequence.md).

test_that("B1: planner generator equals the frozen one when probe_opportunity = 1", {
  fz <- emaconsequence:::frozen_fn("simulate_person")
  po <- emaconsequence:::.simulate_person_po
  for (k in 1:40) {
    p <- list(beta = c(-1.5, -0.5, 0.5)[k %% 3 + 1], alpha = c(1, -0.8, 2)[k %% 3 + 1],
              delta = c(0.5, 0.05, 3)[k %% 3 + 1], kappa = c(0.7, 1, 0.4)[k %% 3 + 1], hbar = Inf)
    lag <- list(NULL, 0.2, 2.5, 0.05)[[k %% 4 + 1]]
    set.seed(k); t <- cumsum(rexp(60))
    set.seed(1000 + k); a <- fz(p, t, extra_lag = lag)
    set.seed(1000 + k); b <- po(p, t, extra_lag = lag, probe_opportunity = 1)
    expect_identical(b, a, info = k)
  }
})

test_that("B1: probes are thinned by probe_opportunity", {
  s1 <- ema_schedule(200, 5, probe_lag = 0.25, opportunity = 1, probe_opportunity = 1)
  s3 <- ema_schedule(200, 5, probe_lag = 0.25, opportunity = 1, probe_opportunity = 0.3)
  set.seed(1); r1 <- simulate_history(s1, qlogis(0.4), 0, 0.5, 0.7)
  set.seed(1); r3 <- simulate_history(s3, qlogis(0.4), 0, 0.5, 0.7)
  # alpha = 0: occurrences at regular prompts have rate 0.4 regardless; probe share follows probe_opportunity
  f1 <- sum(r1$is_extra) / sum(r1$y[!r1$is_extra]); f3 <- sum(r3$is_extra) / sum(r3$y[!r3$is_extra])
  expect_equal(f1, 1)
  expect_lt(abs(f3 - 0.3), 3 * sqrt(0.21 / sum(r3$y[!r3$is_extra])))
  expect_equal(ema_schedule(3, 5, opportunity = 0.6)$probe_opportunity, 0.6)   # default follows opportunity
  expect_equal(ema_schedule_paper("eventcont", 50)$probe_opportunity, 1)
})

test_that("B2: budgets are matched in both directions, and an unmatched schedule warns", {
  p <- m3_elicit(0.38, 0.62, 3, 0.7)
  s <- list(a5 = ema_schedule(14, 5), b3 = ema_schedule(14, 3), c8 = ema_schedule(14, 8))
  cmp <- compare_schedules(s, p, n_hist = 20, n_boot = 5)
  tb <- cmp$table
  expect_equal(tb$n_regular, c(70L, 70L, 70L))
  expect_true(all(tb$matched))
  expect_equal(tb$days_run[tb$schedule == "b3"], 70 / 3)
  expect_equal(tb$prompts[tb$schedule == "b3"], 70)
  cu <- ema_schedule(type = "custom", times = c(9, 12, 15, 33, 36, 39))
  expect_warning(x <- compare_schedules(list(a = ema_schedule(3, 5), cu = cu), p, n_hist = 10, n_boot = 5),
                 "not matched")
  expect_false(x$table$matched[x$table$schedule == "cu"])
  expect_output(print(x), "UNMATCHED")
})

test_that("B3: a schedule not identified at a point has an infinite worst-case loss", {
  p <- m3_elicit(0.38, 0.62, c(0.03, 3), 0.7)
  x <- compare_schedules(list(fixed = ema_schedule(14, 5), random = ema_schedule(14, 5, type = "random")), p,
                         n_hist = 30, n_boot = 5)
  f <- x$robust[x$robust$schedule == "fixed", ]
  # unconditional (independent check 2026-12-09): at half-life 0.03 h fixed is not identified with this seed
  expect_true(any(is.na(x$table$se_alpha[x$table$schedule == "fixed"])))
  expect_identical(f$worst_case_loss, Inf); expect_gt(f$not_identified_points, 0)
  expect_identical(x$robust_choice, "random")
  expect_equal(nrow(x$robust), 2)
})

test_that("B3-E1: a point where no schedule is identified is left out, not NaN", {
  p <- m3_elicit(0.38, 0.62, c(0.03, 3), 0.7)
  expect_warning(x <- compare_schedules(list(f1 = ema_schedule(14, 5), f2 = ema_schedule(14, 5, type = "jitter")),
                                        p, n_hist = 60, n_boot = 10, seed = 3), "No schedule is identified")
  expect_identical(x$no_schedule_identified, 1L)
  expect_false(any(is.nan(x$robust$worst_case_loss)))
  expect_identical(x$robust_choice, "f2")                    # f1 loses at both identified points
  expect_output(print(x), "No schedule is identified")
})

test_that("B2-E5: the reference schedule keeps its design; probe_opportunity above opportunity warns", {
  s <- list(ref = ema_schedule(14, 5, probe_lag = 0.25, opportunity = 0.6),
            st = ema_schedule(14, 5, type = "stratified", opportunity = 0.6))
  y <- suppressWarnings(compare_schedules(s, m3_elicit(0.38, 0.62, 2, 0.7), reference = "ref", n_hist = 30,
                                          n_boot = 5, grid_n = 1, seed = 1))
  expect_identical(y$table$n_regular[y$table$schedule == "ref"], 70L)
  expect_warning(ema_schedule(14, 5, probe_lag = 0.25, opportunity = 0.3, probe_opportunity = 1), "above opportunity")
})

test_that("I10: a history without any answered prompt carries zero information", {
  pi <- person_info(numeric(0), integer(0), integer(0), -0.5, 1, 0.5)
  expect_equal(unname(pi$info), matrix(0, 3, 3))
  expect_silent(suppressWarnings(compare_schedules(list(a = ema_schedule(14, 5, opportunity = 0.02),
                                                       b = ema_schedule(14, 5, type = "random", opportunity = 0.02)),
                                                  m3_elicit(0.38, 0.62, 4, 0.7), n_hist = 30, n_boot = 5)))
})

test_that("I4: load and region use each schedule's own interval", {
  p <- m3_elicit(0.38, 0.62, 1.4, 0.7)
  x <- compare_schedules(list(a5 = ema_schedule(14, 5), c8 = ema_schedule(14, 8)), p, n_hist = 10, n_boot = 5)
  d <- x$table$delta_dt
  expect_equal(d[x$table$schedule == "c8"], log(2) / 1.4 * 12 / 8)
  expect_equal(d[x$table$schedule == "a5"], log(2) / 1.4 * 12 / 5)
})

test_that("I5: probes after the window count as outside with and without night decay", {
  p <- m3_elicit(0.38, 0.62, 2, 0.7)
  a <- check_design(ema_schedule(14, 5, night_decay = FALSE, probe_lag = 3), p, n_hist = 30)$table$probe_outside_share
  b <- check_design(ema_schedule(14, 5, night_decay = TRUE, probe_lag = 3), p, n_hist = 30)$table$probe_outside_share
  expect_gt(a, 0.1); expect_gt(b, 0.1)
})

test_that("I8, M2, M3, M8", {
  p <- m3_elicit(0.38, 0.62, 0.05, 0.7)
  x <- compare_schedules(list(r = ema_schedule(14, 5, type = "random"), f = ema_schedule(14, 5)), p,
                         n_hist = 20, n_boot = 5)
  expect_true(all(is.na(x$table$se_halflife[x$table$se_logdelta > 0.5 | is.na(x$table$se_logdelta)])))
  expect_identical(x$reference, "f")                                   # M8: fixed is the default reference
  set.seed(42); u <- runif(1); set.seed(42)
  invisible(check_design(ema_schedule(2, 3), m3_elicit(0.38, 0.62, 2, 0.7), n_hist = 5))
  expect_identical(runif(1), u)                                        # M2: caller's stream untouched
  b <- prompts_needed(ema_schedule(14, 5, type = "random"), m3_elicit(0.3, 0.95, 12, 1), budgets = c(14, 28),
                      n_persons = 40)
  if (isTRUE(b$needed$at_or_below[1])) expect_output(print(b), "at most")
  expect_error(ema_schedule_paper("paired", 40), "pair_gap")
})
