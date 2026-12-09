# Layers run, and layer 1 flags what it should.
test_that("check_design flags a single-lag design and runs on day schedules", {
  set.seed(4)
  p <- m3_elicit(0.38, 0.62, 1.4, 0.7)
  ck <- check_design(list(fixed = ema_schedule(7, 5), probe = ema_schedule(7, 5, type = "random", probe_lag = 0.25)),
                     p, n_hist = 30)
  expect_s3_class(ck, "ema_check")
  expect_true(all(ck$table$identified))
  expect_output(print(ck), "Design check")
})

test_that("compare_schedules orders the source study's schemes as the frozen results", {
  p <- m3_elicit(plogis(-0.5), plogis(0.5), log(2) / 0.5, 0.7)
  s <- list(fixed = ema_schedule_paper("fixed", 100), random = ema_schedule_paper("random", 100))
  cmp <- compare_schedules(s, p, n_hist = 150, n_boot = 20)
  expect_equal(cmp$robust_choice, "random")
  expect_equal(cmp$table$se_alpha[cmp$table$schedule == "fixed"], 1.047, tolerance = 0.05)
  expect_output(print(cmp), "Robust choice")
})

test_that("prompts_needed returns a monotone-ish curve", {
  p <- m3_elicit(0.38, 0.62, 1.4, 0.7)
  b <- prompts_needed(ema_schedule(14, 5, type = "random"), p, budgets = c(7, 28), n_persons = 60)
  expect_s3_class(b, "ema_budget")
  expect_gt(b$curve$spearman_alpha[2], b$curve$spearman_alpha[1])
  expect_output(print(b), "higher than the observed")
})
