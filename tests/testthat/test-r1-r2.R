# Records R1 and R2 (2026-12-09)
test_that("R1: paired (Study 1 arm 1) is flagged as practically unseparable, paper schemes are not", {
  p <- m3_elicit(0.38, 0.62, 1.4, 0.7)
  chk <- check_design(list(paired = ema_schedule_paper("paired", 100, pair_gap = 16),
                           fixed = ema_schedule_paper("fixed", 100)), p, n_hist = 100)
  tb <- chk$table
  expect_true(all(tb$practically_unseparable[tb$schedule == "paired"]))
  expect_false(any(tb$practically_unseparable[tb$schedule == "fixed"]))
})

test_that("R2: two levels; day structure and thinning are 'not covered', not 'extrapolation'", {
  p <- m3_elicit(0.38, 0.62, 1.4, 0.7)
  s1 <- ema_schedule(days = 7, prompts_per_day = 5, type = "fixed", opportunity = 0.6)
  s2 <- ema_schedule(days = 7, prompts_per_day = 5, type = "stratified")
  expect_true(length(emaconsequence:::.not_covered(s1)) > 0)
  expect_true(emaconsequence:::.finite_evidence(s1))
  expect_false(emaconsequence:::.finite_evidence(s2))
  expect_match(emaconsequence:::.evidence(ema_schedule(days = 7, prompts_per_day = 5, type = "jitter")), "day jitter differs")
  expect_false(emaconsequence:::.finite_evidence(ema_schedule(days = 7, prompts_per_day = 5, type = "jitter")))
  expect_false(emaconsequence:::.finite_evidence(ema_schedule(days = 7, prompts_per_day = 5, type = "random", probe_lag = 0.25)))
  expect_true(emaconsequence:::.finite_evidence(ema_schedule_paper("jitter", 60)))
})
