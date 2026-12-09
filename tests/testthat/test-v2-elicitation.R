# V2: elicitation round trip, schedule construction, and generator moments.
test_that("elicitation round trips", {
  p <- m3_point(0.3, 0.55, 2, 0.6)
  u <- m3_user_units(p$beta, p$alpha, p$delta, p$kappa)
  expect_equal(c(u$p0, u$p1, u$half_life, u$kappa), c(0.3, 0.55, 2, 0.6), tolerance = 1e-12)
  e <- m3_elicit(0.3, 0.55, 2, 0.6, p1_spread = c(0.45, 0.65), half_life_spread = c(1, 4))
  # a 90% range of the person-level quantity maps to +-1.645 SD
  expect_equal(e$tau_logdelta, log(4) / (2 * qnorm(0.95)), tolerance = 1e-12)
})

test_that("grid spans the ranges on the stated scales", {
  g <- m3_grid(m3_elicit(0.3, c(0.5, 0.7), c(1, 4), 0.7), 3)
  expect_equal(nrow(g), 9)
  expect_equal(sort(unique(g$half_life)), c(1, 2, 4), tolerance = 1e-12)
  expect_equal(diff(sort(unique(qlogis(g$p1)))), rep(diff(qlogis(c(0.5, 0.7))) / 2, 2), tolerance = 1e-12)
})

test_that("schedules have the stated counts and windows", {
  set.seed(1)
  for (ty in c("fixed", "stratified", "random", "jitter")) {
    s <- ema_schedule(7, 6, window = c(8, 20), type = ty)
    t <- schedule_times(s)
    expect_length(t, 42)
    h <- t %% 24
    expect_true(all(h >= 8 & h <= 20), info = ty)
    expect_true(all(diff(t) > 0), info = ty)
  }
  s <- ema_schedule(3, 4, window = c(8, 20), night_decay = FALSE)
  expect_equal(schedule_times(s), (0:11 + 0.5) * 3)   # 12 awake hours per day, no night on the axis
  # stratified: exactly one prompt in each block
  set.seed(5)
  t <- schedule_times(ema_schedule(30, 4, window = c(8, 20), type = "stratified")) %% 24
  blk <- floor((t - 8) / 3)
  expect_true(all(tabulate(blk + 1, 4) == 30))
  # random within the day: k uniform order statistics, mean within-day gap L / (k + 1)
  set.seed(6)
  t <- schedule_times(ema_schedule(2000, 4, window = c(8, 20), type = "random"))
  d <- diff(t); d <- d[d < 12]
  expect_lt(abs(mean(d) - 12 / 5), 3 * sd(d) / sqrt(length(d)))
  # source-study random schedule: exponential gaps with mean dt
  set.seed(7)
  d <- diff(c(0, schedule_times(ema_schedule_paper("random", 5000))))
  expect_lt(abs(mean(d) - 1), 3 * sd(d) / sqrt(length(d)))
  set.seed(2)
  s <- ema_schedule(200, 5, opportunity = 0.6)
  n <- length(schedule_times(s))
  expect_lt(abs(n / 1000 - 0.6), 3 * sqrt(0.24 / 1000))
})

test_that("generator moments: without an effect the occurrence rate is p0", {
  set.seed(3)
  s <- ema_schedule(50, 6, type = "random")
  occ <- vapply(1:20, function(i) mean(simulate_history(s, qlogis(0.3), 0, 0.5, 0.7)$y), numeric(1))
  expect_lt(abs(mean(occ) - 0.3), 3 * sd(occ) / sqrt(length(occ)))   # spec E1 V2: within 3 MCSE
  # with an effect and kappa = 1 the rate is higher
  occ1 <- vapply(1:20, function(i) mean(simulate_history(s, qlogis(0.3), 1.5, 0.5, 1)$y), numeric(1))
  expect_gt(mean(occ1), 0.33)
})
