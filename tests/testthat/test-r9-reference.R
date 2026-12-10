test_that("Study 2 reference table is consistent and the layer 2b note states the offset", {
  f <- system.file("validation", "study2_reference.csv", package = "emaconsequence")
  if (!nzchar(f)) f <- file.path("..", "..", "inst", "validation", "study2_reference.csv")
  d <- read.csv(f)
  expect_equal(d$scheme, c("fixed", "random", "twolag", "eventcont", "fixed", "random"))
  expect_equal(d$T_regular, c(100, 100, 61, 61, 300, 300))
  gap <- d$layer2b_spearman_alpha - d$observed_spearman_alpha_all_fits
  expect_true(all(gap > 0.015 & gap < 0.16))           # 0.016 (random, T = 300) to 0.156 (fixed, T = 300)
  gapc <- d$layer2b_spearman_alpha - d$observed_spearman_alpha_converged
  expect_true(all(gapc > 0.01 & gapc < 0.06))          # among converged fits
  expect_true(all(d$observed_spearman_alpha_converged >= d$observed_spearman_alpha_all_fits))
  expect_true(all(d$convergence_strict_rule <= d$convergence_location_rule))
  expect_match(emaconsequence:::.calibration_note(), "0.02 to 0.16")
  expect_match(emaconsequence:::.calibration_note(), "one parameter point")
  b <- d[d$T_regular == 300, ]                           # Study 2b values (record R10)
  expect_equal(b$layer2b_spearman_alpha, c(0.4715, 0.6444))
  expect_equal(b$observed_spearman_alpha_all_fits, c(0.3157, 0.6285))
  expect_equal(b$mcse, c(0.039, 0.015))
  expect_equal(b$observed_spearman_alpha_converged, c(0.4154, 0.6285))
  expect_equal(b$n_converged, c(19, 25))
})
