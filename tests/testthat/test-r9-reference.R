test_that("Study 2 reference table is consistent and the layer 2b note states the offset", {
  f <- system.file("validation", "study2_reference.csv", package = "emaconsequence")
  if (!nzchar(f)) f <- file.path("..", "..", "inst", "validation", "study2_reference.csv")
  d <- read.csv(f)
  expect_equal(d$scheme, c("fixed", "random", "twolag", "eventcont"))
  gap <- d$layer2b_spearman_alpha - d$observed_spearman_alpha_all_fits
  expect_true(all(gap > 0.03 & gap < 0.10))            # 0.034 to 0.093
  expect_true(all(d$observed_spearman_alpha_converged >= d$observed_spearman_alpha_all_fits))
  expect_true(all(d$convergence_strict_rule <= d$convergence_location_rule))
  expect_match(emaconsequence:::.calibration_note(), "0.03 to 0.09")
})
