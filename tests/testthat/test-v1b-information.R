# V1b: per-history information and score equal those of analitico/fim_m3.py of the source study (1e-10).
test_that("person_info matches the Python oracle", {
  skip_if_not_installed("jsonlite")
  fx <- jsonlite::fromJSON(test_path("fixtures", "v1b_fim.json"), simplifyVector = FALSE)
  expect_gt(length(fx), 50)
  worst <- 0
  for (f in fx) {
    pi <- person_info(unlist(f$time), unlist(f$y), unlist(f$mark), f$beta, f$alpha, f$delta)
    ref <- matrix(unlist(f$info), 3, 3, byrow = TRUE)
    rel <- max(abs(unname(pi$info) - ref)) / max(abs(ref))
    rs <- max(abs(pi$score - unlist(f$score))) / max(1, max(abs(unlist(f$score))))
    worst <- max(worst, rel, rs)
  }
  expect_lt(worst, 1e-10)
})
