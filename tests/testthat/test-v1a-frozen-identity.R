# V1a: the vendored files are byte-identical to the source study (tag study2-v1), as recorded in MANIFEST.
test_that("frozen files match MANIFEST sha256", {
  skip_if_not_installed("digest")
  dir <- system.file("frozen", package = "emaconsequence")
  lines <- grep("^[0-9a-f]{64}  ", readLines(file.path(dir, "MANIFEST")), value = TRUE)
  expect_length(lines, 5)
  man <- do.call(rbind, strsplit(lines, "  ", fixed = TRUE))
  for (i in seq_len(nrow(man))) {
    f <- file.path(dir, basename(man[i, 2]))
    expect_true(file.exists(f), info = man[i, 2])
    expect_identical(digest::digest(file = f, algo = "sha256"), man[i, 1], info = man[i, 2])
  }
})

test_that("frozen files equal the source repository when it is available", {
  src <- Sys.getenv("EMACONSEQUENCE_SOURCE_REPO")
  skip_if(!nzchar(src) || !dir.exists(src), "set EMACONSEQUENCE_SOURCE_REPO to the source repository")
  map <- c(m3_generator.R = "R/m3_generator.R", stan_data.R = "R/stan_data.R", fit_models.R = "R/fit_models.R",
           pilot.R = "R/pilot.R", m3_hier_r1.stan = "stan/m3_hier_r1.stan")
  dir <- system.file("frozen", package = "emaconsequence")
  for (f in names(map)) expect_identical(unname(tools::md5sum(file.path(dir, f))),
                                         unname(tools::md5sum(file.path(src, map[[f]]))), info = f)
})
