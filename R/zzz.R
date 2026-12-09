# Frozen code of the source study (tag study2-v1), copied byte-identical into inst/frozen/ and evaluated
# into a private environment. The planner never edits it: schedules are built here and passed as vectors of
# prompt times to the frozen `simulate_person`. Identity with the source is checked by
# tests/testthat/test-frozen-identity.R against inst/frozen/MANIFEST.

.frozen <- new.env(parent = baseenv())

.load_frozen_generator <- function() {
  if (!exists("simulate_person", envir = .frozen, inherits = FALSE)) {
    f <- system.file("frozen", "m3_generator.R", package = "emaconsequence", mustWork = TRUE)
    # the generator uses only base and stats functions
    env <- new.env(parent = asNamespace("stats"))
    sys.source(f, envir = env, keep.source = FALSE)
    for (nm in ls(env)) assign(nm, get(nm, envir = env), envir = .frozen)
  }
  invisible(.frozen)
}

.onLoad <- function(libname, pkgname) {
  .load_frozen_generator()
}

frozen_fn <- function(name) {
  .load_frozen_generator()
  get(name, envir = .frozen, inherits = FALSE)
}
