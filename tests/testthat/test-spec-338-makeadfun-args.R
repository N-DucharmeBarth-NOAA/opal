# Tests of #338 A2 and A3: the recovery advice for unsupported or duplicate
# `makeadfun_args` of a stored object or a legacy fit.

recover_by_snippet <- function(file, expected_class = "opal_obj", env = new.env()) {
  err <- tryCatch(opal_read(file), error = identity)
  expect_s3_class(err, "error")
  code <- spec338_snippet(conditionMessage(err))
  env$file <- file
  eval(parse(text = code), envir = env)
  env
}

test_that("A2: the printed snippet runs for both duplicate-abbreviation reproductions", {
  x <- small_opal_object()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  for (args in list(list(p = NULL, prof = "log_B0"),
                    list(r = TRUE, ri = FALSE, intern = TRUE))) {
    spec338_write_args(x, args, file)
    env <- recover_by_snippet(file)
    expect_s3_class(env$x, "opal_obj")
    # What is kept is named in full, with no empty or duplicated name.
    kept <- env$x$makeadfun_args
    expect_false(anyDuplicated(names(kept)) > 0L)
    expect_true(all(nzchar(names(kept))) || length(kept) == 0L)
    # What is kept is accepted by the check that rejected the file.
    expect_no_error(opal:::.opal_check_makeadfun_args(kept))
    if (!"r" %in% names(args)) expect_s3_class(opal_build(env$x), "opal_obj")
  }
})

test_that("A2: entries are dropped by position before renaming (the kept ones keep their values)", {
  x <- small_opal_object()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  args <- list(silent.inner = FALSE, intern = TRUE)
  spec338_write_args(x, args, file)
  env <- recover_by_snippet(file)
  expect_identical(env$x$makeadfun_args, list(silent.inner = FALSE))
  # One entry only, no rename needed: still runs.
  spec338_write_args(x, list(profile = "log_B0"), file)
  env <- recover_by_snippet(file)
  expect_length(env$x$makeadfun_args, 0L)
  # Valid input next to the rule: an object with a supported abbreviation reads.
  spec338_write_args(x, list(silent.inner = TRUE), file)
  expect_s3_class(opal_read(file), "opal_obj")
})

test_that("A2: the message structure of the unsupported-arguments error is unchanged", {
  x <- small_opal_object()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  spec338_write_args(x, list(r = TRUE, ri = FALSE, intern = TRUE), file)
  err <- tryCatch(opal_read(file), error = identity)
  expect_s3_class(err, "error")
  expect_match(conditionMessage(err), "cannot set intern", fixed = TRUE)
  expect_match(conditionMessage(err), "recover its configuration with readRDS(), drop",
               fixed = TRUE)
})

legacy_fit_with <- function(args) {
  fit <- make_opal_fit_fixture()
  fit$makeadfun_args <- args
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  fit
}

test_that("A3: opal_from_fit() and opal_save() of a legacy fit end in the recovery advice", {
  for (args in list(list(profile = "log_B0"), list(intern = TRUE))) {
    fit <- legacy_fit_with(args)
    file <- tempfile(fileext = ".rds")
    on.exit(unlink(file), add = TRUE)
    for (call in list(function() opal_from_fit(fit), function() opal_save(fit, file))) {
      err <- tryCatch(call(), error = identity)
      expect_s3_class(err, "error")
      message <- conditionMessage(err)
      expect_match(message, "recover its configuration", fixed = TRUE)
      expect_match(message, "drop the entry", fixed = TRUE)
      expect_false(grepl("Rebuild the object without it.", message, fixed = TRUE))
    }
    expect_false(file.exists(file))
  }
})

test_that("A3: the advice for a legacy fit starts from the legacy fit object and its snippet runs", {
  fit <- legacy_fit_with(list(profile = "log_B0"))
  err <- tryCatch(opal_from_fit(fit), error = identity)
  code <- spec338_snippet(conditionMessage(err))
  expect_match(code, "^y <- x;", perl = TRUE)
  env <- new.env()
  env$x <- fit
  eval(parse(text = code), envir = env)
  expect_s3_class(env$x, "opal_obj")
  expect_length(env$x$makeadfun_args, 0L)
  expect_s3_class(opal_build(env$x), "opal_obj")
})

test_that("A3: opal_read() of a legacy fit keeps readRDS(file) and checks once", {
  fit <- legacy_fit_with(list(intern = TRUE))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(fit, file)
  calls <- character()
  original <- opal:::.opal_read_check_args
  testthat::local_mocked_bindings(.opal_read_check_args = function(x, source, ...) {
    calls <<- c(calls, source)
    original(x, source, ...)
  }, .package = "opal")
  err <- tryCatch(opal_read(file), error = identity)
  expect_length(calls, 1L)
  expect_identical(calls, "readRDS(file)")
  expect_match(conditionMessage(err), "y <- readRDS(file);", fixed = TRUE)
})

test_that("A3: a legacy fit without unsupported arguments still converts and saves", {
  fit <- make_opal_fit_fixture()
  expect_s3_class(opal_from_fit(fit), "opal_obj")
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  expect_no_error(opal_save(fit, file))
  expect_s3_class(opal_read(file), "opal_obj")
})

test_that("the opal_read() recovery example keeps a bundled model label, whatever its spelling", {
  x <- small_opal_object()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  for (label in c("WCPO-BET", "OPAL_BASELINE", "Opaka", "bet", "baseline")) {
    labelled <- opal_obj(x$data, x$parameters, x$map, model = label)
    spec338_write_args(labelled, list(intern = TRUE), file)
    env <- recover_by_snippet(file)
    expect_identical(env$x$configuration$model, label, info = label)
  }
  # A stored label that names no bundled model is not carried over (no error).
  y <- unclass(opal_obj(x$data, x$parameters, x$map))
  y$configuration$model <- "an-old-label"
  y$makeadfun_args <- list(intern = TRUE)
  y$identity <- opal:::.opal_obj_identity(y)
  spec338_write(structure(y, class = c("opal_obj", "list")), file)
  env <- recover_by_snippet(file)
  expect_null(env$x$configuration$model)
  expect_s3_class(opal_build(env$x), "opal_obj")
})

test_that("the recovery advice names each entry it drops beyond the unsupported ones (#338)", {
  x <- small_opal_object()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  write_args <- function(args) {
    y <- unclass(x)
    y$makeadfun_args <- args
    y$identity <- opal:::.opal_obj_identity(y)
    y <- structure(y, class = class(x))
    saveRDS(list(format = "opal_obj", version = 1L, object = y,
                 checksum = opal:::.opal_obj_hash(y)), file)
  }
  # r and ri both name ridge.correct: the later one is dropped, and said.
  write_args(list(r = TRUE, ri = FALSE, intern = TRUE))
  message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
  expect_match(message, "`ri` names `ridge.correct`, which `r` already names", fixed = TRUE)
  expect_match(message, "`ri` is dropped and `r` stays", fixed = TRUE)
  # An inert entry that would match the dropped argument.
  write_args(list(intern = TRUE, inter = TRUE))
  message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
  expect_match(message, "`inter` matched no argument of MakeADFun(), so it is inert now", fixed = TRUE)
  expect_match(message, "would match `intern` once that is dropped", fixed = TRUE)
})

test_that("an inert entry that is a prefix of several dropped arguments says so in the plural", {
  x <- small_opal_object()
  y <- unclass(x)
  y$makeadfun_args <- list(intern = TRUE, integrate = list(), i = 1)
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(list(format = "opal_obj", version = 1L, object = y,
               checksum = opal:::.opal_obj_hash(y)), file)
  message <- conditionMessage(expect_error(opal_read(file), "cannot set"))
  expect_match(message, "once those are dropped", fixed = TRUE)
})

test_that("a stored object or legacy fit with duplicate abbreviations still reads and gets the advice", {
  # r and ri both name ridge.correct and no entry is unsupported: reading works
  # (a warning carries the recovery advice), inspection works, the printed
  # snippet runs; only a build would fail.
  x <- small_opal_object()
  y <- unclass(x)
  y$makeadfun_args <- list(r = TRUE, ri = FALSE)
  y$identity <- opal:::.opal_obj_identity(y)
  y <- structure(y, class = class(x))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  saveRDS(list(format = "opal_obj", version = 1L, object = y,
               checksum = opal:::.opal_obj_hash(y)), file)
  warned <- character()
  read <- withCallingHandlers(opal_read(file), warning = function(w) {
    warned <<- c(warned, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_s3_class(read, "opal_obj")
  expect_s3_class(summary(read), "summary.opal_obj")
  expect_length(warned, 1L)
  expect_match(warned, "names `ridge.correct` more than once (r, ri)", fixed = TRUE)
  expect_warning(opal_read(file), class = "opal_makeadfun_args_duplicate")
  expect_no_warning(suppressWarnings(opal_read(file), classes = "opal_makeadfun_args_duplicate"))
  expect_match(warned, "reads, but its runtime cannot be built", fixed = TRUE)
  code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", warned)
  expect_false(identical(code, warned))
  env <- new.env()
  env$file <- file
  eval(parse(text = code), envir = env)
  expect_s3_class(env$x, "opal_obj")
  expect_false(any(c("r", "ri") %in% names(env$x$makeadfun_args)))
  # A legacy fit is rebuilt on conversion, which fails as before: the advice
  # comes first, as a warning, and its snippet runs.
  fit <- make_opal_fit_fixture()
  fit$makeadfun_args <- list(r = TRUE, ri = FALSE)
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  warned <- character()
  err <- withCallingHandlers(
    expect_error(opal_from_fit(fit), "matched by multiple actual arguments"),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_length(warned, 1L)
  expect_match(warned, "The fit cannot be converted with opal_from_fit()", fixed = TRUE)
  code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", warned)
  env <- new.env()
  env$x <- fit
  eval(parse(text = code), envir = env)
  expect_s3_class(env$x, "opal_obj")
  # opal_obj() still takes them, as before; the build fails.
  z <- opal_obj(x$data, x$parameters, x$map, makeadfun_args = list(r = TRUE, ri = FALSE))
  expect_error(opal_build(z), "matched by multiple actual arguments")
})
