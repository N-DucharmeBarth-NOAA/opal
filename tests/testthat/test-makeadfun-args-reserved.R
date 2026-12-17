# makeadfun_args: core arguments are set by opal; intern, integrate, profile
# and ADreport are unsupported.

small_opal_object_with <- function(makeadfun_args) {
  x <- small_opal_object()
  opal_obj(x$data, x$parameters, x$map, makeadfun_args = makeadfun_args)
}

test_that("opal_obj() rejects the core MakeADFun arguments", {
  for (name in c("func", "parameters", "map", "random", "silent")) {
    args <- stats::setNames(list(TRUE), name)
    expect_error(small_opal_object_with(args), paste0("must not contain: ", name),
                 fixed = TRUE, info = name)
  }
})

for (name in c("intern", "integrate", "profile", "ADreport")) {
  test_that(paste0("opal_obj() rejects makeadfun_args$", name, " (unsupported)"), {
    args <- stats::setNames(list(TRUE), name)
    expect_error(small_opal_object_with(args),
                 paste0("cannot set ", name, ": opal does not support it"),
                 fixed = TRUE)
  })
}

test_that("unsupported names are listed together and opal_fit() applies the same check", {
  expect_error(small_opal_object_with(list(intern = TRUE, profile = "a")),
               "cannot set intern, profile: opal does not support them",
               fixed = TRUE)
  x <- opal_build(small_opal_object())
  obj <- opal_rtmb(x, fresh = TRUE)
  expect_error(
    opal_fit(data = x$data, obj = obj, opt = list(par = obj$par, objective = obj$fn(obj$par),
                                                   convergence = 0L),
             makeadfun_args = list(ADreport = TRUE)),
    "cannot set ADreport", fixed = TRUE)
})

test_that("abbreviated names are checked as MakeADFun would match them", {
  expect_error(small_opal_object_with(list(prof = "a")),
               "cannot set prof (profile)", fixed = TRUE)
  expect_error(small_opal_object_with(list(integ = TRUE)),
               "cannot set integ (integrate)", fixed = TRUE)
  expect_error(small_opal_object_with(list(ADrep = TRUE)),
               "cannot set ADrep (ADreport)", fixed = TRUE)
  expect_error(small_opal_object_with(list(int = TRUE)),
               "ambiguous name `int`", fixed = TRUE)
  expect_error(small_opal_object_with(list(i = TRUE)),
               "ambiguous name `i`", fixed = TRUE)
  # Other arguments, in full or abbreviated, pass.
  expect_s3_class(small_opal_object_with(list(ridge.correct = FALSE)), "opal_obj")
})

test_that("harmless default values of unsupported arguments stay valid", {
  x <- small_opal_object_with(list(intern = FALSE, integrate = NULL,
                                   profile = NULL, ADreport = FALSE))
  expect_s3_class(x, "opal_obj")
  expect_no_error(validate_opal_obj(x))
  expect_s3_class(opal_build(x), "opal_obj")
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  opal_save(x, file)
  expect_s3_class(opal_read(file), "opal_obj")
  # Non-default values are still rejected.
  expect_error(small_opal_object_with(list(intern = TRUE)), "cannot set intern")
  expect_error(small_opal_object_with(list(ADreport = TRUE)), "cannot set ADreport")
})

test_that("abbreviations resolve only against formals that are still open (as R matches)", {
  # Exact names, supplied or injected by opal, are taken before abbreviations
  # are matched, so these are harmless and must validate.
  for (args in list(list(integrate = NULL, int = FALSE),  # int -> intern
                    list(r = FALSE),                      # random is injected: ridge.correct
                    list(p = NULL),                       # parameters is injected: profile
                    list(par = FALSE, sil = FALSE))) {    # match no open formal
    expect_s3_class(small_opal_object_with(args), "opal_obj")
  }
  expect_error(small_opal_object_with(list(integrate = NULL, int = TRUE)),
               "cannot set int (intern)", fixed = TRUE)
  expect_error(small_opal_object_with(list(r = FALSE, random = "a")),
               "must not contain: random", fixed = TRUE)
})

test_that("opal_read() names how to recover a file with an unsupported value (#279)", {
  # A file written before such values were rejected (#265), as opal_save()
  # wrote it: the object's identity is resealed after the change.
  write_old <- function(x, args, file) {
    y <- unclass(x)
    y$makeadfun_args <- args
    y$identity <- opal:::.opal_obj_identity(y)
    y <- structure(y, class = class(x))
    saveRDS(list(format = "opal_obj", version = 1L, object = y,
                 checksum = opal:::.opal_obj_hash(y)), file)
  }
  x <- small_opal_object_with(list())
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  write_old(x, list(intern = TRUE, silent.inner = FALSE), file)
  err <- expect_error(opal_read(file), "cannot set intern")
  expect_match(conditionMessage(err), paste0(
    "The file cannot be read with opal_read\\(\\); recover its configuration ",
    "with readRDS\\(\\), drop the entry from `makeadfun_args`, and rebuild it ",
    "with opal_obj\\(\\)"))
  expect_false(grepl("Rebuild the object without", conditionMessage(err), fixed = TRUE))
  # The route in the message works.
  y <- readRDS(file)$object
  args <- y$makeadfun_args
  args[["intern"]] <- NULL
  recover <- function(y, args) {
    opal_obj(y$data, y$parameters, y$map, random = y$random, bounds = y$bounds,
             control = y$control, model = y$configuration$model,
             makeadfun_args = args, metadata = y$provenance$metadata,
             phases = y$phases)
  }
  recovered <- recover(y, args)
  expect_identical(recovered$makeadfun_args, list(silent.inner = FALSE))
  expect_s3_class(opal_build(recovered), "opal_obj")
  # The message's example is the route, verbatim, also for an unbuilt object
  # configured by a bundled model, and it keeps the metadata.
  unbuilt <- opal_obj(get_data("baseline"), model = "baseline",
                      metadata = list(run = "A"))
  write_old(unbuilt, list(intern = TRUE), file)
  message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
  code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
  expect_false(identical(code, message))
  env <- new.env()
  env$file <- file
  eval(parse(text = code), envir = env)
  expect_identical(env$x$provenance$metadata, list(run = "A"))
  expect_identical(env$x$configuration$model, "baseline")
  expect_length(env$x$makeadfun_args, 0L)
  expect_s3_class(opal_build(env$x), "opal_obj")
  # An abbreviation that resolves only beside the dropped entry (int is
  # integrate while intern is present, ambiguous without it): the example
  # renames to full names first, so the route still works (Copilot, PR 286).
  write_old(x, list(intern = TRUE, int = NULL), file)
  message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
  expect_match(message, 'names(args) <- c("intern", "integrate"); args[["intern"]] <- NULL;',
               fixed = TRUE)
  code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
  env <- new.env()
  env$file <- file
  eval(parse(text = code), envir = env)
  expect_identical(env$x$makeadfun_args, list(integrate = NULL))
  expect_s3_class(opal_build(env$x), "opal_obj")
  # The example, run verbatim, for other combinations (review of the fix):
  # names that matched no argument but would match a dropped one once it is
  # gone (inter beside intern) are dropped too; names needing escapes are
  # quoted; with nothing left, no rename.
  recover_verbatim <- function(args) {
    write_old(x, args, file)
    message <- conditionMessage(expect_error(opal_read(file), "cannot set"))
    code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
    env <- new.env()
    env$file <- file
    eval(parse(text = code), envir = env)
    expect_s3_class(opal_build(env$x), "opal_obj")
    list(args = env$x$makeadfun_args, message = message)
  }
  expect_length(recover_verbatim(list(intern = TRUE, inter = TRUE))$args, 0L)
  expect_length(recover_verbatim(list(intern = TRUE, inter = FALSE))$args, 0L)
  expect_length(recover_verbatim(list(integrate = 1, integ = 2))$args, 0L)
  expect_length(recover_verbatim(list(ADreport = TRUE, AD = TRUE))$args, 0L)
  quoted <- recover_verbatim(stats::setNames(list(TRUE, NULL, FALSE),
                                             c("intern", "int", "a\"b")))
  expect_identical(quoted$args, stats::setNames(list(NULL, FALSE), c("integrate", "a\"b")))
  alone <- recover_verbatim(list(ADr = TRUE))
  expect_length(alone$args, 0L)
  expect_false(grepl("names(args)", alone$message, fixed = TRUE))
  # Elsewhere the message is unchanged.
  expect_error(small_opal_object_with(list(intern = TRUE)),
               "Rebuild the object without it\\.$")
})

test_that("opal_read() advice reaches legacy fits and builds for altered layouts (#328)", {
  write_old <- function(x, args, file) {
    y <- unclass(x)
    y$makeadfun_args <- args
    y$identity <- opal:::.opal_obj_identity(y)
    y <- structure(y, class = class(x))
    saveRDS(list(format = "opal_obj", version = 1L, object = y,
                 checksum = opal:::.opal_obj_hash(y)), file)
  }
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  recover <- function(message) {
    code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
    expect_false(identical(code, message))
    env <- new.env()
    env$file <- file
    eval(parse(text = code), envir = env)
    env$x
  }
  # A built object saved with profile or integrate: the stored bounds belong to
  # the altered layout (here without log_B0) and must not be reused.
  x <- opal_build(small_opal_object())
  keep <- names(x$bounds$lower)[-1L]
  altered <- x
  altered$bounds$lower <- x$bounds$lower[keep]
  altered$bounds$upper <- x$bounds$upper[keep]
  for (args in list(list(integrate = TRUE), list(profile = "log_B0"))) {
    write_old(altered, args, file)
    message <- conditionMessage(expect_error(opal_read(file), "cannot set"))
    expect_false(grepl("bounds = y$bounds", message, fixed = TRUE))
    expect_match(message, "default bounds apply", fixed = TRUE)
    expect_s3_class(opal_build(recover(message)), "opal_obj")
  }
  # Another dropped entry keeps the stored bounds.
  write_old(x, list(intern = TRUE), file)
  message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
  expect_match(message, "bounds = y$bounds", fixed = TRUE)
  # A legacy opal_fit file gets the advice, before conversion.
  fit <- make_opal_fit_fixture()
  fit$makeadfun_args <- list(intern = TRUE)
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fit, path)
  message <- conditionMessage(expect_error(opal_read(path), "cannot set intern"))
  expect_match(message, "The file cannot be read with opal_read()", fixed = TRUE)
  file <- path
  expect_s3_class(opal_build(recover(message)), "opal_obj")
  fit$makeadfun_args <- list(profile = "log_B0")
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  saveRDS(fit, path)
  message <- conditionMessage(expect_error(opal_read(path), "cannot set profile"))
  expect_false(grepl("bounds = y$bounds", message, fixed = TRUE))
  expect_s3_class(opal_build(recover(message)), "opal_obj")
})

# A legacy opal_fit as an earlier version made it with `intern` or `integrate`
# and random effects: MakeADFun() really built `obj` that way, and the stored
# `parameters` are parList() of its altered layout (#328).
legacy_random_fit <- function(arg) {
  base <- small_opal_object(FALSE)
  d <- base$data
  p <- base$parameters
  m <- base$map
  m$log_cpue_q <- NULL
  m$rdev_y <- NULL
  extra <- switch(arg, intern = list(intern = TRUE),
                  integrate = list(integrate = list(log_cpue_q = list(method = "laplace"))))
  obj <- do.call(RTMB::MakeADFun, c(list(cmb(opal_model, d), p, map = m, random = "log_cpue_q",
                                         silent = TRUE), extra))
  opt <- list(par = obj$par, objective = obj$fn(obj$par), convergence = 0L, message = "")
  # opal_fit() now refuses the argument, so the record is made without it.
  fit <- opal_fit(data = d, obj = obj, opt = opt,
                  bounds = list(lower = stats::setNames(rep(-Inf, length(obj$par)), names(obj$par)),
                                upper = stats::setNames(rep(Inf, length(obj$par)), names(obj$par))))
  fit$makeadfun_args <- extra
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  list(fit = fit, parameters = p)
}

test_that("a legacy fit with random effects and intern/integrate is not advised to reuse its parameters (#328)", {
  for (arg in c("intern", "integrate")) {
    legacy <- legacy_random_fit(arg)
    stored <- legacy$fit$parameters
    # The fixture is the damage the review found: the block after log_cpue_q
    # is shifted and padded with NA.
    expect_true(anyNA(unlist(stored)), info = arg)
    expect_false(identical(stored$log_cpue_q, legacy$parameters$log_cpue_q) &&
                   identical(stored$rdev_y, legacy$parameters$rdev_y), info = arg)
    path <- tempfile(fileext = ".rds")
    saveRDS(legacy$fit, path)
    message <- conditionMessage(expect_error(opal_read(path), paste0("cannot set ", arg)))
    expect_match(message, "parameters stored by such a fit are unreliable", fixed = TRUE, info = arg)
    # The printed example, verbatim, with the user's own `parameters`.
    code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
    expect_false(identical(code, message), info = arg)
    expect_false(grepl("y$parameters", code, fixed = TRUE), info = arg)
    env <- new.env()
    env$file <- path
    env$parameters <- legacy$parameters
    eval(parse(text = code), envir = env)
    expect_s3_class(env$x, "opal_obj")
    expect_s3_class(opal_build(env$x), "opal_obj")
    expect_identical(env$x$random, "log_cpue_q", info = arg)
    expect_length(env$x$makeadfun_args, 0L)
    # The stored parameters cannot build it, which is why they are not offered.
    broken <- env
    broken$parameters <- stored
    expect_error(eval(parse(text = code), envir = broken), "NA")
    unlink(path)
  }
  # A legacy fit without random effects keeps y$parameters.
  fit <- make_opal_fit_fixture()
  fit$makeadfun_args <- list(intern = TRUE)
  fit$runtime_id <- opal:::.opal_fit_runtime_id(fit)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fit, path)
  message <- conditionMessage(expect_error(opal_read(path), "cannot set intern"))
  expect_match(message, "opal_obj(y$data, y$parameters,", fixed = TRUE)
  expect_false(grepl("unreliable", message, fixed = TRUE))
})

test_that("the example keeps `model` when opal_obj() accepts it as a bundled alias (#328)", {
  write_old <- function(x, args, file) {
    y <- unclass(x)
    y$makeadfun_args <- args
    y$identity <- opal:::.opal_obj_identity(y)
    y <- structure(y, class = class(x))
    saveRDS(list(format = "opal_obj", version = 1L, object = y,
                 checksum = opal:::.opal_obj_hash(y)), file)
  }
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  # Every alias, as .resolve_bundled_model() reads it (case, "-" for "_").
  for (alias in c("opal-baseline", "Baseline", "OPAKA", "Opal_Baseline", "bet", "WCPO-BET")) {
    x <- opal_obj(get_data("baseline"), model = "baseline")
    x$configuration$model <- alias
    write_old(x, list(intern = TRUE), file)
    message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
    code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
    env <- new.env()
    env$file <- file
    # Not rebuilt here (the model name is not the data's): only what the
    # example passes to opal_obj().
    env$opal_obj <- function(..., model) model
    eval(parse(text = code), envir = env)
    expect_identical(env$x, alias, info = alias)
  }
  # Unknown, NA and longer labels are left out.
  for (label in list("nonsense", NA_character_, c("baseline", "opaka"), 1L)) {
    x <- opal_obj(get_data("baseline"), model = "baseline")
    x$configuration$model <- label
    write_old(x, list(intern = TRUE), file)
    message <- conditionMessage(expect_error(opal_read(file), "cannot set intern"))
    code <- sub("^.*e\\.g\\. `(.*)`\\.$", "\\1", message)
    env <- new.env()
    env$file <- file
    env$opal_obj <- function(..., model) model
    eval(parse(text = code), envir = env)
    expect_null(env$x)
  }
  # The alias list the example embeds is the resolver's own.
  expect_identical(names(opal:::.opal_bundled_model_aliases()),
                   c("opal_baseline", "baseline", "opal", "opakapaka", "opaka",
                     "wcpo_bet", "bet"))
  for (alias in names(opal:::.opal_bundled_model_aliases())) {
    expect_identical(opal:::.resolve_bundled_model(model = alias),
                     opal:::.opal_bundled_model_aliases()[[alias]])
  }
})

test_that("opal_read() validates makeadfun_args names of a legacy fit before advising (#328)", {
  fit <- make_opal_fit_fixture()
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  fit$makeadfun_args <- list(TRUE, intern = TRUE)
  saveRDS(fit, path)
  expect_error(opal_read(path), "non-empty, unique names")
  fit$makeadfun_args <- list(intern = TRUE, intern = FALSE)
  saveRDS(fit, path)
  expect_error(opal_read(path), "non-empty, unique names")
  # A value that is not a list is left to the later validation.
  fit$makeadfun_args <- "intern"
  saveRDS(fit, path)
  expect_error(opal_read(path), "makeadfun_args")
  expect_false(inherits(try(opal_read(path), silent = TRUE), "opal_obj"))
})
