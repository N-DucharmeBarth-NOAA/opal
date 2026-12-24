# The reference harness itself (#307, helper-reference.R): it must catch a
# difference in a reported quantity that leaves the objective unchanged, and a
# comparison that did not run must not look like a pass. Opakapaka or hand-made
# records only.

# An environment in which the harness finds what a test gives it, and nothing
# of the machine it runs on.
local_reference_env <- function(library = "", required = "", extended = "", cran = FALSE,
                                frame = parent.frame()) {
  empty <- withr::local_tempdir(.local_envir = frame)
  withr::local_envvar(
    OPAL_REFERENCE_LIBRARY = library, OPAL_REFERENCE_REQUIRED = required,
    OPAL_EXTENDED_TESTS = extended, NOT_CRAN = if (cran) "false" else "true",
    OPAL_REFERENCE_TOL = NA, R_USER_CACHE_DIR = empty, .local_envir = frame)
}

fake_library <- function(version = "0.2.1", sha = reference_sha(), frame = parent.frame()) {
  path <- withr::local_tempdir(.local_envir = frame)
  dir.create(file.path(path, "opal"))
  writeLines(c("Package: opal", paste("Version:", version),
               if (!is.null(sha)) paste("RemoteSha:", sha)),
             file.path(path, "opal", "DESCRIPTION"))
  path
}

skip_message <- function(expr) {
  tryCatch({
    force(expr)
    NA_character_
  }, skip = function(e) conditionMessage(e))
}

# Failures and the skip of one expect_matches_reference() call.
outcome <- function(expr) {
  failures <- character()
  skipped <- NA_character_
  withCallingHandlers(
    tryCatch(expr, skip = function(e) skipped <<- conditionMessage(e)),
    expectation_failure = function(e) {
      failures <<- c(failures, conditionMessage(e))
      invokeRestart("continue_test")
    },
    expectation_success = function(e) invokeRestart("continue_test"))
  list(failures = failures, skipped = skipped)
}

no_library <- "no reference library; run Rscript dev/install-reference-library.R."
never <- function() stop("the model was built")

toy_record <- function(...) {
  values <- utils::modifyList(list(objective = 1, gradient = c(1, 2),
                                   spawning_biomass_unfished = c(100, 200, 300)), list(...))
  list(opal_version = "0.2.1", par_names = c("a", "b"),
       points = list(start = list(par = c(a = 1, b = 2), values = values)))
}
# The harness as sourced, in which a test can replace a function.
harness_copy <- function() {
  harness <- new.env(parent = environment(expect_matches_reference))
  sys.source(file.path(reference_helper_dir(), "helper-reference.R"), harness)
  harness
}

toy_quantities <- c("objective", "gradient", "spawning_biomass_unfished")

current_opaka <- function() {
  if (is.null(.reference_cache$test_opaka)) {
    .reference_cache$test_opaka <-
      reference_record(reference_objective(reference_inputs("opaka")))
  }
  .reference_cache$test_opaka
}

# The current model with unfished recruitment that ignores the deviates: only
# reported quantities change.
mutant_opaka <- function() {
  if (is.null(.reference_cache$test_mutant)) {
    ns <- asNamespace("opal")
    edit <- function(x) {
      if (is.call(x) && identical(x[[1L]], quote(`<-`)) &&
          identical(x[[2L]], quote(number0_ysa[y + 1, 1, 1]))) {
        x[[3L]]$rdev <- quote(0 * rdev_y[y])
        edits <<- edits + 1L
        return(x)
      }
      if (is.call(x)) for (i in seq_along(x)) {
        if (is.call(x[[i]])) x[[i]] <- edit(x[[i]])
      }
      x
    }
    edits <- 0L
    dynamics <- ns$do_dynamics
    body(dynamics) <- edit(body(dynamics))
    stopifnot(edits == 1L)
    model <- ns$opal_model
    environment(model) <- list2env(list(do_dynamics = dynamics), parent = ns)
    .reference_cache$test_mutant <-
      reference_record(reference_objective(reference_inputs("opaka"), model = model))
  }
  .reference_cache$test_mutant
}
mutant_moves <- c("spawning_biomass_unfished", "depletion_dynamic", "recruitment_unfished",
                  "adreport_spawning_biomass_unfished", "adreport_depletion_dynamic")

test_that("an error in the unfished trajectory only is caught by the stored values", {
  skip_on_cran()
  local_reference_env()
  comparison <- reference_compare(mutant_opaka(), reference_stored("opaka"), tolerance = 1e-6)
  expect_setequal(comparison$quantity[!comparison$pass], mutant_moves)
  expect_true(all(comparison$pass[comparison$quantity %in% c("objective", "gradient")]))
  result <- outcome(expect_matches_reference(mutant_opaka, model = "opaka"))
  expect_length(result$failures, 1L)
  expect_match(result$failures, "Differs from opal 0.2.1 (opaka):", fixed = TRUE)
  for (quantity in mutant_moves) {
    expect_match(result$failures, paste0("start ", quantity, ": "), fixed = TRUE)
    expect_match(result$failures, paste0("perturbed ", quantity, ": "), fixed = TRUE)
  }
  expect_no_match(result$failures, "objective|gradient")
  # it also shows as not compared with 0.2.1 itself
  expect_match(result$skipped, "Not compared with opal 0.2.1 itself (opaka)", fixed = TRUE)
})

test_that("an error in the unfished trajectory only is caught by opal 0.2.1 itself", {
  skip_if_no_reference("the unfished-trajectory mutant")
  reference <- reference_values("opaka")
  comparison <- reference_compare(mutant_opaka(), reference)
  expect_setequal(comparison$quantity[!comparison$pass], mutant_moves)
  expect_true(all(comparison$n_different[comparison$quantity %in%
                                           c("objective", "gradient")] == 0L))
  # the same call passes on the unchanged engine
  expect_true(all(reference_compare(current_opaka(), reference, "all")$pass))
  result <- outcome(expect_matches_reference(mutant_opaka, model = "opaka"))
  expect_length(result$failures, 1L)
  expect_identical(result$skipped, NA_character_)
})

test_that("the stored values are those of opal 0.2.1", {
  skip_if_no_reference("the stored values")
  models <- if (reference_env_true("OPAL_EXTENDED_TESTS")) reference_models() else "opaka"
  for (model in models) {
    comparison <- reference_compare(reference_stored(model), reference_values(model),
                                    tolerance = reference_stored_tolerance())
    expect_true(all(comparison$pass), info = reference_failure_text(comparison, model))
  }
})

test_that("the stored file covers every model, quantity and point", {
  skip_on_cran()
  for (model in reference_models()) {
    stored <- reference_stored(model)
    expect_identical(stored$opal_version, "0.2.1")
    expect_identical(names(stored$points), c("start", "perturbed"))
    for (point in stored$points) {
      expect_identical(names(point$values), reference_quantities())
      expect_true(all(is.finite(unlist(point$values))))
    }
    expect_identical(stored$inputs_hash, reference_inputs_hash(reference_inputs(model)),
                     info = model)
  }
  expect_error(reference_stored("no such model"), "`model`", fixed = TRUE)
})

test_that("one unit in the last place of one year fails at tolerance 0", {
  moved <- toy_record(spawning_biomass_unfished = c(100, 200 * (1 + .Machine$double.eps), 300))
  comparison <- reference_compare(moved, toy_record(), toy_quantities)
  expect_identical(comparison$pass, c(TRUE, TRUE, FALSE))
  expect_identical(comparison$n_different, c(0L, 0L, 1L))
  expect_identical(comparison$n, c(1L, 2L, 3L))
  expect_true(all(reference_compare(moved, toy_record(), toy_quantities, 1e-12)$pass))
  # dimensions, names and storage mode are not values
  expect_true(all(reference_compare(toy_record(gradient = matrix(1:2, 1L)), toy_record(),
                                    toy_quantities)$pass))
})

test_that("a tolerance is relative to the largest reference value, by quantity", {
  one_bad_year <- toy_record(spawning_biomass_unfished = c(100, 200, 303))
  compare <- function(tolerance) {
    all(reference_compare(one_bad_year, toy_record(), toy_quantities, tolerance)$pass)
  }
  expect_false(compare(0.009))
  expect_true(compare(0.011))
  expect_true(compare(c(spawning_biomass_unfished = 0.011)))
  # a quantity the vector does not name stays exact
  expect_false(compare(c(gradient = 0.011)))
  expect_error(compare(c(typo = 0.011)), "typo")
  for (bad in list(-1, NA_real_, "0", numeric())) {
    expect_error(compare(bad), "`tolerance`", fixed = TRUE)
  }
  expect_error(reference_compare(toy_record(), toy_record(), 1), "`quantities`", fixed = TRUE)
  expect_identical(reference_compare(toy_record(), toy_record(), "typo")$note,
                   "missing in reference")
  row <- reference_compare(one_bad_year, toy_record(), "spawning_biomass_unfished")
  expect_equal(row$max_abs, 3)
  expect_equal(row$max_rel, 0.01)
  expect_identical(reference_compare_value(c(0, 0), c(0, 0), 0)$max_rel, 0)
  expect_identical(reference_compare_value(c(0, 1), c(0, 0), 0.5)$max_rel, Inf)
})

test_that("missing values and infinities are differences unless both sides have them", {
  value <- function(x, y, tolerance = 0.5) reference_compare_value(x, y, tolerance)$pass
  expect_true(value(c(NA, NaN, Inf, 1), c(NA, NaN, Inf, 1)))
  expect_false(value(c(NaN, 1), c(1, 1)))
  expect_false(value(c(1, 1), c(NA, 1)))
  expect_false(value(Inf, -Inf))
  expect_false(value(Inf, 1))
  expect_false(value(1, 0))
  expect_true(value(list(a = 1), list(a = 1)))
  expect_false(value(list(a = 1), list(a = 1 + 1e-9)))
})

test_that("a point where 0.2.1's objective or gradient is not finite fails", {
  nan <- toy_record(objective = NaN, gradient = c(NaN, 1),
                    spawning_biomass_unfished = c(NaN, NaN, NaN))
  for (tolerance in c(0, 0.5)) {
    comparison <- reference_compare(nan, nan, toy_quantities, tolerance)
    expect_identical(comparison$pass, c(FALSE, FALSE, TRUE))
    expect_identical(comparison$note, c("reference not finite", "reference not finite", ""))
    # also when the objective is not asked for
    comparison <- reference_compare(nan, nan, "spawning_biomass_unfished", tolerance)
    expect_identical(comparison$quantity, c("spawning_biomass_unfished", "objective"))
    expect_identical(comparison$pass, c(TRUE, FALSE))
  }
  expect_match(reference_failure_text(comparison, "toy"),
               "  start objective: reference not finite", fixed = TRUE)
  # finite: no extra row
  expect_identical(nrow(reference_compare(toy_record(), toy_record(), "gradient")), 1L)
})

test_that("a model that is NaN in both versions fails", {
  skip_if_no_reference("a model that is NaN in both versions")
  inputs <- reference_inputs("opaka")
  inputs$parameters$log_B0 <- 800
  result <- outcome(expect_matches_reference(
    function() reference_record(reference_objective(inputs)), inputs = inputs))
  expect_length(result$failures, 1L)
  expect_match(result$failures, "start objective: reference not finite", fixed = TRUE)
})

test_that("a comparison of nothing is not a pass", {
  skip_on_cran()
  local_reference_env()
  empty <- toy_record()
  empty$points$start$values <- list()
  comparison <- reference_compare(empty, empty, "all")
  expect_null(comparison)
  expect_match(reference_failure_text(comparison, "toy"), "nothing was compared", fixed = TRUE)
  harness <- harness_copy()
  harness$reference_library <- function() "library"
  harness$reference_values <- function(...) empty
  result <- outcome(harness$expect_matches_reference(empty, model = "opaka", quantities = "all"))
  expect_match(result$failures, "nothing was compared", fixed = TRUE)
})

test_that("an engine that renames and reorders the parameters is compared in 0.2.1's order", {
  skip_on_cran()
  local_reference_env()
  inputs <- reference_inputs("opaka")
  blocks <- names(inputs$parameters)
  rename <- function(x) stats::setNames(x, sub("^rdev_y$", "rdev_est", names(x)))
  other <- inputs
  other$parameters <- rename(rev(inputs$parameters))
  other$map <- rename(inputs$map)
  obj <- reference_objective(other, model = function(parameters, data) {
    names(parameters)[names(parameters) == "rdev_est"] <- "rdev_y"
    opal::opal_model(parameters[blocks], data)
  })
  own <- sub("^rdev_est$", "rdev_y", names(obj$par))
  index <- order(match(own, blocks))
  record <- function(...) reference_record(obj, par_names = own[index], ...)
  expect_false(identical(index, seq_along(index)))
  expect_true("rdev_est" %in% names(obj$par))

  result <- outcome(expect_matches_reference(function() record(index = index), model = "opaka"))
  expect_identical(result$failures, character())
  expect_match(result$skipped, "Compared with stored 0.2.1 values only", fixed = TRUE)
  # a reader sees the object's own parameters
  seen <- record(index = index, read = function(obj) list(last = obj$env$last.par))
  expect_identical(names(seen$points$start$values$last), names(obj$par))

  # the wrong order of the start values is noticed by the parameters, and of
  # given points by the values
  stored <- reference_stored("opaka")
  expect_error(expect_matches_reference(function() record(index = rev(index)), model = "opaka"),
               "different parameters at point start")
  swapped <- index
  years <- which(own[index] == "rdev_y")[c(10, 40)]
  swapped[years] <- index[rev(years)]
  points <- lapply(stored$points, `[[`, "par")
  result <- outcome(expect_matches_reference(
    function() record(index = swapped, points = points), model = "opaka", points = points))
  expect_match(result$failures, "perturbed objective: 1 of 1 values differ", fixed = TRUE)
  expect_match(result$failures, "perturbed gradient: ", fixed = TRUE)
  # without `par_names` the records are not compared
  expect_error(reference_compare(reference_record(obj, index = index), stored), "par_names")
})

test_that("missing, extra and resized quantities are reported", {
  lacks <- toy_record()
  lacks$points$start$values$gradient <- NULL
  comparison <- reference_compare(lacks, toy_record(), toy_quantities)
  expect_identical(comparison$note, c("", "missing in current", ""))
  expect_identical(comparison$pass, c(TRUE, FALSE, TRUE))
  comparison <- reference_compare(toy_record(), lacks, toy_quantities)
  expect_identical(comparison$note[2L], "missing in reference")
  # extra quantities in `current` are ignored, "all" is the reference's list
  expect_identical(reference_compare(toy_record(extra = 1), toy_record(), "all")$quantity,
                   toy_quantities)
  # NULL is a value: equal to NULL, different from anything else and from none
  empty <- toy_record()
  empty$points$start$values["extra"] <- list(NULL)
  comparison <- reference_compare(empty, empty, "all")
  expect_identical(comparison$quantity, c(toy_quantities, "extra"))
  expect_true(all(comparison$pass))
  for (quantities in list("all", "extra")) {
    last <- function(a, b) utils::tail(reference_compare(a, b, quantities), 1L)
    expect_false(last(toy_record(extra = 1), empty)$pass)
    expect_identical(last(toy_record(extra = 1), empty)$note, "NULL in reference")
    expect_false(last(empty, toy_record(extra = 1))$pass)
    expect_identical(last(empty, toy_record(extra = 1))$note, "NULL in current")
  }
  # asked for by name, a quantity that is empty on both sides compared nothing
  for (value in list(NULL, numeric(), character())) {
    empty$points$start$values["extra"] <- list(value)
    comparison <- reference_compare(empty, empty, "extra")
    expect_false(comparison$pass)
    expect_identical(comparison$note, "empty in reference")
  }
  empty$points$start$values["extra"] <- list(NULL)
  expect_identical(reference_compare(toy_record(), empty, "extra")$note, "missing in current")
  expect_identical(reference_compare(empty, toy_record(), "extra")$note, "missing in reference")
  resized <- reference_compare(toy_record(gradient = 1), toy_record(), toy_quantities)
  expect_identical(resized$note[2L], "length 1, reference 2")
  expect_false(resized$pass[2L])
  expect_match(reference_failure_text(resized, "toy"),
               "  start gradient: length 1, reference 2", fixed = TRUE)
})

test_that("records of other points or parameters are not compared", {
  other <- toy_record()
  other$points$start$par[["a"]] <- 1 + .Machine$double.eps
  expect_error(reference_compare(other, toy_record(), toy_quantities), "parameters at point start")
  expect_no_error(reference_compare(other, toy_record(), toy_quantities, 1e-6))
  other$points$start$par[["a"]] <- 1.001
  expect_error(reference_compare(other, toy_record(), toy_quantities, 0.5),
               "parameters at point start")
  names(other$points) <- "perturbed"
  renamed <- toy_record()
  renamed$par_names <- c("a", "c")
  expect_error(reference_compare(renamed, toy_record(), toy_quantities), "par_names")
  expect_error(reference_compare(other, toy_record(), toy_quantities), "different points")
})

test_that("a record's quantities belong to its point, whatever was evaluated before", {
  skip_on_cran()
  obj <- reference_objective(reference_inputs("opaka"))
  points <- reference_points(obj$par)
  expect_identical(names(points), c("start", "perturbed"))
  backwards <- reference_record(obj, rev(points))
  again <- reference_record(obj, points)
  for (point in names(points)) {
    expect_identical(backwards$points[[point]], current_opaka()$points[[point]])
    expect_identical(again$points[[point]], current_opaka()$points[[point]])
  }
  values <- current_opaka()$points$perturbed$values
  expect_identical(names(values)[1:14], reference_quantities())
  report <- obj$report(points$perturbed)
  expect_identical(values$spawning_biomass_unfished, report$spawning_biomass0_y)
  expect_identical(values$recruitment, report$number_ysa[, 1, 1])
  expect_identical(values[["report$catch_pred_fya"]], report$catch_pred_fya)
  sd <- RTMB::sdreport(obj, par.fixed = points$perturbed,
                       hessian.fixed = diag(length(points$perturbed)))
  expect_equal(values$adreport_depletion_dynamic,
               unname(sd$value[names(sd$value) == "dynamic_depletion_y"]), tolerance = 1e-14)

  # a reader of one's own sees the point's parameters
  seen <- reference_record(obj, points, read = function(obj) list(last = obj$env$last.par))
  expect_identical(unname(seen$points$perturbed$values$last), unname(points$perturbed))
  expect_error(reference_record(obj, points, read = function(obj) list(gradient = 1)),
               "must not return objective or gradient")
})

test_that("on CRAN nothing is evaluated", {
  skip_if(interactive())
  local_reference_env(library = "nowhere", required = "true", cran = TRUE)
  expect_identical(skip_message(expect_matches_reference(never, model = "opaka")),
                   "Reason: Not compared with opal 0.2.1 (opaka): on CRAN.")
  expect_identical(skip_message(skip_if_no_reference("projections")),
                   "Reason: Not compared with opal 0.2.1 (projections): on CRAN.")
})

test_that("without the library the stored values are compared and the test shows as skipped", {
  skip_on_cran()
  local_reference_env()
  result <- outcome(expect_matches_reference(current_opaka, model = "opaka"))
  expect_identical(result$failures, character())
  start <- paste("Reason: Not compared with opal 0.2.1 itself (opaka):", no_library,
                 "Compared with stored 0.2.1 values only (relative tolerance 1e-06).")
  expect_identical(result$skipped, start)
  result <- outcome(expect_matches_reference(current_opaka, model = "opaka", quantities = "all"))
  expect_identical(result$failures, character())
  expect_identical(result$skipped, paste(start, "Not compared: the rest of the report."))
  result <- outcome(expect_matches_reference(
    current_opaka, model = "opaka", quantities = c("B0", "report$R0", "report$alpha")))
  expect_identical(result$skipped, paste(start, "Not compared: report$R0, report$alpha."))
  # nothing asked for is stored: no comparison, and the model is not built
  nothing <- paste("Reason: Not compared with opal 0.2.1 (opaka):", no_library)
  expect_identical(skip_message(expect_matches_reference(never, model = "opaka",
                                                         quantities = "report$R0")), nothing)
  expect_identical(skip_message(expect_matches_reference(never, model = "opaka",
                                                         points = list(start = 1))), nothing)
  # the message gives the tolerance used
  result <- outcome(expect_matches_reference(current_opaka, model = "opaka", tolerance = 1e-4))
  expect_match(result$skipped, "(relative tolerance 1e-04)", fixed = TRUE)
  # the stored points given by hand are the stored points
  result <- outcome(expect_matches_reference(
    current_opaka, model = "opaka",
    points = lapply(current_opaka()$points, `[[`, "par")))
  expect_identical(result, list(failures = character(), skipped = start))
})

test_that("a tolerance by quantity applies to that quantity of the stored values", {
  skip_on_cran()
  local_reference_env()
  moved <- function(factor) {
    record <- current_opaka()
    for (point in names(record$points)) {
      record$points[[point]]$values$B0 <- record$points[[point]]$values$B0 * factor
    }
    record
  }
  check <- function(factor, tolerance) {
    outcome(expect_matches_reference(moved(factor), model = "opaka", tolerance = tolerance))
  }
  loose <- check(1 + 5e-4, c(B0 = 1e-3))
  expect_identical(loose$failures, character())
  expect_match(loose$skipped, "(relative tolerance 0.001)", fixed = TRUE)
  # the quantities it does not name stay at 1e-6, and so does a tighter one
  expect_match(check(1 + 5e-4, c(gradient = 1e-3))$failures, "start B0: 1 of 1", fixed = TRUE)
  tight <- check(1 + 5e-7, c(B0 = 1e-9))
  expect_identical(tight$failures, character())
  expect_match(tight$skipped, "(relative tolerance 1e-06)", fixed = TRUE)
})

test_that("OPAL_REFERENCE_TOL is the tolerance of the stored values", {
  skip_on_cran()
  local_reference_env()
  check <- function(value) {
    withr::local_envvar(OPAL_REFERENCE_TOL = value)
    outcome(expect_matches_reference(current_opaka, model = "opaka"))$skipped
  }
  expect_match(check(""), "(relative tolerance 1e-06)", fixed = TRUE)
  expect_match(check("1e-5"), "(relative tolerance 1e-05)", fixed = TRUE)
  for (value in c("-1", "abc", "NA", "Inf")) {
    expect_error(check(value), paste0("OPAL_REFERENCE_TOL must be a finite non-negative number, ",
                                      "not \"", value, "\"."), fixed = TRUE)
  }
  # the scripts in dev/ and the child source these two helpers only
  used <- unlist(lapply(c("helper-benchmark.R", "helper-reference.R"), function(file) {
    all.names(parse(file.path(reference_helper_dir(), file), encoding = "UTF-8"))
  }))
  skips <- new.env(parent = globalenv())
  sys.source(file.path(reference_helper_dir(), "helper-skip.R"), skips)
  expect_identical(intersect(used, ls(skips)), character())
})

test_that("a tolerance for an unknown quantity is an error with the stored values too", {
  skip_on_cran()
  local_reference_env()
  check <- function(tolerance) {
    outcome(expect_matches_reference(current_opaka, model = "opaka", quantities = "all",
                                     tolerance = tolerance))
  }
  expect_error(check(c(B_zero = 1e-3)),
               "`tolerance` names quantities that are not compared: B_zero.", fixed = TRUE)
  # an element of the report that is not stored is no mistake
  expect_identical(check(c("report$R0" = 1e-3))$failures, character())
})

test_that("a comparison that cannot run says why", {
  local_reference_env()
  expect_identical(
    skip_message(expect_matches_reference(
      never, inputs = list(data = list(), parameters = list()))),
    paste("Reason: Not compared with opal 0.2.1 (a model without stored values):", no_library))
  expect_identical(skip_message(skip_if_no_reference("projections")),
                   paste("Reason: Not compared with opal 0.2.1 (projections):", no_library))
  for (model in reference_heavy_models()) {
    expect_identical(
      skip_message(expect_matches_reference(never, model = model)),
      sprintf(paste("Reason: Not compared with opal 0.2.1 (%s): set",
                    "OPAL_EXTENDED_TESTS=true to run this model."), model))
  }
  expect_error(reference_run(function() 1), no_library, fixed = TRUE)
  expect_error(expect_matches_reference(never), "Give either model or inputs.", fixed = TRUE)
  expect_error(expect_matches_reference(never, model = "opaka", inputs = list()),
               "Give either model or inputs.", fixed = TRUE)
  expect_error(expect_matches_reference(never, model = "bet"), "`model`", fixed = TRUE)
  expect_error(expect_matches_reference(never, model = "opaka", quantities = 1),
               "`quantities`", fixed = TRUE)
})

test_that("stored values of other inputs fail and ask for a refresh", {
  skip_on_cran()
  local_reference_env()
  stored <- readRDS(reference_stored_file())
  stored$models$opaka$inputs_hash <- "other"
  changed <- withr::local_tempfile(fileext = ".rds")
  saveRDS(stored, changed)
  harness <- harness_copy()
  harness$reference_stored_file <- function() changed
  result <- outcome(harness$expect_matches_reference(never, model = "opaka"))
  expect_identical(result$failures, paste(
    "Stored 0.2.1 values are for other inputs (opaka); run",
    "Rscript dev/update-reference-values.R."))
  # one changed number changes the hash; platform rounding does not
  inputs <- reference_inputs("opaka")
  hash <- reference_inputs_hash(inputs)
  inputs$parameters$log_B0 <- inputs$parameters$log_B0 * (1 + 2 * .Machine$double.eps)
  expect_identical(reference_inputs_hash(inputs), hash)
  inputs$parameters$log_B0 <- inputs$parameters$log_B0 + 1e-6
  expect_false(identical(reference_inputs_hash(inputs), hash))
})

test_that("the input hash is the same in another R session", {
  skip_on_cran()
  skip_if_not_installed("callr")
  inputs <- lapply(stats::setNames(nm = reference_models()), reference_inputs)
  # readr's pointer, which changes with the session, is what this is about
  expect_false(is.null(attr(inputs$wcpo_bet$data$cpue_data, "problems")))
  elsewhere <- callr::r(function(file, inputs) {
    source(file, local = globalenv())
    vapply(inputs, reference_inputs_hash, "")
  }, list(file.path(reference_helper_dir(), "helper-reference.R"), inputs))
  expect_identical(vapply(inputs, reference_inputs_hash, ""), elsewhere)
})

test_that("an invalid argument is an error that names it", {
  skip_if_not_installed("callr")
  record <- toy_record()
  names_arg <- function(expr, arg) {
    expect_error(expr, paste0("`", arg, "`"), fixed = TRUE)
  }
  folder <- withr::local_tempdir()
  names_arg(benchmark_child_process("f"), "fun")
  names_arg(benchmark_child_process(never, args = "x"), "args")
  names_arg(benchmark_child_process(never, env = c("1", "2")), "env")
  names_arg(reference_run("f", library = folder), "fun")
  names_arg(reference_run(never, args = "x", library = folder), "args")
  expect_no_warning(names_arg(
    reference_run(never, library = file.path(folder, "nowhere")), "library"))
  names_arg(reference_points("a"), "par")
  names_arg(reference_objective(list(data = 1)), "inputs")
  names_arg(reference_objective(list(data = list(), parameters = list()), model = "m"), "model")
  obj <- list(fn = sum, gr = identity, par = 1)
  names_arg(reference_record(list()), "obj")
  names_arg(reference_record(obj, points = 1), "points")
  names_arg(reference_record(obj, points = list(1)), "points")
  names_arg(reference_record(obj, points = list(start = 1:2)), "points")
  names_arg(reference_record(obj, list(start = 1), read = "r"), "read")
  names_arg(reference_record(obj, par_names = c("a", "b")), "par_names")
  for (index in list(2, 0, NA_real_, c(1, 1), "1", NULL)) {
    names_arg(reference_record(obj, index = index), "index")
  }
  names_arg(reference_read(obj), "obj")
  names_arg(reference_values("opaka", points = 1), "points")
  names_arg(reference_values(inputs = 1), "inputs")
  names_arg(reference_compare(list(), record), "current")
  names_arg(reference_compare(record, NULL), "reference")
  names_arg(expect_matches_reference(1, model = "opaka"), "current")
  names_arg(expect_matches_reference(record, inputs = 1), "inputs")
  names_arg(expect_matches_reference(record, model = "opaka", points = 1), "points")
  names_arg(expect_matches_reference(record, model = "opaka", tolerance = -1), "tolerance")
  names_arg(skip_if_no_reference(1), "what")
})

test_that("the reference child takes this session's thread settings", {
  skip_if_no_reference("thread settings")
  threads <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
  withr::local_envvar(OMP_NUM_THREADS = NA, OPENBLAS_NUM_THREADS = "2", MKL_NUM_THREADS = "3")
  expect_identical(
    reference_run(function(x) unname(Sys.getenv(x, unset = NA)), list(threads)),
    c(NA, "2", "3"))
})

test_that("a required or a named library that cannot be used is an error, not a skip", {
  local_reference_env(required = "true")
  required <- paste("The opal 0.2.1 reference library is required",
                    "(OPAL_REFERENCE_REQUIRED=true):", no_library)
  expect_error(expect_matches_reference(never, model = "opaka"), required, fixed = TRUE)
  expect_error(skip_if_no_reference("projections"), required, fixed = TRUE)

  wrong <- function(path, found) {
    local_reference_env(library = path)
    text <- paste0("OPAL_REFERENCE_LIBRARY (", path, ") is not an opal 0.2.1 library: ", found,
                   ". Run Rscript dev/install-reference-library.R <empty folder> and set ",
                   "OPAL_REFERENCE_LIBRARY to that folder.")
    expect_error(reference_library(), text, fixed = TRUE)
    expect_error(expect_matches_reference(never, model = "io_yft"), text, fixed = TRUE)
    expect_error(skip_if_no_reference("projections"), text, fixed = TRUE)
  }
  wrong(withr::local_tempdir(), "no opal package")
  wrong(fake_library("0.2.3"), "opal 0.2.3")
  wrong(fake_library(sha = NULL), "opal 0.2.1 without the v0.2.1 commit")
  wrong(fake_library(sha = "abc"), "opal 0.2.1 without the v0.2.1 commit")
})

test_that("the library is found by variable, then in the user cache", {
  skip_if_not_installed("callr")
  path <- fake_library()
  local_reference_env(library = path)
  expect_identical(reference_library(), path)
  local_reference_env()
  missing <- reference_library()
  expect_true(is.na(missing))
  expect_identical(attr(missing, "reason"), no_library)
  dir.create(reference_default_library(), recursive = TRUE)
  file.copy(file.path(path, "opal"), reference_default_library(), recursive = TRUE)
  expect_identical(reference_library(), reference_default_library())
  expect_match(reference_default_library(), "opal-0.2.1-R[0-9]+[.][0-9]+$")
})

test_that("reference_run() evaluates in opal 0.2.1 and passes errors on", {
  skip_if_no_reference("reference_run()")
  loaded <- reference_run(function(x, scale = 1) {
    list(version = as.character(utils::packageVersion("opal")), value = x * scale)
  }, list(2, scale = 3))
  expect_identical(loaded, list(version = "0.2.1", value = 6))
  expect_error(reference_run(function() stop("from the child")), "from the child")
  # inputs of one's own, live, with a random effect
  inputs <- reference_inputs("opaka")
  inputs$random <- "rdev_y"
  # The objective and all reported values are equal in every bit. The gradient
  # may differ in its last digits: since #356 the model evaluates the
  # recruitment prior before the dynamics, so with random deviations the terms
  # of the gradient are added in another order. Seen here on Intel Xeon 8573C
  # only: 4.6e-13 in a gradient of up to 2.8e4 (1.7e-17). At other points
  # other processors show it too.
  tolerance <- c(gradient = 1e-15)
  record <- reference_record(reference_objective(inputs))
  expect_matches_reference(record, inputs = inputs, tolerance = tolerance)
  # the tolerance is for the gradient alone, and still finds a small error
  passes <- function(quantity, change) {
    changed <- record
    x <- changed$points$perturbed$values[[quantity]]
    i <- which.max(abs(x))
    changed$points$perturbed$values[[quantity]][i] <- change(x[i])
    all(reference_compare(changed, record, tolerance = tolerance)$pass)
  }
  expect_true(passes("gradient", identity))
  expect_false(passes("gradient", function(x) x * (1 + 1e-14)))
  expect_false(passes("objective", function(x) x * (1 + 2^-52)))
  expect_false(passes("spawning_biomass", function(x) x * (1 + 2^-52)))
})

test_that("a child with another opal is an error", {
  skip_on_cran()
  library <- withr::local_tempdir()
  version <- as.character(getNamespaceVersion("opal"))
  path <- normalizePath(getNamespaceInfo("opal", "path"))
  expect_error(reference_check_child(library), paste0(
    "The reference child loaded opal ", version, " from ", path, ", not 0.2.1 from ", library,
    "."), fixed = TRUE)
})

test_that("a child with a later commit of version 0.2.1 is an error", {
  harness <- harness_copy()
  harness$getNamespaceVersion <- function(ns) "0.2.1"
  harness$getNamespaceInfo <- function(ns, which) file.path(library, "opal")
  library <- fake_library()
  expect_true(harness$reference_check_child(library))
  for (sha in list(NULL, strrep("0", 40L))) {
    library <- fake_library(sha = sha)
    expect_error(harness$reference_check_child(library), paste0(
      "The reference child loaded opal 0.2.1 without the v0.2.1 commit from ", library,
      ". Run Rscript dev/install-reference-library.R <empty folder>"),
      fixed = TRUE)
  }
})

test_that("the library is installed with this session's paths and without its profile", {
  skip_on_cran()
  # A stand-in that records the library paths of its installation, installed
  # from a folder whose .Rprofile, like the checkout's, would change them.
  source_dir <- file.path(withr::local_tempdir(), "standin")
  dir.create(file.path(source_dir, "R"), recursive = TRUE)
  writeLines(c("Package: standin", "Version: 0.0.1", "Title: Stand-in",
               "Description: Stand-in.", "License: GPL-3", "Author: a",
               "Maintainer: a <a@b.invalid>", "StagedInstall: no"),
             file.path(source_dir, "DESCRIPTION"))
  writeLines("export(paths)", file.path(source_dir, "NAMESPACE"))
  writeLines("paths <- basename(.libPaths())", file.path(source_dir, "R", "paths.R"))
  library <- withr::local_tempdir()
  extra <- withr::local_tempdir()
  project <- withr::local_tempdir()
  writeLines("file.create('profile-was-read')", file.path(project, ".Rprofile"))
  withr::local_dir(project)
  withr::local_libpaths(extra, action = "prefix")
  withr::local_envvar(R_LIBS = "as before", R_PROFILE_USER = NA)
  reference_install_package(source_dir, library, quiet = TRUE)
  expect_identical(Sys.getenv("R_LIBS"), "as before")
  expect_false(file.exists("profile-was-read"))
  paths <- getExportedValue(loadNamespace("standin", lib.loc = library), "paths")
  withr::defer(unloadNamespace("standin"))
  expect_true(basename(extra) %in% paths)
  expect_error(reference_install_package(file.path(project, "none"), library, quiet = TRUE),
               "R CMD INSTALL failed: ", fixed = TRUE)
})

# ---- from the specification tests --------------------------------------------

test_that("each reported quantity, changed alone at one point, is caught (R50)", {
  values <- stats::setNames(rep(list(c(10, 20, 30)), 14L), reference_quantities())
  point <- list(par = c(a = 1), values = values)
  record <- list(opal_version = "0.2.1", par_names = "a",
                 points = list(start = point, perturbed = point))
  for (quantity in setdiff(reference_quantities(), c("objective", "gradient"))) {
    for (at in names(record$points)) {
      moved <- record
      moved$points[[at]]$values[[quantity]][3L] <- 30 * (1 + .Machine$double.eps)
      comparison <- reference_compare(moved, record)
      expect_identical(with(comparison[!comparison$pass, ], paste(point, quantity)),
                       paste(at, quantity))
    }
  }
})

test_that("reference_read() takes every quantity from its own report element", {
  skip_on_cran()
  values <- current_opaka()$points$perturbed$values
  obj <- reference_objective(reference_inputs("opaka"))
  report <- obj$report(current_opaka()$points$perturbed$par)
  expected <- list(
    spawning_biomass = report$spawning_biomass_y,
    spawning_biomass_unfished = report$spawning_biomass0_y,
    depletion_static = report$static_depletion_y,
    depletion_dynamic = report$dynamic_depletion_y,
    recruitment = report$number_ysa[, 1, 1],
    recruitment_unfished = report$number0_ysa[, 1, 1],
    catch_predicted = report$catch_pred_ysf, B0 = report$B0)
  for (name in names(expected)) {
    expect_identical(values[[name]], expected[[name]], label = name)
  }
  for (name in grep("^adreport_", reference_quantities(), value = TRUE)) {
    expect_equal(as.numeric(values[[name]]),
                 as.numeric(expected[[sub("adreport_", "", name)]]),
                 tolerance = 1e-10, label = name)
  }
})

test_that("a quantity that neither report has is missing, not equal", {
  obj <- list(env = list2env(list(last.par = 1, .reference_adreport = list(
    fn = function(par) numeric(), env = list(ADreportIndex = function() list())))),
    report = function(par) list(B0 = 1, unused = NULL))
  values <- reference_read(obj)
  expect_identical(values, list(B0 = 1, "report$B0" = 1, "report$unused" = NULL))
  record <- toy_record()
  record$points$start$values <- values
  expect_identical(reference_compare(record, record, c("B0", "recruitment"))$note,
                   c("", "missing in reference"))
  expect_true(all(reference_compare(record, record, "all")$pass))
})

test_that("NA, NaN and infinities match in kind and position and hide nothing", {
  pass <- function(x, y, tolerance) reference_compare_value(x, y, tolerance)$pass
  for (tolerance in c(0, 1e-6, 10)) {
    expect_false(pass(c(NaN, NA), c(NA, NaN), tolerance))
    expect_false(pass(c(Inf, -Inf), c(-Inf, Inf), tolerance))
    expect_false(pass(c(NA, 2), c(2, NA), tolerance))
  }
  for (shared in list(NA_real_, NaN, Inf, -Inf)) {
    expect_false(pass(c(shared, 2), c(shared, 1), 1e-6), label = paste("beside", shared))
  }
})

test_that("a required library that is missing comes before the heavy-model skip", {
  local_reference_env(required = "true")
  expect_error(expect_matches_reference(never, model = "wcpo_bet"),
               "reference library is required", fixed = TRUE)
})

test_that("no reference test file is skipped as a whole", {
  # The CI job fails on skipped tests, but testthat's results leave out a skip
  # outside test_that(), also one inside if () or local().
  skips <- function(x) {
    if (!is.call(x)) return(FALSE)
    if (grepl("(^|:)(test_that|function)$", deparse(x[[1L]])[1L])) return(FALSE)
    grepl("(^|:)skip($|_)", deparse(x[[1L]])[1L]) || any(vapply(as.list(x), skips, logical(1)))
  }
  found <- function(code) any(vapply(as.list(parse(text = code)), skips, logical(1)))
  for (code in c("skip('x')", "testthat::skip_if(TRUE)", "if (TRUE) skip('x')",
                 "local({ skip_on_cran() })", "for (i in 1) { skip('x') }")) {
    expect_true(found(code), info = code)
  }
  for (code in c("test_that('a', skip('x'))", "for (i in 1) test_that('a', { skip('x') })",
                 "f <- function() skip('x')", "skipjack_inputs()")) {
    expect_false(found(code), info = code)
  }
  for (file in list.files(reference_helper_dir(), "^test-reference-.*[.][Rr]$",
                          full.names = TRUE)) {
    expect_false(any(vapply(as.list(parse(file, encoding = "UTF-8")), skips, logical(1))),
                 info = basename(file))
  }
})

test_that("the child's library is recognised where paths have backslashes", {
  # normalizePath() on Windows
  harness <- harness_copy()
  library <- withr::local_tempdir()
  dir.create(file.path(library, "opal"))
  harness$normalizePath <- function(path, ...) {
    gsub("/", "\\", base::normalizePath(path, mustWork = FALSE), fixed = TRUE)
  }
  harness$reference_library_problem <- function(path) NULL
  harness$getNamespaceVersion <- function(ns) "0.2.1"
  harness$getNamespaceInfo <- function(ns, which) file.path(library, "opal")
  expect_true(harness$reference_check_child(library))
  expect_true(harness$reference_check_child(harness$normalizePath(library)))
  harness$getNamespaceInfo <- function(ns, which) file.path(dirname(library), "opal")
  expect_error(harness$reference_check_child(library), "The reference child loaded opal 0.2.1",
               fixed = TRUE)
})

test_that("tests that use the reference are in files the CI job runs", {
  files <- list.files(reference_helper_dir(), "^test-.*[.][Rr]$", full.names = TRUE)
  calls <- c("expect_matches_reference", "skip_if_no_reference", "reference_run",
             "reference_values")
  uses <- vapply(files, function(file) {
    any(calls %in% all.names(parse(file, encoding = "UTF-8")))
  }, logical(1))
  expect_true(any(uses))
  # reference.yaml runs the filter "^reference"
  expect_identical(grep("^test-reference-", basename(files[uses]), value = TRUE, invert = TRUE),
                   character())
})

test_that("reference_run() refuses a child that loaded another opal", {
  skip_on_cran()
  skip_if_not_installed("callr")
  # An empty package called opal, version 0.2.0, installed in its own library.
  source_dir <- file.path(withr::local_tempdir(), "opal")
  dir.create(source_dir)
  writeLines(c("Package: opal", "Version: 0.2.0", "Title: Stand-in",
               "Description: Stand-in.", "License: GPL-3", "Author: a",
               "Maintainer: a <a@b.invalid>"), file.path(source_dir, "DESCRIPTION"))
  file.create(file.path(source_dir, "NAMESPACE"))
  library <- withr::local_tempdir()
  # In a child: on Windows install.packages() skips a package that is attached.
  benchmark_child_process(function(package, library) {
    utils::install.packages(package, lib = library, repos = NULL, type = "source", quiet = TRUE)
  }, list(source_dir, library))
  expect_error(reference_run(function() 1, library = library),
               "The reference child loaded opal 0.2.0 from .+, not 0.2.1 from ")
})

# From the specification tests of #307.
test_that("§4 a record with random effects: fixed par, report at last.par", {
  skip_on_cran()
  inputs <- reference_inputs("opaka")
  inputs$random <- "rdev_y"
  obj <- reference_objective(inputs)
  expect_false("rdev_y" %in% names(obj$par))
  r <- reference_record(obj, points = reference_points(obj$par)["perturbed"])
  expect_identical(r$par_names, names(obj$par))
  p <- r$points$perturbed
  expect_identical(length(p$values$gradient), length(obj$par))
  obj$fn(p$par)
  obj$gr(p$par)
  rep <- obj$report(obj$env$last.par)
  expect_equal(as.numeric(p$values$spawning_biomass),
               as.numeric(rep$spawning_biomass_y), tolerance = 1e-8)
  expect_equal(as.numeric(p$values$recruitment),
               as.numeric(rep$number_ysa[, 1, 1]), tolerance = 1e-8)
  expect_equal(as.numeric(p$values$adreport_spawning_biomass),
               as.numeric(p$values$spawning_biomass), tolerance = 1e-10)
  # the random effects are at their mode, not at their starting values
  expect_false(isTRUE(all.equal(obj$env$last.par[names(obj$env$last.par) == "rdev_y"],
                                rep(0, 75), check.attributes = FALSE)))
})
