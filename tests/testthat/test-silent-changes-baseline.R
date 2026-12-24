# The bundled WCPO bigeye map and bounds with another parameter layout (#379).
# Two tests build the model; the other layouts test the message function.

kmult <- function() {
  data <- opal_baseline_data
  data$k_mult_ages <- c(2L, 3L)
  list(data = data,
       parameters = spec379_quiet(get_parameters(data = data, model = "opal_baseline")))
}

# The message for `parameters`, as opal_build() raises it.
said <- function(parameters, map = get_map(parameters), supplied = c(map = FALSE, bounds = FALSE),
                 default_parameters = FALSE, given = character()) {
  spec379_capture(opal:::.opal_message_bundled_unused(parameters, map, supplied,
                                                      default_parameters, given),
                  "obj_bundled_map_unused")$text
}

# The object of the printed call, not built.
printed <- function(text, ...) {
  call <- spec379_calls(text, start = "opal_obj(")
  call <- call[grepl("opal_baseline_map", call)]
  expect_length(call, 1L)
  env <- list2env(list(...), parent = globalenv())
  spec379_quiet(eval(parse(text = call), env))
}

test_that("another layout says the map is not used, and the printed call keeps it", {
  skip_on_cran()
  case <- kmult()
  out <- spec379_capture(opal_build(opal_obj(case$data, case$parameters, model = "baseline")),
                         "obj_bundled_map_unused")
  expect_identical(out$n, 1L)
  expect_match(out$text, "log_k_mult added", fixed = TRUE)
  expect_match(out$text, "map and bounds")
  x <- printed(out$text, data = case$data, parameters = case$parameters)
  # The bundled selectivity values, and the added parameters fixed.
  expect_identical(nlevels(x$map$par_sel), 21L)
  expect_length(x$map$log_k_mult, 2)
  expect_true(all(is.na(x$map$log_k_mult)))
  # The whole bundled map, as the parameters have no block it lacks.
  expect_no_match(out$text, "opal_baseline_map[", fixed = TRUE)
  # With map and bounds both supplied there is nothing to say.
  both <- spec379_capture(
    opal_build(opal_obj(case$data, case$parameters, map = get_map(case$parameters),
                        bounds = out$value$bounds, model = "baseline")),
    "obj_bundled_map_unused")
  expect_identical(both$n, 0L)
})

test_that("the bundled layout takes the bundled map", {
  expect_true(opal:::.opal_baseline_model_p("opal_baseline", opal_baseline_parameters))
  expect_false(opal:::.opal_baseline_model_p("opal_baseline", kmult()$parameters))
})

test_that("Richards and SD growth with default parameters: the call runs", {
  for (option in list(list(growth_model = "richards"), list(growth_sd_model = "sd"))) {
    data <- opal_baseline_data
    data[names(option)] <- option
    parameters <- spec379_quiet(get_parameters(data, "baseline"))
    added <- setdiff(names(parameters), names(opal_baseline_parameters))
    text <- said(parameters, default_parameters = TRUE)
    for (name in added) expect_match(text, name, fixed = TRUE)
    expect_match(text, "map and bounds")
    x <- printed(text, data = data)
    expect_identical(nlevels(x$map$par_sel), 21L)
    checked <- intersect(added, c("richards_b", "log_SD1"))
    expect_length(checked, 1L)
    expect_true(all(checked %in% names(x$map)))
    expect_true(all(is.na(unlist(x$map[checked]))))
  }
})

test_that("only what was not supplied is named, and other arguments are listed", {
  parameters <- kmult()$parameters
  text <- said(parameters, supplied = c(map = TRUE, bounds = FALSE))
  expect_match(text, "so the bounds comes? from get_bounds")
  expect_no_match(text, "To keep")
  text <- said(parameters, supplied = c(map = FALSE, bounds = TRUE),
               given = c("random", "phases"))
  expect_match(text, "so the map comes from get_map")
  expect_match(text, "also give your `random`, `phases` and `bounds`", fixed = TRUE)
  expect_match(text, "`bounds` must match this map", fixed = TRUE)
})

test_that("the selectivity count is the map's, also when par_sel is random", {
  parameters <- kmult()$parameters
  map <- get_map(parameters)
  free <- rep(NA_integer_, length(parameters$par_sel))
  free[1:2] <- 1:2
  map$par_sel <- factor(free)
  expect_match(said(parameters, map = map), "2 selectivity values are estimated", fixed = TRUE)
})

test_that("no call is printed when a shared block has another size", {
  parameters <- kmult()$parameters
  parameters$log_cpue_q <- c(parameters$log_cpue_q, 0)
  expect_no_match(said(parameters), "To keep")
})

test_that("without a bundled block, the printed call takes only the map's blocks it has", {
  parameters <- opal_baseline_parameters
  parameters$log_wf_tau <- NULL
  x <- printed(said(parameters), data = opal_baseline_data, parameters = parameters)
  expect_true(all(names(x$map) %in% names(parameters)))
})
