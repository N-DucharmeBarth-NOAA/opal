# Needs part B1 (`301-object`); the tests with a fit need B2 (`301-fits`).
# Topic 9: opal_save() and opal_read() (design section 4, "Reading").

s301_file <- function(env = parent.frame()) {
  withr::local_tempfile(fileext = ".rds", .local_envir = env)
}

test_that("an object that was never fitted comes back whole", {
  x <- s301_object(s301_config(estimate = c("B0", "catchability")))
  file <- s301_file()
  opal_save(x, file)
  y <- opal_read(file)
  expect_s3_class(y, "opal_obj")
  expect_identical(y[["identity"]]$target, x[["identity"]]$target)
  for (name in c("config", "engine_inputs", "parameters", "map", "random", "bounds", "phases",
                 "model")) {
    expect_identical(y[[name]], x[[name]], info = name)
  }
  # The data are in the tables, not in a list of 0.2.0.
  expect_null(y[["data"]])
})

test_that("a fit comes back with its values, and is rebuilt to them", {
  fit <- s301_fit(s301_config())
  file <- s301_file()
  opal_save(fit, file)
  opal_clear_cache()
  y <- s301_quiet(opal_read(file, rebuild = TRUE))
  expect_identical(y$fit$opt, fit$fit$opt)
  by_hand <- s301_q_by_hand(s301_walk()$V, c(1.3, 1.1, 0.9, 0.8, 1), c(0.1, 0.2, 0.2, 0.1, 0.4))
  # Away from the stored optimum too: a quadratic with precision 256.25.
  r <- opal_rtmb(y, fresh = TRUE)
  expect_within(as.numeric(r$fn(by_hand$log_q + 0.1)), by_hand$index + 256.25 * 0.01 / 2,
                tolerance = 1e-9)
  expect_equal(opal_report(y)$objective_terms, opal_report(fit)$objective_terms,
               tolerance = 1e-12)
})

test_that("a file whose table was changed is noticed", {
  x <- s301_object(s301_config(estimate = c("B0", "catchability")))
  file <- s301_file()
  opal_save(x, file)
  # In the file: the checksum of the payload.
  content <- readRDS(file)
  content$object[["config"]]$data$catch$value[1] <- 41
  saveRDS(content, file)
  expect_error(opal_read(file), "Invalid or modified Opal file")
  # In the object, before it is saved. The checksum would be right, the identity is not. The
  # second edit is in a column that the engine reads through `engine_inputs` only.
  edits <- list(
    catch = function(x) { x[["config"]]$data$catch$value[1] <- 41; x },
    prior = function(x) { x[["config"]]$parameters$prior_par2[1] <- 3; x },
    inputs = function(x) {
      x[["engine_inputs"]]$removals$catch[1] <- 41
      x
    })
  for (name in names(edits)) {
    path <- s301_file()
    expect_error({
      opal_save(edits[[name]](x), path)
      opal_read(path)
    }, "was modified directly", info = name)
  }
})

test_that("a changed phase does not make a file unreadable (R5)", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  cfg <- s301_quiet(parameter_values(cfg, "B0", phase = 2))
  x <- s301_object(cfg)
  file <- s301_file()
  opal_save(x, file)
  expect_identical(opal_read(file)[["config"]], cfg)
})

test_that("opal_read(rebuild = TRUE) names a failed inner optimisation (section 4)", {
  # An SD of 1e-200, whose square is 0: no value of the random deviations has a finite density.
  cfg <- s301_config(sd = 1e-200, rec_lambda = 1, estimate = c("catchability",
                                                               "recruitment_deviation"))
  x <- s301_object(s301_random(cfg))
  file <- s301_file()
  opal_save(x, file)
  expect_no_error(opal_read(file))
  opal_clear_cache()
  error <- expect_error(s301_quiet(opal_read(file, rebuild = TRUE)),
                        class = "opal_read_inner_failed")
  expect_match(conditionMessage(error), "inner optimi[sz]ation", ignore.case = TRUE)
  # A changed file is another cause, and has another class.
  content <- readRDS(file)
  content$object[["parameters"]]$log_B0 <- 3
  saveRDS(content, file)
  other <- expect_error(s301_quiet(opal_read(file, rebuild = TRUE)),
                        "Invalid or modified Opal file")
  expect_false(inherits(other, "opal_read_inner_failed"))
})
