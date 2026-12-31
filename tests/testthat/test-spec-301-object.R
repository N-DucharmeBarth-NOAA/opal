# Needs part B1 (`301-object`).
# Topic 2: what the object stores, and its identity (design section 4; ENGINE-SPEC R5).

test_that("the object stores the tables and the inputs, each once (section 4, R5)", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  x <- s301_object(cfg)
  expect_identical(x[["config"]], cfg)
  expect_true(all(c("model", "config", "engine_inputs", "parameters", "map", "random", "bounds",
                    "phases", "configuration", "fit", "mcmc", "mcmc_history", "validation",
                    "derived", "provenance", "identity", "build", "control",
                    "makeadfun_args") %in% names(x)))
  # Two copies of one fact could part.
  expect_length(intersect(names(x[["engine_inputs"]]),
                          c("parameters", "map", "random", "bounds", "phases")), 0L)
  expect_true(all(c("events", "removals", "index_records", "settlement", "priors", "constants",
                    "options", "index_obs") %in% names(x[["engine_inputs"]])))
  # ENGINE-SPEC R19: parameters on the estimation scale.
  expect_equal(x[["parameters"]]$log_B0, log(660), tolerance = 1e-12)
  expect_equal(x[["parameters"]]$log_h, log(0.75), tolerance = 1e-12)
})

test_that("each number of the model is in the identity (section 4)", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  target <- s301_target(cfg)
  at <- function(p) which(cfg$parameters$parameter == p)[1]
  edit <- function(f) { x <- cfg; f(x) }
  changed <- list(
    catch = edit(function(x) { x$data$catch$value[3] <- 80.001; x }),
    index = edit(function(x) { x$data$indices$value[1] <- 1.3001; x }),
    sd = edit(function(x) { x$data$indices$sd_log[5] <- 0.41; x }),
    # The last digits count too: a hash of rounded text would miss this one.
    digits = edit(function(x) { x$data$catch$value[3] <- 80 * (1 + 4 * .Machine$double.eps); x }),
    start = edit(function(x) { x$parameters$init[at("B0")] <- 661; x }),
    fixed = edit(function(x) { x$parameters$init[at("steepness")] <- 0.76; x }),
    mortality = edit(function(x) { x$parameters$init[at("natural_mortality")] <- 0.23; x }),
    upper = edit(function(x) { x$parameters$upper[at("B0")] <- 2e6; x }),
    lower = edit(function(x) { x$parameters$lower[at("catchability")] <- 2e-4; x }),
    estimated = edit(function(x) { x$parameters$estimate[at("B0")] <- FALSE; x }),
    prior = s301_lognormal(cfg, "B0", 660, 1),
    prior_sd = s301_lognormal(cfg, "B0", 660, 1.1),
    lambda = weights(cfg, "index", lambda = 0.5),
    setting = setting(cfg, "prior_mapped_only", TRUE),
    random = s301_random(s301_free(cfg, "recruitment_deviation")),
    penalised = s301_free(cfg, "recruitment_deviation"))
  targets <- vapply(changed, s301_target, "")
  for (name in names(targets)) expect_false(targets[[name]] == target, info = name)
  # And no two of them are the same model.
  expect_identical(anyDuplicated(targets), 0L)
})

test_that("what is not the model is not in the identity (section 4, R5)", {
  cfg <- s301_config(estimate = c("B0", "catchability"))
  x <- s301_object(cfg)
  same <- function(y, name) expect_identical(s301_target(y), s301_target(x), info = name)

  phase <- s301_quiet(parameter_values(cfg, "B0", phase = 2))
  same(phase, "the column phase")
  table <- cfg
  row <- cfg$parameters[cfg$parameters$parameter == "B0",
                        c("quantity", "parameter", "version", "target", "group", "index")]
  table$phases <- cbind(phase = 1:2, rbind(row, row), free = c(FALSE, TRUE))
  row.names(table$phases) <- NULL
  same(table, "the table phases")
  origin <- cfg
  origin$parameters$origin <- "user"
  same(origin, "the column origin")

  same(opal_update(x, control = list(iter.max = 7)), "control")
  same(opal_update(x, metadata = list(label = "a name")), "metadata")
  same(opal_update(x, phases = list(log_B0 = 2)), "the object's phases")
  same(s301_object(cfg, control = list(iter.max = 7), metadata = list(label = "b")),
       "control and metadata of opal_obj()")
})

test_that("a table and the object's phases say the same (section 4)", {
  cfg <- s301_quiet(parameter_values(s301_config(estimate = c("B0", "catchability")), "B0",
                                     phase = 2))
  # The table is the default of the object's `phases`: B0 waits, q does not.
  x <- s301_object(cfg)
  expect_equal(as.integer(x[["phases"]]$log_B0), 2L)
  q <- x[["phases"]]$log_cpue_q
  expect_true(is.null(q) || identical(as.integer(q), 1L))
})

test_that("an object that was changed by hand is noticed (section 4)", {
  x <- s301_object(s301_config(estimate = c("B0", "catchability")))
  expect_no_error(validate_opal_obj(x))
  # One element of each part of the identity. The second and third notice a hash that has the
  # tables or the inputs but not both: tables and engine would then tell two stories.
  edits <- list(
    parameters = function(x) { x[["parameters"]]$log_B0 <- log(661); x },
    engine_inputs = function(x) {
      x[["engine_inputs"]]$index_obs[2] <- x[["engine_inputs"]]$index_obs[2] + 1e-9
      x
    },
    constants = function(x) {
      x[["engine_inputs"]]$constants$M[2] <- x[["engine_inputs"]]$constants$M[2] * 1.001
      x
    },
    config = function(x) { x[["config"]]$data$catch$value[1] <- 41; x },
    random = function(x) { x[["random"]] <- "rdev_est"; x })
  for (name in names(edits)) {
    expect_error(s301_quiet(validate_opal_obj(edits[[name]](x))), info = name)
  }
})

test_that("the identity is the same in another session (section 4)", {
  # Under devtools::load_all() the installed package is another one.
  skip_if("pkgload" %in% loadedNamespaces() && pkgload::is_dev_package("opal"))
  cfg <- s301_config(estimate = c("B0", "catchability"))
  x <- s301_object(cfg)
  dir <- withr::local_tempdir()
  saveRDS(cfg, file.path(dir, "cfg.rds"))
  writeLines(c(
    sprintf(".libPaths(%s)", paste(deparse(.libPaths()), collapse = "")),
    sprintf("library(opal, lib.loc = %s)", deparse(dirname(getNamespaceInfo("opal", "path")))),
    # Other digits and another width: a signature made from deparsed text must not follow them.
    "options(digits = 3, width = 60, scipen = 5, keep.source = TRUE)",
    sprintf("cfg <- readRDS(%s)", deparse(file.path(dir, "cfg.rds"))),
    "x <- suppressMessages(suppressWarnings(opal_obj(opal_setup(cfg, engine = 'event_walk'))))",
    sprintf("writeLines(c(x[['identity']]$target, x[['model']]$signature), %s)",
            deparse(file.path(dir, "id.txt")))), file.path(dir, "run.R"))
  system2(file.path(R.home("bin"), "Rscript"),
          c("--no-init-file", shQuote(file.path(dir, "run.R"))),
          stdout = FALSE, stderr = FALSE)
  expect_identical(readLines(file.path(dir, "id.txt")),
                   c(x[["identity"]]$target, x[["model"]]$signature))
})

test_that("the identity does not depend on what was built or fitted before (section 4)", {
  cfg <- s301_config()
  x <- s301_object(cfg)
  built <- s301_quiet(opal_build(x))
  expect_identical(s301_target(built), s301_target(x))
  opal_clear_cache()
  expect_identical(s301_target(cfg), s301_target(x))
})

test_that("the table of outputs is hashed apart (R5, section 4)", {
  cfg <- s301_config()
  x <- s301_object(cfg)
  expect_type(x[["configuration"]]$outputs_id, "character")
  outputs <- cfg
  outputs$outputs$adreport <- outputs$outputs$quantity == "spawning_biomass"
  # opal_setup() runs the default rows only until #303 (README, "Not derived").
  y <- tryCatch(s301_object(outputs), error = identity)
  skip_if(inherits(y, "error"), "other outputs do not set up yet (#303)")
  expect_identical(s301_target(y), s301_target(x))
  expect_false(identical(y[["configuration"]]$outputs_id, x[["configuration"]]$outputs_id))
})
