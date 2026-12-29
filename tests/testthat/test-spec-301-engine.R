# Needs part B1 (`301-object`); the last test needs B2.
# Topic 1: two engines side by side (design section 3; ENGINE-SPEC R2, R3).

test_that("opal_setup() takes the two engines, and 0.2.0 is the default (section 3)", {
  cfg <- s301_config()
  plain <- s301_quiet(opal_setup(cfg))
  # Notices a default that changed with #301, and a "0.2.0" that is not today's object.
  expect_identical(plain$engine, "0.2.0")
  expect_identical(s301_setup(cfg, "0.2.0"), plain)
  expect_true("inputs" %in% names(plain))
  expect_false(is.null(plain[["inputs"]]))
  expect_null(plain[["engine_inputs"]])

  new <- s301_setup(cfg, "event_walk")
  expect_identical(new$engine, "event_walk")
  # An `inputs` that is there but NULL would be read as "0.2.0 cannot build it".
  expect_false("inputs" %in% names(new))
  expect_type(new[["engine_inputs"]], "list")
  expect_identical(new$config, cfg)
})

test_that("opal_setup() refuses another engine by its class (section 3)", {
  cfg <- s301_config()
  # "event" and "0.2" notice partial matching.
  for (engine in list("0.2.1", "event", "0.2", "Event_walk", "", NA_character_, 1, TRUE,
                      character())) {
    expect_error(s301_setup(cfg, engine), class = "opal_setup_argument",
                 info = paste(deparse(engine), collapse = ""))
  }
})

test_that("the engine inputs are those of the configuration (ENGINE-SPEC section 3)", {
  e <- s301_setup(s301_config())$engine_inputs
  # By hand: M = -log(S), catch in numbers, one removal and one index row per step.
  expect_equal(e$removals$catch, c(40, 60, 80, 60, 20), tolerance = 1e-12)
  expect_equal(nrow(e$index_records), 5L)
  expect_equal(e$index_obs, log(c(1.3, 1.1, 0.9, 0.8, 1)), tolerance = 1e-12)
  expect_equal(e$options$n_age, 3L)
  # Default preset: a fleet without a row has no initial F (R23), so there is no row for it.
  expect_equal(nrow(e$initial_removals), 0L)
})

test_that("an object says which contract it has, and both print their engine (R2, section 3)", {
  cfg <- s301_config()
  old <- s301_object(cfg, engine = "0.2.0")
  new <- s301_object(cfg)
  expect_s3_class(new, "opal_obj")
  expect_identical(old[["model"]]$scientific_version, "opal_model_contract_v6")
  expect_identical(old[["model"]]$name, "opal_model")
  expect_identical(new[["model"]]$scientific_version, "opal_model_contract_v7")
  expect_identical(new[["model"]]$name, "opal_engine")
  expect_null(new[["data"]])
  expect_null(old[["config"]])
  expect_null(old[["engine_inputs"]])
  shown <- function(x) paste(utils::capture.output(print(x)), collapse = "\n")
  for (engine in c("0.2.0", "event_walk")) {
    x <- if (engine == "0.2.0") old else new
    for (y in list(s301_setup(cfg, engine), x, summary(x))) {
      expect_match(shown(y), engine, fixed = TRUE, info = paste(engine, class(y)[1]))
    }
  }
  # The new object does not claim the old engine.
  expect_no_match(shown(new), "0.2.0 engine", fixed = TRUE)
})

test_that("a model that 0.2.0 cannot run says how to run it, and runs (section 3)", {
  cfg <- s301_no_grid(s301_config())
  said <- s301_said(setup <- opal_setup(cfg), "setup_new_engine_only")
  expect_length(said, 1L)
  expect_match(said, "event_walk", fixed = TRUE)
  expect_match(said, "engine", fixed = TRUE)
  # The engine is never changed silently.
  expect_identical(setup$engine, "0.2.0")
  error <- expect_error(s301_quiet(opal_obj(setup)), class = "opal_setup_inputs_unavailable")
  expect_match(conditionMessage(error), "event_walk", fixed = TRUE)

  expect_length(s301_said(new <- opal_setup(cfg, engine = "event_walk"),
                          "setup_new_engine_only"), 0L)
  x <- s301_quiet(opal_build(s301_quiet(opal_obj(new))))
  # Nothing is at length, so the objective is that of the hand model.
  by_hand <- s301_joint(rec_lambda = 0)(list(log_B0 = log(660), log_cpue_q = 0,
                                             rdev_y = rep(0, 5)))
  expect_equal(as.numeric(opal_rtmb(x)$fn(0)), by_hand, tolerance = 1e-9)
})

test_that("a new object does not disturb an old one, in either order (section 3)", {
  cfg <- s301_config()
  value <- function(x) {
    x <- s301_quiet(opal_build(x))
    as.numeric(opal_rtmb(x)$fn(0.3))
  }
  old <- s301_object(cfg, engine = "0.2.0")
  new <- s301_object(cfg)
  first <- value(old)
  by_hand <- s301_joint(rec_lambda = 0)(list(log_B0 = log(660), log_cpue_q = 0.3,
                                             rdev_y = rep(0, 5)))
  # Notices one runtime cache key for both, and a runtime of the wrong engine.
  expect_equal(value(new), by_hand, tolerance = 1e-9)
  expect_identical(value(old), first)
  expect_false(identical(s301_target(old), s301_target(new)))
})

test_that("arguments that come from the configuration stay refused (CONFIG-SPEC 9.4)", {
  setup <- s301_setup(s301_config())
  expect_error(opal_obj(setup, parameters = list(log_B0 = 1)), class = "opal_setup_argument")
  expect_error(opal_obj(setup, map = list()), class = "opal_setup_argument")
  expect_error(opal_obj(setup, bounds = NULL), class = "opal_setup_argument")
  expect_error(opal_obj(setup, phases = list()), class = "opal_setup_argument")
})
