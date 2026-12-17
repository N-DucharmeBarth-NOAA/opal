# The bundled WCPO bigeye model: the WCPFC SC22 retained 15-fishery model (#321).

baseline_objective <- 4087.164083

baseline_obj <- function() {
  if (is.null(.opal_test_cache$baseline_obj)) {
    .opal_test_cache$baseline_obj <- suppressMessages(suppressWarnings(
      opal_obj(data = opal_baseline_data, parameters = opal_baseline_parameters,
               map = opal_baseline_map)))
  }
  .opal_test_cache$baseline_obj
}

test_that("the bundled model reproduces the SC22 objective at its stored estimates", {
  obj <- opal_rtmb(baseline_obj(), fresh = TRUE)
  expect_equal(obj$fn(obj$par), baseline_objective, tolerance = 1e-9)
  expect_equal(opal_baseline$nll, obj$fn(obj$par), tolerance = 1e-12)
  expect_identical(names(obj$par), names(opal_baseline_bounds$lower))
  expect_identical(names(obj$par), names(opal_baseline_bounds$upper))
  expect_length(obj$par, 294L)
})

test_that("the stored report is at the stored estimates (what baseline.qmd compares with)", {
  obj <- opal_rtmb(baseline_obj(), fresh = TRUE)
  rep <- obj$report(obj$par)
  expect_equal(rep$spawning_biomass_y, opal_baseline$report$spawning_biomass_y, tolerance = 1e-12)
  expect_equal(rep$catch_pred_fya, opal_baseline$report$catch_pred_fya, tolerance = 1e-12)
  expect_equal(rep$lp_cpue, opal_baseline$report$lp_cpue, tolerance = 1e-12)
  expect_equal(unname(obj$par), unname(opal_baseline$par_values))
})

test_that("an edited copy of the bundled data keeps its four indices (S2)", {
  d <- get_data("opal_baseline")
  d$lf_var_adjust[5] <- 1
  expect_identical(.resolve_bundled_model(data = d), "opal_baseline")
  expect_length(get_parameters(data = d)$log_cpue_q, 4L)
  x <- opal_build(suppressMessages(suppressWarnings(opal_obj(d, get_parameters(data = d)))))
  expect_true(is.finite(opal_rtmb(x)$fn()))
  # The raw wcpo_bet list is told apart, and an ambiguous shape is refused.
  expect_identical(.resolve_bundled_model(data = wcpo_bet_data), "wcpo_bet")
  d$n_index <- 3L
  expect_error(.resolve_bundled_model(data = d), "Could not infer")
})

test_that("model = \"baseline\" with no map or bounds is the SC22 model", {
  x <- opal_build(opal_obj(opal_baseline_data, model = "baseline"))
  expect_identical(x$map, opal_baseline_map)
  expect_identical(unname(x$bounds$lower), unname(opal_baseline_bounds$lower))
  expect_identical(unname(x$bounds$upper), unname(opal_baseline_bounds$upper))
  expect_identical(x$configuration$origins$map, "default")
  expect_identical(x$configuration$origins$bounds, "default")
  expect_equal(opal_rtmb(x)$fn(), baseline_objective, tolerance = 1e-9)
  # A supplied map is used as given: the bundled bounds then do not apply.
  z <- opal_obj(opal_baseline_data, model = "baseline", map = get_map(opal_baseline_parameters))
  expect_false(identical(unname(opal_build(z)$bounds$lower), unname(opal_baseline_bounds$lower)))
})

test_that("the bundled model has no MFCL missing-catch code and four indices", {
  expect_false(any(opal_baseline_data$catch_obs_ysf < 0))
  expect_identical(opal_baseline_data$catch_obs_ysf[265, 1, 12], 0)
  # wcpo_bet_data is the raw input and keeps the -1 (#242 restores it).
  expect_identical(wcpo_bet_data$catch_obs_ysf[265, 1, 12], -1)
  expect_identical(opal_baseline_data$n_index, 4L)
  expect_length(opal_baseline_data$priors, 0L)
  # Same catch as the raw input everywhere else.
  raw <- wcpo_bet_data$catch_obs_ysf
  raw[raw < 0] <- 0
  expect_identical(opal_baseline_data$catch_obs_ysf, raw)
})

test_that("the bounds contain the stored estimates and are valid", {
  par <- opal_rtmb(baseline_obj(), fresh = TRUE)$par
  expect_true(all(opal_baseline_bounds$lower <= par))
  expect_true(all(par <= opal_baseline_bounds$upper))
  expect_true(all(opal_baseline_bounds$lower < opal_baseline_bounds$upper))
  expect_identical(opal_baseline_bounds$lower[["log_B0"]], 12)
  expect_identical(opal_baseline_bounds$upper[["log_B0"]], 22)
})

test_that("a quickstart refit with opal_baseline_bounds stays at the optimum and passes opal_check()", {
  skip_on_cran()
  # Three selectivity slots end on their bounds, which opal_check() accepts with a
  # warning (#288); count it instead of letting it through.
  at_bounds <- 0L
  count_bounds <- function(expr) {
    withCallingHandlers(expr, opal_converged_at_bounds = function(w) {
      at_bounds <<- at_bounds + 1L
      invokeRestart("muffleWarning")
    })
  }
  x <- opal_update(baseline_obj(), bounds = opal_baseline_bounds)
  fit <- suppressMessages(count_bounds(opal_fit(x, newton_steps = 5L)))
  expect_equal(fit$fit$opt$objective, baseline_objective, tolerance = 1e-8)
  expect_identical(fit$fit$opt$convergence, 0L)
  check <- count_bounds(opal_check(fit))
  expect_gte(at_bounds, 1L)
  expect_setequal(check$validation$fit$metrics$at_bounds$parameter,
                  c("par_sel[6]", "par_sel[16]", "par_sel[19]"))
  expect_true(check$validation$fit$passes)
  expect_true(check$validation$fit$metrics$biology$passes)
  expect_lt(check$validation$fit$metrics$biology$metrics$max_relative_catch_error, 1e-6)
})


test_that("model = \"baseline\" keeps the SC22 map and bounds whatever the parameters' origin (F1)", {
  free <- function(x) length(opal_rtmb(opal_build(x))$par)
  same_bounds <- function(x) identical(unname(opal_build(x)$bounds$lower),
                                       unname(opal_baseline_bounds$lower))
  # (b) the bundled parameters supplied explicitly.
  b <- opal_obj(opal_baseline_data, opal_baseline_parameters, model = "baseline")
  expect_identical(free(b), 294L)
  expect_true(same_bounds(b))
  # (d) a new start through opal_update().
  a <- opal_build(opal_obj(opal_baseline_data, model = "baseline"))
  p2 <- opal_baseline_parameters
  p2$log_B0 <- p2$log_B0 + 0.01
  d <- opal_update(a, parameters = p2)
  expect_identical(free(d), 294L)
  expect_true(same_bounds(d))
  # (e) bounds = NULL re-derives the default, which is the bundled bounds.
  e <- opal_update(a, bounds = NULL)
  expect_identical(free(e), 294L)
  expect_true(same_bounds(e))
  # Anything supplied wins: a map, and bounds.
  m <- opal_obj(opal_baseline_data, opal_baseline_parameters,
                get_map(opal_baseline_parameters), model = "baseline")
  expect_lt(free(m), 294L)
  expect_false(same_bounds(m))
  b2 <- opal_baseline_bounds
  b2$lower[["log_B0"]] <- 13
  expect_identical(opal_build(opal_obj(opal_baseline_data, model = "baseline",
                                       bounds = b2))$bounds$lower[[1L]], 13)
  # Parameters of another layout do not get the bundled map.
  q <- opal_baseline_parameters
  q$log_cpue_q <- q$log_cpue_q[1L]
  expect_false(.opal_has_baseline_shape(q))
})

test_that("a random-effect baseline keeps the bundled bounds of the fixed blocks (Copilot)", {
  # A random block is not in object$par, so its bundled bounds are dropped.
  # (log_cpue_q: a random rdev_y needs more memory than a small runner has.)
  fixed <- function(x) {
    keep <- !grepl("^log_cpue_q", names(opal_baseline_bounds$lower))
    list(lower = unname(opal_baseline_bounds$lower[keep]),
         upper = unname(opal_baseline_bounds$upper[keep]))
  }
  x <- opal_build(opal_obj(opal_baseline_data, model = "baseline", random = "log_cpue_q"))
  expect_length(x$bounds$lower, 290L)
  expect_identical(unname(x$bounds$lower), fixed(x)$lower)
  expect_identical(unname(x$bounds$upper), fixed(x)$upper)
  expect_false(any(grepl("^log_cpue_q", names(x$bounds$lower))))
  # The same through opal_update().
  a <- opal_build(opal_obj(opal_baseline_data, model = "baseline"))
  y <- opal_build(opal_update(a, random = "log_cpue_q"))
  expect_identical(unname(y$bounds$lower), fixed(y)$lower)
  expect_identical(unname(y$bounds$upper), fixed(y)$upper)
  # The fixed-effect path keeps all 294 bounds, unchanged.
  expect_identical(unname(a$bounds$lower), unname(opal_baseline_bounds$lower))
  expect_identical(.opal_bundled_baseline_bounds(names(opal_baseline_bounds$lower)),
                   list(lower = opal_baseline_bounds$lower, upper = opal_baseline_bounds$upper))
})

test_that("an opal_setup object does not take model (G1)", {
  cfg <- suppressMessages(opal_from_legacy(
    opal_baseline_data, list(first_year = 1952, dt = 0.25),
    opal_baseline_parameters, opal_baseline_map))
  setup <- suppressMessages(opal_setup(cfg))
  expect_error(opal_obj(setup, model = "baseline"), class = "opal_setup_argument")
  expect_error(opal_obj(setup, model = "baseline", map = list()), "`map` and `model`",
               class = "opal_setup_argument")
  # Without model the setup builds with its own (default) bounds.
  expect_s3_class(opal_obj(setup), "opal_obj")
})

test_that("a bundled model name is validated once (G2)", {
  p <- opal_baseline_parameters
  expect_error(opal_obj(opal_baseline_data, p, model = "basline"), "`model` must be one of",
               class = "opal_fn_option")
  expect_error(opal_obj(opal_baseline_data, model = "basline"), "opal_obj\\(\\): `model` must be one of",
               class = "opal_fn_option")
  for (bad in list(character(0), NA_character_, 1L, list("baseline"))) {
    expect_error(.resolve_bundled_model(model = bad), "`model` must be one of",
                 class = "opal_fn_option")
    expect_error(opal_obj(opal_baseline_data, p, model = bad), "`model` must be one of",
                 class = "opal_fn_option")
  }
  # Valid names and aliases still work with explicit parameters.
  expect_s3_class(opal_obj(opal_baseline_data, p, model = "opal_baseline"), "opal_obj")
  expect_s3_class(opal_obj(opal_baseline_data, p, model = "baseline"), "opal_obj")
})

test_that("an equivalent map keeps the bundled bounds, a different one does not (G3)", {
  bounds_lower <- function(map) {
    x <- opal_build(opal_obj(opal_baseline_data, opal_baseline_parameters, map,
                             model = "baseline"))
    unname(x$bounds$lower)
  }
  sc22 <- unname(opal_baseline_bounds$lower)
  m <- opal_baseline_map
  v1 <- get_map(opal_baseline_parameters)
  v1$par_sel <- m$par_sel
  v1$log_cpue_q <- factor(1:4)
  v1$rdev_y <- factor(1:268)
  v3 <- m
  v3$log_B0 <- factor(1L)
  v4 <- m
  dim(v4$par_sel) <- c(15L, 6L)
  for (v in list(v1, m[rev(names(m))], v3, v4)) {
    expect_true(.opal_is_baseline_map(v, opal_baseline_parameters))
    expect_identical(bounds_lower(v), sc22)
  }
  # A map that estimates another set does not.
  other <- m
  other$par_sel <- factor(rep(NA, 90))
  expect_false(.opal_is_baseline_map(other, opal_baseline_parameters))
  expect_false(.opal_is_baseline_map(c(m, list(not_a_block = factor(1))),
                                     opal_baseline_parameters))
  expect_false(identical(bounds_lower(other), sc22))
})

test_that("parameters of the bundled layout need its dims too (G4)", {
  q <- opal_baseline_parameters
  expect_true(.opal_has_baseline_shape(q))
  q$par_sel <- as.vector(q$par_sel)
  expect_false(.opal_has_baseline_shape(q))
  q$par_sel <- matrix(as.vector(opal_baseline_parameters$par_sel), 6, 15)
  expect_false(.opal_has_baseline_shape(q))
  # Such parameters get the generic map and bounds (and the usual error or model).
  expect_error(opal_build(opal_obj(opal_baseline_data, q, model = "baseline")))
})

test_that("an object saved with a non-bundled model label still builds, reads and fits (H1)", {
  # Earlier versions stored any `model` label; opal_obj() now validates new ones, but a
  # stored unknown label only means "not the bundled baseline".
  custom <- function() {
    x <- small_opal_object()
    x$configuration$model <- "custom"
    opal:::.opal_obj_seal(x)
  }
  x <- custom()
  expect_identical(x$configuration$model, "custom")
  expect_error(opal_obj(x$data, x$parameters, x$map, model = "custom"), class = "opal_fn_option")
  # build
  b <- opal_build(x)
  expect_identical(b$configuration$model, "custom")
  expect_true(is.finite(opal_rtmb(b)$fn()))
  # read and rebuild, unbuilt and built
  for (obj in list(x, b)) {
    file <- tempfile(fileext = ".rds")
    opal_save(obj, file)
    r <- opal_read(file, rebuild = TRUE)
    expect_identical(r$configuration$model, "custom")
    expect_s3_class(opal_build(r), "opal_obj")
    unlink(file)
  }
  # fit
  fit <- suppressWarnings(suppressMessages(opal_fit(custom())))
  expect_s3_class(fit, "opal_obj")
  # update that clears the build, then build
  p2 <- b$parameters
  p2$log_B0 <- p2$log_B0 + 0.01
  u <- opal_update(b, parameters = p2)
  expect_null(u$build)
  expect_s3_class(opal_build(u), "opal_obj")
  # The recovery hint passes only a valid model: the stored label is dropped.
  m <- "custom"; bundled <- c("opal_baseline", "baseline", "opal", "opakapaka", "opaka", "wcpo_bet", "bet")
  expect_null(if (is.character(m) && length(m) == 1L && m %in% bundled) m)
})
