# The bundled WCPO bigeye model: the WCPFC SC22 retained 15-fishery model (#321).
# Shared fixtures (cached builds) are in helper-opal-baseline.R. Tests of the
# decisions the build makes (map, shape, bounds) call the decision helpers directly;
# a few real builds show that they match what RTMB builds.

test_that("the bundled model reproduces the SC22 objective at its stored estimates", {
  # The default-path build (also what model = "baseline" tests below use).
  obj <- baseline_runtime()
  expect_equal(obj$fn(obj$par), baseline_objective, tolerance = 1e-9)
  expect_equal(opal_baseline$nll, obj$fn(obj$par), tolerance = 1e-12)
  expect_identical(names(obj$par), names(opal_baseline_bounds$lower))
  expect_identical(names(obj$par), names(opal_baseline_bounds$upper))
  expect_length(obj$par, 294L)
  # The explicit-lists path is the same model: same layout, same objective.
  x <- baseline_obj()
  expect_identical(x$parameters, baseline_built()$parameters)
  expect_identical(x$map, baseline_built()$map)
})

test_that("the stored report is at the stored estimates (what baseline.qmd compares with)", {
  obj <- baseline_runtime()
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
  # A fresh build: the data differ from the cached runtime's.
  x <- opal_build(suppressMessages(suppressWarnings(opal_obj(d, get_parameters(data = d)))))
  expect_true(is.finite(opal_rtmb(x)$fn()))
  # The raw wcpo_bet list is told apart, and an ambiguous shape is refused.
  expect_identical(.resolve_bundled_model(data = wcpo_bet_data), "wcpo_bet")
  d$n_index <- 3L
  expect_error(.resolve_bundled_model(data = d), "Could not infer")
})

test_that("model = \"baseline\" with no map or bounds is the SC22 model", {
  x <- baseline_built()
  expect_identical(x$map, opal_baseline_map)
  expect_identical(unname(x$bounds$lower), unname(opal_baseline_bounds$lower))
  expect_identical(unname(x$bounds$upper), unname(opal_baseline_bounds$upper))
  expect_identical(x$configuration$origins$map, "default")
  expect_identical(x$configuration$origins$bounds, "default")
  # A supplied map is used as given: the bundled bounds then do not apply (the
  # decision helper, as tested below, says the map is not the bundled one).
  expect_false(.opal_is_baseline_map(get_map(opal_baseline_parameters), opal_baseline_parameters))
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
  par <- baseline_runtime()$par
  expect_true(all(opal_baseline_bounds$lower <= par))
  expect_true(all(par <= opal_baseline_bounds$upper))
  expect_true(all(opal_baseline_bounds$lower < opal_baseline_bounds$upper))
  expect_identical(opal_baseline_bounds$lower[["log_B0"]], 12)
  expect_identical(opal_baseline_bounds$upper[["log_B0"]], 22)
})

test_that("a quickstart refit with opal_baseline_bounds stays at the optimum and passes opal_check()", {
  skip_on_cran()
  skip_unless_extended()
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


test_that("the bundled defaults follow the model, whatever the parameters' origin (F1)", {
  # The decision helpers, called directly (no build).
  p <- opal_baseline_parameters
  expect_true(.opal_baseline_model_p("baseline", p))        # (b) bundled parameters supplied
  expect_true(.opal_baseline_model_p("opal_baseline", p))
  expect_true(.opal_baseline_model_p("opal", p))
  expect_false(.opal_baseline_model_p(NULL, p))
  expect_false(.opal_baseline_model_p("custom", p))          # a stored label from elsewhere
  expect_false(.opal_baseline_model_p("opakapaka", p))
  q <- p
  q$log_cpue_q <- q$log_cpue_q[1L]                          # another layout: no bundled map
  expect_false(.opal_baseline_model_p("baseline", q))
  # Anything supplied wins: the generic map is not the bundled one (no bundled bounds).
  expect_true(.opal_is_baseline_map(opal_baseline_map, p))
  expect_false(.opal_is_baseline_map(get_map(p), p))
  # (d) A new start through opal_update() clears the map and bounds, which resolve
  # again at the build to the bundled ones; (e) bounds = NULL keeps the map and
  # re-derives the bounds. One real build for (d): a fresh object, not the cache.
  a <- baseline_built()
  p2 <- opal_baseline_parameters
  p2$log_B0 <- p2$log_B0 + 0.01
  d <- opal_update(a, parameters = p2)
  expect_null(d$map)
  expect_null(d$bounds)
  expect_identical(d$configuration$model, "baseline")
  e <- opal_update(a, bounds = NULL)
  expect_null(e$bounds)
  expect_identical(e$map, a$map)
  expect_true(.opal_is_baseline_map(e$map, e$parameters))
  db <- opal_build(d)
  expect_length(opal_rtmb(db)$par, 294L)
  expect_identical(unname(db$bounds$lower), unname(opal_baseline_bounds$lower))
  # Supplied bounds win at the build (not just as stored): a build of the cached
  # object with new bounds keeps them.
  b2 <- opal_baseline_bounds
  b2$lower[["log_B0"]] <- 13
  sb <- opal_build(opal_update(a, bounds = b2))
  expect_identical(sb$bounds$lower[[1L]], 13)
  expect_identical(sb$configuration$origins$bounds, "supplied")
})

test_that("a random-effect baseline keeps the bundled bounds of the fixed blocks (Copilot)", {
  # The subset helper, directly: a random block is not in object$par.
  all_names <- names(opal_baseline_bounds$lower)
  for (random in c("log_cpue_q", "rdev_y", "log_B0")) {
    kept <- all_names[all_names != random]
    sub <- .opal_bundled_baseline_bounds(unique(kept))
    keep <- all_names != random
    expect_identical(sub$lower, opal_baseline_bounds$lower[keep])
    expect_identical(sub$upper, opal_baseline_bounds$upper[keep])
    expect_false(random %in% names(sub$lower))
  }
  # The fixed-effect path keeps all 294, unchanged.
  expect_identical(.opal_bundled_baseline_bounds(all_names),
                   list(lower = opal_baseline_bounds$lower, upper = opal_baseline_bounds$upper))
  # One real build with a random block (log_cpue_q: a random rdev_y needs more
  # memory than a small runner has); a random-effect runtime is its own build.
  x <- opal_build(opal_obj(opal_baseline_data, model = "baseline", random = "log_cpue_q"))
  expect_length(x$bounds$lower, 290L)
  keep <- !grepl("^log_cpue_q", names(opal_baseline_bounds$lower))
  expect_identical(unname(x$bounds$lower), unname(opal_baseline_bounds$lower[keep]))
  expect_identical(unname(x$bounds$upper), unname(opal_baseline_bounds$upper[keep]))
  expect_false(any(grepl("^log_cpue_q", names(x$bounds$lower))))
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
  m <- opal_baseline_map
  p <- opal_baseline_parameters
  v1 <- get_map(p)
  v1$par_sel <- m$par_sel
  v1$log_cpue_q <- factor(1:4)
  v1$rdev_y <- factor(1:268)
  v3 <- m
  v3$log_B0 <- factor(1L)
  v4 <- m
  dim(v4$par_sel) <- c(15L, 6L)
  # The helper recognises every equivalent variant ...
  for (v in list(m, v1, m[rev(names(m))], v3, v4)) expect_true(.opal_is_baseline_map(v, p))
  # ... and not a map that estimates another set, or has another block.
  other <- m
  other$par_sel <- factor(rep(NA, 90))
  expect_false(.opal_is_baseline_map(other, p))
  expect_false(.opal_is_baseline_map(c(m, list(not_a_block = factor(1))), p))
  expect_false(.opal_is_baseline_map(get_map(p), p))
  # A map that estimates a different par_sel set (one extra slot) is not the bundled
  # one: end to end it has 295 active parameters and the get_bounds() defaults, not
  # the SC22 bounds (which would not even fit its layout).
  lab <- as.character(m$par_sel)
  lab[which(is.na(m$par_sel))[1L]] <- "22"
  extra <- m
  extra$par_sel <- factor(lab, levels = as.character(1:22))
  expect_false(.opal_is_baseline_map(extra, p))
  y <- opal_build(opal_obj(opal_baseline_data, p, extra, model = "baseline"))
  expect_length(opal_rtmb(y)$par, 295L)
  expect_true(all(y$bounds$lower[grepl("^par_sel", names(y$bounds$lower))] == -7))
  expect_identical(unname(y$bounds$lower[["log_B0"]]), 0)
  expect_identical(y$configuration$origins$bounds, "default")
  # End to end for one variant (get_map() plus the bundled par_sel): the same 294
  # active parameters and the SC22 bounds, so the helper matches what RTMB builds.
  x <- opal_build(opal_obj(opal_baseline_data, p, v1, model = "baseline"))
  expect_length(opal_rtmb(x)$par, 294L)
  expect_identical(unname(x$bounds$lower), unname(opal_baseline_bounds$lower))
  expect_identical(unname(x$bounds$upper), unname(opal_baseline_bounds$upper))
})

test_that("parameters of the bundled layout need its dims too (G4)", {
  q <- opal_baseline_parameters
  expect_true(.opal_has_baseline_shape(q))
  q$par_sel <- as.vector(q$par_sel)
  expect_false(.opal_has_baseline_shape(q))
  expect_false(.opal_baseline_model_p("baseline", q))
  q$par_sel <- matrix(as.vector(opal_baseline_parameters$par_sel), 6, 15)
  expect_false(.opal_has_baseline_shape(q))
  expect_false(.opal_baseline_model_p("baseline", q))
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
