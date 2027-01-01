# The option opal.save_memory (#411): TMB's compression of the Hessian of random effects on the
# new engine, on by default. A choice of computing, not of the model.

memory_model <- function() {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"), rec_lambda = 1)
  s301_object(s301_random(s301_lognormal(cfg, "B0", 800, 0.5)))
}

compression <- function() TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress

# The compression that was on when each Hessian was taped in `code`: at the first request for an
# object, since later ones find it.
taped_with <- function(code) {
  seen <- numeric()
  taped <- list()
  tape <- .opal_runtime_tape_hessian
  local_mocked_bindings(.opal_runtime_tape_hessian = function(object) {
    if (!any(vapply(taped, identical, NA, object$env))) {
      taped <<- c(taped, object$env)
      seen <<- c(seen, compression())
    }
    tape(object)
  })
  force(code)
  seen
}

test_that("the option decides the compression while the Hessian is taped, whatever TMB's says", {
  own <- compression()
  withr::defer(TMB::config(tmbad.sparse_hessian_compress = own, DLL = "RTMB"))
  x <- memory_model()
  for (tmb in 0:1) {
    TMB::config(tmbad.sparse_hessian_compress = tmb, DLL = "RTMB")
    before <- TMB::config(DLL = "RTMB")
    for (save in list(NULL, TRUE, FALSE)) {
      withr::local_options(opal.save_memory = save)
      seen <- taped_with(opal_rtmb(x, fresh = TRUE))
      expect_gt(length(seen), 0L)
      expect_true(all(seen == !isFALSE(save)))
      expect_identical(TMB::config(DLL = "RTMB"), before)
    }
  }
  withr::local_options(opal.save_memory = FALSE)
  expect_error(.opal_with_tape_settings(stop("taping")), "taping")
  expect_identical(TMB::config(DLL = "RTMB"), before)
})

test_that("every way to a runtime follows the option: fit, phases, starts, profile, reading (#411)", {
  x <- memory_model()
  phased <- x$config
  first <- phased$parameters$parameter == "catchability"
  phased$parameters$phase[first] <- 1L
  phased$parameters$phase[phased$parameters$estimate & !first] <- 2L
  phased <- s301_object(phased)
  expect_length(phased$phases, 2L)
  file <- withr::local_tempfile(fileext = ".rds")
  for (save in c(TRUE, FALSE)) {
    withr::local_options(opal.save_memory = save)
    opal_clear_cache()
    # `code` tapes at least one Hessian, and each as the option says.
    follows <- function(code, info) {
      seen <- taped_with(s301_quiet(code))
      expect_gt(length(seen), 0L)
      expect_true(all(seen == save), info = paste(info, save))
    }
    follows(fit <- s301_fit(x, newton_steps = 0L), "fit")
    follows(s301_fit(phased, newton_steps = 0L), "phases")
    follows(opal_multistart(fit, opal_jitter(fit, n = 2, seed = 1)), "starts")
    follows(opal_profile(fit, "B0", c(600, 800)), "profile")
    follows(opal_check(fit), "check")
    s301_quiet(opal_save(fit, file, overwrite = TRUE))
    opal_clear_cache()
    follows(opal_read(file, rebuild = TRUE), "reading")
  }
})

test_that("both ways give the same objective, gradient and fit", {
  x <- memory_model()
  run <- function(save) {
    withr::local_options(opal.save_memory = save)
    opal_clear_cache()
    obj <- opal_rtmb(x, fresh = TRUE)
    p <- obj$par + 0.05
    fit <- s301_fit(x)
    list(value = as.numeric(obj$fn(p)), gradient = as.numeric(obj$gr(p)), fit = fit)
  }
  with <- run(TRUE)
  without <- run(FALSE)
  expect_equal(with$value, without$value, tolerance = 1e-12)
  expect_equal(with$gradient, without$gradient, tolerance = 1e-9)
  expect_equal(with$fit$fit$opt$par, without$fit$fit$opt$par, tolerance = 1e-6)
  expect_equal(with$fit$fit$opt$objective, without$fit$fit$opt$objective, tolerance = 1e-10)
  # The standard errors, of the estimates and of the reported quantities (residuals: #312).
  errors <- function(run, save) {
    withr::local_options(opal.save_memory = save)
    opal_clear_cache()
    seen <- taped_with(fit <- s301_quiet(opal_update(run$fit, outputs = run$fit$config$outputs)))
    expect_gt(length(seen), 0L)
    expect_true(all(seen == save))
    list(estimates = s301_quiet(opal_estimates(fit))$se,
         outputs = opal_derived(fit, "outputs")$se)
  }
  se_with <- errors(with, TRUE)
  se_without <- errors(without, FALSE)
  expect_length(se_with$estimates, 7L)
  expect_true(all(is.finite(se_with$estimates)))
  expect_gt(sum(is.finite(se_with$outputs)), 5L)
  expect_equal(se_with, se_without, tolerance = 1e-5)
  # No object knows of it.
  expect_identical(with$fit$identity$target, without$fit$identity$target)
  expect_identical(names(with$fit), names(without$fit))
  expect_identical(with$fit$control, without$fit$control)
})

test_that("a runtime that the session keeps is not used under the other value", {
  opal_clear_cache()
  withr::defer(opal_clear_cache())
  x <- s301_quiet(opal_build(memory_model()))
  kept <- opal_rtmb(x)
  expect_identical(opal_rtmb(x)$env, kept$env)
  off <- withr::with_options(list(opal.save_memory = FALSE), {
    expect_identical(taped_with(other <- opal_rtmb(x)), 0)
    expect_identical(opal_rtmb(x)$env, other$env)
    other
  })
  expect_false(identical(off$env, kept$env))
  expect_identical(opal_rtmb(x)$env, kept$env)
  # Without random effects there is nothing to compress, and one runtime.
  fixed <- s301_object(s301_config())
  id <- .opal_obj_runtime_id(fixed)
  withr::with_options(list(opal.save_memory = FALSE),
                      expect_identical(.opal_obj_runtime_id(fixed), id))
})

test_that("the checkpoints of a grid are the same with and without it", {
  cfg <- memory_model()$config
  fit <- s301_fit(memory_model(), newton_steps = 0L)
  folder <- withr::local_tempdir()
  grid <- function() s301_quiet(opal_grid(fit, list(a = cfg), directory = folder))
  first <- grid()
  expect_false(first$summary$reused)
  files <- list.files(folder)
  expect_gt(length(files), 0L)
  withr::local_options(opal.save_memory = FALSE)
  opal_clear_cache()
  expect_length(taped_with(again <- grid()), 0L)
  expect_true(again$summary$reused)
  expect_true(is.na(again$summary$error))
  expect_identical(list.files(folder), files)
})

test_that("chains get the value of the session that starts them", {
  f <- withr::with_options(list(opal.save_memory = FALSE), .opal_in_tape_settings(compression))
  expect_identical(as.numeric(f()), 0)
  withr::local_options(opal.save_memory = FALSE)
  g <- withr::with_options(list(opal.save_memory = TRUE), .opal_in_tape_settings(compression))
  expect_identical(as.numeric(g()), 1)
  # What the sampler gets, as another process finds it: the tapes are gone, and the first value
  # makes them again under the settings of opal.
  withr::local_options(opal.save_memory = TRUE)
  x <- memory_model()
  other <- compression()
  withr::defer(TMB::config(tmbad.sparse_hessian_compress = other, DLL = "RTMB"))
  for (save in c(TRUE, FALSE)) {
    withr::local_options(opal.save_memory = save)
    object <- opal_rtmb(x, fresh = TRUE)
    run <- .opal_laplace_run(x, object, list(laplace = TRUE, metric = "unit",
                                             skip_optimization = TRUE))
    sent <- unserialize(serialize(run$obj, NULL))
    TMB::config(tmbad.sparse_hessian_compress = as.integer(!save), DLL = "RTMB")
    withr::local_options(opal.save_memory = !save)
    seen <- numeric()
    hessian <- getFromNamespace("sparseHessianFun", "TMB")
    with_mocked_bindings({
      value <- sent$fn(object$par)
    }, sparseHessianFun = function(...) {
      seen <<- c(seen, compression())
      hessian(...)
    }, .package = "TMB")
    expect_equal(as.numeric(value), as.numeric(object$fn(object$par)), tolerance = 1e-8)
    expect_gt(length(seen), 0L)
    expect_true(all(seen == save))
  }
  # In a process of its own, which does not have the option of this session.
  withr::local_options(opal.save_memory = FALSE)
  skip_if_not_installed("callr")
  installed <- tryCatch(.opal_check_installed(2), error = function(e) FALSE)
  skip_if(identical(installed, FALSE), "The loaded opal is not the installed one.")
  inside <- function(f) callr::r(function(f) {
    loadNamespace("opal")
    c(option = is.null(getOption("opal.save_memory")), compress = f())
  }, list(f), libpath = .libPaths())
  now <- function() TMB::config(DLL = "RTMB")$tmbad.sparse_hessian_compress
  environment(now) <- globalenv()
  expect_equal(inside(.opal_in_tape_settings(now)), c(option = 1, compress = 0))
  expect_equal(inside(withr::with_options(list(opal.save_memory = TRUE), .opal_in_tape_settings(now))),
               c(option = 1, compress = 1))
})

test_that("the memory that a fit needs is said when it is large", {
  said_before <- .opal_cache_state$memory_said
  withr::defer(.opal_cache_state$memory_said <- said_before)
  .opal_cache_state$memory_said <- 0
  x <- memory_model()
  obj <- opal_rtmb(x, fresh = TRUE)
  # 5 deviations of a small model: far below 4 GB.
  expect_no_message(.opal_message_memory(obj))
  expect_identical(formals(.opal_message_memory)$limit, 4)
  operations <- nrow(RTMB::GetTape(obj)$data.frame())
  # For a fit, three times that of the Hessian.
  gb <- 3 * 250 * operations * 5 / 1e9
  withr::local_options(opal.runtime_cache_size = 3)
  said <- expect_message(.opal_message_memory(obj, limit = 0), class = "opal_memory_estimate")
  expect_match(conditionMessage(said), sprintf(
    "with its 5 random effects a fit of this model will need about %s GB of memory",
    format(signif(gb, 2))), fixed = TRUE)
  expect_match(conditionMessage(said), "more, since the session keeps up to 3 built models. Each",
               fixed = TRUE)
  # Once in a session, and again for a model that needs over a tenth more than was said.
  expect_no_message(.opal_message_memory(obj, limit = 0))
  expect_equal(.opal_cache_state$memory_said, gb)
  .opal_cache_state$memory_said <- gb / 1.09
  expect_no_message(.opal_message_memory(obj, limit = 0))
  .opal_cache_state$memory_said <- gb / 1.11
  expect_message(.opal_message_memory(obj, limit = 0), class = "opal_memory_estimate")
  # A wrong limit of the cache is an error, after which the message still comes.
  .opal_cache_state$memory_said <- 0
  withr::with_options(list(opal.runtime_cache_size = -1),
                      expect_error(.opal_message_memory(obj, limit = 0), "runtime_cache_size"))
  expect_message(.opal_message_memory(obj, limit = 0), class = "opal_memory_estimate")
  text <- function(kept) {
    withr::local_options(opal.runtime_cache_size = kept)
    .opal_cache_state$memory_said <- 0
    conditionMessage(expect_message(.opal_message_memory(obj, limit = 0)))
  }
  expect_match(text(0), "profiles and grids more. Each R process", fixed = TRUE)
  expect_match(text(Inf), "the session keeps every built model. Each", fixed = TRUE)
  expect_match(text(1), "keeps up to 1 built model. Each", fixed = TRUE)
  # Indian Ocean yellowfin with 256 deviations, Opakapaka with 75.
  expect_equal(.opal_hessian_bytes(c(872146, 74295), c(256, 75)) / 1e9, c(55.8, 1.39),
               tolerance = 0.01)
  # Asked for before the Hessian is taped, and only without the compression.
  order <- character()
  checked <- .opal_runtime_tape_hessian_checked
  local_mocked_bindings(
    .opal_message_memory = function(object, limit) order <<- c(order, "message"),
    .opal_runtime_tape_hessian_checked = function(object) {
      order <<- c(order, "tape")
      checked(object)
    })
  expect_no_error(opal_rtmb(x, fresh = TRUE))
  expect_identical(unique(order), "tape")
  order <- character()
  withr::local_options(opal.save_memory = FALSE)
  expect_no_error(opal_rtmb(x, fresh = TRUE))
  expect_identical(order[1:2], c("message", "tape"))
  # Nothing to say of a model without random effects.
  order <- character()
  expect_no_error(opal_rtmb(s301_object(s301_config()), fresh = TRUE))
  expect_identical(unique(order), "tape")
})

test_that("a block of random effects that are all fixed is a model without them", {
  cfg <- s301_random(s301_config(estimate = c("B0", "catchability"), preset = "legacy"))
  x <- s301_object(cfg)
  expect_identical(x$random, "rdev_est")
  expect_false(.opal_obj_has_random(x))
  id <- .opal_obj_runtime_id(x)
  withr::local_options(opal.save_memory = FALSE)
  expect_identical(.opal_obj_runtime_id(x), id)
  obj <- opal_rtmb(x, fresh = TRUE)
  expect_no_message(.opal_message_memory(obj, limit = -1))
  withr::local_options(opal.save_memory = NA)
  expect_no_error(opal_rtmb(x, fresh = TRUE))
  expect_identical(.opal_obj_runtime_id(x), id)
})

test_that("sampling tapes no Hessian without the compression that it does not use", {
  # As advised: a fit that saves memory, then the option.
  fit <- s301_fit(memory_model(), newton_steps = 0L)
  withr::local_options(opal.save_memory = FALSE)
  sampled <- function(...) {
    opal_clear_cache()
    given <- NULL
    seen <- taped_with(s301_quiet(opal_mcmc(fit, sampler = function(...) {
      given <<- list(...)
      stop("captured")
    }, seed = 1, ...)))
    list(seen = seen, obj = given$obj)
  }
  # The joint density has no such Hessian.
  joint <- sampled()
  expect_true(all(joint$seen == 1))
  expect_length(joint$obj$env$random, 0L)
  # Of the marginal one there is one without the compression: the one that is sampled, also by a
  # sampler of the user, whose processes get the setting.
  marginal <- sampled(laplace = TRUE, metric = "unit")
  expect_identical(sum(marginal$seen == 0), 1L)
  expect_gt(length(marginal$obj$env$random), 0L)
  withr::local_options(opal.save_memory = TRUE)
  expect_identical(environment(marginal$obj$fn)$save_memory, FALSE)
  # Draws that are attached need none.
  withr::local_options(opal.save_memory = FALSE)
  draws <- mcmc_draws(fit)
  opal_clear_cache()
  seen <- taped_with(mcmc_attach(fit, draws))
  expect_gt(length(seen), 0L)
  expect_true(all(seen == 1))
  expect_identical(getOption("opal.save_memory"), FALSE)
})

test_that("what opal_mcmc() refuses is refused before the large Hessian is taped (#411)", {
  fit <- s301_fit(memory_model(), newton_steps = 0L)
  fixed <- s301_object(s301_random(s301_config(estimate = "recruitment_deviation", rec_lambda = 1)))
  withr::local_options(opal.save_memory = FALSE)
  refused <- function(x, text, ...) {
    opal_clear_cache()
    seen <- taped_with(expect_error(
      s301_quiet(opal_mcmc(x, laplace = TRUE, ...)), text, fixed = TRUE))
    expect_false(any(seen == 0), info = text)
  }
  refused(fit, "use metric = \"unit\"", metric = "dense", cores = 1)
  refused(fit, "use metric = 'unit'", cores = 1)
  refused(fixed, "no fixed effect is estimated", metric = "unit", cores = 1)
  refused(fit, "`chains` must be one whole number", metric = "unit", chains = 0)
  refused(fit, "non-portable", metric = "unit", cores = 1, control = list(metric = function(x) x))
  # The numbers are still looked at before the metric.
  refused(fit, "`chains` must be one whole number", metric = "dense", chains = 0)
  local_mocked_bindings(.opal_has_package = function(name) FALSE,
                        .opal_check_installed = function(cores) invisible())
  refused(fit, "'callr' and 'future'", metric = "unit", cores = 2)
})

test_that("a wrong value of the option does not fail the check of a good fit", {
  fit <- s301_fit(memory_model())
  expect_true(fit$validation$fit$passes)
  withr::local_options(opal.save_memory = 0)
  expect_error(opal_check(fit, "fit"), class = "opal_memory_option")
})

test_that("chains that fail without the saving of memory say so", {
  fit <- s301_fit(memory_model(), newton_steps = 0L)
  local_mocked_bindings(.opal_check_installed = function(cores) invisible(),
                        .opal_check_parallel_packages = function(cores) invisible())
  failed <- function(save, laplace = TRUE) {
    withr::local_options(opal.save_memory = save)
    local_mocked_bindings(sample_snuts = mcmc_as_snuts(function(...) {
      message("Starting MCMC sampling")
      stop("Failed to run parallel chains")
    }), .package = "SparseNUTS")
    s301_said(opal_mcmc(fit, laplace = laplace, metric = if (laplace) "unit" else "stan",
                        seed = 1, chains = 2, cores = 2), "mcmc_chains_failed")
  }
  expect_match(failed(FALSE), "opal.save_memory is FALSE: with TRUE each process", fixed = TRUE)
  expect_no_match(failed(TRUE), "save_memory")
  expect_no_match(failed(FALSE, laplace = FALSE), "save_memory")
})

test_that("a fit and its starts say the need of memory once", {
  said_before <- .opal_cache_state$memory_said
  withr::defer(.opal_cache_state$memory_said <- said_before)
  .opal_cache_state$memory_said <- 0
  withr::local_options(opal.save_memory = FALSE)
  message_memory <- .opal_message_memory
  asked <- 0L
  local_mocked_bindings(.opal_message_memory = function(object, limit) {
    asked <<- asked + 1L
    message_memory(object, limit = 0)
  })
  opal_clear_cache()
  given <- s301_said({
    fit <- opal_fit(memory_model())
    opal_multistart(fit, opal_jitter(fit, n = 2, seed = 1))
  }, "memory_estimate")
  expect_gt(asked, 3L)
  expect_length(given, 1L)
})

test_that("another value of the option is an error, also from the cache", {
  x <- memory_model()
  for (wrong in list(NA, "no", 0, c(TRUE, FALSE))) {
    withr::local_options(opal.save_memory = wrong)
    expect_error(opal_rtmb(x, fresh = TRUE), "must be TRUE or FALSE", class = "opal_memory_option")
    expect_error(.opal_obj_runtime_id(x), class = "opal_memory_option")
    # A model without random effects does not use it.
    expect_no_error(opal_rtmb(s301_object(s301_config())))
  }
})

test_that("an engine that runs out of memory says what saves it, unless that is on (#411)", {
  own <- compression()
  withr::defer(TMB::config(tmbad.sparse_hessian_compress = own, DLL = "RTMB"))
  local_mocked_bindings(.opal_runtime_tape_hessian = function(object) {
    stop("Caught exception 'std::bad_alloc' in function 'MakeADHessObject2'")
  })
  failure <- function(x) {
    expect_error(opal_rtmb(x, fresh = TRUE), class = "opal_hessian_taping") |> conditionMessage()
  }
  cfg <- memory_model()$config
  old <- s301_object(cfg, engine = "0.2.0")
  TMB::config(tmbad.sparse_hessian_compress = 0, DLL = "RTMB")
  text <- failure(old)
  expect_match(text, "engine = \"event_walk\"", fixed = TRUE)
  expect_match(text, "opal_from_legacy() makes it from a data list", fixed = TRUE)
  expect_no_match(text, "save_memory")
  withr::with_options(list(opal.save_memory = FALSE), expect_match(
    failure(old), "Set options(opal.save_memory = TRUE) for it.", fixed = TRUE))
  # The call in the message, as printed, is what makes the difference.
  eval(parse(text = grep("^  TMB::config", strsplit(text, "\n")[[1L]], value = TRUE)))
  expect_equal(compression(), 1)
  expect_no_match(failure(old), "TMB::config|event_walk")
  # The new engine names its own option, and only when it is off.
  new <- memory_model()
  TMB::config(tmbad.sparse_hessian_compress = 0, DLL = "RTMB")
  expect_no_match(failure(new), "Most of the memory|save_memory")
  withr::local_options(opal.save_memory = FALSE)
  expect_match(failure(new), "Set options(opal.save_memory = TRUE)", fixed = TRUE)
  expect_no_match(failure(new), "TMB::config")
})
