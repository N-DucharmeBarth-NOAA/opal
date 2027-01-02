#' Attach posterior draws to an Opal object
#' @param x A configured or fitted `opal_obj`.
#' @param mcmc SparseNUTS output, sample matrix, or iteration-chain-variable array.
#' @param settings Named portable sampler settings.
#' @param check Run posterior diagnostics.
#' @param check_args Arguments passed to [opal_check()].
#' @return An updated `opal_obj`. Previous selected draws are retained in history.
#'   Stored analyses of the fit, such as a profile, stay; those of the previous
#'   draws, such as [opal_posterior()], do not.
#' @description
#' Validate and store posterior draws for the object's current configuration.
#' Parameter names must identify the active model layout. Matrices contain
#' draws in rows and named variables in columns; arrays use iteration, chain,
#' and variable dimensions. Use [opal_mcmc()] to run a new sampler.
#' @details
#' A failed or unchecked import does not replace a posterior that passed its
#' check, if that one also passes the limits that the import was checked with.
#' A warning says which draws the object has; the others are in
#' `x$mcmc_history`. Parameter-only
#' imports lack sampler diagnostics, so a passing MCMC check requires richer
#' sampler output. Full joint draws are required for random-effect projections.
#'
#' The names are those of the engine's vectors, as in `x$mcmc$par_names` of a
#' sampled object, and the values are on the engine's scale. On an object set up
#' with `opal_setup(engine = "event_walk")`, draws that opal has stored,
#' `y$mcmc`, are refused when `y` is another model. A matrix or an array has
#' only names, so opal cannot see that its draws are of a model with other data
#' or priors, and draws that went through [opal_as_tmbfit()] no longer know
#' their model.
#'
#' **Bias adjustment** (objects set up with `engine = "event_walk"`). Draws are
#' stored and always evaluated with the bias adjustments of the deviations that
#' they were sampled with. Draws that opal has stored know theirs. Others are
#' taken to have the full adjustment that [opal_mcmc()] samples with, which can
#' differ from that of a penalised fit, as after [opal_bias_adjust()]; a message
#' (`opal_mcmc_attached_bias`) says when it does. If they were sampled with
#' another one, give it in the list: `list(samples = , warmup = ,
#' bias_adjustment = list(recruitment = , initial = ))`, with a number, 0 or more,
#' for each settlement of recruits and each initial age, as in
#' `y$mcmc$bias_adjustment` of a sampled object. The objective that [opal_rtmb()]
#' gives of a penalised fit has the adjustment of the fit:
#' `list(recruitment = x$engine_inputs$settlement$bias_adjustment,
#' initial = x$engine_inputs$initial_ages$bias_adjustment)`.
#' @family assessment workflow
#' @export
opal_attach_mcmc <- function(x, mcmc, settings = list(), check = TRUE,
                             check_args = list()) {
  .opal_attach_draws(x, mcmc, settings, check, check_args)
}

# `bias`: the bias adjustments that the draws were sampled with, from opal_mcmc(); else those of the
# draws themselves (.opal_attached_bias()).
.opal_attach_draws <- function(x, mcmc, settings, check, check_args, bias = NULL) {
  validate_opal_obj(x, results = TRUE)
  # Of the runtimes made for sampling only the one that laplace = TRUE samples follows the option
  # opal.save_memory: the others have no use for a fast Hessian.
  x <- .opal_saving_memory(opal_build(x))
  .opal_obj_flag(check, "check")
  .opal_validate_named_list(settings, "settings")
  .opal_obj_portable(settings, "settings")
  v7 <- .opal_is_v7(x)
  .opal_check_draws_owner(x, mcmc)
  given <- if (is.list(mcmc)) mcmc[["bias_adjustment"]]
  if (!v7 && !is.null(given)) .opal_abort_given_bias(x)
  candidate <- .opal_attach_mcmc(
    mcmc, if (v7) .opal_draw_layout(x) else opal_rtmb(x, fresh = TRUE), settings)
  if (is.null(candidate)) stop("Supply posterior draws.", call. = FALSE)
  if (v7) {
    candidate$bias_adjustment <- bias %||%
      .opal_attached_bias(x, given, stored = inherits(mcmc, "opal_mcmc"))
  }
  candidate$target_id <- x$identity$target
  candidate$fit_id <- x$identity$fit
  candidate$payload_id <- .opal_obj_hash(unclass(candidate))
  old <- x
  x$mcmc <- candidate
  x$validation$mcmc <- NULL
  # What was made from the fit stays: outputs, profiles. What was made from other draws goes.
  x$derived <- Filter(function(record) identical(record$scope, "fit"), x$derived)
  # With stop_on_failure the error waits until the choice between the two is made.
  stopped <- NULL
  if (check) {
    x <- tryCatch(.opal_run_check(x, "mcmc", check_args), opal_check_failed = function(e) {
      stopped <<- e
      e$object
    })
  }
  # A failed or unchecked run does not replace draws that passed, if they pass its limits too.
  failed <- !isTRUE(x$validation$mcmc$passes)
  judged <- if (failed) .opal_draws_judged(old, x$validation$mcmc$settings)
  rejected <- isTRUE(judged$passes)
  before <- old
  # A check that was made again for this stays with the draws.
  if (!is.null(judged$validation)) old$validation$mcmc <- judged$validation
  archived <- if (rejected) x else old
  selected <- if (rejected) old else x
  if (!is.null(archived$mcmc)) {
    selected$mcmc_history <- c(old$mcmc_history, list(list(
      status = if (rejected) "not_selected" else "previous",
      mcmc = archived$mcmc, validation = archived$validation$mcmc)))
    if (failed) .opal_warn_draws_chosen(judged, before, checked = check)
  }
  selected <- .opal_obj_seal(selected)
  if (is.null(stopped)) return(selected)
  stopped$object <- selected
  rlang::cnd_signal(stopped)
}

#' Run MCMC for an Opal object
#'
#' Sampling uses a fresh RTMB objective. It never changes the stored optimum.
#' `init = "auto"` uses the fitted point when available and the configured
#' active parameters otherwise. Failed sampler attempts are recorded and
#' warned about, preserving any existing posterior. The default sampler skips
#' internal optimisation; an MLE is optional. The default stan metric supports
#' bounds. Random effects are sampled jointly by default, over their full
#' domain, while fixed effects retain the object's bounds. So does catchability in a
#' model that averages over it in the fit (the setting `average_catchability` of
#' [opal_config()]): joint sampling does not average, and its posterior is the same
#' whatever the setting. If the fitted catchability is on or outside its bounds, the
#' chains start just inside, with a message. With `laplace = TRUE` such a model averages
#' over catchability as the fit does, without bounds. Change bounds
#' with [opal_update()], or on an object set up with `engine = "event_walk"` in
#' its configuration, with [parameter_values()]. Use `laplace = TRUE` and
#' `metric = "unit"` for marginal sampling. Its draws have the fixed effects
#' only, without values of the random effects, such as random recruitment
#' deviations. [opal_check()], [opal_posterior()] and the projections need
#' these: the check of such draws covers their convergence only, so it never
#' passes, and the others stop.
#'
#' Sampled recruitment and initial-age deviations need the full bias adjustment, not
#' that of a penalised fit (see [methot_taylor_ramp()]). An object set up with
#' `engine = "event_walk"` is sampled with it, whatever its configuration has; a
#' message (`opal_mcmc_bias_adjustment`) says when the fit had another one. Its draws
#' keep the adjustment that they were sampled with. Deviations with a weight (lambda)
#' of 0 have no density and are refused (`opal_mcmc_deviation_weight`), unless they
#' have a normal prior of their own, whose standard deviation the adjustment follows.
#' @param x A configured or fitted `opal_obj`.
#' @param sampler `"snuts"` or a function accepting an `obj` argument and sampler settings.
#' @param init Initial-value policy or explicit sampler initial values.
#' @param check Run posterior diagnostics.
#' @param check_args Arguments passed to [opal_check()].
#' @param ... Named sampler settings, including seed, chains, cores,
#'   num_samples, num_warmup, adapt_delta and max_treedepth. The last two can also
#'   be given in `control`, as [SparseNUTS::sample_snuts()] takes them. A setting
#'   that it does not have is an error. The obj, globals, lower, and upper
#'   arguments are reserved.
#' @return An updated `opal_obj`, including portable samples and attempt history.
#' @details
#' Defaults are four chains, four cores, 1,000 warm-up iterations, and 500
#' retained iterations per chain. Set `seed` and choose effort appropriate to
#' the assessment. After sampling, inspect `x$validation$mcmc` and
#' `x$mcmc_history`. A failed or unchecked attempt does not replace a posterior
#' that passed its check, if that one also passes the limits of the new check; a
#' warning says which draws the object has. [opal_as_tmbfit()] exposes the selected samples
#'   to SparseNUTS plotting and diagnostic tools. Non-unit likelihood or prior
#'   lambdas temper the posterior and are reported with a warning.
#'
#' The penalty for catch that cannot be taken adds the harvest rates of all
#' fleets in a time step, also when they catch different ages, so it, and not the
#' data, can set the lower limit of the posterior of `log_B0` (#351).
#'
#' **Starting values and bounds.** With finite bounds the sampler reads the
#' starting values on another scale, so the chains start away from the fit and
#' the warm-up has to bring them back (#406). Use a long warm-up.
#'
#' **Parallel chains.** They need the packages \pkg{callr} and \pkg{future}; the
#' error `opal_mcmc_parallel_packages` says when one is missing. With `cores`
#' above 1 each chain runs in an R process of
#' its own, which loads the installed opal and reads the `.Rprofile` of the
#' working directory. When one of them fails, the draws of all are lost, with a
#' warning of class `opal_mcmc_chains_failed`. After an interrupt the processes
#' can run on for a while. On an object set up with `engine = "event_walk"` the
#' error `opal_mcmc_installed_opal` says when the opal that is loaded is not the
#' installed one, as after `devtools::load_all()`; `cores = 1` works always.
#' There `laplace = TRUE` also saves memory in these processes, as described in
#' [opal_fit()] ("Memory with random effects"): with
#' `options(opal.save_memory = FALSE)` the session and each of them need the
#' full memory. Sampling with `laplace = FALSE` does not use that option.
#'
#' With a bound on one side only a chain can fail to start, above all for a
#' parameter whose value on the engine's scale is not near 0, such as `log_B0`.
#' The warning of the failed run then names the parameters. Give both bounds, or
#' none and a proper prior.
#' @references Sampling uses the SparseNUTS package by Cole Monnahan
#'   (\url{https://github.com/noaa-afsc/SparseNUTS}).
#'
#'   Monnahan, C.C., Kristensen, K., Thorson, J.T. and Carpenter, B. 2026.
#'   Leveraging sparsity to improve No-U-Turn sampling efficiency for
#'   hierarchical Bayesian models. arXiv:2603.02437.
#' @family assessment workflow
#' @examples
#' \dontrun{
#' assessment <- opal_read("assessment.rds")
#' assessment <- opal_mcmc(assessment, seed = 42, chains = 4, cores = 4,
#'                         num_warmup = 1000, num_samples = 500)
#' summary(assessment)
#' opal_save(assessment, "assessment-sampled.rds")
#' }
#' @export
opal_mcmc <- function(x, sampler = "snuts", init = "auto", check = TRUE,
                      check_args = list(), ...) {
  validate_opal_obj(x, results = TRUE)
  .opal_check_sampled_weight(x)
  # Of the runtimes made for sampling only the one that laplace = TRUE samples follows the option
  # opal.save_memory: the others have no use for a fast Hessian.
  x <- .opal_saving_memory(opal_build(x))
  .opal_obj_flag(check, "check")
  .opal_validate_named_list(check_args, "check_args")
  supplied <- list(...)
  .opal_validate_named_list(supplied, "sampler arguments")
  if (length(intersect(names(supplied), c("obj", "globals", "lower", "upper")))) {
    stop("Sampler objective, globals, and bounds are managed by opal_mcmc(); change bounds with ",
         if (.opal_is_v7(x)) paste(
           "parameter_values(cfg, ..., lower = , upper = ), then make a new object with",
           "opal_setup() and opal_obj().") else
           "opal_update().", call. = FALSE)
  }
  fun <- if (is.function(sampler)) sampler else if (identical(sampler, "snuts")) {
    SparseNUTS::sample_snuts
  } else stop("Unknown sampler; supply 'snuts' or a function.", call. = FALSE)
  snuts <- !is.function(sampler)
  if (snuts) supplied <- .opal_snuts_arguments(supplied)
  args <- utils::modifyList(list(
    init = init, metric = "stan", skip_optimization = TRUE, laplace = FALSE,
    num_samples = 500L, num_warmup = 1000L, chains = 4L, cores = 4L), supplied)
  # Everything that can be refused comes before the runtime, whose Hessian can need much memory.
  if (snuts) {
    args <- .opal_snuts_counts(args)
    .opal_check_snuts_limits(args$control)
    # One chain, say, needs no process of its own.
    if (!"cores" %in% names(supplied)) args$cores <- min(args$cores, args$chains)
    if (.opal_is_v7(x)) .opal_check_installed(args$cores)
    .opal_check_parallel_packages(args$cores)
  }
  # Not length(x$random): a random vector can have only fixed elements.
  random <- .opal_obj_has_random(x)
  n_fixed <- length(x$build$active_names)
  if (!random && !n_fixed) {
    .opal_abort("mcmc_nothing_estimated", paste(
      "opal_mcmc(): nothing is estimated in this model, so it has no posterior."))
  }
  if (isTRUE(args$laplace) && (!random || !n_fixed)) {
    .opal_abort("mcmc_laplace_effects", sprintf(paste(
      "opal_mcmc(): laplace = TRUE samples the fixed effects, with the random effects integrated",
      "out, and in this model no %s effect is estimated. Use laplace = FALSE."),
      if (random) "fixed" else "random"))
  }
  if (random && isTRUE(args$laplace) && identical(args$metric, "stan")) {
    stop("SparseNUTS's stan metric requires joint sampling; use metric = 'unit' for Laplace sampling.", call. = FALSE)
  }
  bounds <- x$bounds
  # Without laplace = TRUE it has nothing to refuse, so these bounds are those of the run.
  if (snuts) .opal_check_laplace_metric(bounds, args)
  .opal_obj_portable(args, "sampler settings")
  laplace <- isTRUE(args$laplace)
  target <- .opal_sampled_model(x)
  other <- !is.null(target$other)
  # With other bias adjustments this runtime only gives the state.
  object <- if (laplace && !other) opal_rtmb(x, fresh = TRUE) else
    .opal_saving_memory(opal_rtmb(x, fresh = TRUE))
  if (other && (laplace || !random)) object <- .opal_same_state(target$x, object)
  if (random && !laplace) {
    # Sampling the joint density requires a full parameter vector and bounds.
    parameters <- object$env$parList(par = object$env$last.par.best)
    # Chains with another `init` do not start here.
    at_fit <- identical(init, "auto") || identical(init, "last.par.best")
    if (at_fit) parameters <- .opal_start_in_bounds(x, parameters)
    own <- .opal_joint_bounds(x)
    object <- .opal_make_tape(target$x, parameters, x$map, random = NULL, silent = TRUE)
    bounds <- list(lower = stats::setNames(rep(-Inf, length(object$par)), names(object$par)),
                   upper = stats::setNames(rep(Inf, length(object$par)), names(object$par)))
    fixed <- match(.opal_expand_parameter_names(names(own$lower)),
                   .opal_expand_parameter_names(names(object$par)))
    bounds$lower[fixed] <- own$lower
    bounds$upper[fixed] <- own$upper
  }
  if (.opal_is_v7(x)) object$env$opal_report_outputs(FALSE)
  if (any(is.finite(c(bounds$lower, bounds$upper)))) {
    args$lower <- unname(bounds$lower)
    args$upper <- unname(bounds$upper)
  }
  if (identical(init, "auto")) args$init <- "last.par.best"
  # MakeADFun has already evaluated the initial state, so this also works
  # without an MLE. Explicit numeric starts are replicated per chain.
  if (is.numeric(args$init)) args$init <- rep(list(args$init), args$chains)
  if (is.null(args$seed)) args$seed <- sample.int(.Machine$integer.max, 1L)
  settings <- args
  settings$sampler <- if (is.function(sampler)) {
    list(type = "function", signature = .opal_text_checksum(.opal_function_text(sampler)))
  } else list(type = "package", name = "SparseNUTS::sample_snuts")
  .opal_warn_tempered(x)
  # Parameters at a bound at the fitted point (#288): their posterior is
  # truncated by the bounds. Warned once the arguments are validated (#328).
  at_bounds <- .opal_fit_at_bounds(x)
  if (nrow(at_bounds)) {
    record <- x$validation$fit
    listed <- !is.null(record) && .opal_validation_current(x, "fit") &&
      is.data.frame(record$metrics$at_bounds)
    warning(.opal_at_bounds_warning(at_bounds, context = "posterior", listed = listed,
                                    table_bounds = .opal_table_bounds(x, at_bounds),
                                    theta = .opal_theta_at_upper(x, at_bounds),
                                    v7 = .opal_is_v7(x)))
  }
  warned <- .opal_warn_bias_below_one(x, sampled = TRUE)
  .opal_inform_sampled_bias(x, target$other)
  # SparseNUTS changes settings of TMB.
  tape_settings <- TMB::config(DLL = "RTMB")
  on.exit(do.call(TMB::config, c(tape_settings, list(DLL = "RTMB"))), add = TRUE)
  run <- if (isTRUE(args$laplace)) .opal_laplace_run(x, object, args, snuts) else
    c(list(obj = object), args)
  started <- FALSE
  said <- character()
  processes <- snuts && args$cores > 1L
  if (processes) {
    reasons <- tempfile("opal-mcmc-", fileext = ".txt")
    on.exit(unlink(reasons), add = TRUE)
    run$obj[c("fn", "gr")] <- lapply(run$obj[c("fn", "gr")], .opal_write_first_failure, reasons)
  }
  result <- tryCatch(withCallingHandlers(
    do.call(fun, c(run, list(globals = opal_globals()))),
    message = function(m) {
      # After this come what the processes wrote before they ended.
      if (started) said <<- c(said, conditionMessage(m))
      if (grepl("Starting MCMC sampling", conditionMessage(m), fixed = TRUE)) started <<- TRUE
    }), error = identity)
  if (inherits(result, "error")) {
    x$mcmc_history <- c(x$mcmc_history, list(list(status = "error",
      message = conditionMessage(result), settings = settings, mcmc = NULL,
      target_id = x$identity$target, fit_id = x$identity$fit)))
    advice <- if (snuts) .opal_one_bound_advice(x, bounds)
    if (processes && started) {
      if (.opal_is_v7(x) && isTRUE(args$laplace) && !.opal_save_memory()) {
        advice <- paste0(advice, " The option opal.save_memory is FALSE: with TRUE each process ",
                         "needs much less memory.")
      }
      .opal_warn_chains_failed(result, advice, .opal_process_reasons(reasons, said))
    } else
      warning("MCMC failed; previous results retained: ", conditionMessage(result), advice,
              call. = FALSE)
    return(.opal_obj_seal(x))
  }
  bias <- if (.opal_is_v7(x)) .opal_bias_in_inputs(target$x[["engine_inputs"]])
  .opal_muffle_init_note(.opal_attach_draws(x, result, settings, check, check_args, bias), warned)
}

# The object `x` with the bias adjustments of sampled deviations (R35), and `other`: which blocks
# of deviations have others in the fit of `x`; NULL when none has. The engine of 0.2.0 samples with
# those of the fit, about which .opal_warn_bias_below_one() warns.
.opal_sampled_model <- function(x) {
  if (!.opal_is_v7(x)) return(list(x = x, other = NULL))
  before <- .opal_bias_in_inputs(x[["engine_inputs"]])
  x$engine_inputs <- .opal_inputs_for(x, sampled = TRUE)
  after <- .opal_bias_in_inputs(x[["engine_inputs"]])
  differ <- vapply(names(before), function(name) {
    any(abs(before[[name]] - after[[name]]) > 1e-8)
  }, NA)
  list(x = x, other = if (any(differ)) names(before)[differ])
}

# The tape of `x` in the state of `object`, that of the same parameters with other constants.
.opal_same_state <- function(x, object) {
  parameters <- .opal_fit_or(x$fit$parameters, x$parameters)
  tape <- .opal_make_tape(x, parameters, x$map, x$random, silent = TRUE)
  tape$par <- object$par
  tape$env$last.par.best <- object$env$last.par.best
  tape
}

# A posterior needs a density for the deviations (decided 2026-12-31).
.opal_check_sampled_weight <- function(x) {
  if (!.opal_is_v7(x)) return(invisible())
  inputs <- x[["engine_inputs"]]
  blocks <- Filter(function(block) any(.opal_bias_estimated(x, block$parameter)),
                   .opal_bias_blocks_of(x))
  with_prior <- Filter(function(block) {
    .opal_deviations_have_prior(inputs, block$parameter, x$map[[block$parameter]])
  }, blocks)
  if (length(with_prior) && any(.opal_bias_estimated(x, "log_sigma_r"))) {
    .opal_abort("mcmc_deviation_prior", paste0("opal_mcmc(): ", .opal_two_scales_text(
      vapply(with_prior, .opal_bias_lambda, 1, x = x))))
  }
  if (identical(.opal_setting(x[["config"]], "preset"), "legacy")) return(invisible())
  none <- Filter(function(block) {
    name <- block$parameter
    .opal_deviations_without_density(inputs, name, x$map[[name]], length(x$parameters[[name]]))
  }, blocks)
  if (length(none)) {
    .opal_abort("mcmc_deviation_weight", paste0("opal_mcmc(): ", .opal_no_density_text(names(none))))
  }
}

# For deviations with a prior of their own beside an estimated sigma_r; `lambda` has their weights by
# block. The bias adjustment is a constant, worked out at one sigma_r (decided 2027-01-01).
.opal_two_scales_text <- function(lambda) {
  keys <- names(lambda)
  component <- c(recruitment = "recruitment", initial = "initial_recruitment")[keys]
  off <- c(sprintf("cfg <- priors(cfg, \"%s\", prior = \"none\")",
                   c(recruitment = "recruitment_deviation", initial = "initial_deviation")[keys]),
           sprintf("cfg <- weights(cfg, \"%s\", lambda = 1)", component[lambda == 0]))
  sprintf(paste(
    "the %s deviations have a prior of their own and `sigma_r` is estimated: two scales for one",
    "density, and a bias adjustment that is right at one `sigma_r` only. Fix `sigma_r`, cfg <-",
    "parameter_values(cfg, \"sigma_r\", estimate = FALSE), or take the prior off, %s."),
    paste(c(recruitment = "recruitment", initial = "initial-age")[keys], collapse = " and "),
    paste(off, collapse = "; "))
}

.opal_no_density_text <- function(keys) {
  noun <- c(recruitment = "recruitment", initial = "initial-age")[keys]
  component <- c(recruitment = "recruitment", initial = "initial_recruitment")[keys]
  sprintf(paste(
    "the %s deviations have a weight (lambda) of 0 and no normal prior of their own, so they have",
    "no density to integrate or sample them with. Give them one, %s, and set sigma_r as large as",
    "the deviations may vary."),
    paste(noun, collapse = " and "),
    paste(sprintf("cfg <- weights(cfg, \"%s\", lambda = 1)", component), collapse = "; "))
}

# The posterior is then another model than the penalised fit, whose estimates only start it.
.opal_inform_sampled_bias <- function(x, other) {
  if (is.null(other)) return(invisible())
  fitted <- !is.null(x$fit$opt)
  .opal_inform("mcmc_bias_adjustment", sprintf(paste0(
    "opal_mcmc(): the %s deviations are sampled with the bias adjustment that this needs, not with ",
    if (fitted) "that of the penalised fit (%s). So the fit is where the chains start, not the mode of the posterior." else
      "that of the configuration, which is for a penalised fit (%s)."),
    .opal_bias_block_text(other), .opal_bias_means_text(x, other)))
}

.opal_bias_block_text <- function(blocks) {
  paste(c(recruitment = "recruitment", initial = "initial-age")[blocks], collapse = " and ")
}

# The mean adjustment of the object `x` and that of sampled deviations, or if these look the same how
# many values differ.
.opal_bias_means_text <- function(x, blocks) {
  paste(vapply(blocks, function(name) {
    now <- .opal_bias_in_inputs(x[["engine_inputs"]])[[name]]
    then <- .opal_bias_in_inputs(.opal_inputs_for(x, sampled = TRUE))[[name]]
    means <- format(signif(c(mean(now), mean(then)), 2), trim = TRUE, drop0trailing = TRUE)
    if (means[1L] != means[2L]) return(sprintf("mean %s, now %s", means[1L], means[2L]))
    sprintf("%d of %d values differ", sum(abs(now - then) > 1e-8), length(now))
  }, ""), collapse = "; ")
}

# The bias adjustments of draws that are attached to `x`, of the new engine: those `given` with them,
# which opal has written itself when they are `stored`; else those with which opal_mcmc() samples `x`,
# since draws are of sampled deviations whatever the mode of the fit (R35). Where opal_mcmc() refuses
# the model, its deviations have no known variance, and those of `x` stay.
.opal_attached_bias <- function(x, given, stored) {
  if (stored) return(given)
  if (!is.null(given)) return(.opal_given_bias(x, given))
  how <- paste("If they had another one, give it in the list: list(samples = , warmup = ,",
               "bias_adjustment = list(recruitment = , initial = )); see ?opal_attach_mcmc.")
  refused <- tryCatch({
    .opal_check_sampled_weight(x)
    FALSE
  }, opal_condition = function(e) TRUE)
  if (refused) {
    .opal_inform("mcmc_attached_bias", paste(
      "opal_attach_mcmc(): the draws do not say with which bias adjustment they were sampled, and",
      "opal_mcmc() does not sample this model, so they have that of the model.", how))
    return(.opal_bias_in_inputs(x[["engine_inputs"]]))
  }
  target <- .opal_sampled_model(x)
  if (!is.null(target$other)) {
    .opal_inform("mcmc_attached_bias", sprintf(paste(
      "opal_attach_mcmc(): the draws do not say with which bias adjustment they were sampled, so the",
      "%s deviations have the one of opal_mcmc(), not that of the %s (%s). %s"),
      .opal_bias_block_text(target$other),
      if (is.null(x$fit$opt)) "configuration, which is for a penalised fit" else "penalised fit",
      .opal_bias_means_text(x, target$other), how))
  }
  .opal_bias_in_inputs(target$x[["engine_inputs"]])
}

# `given`, as the engine takes it: a number for each settlement and each initial age. There is no upper
# limit: that of deviations with a weight below 1 is 1 / weight (.opal_deviation_variance()).
.opal_given_bias <- function(x, given) {
  needed <- lengths(.opal_bias_in_inputs(x[["engine_inputs"]]))
  valid <- is.list(given) && !is.null(names(given)) && !anyDuplicated(names(given)) &&
    all(names(given) %in% names(needed)) &&
    all(vapply(names(needed), function(name) {
      b <- given[[name]]
      length(b) == needed[[name]] &&
        (!length(b) || (is.numeric(b) && all(is.finite(b)) && all(b >= 0)))
    }, NA))
  if (!valid) .opal_abort_given_bias(x)
  lapply(stats::setNames(nm = names(needed)), function(name) as.numeric(given[[name]]))
}

.opal_abort_given_bias <- function(x) {
  if (!.opal_is_v7(x)) {
    .opal_abort("mcmc_given_bias", paste(
      "opal_attach_mcmc(): `bias_adjustment` in the list is for the new engine. On that of opal",
      "0.2.0 draws are evaluated with the adjustments in the data of `x`. Leave it out."))
  }
  needed <- lengths(.opal_bias_in_inputs(x[["engine_inputs"]]))
  .opal_abort("mcmc_given_bias", sprintf(paste(
    "opal_attach_mcmc(): `bias_adjustment` must be list(recruitment = , initial = ) with finite",
    "numbers, 0 or more: %d for recruitment, one for each settlement, and %d for the initial ages. Leave it",
    "out for the adjustment with which opal_mcmc() samples."),
    needed[["recruitment"]], needed[["initial"]]))
}

# What `control` can have: SparseNUTS reads these and drops all others, without a message.
.opal_snuts_control <- c("adapt_delta", "max_treedepth", "metric", "adapt_window",
                         "adapt_init_buffer", "adapt_term_buffer")

# The arguments that the user gave for SparseNUTS, with `adapt_delta` and `max_treedepth` in `control`,
# where it takes them. It drops an argument that it does not have without a message, so one is an
# error here.
.opal_snuts_arguments <- function(supplied) {
  stop_for <- function(text, ...) {
    .opal_abort("mcmc_argument", paste0("opal_mcmc(): ", sprintf(text, ...)))
  }
  control <- supplied[["control"]] %||% list()
  .opal_validate_named_list(control, "control")
  for (name in intersect(c("adapt_delta", "max_treedepth"), names(supplied))) {
    value <- supplied[[name]]
    supplied[[name]] <- NULL
    # NULL is as not given.
    if (is.null(value)) next
    if (!is.null(control[[name]]) && !isTRUE(all.equal(control[[name]], value))) {
      stop_for("`%s` is %s as an argument and %s in `control`. Give it once.", name, format(value),
               format(control[[name]]))
    }
    control[[name]] <- value
  }
  if (length(control)) supplied$control <- control
  known <- setdiff(names(formals(SparseNUTS::sample_snuts)), "...")
  unknown <- setdiff(names(supplied), known)
  if (length(unknown)) {
    stop_for("the sampler has no argument %s. Its arguments are in ?SparseNUTS::sample_snuts.",
             .opal_enumerate(unknown, quote = TRUE))
  }
  unknown <- setdiff(names(control), .opal_snuts_control)
  if (length(unknown)) {
    stop_for("`control` has no element %s. The sampler takes %s.",
             .opal_enumerate(unknown, quote = TRUE),
             .opal_enumerate(.opal_snuts_control, 10L, quote = TRUE))
  }
  if ("warmup" %in% names(supplied) && !"iter" %in% names(supplied)) {
    stop_for("`warmup` alone has no effect. Use `num_warmup`.")
  }
  supplied
}

# `args` with the numbers of samples, chains and so on, and the seed, as integers for SparseNUTS. Stan
# is given a number as R prints it, and reads 1e5, "1e+05", as 1.
.opal_snuts_counts <- function(args) {
  least <- c(num_samples = 1, num_warmup = 0, chains = 1, cores = 1, thin = 1, seed = 0)
  for (name in intersect(names(least), names(args))) {
    value <- args[[name]]
    if (is.null(value)) next
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value != round(value) || value < least[[name]] || value > .Machine$integer.max) {
      .opal_abort("mcmc_argument", sprintf(
        "opal_mcmc(): `%s` must be one whole number from %d to %d.", name, least[[name]],
        .Machine$integer.max))
    }
    args[[name]] <- as.integer(value)
  }
  # As in SparseNUTS.
  args$cores <- args$cores %||% args$chains %||% 4L
  args
}

# Stops for a setting that Stan would refuse. In parallel chains its reason can be lost: when the
# processes of all chains end at the same moment, StanEstimators does not read what they wrote.
.opal_check_snuts_limits <- function(control) {
  check <- function(name, valid, what) {
    value <- control[[name]]
    if (is.null(value) ||
        (is.numeric(value) && length(value) == 1L && is.finite(value) && valid(value))) {
      return(invisible())
    }
    .opal_abort("mcmc_argument", sprintf("opal_mcmc(): `%s` must be %s.", name, what))
  }
  check("adapt_delta", function(v) v > 0 && v < 1, "one number between 0 and 1")
  check("max_treedepth", function(v) v >= 1 && v == round(v), "one whole number from 1")
}

# Stops before sampling when SparseNUTS would refuse the metric.
.opal_check_laplace_metric <- function(bounds, args) {
  if (!isTRUE(args$laplace)) return(invisible())
  bounded <- any(is.finite(c(bounds$lower, bounds$upper)))
  if (identical(args$metric, "unit")) {
    if (!bounded || isTRUE(args$skip_optimization)) return(invisible())
    .opal_abort("mcmc_laplace_metric", paste(
      "opal_mcmc(): leave skip_optimization at TRUE. The optimisation by SparseNUTS does not know",
      "the bounds of the model and can start the chains outside them."))
  }
  if (!bounded && !isTRUE(args$skip_optimization)) return(invisible())
  .opal_abort("mcmc_laplace_metric", sprintf(paste(
    "opal_mcmc(): with laplace = TRUE use metric = \"unit\". The metric \"%s\" needs an",
    "optimisation by SparseNUTS, which works only without bounds and with",
    "skip_optimization = FALSE."), args$metric))
}

# What to add to the text of a failed run when a sampled parameter has a bound on one side only:
# the chain then starts at the bound plus or minus exp(start) (#406). That is far off for a log B0 of
# 7, and harmless for a value near 0, so such a model is not refused.
.opal_one_bound_advice <- function(x, bounds) {
  one <- is.finite(bounds$lower) != is.finite(bounds$upper)
  if (!any(one)) return("")
  name <- .opal_expand_parameter_names(names(bounds$lower))[one]
  if (.opal_is_v7(x)) name <- .opal_draw_labels(x, name)
  sprintf(paste(
    " A likely cause: %s %s a bound on one side only, with which a chain can start at an impossible",
    "value. Give both bounds, or none and a proper prior, with %s."),
    .opal_enumerate(name, 5L, quote = TRUE), if (sum(one) == 1L) "has" else "have",
    if (.opal_is_v7(x)) paste("parameter_values(cfg, ..., lower = , upper = ), then make a new",
                              "object with opal_setup() and opal_obj()") else
      "opal_update(x, bounds = )")
}

# When the processes of parallel chains ran and SparseNUTS then stopped. Its usual text only asks for
# an argument that opal_mcmc() does not have, so that one is left out.
.opal_warn_chains_failed <- function(error, advice = "", reasons = character()) {
  said <- conditionMessage(error)
  .opal_warn("mcmc_chains_failed", sprintf(paste(
    "MCMC failed; previous results retained. A chain, which runs in an R process of its own, did",
    "not start or ended early, so the draws of all chains of this run are lost.%s Known causes: too",
    "little memory for that many processes, a `.Rprofile` in the working directory (%s) that",
    "stops or, as that of renv, sets another library, and a sampler setting that Stan refuses. Try",
    "again with cores = 1, or fewer cores.%s%s"),
    if (length(reasons)) paste0(" It said: ", paste(reasons, collapse = "; "), ".") else
      " It gave no reason.",
    getwd(), if (grepl("Failed to run parallel chains", said, fixed = TRUE)) "" else
      paste0(" (SparseNUTS: ", said, ")"), advice))
}

# In the process of a chain Stan takes an error of the density for an impossible value, and only says
# that the chain could not start. So `f`, the density or its gradient, writes the first error, or that
# its first value is not finite, to `file`, which the session reads when the run has failed.
.opal_write_first_failure <- function(f, file) {
  force(f)
  # The process that has evaluated it before: the session does, to check the starting values.
  evaluated <- Sys.getpid()
  note <- function(text) {
    if (Sys.getpid() != evaluated) cat(text, "\n", sep = "", file = file, append = TRUE)
    evaluated <<- Sys.getpid()
  }
  function(...) {
    value <- withCallingHandlers(f(...), error = function(e) {
      note(gsub("[[:space:]]+", " ", conditionMessage(e)))
    })
    if (!all(is.finite(value))) note("the density or its gradient is not finite at the start")
    evaluated <<- Sys.getpid()
    value
  }
}

# These reasons, or without one what the processes wrote before they ended.
.opal_process_reasons <- function(file, said) {
  reasons <- if (file.exists(file)) readLines(file, warn = FALSE)
  if (!length(reasons)) {
    said <- trimws(gsub("[[:space:]]+", " ", said))
    reasons <- said[nzchar(said) & !startsWith(said, "Preparing parallel workspace")]
  }
  sub("[.]$", "", utils::head(unique(substr(reasons, 1L, 300L)), 3L))
}

# What a sampler gets to sample the marginal density of `x`, whose runtime is `object`. Processes of
# a sampler tape the Hessian of the random effects again, at their first value, so on the new
# engine each evaluation is made under the tape settings of opal (#411). The rest is for
# SparseNUTS::sample_snuts() (`snuts`).
#
# With `laplace = TRUE` and `skip_optimization = TRUE` SparseNUTS 1.0.2 has no estimates to name
# and stops. The unit metric needs none, so it gets the marginal density as a model without random
# effects. For such a model its metrics "unit" and "stan" are one and the same, but "stan" asks for
# no standard errors.
.opal_laplace_run <- function(x, object, args, snuts = TRUE) {
  if (.opal_is_v7(x)) object[c("fn", "gr")] <- lapply(object[c("fn", "gr")], .opal_in_tape_settings)
  if (snuts && identical(args$metric, "unit") && isTRUE(args$skip_optimization)) {
    env <- object$env
    object$env <- list2env(list(DLL = env$DLL, beSilent = env$beSilent, random = NULL,
                                last.par.best = env$last.par.best[-env$random]))
    args[c("laplace", "metric")] <- list(FALSE, "stan")
  }
  c(list(obj = object), args)
}

# The option of the session goes along: the process of a chain does not have it.
.opal_in_tape_settings <- function(f, save_memory = .opal_save_memory()) {
  force(f)
  force(save_memory)
  function(...) .opal_with_tape_settings(f(...), save_memory)
}

# StanEstimators starts the processes of parallel chains with two packages that it only suggests, and
# SparseNUTS does not pass on its text when one is missing.
.opal_check_parallel_packages <- function(cores) {
  if (cores < 2L) return(invisible())
  needed <- c("callr", "future")
  missing <- needed[!vapply(needed, .opal_has_package, NA)]
  if (!length(missing)) return(invisible())
  .opal_abort("mcmc_parallel_packages", sprintf(paste(
    "opal_mcmc(): parallel chains (cores above 1, as by default with several chains) need the",
    "%s %s, not installed here. Run install.packages(%s), or sample with cores = 1."),
    if (length(missing) == 1L) "package" else "packages", .opal_enumerate(missing, quote = TRUE),
    if (length(missing) == 1L) sprintf("\"%s\"", missing) else
      sprintf("c(%s)", paste(sprintf("\"%s\"", missing), collapse = ", "))))
}

.opal_has_package <- function(name) requireNamespace(name, quietly = TRUE)

# With more than one core each chain runs in an R process of its own, which loads the opal that is
# installed. After devtools::load_all(), say, that is another one than the loaded one: it would
# fail there, or sample with other code without a word.
.opal_check_installed <- function(cores) {
  if (cores < 2L) return(invisible())
  loaded <- getNamespaceInfo("opal", "path")
  installed <- tryCatch(find.package("opal", lib.loc = .libPaths()), error = function(e) NULL)
  if (length(installed) && normalizePath(installed) == normalizePath(loaded)) return(invisible())
  .opal_abort("mcmc_installed_opal", paste0(
    "opal_mcmc(): with more than one core each chain runs in an R process that loads the ",
    "installed opal, and ", if (length(installed)) "that is not the one loaded here" else
      "opal is not installed in .libPaths()",
    " (loaded from ", loaded, "). Install this version and load it with library(opal), or ",
    "sample with cores = 1."))
}

# Draws on the new engine ------------------------------------------------------------------

# The bias adjustments that the engine applies: of each settlement event and each initial age. The
# draws keep those they were sampled with (dev/ENGINE-SPEC.md R35).
.opal_bias_in_inputs <- function(inputs) {
  list(recruitment = inputs$settlement$bias_adjustment,
       initial = inputs$initial_ages$bias_adjustment)
}

# The engine's inputs of `x` for its draws: with the bias adjustments of the draws.
.opal_draw_inputs <- function(x) {
  inputs <- .opal_object_inputs(x)
  inputs$settlement$bias_adjustment <- x$mcmc$bias_adjustment$recruitment
  inputs$initial_ages$bias_adjustment <- x$mcmc$bias_adjustment$initial
  inputs
}

# Draws that opal stored know their model. Others have only the names of the parameters. An object
# of 0.2.0's engine takes those of another object, as it always did, but not those of the new
# engine, which alone have `bias_adjustment`.
.opal_check_draws_owner <- function(x, mcmc) {
  if (!inherits(mcmc, "opal_mcmc")) return(invisible())
  of_new_engine <- !is.null(mcmc$bias_adjustment)
  # Those in a fit of the class of 0.2.0 do not name their model, but are of its engine.
  own <- if (.opal_is_v7(x)) of_new_engine && identical(mcmc$target_id, x$identity$target) else
    !of_new_engine
  if (!own) {
    .opal_abort("mcmc_other_model", paste(
      "opal_attach_mcmc(): these draws were sampled from another model: its data, configuration,",
      "estimated parameters or bounds differ from those of `x`. Sample `x` with opal_mcmc(x)."))
  }
  # A fit of the class of 0.2.0 has no checksum of its draws.
  if (is.null(mcmc$payload_id) && !of_new_engine) return(invisible())
  if (.opal_obj_hash_matches(mcmc$payload_id, mcmc[setdiff(names(mcmc), "payload_id")])) {
    return(invisible())
  }
  .opal_abort("mcmc_changed", sprintf(paste(
    "opal_attach_mcmc(): these draws, or what is stored with them, were changed after opal stored",
    "them. Give them as they were, or give draws of your own as a list:",
    "opal_attach_mcmc(x, list(samples = mcmc$samples, warmup = mcmc$warmup%s)), with `mcmc` the",
    "changed ones."), if (of_new_engine) ", bias_adjustment = mcmc$bias_adjustment" else ""))
}

# What the names of draws are compared with, as in a runtime of `x`: the names of the estimated
# elements, in the order of the tape, without (`par`) and with the random effects.
.opal_draw_layout <- function(x) {
  name <- names(x$parameters)
  n <- vapply(name, function(p) {
    if (is.null(x$map[[p]])) length(x$parameters[[p]]) else nlevels(x$map[[p]])
  }, 1L)
  zeros <- function(k) stats::setNames(numeric(sum(n[k])), rep(name[k], n[k]))
  list(par = zeros(!name %in% x$random), env = list(last.par.best = zeros(TRUE)))
}

# A function that puts one draw, the values of all estimated elements, into the parameter list.
.opal_draw_parameters <- function(x) {
  before <- 0L
  place <- list()
  for (name in names(x$parameters)) {
    map <- x$map[[name]] %||% factor(seq_along(x$parameters[[name]]))
    place[[name]] <- before + as.integer(map)
    before <- before + nlevels(map)
  }
  function(draw) {
    "[<-" <- ADoverload("[<-")
    parameters <- x$parameters
    for (name in names(parameters)) {
      free <- !is.na(place[[name]])
      parameters[[name]][free] <- draw[place[[name]][free]]
    }
    parameters
  }
}

# The walk of the engine with its history, .opal_engine(keep_history = TRUE), as a function of one
# draw. It is taped once, at `draw`: in plain numbers the walk of a large model takes 0.2 s, most of
# it to look up its tables again, and on the tape a few ms. The values are the same but for rounding
# (at most 3e-6 relative, of a catch not taken that is nearly 0, in 700 draws of five models).
.opal_taped_walk <- function(x, inputs, draw) {
  parameters <- .opal_draw_parameters(x)
  walk <- NULL
  tape <- RTMB::MakeTape(function(p) {
    "c" <- ADoverload("c")
    walk <<- .opal_engine(parameters(p), inputs, keep_history = TRUE)
    # The largest part, which no check and no report reads.
    walk$catch_at_age <<- NULL
    do.call(c, .opal_taped_values(walk))
  }, draw)
  function(draw) .opal_with_values(walk, tape(draw))
}

# The vectors in `x`, a list at any depth, that are on the tape.
.opal_taped_values <- function(x) {
  if (inherits(x, "advector")) return(list(as.vector(x)))
  if (!is.list(x)) return(list())
  do.call(c, c(list(list()), lapply(unname(unclass(x)), .opal_taped_values)))
}

# `x` with the numbers `values` in their place.
.opal_with_values <- function(x, values) {
  used <- 0L
  fill <- function(x) {
    if (inherits(x, "advector")) {
      out <- values[used + seq_along(x)]
      used <<- used + length(x)
      # Names and dimensions.
      kept <- attributes(x)
      kept$class <- NULL
      attributes(out) <- kept
      return(out)
    }
    if (is.list(x)) x[] <- lapply(x, fill)
    x
  }
  fill(x)
}

# The names in opal_estimates() of the parameters `name` of the draws.
.opal_draw_labels <- function(x, name) .opal_draw_elements(x, name)$label

# The same elements, one row (.opal_fit_elements()) for each of `name`.
.opal_draw_elements <- function(x, name, ctx = .opal_names_context_v7(x)) {
  e <- .opal_fit_elements(x, ctx)
  e <- e[!is.na(e$position), , drop = FALSE]
  e <- e[!duplicated(paste(e$block, e$position)), , drop = FALSE]
  several <- e$block %in% e$block[duplicated(e$block)]
  e[match(name, ifelse(several, sprintf("%s[%d]", e$block, e$position), e$block)), , drop = FALSE]
}

# The parameters at a bound at the fitted point (#288), as a data frame like
# the fit check's `at_bounds`. Taken from the current fit check when it has
# them; otherwise (a fit made with check = FALSE, or a check recorded before
# #288) derived from the fitted point, with the gradient stored with the fit
# or, failing that, one evaluated on a separate fresh runtime, so that no
# runtime the caller uses changes state.
.opal_fit_at_bounds <- function(x) {
  none <- .opal_at_bounds(numeric(), numeric(), numeric(), numeric(), logical(), character())
  if (is.null(x$fit$opt)) return(none)
  record <- x$validation$fit
  if (!is.null(record) && .opal_validation_current(x, "fit") &&
      is.data.frame(record$metrics$at_bounds)) {
    return(record$metrics$at_bounds)
  }
  par <- x$fit$opt$par
  gradient <- x$fit$diagnostics$optimisation$gradient
  if (is.null(gradient) || length(gradient) != length(par) ||
      !identical(names(gradient), names(par))) {
    gradient <- tryCatch(as.vector(.opal_saving_memory(opal_rtmb(x, fresh = TRUE))$gr(par)),
                         error = function(e) NULL)
    if (is.null(gradient)) return(none)
  }
  held <- .opal_kkt_held(par, gradient, x$bounds$lower, x$bounds$upper)
  .opal_label_at_bounds(x, .opal_at_bounds(
    par, gradient, x$bounds$lower, x$bounds$upper, held,
    .opal_expand_parameter_names(names(par))))
}
