# What opal_check(scope = "mcmc") judges of the chains, and how it says so: R-hat and effective
# sample size of the parameters and of the quantities of interest. The checks of biology of each
# draw are in opal-validation.R.

# R-hat and the bulk and tail effective sample size of each variable of `draws`, an array of
# iterations by chains by variables.
.opal_draw_diagnostics <- function(draws) {
  as.data.frame(posterior::summarise_draws(posterior::as_draws_array(draws),
                                           "rhat", "ess_bulk", "ess_tail"))
}

# Whether all rows of such a table are within the limits.
.opal_chains_within <- function(table, max_rhat, min_ess) {
  numbers <- as.matrix(table[c("rhat", "ess_bulk", "ess_tail")])
  all(is.finite(numbers)) && all(table$rhat <= max_rhat) &&
    all(pmin(table$ess_bulk, table$ess_tail) >= min_ess)
}

# The quantities of interest whose sampling is judged, on both engines: at every time, whatever the
# table `outputs` asks for, so that the check does not change with what is reported.
.opal_checked_quantities <- c("spawning_biomass", "static_depletion", "dynamic_depletion")

# For the draws of a model `x`, whose inputs of the new engine are `inputs`: `keys(pass)`, a row for
# each quantity and time, and `values(pass)`, their numbers, from the walk of a draw, or on the
# engine of 0.2.0 from its report.
.opal_quantity_reader <- function(x, inputs) {
  if (!.opal_is_v7(x)) {
    name <- paste0(.opal_checked_quantities, "_y")
    return(list(
      values = function(pass) as.numeric(unlist(pass[name])),
      keys = function(pass) {
        element <- unlist(lapply(pass[name], seq_along), use.names = FALSE)
        quantity <- rep(name, lengths(pass[name]))
        data.frame(label = sprintf("%s[%d]", quantity, element), quantity = quantity,
                   element = element)
      }))
  }
  cfg <- x[["config"]]
  n <- length(.opal_checked_quantities)
  cfg$outputs <- data.frame(quantity = .opal_checked_quantities, target = rep(NA_character_, n),
                            age_lower = NA_real_, age_upper = NA_real_, adreport = TRUE,
                            by_partition = FALSE)
  inputs$outputs <- .opal_engine_outputs(cfg, inputs)
  list(
    values = function(pass) unlist(lapply(inputs$outputs, .opal_output_numbers, pass, inputs)),
    keys = function(pass) {
      out <- .opal_output_table(cfg, inputs, pass)[c("quantity", "year", "step", "t")]
      # The last time is the end of the last step, so the start of the one after it.
      steps <- inputs$steps
      last <- nrow(steps)
      per_year <- as.integer(round(1 / steps$dt[last]))
      in_year <- c(steps$step_in_year, steps$step_in_year[last] %% per_year + 1L)
      when <- .opal_step_suffix(out$year, in_year[out$step - steps$step[1L] + 1L], per_year)
      cbind(label = paste0(out$quantity, when), out)
    })
}

# The table of R-hat and effective sample sizes of these quantities: `keys`, and `values` with a row
# for each draw, those of a chain after each other. One that is the same in every draw, such as the
# static depletion before any fishing, was not sampled, so it is left out, as is one that the model
# does not have (NA). Draws of the same value differ by rounding.
.opal_quantity_diagnostics <- function(keys, values, chains) {
  sampled <- vapply(seq_len(ncol(values)), function(k) {
    v <- values[, k]
    if (all(is.na(v) & !is.nan(v))) return(FALSE)
    !all(is.finite(v)) || diff(range(v)) > 1e-10 * max(abs(v))
  }, NA)
  keys <- keys[sampled, , drop = FALSE]
  rownames(keys) <- NULL
  draws <- array(values[, sampled], c(nrow(values) / chains, chains, nrow(keys)))
  numbers <- if (nrow(keys)) .opal_draw_diagnostics(draws) else
    data.frame(rhat = numeric(), ess_bulk = numeric(), ess_tail = numeric())
  numbers <- numbers[c("rhat", "ess_bulk", "ess_tail")]
  # An infinite value has a rank, so R-hat would pass over it.
  numbers[!apply(is.finite(draws), 3L, all), ] <- NA_real_
  cbind(keys, numbers)
}

# The parameter or quantity with the smallest effective sample size, bulk or tail, and the one with
# the largest R-hat, from the `metrics` of a check. NA, which a parameter has that is the same in
# every draw, is the worst: summary() shows it as not known. A quantity that is not finite in some
# draw has neither.
.opal_chains_worst <- function(metrics) {
  p <- metrics$parameters
  q <- metrics$quantities
  q <- q[!is.na(q$rhat), ]
  name <- c(p$label %||% p$variable, q$label)
  rhat <- c(p$rhat, q$rhat)
  ess <- pmin(c(p$ess_bulk, q$ess_bulk), c(p$ess_tail, q$ess_tail))
  low <- order(ess, na.last = FALSE)[1L]
  high <- order(-rhat, na.last = FALSE)[1L]
  list(min_ess = ess[low], min_ess_of = name[low], max_rhat = rhat[high], max_rhat_of = name[high])
}

# As they are printed. Rounded to the side of the limit, so that 399.6 is not "400, below 400".
.opal_ess_text <- function(ess) {
  if (is.na(ess)) "not known" else format(floor(ess), scientific = FALSE)
}
.opal_rhat_text <- function(rhat) {
  if (is.na(rhat)) "not known" else format(ceiling(rhat * 1e3 - 1e-6) / 1e3, nsmall = 3L)
}

# Whether `x` has draws that passed their check and that pass it with the limits `settings` of
# another check too (NULL: of no check). The stored numbers say so, unless that check has other
# tolerances, or they are of an earlier version, without the quantities: then the draws are judged
# again.
.opal_draws_pass <- function(x, settings = NULL) {
  record <- x$validation$mcmc
  if (is.null(x$mcmc) || !isTRUE(record$passes) || !.opal_validation_current(x, "mcmc")) {
    return(FALSE)
  }
  if (is.null(settings)) return(TRUE)
  m <- record$metrics
  tolerances <- c("penalty_tolerance", "catch_tolerance")
  if (is.null(m$quantities) || !identical(record$settings[tolerances], settings[tolerances])) {
    again <- suppressWarnings(do.call(opal_check, c(list(x = x, scope = "mcmc"), settings)))
    return(isTRUE(again$validation$mcmc$passes))
  }
  .opal_chains_within(m$parameters, settings$max_rhat, settings$min_ess) &&
    .opal_chains_within(m$quantities, settings$max_rhat, settings$min_ess)
}

# After a run that failed its check, or was not checked, of an object that had the draws of `old`:
# which draws it has now.
.opal_warn_draws_chosen <- function(kept, old, checked) {
  limits <- old$validation$mcmc$settings
  text <- if (kept) {
    paste("The new draws", if (checked) "failed their check" else "were not checked",
          "and are not used: the object still has the earlier ones, which passed",
          if (checked) "with the same limits." else "their check.", "The new ones are in")
  } else {
    paste0("The object has the new draws now. The earlier ones ",
           if (isTRUE(old$validation$mcmc$passes) && .opal_validation_current(old, "mcmc")) {
             sprintf(paste("passed their check with min_ess = %s and max_rhat = %s, but not with",
                           "the limits of this one, and "),
                     format(limits$min_ess), format(limits$max_rhat))
           }, "are in")
  }
  .opal_warn("mcmc_draws_chosen", paste(text, "`mcmc_history`, as its last element."))
}

# Why a parameter of the draws of `x` has no R-hat, one that does not move, say.
.opal_no_rhat_text <- function(x, parameters) {
  k <- which(is.na(parameters$rhat))[1L]
  if (is.na(k)) return(NULL)
  m <- x$mcmc
  values <- m$samples[seq.int(m$warmup + 1L, dim(m$samples)[1L]), , parameters$variable[k]]
  sprintf(if (diff(range(values)) == 0) "'%s' is the same in every draw" else
    "'%s' has too few iterations for an R-hat", (parameters$label %||% parameters$variable)[k])
}

# "1 divergence", "3 divergences".
.opal_number_of <- function(n, one, several = paste0(one, "s")) {
  paste(format(n, scientific = FALSE), if (n == 1) one else several)
}

# Why the check `record` of the draws of `x` failed, for its message: the chains, then the draws.
.opal_mcmc_failed_text <- function(x, record) {
  m <- record$metrics
  if (is.null(m$parameters)) return("")
  limits <- record$settings
  # Of those that have numbers.
  worst <- .opal_chains_worst(replace(m, "parameters", list(
    m$parameters[!is.na(m$parameters$rhat), ])))
  broken <- m$quantities$label[is.na(m$quantities$rhat)]
  why <- c(
    if (x$mcmc$chains < 2L) "only one chain",
    if (!isTRUE(m$sampler_diagnostics_known)) "the diagnostics of the sampler are not known",
    if (isTRUE(m$divergences > 0)) .opal_number_of(m$divergences, "divergence"),
    if (isTRUE(m$treedepth_hits > 0)) {
      paste(.opal_number_of(m$treedepth_hits, "iteration"), "at the largest tree depth")
    },
    .opal_no_rhat_text(x, m$parameters),
    if (isTRUE(worst$max_rhat > limits$max_rhat)) {
      sprintf("R-hat up to %s ('%s'), above %s", .opal_rhat_text(worst$max_rhat),
              worst$max_rhat_of, limits$max_rhat)
    },
    if (isTRUE(worst$min_ess < limits$min_ess)) {
      sprintf("effective sample size down to %s ('%s'), below %s", .opal_ess_text(worst$min_ess),
              worst$min_ess_of, limits$min_ess)
    },
    if (length(broken)) sprintf("'%s' is not finite in every draw", broken[1L]))
  paste0(if (length(why)) paste0(" The chains: ", paste(why, collapse = "; "), "."),
         .opal_draws_failed_text(m$biology), .opal_chains_advice(x, m, worst, limits))
}

# What to do next about the chains, by what failed: an argument of opal_mcmc() for each.
.opal_chains_advice <- function(x, metrics, worst, limits) {
  short <- isTRUE(worst$max_rhat > limits$max_rhat) || isTRUE(worst$min_ess < limits$min_ess)
  control <- c(if (isTRUE(metrics$divergences > 0)) "adapt_delta = 0.95",
               if (isTRUE(metrics$treedepth_hits > 0)) "max_treedepth = 12")
  again <- c(
    if (x$mcmc$chains < 2L) "chains = 4",
    if (short) "longer chains (larger num_warmup and num_samples)",
    if (length(control)) sprintf("control = list(%s), or a higher value",
                                 paste(control, collapse = ", ")))
  paste0(if (length(again)) paste0(" Sample again with ", .opal_enumerate(again), "."),
         " See \"When the check of the draws fails\" in ?opal_check.")
}

# For summary(): what the current check of the draws of `x` found of the chains, with its limits, or
# NULL. Never a value of a quantity: models are judged on their statistical performance first.
.opal_mcmc_summary <- function(x) {
  record <- x$validation$mcmc
  if (is.null(record$metrics$parameters) || !.opal_validation_current(x, "mcmc")) return(NULL)
  m <- record$metrics
  known <- isTRUE(m$sampler_diagnostics_known)
  c(.opal_chains_worst(m), list(
    divergences = if (known) m$divergences else NA_integer_,
    treedepth_hits = if (known) m$treedepth_hits else NA_integer_,
    limits = record$settings[c("min_ess", "max_rhat")],
    # Not in the check of an earlier version, nor in that of draws without the random effects.
    parameters_only = is.null(m$quantities)))
}

.opal_mcmc_summary_print <- function(s) {
  if (is.null(s)) return(invisible())
  cat(sprintf("Smallest effective sample size: %s ('%s'), limit %s\n", .opal_ess_text(s$min_ess),
              s$min_ess_of, s$limits$min_ess))
  cat(sprintf("Largest R-hat: %s ('%s'), limit %s\n", .opal_rhat_text(s$max_rhat), s$max_rhat_of,
              s$limits$max_rhat))
  if (s$parameters_only) {
    cat("These are of the parameters only, not of spawning biomass and depletion.\n")
  }
  count <- function(n) if (is.na(n)) "not known" else format(n)
  cat("Divergences: ", count(s$divergences), "; iterations at the largest tree depth: ",
      count(s$treedepth_hits), "\n", sep = "")
}
