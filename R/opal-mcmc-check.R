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
# every draw, is the worst. A quantity that is not finite in some draw has neither.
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
.opal_ess_text <- function(ess) format(floor(ess), scientific = FALSE)
.opal_rhat_text <- function(rhat) format(ceiling(rhat * 1e3 - 1e-6) / 1e3, nsmall = 3L)

# Why the check `record` of the draws of `x` failed, for its message: the chains, then the draws.
.opal_mcmc_failed_text <- function(x, record) {
  m <- record$metrics
  if (is.null(m$parameters)) return("")
  limits <- record$settings
  worst <- .opal_chains_worst(m)
  broken <- m$quantities$label[is.na(m$quantities$rhat)]
  why <- c(
    if (x$mcmc$chains < 2L) "only one chain",
    if (!isTRUE(m$sampler_diagnostics_known)) "the diagnostics of the sampler are not known",
    if (isTRUE(m$divergences > 0)) sprintf("%d divergences", as.integer(m$divergences)),
    if (isTRUE(m$treedepth_hits > 0)) {
      sprintf("%d iterations at the largest tree depth", as.integer(m$treedepth_hits))
    },
    if (!isTRUE(worst$max_rhat <= limits$max_rhat)) {
      sprintf("R-hat up to %s ('%s'), above %s", .opal_rhat_text(worst$max_rhat),
              worst$max_rhat_of, limits$max_rhat)
    },
    if (!isTRUE(worst$min_ess >= limits$min_ess)) {
      sprintf("effective sample size down to %s ('%s'), below %s", .opal_ess_text(worst$min_ess),
              worst$min_ess_of, limits$min_ess)
    },
    if (length(broken)) sprintf("'%s' is not finite in every draw", broken[1L]))
  paste0(if (length(why)) paste0(" The chains: ", paste(why, collapse = "; "), "."),
         .opal_draws_failed_text(m$biology))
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
