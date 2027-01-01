# What opal_check(scope = "mcmc") judges of the chains, and how it says so: R-hat and effective
# sample size of the parameters and of the quantities of interest. The checks of biology of each
# draw are in opal-validation.R.

# R-hat and the bulk and tail effective sample size of each variable of `draws`, an array of
# iterations by chains by variables. The posterior package gives no R-hat for some chains that do
# not move but stand at different values, two at two, say: it is infinite, as for the others of that
# kind.
.opal_draw_diagnostics <- function(draws) {
  table <- as.data.frame(posterior::summarise_draws(posterior::as_draws_array(draws),
                                                    "rhat", "ess_bulk", "ess_tail"))
  for (k in which(is.na(table$rhat))) {
    if (.opal_chains_stand(draws[, , k, drop = FALSE])) table$rhat[k] <- Inf
  }
  table
}

# Whether the halves of the chains, which R-hat compares, each have one value, and not all the same.
.opal_chains_stand <- function(draws) {
  n <- nrow(draws)
  if (n < 4L || !all(is.finite(draws))) return(FALSE)
  half <- n %/% 2L
  halves <- cbind(matrix(draws[seq_len(half), , ], half),
                  matrix(draws[seq.int(n - half + 1L, n), , ], half))
  each <- apply(halves, 2L, function(v) diff(range(v)))
  .opal_moves(halves) && !any(each > 1e-10 * max(abs(halves)))
}

# Whether `values` are not all the same. Those of the same draw can differ by rounding.
.opal_moves <- function(values) diff(range(values)) > 1e-10 * max(abs(values))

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

# The table of R-hat and effective sample sizes of these quantities: `keys`, `finite`, whether it is
# so in every draw, and the numbers, from `values` with a row for each draw, those of a chain after
# each other. A quantity that is the same in every draw, such as the static depletion before any fishing,
# was not sampled, so it is left out, as is one that the model does not have (NA).
.opal_quantity_diagnostics <- function(keys, values, chains) {
  sampled <- vapply(seq_len(ncol(values)), function(k) {
    v <- values[, k]
    if (all(is.na(v) & !is.nan(v))) return(FALSE)
    !all(is.finite(v)) || .opal_moves(v)
  }, NA)
  keys <- keys[sampled, , drop = FALSE]
  rownames(keys) <- NULL
  draws <- array(values[, sampled], c(nrow(values) / chains, chains, nrow(keys)))
  numbers <- if (nrow(keys)) .opal_draw_diagnostics(draws) else
    data.frame(rhat = numeric(), ess_bulk = numeric(), ess_tail = numeric())
  numbers <- numbers[c("rhat", "ess_bulk", "ess_tail")]
  finite <- apply(is.finite(draws), 3L, all)
  # An infinite value has a rank, so R-hat would pass over it.
  numbers[!finite, ] <- NA_real_
  cbind(keys, finite = finite, numbers)
}

# The names, R-hat and effective sample size, the smaller of bulk and tail, of all that is judged,
# from the `metrics` of a check, but for quantities that are not finite in some draw.
.opal_chains_judged <- function(metrics) {
  p <- metrics$parameters
  q <- metrics$quantities
  q <- q[q$finite, ]
  data.frame(name = c(p$label %||% p$variable, q$label), rhat = c(p$rhat, q$rhat),
             ess = pmin(c(p$ess_bulk, q$ess_bulk), c(p$ess_tail, q$ess_tail)))
}

# Of these the one with the smallest effective sample size and the one with the largest R-hat. One
# whose number is not known, such as a parameter that is the same in every draw, is the worst.
.opal_chains_worst <- function(judged) {
  low <- order(judged$ess, na.last = FALSE)[1L]
  high <- order(-judged$rhat, na.last = FALSE)[1L]
  list(min_ess = judged$ess[low], min_ess_of = judged$name[low],
       max_rhat = judged$rhat[high], max_rhat_of = judged$name[high])
}

# As they are printed, with the decimals that `limit` has: rounded to its side, so that 399.6 is not
# "400, below 400", and 1.0100001 not "1.010, above 1.01".
.opal_ess_text <- function(ess, limit) {
  if (is.na(ess)) return("not known")
  digits <- .opal_decimals(limit)
  sprintf("%.*f", digits, floor(signif(ess * 10^digits, 15)) / 10^digits)
}
.opal_rhat_text <- function(rhat, limit) {
  if (is.na(rhat)) return("not known")
  digits <- max(3L, .opal_decimals(limit))
  sprintf("%.*f", digits, ceiling(signif(rhat * 10^digits, 15)) / 10^digits)
}
.opal_decimals <- function(x) {
  nchar(sub("^[^.]*[.]?", "", format(x, digits = 15L, scientific = FALSE)))
}

# What the check of the draws of `x` would say with the limits `settings` of another check (NULL: of
# no check): `passes`, the draws passed their check and would pass that one too; and `validation`,
# their check, which is a new one when the stored numbers do not say so: with other tolerances of
# biology, or from an earlier version, without the quantities. That evaluates every draw, so what
# the stored numbers rule out comes first.
.opal_draws_judged <- function(x, settings = NULL) {
  record <- x$validation$mcmc
  judged <- function(passes, validation = record) list(passes = passes, validation = validation)
  if (is.null(x$mcmc) || !isTRUE(record$passes) || !.opal_validation_current(x, "mcmc")) {
    return(judged(FALSE))
  }
  if (is.null(settings)) return(judged(TRUE))
  within <- function(table) .opal_chains_within(table, settings$max_rhat, settings$min_ess)
  m <- record$metrics
  known <- !is.null(m$quantities)
  if (!within(m$parameters) || (known && !within(m$quantities))) return(judged(FALSE))
  tolerances <- c("penalty_tolerance", "catch_tolerance")
  if (known && identical(record$settings[tolerances], settings[tolerances])) return(judged(TRUE))
  limits <- settings[c("max_rhat", "min_ess", tolerances)]
  again <- suppressWarnings(do.call(opal_check, c(list(x = x, scope = "mcmc"), limits)))
  again <- again$validation$mcmc
  judged(isTRUE(again$passes), again)
}

# After a run that failed its check, or was not checked, of an object that had the draws of `old`:
# which draws it has now, and why not the earlier ones. `judged` is .opal_draws_judged() of `old`.
.opal_warn_draws_chosen <- function(judged, old, checked) {
  text <- if (judged$passes) {
    paste("The new draws", if (checked) "failed their check" else "were not checked",
          "and are not used: the object still has the earlier ones, which passed",
          if (checked) "their check and pass with the limits of this one too." else
            "their check.", "The new ones are in")
  } else {
    paste0("The object has the new draws now. The earlier ones ", .opal_earlier_text(judged, old),
           "are in")
  }
  .opal_warn("mcmc_draws_chosen", paste(text, "`mcmc_history`, as its last element."))
}

.opal_earlier_text <- function(judged, old) {
  record <- old$validation$mcmc
  if (!isTRUE(record$passes) || !.opal_validation_current(old, "mcmc")) return("")
  if (identical(judged$validation, record)) {
    return(sprintf(paste("passed their check with min_ess = %s and max_rhat = %s, but not with",
                         "the limits of this one, and "),
                   format(record$settings$min_ess), format(record$settings$max_rhat)))
  }
  paste0("passed their check, but fail it when it is made as for the new ones",
         if (is.null(record$metrics$quantities)) ", also of spawning biomass and depletion", ".",
         .opal_mcmc_reasons(old, judged$validation), " They ")
}

# "1 divergence", "3 divergences".
.opal_number_of <- function(n, one, several = paste0(one, "s")) {
  paste(format(n, scientific = FALSE), if (n == 1) one else several)
}

# Why the check `record` of the draws of `x` failed, for its message: the chains, the draws, and
# what to do next.
.opal_mcmc_failed_text <- function(x, record) {
  if (is.null(record$metrics$parameters)) return("")
  paste0(.opal_mcmc_reasons(x, record), .opal_chains_advice(x, record))
}

.opal_mcmc_reasons <- function(x, record) {
  m <- record$metrics
  limits <- record$settings
  judged <- .opal_chains_judged(m)
  # What is not known has reasons of its own, and the others are judged beside it.
  high <- .opal_chains_worst(judged[is.finite(judged$rhat), ])
  low <- .opal_chains_worst(judged[!is.na(judged$ess), ])
  first <- function(k, text) if (any(k)) sprintf(text, judged$name[which(k)[1L]])
  standing <- .opal_same_in_every_draw(x, m$parameters)
  length(standing) <- nrow(judged)
  standing <- standing %in% TRUE
  broken <- m$quantities$label[m$quantities$finite %in% FALSE]
  # Of fewer the posterior package gives no effective sample size, and of fewer than 4 no R-hat.
  few <- x$mcmc$iter < 6L
  why <- c(
    if (x$mcmc$chains < 2L) "only one chain",
    if (!isTRUE(m$sampler_diagnostics_known)) "the diagnostics of the sampler are not known",
    if (isTRUE(m$divergences > 0)) .opal_number_of(m$divergences, "divergence"),
    if (isTRUE(m$treedepth_hits > 0)) {
      paste(.opal_number_of(m$treedepth_hits, "iteration"), "at the largest tree depth")
    },
    first(standing, "'%s' is the same in every draw"),
    first(judged$rhat %in% Inf, "the chains stand at different values of '%s'"),
    if (few) "too few iterations for an R-hat and an effective sample size" else c(
      first(is.na(judged$rhat) & !standing, "the R-hat of '%s' is not known"),
      first(is.na(judged$ess) & !standing, paste(
        "the effective sample size of '%s' is not known, since nearly all its draws are the same"))),
    if (isTRUE(high$max_rhat > limits$max_rhat)) {
      sprintf("R-hat up to %s ('%s'), above %s", .opal_rhat_text(high$max_rhat, limits$max_rhat),
              high$max_rhat_of, format(limits$max_rhat, digits = 15L))
    },
    if (isTRUE(low$min_ess < limits$min_ess)) {
      sprintf("effective sample size down to %s ('%s'), below %s",
              .opal_ess_text(low$min_ess, limits$min_ess), low$min_ess_of,
              format(limits$min_ess, digits = 15L))
    },
    if (length(broken)) sprintf("'%s' is not finite in every draw", broken[1L]))
  paste0(if (length(why)) paste0(" The chains: ", paste(why, collapse = "; "), "."),
         .opal_draws_failed_text(m$biology))
}

# Which of the sampled `parameters`, the table of a check, never moved.
.opal_same_in_every_draw <- function(x, parameters) {
  m <- x$mcmc
  kept <- seq.int(m$warmup + 1L, dim(m$samples)[1L])
  vapply(parameters$variable, function(v) diff(range(m$samples[kept, , v])) == 0, NA,
         USE.NAMES = FALSE)
}

# What to do next about the chains, by what failed: an argument of opal_mcmc() for each.
.opal_chains_advice <- function(x, record) {
  m <- record$metrics
  limits <- record$settings
  judged <- .opal_chains_judged(m)
  stuck <- any(judged$rhat %in% Inf) || any(.opal_same_in_every_draw(x, m$parameters))
  short <- !stuck && (x$mcmc$iter < 6L || any(judged$rhat > limits$max_rhat, na.rm = TRUE) ||
    any(judged$ess < limits$min_ess, na.rm = TRUE))
  control <- c(if (isTRUE(m$divergences > 0)) "adapt_delta = 0.95",
               if (isTRUE(m$treedepth_hits > 0)) "max_treedepth = 12")
  again <- c(
    if (x$mcmc$chains < 2L) "chains = 4",
    if (short) "longer chains (larger num_warmup and num_samples)",
    if (length(control)) sprintf("control = list(%s), or a higher value",
                                 paste(control, collapse = ", ")))
  paste0(if (stuck) " The sampler could not move: look at the starting values and the bounds.",
         if (length(again)) paste0(" Sample again with ", .opal_enumerate(again), "."),
         " See \"When the check of the draws fails\" in ?opal_check.")
}

# For summary(): what the current check of the draws of `x` found of the chains, with its limits, or
# NULL. Never a value of a quantity: models are judged on their statistical performance first.
.opal_mcmc_summary <- function(x) {
  record <- x$validation$mcmc
  if (is.null(record$metrics$parameters) || !.opal_validation_current(x, "mcmc")) return(NULL)
  m <- record$metrics
  known <- isTRUE(m$sampler_diagnostics_known)
  c(.opal_chains_worst(.opal_chains_judged(m)), list(
    divergences = if (known) m$divergences else NA_integer_,
    treedepth_hits = if (known) m$treedepth_hits else NA_integer_,
    limits = record$settings[c("min_ess", "max_rhat")],
    # Not in the check of an earlier version, nor in that of draws without the random effects.
    parameters_only = is.null(m$quantities)))
}

.opal_mcmc_summary_print <- function(s) {
  if (is.null(s)) return(invisible())
  cat(sprintf("Smallest effective sample size: %s ('%s'), limit %s\n",
              .opal_ess_text(s$min_ess, s$limits$min_ess),
              s$min_ess_of, s$limits$min_ess))
  cat(sprintf("Largest R-hat: %s ('%s'), limit %s\n",
              .opal_rhat_text(s$max_rhat, s$limits$max_rhat), s$max_rhat_of,
              s$limits$max_rhat))
  if (s$parameters_only) {
    cat("These are of the parameters only, not of spawning biomass and depletion.\n")
  }
  count <- function(n) if (is.na(n)) "not known" else format(n)
  cat("Divergences: ", count(s$divergences), "; iterations at the largest tree depth: ",
      count(s$treedepth_hits), "\n", sep = "")
}
