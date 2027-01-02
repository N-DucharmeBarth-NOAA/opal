# Messages and rules for changes opal would otherwise make without saying so
# (#379): a fit's values that init_from() cannot place, the bias adjustment of
# deviations fixed at 0, default priors after a new starting value and the
# bundled WCPO bigeye map and bounds that a parameter layout cannot take.
# CONFIG-SPEC sections 6.2 and 9.

# Bias adjustment of deviations (#359's rule) -------------------------------------

# Deviations and the parameter that holds their bias adjustment b.
.opal_deviation_bias <- c(recruitment_deviation = "recruitment_bias_adjustment",
                          initial_deviation = "initial_bias_adjustment")
.opal_deviation_noun <- c(recruitment_deviation = "recruitment",
                          initial_deviation = "initial-age")

# For each of the parameters rows `rows` (deviations of one parameter), the row
# of its bias adjustment, or NA.
.opal_bias_rows <- function(p, rows) {
  key <- function(i) paste(p$quantity[i], p$version[i], p$target[i], p$group[i], p$index[i],
                           sep = "\r")
  b <- which(p$parameter == .opal_deviation_bias[[p$parameter[rows[1L]]]])
  b[match(key(rows), key(b))]
}

# A name as it is written in a printed call.
.opal_quote <- function(x) encodeString(as.character(x), quote = "\"")

# Steps or age classes as runs of consecutive numbers: "1:3", "5".
.opal_runs <- function(index, sep) {
  index <- sort(unique(index))
  runs <- split(index, cumsum(c(TRUE, diff(index) != 1L)))
  vapply(runs, function(r) {
    if (length(r) == 1L) as.character(r) else paste(r[1L], r[length(r)], sep = sep)
  }, "", USE.NAMES = FALSE)
}

# `index = ` of a printed call.
.opal_index_text <- function(index) {
  runs <- .opal_runs(index, ":")
  if (length(runs) == 1L) return(runs)
  sprintf("c(%s)", paste(runs, collapse = ", "))
}

# A list of steps or age classes in words ("1-44", "1-3, 5 and 7-9").
.opal_index_words <- function(index) .opal_enumerate(.opal_runs(index, "-"), max = 10L)

# Recruitment bias adjustment rows for a configuration that has none, as a
# `bundled` import without `bias_adj_y`: one per deviation, all 1 (what the
# engine takes without rows).
.opal_add_bias_rows <- function(cfg, p) {
  dev <- which(p$parameter == "recruitment_deviation")
  new <- .opal_parameter_rows("recruitment_deviation", "recruitment_bias_adjustment",
                              rep(1, length(dev)),
                              .opal_setting(cfg, "dt"), index = p$index[dev], origin = "user")
  for (column in c("quantity", "version", "target", "group")) new[[column]] <- p[[column]][dev]
  # Appended: the rows the caller matched keep their places.
  .opal_replace_rows(p, rep(FALSE, nrow(p)), new)
}

# parameter_values() on deviations: a deviation that ends up fixed at 0 has no
# variance to correct for, so b = 0 (#359). One with b = 0 that is estimated
# again, or fixed at another value than 0, gets the b = 1 of a deviation. `p`
# is the table after the edit, `old` the one before it, `i` the matched rows.
.opal_verb_deviation_bias <- function(cfg, p, old, i) {
  rows <- which(i)
  rows <- rows[p$parameter[rows] %in% names(.opal_deviation_bias)]
  if (!length(rows)) return(p)
  parameter <- p$parameter[rows[1L]]
  added <- parameter == "recruitment_deviation" &&
    !any(p$parameter == .opal_deviation_bias[[parameter]]) &&
    any(!p$estimate[rows] & p$init[rows] %in% 0)
  if (added) p <- .opal_add_bias_rows(cfg, p)
  b <- .opal_bias_rows(p, rows)
  has <- !is.na(b)
  value <- p$init[b]
  fixed <- !p$estimate[rows]
  was_fixed <- !old$estimate[rows]
  zero <- has & fixed & p$init[rows] %in% 0 & !(value %in% 0)
  freed <- has & !fixed & was_fixed & value %in% 0
  moved <- has & fixed & was_fixed & old$init[rows] %in% 0 & !(p$init[rows] %in% 0) &
    value %in% 0
  if (!any(zero | freed | moved)) return(p)
  p$init[b[zero]] <- 0
  p$init[b[freed | moved]] <- 1
  p$origin[b[zero | freed | moved]] <- "user"
  noun <- .opal_deviation_noun[[parameter]]
  say <- function(changed, to, why, other) {
    sprintf(
      "set the bias adjustment of %d %s deviation(s) to %d: %s. To set another value: cfg <- parameter_values(cfg, %s, init = %d, index = %s)",
      sum(changed), noun, to, why, .opal_quote(.opal_deviation_bias[[parameter]]), other,
      .opal_index_text(p$index[rows[changed]]))
  }
  text <- c(
    if (any(zero)) say(zero, 0L, "fixed at 0, they have no variance to correct for", 1L),
    if (any(freed)) say(freed, 1L, "now estimated (0 is for deviations fixed at 0)", 0L),
    if (any(moved)) say(moved, 1L, "now fixed at another value than 0", 0L))
  .opal_inform("verb_bias_adjustment",
               paste0("parameter_values(): ", paste(text, collapse = "; and "), "."))
  p
}

# opal_setup(): deviations fixed at 0 whose bias adjustment is not 0 (written
# by hand, by an import or before this rule). Said, not changed. An absent
# recruitment bias adjustment is 1 and an absent initial one 0 (the engine's).
.opal_setup_message_bias_fixed <- function(cfg, issue) {
  p <- cfg$parameters
  found <- list()
  b_all <- numeric()
  for (parameter in names(.opal_deviation_bias)) {
    rows <- which(p$parameter == parameter & !p$estimate & p$init %in% 0)
    if (!length(rows)) next
    b <- p$init[.opal_bias_rows(p, rows)]
    b[is.na(b)] <- if (parameter == "recruitment_deviation") 1 else 0
    keep <- !(b %in% 0)
    if (any(keep)) {
      found[[parameter]] <- p$index[rows[keep]]
      b_all <- c(b_all, b[keep])
    }
  }
  if (!length(found)) return(invisible(NULL))
  what <- paste(vapply(names(found), function(x) {
    sprintf("%d %s deviation(s)", length(found[[x]]), .opal_deviation_noun[[x]])
  }, ""), collapse = " and ")
  calls <- paste(vapply(names(found), function(x) {
    .opal_bias_fixed_call(p, x, found[[x]])
  }, ""), collapse = "; ")
  sigma <- p$init[p$parameter == "sigma_r"]
  size <- if (length(sigma) && all(is.finite(sigma))) {
    changes <- 100 * (1 - exp(-b_all * max(sigma)^2 / 2))
    change <- changes[which.max(abs(changes))]
    sprintf(", %s%s%% %s at sigma_R = %s", if (length(unique(b_all)) > 1L) "up to " else "",
            if (abs(change) < 1) "less than 1" else format(round(abs(change))),
            if (change >= 0) "lower" else "higher",
            format(max(sigma)))
  } else ""
  .opal_inform("setup_bias_adjustment_fixed", sprintf(
    "%s are fixed at 0 with a bias adjustment other than 0, which multiplies those numbers by exp(-b sigma_R^2 / 2)%s, although they have no variance to correct for. For none, %s.",
    what, size, calls))
}

# How to set the adjustment of the deviations `index` of `deviation` to 0.
# Without rows: fixing the recruitment deviations again writes them; where only
# some rows are missing, they are added by hand.
.opal_bias_fixed_call <- function(p, deviation, index) {
  parameter <- .opal_deviation_bias[[deviation]]
  rows <- p$index[p$parameter == parameter]
  if (all(index %in% rows)) {
    return(sprintf("run cfg <- parameter_values(cfg, %s, init = 0, index = %s)",
                   .opal_quote(parameter), .opal_index_text(index)))
  }
  if (!length(rows)) {
    return(sprintf("run cfg <- parameter_values(cfg, %s, estimate = FALSE, index = %s)",
                   .opal_quote(deviation), .opal_index_text(index)))
  }
  sprintf("give cfg$parameters rows '%s' at 0 for index %s", parameter,
          .opal_index_words(index))
}

# Default priors -----------------------------------------------------------------

# The prior columns the default rules would write for rows `i` at their `init`,
# whatever prior they have now; rows without a rule keep "none".
.opal_default_prior_of <- function(cfg, p, i) {
  rows <- p[i, , drop = FALSE]
  rows$prior <- rep("none", nrow(rows))
  rows$origin <- rep("user", nrow(rows))
  .opal_default_priors(rows, .opal_setting(cfg, "dt"), cfg)$rows
}

# Equal but for rounding, relative to the numbers: a catchability can be 1e-12.
.opal_same_number <- function(x, y) abs(x - y) <= 1e-12 * pmax(abs(x), abs(y))

# Which of the matched rows have the default preset's prior, centred by its own
# rule on their current starting value. No column records who wrote a prior, so
# it is recognised by what it says (type, centre, SD and weight 1).
.opal_has_default_prior <- function(cfg, i) {
  p <- cfg$parameters
  out <- logical(nrow(p))
  if (.opal_setting(cfg, "preset") != "default") return(out)
  i <- which(i & p$prior != "none")
  if (!length(i)) return(out)
  d <- .opal_default_prior_of(cfg, p, i)
  out[i] <- d$prior != "none" & d$prior == p$prior[i] &
    .opal_same_number(d$prior_par1, p$prior_par1[i]) &
    .opal_same_number(d$prior_par2, p$prior_par2[i]) & p$prior_lambda[i] %in% 1
  out %in% TRUE
}

# parameter_values(init = ): the default priors of rows `default` (from
# .opal_has_default_prior() before the edit) move with the new starting value.
.opal_verb_move_priors <- function(cfg, default) {
  p <- cfg$parameters
  i <- which(default)
  if (!length(i)) return(cfg)
  d <- .opal_default_prior_of(cfg, p, i)
  moved <- which(d$prior != "none" & !(d$prior_par1 %in% NA) & d$prior_par1 != p$prior_par1[i])
  if (!length(moved)) return(cfg)
  old <- p$prior_par1[i[moved]]
  # A move that is only rounding is made (the prior stays on `init`) unsaid.
  same <- .opal_same_number(d$prior_par1[moved], old)
  p$prior[i[moved]] <- d$prior[moved]
  p$prior_par1[i[moved]] <- d$prior_par1[moved]
  p$prior_par2[i[moved]] <- d$prior_par2[moved]
  cfg$parameters <- p
  if (all(same)) return(cfg)
  j <- i[moved][!same]
  old <- old[!same]
  # A row's name in words and in a call of priors().
  keys <- function(k) {
    r <- p[k, ]
    x <- c(if (!is.na(r$version)) c(version = r$version),
           if (!is.na(r$target)) c(target = r$target))
    if (r$group != .opal_default_group) x <- c(x, group = r$group)
    x
  }
  several <- function(k) sum(p$parameter == p$parameter[k] & p$version %in% p$version[k] &
                               p$target %in% p$target[k] & p$group == p$group[k]) > 1L
  # A selectivity row's slot name; a slot the form does not read (kind
  # "unused") is not named.
  slot <- kind <- rep(NA_character_, length(j))
  for (n in which(p$parameter[j] == "selectivity")) {
    k <- j[n]
    v <- cfg$versions
    form <- v$form[v$quantity == p$quantity[k] & v$version %in% p$version[k]]
    slots <- .opal_form_slots(p$quantity[k], form[1L])
    if (is.null(slots)) next
    # `selectivity_age` rows show the age names (a50, ...).
    slot[n] <- .opal_slot_display(slots$slot[p$index[k]], form[1L], p$quantity[k])
    kind[n] <- slots$kind[p$index[k]]
  }
  said <- !(kind %in% "unused")
  if (!any(said)) return(cfg)
  j <- j[said]
  slot <- slot[said]
  old <- old[said]
  label <- vapply(seq_along(j), function(n) {
    k <- j[n]
    x <- keys(k)
    extra <- c(if (length(x)) sprintf("%s '%s'", names(x), x),
               if (!is.na(slot[n])) sprintf("slot '%s'", slot[n])
               else if (several(k)) sprintf("index %d", p$index[k]))
    paste0(p$parameter[k], if (length(extra)) sprintf(" (%s)", paste(extra, collapse = ", ")))
  }, "")
  k <- j[1L]
  x <- keys(k)
  other <- any(p$parameter == p$parameter[k] & p$quantity != p$quantity[k])
  # Without `group`, priors() would also take another group's rows.
  if (p$group[k] == .opal_default_group &&
      any(p$parameter == p$parameter[k] & p$group != p$group[k])) {
    x <- c(x, group = p$group[k])
  }
  args <- c(.opal_quote(p$parameter[k]),
            if (other) sprintf("quantity = %s", .opal_quote(p$quantity[k])),
            if (length(x)) sprintf("%s = %s", names(x), .opal_quote(x)),
            if (!is.na(slot[1L])) sprintf("slot = %s", .opal_quote(slot[1L]))
            else if (several(k)) sprintf("index = %d", p$index[k]),
            sprintf("prior = %s", .opal_quote(p$prior[k])),
            sprintf("par1 = %s", format(old[1L], digits = 17L)),
            sprintf("par2 = %s", format(p$prior_par2[k], digits = 17L)))
  one <- length(j) == 1L
  # One short line: a build can make many such calls. The priors() call that
  # keeps the old centre goes on the condition, not into the text.
  cnd <- .opal_condition("verb_prior_moved", sprintf(
    "parameter_values(): default %s of %s moved with the new start (see ?parameter_values).",
    if (one) "prior" else "priors", .opal_enumerate(label)), "message")
  cnd$restore <- sprintf("cfg <- priors(cfg, %s)", paste(args, collapse = ", "))
  message(cnd)
  cfg
}

# init_from() --------------------------------------------------------------------

# The elements of a 0.2.0 parameter `name`, in layout `lay`, that the model
# would use and that differ from what it takes without a row: these are lost
# when the configuration has no row for them.
.opal_init_lost <- function(name, value, lay, missing, cfg, ctx, fit_data = NULL) {
  if (!any(missing)) return(missing)
  comps <- cfg$data$compositions
  unused <- function(default) missing & abs(value - default) > 1e-8
  # Composition dispersion, for a fleet with that composition type. A fitted
  # Dirichlet or Dirichlet-multinomial model (switch 2 or 3) used every value
  # (a theta of 1 is not a multinomial); another fitted model used none. A
  # parameter list does not say: values other than 0 are reported.
  # Only fleets whose compositions are used by the configuration and, for a
  # fitted object, were used by the fit.
  dispersed <- function(type, prefix) {
    fleets <- lay$target %in% .opal_used_compositions(cfg, type)
    if (is.null(fit_data)) return(unused(0) & fleets)
    f <- seq_along(missing)
    fitted <- f %in% fit_data[[paste0(prefix, "_fishery")]] &
      !(f %in% which(fit_data$removal_switch_f == 1))
    missing & fleets & fitted & isTRUE(fit_data[[paste0(prefix, "_switch")]] %in% c(2, 3))
  }
  switch(
    name,
    # An initial F of 0 has the effect of the 1e-8 taken without a row.
    log_init_F_f = missing & exp(value) > 1e-8 * (1 + 1e-6),
    init_rdev_a = , log_k_mult = unused(0),
    log_lf_tau = dispersed("length", "lf"),
    log_wf_tau = dispersed("weight", "wf"),
    par_sel = {
      # Only the slots the fleet's active selectivity form reads (the logistic
      # form writes six and reads two).
      fleet <- rep(seq_len(ctx$n_fishery), length.out = length(missing))
      read <- vapply(seq_along(missing), function(i) {
        f <- fleet[i]
        kind <- .opal_form_slots(ctx$sel_quantity[f], ctx$sel_form[f])$kind[lay$index[i]]
        !(kind %in% c("unused", NA))
      }, NA)
      missing & read
    },
    missing)
}

# The fleets with compositions of `type` that the model reads: observations
# inside the calendar and a likelihood row that is not `use = FALSE`.
.opal_used_compositions <- function(cfg, type) {
  d <- cfg$data$compositions
  d <- d[d$type == type, , drop = FALSE]
  tm <- cfg$timing[cfg$timing$process == "composition", , drop = FALSE]
  key <- function(target, x) paste(target, x$year, x$month, x$season, sep = "\r")
  fleets <- unique(as.character(d$fleet[!is.na(tm$step[match(key(d$fleet, d),
                                                            key(tm$target, tm))])]))
  lk <- cfg$likelihood[cfg$likelihood$component == paste0(type, "_composition"), , drop = FALSE]
  fleets[vapply(fleets, function(f) {
    use <- lk$use[lk$target %in% f]
    !length(use) || any(use %in% TRUE)
  }, NA)]
}

.opal_init_labels <- c(
  log_B0 = "unfished spawning biomass", log_h = "steepness",
  log_sigma_r = "recruitment variability", log_cpue_q = "catchability",
  cpue_creep = "catchability creep", log_cpue_tau = "index extra SD",
  log_cpue_omega = "index hyperstability", log_lf_tau = "length composition dispersion",
  log_wf_tau = "weight composition dispersion", rdev_y = "recruitment deviations",
  init_rdev_a = "initial-age deviations", log_init_F_f = "initial fishing mortality",
  par_sel = "selectivity", log_k_mult = "growth K multipliers",
  bias_adj_y = "recruitment bias adjustment",
  init_bias_adj_a = "initial-age bias adjustment")

.opal_init_growth <- c("log_L1", "log_L2", "log_k", "log_CV1", "log_CV2", "log_SD1",
                       "log_SD2", "log_L0", "log_rmax", "log_k_gc", "t50_gc", "richards_b")

# What is lost of one parameter of the fit: its 0.2.0 `name` and the elements
# (layout rows `lay` and their positions) the configuration has no row for.
.opal_init_item <- function(name, lay, lost) {
  list(name = name, parameter = .opal_legacy_spec(name)$parameter,
       version = lay$version[lost], target = lay$target[lost], index = lay$index[lost])
}

# One phrase of the message.
.opal_init_lost_text <- function(x) {
  label <- if (x$name %in% names(.opal_init_labels)) .opal_init_labels[[x$name]]
    else if (x$name %in% .opal_init_growth) "growth" else "biology"
  where <- if (x$name %in% c("init_rdev_a", "init_bias_adj_a")) {
    sprintf(", age classes %s", .opal_index_words(x$index))
  } else if (x$name %in% c("rdev_y", "bias_adj_y")) {
    sprintf(", steps %s", .opal_index_words(x$index))
  } else if (x$name %in% c("log_init_F_f", "log_lf_tau", "log_wf_tau")) {
    sprintf(" of %s", .opal_enumerate(x$target, quote = TRUE))
  } else if (x$name == "par_sel") {
    sprintf(" of version %s", .opal_enumerate(x$version, quote = TRUE))
  } else ""
  # The engine's name, except where a fit was placed by the names of the configuration.
  paste0(label, if (is.null(x$by_name)) sprintf(" (%s)", x$name), where)
}

# The rows of `parameters` to add by hand, where no single call writes them
# without changing anything else.
.opal_init_rows_text <- function(x) {
  # The model needs an adjustment row for every deviation, not only those named.
  if (x$name %in% c("bias_adj_y", "init_bias_adj_a")) {
    initial <- x$name == "init_bias_adj_a"
    return(sprintf("'%s' (one row for every %s: the fit's `%s` at index %s, %d at the others)",
                   x$parameter, if (initial) "age class" else "recruitment deviation", x$name,
                   .opal_index_words(x$index), if (initial) 0L else 1L))
  }
  keys <- c(if (any(!is.na(x$version))) {
    sprintf("version %s", .opal_enumerate(x$version[!is.na(x$version)], quote = TRUE))
  }, if (any(!is.na(x$target))) {
    sprintf("target %s", .opal_enumerate(x$target[!is.na(x$target)], quote = TRUE))
  }, sprintf("index %s", .opal_index_words(x$index)))
  sprintf("'%s' (%s)", x$parameter, paste(keys, collapse = ", "))
}

.opal_call_vector <- function(x) {
  number <- vapply(x, format, "", digits = 15L, USE.NAMES = FALSE)
  sprintf("c(%s)", paste(sprintf("%s = %s", .opal_quote(names(x)), number), collapse = ", "))
}

# The calls of initial_state() and weights() that add the missing rows and
# change nothing else. Returns list(calls, rows): the items no call covers are
# described as rows.
.opal_init_calls <- function(cfg, items, fit_data) {
  p <- cfg$parameters
  calls <- args <- character()
  done <- logical(length(items))
  name <- vapply(items, function(x) x$name, "")
  k <- match("log_init_F_f", name)
  if (!is.na(k)) {
    # initial_state(initial_f = ) replaces every row by a fixed one without a
    # prior, one per fishery named.
    old <- p[p$parameter == "initial_f", , drop = FALSE]
    fisheries <- .opal_config_fisheries(cfg)
    # ... so it is printed only where the rows that exist are as it writes them
    # (bounds, phase, share and prior too).
    plain <- all(old$target %in% fisheries)
    if (plain && nrow(old)) {
      written <- .opal_parameter_rows("initial_state", "initial_f", old$init,
                                      .opal_setting(cfg, "dt"), target = old$target,
                                      origin = "user")
      same <- setdiff(intersect(names(old), names(written)), c("init", "origin"))
      plain <- isTRUE(all.equal(old[same], written[same], check.attributes = FALSE))
    }
    if (plain && all(items[[k]]$target %in% fisheries)) {
      need <- union(items[[k]]$target,
                    .opal_setup_fished_fleets(cfg, setdiff(fisheries, old$target)))
      fleets <- fisheries[fisheries %in% c(old$target, need)]
      value <- old$init[match(fleets, old$target)]
      value[is.na(value)] <- 0.1
      args <- c(args, paste("initial_f =", .opal_call_vector(stats::setNames(value, fleets))))
      done[k] <- TRUE
    }
  }
  k <- match("init_rdev_a", name)
  if (!is.na(k) && !any(p$parameter %in% c("initial_deviation", "initial_bias_adjustment")) &&
      !is.null(.opal_setting(cfg, "n_age"))) {
    args <- c(args, "deviations = TRUE")
    done[k] <- TRUE
  }
  if (length(args)) {
    calls <- sprintf("cfg <- initial_state(cfg, method = %s, %s)",
                     .opal_quote(.opal_setting(cfg, "initial_state") %||% "equilibrium"),
                     paste(args, collapse = ", "))
  }
  types <- c(log_lf_tau = "length", log_wf_tau = "weight")
  for (k in which(name %in% names(types))) {
    type <- types[[name[k]]]
    component <- paste0(type, "_composition")
    lk <- cfg$likelihood
    targets <- unique(items[[k]]$target)
    # On the new engine each fleet has its own distribution, that of the fit.
    if (isTRUE(items[[k]]$by_fleet)) {
      of <- split(items[[k]]$target, factor(items[[k]]$distribution, unique(items[[k]]$distribution)))
      calls <- c(calls, sprintf(
        "cfg <- weights(cfg, %s, target = c(%s), distribution = %s)", .opal_quote(component),
        vapply(of, function(x) paste(.opal_quote(unique(x)), collapse = ", "), ""),
        .opal_quote(names(of))))
      done[k] <- TRUE
      next
    }
    switch_value <- fit_data[[paste0(substr(type, 1L, 1L), "f_switch")]]
    # The fitted model's distribution, else `cfg`'s when it has a dispersion,
    # else the Dirichlet-multinomial (the only way to give the value rows).
    distribution <- if (isTRUE(switch_value %in% c(2, 3))) {
      rep(c("dirichlet", "dirichlet_multinomial")[switch_value - 1], length(targets))
    } else {
      d <- lk$distribution[match(paste(component, targets), paste(lk$component, lk$target))]
      d[!d %in% c("dirichlet", "dirichlet_multinomial")] <- "dirichlet_multinomial"
      d
    }
    # A call that leaves the component with two distributions stops
    # opal_setup(): the rows are then named instead.
    others <- lk$distribution[lk$component == component & lk$use %in% TRUE &
                                !lk$target %in% targets]
    if (length(unique(c(distribution, others))) > 1L) next
    calls <- c(calls, sprintf(
      "cfg <- weights(cfg, %s, target = c(%s), distribution = %s)", .opal_quote(component),
      paste(.opal_quote(targets), collapse = ", "), .opal_quote(distribution[1L])))
    done[k] <- TRUE
  }
  list(calls = calls, rows = items[!done])
}

# The message of init_from().
.opal_init_message <- function(cfg, items, fit_data) {
  # A parameter list does not say whether its dispersion was used: no call.
  maybe <- is.null(fit_data) &
    vapply(items, function(x) x$name %in% c("log_lf_tau", "log_wf_tau"), NA)
  how <- .opal_init_calls(cfg, items[!maybe], fit_data)
  text <- c(
    if (length(how$calls)) {
      sprintf("To keep them, run %s and then init_from() again.", paste(how$calls, collapse = "; "))
    },
    if (length(how$rows)) {
      sprintf("%s add rows to cfg$parameters for %s, then call init_from() again.",
              if (length(how$calls)) "Also" else "To keep them,",
              paste(vapply(how$rows, .opal_init_rows_text, ""), collapse = "; "))
    },
    if (any(maybe)) {
      "The composition dispersion values matter only if the fitted model was Dirichlet or Dirichlet-multinomial; a parameter list does not say (give init_from() the fitted object)."
    })
  .opal_inform("init_from_no_rows", sprintf(
    "init_from(): `cfg` has no rows for some of the fit's parameters, so these values are not carried over: %s. %s See ?init_from.",
    paste(vapply(items, .opal_init_lost_text, ""), collapse = "; "), paste(text, collapse = " ")))
}

# init_from() put values into deviation rows: `rows` of the new table `pt`
# (`old` the one before), `position` their places in the fit's element. A fixed
# deviation and its b belong together (#359).
# * A fitted object states b: its vector, or the engine's default (recruitment
#   1, initial ages 0). Every fixed deviation that is not 0 after the call, or
#   changed in it, takes it; without bias adjustment rows a differing b cannot
#   be placed and is `lost`. One that was 0 and stays 0 keeps its b.
# * A parameter list states none: a fixed deviation that goes from 0 to another
#   value has b = 0 replaced by 1 (as parameter_values()), one that goes to 0
#   gets b = 0.
.opal_init_deviation_bias <- function(pt, old, rows, position, fit_data) {
  none <- list(table = pt, up = 0L, down = 0L, lost = NULL)
  if (!length(rows) || !pt$parameter[rows[1L]] %in% names(.opal_deviation_bias)) return(none)
  initial <- pt$parameter[rows[1L]] == "initial_deviation"
  b <- .opal_bias_rows(pt, rows)
  fixed <- !pt$estimate[rows]
  value <- pt$init[rows]
  before <- old$init[rows]
  have <- pt$init[b]
  has <- !is.na(b)
  lost <- NULL
  if (is.null(fit_data)) {
    up <- has & fixed & before %in% 0 & !(value %in% 0) & have %in% 0
    down <- has & fixed & !(before %in% 0) & value %in% 0 & !(have %in% 0)
    pt$init[b[up]] <- 1
    pt$init[b[down]] <- 0
    take <- up | down
  } else {
    name <- if (initial) "init_bias_adj_a" else "bias_adj_y"
    default <- if (initial) 0 else 1
    source <- fit_data[[name]]
    fit_b <- if (length(source) >= max(position)) source[position] else rep(default, length(rows))
    changed <- !((value == before) %in% TRUE)
    wanted <- fixed & (!(value %in% 0) | changed)
    take <- has & wanted & abs(have - fit_b) > 1e-12
    pt$init[b[take]] <- fit_b[take]
    up <- take
    down <- logical(length(rows))
    gone <- !has & wanted & abs(fit_b - default) > 1e-8
    if (any(gone)) {
      lost <- list(name = name, parameter = .opal_deviation_bias[[pt$parameter[rows[1L]]]],
                   version = rep(NA_character_, sum(gone)),
                   target = rep(NA_character_, sum(gone)), index = pt$index[rows[gone]])
    }
  }
  pt$origin[b[take]] <- "user"
  list(table = pt, up = sum(up), down = sum(down), lost = lost)
}

# `up` and `down`: numbers of changed adjustments by deviation parameter.
.opal_init_bias_message <- function(up, down, fit_data) {
  what <- function(n) {
    paste(sprintf("%d %s", n, .opal_deviation_noun[names(n)]), collapse = " and ")
  }
  text <- if (is.null(fit_data)) {
    paste0(
      "set the bias adjustment of ",
      paste(c(if (length(up)) sprintf("%s deviation(s) to 1: they were fixed at 0 and now have another value",
                                      what(up)),
              if (length(down)) sprintf("%s deviation(s) to 0: they are now fixed at 0", what(down))),
            collapse = "; and of "),
      ". A parameter list has no bias adjustment; give init_from() the fitted object to take the fit's.")
  } else {
    sprintf("took the bias adjustment of %s deviation(s) from the fit: they are fixed, and a value belongs with its adjustment.",
            what(up))
  }
  .opal_inform("verb_bias_adjustment", paste0("init_from(): ", text))
}

# Deviations that are 0 in the fitted object and that `cfg` holds at 0 (fixed,
# or without a row) with another bias adjustment than the fit's: nothing is
# changed, but the objective differs. `row`: the row of each element of the
# fit's `value`, NA without one.
.opal_init_kept_bias <- function(pt, old, row, value, name, fit_data) {
  initial <- name == "init_rdev_a"
  default <- if (initial) 0 else 1
  source <- fit_data[[if (initial) "init_bias_adj_a" else "bias_adj_y"]]
  n <- length(value)
  fit_b <- if (length(source) >= n) source[seq_len(n)] else rep(default, n)
  have <- rep(default, n)
  none <- rep(TRUE, n)  # no adjustment row in `cfg`
  at <- which(!is.na(row))
  if (length(at)) {
    b <- .opal_bias_rows(pt, row[at])
    have[at[!is.na(b)]] <- pt$init[b[!is.na(b)]]
    none[at[!is.na(b)]] <- FALSE
  }
  held <- is.na(row) | (old$init[row] %in% 0 & !pt$estimate[row])
  differ <- which(value %in% 0 & held & abs(have - fit_b) > 1e-8)
  if (!length(differ)) return(NULL)
  list(index = differ, fit = unique(fit_b[differ]), cfg = unique(have[differ]),
       none = any(none[differ]))
}

# `kept`: .opal_init_kept_bias() by deviation parameter.
.opal_init_kept_bias_message <- function(kept) {
  if (!length(kept)) return(invisible(NULL))
  value <- function(x) if (length(x) == 1L) format(x) else "several values"
  what <- vapply(names(kept), function(parameter) {
    k <- kept[[parameter]]
    sprintf("%d %s deviation(s), '%s' at index %s: %s in the fit, %s in `cfg`",
            length(k$index), .opal_deviation_noun[[parameter]], .opal_deviation_bias[[parameter]],
            .opal_index_words(k$index), value(k$fit), value(k$cfg))
  }, "")
  # Where `cfg` has no adjustment row there is none to set: say what adds it.
  add <- c(initial_deviation = "initial_state(cfg, deviations = TRUE)",
           recruitment_deviation = "parameter_values(cfg, \"recruitment_deviation\", estimate = FALSE)")
  add <- add[names(kept)[vapply(kept, function(k) k$none, NA)]]
  first <- if (length(add)) sprintf(
    " Where `cfg` has no such rows, add them first with %s and call init_from() again.",
    paste(add, collapse = " and ")) else ""
  .opal_inform("init_from_bias_kept", sprintf(
    "init_from(): the fit used another bias adjustment than `cfg` on deviations that are 0 in the fit and held at 0 in `cfg` (%s). `cfg` keeps its own, so its starting objective can differ from the fit's although no parameter does. To use the fit's, give those adjustment rows the fit's values.%s",
    paste(what, collapse = "; "), first))
}

# Bundled WCPO bigeye model --------------------------------------------------------

# opal_build() of model = "baseline" with parameters of another layout: the map
# and bounds that were not supplied come from get_map() and get_bounds(), not
# from the bundled SC22 ones. `supplied` says which of the two the user gave.
.opal_message_bundled_unused <- function(parameters, map, supplied, default_parameters,
                                         given = character()) {
  # From the map: a random block is not among the object's parameters.
  n_sel <- if (is.null(parameters$par_sel)) 0L else if (is.null(map$par_sel)) {
    length(parameters$par_sel)
  } else nlevels(factor(map$par_sel))
  bundled <- .load_bundled_object("opal_baseline_parameters")
  added <- setdiff(names(parameters), names(bundled))
  removed <- setdiff(names(bundled), names(parameters))
  common <- intersect(names(parameters), names(bundled))
  changed <- common[lengths(parameters)[common] != lengths(bundled)[common]]
  how <- c(
    if (length(added)) sprintf("%s added", paste(added, collapse = ", ")),
    if (length(removed)) sprintf("%s absent", paste(removed, collapse = ", ")),
    if (length(changed)) sprintf("%s of another size", paste(changed, collapse = ", ")))
  if (!length(how)) how <- "order or shape"
  what <- c(map = "map", bounds = "bounds")[!supplied]
  bundled_map <- .load_bundled_object("opal_baseline_map")
  n_bundled <- nlevels(bundled_map$par_sel)
  # The call that keeps the bundled map for the bundled blocks, and get_map()'s
  # for the added ones, with every argument it needs.
  keep <- ""
  if (!supplied[["map"]] && !length(changed) && length(intersect(names(bundled_map), common))) {
    object <- if (default_parameters) "get_parameters(data, \"baseline\")" else "parameters"
    bundled_text <- if (length(removed)) {
      sprintf("opal_baseline_map[intersect(names(opal_baseline_map), names(%s))]", object)
    } else "opal_baseline_map"
    also <- c(given, if (supplied[["bounds"]]) "bounds")
    keep <- sprintf(
      " To keep the bundled map: opal_obj(data, parameters = %s, map = utils::modifyList(get_map(%s), %s), model = \"baseline\")%s.",
      object, object, bundled_text,
      if (length(also)) sprintf(" (also give your %s as before%s)",
                                .opal_enumerate(sprintf("`%s`", also), max = 10L),
                                if (supplied[["bounds"]]) "; `bounds` must match this map" else "")
      else "")
  }
  .opal_inform("obj_bundled_map_unused", sprintf(
    "opal_obj(): the bundled map and bounds of model = \"baseline\" are for its own parameter layout; these parameters differ (%s), so the %s %s from %s and %d selectivity values are estimated (bundled: %d).%s",
    paste(how, collapse = "; "),
    paste(what, collapse = " and "), if (identical(unname(what), "map")) "comes" else "come",
    paste(c(map = "get_map()", bounds = "get_bounds()")[names(what)], collapse = " and "),
    n_sel, n_bundled, keep))
}
