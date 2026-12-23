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

# `index = ` of a printed call.
.opal_index_text <- function(index) {
  index <- sort(unique(index))
  if (length(index) > 2L && all(diff(index) == 1L)) {
    return(sprintf("%d:%d", index[1L], index[length(index)]))
  }
  if (length(index) == 1L) return(as.character(index))
  sprintf("c(%s)", paste(index, collapse = ", "))
}

# A list of steps or age classes in words ("1-44", "1, 3 and 5").
.opal_index_words <- function(index) {
  index <- sort(unique(index))
  if (length(index) > 2L && all(diff(index) == 1L)) {
    return(sprintf("%d-%d", index[1L], index[length(index)]))
  }
  .opal_enumerate(index)
}

# parameter_values() on deviations: a deviation that ends up fixed at 0 has no
# variance to correct for, so b = 0 (#359); one that is freed again gets the
# b = 1 of an estimated deviation back. `p` is the table after the edit,
# `before` its `estimate` column before it, `i` the matched rows.
.opal_verb_deviation_bias <- function(p, before, i) {
  rows <- which(i)
  rows <- rows[p$parameter[rows] %in% names(.opal_deviation_bias)]
  if (!length(rows)) return(p)
  parameter <- p$parameter[rows[1L]]
  b <- .opal_bias_rows(p, rows)
  has <- !is.na(b)
  value <- p$init[b]
  zero <- has & !p$estimate[rows] & p$init[rows] %in% 0 & !(value %in% 0)
  freed <- has & p$estimate[rows] & !before[rows] & value %in% 0
  if (!any(zero) && !any(freed)) return(p)
  p$init[b[zero]] <- 0
  p$init[b[freed]] <- 1
  p$origin[b[zero | freed]] <- "user"
  noun <- .opal_deviation_noun[[parameter]]
  say <- function(changed, to, why, other) {
    sprintf(
      "set the bias adjustment of %d %s deviation(s) to %d: %s. To set another value: cfg <- parameter_values(cfg, \"%s\", init = %d, index = %s)",
      sum(changed), noun, to, why, .opal_deviation_bias[[parameter]], other,
      .opal_index_text(p$index[rows[changed]]))
  }
  text <- c(
    if (any(zero)) say(zero, 0L, "fixed at 0, they have no variance to correct for", 1L),
    if (any(freed)) say(freed, 1L, "now estimated (0 is for deviations fixed at 0)", 0L))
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
    sprintf("cfg <- parameter_values(cfg, \"%s\", init = 0, index = %s)",
            .opal_deviation_bias[[x]], .opal_index_text(found[[x]]))
  }, ""), collapse = "; ")
  sigma <- p$init[p$parameter == "sigma_r"]
  size <- if (length(sigma) && all(is.finite(sigma))) {
    b <- b_all[which.max(abs(b_all))]
    change <- 100 * (1 - exp(-b * max(sigma)^2 / 2))
    sprintf(", %s%s%% %s at sigma_R = %s", if (length(unique(b_all)) > 1L) "up to " else "",
            format(round(abs(change))), if (change >= 0) "lower" else "higher",
            format(max(sigma)))
  } else ""
  .opal_inform("setup_bias_adjustment_fixed", sprintf(
    "%s are fixed at 0 with a bias adjustment other than 0, which multiplies those numbers by exp(-b sigma_R^2 / 2)%s, although they have no variance to correct for. For none: %s.",
    what, size, calls))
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
  out[i] <- d$prior != "none" & d$prior == p$prior[i] & d$prior_par1 == p$prior_par1[i] &
    d$prior_par2 == p$prior_par2[i] & p$prior_lambda[i] %in% 1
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
  p$prior[i[moved]] <- d$prior[moved]
  p$prior_par1[i[moved]] <- d$prior_par1[moved]
  p$prior_par2[i[moved]] <- d$prior_par2[moved]
  cfg$parameters <- p
  j <- i[moved]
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
  label <- vapply(j, function(k) {
    x <- keys(k)
    extra <- c(if (length(x)) sprintf("%s '%s'", names(x), x),
               if (several(k)) sprintf("index %d", p$index[k]))
    paste0(p$parameter[k], if (length(extra)) sprintf(" (%s)", paste(extra, collapse = ", ")))
  }, "")
  k <- j[1L]
  x <- keys(k)
  other <- any(p$parameter == p$parameter[k] & p$quantity != p$quantity[k])
  args <- c(sprintf("\"%s\"", p$parameter[k]),
            if (other) sprintf("quantity = \"%s\"", p$quantity[k]),
            if (length(x)) sprintf("%s = \"%s\"", names(x), x),
            if (several(k)) sprintf("index = %d", p$index[k]),
            sprintf("prior = \"%s\"", p$prior[k]),
            sprintf("par1 = %s", format(old[1L], digits = 15L)),
            sprintf("par2 = %s", format(p$prior_par2[k], digits = 15L)))
  .opal_inform("verb_prior_moved", sprintf(
    "parameter_values(): the default prior of %s is now centred on the new starting value. To centre %s elsewhere: cfg <- priors(cfg, %s).",
    .opal_enumerate(label), if (length(j) == 1L) "it" else "the first of them",
    paste(args, collapse = ", ")))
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
  # multinomial model (switch 1) did not use its value: a placeholder.
  dispersed <- function(type, switch_name) {
    if (isTRUE(fit_data[[switch_name]] == 1)) return(logical(length(missing)))
    unused(0) & lay$target %in% comps$fleet[comps$type == type]
  }
  switch(
    name,
    log_init_F_f = unused(log(1e-8)),
    init_rdev_a = , log_k_mult = unused(0),
    log_lf_tau = dispersed("length", "lf_switch"),
    log_wf_tau = dispersed("weight", "wf_switch"),
    par_sel = {
      # Only the slots the fleet's selectivity form reads (the logistic form
      # writes six and reads two).
      slots <- vapply(ctx$sel_form, function(form) {
        sum(.opal_selectivity_slots[[form]]$kind != "unused")
      }, numeric(1))
      missing & lay$index <= slots[rep(seq_len(ctx$n_fishery), length.out = length(missing))]
    },
    missing)
}

.opal_init_labels <- c(
  log_B0 = "unfished spawning biomass", log_h = "steepness",
  log_sigma_r = "recruitment variability", log_cpue_q = "catchability",
  cpue_creep = "catchability creep", log_cpue_tau = "index extra SD",
  log_cpue_omega = "index hyperstability", log_lf_tau = "length composition dispersion",
  log_wf_tau = "weight composition dispersion", rdev_y = "recruitment deviations",
  init_rdev_a = "initial-age deviations", log_init_F_f = "initial fishing mortality",
  par_sel = "selectivity", log_k_mult = "growth K multipliers")

# What is lost of one parameter of the fit: its 0.2.0 `name` and the elements
# (layout rows `lay` and their positions) the configuration has no row for.
.opal_init_item <- function(name, lay, lost) {
  list(name = name, parameter = .opal_legacy_spec(name)$parameter,
       version = lay$version[lost], target = lay$target[lost], index = lay$index[lost])
}

# One phrase of the message.
.opal_init_lost_text <- function(x) {
  label <- if (x$name %in% names(.opal_init_labels)) .opal_init_labels[[x$name]] else "biology"
  where <- if (x$name == "init_rdev_a") {
    sprintf(", age classes %s", .opal_index_words(x$index))
  } else if (x$name == "rdev_y") {
    sprintf(", steps %s", .opal_index_words(x$index))
  } else if (x$name %in% c("log_init_F_f", "log_lf_tau", "log_wf_tau")) {
    sprintf(" of %s", .opal_enumerate(x$target, quote = TRUE))
  } else if (x$name == "par_sel") {
    sprintf(" of version %s", .opal_enumerate(x$version, quote = TRUE))
  } else ""
  sprintf("%s (%s)%s", label, x$name, where)
}

# The rows of `parameters` to add by hand, where no single call writes them
# without changing anything else.
.opal_init_rows_text <- function(x) {
  keys <- c(if (any(!is.na(x$version))) {
    sprintf("version %s", .opal_enumerate(x$version[!is.na(x$version)], quote = TRUE))
  }, if (any(!is.na(x$target))) {
    sprintf("target %s", .opal_enumerate(x$target[!is.na(x$target)], quote = TRUE))
  }, sprintf("index %s", .opal_index_words(x$index)))
  sprintf("'%s' (%s)", x$parameter, paste(keys, collapse = ", "))
}

.opal_call_vector <- function(x) {
  number <- vapply(x, format, "", digits = 15L, USE.NAMES = FALSE)
  sprintf("c(%s)", paste(sprintf("\"%s\" = %s", names(x), number), collapse = ", "))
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
    plain <- !any(old$estimate) && all(old$prior == "none") && all(old$target %in% fisheries)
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
    calls <- sprintf("cfg <- initial_state(cfg, method = \"%s\", %s)",
                     .opal_setting(cfg, "initial_state") %||% "equilibrium",
                     paste(args, collapse = ", "))
  }
  types <- c(log_lf_tau = "length", log_wf_tau = "weight")
  for (k in which(name %in% names(types))) {
    type <- types[[name[k]]]
    component <- paste0(type, "_composition")
    lk <- cfg$likelihood
    targets <- unique(items[[k]]$target)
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
    for (d in unique(distribution)) {
      calls <- c(calls, sprintf(
        "cfg <- weights(cfg, \"%s\", target = c(%s), distribution = \"%s\")", component,
        paste(sprintf("\"%s\"", targets[distribution == d]), collapse = ", "), d))
    }
    done[k] <- TRUE
  }
  list(calls = calls, rows = items[!done])
}

# The message of init_from().
.opal_init_message <- function(cfg, items, fit_data) {
  how <- .opal_init_calls(cfg, items, fit_data)
  text <- c(
    if (length(how$calls)) {
      sprintf("To keep them, run %s and then init_from() again.", paste(how$calls, collapse = "; "))
    },
    if (length(how$rows)) {
      sprintf("%s add rows to cfg$parameters for %s, then call init_from() again.",
              if (length(how$calls)) "Also" else "To keep them,",
              paste(vapply(how$rows, .opal_init_rows_text, ""), collapse = "; "))
    })
  .opal_inform("init_from_no_rows", sprintf(
    "init_from(): `cfg` has no rows for some of the fit's parameters, so these values are not carried over: %s. %s See ?init_from.",
    paste(vapply(items, .opal_init_lost_text, ""), collapse = "; "), paste(text, collapse = " ")))
}

# init_from() put values other than 0 into fixed deviation rows whose bias
# adjustment is 0 (as initial_state() writes it for zeros). A value and its b
# belong together (#359), so b is the fit's: its vector, or the engine's
# default (recruitment 1, initial ages 0). `rows`: the rows of the placed
# elements, `position`: their places in the fit's element.
.opal_init_deviation_bias <- function(pt, rows, position, fit_data) {
  if (!length(rows) || !pt$parameter[rows[1L]] %in% names(.opal_deviation_bias)) {
    return(list(table = pt, n = 0L))
  }
  initial <- pt$parameter[rows[1L]] == "initial_deviation"
  b <- .opal_bias_rows(pt, rows)
  source <- fit_data[[if (initial) "init_bias_adj_a" else "bias_adj_y"]]
  value <- if (length(source) >= max(position)) source[position] else
    rep(if (initial) 0 else 1, length(rows))
  take <- !is.na(b) & !pt$estimate[rows] & !(pt$init[rows] %in% 0) & pt$init[b] %in% 0 &
    !(value %in% 0)
  pt$init[b[take]] <- value[take]
  pt$origin[b[take]] <- "user"
  list(table = pt, n = sum(take))
}

.opal_init_bias_message <- function(n) {
  what <- paste(sprintf("%d %s", n, .opal_deviation_noun[names(n)]), collapse = " and ")
  .opal_inform("verb_bias_adjustment", sprintf(
    "init_from(): took the bias adjustment of %s deviation(s) from the fit: they are fixed at values other than 0 and had an adjustment of 0, and a value belongs with its adjustment.",
    what))
}

# Bundled WCPO bigeye model --------------------------------------------------------

# opal_build() of model = "baseline" with parameters of another layout: the map
# and bounds that were not supplied come from get_map() and get_bounds(), not
# from the bundled SC22 ones. `supplied` says which of the two the user gave.
.opal_message_bundled_unused <- function(parameters, supplied, n_sel) {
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
  keep <- if (!supplied[["map"]] && !length(changed) && length(intersect(names(bundled_map), common))) {
    " To keep the bundled map: opal_obj(data, parameters, map = opal_baseline_map[intersect(names(opal_baseline_map), names(parameters))], model = \"baseline\")."
  } else ""
  .opal_inform("obj_bundled_map_unused", sprintf(
    "opal_obj(): the bundled map and bounds of model = \"baseline\" are for its own parameter layout; these parameters differ (%s), so the %s %s from %s and %d selectivity values are estimated (bundled: %d).%s",
    paste(how, collapse = "; "),
    paste(what, collapse = " and "), if (identical(unname(what), "map")) "comes" else "come",
    paste(c(map = "get_map()", bounds = "get_bounds()")[names(what)], collapse = " and "),
    n_sel, n_bundled, keep))
}
