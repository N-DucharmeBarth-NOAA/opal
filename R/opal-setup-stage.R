# opal_setup(): what this engine runs (#243) ------------------------------------------
#
# dev/CONFIG-SPEC.md section 9.5. Rows a later stage adds are valid
# configuration content: verbs (for the stages' settings, timing and
# partitions) and direct edits (for reserved quantities and forms, which the
# verbs do not accept in stage 1a) write them, and setup
# keeps them and reports the stage that adds them, never a format error.
# Each check is function(cfg, issue) and reports one problem per id (the
# first rows it finds, and how many). The checks run together in setup's
# "engine" phase, so every stage a configuration needs is reported at once.

# The text of every stage message.
.opal_stage_text <- function(what, stage, title) {
  if (grepl("^[0-9]", stage)) {
    sprintf("%s is not available on this engine until stage %s (%s); the configuration is kept and will run then.",
            what, stage, title)
  } else {
    sprintf("%s is not available on this engine (%s: %s); the configuration is kept.",
            what, title, stage)
  }
}

.opal_stage_issue <- function(issue, id, what, stage, title) {
  issue(id, .opal_stage_text(what, stage, title))
}

# Catch method, catch and observation timing, intervals, composition form
# and biology timing (stages 5, 6 and 10).
.opal_stage_check_catch <- function(cfg, issue) {
  method <- .opal_setting(cfg, "catch_method")
  if (!identical(method, "harvest_rate")) {
    .opal_stage_issue(issue, "stage_catch_method", sprintf("catch_method \"%s\"", method),
                      if (identical(method, "pope")) "6" else "10",
                      if (identical(method, "pope")) "Pope's approximation with data-driven pulses" else "continuous F")
  }
  tm <- cfg$timing
  catch <- tm[tm$process == "catch", , drop = FALSE]
  late <- catch[catch$fraction != 0, , drop = FALSE]
  pulses <- catch[is.na(catch$year), , drop = FALSE]
  several <- duplicated(paste(pulses$target, pulses$step, sep = "\r"))
  if (nrow(late) || any(several)) {
    fleets <- unique(c(late$target, pulses$target[several]))
    .opal_stage_issue(issue, "stage_catch_timing", sprintf(
      "Catch timing other than one pulse at the step start (fleet %s)",
      .opal_enumerate(fleets, quote = TRUE)), "6", "data-driven timing")
  }
  if (any(!is.na(tm$fraction_end))) {
    .opal_stage_issue(issue, "stage_catch_interval", sprintf(
      "Catch intervals (`fraction_end`, fleet %s)",
      .opal_enumerate(unique(tm$target[!is.na(tm$fraction_end)]), quote = TRUE)),
      "10", "continuous F")
  }
  obs <- tm[tm$process %in% c("index", "composition") & tm$fraction != 0, , drop = FALSE]
  if (nrow(obs)) {
    .opal_stage_issue(issue, "stage_observation_timing", sprintf(
      "Observation timing other than the step start (%s)",
      .opal_enumerate(unique(paste0(obs$process, " '", obs$target, "'")))),
      "6", "data-driven timing")
  }
  # Composition form and biology timing are equivalent to 0.2.0's while every
  # catch and observation is at the step start with one pulse (section 8.4):
  # they need a stage only together with such timing.
  moved <- nrow(late) > 0L || any(several) || nrow(obs) > 0L
  if (moved) {
    lik <- cfg$likelihood
    comp <- lik[grepl("composition$", lik$component) &
                  (lik$form %in% "catch_weighted" | lik$length_time %in% "pulse"), , drop = FALSE]
    if (nrow(comp) || (any(several) && any(lik$form %in% "auto"))) {
      .opal_stage_issue(issue, "stage_composition_form",
                        "Catch-weighted compositions or lengths at the pulse time", "6",
                        "data-driven timing")
    }
    if (identical(.opal_setting(cfg, "biology_timing"), "interpolated") || nrow(obs) ||
        nrow(late)) {
      .opal_stage_issue(issue, "stage_biology_timing",
                        "Biology at event times other than the step start", "5",
                        "versions and biology timing")
    }
  }
  # year_start_month other than 1 with annual data rows, which span two
  # model years.
  ysm <- .opal_setting(cfg, "year_start_month")
  if (!identical(as.integer(ysm), 1L)) {
    annual <- function(d) nrow(d) && any(is.na(d$month) & is.na(d$season))
    if (annual(cfg$data$catch) || annual(cfg$data$indices) || annual(cfg$data$compositions)) {
      .opal_stage_issue(issue, "stage_year_start", sprintf(
        "Model years starting in %s with annual data rows (which fall in two model years)",
        month.name[ysm]), "1b", "the new engine")
    }
  }
}

# Spawning and recruitment (stage 7), including recruitment deviations by
# pool or settlement group (reservation R3).
.opal_stage_check_spawning <- function(cfg, issue) {
  sp <- cfg$spawning
  st <- cfg$timing[cfg$timing$process == "spawning", , drop = FALSE]
  if (nrow(sp) != 1L || any(sp$output != "spawning_potential") || any(sp$share != 1) ||
      any(st$fraction != 1)) {
    .opal_stage_issue(issue, "stage_spawning",
                      "Spawning other than one pool at the step end with its spawning potential",
                      "7", "spawning and recruitment")
  }
  rec <- cfg$recruitment
  # NA-safe: shares may be NA when a recruitment_distribution version gives
  # them (R5, C12).
  legacy <- nrow(rec) == 1L && isTRUE(rec$delay == 0L) && isTRUE(rec$fraction == 1) &&
    isTRUE(rec$group == .opal_default_group) && isTRUE(rec$share == 1) &&
    isTRUE(rec$deviations == "per_step")
  pt <- cfg$parameters
  keyed <- pt$quantity == "recruitment_deviation" &
    (!is.na(pt$target) | pt$group != .opal_default_group)
  if (!legacy || any(keyed)) {
    what <- c(if (!legacy) "Recruitment other than one settlement at the step end",
              if (any(keyed)) "recruitment deviations by pool or settlement group")
    .opal_stage_issue(issue, "stage_recruitment", .opal_capitalise(paste(what, collapse = "; ")),
                      "7", "spawning and recruitment")
  }
}

# Versions: per-step rows, several versions for one target, both selectivity
# components active, versions within a step (R4).
.opal_stage_check_versions <- function(cfg, issue) {
  vm <- cfg$version_map
  if ("month" %in% names(vm) && any(!is.na(vm$month))) {
    q <- unique(vm$quantity[!is.na(vm$month)])
    .opal_stage_issue(issue, "stage_versions", sprintf(
      "Versions within a step (`version_map` rows with a month: %s)", .opal_enumerate(q)),
      if (all(q == "movement")) "11b" else if (all(q == "catchability")) "8" else "5",
      "varying quantities")
  }
  several <- character()
  for (q in setdiff(unique(cfg$versions$quantity), c("catchability", "movement"))) {
    targets <- unique(vm$target[vm$quantity == q])
    for (t in targets) {
      lk <- tryCatch(.opal_version_lookup(cfg, q, t), error = function(e) NULL)
      if (!is.null(lk) && length(unique(lk$version)) > 1L) {
        several <- c(several, if (is.na(t)) q else sprintf("%s of '%s'", q, t))
      }
    }
  }
  if (length(several)) {
    sel <- grepl("^selectivity", several)
    .opal_stage_issue(issue, "stage_versions", sprintf(
      "Several versions over time (%s)", .opal_enumerate(several)),
      if (all(sel)) "5" else "8", "varying quantities")
  }
  both <- character()
  for (f in cfg$data$fleets$fleet) {
    forms <- vapply(c("selectivity_length", "selectivity_age"), function(q) {
      lk <- tryCatch(.opal_version_lookup(cfg, q, f), error = function(e) NULL)
      if (is.null(lk) || !nrow(lk)) return("none")
      v <- cfg$versions
      form <- v$form[v$quantity == q & v$version %in% lk$version]
      if (all(form == "none")) "none" else "active"
    }, character(1))
    if (all(forms == "active")) both <- c(both, f)
  }
  if (length(both)) {
    .opal_stage_issue(issue, "stage_versions", sprintf(
      "Length and age selectivity both active (%s)", .opal_enumerate(both, quote = TRUE)),
      "5", "selectivity")
  }
}

# Forms the engine does not run (the form registry): fixed selectivity,
# splines and their option rows (R6), analytic catchability (stage 8),
# movement, survival, recruitment distribution, ageing error, retention.
.opal_stage_check_forms <- function(cfg, issue) {
  v <- cfg$versions
  seen <- list()
  for (k in seq_len(nrow(v))) {
    entry <- .opal_form(v$quantity[k], v$form[k])
    if (is.null(entry) || identical(entry$stage, "1a")) next
    id <- entry$id
    seen[[id]] <- c(seen[[id]], list(list(what = sprintf("the %s form \"%s\" (version '%s')",
                                                         v$quantity[k], v$form[k],
                                                         v$version[k]),
                                         stage = entry$stage, title = entry$title)))
  }
  pt <- cfg$parameters
  for (p in intersect(unique(pt$parameter), names(.opal_reserved_parameters))) {
    r <- .opal_reserved_parameters[[p]]
    seen[[r$id]] <- c(seen[[r$id]], list(list(what = sprintf("the parameter '%s'", p),
                                              stage = r$stage, title = r$title)))
  }
  if (any(pt$parameter == "initial_depletion")) {
    seen$stage_initial_state <- c(seen$stage_initial_state, list(list(
      what = "the parameter 'initial_depletion'", stage = "9", title = "initial states")))
  }
  for (id in names(seen)) {
    items <- seen[[id]]
    whats <- vapply(items, `[[`, character(1), "what")
    .opal_stage_issue(issue, id, .opal_capitalise(.opal_enumerate(whats, max = 4L)),
                      items[[1]]$stage, items[[1]]$title)
  }
}

# Deviations, random effects and process error.
.opal_stage_check_deviations <- function(cfg, issue) {
  v <- cfg$versions
  dev <- v[v$deviation != "none", , drop = FALSE]
  # Deviation rows of a versioned quantity (`<quantity>_deviation`,
  # `<quantity>_deviation_sd`), with or without the version's `deviation`
  # set (C1): the 0.2.0 engine has no field for them.
  pt <- cfg$parameters
  dev_rows <- pt$parameter %in% c(paste0(.opal_versioned_quantities, "_deviation"),
                                  paste0(.opal_versioned_quantities, "_deviation_sd"))
  if (any(dev_rows) && !nrow(dev)) {
    .opal_stage_issue(issue, "stage_deviations", sprintf(
      "Deviation rows (%s)", .opal_enumerate(unique(pt$parameter[dev_rows]), quote = TRUE)),
      "5", "deviations")
  }
  if (nrow(dev)) {
    .opal_stage_issue(issue, "stage_deviations", sprintf(
      "Deviations on %s", .opal_enumerate(unique(paste0(dev$quantity, " version '",
                                                        dev$version, "'")))),
      "5", "deviations")
  }
  if (any(v$effect == "random")) {
    .opal_stage_issue(issue, "stage_random_effects", sprintf(
      "Random effects on versions (%s)", .opal_enumerate(unique(v$quantity[v$effect == "random"]))),
      "not scheduled", "random effects on versions (DESIGN.md section 5.6)")
  }
  # Phased random effects (#281 option 1, reservation R1): a random row free
  # before the last phase is a penalised fixed effect there; the 0.2.0
  # engine integrates random effects out in every phase.
  # Both phase forms: the `phases` table when it has rows, else `phase`.
  pt <- cfg$parameters
  free <- .opal_setup_free_phases(cfg)
  last <- ncol(free)
  re <- which(pt$random %in% TRUE & pt$estimate %in% TRUE)
  early <- re[vapply(re, function(i) any(free[i, ]) && which(free[i, ])[1] < last, logical(1))]
  if (length(early)) {
    .opal_stage_issue(issue, "stage_random_effects", sprintf(
      "Random effects free before the last phase (%s, as penalised fixed effects until phase %d)",
      .opal_enumerate(unique(pt$parameter[early]), quote = TRUE), last),
      "1b", "the new engine, #281")
  }
}

# Initial state (stage 9, R12).
.opal_stage_check_initial_state <- function(cfg, issue) {
  method <- .opal_setting(cfg, "initial_state")
  what <- character()
  if (!identical(method, "equilibrium")) what <- sprintf("initial_state \"%s\"", method)
  if (any(cfg$likelihood$component == "initial_catch")) what <- c(what, "the initial catch likelihood")
  vm <- cfg$version_map
  if (any(!is.na(vm$step) & vm$step == 0L)) what <- c(what, "versions of the initial cycle (step 0)")
  if (length(what)) {
    .opal_stage_issue(issue, "stage_initial_state", .opal_capitalise(.opal_enumerate(what)),
                      "9", "initial states")
  }
}

# Partitions, sex and areas (stages 11a, 11b; R7, R9).
.opal_stage_check_partitions <- function(cfg, issue) {
  p <- cfg$partitions
  sex <- character()
  if (any(!is.na(p$sex))) sex <- c(sex, "partitions by sex")
  comps <- cfg$data$compositions
  if (nrow(comps) && any(!is.na(comps$sex))) sex <- c(sex, "compositions by sex")
  pt <- cfg$parameters
  if (any(pt$group != .opal_default_group & pt$quantity != "recruitment_deviation")) {
    sex <- c(sex, "parameter rows for a partition group (offsets within a version)")
  }
  if (any(cfg$likelihood$group != .opal_default_group)) {
    sex <- c(sex, "likelihood rows for a partition group")
  }
  if (length(sex)) {
    .opal_stage_issue(issue, "stage_sex", .opal_capitalise(.opal_enumerate(sex)), "11a",
                      "partitions")
  }
  area <- character()
  if (any(!is.na(p$area))) area <- c(area, "partitions by area")
  if (any(!is.na(cfg$data$fleets$area))) area <- c(area, "fleets in areas")
  if (any(cfg$timing$process == "movement")) area <- c(area, "movement timing")
  if (length(area)) {
    .opal_stage_issue(issue, "stage_area", .opal_capitalise(.opal_enumerate(area)), "11b",
                      "areas")
  }
  other <- any(!is.na(p$morph)) || any(!is.na(p$natal_origin)) ||
    (nrow(p) > 1L && all(is.na(p$sex)) && all(is.na(p$area)))
  if (other) {
    .opal_stage_issue(issue, "stage_morph", "Growth-morph or natal-origin partitions",
                      "not scheduled", "partitions")
  }
}

# Outputs other than the default rows (stage 1b; reservation R8).
.opal_stage_check_outputs <- function(cfg, issue) {
  out <- cfg$outputs
  quantities <- .opal_structure_options$outputs
  default <- identical(out$quantity, quantities) &&
    identical(out$adreport, seq_along(quantities) <= 4L) &&
    identical(out$by_partition, rep(FALSE, length(quantities))) &&
    all(vapply(intersect(c("target", "age_lower", "age_upper"), names(out)),
               function(column) all(is.na(out[[column]])), logical(1)))
  if (!default) {
    .opal_stage_issue(issue, "stage_outputs", "Outputs other than the default rows", "1b",
                      "the new engine")
  }
}

# Likelihood components and distributions reserved for later stages.
.opal_stage_check_likelihood <- function(cfg, issue) {
  lik <- cfg$likelihood
  for (comp in intersect(unique(lik$component), names(.opal_reserved_components))) {
    r <- .opal_reserved_components[[comp]]
    .opal_stage_issue(issue, r$id, sprintf("The likelihood component \"%s\"", comp), r$stage,
                      r$title)
  }
  for (d in intersect(unique(lik$distribution), names(.opal_reserved_distributions))) {
    r <- .opal_reserved_distributions[[d]]
    .opal_stage_issue(issue, r$id, sprintf("The composition distribution \"%s\"", d), r$stage,
                      r$title)
  }
}

# Biology vectors at length when the grid has as many bins as age classes:
# 0.2.0 tells age from length by a vector's length (resolve_bio_vector()),
# so it would read them at age.
.opal_stage_check_vector_basis <- function(cfg, issue) {
  n_age <- .opal_setting(cfg, "n_age")
  n_len <- .opal_setting(cfg, "length_bin_count")
  if (is.null(n_age) || is.null(n_len) || n_age != n_len) return(invisible(NULL))
  v <- cfg$versions
  bad <- v$form == "vector" & v$basis %in% "length"
  if (any(bad)) {
    .opal_stage_issue(issue, "stage_vector_basis", sprintf(
      "Biology vectors at length (%s) while the length grid has as many bins as there are age classes (%d)",
      .opal_enumerate(unique(v$quantity[bad])), as.integer(n_age)), "1b", "the new engine")
  }
}

# The checks of the "engine" phase, in order.
.opal_setup_stage_checks <- list(
  .opal_stage_check_catch,
  .opal_stage_check_spawning,
  .opal_stage_check_versions,
  .opal_stage_check_forms,
  .opal_stage_check_deviations,
  .opal_stage_check_initial_state,
  .opal_stage_check_partitions,
  .opal_stage_check_outputs,
  .opal_stage_check_likelihood,
  .opal_stage_check_vector_basis)
