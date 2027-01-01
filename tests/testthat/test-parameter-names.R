# Readable and internal names in opal_profile(), opal_phases() and opal_jitter(), and the table that
# maps them, opal_parameter_names() (#301).

names_said <- function(code, class = "opal_parameter_name") {
  conditionMessage(expect_error(code, class = class))
}
# B0, q and the deviations of 2001 to 2005: the first is fixed, 2002 and 2004 share an estimate.
names_fit <- local({
  fit <- NULL
  function() {
    if (is.null(fit)) fit <<- s301_fit(profile_config())
    fit
  }
})
deviation <- function(year) sprintf("recruitment_deviation[%d]", year)

# The table without a model ------------------------------------------------------------------

test_that("the table of all parameters is that of the package, by hand for some", {
  all <- opal_parameter_names()
  expect_named(all, c("parameter", "slot", "meaning", "unit", "scale", "internal",
                      "internal_0.2.0"))
  row <- function(name, slot = NA) {
    r <- all[all$parameter == name & all$slot %in% slot, ]
    unlist(r[c("unit", "scale", "internal", "internal_0.2.0")], use.names = FALSE)
  }
  expect_identical(row("B0"), c("t", "log", "log_B0", "log_B0"))
  expect_identical(row("recruitment_deviation"), c(NA, "none", "rdev_est", "rdev_y"))
  expect_identical(row("recruitment_bias_adjustment"), c(NA, "none", NA, "bias_adj_y"))
  expect_identical(row("growth_k"), c("1/yr", "log, per step", "log_k", "log_k"))
  expect_identical(row("growth_t50"), c("yr", "in steps", "t50_gc", "t50_gc"))
  expect_identical(row("natural_mortality"), c("1/yr", "per step", "M", "M"))
  # Only a form of a later stage has it.
  expect_identical(row("selectivity_at_age"), c(NA, "none", NA, "sel_fa_external"))
  expect_identical(row("weight"), c("kg", "none", "weight", "weight"))
  expect_identical(row("selectivity"), c(NA, "by slot", "par_sel", "par_sel"))
  expect_identical(row("selectivity", "peak"),
                   c("cm or yr", "(value - m) / s", "par_sel", "par_sel"))
  # A length by this name; at age the slot is `a50`.
  expect_identical(row("selectivity", "l50")[1], "cm")
  expect_identical(row("selectivity", "a95_minus_a50"),
                   c("yr", "log(value / s)", "par_sel", "par_sel"))
  expect_identical(row("selectivity", "plateau_fraction"), c(NA, "logit", "par_sel", "par_sel"))
  # Every parameter that an engine has, once, and nothing that opal cannot run.
  spec <- .opal_parameter_spec
  expect_identical(all$parameter[is.na(all$slot)], spec$parameter[!is.na(spec$engine)])
  # Every named slot of every form.
  slots <- do.call(rbind, lapply(.opal_forms$selectivity_length$forms, `[[`, "slots"))
  slots <- slots[slots$kind != "unused", ]
  expect_setequal(stats::na.omit(all$slot), c(slots$slot, slots$age))
  expect_identical(anyDuplicated(all[c("parameter", "slot")]), 0L)
  # A new parameter or slot needs its meaning.
  expect_identical(names(.opal_parameter_meanings), spec$parameter)
  expect_setequal(names(.opal_slot_meanings), slots$slot)
  expect_false(anyNA(all$meaning))
  expect_false(any(grepl("length", all$meaning[grepl("a50", all$slot)])))
})

test_that("the scales are those of the conversion", {
  all <- opal_parameter_names()
  dt <- 0.25
  f <- list("log" = log, "log, per step" = function(x) log(x * dt), "none" = identity,
            "per step" = function(x) x * dt, "in steps" = function(x) x / dt)
  k <- which(is.na(all$slot) & all$parameter != "selectivity")
  for (i in k) {
    expect_equal(.opal_parameter_to_engine(0.7, all$parameter[i], dt), f[[all$scale[i]]](0.7),
                 info = all$parameter[i])
  }
  for (kind in names(.opal_slot_scales)) {
    value <- 0.7
    m <- 0.4
    s <- 0.2
    text <- .opal_slot_scales[[kind]]
    by_hand <- switch(text, log = log(value), logit = log(value / (1 - value)),
                      eval(parse(text = text)))
    expect_equal(.opal_sel_to_engine(value, kind, m, s), by_hand, info = kind)
  }
  # Each slot has the scale of its kind.
  for (form in .opal_forms$selectivity_length$forms) {
    slots <- form$slots[form$slots$kind != "unused", ]
    for (name in c("slot", "age")) {
      expect_identical(all$scale[match(slots[[name]], all$slot)], unname(.opal_slot_scales[slots$kind]))
    }
  }
  expect_setequal(names(.opal_slot_scales), setdiff(names(.opal_sel_kinds), "unused"))
})

test_that("what is said of the slots is what the curves do", {
  x <- seq(1, 200, by = 2)
  m <- mean(x)
  s <- stats::sd(x)
  engine <- function(value, kind) .opal_sel_to_engine(value, kind, m, s)
  at <- function(curve, where) stats::approx(x, curve, where)$y
  logistic <- sel_logistic(x, c(engine(80, "loc"), engine(20, "width")))
  expect_equal(at(logistic, c(80, 100)), c(0.5, 0.95), tolerance = 1e-3)
  # Half of each normal curve, which is that of the selectivity far from the ends of the lengths.
  normal <- sel_double_normal(x, c(engine(80, "loc"), engine(1e-6, "prob"), engine(c(15, 20), "dnwidth"),
                                   engine(c(1e-6, 1e-6), "prob")))
  expect_equal(at(normal, c(80 - 15, 80 + 2 + 20)), c(0.5, 0.5), tolerance = 0.02)
  ends <- sel_double_normal(x, c(engine(80, "loc"), engine(1e-6, "prob"), engine(c(15, 20), "dnwidth"),
                                 engine(c(0.1, 0.6), "prob")))
  expect_equal(ends[c(1, length(x))], c(0.1, 0.6), tolerance = 1e-3)
  # The two sides of the double Richards, each where the other is 1, with shapes of 1.
  richards <- sel_double_richards(x, c(engine(50, "loc"), engine(10, "width"), 0, engine(90, "width"),
                                       engine(12, "width"), 0))
  expect_equal(at(richards, c(50, 60, 140, 152)), c(0.5, 0.95, 0.5, 0.05), tolerance = 0.01)
})

test_that("the help page has the table of the function", {
  root <- spec338_root()
  page <- if (is.null(root)) tools::Rd_db("opal")[["opal_parameter_names.Rd"]] else
    tools::parse_Rd(file.path(root, "man", "opal_parameter_names.Rd"))
  text <- paste(as.character(page), collapse = "")
  text <- gsub("\\%", "%", text, fixed = TRUE)
  expect_true(grepl(.opal_parameter_names_rd(), text, fixed = TRUE),
              info = "run devtools::document()")
})

# The table of a model ------------------------------------------------------------------------

test_that("the table of a model has every element, with its place and status", {
  fit <- names_fit()
  all <- opal_parameter_names(fit)
  expect_named(all, c("label", "quantity", "parameter", "version", "target", "group", "index",
                      "slot", "year", "step_in_year", "age", "unit", "status", "shared",
                      "internal", "place", "engine_name"))
  expect_identical(nrow(all), length(unlist(fit$parameters)))
  expect_identical(anyDuplicated(all$label), 0L)
  d <- all[all$parameter == "recruitment_deviation", ]
  expect_identical(d$label, deviation(2001:2005))
  expect_identical(d$year, 2001:2005)
  expect_identical(d$place, 1:5)
  expect_identical(d$status, c("fixed", rep("estimated", 4L)))
  expect_identical(d$shared, c(NA, deviation(2004), NA, deviation(2002), NA))
  expect_identical(d$engine_name, c(NA, sprintf("rdev_est[%d]", c(1, 2, 1, 3))))
  # The estimates are those of opal_estimates(), with the same names, units and keys.
  e <- names_estimates(fit)
  k <- match(e$label, all$label)
  same <- c("label", "quantity", "parameter", "version", "target", "group", "index", "slot",
            "year", "age", "unit", "shared", "engine_name")
  expect_equal(all[k, same], e[same], ignore_attr = TRUE)
  # A configuration and its setup, for the new engine, are the same model, without a message.
  cfg <- profile_config()
  expect_identical(expect_silent(opal_parameter_names(cfg)), all)
  expect_identical(opal_parameter_names(s301_setup(cfg)), all)
  # A point of a profile holds one.
  point <- opal_derived(profile_quiet(fit, deviation(2004), 0.1), "profile")$fits[[1]]
  held <- opal_parameter_names(point)
  expect_identical(held$label[held$status == "held"], deviation(c(2002, 2004)))
  random <- opal_parameter_names(s301_random(cfg))
  expect_identical(random$status[random$parameter == "recruitment_deviation"],
                   c("fixed", rep("random", 4L)))
})

test_that("the table works for 0.2.0's engine, and says what it needs", {
  cfg <- profile_config()
  new <- opal_parameter_names(cfg)
  old <- opal_parameter_names(s301_setup(cfg, "0.2.0"))
  # The same names; the vectors are in another order.
  old <- old[match(new$label, old$label), ]
  same <- c("label", "parameter", "year", "unit", "status", "shared")
  expect_equal(old[same], new[same], ignore_attr = TRUE)
  expect_identical(old$internal, sub("rdev_est", "rdev_y", new$internal))
  # Without a record of names, from a data list, an element has the internal name.
  inputs <- opaka_quickstart_inputs()
  x <- opal_obj(inputs$data)
  expect_error(opal_parameter_names(x), "opal_build(x) first", fixed = TRUE,
               class = "opal_parameter_names_model")
  x <- opal_parameter_names(opal_build(opal_obj(inputs$data, inputs$parameters, inputs$map)))
  expect_true(all(c("log_B0", "log_h", "rdev_y[2]") %in% x$label))
  expect_identical(anyDuplicated(x$label), 0L)
  for (wrong in list("B0", 1, list())) {
    expect_error(opal_parameter_names(wrong), "must be a configuration",
                 class = "opal_parameter_names_model")
  }
})

test_that("every key is that of opal_estimates(), with half years, slots, fleets and ages", {
  cfg <- s301_quiet(form(
    engine_config(engine_biology(n_age = 12), dt = 0.5), "selectivity_length", "a", "double_normal"))
  cfg <- s301_quiet(initial_state(cfg, initial_f = c(a = 0.1, b = 0.2), deviations = rep(0.1, 12)))
  p <- cfg$parameters
  p$estimate[p$parameter %in% c("initial_deviation", "initial_f", "length_comp_theta")] <- TRUE
  cfg$parameters <- p
  fit <- names_attach(cfg)
  e <- names_estimates(fit)
  same <- c("label", "quantity", "parameter", "version", "target", "group", "index", "slot",
            "year", "step_in_year", "age", "unit", "shared", "engine_name")
  # Each key differs somewhere.
  for (key in c("version", "target", "slot", "year", "step_in_year", "age", "unit")) {
    expect_gt(length(unique(e[[key]])), 1L, label = key)
  }
  all <- opal_parameter_names(fit)
  expect_equal(all[match(e$label, all$label), same], e[same], ignore_attr = TRUE)
})

# opal_profile() ------------------------------------------------------------------------------

test_that("a profile by internal name is that by readable name, and each shows as the other", {
  fit <- names_fit()
  at <- fit$fit$parameters$log_B0[[1]] + c(-0.1, 0.2)
  x <- profile_quiet(fit, "log_B0", at, names = "internal")
  x <- profile_quiet(x, "B0", exp(at), name = "readable_one")
  internal <- opal_derived(x, "profile")
  expect_identical(internal$parameter, "log_B0")
  expect_identical(internal$labels, "log_B0")
  expect_identical(internal$table$value, at)
  expect_identical(unique(internal$components$value), at)
  expect_identical(internal$unit, NA_character_)
  readable <- opal_derived(x, "readable_one")
  expect_identical(readable$parameter, "B0")
  expect_identical(readable$table$value, exp(at))
  expect_equal(internal$table[-1], readable$table[-1], tolerance = 1e-10)
  # Either from either (each point also has the time that its fit took).
  same <- function(a, b) {
    a$fits <- lapply(a$fits, function(p) p$fit$opt$par)
    b$fits <- lapply(b$fits, function(p) p$fit$opt$par)
    expect_identical(names(a), names(b))
    expect_equal(a, b, tolerance = 1e-10)
  }
  same(opal_derived(x, "profile", names = "readable"), readable)
  same(opal_derived(x, "readable_one", names = "internal"), internal)
  expect_identical(opal_derived(x, "profile", names = "internal"), internal)
  shown <- function(...) {
    p <- plot_opal_profile(x, ...)
    list(p$labels$x, p$data$value)
  }
  expect_identical(shown(), list("log_B0", at))
  expect_equal(shown(names = "readable"), list("B0", exp(at)))
  expect_identical(shown("readable_one"), list("B0", exp(at)))
  # Also after it was saved, with its points.
  file <- withr::local_tempfile(fileext = ".rds")
  opal_save(x, file)
  same(opal_derived(opal_read(file, rebuild = TRUE), "readable_one", "internal"), internal)
  expect_identical(internal$fits[[1]]$pinned$at$label, "B0")
  expect_error(opal_derived(x, "profile", names = "both"), class = "opal_names_argument")
})

test_that("an internal name comes with the place in the vector, and messages are internal", {
  fit <- names_fit()
  said <- s301_conditions(x <- opal_profile(fit, "rdev_est", c(0.1, 0.3), element = 4,
                                            names = "internal"))
  expect_match(said$text[said$class == "opal_profile_shared"],
               "'rdev_est[4]' shares one estimate with 'rdev_est[2]'", fixed = TRUE)
  r <- opal_derived(x, "profile")
  expect_identical(r[c("parameter", "element", "mapped_elements", "labels")],
                   list(parameter = "rdev_est", element = 4L, mapped_elements = c(4L, 2L),
                        labels = c("rdev_est[4]", "rdev_est[2]")))
  expect_identical(opal_derived(x, "profile", "readable")$labels, deviation(c(2004, 2002)))
  expect_identical(r$fits[[2]]$fit$parameters$rdev_est[c(2, 4)], c(0.3, 0.3))
  expect_identical(plot_opal_profile(x)$labels$x, "rdev_est[4]")
  # A profile that was stored before it had the internal form shows it from its points.
  stored <- x$derived$profile$result
  before <- stored[setdiff(names(stored), c("internal", "names"))]
  shown <- .opal_profile_shown(before, "internal")
  expect_identical(shown[names(r) != "fits"], r[names(r) != "fits"])
  expect_identical(.opal_profile_shown(before), before)
  # Of a profile of a point, only what this profile holds.
  y <- profile_quiet(r$fits[[1]], "log_B0", 6.7, names = "internal")$derived$profile$result
  shown <- .opal_profile_shown(y[setdiff(names(y), c("internal", "names"))], "internal")
  expect_identical(shown[c("labels", "element")], list(labels = "log_B0", element = 1L))
  expect_identical(shown$table$value, 6.7)
  before$fits[1] <- list(NULL)
  expect_error(.opal_profile_shown(before, "internal"), "Run opal_profile() again", fixed = TRUE,
               class = "opal_profile_no_internal")
  refused <- function(..., class = "opal_profile_parameter") {
    names_said(opal_profile(fit, ..., names = "internal"), class)
  }
  # The fourth element and the estimate called rdev_est[3] are not the same.
  text <- refused("rdev_est[3]", 0)
  expect_match(text, "element = 3 is 'recruitment_deviation[2003]'", fixed = TRUE)
  expect_match(text, "`rdev_est[3]` is element = 5, 'recruitment_deviation[2005]'", fixed = TRUE)
  expect_match(refused("rdev_est[9]", 0), "`rdev_est` has 5 elements", fixed = TRUE)
  for (element in list(0, 6, 1.5, NA, "2", 1:2)) {
    expect_match(refused("rdev_est", 0, element = element), "from 1 to 5", fixed = TRUE)
  }
  # Left out it is the first, as on 0.2.0's engine: here one that is fixed.
  expect_match(refused("rdev_est", 0), "'rdev_est[1]' is not estimated", fixed = TRUE)
  expect_match(refused("B0", 800), "'B0' is `log_B0`", fixed = TRUE)
  expect_match(refused("rdev_y", 0), "`rdev_y` is `rdev_est`", fixed = TRUE)
  expect_match(refused("log_b0", 7), "nearest name is `log_B0`", fixed = TRUE)
  expect_match(refused(NA_character_, 7), "column `internal`", fixed = TRUE)
  expect_match(refused("log_B0", 5, class = "opal_profile_values"),
               "'log_B0' must be from 5.8579 to 13.816, its bounds; 5 is outside", fixed = TRUE)
  # A printed bound is the bound, on this scale too.
  held <- .opal_profile_estimate(fit, "log_B0", 5.8579, names = "internal")
  expect_identical(held$engine_values, fit$bounds$lower[["log_B0"]])
  expect_equal(held$values, 350)
  # What a point holds is given on the scale of the name.
  point <- opal_derived(profile_quiet(fit, "B0", 800), "profile")$fits[[1]]
  expect_match(names_said(opal_profile(point, "log_B0", 7, names = "internal"),
                          "opal_profile_parameter"),
               "'log_B0' is held at 6.6846", fixed = TRUE)
  # A wrong readable name gives the nearest one, and how to use an internal one.
  text <- names_said(opal_profile(fit, "b0", 800), "opal_profile_parameter")
  expect_match(text, "The nearest name is 'B0'.", fixed = TRUE)
  expect_match(names_said(opal_profile(fit, "log_B0", 7), "opal_profile_parameter"),
               "names = \"internal\"", fixed = TRUE)
})

test_that("two internal values that are one in the unit stay two", {
  cfg <- s301_quiet(form(
    engine_config(engine_biology(n_age = 12), dt = 0.5), "selectivity_length", "a", "double_normal"))
  cfg <- s301_quiet(parameter_values(cfg, "selectivity", version = "a", slot = "plateau_fraction",
                                     lower = 0, upper = 1))
  fit <- names_attach(cfg)
  at <- c(15 - 1e-10, 3, 15)
  expect_identical(stats::plogis(at[1]), stats::plogis(at[3]))
  held <- .opal_profile_estimate(fit, "par_sel", at, 2, "internal")
  # The second could not be fitted, so it has no components.
  result <- list(table = data.frame(value = held$values, error = c(NA, "no fit", NA)),
                 components = data.frame(value = rep(held$values[c(1, 3)], each = 2), component = c("a", "b")),
                 labels = held$labels, unit = held$unit, names = "internal", internal = held$internal)
  shown <- .opal_profile_shown(result)
  expect_identical(shown$table$value, at)
  expect_identical(shown$components$value, at[c(1, 1, 3, 3)])
})

test_that("a rate and a slot are converted between the two scales", {
  cfg <- s301_quiet(form(
    engine_config(engine_biology(n_age = 12), dt = 0.5), "selectivity_length", "a", "double_normal"))
  cfg$parameters$estimate[cfg$parameters$parameter == "growth_k"] <- TRUE
  fit <- names_attach(cfg)
  e <- names_estimates(fit)
  all <- opal_parameter_names(fit)
  for (label in c("growth_k", "a:peak", "a:ascending_width", "a:plateau_fraction")) {
    at <- all[all$label == label, ]
    engine <- fit$fit$parameters[[at$internal]][at$place]
    held <- .opal_profile_estimate(fit, at$internal, engine, at$place, "internal")
    expect_equal(held$values, e$estimate[e$label == label], tolerance = 1e-10, info = label)
    expect_identical(held$labels, label)
    expect_identical(held$engine_values, engine)
  }
})

# opal_phases() -------------------------------------------------------------------------------

test_that("phases by readable name are those by internal name", {
  fit <- names_fit()
  phases <- opal_phases(fit, recruitment_deviation = 2, B0 = 3)
  # It prints with readable names; the list, also the stored one, is that of internal names.
  expect_output(print(phases), "  2: recruitment_deviation\n  3: B0\n", fixed = TRUE)
  one <- opal_phases(fit, "recruitment_deviation[2003]" = 2)
  expect_output(print(one), paste0("  1: recruitment_deviation[2002], recruitment_deviation[2004] ",
                                   "and recruitment_deviation[2005]\n"), fixed = TRUE)
  one$rdev_est[3] <- 1L
  expect_output(print(one), "  1: recruitment_deviation\n", fixed = TRUE)
  expect_output(print(phases["log_B0"]), "$log_B0", fixed = TRUE)
  # Changed by hand: as many numbers as before, of other vectors, or the vectors in another order.
  for (edit in list(function(p) { p$log_B0 <- NULL; p$log_cpue_q <- 2L; p },
                    function(p) { p[1:2] <- unclass(p)[2:1]; names(p) <- names(p)[2:1]; p })) {
    expect_output(print(edit(phases)), "$rdev_est\n[1] NA  2  2  2  2", fixed = TRUE)
  }
  expect_identical(lapply(summary(opal_update(fit, phases = one))$phases$changes, `[[`, "freed"),
                   list(c("B0", "recruitment_deviation", "catchability")))
  stored <- opal_update(fit, phases = phases)$phases
  expect_null(attributes(stored)$class)
  phases <- .opal_phases_plain(phases)
  expect_identical(stored, phases)
  expect_identical(phases, list(rdev_est = c(NA, 2L, 2L, 2L, 2L), log_B0 = 3L)[names(phases)])
  internal <- opal_phases(fit, rdev_est = 2, log_B0 = 3, names = "internal")
  expect_identical(phases[names(internal)], internal)
  # The configuration takes the same words.
  cfg <- s301_quiet(parameter_values(profile_config(), "recruitment_deviation", phase = 2))
  cfg <- s301_quiet(parameter_values(cfg, "B0", phase = 3))
  expect_identical(s301_object(cfg)$phases[names(phases)], phases)
  # One label, and with it what shares the estimate.
  plain <- function(...) .opal_phases_plain(opal_phases(...))
  expect_identical(do.call(plain, c(list(fit), stats::setNames(list(2), deviation(2004)))),
                   list(rdev_est = c(NA, 2L, 1L, 2L, 1L)))
  expect_identical(opal_phases(fit), list())
  x <- opal_update(fit, phases = phases)
  expect_identical(lapply(summary(x)$phases$changes, `[[`, "freed"),
                   list("catchability", "recruitment_deviation", "B0"))
  expect_output(print(summary(x)), "2: + recruitment_deviation", fixed = TRUE)
})

test_that("two quantities in one vector have phases of their own", {
  cfg <- profile_config()
  k <- cfg$parameters$parameter == "selectivity" & cfg$parameters$version == "a" &
    cfg$parameters$index <= 2
  cfg$parameters$estimate[k] <- TRUE
  cfg$parameters[k, c("lower", "upper")] <- list(c(-30, 0.1), c(0, 9))
  x <- s301_object(cfg)
  expected <- function(...) {
    out <- rep(NA_integer_, length(x$parameters$par_sel))
    out[1:2] <- c(...)
    if (!is.null(dim(x$parameters$par_sel))) dim(out) <- dim(x$parameters$par_sel)
    list(par_sel = out)
  }
  plain <- function(...) .opal_phases_plain(opal_phases(...))
  expect_identical(plain(x, selectivity = 2), expected(2L, 2L))
  expect_identical(plain(x, selectivity_age = 2), expected(2L, 2L))
  changes <- summary(opal_update(x, phases = opal_phases(x, "a:a50" = 2)))$phases$changes
  expect_identical(changes[[2]]$freed, "a:a50")
  expect_true("a:a95_minus_a50" %in% changes[[1]]$freed)
  expect_identical(plain(x, "a:a50" = 2), expected(2L, 1L))
  # A made-up table: elements 1 and 2 at length, 3 at age.
  e <- data.frame(block = "par_sel", parameter = "selectivity", position = 1:3, random = FALSE,
                  quantity = c("selectivity_length", "selectivity_length", "selectivity_age"),
                  label = c("a:l50", "a:l95_minus_l50", "b:a50"))
  expect_identical(.opal_rows_named("selectivity_length", e, "readable"), 1:2)
  expect_identical(.opal_rows_named("selectivity", e, "readable"), 1:3)
  expect_identical(.opal_parameter_words(e), e$quantity)
  expect_match(.opal_no_readable_text("par_sel", e), "'selectivity_length' and 'selectivity_age'",
               fixed = TRUE)
})

test_that("phases by a wrong name, twice, or of random effects too early are errors", {
  fit <- names_fit()
  phase <- function(name, ..., x = fit) {
    names_said(do.call(opal_phases, c(list(x), stats::setNames(list(2), name), list(...))))
  }
  expect_match(phase("b0"), "opal_parameter_names(x) has all", fixed = TRUE)
  expect_match(phase("log_B0"), "`log_B0` is 'B0'. For internal names use names = \"internal\"",
               fixed = TRUE)
  expect_match(phase("rdev_est[3]"), "is 'recruitment_deviation[2003]'", fixed = TRUE)
  expect_match(phase("rdev_y"), "is 'recruitment_deviation'", fixed = TRUE)
  expect_match(phase("recruitment_deviaton"), "nearest name is 'recruitment_deviation'", fixed = TRUE)
  expect_match(phase("steepness"), "'steepness' is not estimated", fixed = TRUE)
  expect_match(phase("recruitment_deviation", names = "internal"),
               "is `rdev_est`. For readable names use names = \"readable\"", fixed = TRUE)
  expect_match(phase("rdev_est[3]", names = "internal"), "without a number", fixed = TRUE)
  text <- names_said(opal_phases(fit, recruitment_deviation = 2, "recruitment_deviation[2003]" = 3),
                     "opal_parameter_twice")
  expect_match(text, "both mean 'recruitment_deviation[2003]'", fixed = TRUE)
  expect_match(text, "Name each estimate once, or give the phases in the configuration", fixed = TRUE)
  # A year that the model does not have.
  expect_match(phase("recruitment_deviation[1990]"),
               "The estimates go from 'recruitment_deviation[2002]' to 'recruitment_deviation[2005]'", fixed = TRUE)
  expect_silent(opal_phases(fit, recruitment_deviation = 2, "recruitment_deviation[2003]" = 2))
  expect_error(opal_phases(fit, B0 = 1.5), "whole numbers")
  expect_error(opal_phases(fit, B0 = 3), "contiguous")
  # The advice works when copied: the deviations go last, and phase 2, left empty, is closed.
  random <- s301_object(profile_config(random = TRUE))
  text <- names_said(opal_phases(random, recruitment_deviation = 2, B0 = 3), "opal_phases_random")
  expect_match(text, "free in phase 2", fixed = TRUE)
  call <- sub(".* Use (.*)[.]\\s*$", "\\1", text)
  expect_identical(call, "opal_phases(x, B0 = 2, recruitment_deviation = 2)")
  phases <- eval(parse(text = call), list(x = random))
  expect_identical(phases$rdev_est, c(NA, 2L, 2L, 2L, 2L))
  expect_match(names_said(opal_phases(random, "cpue:catchability" = 2), "opal_phases_random"),
               "Use opal_phases(x, \"cpue:catchability\" = 2, recruitment_deviation = 2).",
               fixed = TRUE)
})

test_that("internal names of phases are checked as readable ones are", {
  fit <- names_fit()
  point <- opal_derived(profile_quiet(fit, "B0", 800), "profile")$fits[[1]]
  expect_match(names_said(opal_phases(fit, log_h = 2, names = "internal")),
               "'log_h' is not estimated in this model", fixed = TRUE)
  expect_match(names_said(opal_phases(point, log_B0 = 2, names = "internal")),
               "'log_B0' is held by this point", fixed = TRUE)
  phases <- opal_phases(fit, rdev_est = 2, log_B0 = 3, names = "internal")
  expect_identical(phases, list(rdev_est = c(NA, 2L, 2L, 2L, 2L), log_B0 = 3L))
  # One of a vector is held, and the others are fixed.
  cfg <- fit$config
  k <- which(cfg$parameters$parameter == "selectivity" & cfg$parameters$version == "a")[1]
  cfg$parameters$estimate[k] <- TRUE
  cfg$parameters[k, c("lower", "upper")] <- list(-30, 0)
  fit <- names_attach(cfg)
  point <- s301_quiet(.opal_pin(fit, .opal_profile_estimate(fit, "a:a50", -20), 1L))
  expect_match(names_said(opal_phases(point, selectivity = 2)), "'selectivity' is held by this point",
               fixed = TRUE)
  expect_match(names_said(opal_phases(point, par_sel = 2)), "held by this point", fixed = TRUE)
})

test_that("a fixed element beside random ones is fixed, and no hint leads to a random one", {
  x <- s301_fit(s301_object(profile_config(random = TRUE)), newton_steps = 0L)
  fixed <- deviation(2001)
  profile <- function(...) names_said(opal_profile(x, ...), "opal_profile_parameter")
  jitter <- function(...) names_said(opal_jitter(x, 1, ...))
  one <- stats::setNames(list(2), fixed)
  expect_match(names_said(do.call(opal_phases, c(list(x), one))), "not estimated in this model")
  expect_match(jitter(parameters = fixed), "not estimated in this model")
  expect_match(profile(fixed, 0), "not estimated in this fit")
  expect_match(profile("rdev_est", 0, element = 1, names = "internal"), "not estimated in this fit")
  expect_match(profile("rdev_y[1]", 0), "not estimated in this fit")
  expect_match(profile("rdev_y[2]", 0), "random effects, which have no profile")
  expect_match(profile("recruitment_deviation", 0),
               "the estimates of 'recruitment_deviation' are random effects, which have no profile",
               fixed = TRUE)
  # A model in which only random effects are estimated has no starting value.
  cfg <- s301_random(s301_config(estimate = "recruitment_deviation", rec_lambda = 1))
  expect_match(names_said(opal_jitter(s301_object(cfg), 1, parameters = "B1")),
               "nothing that this function takes is estimated", fixed = TRUE)
  text <- jitter(parameters = "rdev_est")
  expect_match(text, "random effects, which are not starting values", fixed = TRUE)
  expect_no_match(text, "For internal names")
  for (name in c("foo", "recruitment_dev", deviation(1990))) {
    expect_match(jitter(parameters = name), "There are 'B0' and 'catchability'.", fixed = TRUE)
    expect_no_match(profile(name, 0), "There are[^.]*recruitment|begin with it|go from")
    # The nearest name is one that is taken too.
    for (text in c(jitter(parameters = name), profile(name, 0))) {
      expect_match(text, "The nearest name is '(B0|catchability|cpue:catchability)'")
    }
  }
  expect_match(names_said(do.call(opal_phases, c(list(x), stats::setNames(list(2), deviation(1990))))),
               "go from 'recruitment_deviation[2002]' to 'recruitment_deviation[2005]'", fixed = TRUE)
})

test_that("the last example of opal_phases() puts one deviation in a phase of its own", {
  root <- spec338_root()
  page <- if (is.null(root)) tools::Rd_db("opal")[["opal_phases.Rd"]] else
    tools::parse_Rd(file.path(root, "man", "opal_phases.Rd"))
  file <- withr::local_tempfile(fileext = ".R")
  tools::Rd2ex(page, file)
  code <- new.env(parent = globalenv())
  capture.output(s301_quiet(sys.source(file, code)))
  expected <- rep(2L, 75)
  expected[3] <- 3L
  expect_identical(code$assessment$phases$rdev_est, expected)
})

# opal_jitter() -------------------------------------------------------------------------------

test_that("starts by readable name are those by internal name, with internal names", {
  fit <- names_fit()
  jitter <- function(...) opal_jitter(fit, 1, seed = 3, ...)
  par <- names(opal_rtmb(fit)$par)
  expect_identical(names(jitter()[[2]]), par)
  expect_identical(jitter(parameters = "recruitment_deviation"),
                   jitter(parameters = "rdev_est", names = "internal"))
  # The scale is that of the engine in both forms.
  expect_identical(jitter(scale = c(B0 = 0.5, catchability = 0.2)),
                   jitter(scale = c(log_B0 = 0.5, log_cpue_q = 0.2), names = "internal"))
  moved <- function(...) {
    starts <- jitter(...)
    which(starts[[2]] != starts[[1]])
  }
  # One estimate by any of its labels; rdev_est[1] is that of 2002 and 2004.
  first <- which(par == "rdev_est")[1]
  for (year in c(2002, 2004)) {
    expect_identical(unname(moved(parameters = deviation(year))), first)
    expect_identical(unname(moved(scale = stats::setNames(0.1, deviation(year)))), first)
  }
  expect_identical(unname(moved(parameters = c("B0", deviation(2005)))),
                   c(which(par == "log_B0"), which(par == "rdev_est")[3]))
  # Both arguments together: what is in both.
  expect_identical(unname(moved(parameters = c("B0", "catchability"), scale = c(B0 = 0.1))),
                   which(par == "log_B0"))
  expect_match(names_said(jitter(parameters = "log_B0")), "`log_B0` is 'B0'", fixed = TRUE)
  expect_match(names_said(jitter(scale = c(b0 = 1))), "nearest name is 'B0'", fixed = TRUE)
  expect_match(names_said(jitter(parameters = "steepness")), "is not estimated", fixed = TRUE)
  expect_match(names_said(jitter(parameters = "B0", names = "internal")), "`log_B0`", fixed = TRUE)
  twice <- stats::setNames(c(0.1, 0.2), deviation(c(2002, 2004)))
  expect_match(names_said(jitter(scale = twice), "opal_parameter_twice"), "different numbers")
  random <- s301_object(profile_config(random = TRUE))
  expect_match(names_said(opal_jitter(random, 1, parameters = "recruitment_deviation")),
               "a random effect, which is not one of the starting values", fixed = TRUE)
  # What a point of a profile holds.
  point <- opal_derived(profile_quiet(fit, "B0", 800), "profile")$fits[[1]]
  expect_match(names_said(opal_jitter(point, 1, parameters = "B0")), "held by this point",
               fixed = TRUE)
})

# The argument --------------------------------------------------------------------------------

test_that("0.2.0's engine keeps its names, and says so of readable ones", {
  old <- s301_fit(s301_object(profile_config(), engine = "0.2.0"))
  calls <- list(
    function(...) opal_phases(old, rdev_y = 2, ...),
    function(...) opal_jitter(old, 1, scale = c(log_B0 = 0.1), seed = 1, ...),
    function(...) opal_derived(profile_quiet(old, "log_B0", 7, ...), "profile")$table)
  for (f in calls) {
    expect_identical(f(names = "internal"), f())
    expect_match(names_said(f(names = "readable"), "opal_names_argument"), "names = \"internal\"",
                 fixed = TRUE)
  }
  x <- profile_quiet(old, "log_B0", 7)
  expect_identical(plot_opal_profile(x)$labels$x, "log_B0[1]")
  expect_error(plot_opal_profile(x, names = "readable"), class = "opal_names_argument")
  expect_identical(opal_derived(x, "profile", names = "internal"), opal_derived(x, "profile"))
  fit <- names_fit()
  for (wrong in list("Readable", NA_character_, 1, NULL, character(), c("internal", "readable"))) {
    expect_error(opal_jitter(fit, 1, names = wrong), "must be \"readable\" or \"internal\"",
                 class = "opal_names_argument")
  }
  # A stored result that is no profile has no such form.
  x <- .opal_store_derived(fit, "other", list(a = 1), "fit", list())
  expect_error(opal_derived(x, "other", names = "internal"), "is for a profile",
               class = "opal_names_argument")
})
