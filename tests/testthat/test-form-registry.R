# The form registry (#297; R/opal-forms.R): one place for the facts of each form.

# Registers a form for one test; the registry is restored when the test ends.
local_form <- function(quantity, form, entry, env = parent.frame()) {
  forms <- .opal_forms
  forms[[quantity]]$forms[[form]] <- entry
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal", .env = env)
}

toy_two_slot <- function(...) .opal_form_entry(
  "selectivity", engine = function(x, par) stats::plogis((x - par[1]) / exp(par[2])),
  slots = .opal_form_slot_table(slot = c("mid", "spread"), kind = c("loc", "width"),
                                estimate = TRUE), ...)

toy_knots <- function(knots = c(30, 60, 90)) .opal_form_entry(
  "toy_value", count = "toy_knot", options = list(toy_knot = knots),
  estimate = "toy_value",
  engine = function(x, par, options) stats::approx(options$toy_knot, par, x, rule = 2)$y)

toy_config <- function(form) {
  cfg <- setup_legacy_config("opakapaka")
  fleet <- cfg$version_map$target[cfg$version_map$quantity == "selectivity_length"][1]
  cfg <- suppressMessages(form(cfg, "selectivity_length", fleet, form))
  vm <- cfg$version_map
  version <- vm$version[vm$quantity == "selectivity_length" & vm$target == fleet]
  p <- cfg$parameters
  list(cfg = cfg, fleet = fleet, version = version,
       rows = p[p$quantity == "selectivity_length" & p$version == version, ])
}

test_that("the quantities, targets and offered forms are CONFIG-SPEC 7.2's", {
  offered <- list(
    selectivity_length = c("logistic", "double_normal", "double_richards", "fixed", "none"),
    selectivity_age = c("logistic", "double_normal", "double_richards", "fixed", "none"),
    catchability = c("estimated", "analytic"),
    growth = c("von_bertalanffy", "richards", "cessation"),
    growth_variability = c("cv", "sd"), natural_mortality = "vector", maturity = "vector",
    fecundity = "vector", weight = "vector", spawning_potential = "vector",
    sex_ratio = "vector", length_weight = "power", stock_recruit = "beverton_holt",
    survival = "none", movement = "matrix")
  expect_identical(.opal_form_quantities(reserved = FALSE), names(offered))
  for (q in names(offered)) {
    expect_identical(.opal_form_names(q, reserved = FALSE), offered[[q]], info = q)
  }
  reserved <- c("recruitment_distribution", "ageing_error", "retention", "discard_mortality")
  expect_identical(.opal_form_quantities(), c(names(offered), reserved))
  target <- vapply(.opal_form_quantities(), .opal_form_target, character(1))
  expect_identical(target[!is.na(target)], c(
    selectivity_length = "fleet", selectivity_age = "fleet", catchability = "index",
    stock_recruit = "pool", recruitment_distribution = "pool", ageing_error = "fleet",
    retention = "fleet", discard_mortality = "fleet"))
})

test_that("unknown quantities, forms and parameters give NULL", {
  expect_null(.opal_form("selectivity_length", "nothing"))
  expect_null(.opal_form("nothing", "logistic"))
  expect_null(.opal_form_slots("growth", "richards"))
  expect_null(.opal_form_function("selectivity_length", "none", "start"))
  expect_null(.opal_form_parameter("nothing"))
  # A parameter of the parameter registry is not the form registry's.
  expect_null(.opal_form_parameter("selectivity"))
  share <- .opal_form_parameter("recruitment_share")
  expect_identical(share$transform, "logit")
  expect_true(share$reserved)
})

test_that("every entry is complete and what it names exists", {
  for (q in .opal_form_quantities()) for (f in .opal_form_names(q)) {
    entry <- .opal_form(q, f)
    info <- paste(q, f)
    for (p in c(entry$parameters, names(entry$options))) {
      expect_false(is.null(.opal_setup_parameter_spec(p)), info = paste(info, p))
    }
    expect_true(all(c(entry$optional, entry$estimate) %in% entry$parameters), info = info)
    expect_true(is.null(entry$slots) || is.na(entry$count), info = info)
    if (startsWith(q, "selectivity") && length(entry$parameters)) {
      expect_true(!is.null(entry$slots) || !is.na(entry$count), info = info)
    }
    expect_true(is.na(entry$count) || is.numeric(entry$count) ||
                  entry$count %in% c("age", "length", names(entry$options)), info = info)
    for (field in c("start", "check", "derived", "engine")) {
      expect_true(is.null(entry[[field]]) || is.function(.opal_form_function(q, f, field)),
                  info = paste(info, field))
    }
    slots <- entry$slots
    if (is.null(slots)) next
    # form() writes the rows of the slots as "selectivity".
    expect_identical(entry$parameters, "selectivity", info = info)
    expect_false(anyNA(slots), info = info)
    expect_true(all(slots$kind %in% names(.opal_sel_kinds)), info = info)
    expect_true(all(slots$init >= slots$lower & slots$init <= slots$upper), info = info)
    expect_true(all(names(entry$width_checks) %in% slots$slot), info = info)
    expect_true(all(entry$width_checks %in% c("never95", "flat", "rising")), info = info)
    # "never95" adds the width to the form's location.
    if ("never95" %in% entry$width_checks) {
      expect_identical(sum(slots$kind == "loc"), 1L, info = info)
    }
  }
  # Forms that share a parameter only the registry holds agree on its transform.
  transforms <- list()
  for (q in .opal_form_quantities()) for (f in .opal_form_names(q)) {
    entry <- .opal_form(q, f)
    for (p in setdiff(c(entry$parameters, names(entry$options)), .opal_parameter_spec$parameter)) {
      tr <- if (p %in% names(entry$transform)) entry$transform[[p]] else "none"
      transforms[[p]] <- unique(c(transforms[[p]], tr))
    }
  }
  expect_true(all(lengths(transforms) == 1L))
  expect_identical(.opal_form_codes("selectivity_length"),
                   c(logistic = 1L, double_normal = 2L, double_richards = 3L))
  expect_identical(.opal_form_codes("selectivity_age"), .opal_form_codes("selectivity_length"))
  expect_identical(unname(.opal_form_codes("growth")), c("vonB", "richards", "cessation"))
})

test_that("a new form with slots needs an entry and nothing else, up to the adapter", {
  skip_on_cran()
  local_form("selectivity_length", "toy_two_slot", toy_two_slot())
  toy <- toy_config("toy_two_slot")
  grid <- .opal_sel_grid(toy$cfg, "selectivity_length")
  expect_identical(toy$rows$index, 1:2)
  expect_equal(toy$rows$init, c(grid$mu, grid$s))
  expect_identical(toy$rows$estimate, c(TRUE, TRUE))
  expect_identical(toy$rows$transform, c("none", "log"))
  cfg <- parameter_values(toy$cfg, "selectivity", version = toy$version, slot = "mid", init = 42)
  changed <- cfg$parameters$quantity == "selectivity_length" &
    cfg$parameters$version == toy$version & cfg$parameters$index == 1L
  expect_identical(cfg$parameters$init[changed], 42)
  expect_match(paste(utils::capture.output(summary(cfg)), collapse = " "), "mid 42")
  # Every check passes; only the 0.2.0 adapter refuses the form.
  e <- setup_error(cfg)
  expect_identical(e$phase, "inputs")
  expect_identical(nrow(e$problems), 1L)
  expect_s3_class(e, "opal_setup_option")
  expect_match(conditionMessage(e), sprintf(
    "Selectivity form 'toy_two_slot' of '%s' is not available on this engine.", toy$fleet),
    fixed = TRUE)
  # A missing slot is counted against the form's number of slots.
  short <- cfg
  short$parameters <- short$parameters[!(changed), ]
  expect_match(conditionMessage(setup_error(short)),
               'slot of form "toy_two_slot" (2); element 1 is missing', fixed = TRUE)
})

test_that("a form's own functions are used where the 0.2.0 forms' are", {
  skip_on_cran()
  local_form("selectivity_length", "toy_two_slot", toy_two_slot(
    start = function(g) c(1, 0.5),
    check = function(version, value, grid, issue) {
      issue("setup_selectivity_value", sprintf("toy check: mid %.1f", value[["mid"]]))
    },
    derived = function(value, grid, quantity) sprintf("toy derived %s", grid$unit),
    width_checks = c(spread = "flat")))
  toy <- toy_config("toy_two_slot")
  grid <- .opal_sel_grid(toy$cfg, "selectivity_length")
  expect_equal(toy$rows$init, c(grid$mu + grid$s, grid$s * exp(0.5)))
  expect_match(paste(utils::capture.output(summary(toy$cfg)), collapse = " "), "toy derived")
  cfg <- parameter_values(toy$cfg, "selectivity", version = toy$version, slot = "mid", init = 42)
  expect_match(conditionMessage(setup_error(cfg)), "toy check: mid 42.0", fixed = TRUE)
  cfg <- parameter_values(cfg, "selectivity", version = toy$version, slot = "spread",
                          init = 2 * grid$span)
  suppressWarnings(expect_message(try(opal_setup(cfg), silent = TRUE), "nearly flat",
                                  class = "opal_setup_selectivity_implausible_width"))
})

test_that("a form of a later stage stops with its stage message", {
  skip_on_cran()
  local_form("selectivity_length", "toy_two_slot",
             toy_two_slot(stage = "5", title = "selectivity", id = "stage_selectivity_form"))
  expect_s3_class(setup_error(toy_config("toy_two_slot")$cfg), "opal_stage_selectivity_form")
})

test_that("a new form's option rows set its number of values", {
  skip_on_cran()
  local_form("selectivity_length", "toy_knots", toy_knots())
  toy <- toy_config("toy_knots")
  expect_identical(toy$rows$parameter, rep(c("toy_knot", "toy_value"), each = 3))
  expect_identical(toy$rows$index, rep(1:3, 2))
  expect_identical(toy$rows$init, c(30, 60, 90, 0, 0, 0))
  expect_identical(toy$rows$estimate, rep(c(FALSE, TRUE), each = 3))
  expect_identical(.opal_form_count(toy$cfg, "selectivity_length", toy$version), 3L)
  expect_identical(.opal_form_required("selectivity_length", "toy_knots"),
                   c("toy_value", "toy_knot"))
  e <- setup_error(toy$cfg)
  expect_identical(e$phase, "inputs")
  expect_match(conditionMessage(e), "'toy_knots'", fixed = TRUE)

  cfg <- toy$cfg
  knot <- toy$rows[3, ]
  knot$index <- 4L
  knot$init <- 120
  cfg$parameters <- rbind(cfg$parameters, knot)
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_parameter_value")
  expect_match(conditionMessage(e), sprintf(paste0(
    "Parameter 'toy_value' (version '%s') has 3 rows but needs one per slot of form ",
    "\"toy_knots\" (4); element 4 is missing."), toy$version), fixed = TRUE)
  # No option rows: both parameters are reported missing.
  cfg <- toy$cfg
  cfg$parameters <- cfg$parameters[!(cfg$parameters$parameter %in% c("toy_knot", "toy_value")), ]
  expect_identical(.opal_form_count(cfg, "selectivity_length", toy$version), 0L)
  e <- setup_error(cfg)
  expect_match(conditionMessage(e), "toy_value", fixed = TRUE)
  expect_match(conditionMessage(e), "toy_knot", fixed = TRUE)
})

test_that("form() names the option a form has no default for", {
  skip_on_cran()
  local_form("selectivity_length", "toy_knots", toy_knots(knots = numeric()))
  cfg <- setup_legacy_config("opakapaka")
  suppressMessages(expect_message(cfg <- form(cfg, "selectivity_length", form = "toy_knots"),
                                  "toy_knot", class = "opal_verb_form_values"))
  expect_false(any(cfg$parameters$quantity == "selectivity_length"))
})

test_that("engine functions are called with the options of a form that has them", {
  local_form("selectivity_length", "toy_two_slot", toy_two_slot())
  local_form("selectivity_length", "toy_knots", toy_knots())
  two <- .opal_form_function("selectivity_length", "toy_two_slot", "engine")
  expect_equal(two(c(40, 50), c(40, log(10))), stats::plogis(c(0, 1)))
  knots <- .opal_form_function("selectivity_length", "toy_knots", "engine")
  expect_equal(knots(c(30, 45, 60), c(0, 1, 2), list(toy_knot = c(30, 60, 90))), c(0, 0.5, 1))
  expect_identical(.opal_form_function("selectivity_length", "logistic", "engine"), sel_logistic)
})

# Calls `visit(call, name of the function)` on every call of every function of opal.
walk_namespace <- function(visit) {
  ns <- asNamespace("opal")
  walk <- function(e, name) {
    if (!is.call(e) && !is.pairlist(e)) return(invisible())
    if (is.call(e)) visit(e, name)
    # An empty argument (x[i, ]) is the empty symbol, which cannot be used.
    empty <- vapply(as.list(e), function(x) identical(x, quote(expr = )), logical(1))
    for (a in as.list(e)[!empty]) walk(a, name)
  }
  for (name in ls(ns, all.names = TRUE)) {
    f <- ns[[name]]
    if (!is.function(f) || is.primitive(f)) next
    walk(formals(f), name)
    walk(body(f), name)
  }
}

test_that("no other function or data object lists the forms of a quantity", {
  skip_if(nzchar(Sys.getenv("R_COVR")), "covr rewrites the function bodies")
  # The registry, the 0.2.0 engine's own functions, and .opal_growth_curve(),
  # which calls get_growth() (until #309).
  allowed <- c(".opal_forms", "sel_length", "get_growth", ".is_growth_model",
               ".is_growth_sd_model", ".validate_growth_options", ".validate_growth_values",
               ".opal_growth_curve")
  # "none", "fixed" and "vector" are values of other columns too.
  sets <- lapply(.opal_form_quantities(), function(q) {
    setdiff(.opal_form_names(q), c("none", "fixed", "vector"))
  })
  sets <- unique(sets[lengths(sets) > 1L])
  lists_forms <- function(x) any(vapply(sets, function(s) sum(s %in% x) >= 2L, logical(1)))
  found <- character()
  walk_namespace(function(e, name) {
    a <- as.list(e)[-1]
    strings <- unlist(lapply(a, function(x) if (is.character(x)) x))
    if (lists_forms(strings) || lists_forms(names(a))) found <<- c(found, name)
  })
  # All the names and strings of a data object, however nested.
  words <- function(x) {
    c(names(x), if (is.character(x)) x, if (is.list(x)) unlist(lapply(x, words)))
  }
  ns <- asNamespace("opal")
  for (name in ls(ns, all.names = TRUE)) {
    if (!is.function(ns[[name]]) && !is.environment(ns[[name]]) && lists_forms(words(ns[[name]]))) {
      found <- c(found, name)
    }
  }
  found <- setdiff(found, allowed)
  expect_identical(found, character(), info = paste0(
    "These list the forms of a quantity; read them from the form registry instead ",
    "(.opal_form_names(), .opal_form(); R/opal-forms.R): ", toString(found)))
})

test_that("functions that handle selectivity take the number of slots from the registry", {
  skip_if(nzchar(Sys.getenv("R_COVR")), "covr rewrites the function bodies")
  # The 0.2.0 engine's curves, the conversions to and from Stock Synthesis and the
  # examples' 0.2.0 inputs have six slots.
  allowed <- c("sel_double_normal", "sel_double_richards", "double_richards_natural",
               "convert_rtmb_selex_to_ss3", "convert_ss3_selex_to_rtmb",
               "opaka_quickstart_inputs", "opal_example_inputs")
  ns <- asNamespace("opal")
  handles <- function(name) {
    any(grepl("selectivity|par_sel|opal_form_slots", c(name, deparse(ns[[name]]))))
  }
  # Digits, sizes and arithmetic other than a product are not counts of slots.
  other <- c("signif", "format", "round", "-", "+", "/", "^")
  found <- character()
  walk_namespace(function(e, name) {
    if (is.name(e[[1]]) && as.character(e[[1]]) %in% other) return()
    a <- as.list(e)[-1]
    a <- a[!(rlang::names2(a) %in% c("max", "digits"))]
    six <- vapply(a, function(x) is.numeric(x) && length(x) == 1L && x %in% 6, logical(1))
    if (any(six)) found <<- c(found, name)
  })
  found <- Filter(handles, setdiff(found, allowed))
  expect_identical(found, character(), info = paste0(
    "A constant 6 in a function that handles selectivity; use nrow(.opal_form_slots(quantity, ",
    "form)), or .opal_legacy_sel_slots for the columns of `par_sel`: ", toString(found)))
})

test_that("form()'s help names every offered form and every slot", {
  root <- spec338_root()
  page <- if (is.null(root)) tools::Rd_db("opal")[["form.Rd"]] else
    tools::parse_Rd(file.path(root, "man", "form.Rd"))
  skip_if(is.null(page), "no help pages installed")
  text <- paste(unlist(page), collapse = " ")
  words <- character()
  for (q in .opal_form_quantities(reserved = FALSE)) {
    forms <- .opal_form_names(q, reserved = FALSE)
    if (length(forms) > 1L) words <- c(words, sprintf('"%s"', forms))
    for (f in forms) {
      s <- .opal_form_slots(q, f)
      words <- c(words, s$slot[s$kind != "unused"])
    }
  }
  missing <- Filter(function(w) !grepl(w, text, fixed = TRUE), unique(words))
  expect_identical(missing, character())
})

test_that("CONFIG-SPEC 7.2 and 5.12a name the registry's forms and slots", {
  spec <- strsplit(spec338_read("dev", "CONFIG-SPEC.md"), "\n", fixed = TRUE)[[1]]
  section <- function(start) {
    from <- grep(start, spec)[1] + 1L
    rows <- spec[from:length(spec)]
    rows[seq_len(grep("^##", rows)[1] - 1L)]
  }
  ticked <- function(x) gsub("`", "", regmatches(x, gregexpr("`[^`]+`", x))[[1]])
  text <- section("^### 7.2 ")
  # Reserved selectivity forms are named in the text below the table.
  splines <- c("cubic_spline", "cubic_spline_monotone")
  expect_true(all(vapply(splines, function(f) any(grepl(f, text, fixed = TRUE)), logical(1))))
  seen <- character()
  for (row in strsplit(grep("^\\| `", text, value = TRUE), "|", fixed = TRUE)) {
    forms <- gsub('"', "", grep('^"', ticked(row[4]), value = TRUE))
    for (q in intersect(ticked(row[2]), .opal_form_quantities())) {
      expect_setequal(setdiff(.opal_form_names(q), splines), forms)
      seen <- c(seen, q)
    }
  }
  expect_setequal(seen, .opal_form_quantities())
  rows <- do.call(rbind, lapply(strsplit(grep("^\\| .*\\| [1-6](-6)? \\| `", spec, value = TRUE),
                                         "|", fixed = TRUE), function(x) trimws(x[2:4])))
  form <- gsub(" ", "_", tolower(rows[, 1]))
  for (i in seq_along(form)[-1]) if (!nzchar(form[i])) form[i] <- form[i - 1L]
  for (f in names(.opal_form_codes("selectivity_length"))) {
    slots <- .opal_form_slots("selectivity_length", f)$slot
    named <- unlist(lapply(rows[form == f, 3], ticked))
    expect_identical(named, if (f == "logistic") slots[c(1:3, 6)] else slots, info = f)
  }
})

# Tests written from the specification ---------------------------------------------------
#
# Their author worked from the issue, CONFIG-SPEC and the design, not from the code.
# The conversions of small_natural() are typed from CONFIG-SPEC 5.12a. Expected
# values that the specification does not give were taken from 3c0a5322, the commit
# before the registry.

small_data <- function(compositions = TRUE) {
  data <- list(
    fleets = data.frame(fleet = c("ll", "ps"), type = "fishery", units = "t"),
    catch = data.frame(fleet = rep(c("ll", "ps"), each = 3), year = rep(2001:2003, 2),
                       value = c(120, 135, 110, 50, 60, 55), units = "t"),
    indices = data.frame(index = "cpue", fleet = "ll", year = 2001:2003,
                         value = c(1.2, 1, 0.8), sd_log = 0.2))
  if (compositions) {
    data$compositions <- data.frame(
      fleet = rep(c("ll", "ps"), each = 8), type = "length", year = 2002L,
      bin_lower = rep(seq(10, 80, 10), 2), bin_upper = rep(seq(20, 90, 10), 2),
      count = c(1, 3, 10, 30, 40, 20, 8, 2, 5, 20, 40, 30, 10, 5, 2, 1))
  }
  do.call(opal_data, data)
}

# Ten 10 cm bins (midpoints 15 to 105) and ages 1 to 15, default preset.
small_config <- function(compositions = TRUE, biology_inputs = TRUE, grid = TRUE) {
  args <- list(small_data(compositions), dt = 1, catch_method = "harvest_rate")
  if (biology_inputs) {
    args$biology <- biology(natural_mortality = 0.2, growth = c(Linf = 100, k = 0.2, t0 = 0),
                            growth_cv = c(0.1, 0.1), maturity = c(length_50 = 50, length_95 = 70),
                            length_weight = c(a = 1e-5, b = 3), steepness = 0.8, n_age = 15)
  }
  if (grid) args$length_bins <- c(start = 10, width = 10, count = 10)
  suppressMessages(suppressWarnings(do.call(opal_config, args)))
}

small_mids <- seq(15, 105, 10)
small_mu <- mean(small_mids)
small_s <- stats::sd(small_mids)

# Engine slot value `p` of a slot of `kind` as its natural value (5.12a).
small_natural <- function(p, kind, mu = small_mu, s = small_s) {
  mapply(function(p, kind) {
    switch(kind, loc = mu + p * s, width = exp(p) * s, dnwidth = s * sqrt(log(2) * exp(p)),
           prob = 1 / (1 + exp(-p)), shape = exp(p), unused = p)
  }, p, kind, USE.NAMES = FALSE)
}

small_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# The value of `expr` and the conditions it raised.
small_capture <- function(expr) {
  seen <- list()
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) {
      seen[[length(seen) + 1L]] <<- e
      NULL
    }),
    message = function(m) {
      seen[[length(seen) + 1L]] <<- m
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      seen[[length(seen) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
  list(value = value, conditions = seen)
}

# The text of the condition of class `opal_<id>` raised by `expr`, or
# character() when none was.
small_text <- function(expr, id) {
  seen <- small_capture(expr)$conditions
  hit <- Filter(function(x) inherits(x, paste0("opal_", id)), seen)
  vapply(hit, function(x) sub("\n$", "", conditionMessage(x)), character(1))
}

small_rows <- function(cfg, version = "ll", quantity = "selectivity_length") {
  p <- cfg$parameters
  out <- p[p$quantity == quantity & p$version %in% version, , drop = FALSE]
  row.names(out) <- NULL
  out
}

small_which <- function(cfg, parameter, version = "ll") {
  which(cfg$parameters$parameter == parameter & cfg$parameters$version %in% version)
}

toy_message <- function(form, fleet = "ll") sprintf(
  "Selectivity form '%s' of '%s' is not available on this engine.", form, fleet)

# Setup passes every check and stops at the 0.2.0 adapter.
expect_reaches_adapter <- function(cfg, form, message = toy_message(form)) {
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_option")
  expect_match(conditionMessage(e), message, fixed = TRUE)
}

sel_quantities <- c("selectivity_length", "selectivity_age")
parametric <- c("logistic", "double_normal", "double_richards")
splines <- c("cubic_spline", "cubic_spline_monotone")
vector_quantities <- c("natural_mortality", "maturity", "fecundity", "weight",
                       "spawning_potential", "sex_ratio")
slot_estimated <- list(
  logistic = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
  double_normal = c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE),
  double_richards = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE))

test_that("starts, estimated slots and engine bounds of the slots (CONFIG-SPEC 5.12, 5.12a)", {
  for (q in sel_quantities) {
    for (form in parametric) {
      tab <- .opal_form_slots(q, form)
      dn <- form == "double_normal"
      expect_equal(tab$estimate, slot_estimated[[form]])
      expect_equal(tab$init, if (dn) c(0, 0, 0, 0, -9, -9) else rep(0, 6))
      expect_equal(tab$lower, if (dn) c(-7, -7, -7, -7, -10, -10) else rep(-7, 6))
      expect_equal(tab$upper, rep(7, 6))
    }
  }
})

test_that(".opal_form_count() for named slots, numbers and grids", {
  skip_on_cran()
  cfg <- small_config()
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 6L)
  expect_identical(.opal_form_count(cfg, "catchability", "cpue"), 1L)
  expect_null(.opal_form_count(cfg, "growth", "base"))
  expect_null(.opal_form_count(cfg, "natural_mortality", "base"))
  fixed <- small_quiet(form(cfg, "selectivity_length", "ll", "fixed"))
  expect_identical(.opal_form_count(fixed, "selectivity_length", "ll"), 10L)
  fixed <- small_quiet(form(cfg, "selectivity_age", "ll", "fixed"))
  expect_identical(.opal_form_count(fixed, "selectivity_age", "ll"), 15L)
  bare <- small_config(compositions = FALSE, biology_inputs = FALSE, grid = FALSE)
  for (q in sel_quantities) {
    fixed <- small_quiet(form(bare, q, "ll", "fixed"))
    expect_null(.opal_form_count(fixed, q, "ll"))
  }
})

test_that(".opal_form_count() of a spline counts its knot rows (CONFIG-SPEC 5.9)", {
  skip_on_cran()
  cfg <- small_config()
  v <- cfg$versions
  cfg$versions$form[v$quantity == "selectivity_length" & v$version == "ll"] <- "cubic_spline"
  cfg$parameters <- cfg$parameters[-small_which(cfg, "selectivity"), ]
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 0L)
  row <- cfg$parameters[rep(1L, 4L), ]
  row$quantity <- "selectivity_length"
  row$parameter <- "selectivity_spline_knot"
  row$version <- "ll"
  row$index <- 1:4
  cfg$parameters <- rbind(cfg$parameters, row)
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 4L)
})

test_that(".opal_form_required() is parameters less optional ones (CONFIG-SPEC 9.4)", {
  expect_setequal(.opal_form_required("growth", "von_bertalanffy"),
                  c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                    "growth_ref_age_2"))
  expect_setequal(.opal_form_required("growth", "richards"),
                  c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                    "growth_ref_age_2", "growth_richards_b"))
  expect_setequal(.opal_form_required("growth", "cessation"),
                  c("growth_ref_age_1", "growth_ref_age_2", "growth_L0", "growth_rmax",
                    "growth_k_cessation", "growth_t50"))
  expect_setequal(.opal_form_required("growth_variability", "cv"),
                  c("growth_cv_1", "growth_cv_2"))
  expect_setequal(.opal_form_required("growth_variability", "sd"),
                  c("growth_sd_1", "growth_sd_2"))
  expect_setequal(.opal_form_required("stock_recruit", "beverton_holt"),
                  c("B0", "steepness", "sigma_r"))
  expect_setequal(.opal_form_required("length_weight", "power"),
                  c("length_weight_a", "length_weight_b"))
  for (q in vector_quantities) expect_identical(.opal_form_required(q, "vector"), q)
  for (form in splines) {
    # the parameter plus the counting option
    expect_setequal(.opal_form_required("selectivity_length", form),
                    c("selectivity_spline_value", "selectivity_spline_knot"))
  }
  expect_length(.opal_form_required("growth", "no_such_form"), 0L)
  expect_length(.opal_form_required("no_such_quantity", "vector"), 0L)
})

test_that(".opal_form_parameter() for registry-only names (CONFIG-SPEC 5.9, 5.12)", {
  fields <- c("parameter", "quantity", "engine", "source", "transform", "scale",
              "engine_lower", "engine_upper", "reserved", "id", "stage", "title")
  spline <- c("selectivity_spline_value", "selectivity_spline_knot",
              "selectivity_spline_gradient_low", "selectivity_spline_gradient_high",
              "selectivity_zero_below", "selectivity_zero_above", "selectivity_constant_above")
  expected <- c(
    lapply(stats::setNames(nm = spline), function(p) {
      list(q = sel_quantities, tr = "none", id = "stage_selectivity_form", stage = "5",
           title = "selectivity")
    }),
    list(
      recruitment_share = list(q = "recruitment_distribution", tr = "logit", id = "stage_area",
                               stage = "11b", title = "areas"),
      ageing_error_bias = list(q = "ageing_error", tr = "none", id = "stage_age_data",
                               stage = "not scheduled", title = "age data"),
      ageing_error_sd = list(q = "ageing_error", tr = "log", id = "stage_age_data",
                             stage = "not scheduled", title = "age data"),
      retention = list(q = "retention", tr = "none", id = "stage_retention",
                       stage = "not scheduled", title = "retention and discards"),
      retention_asymptote = list(q = "retention", tr = "none", id = "stage_retention",
                                 stage = "not scheduled", title = "retention and discards"),
      discard_mortality = list(q = "discard_mortality", tr = "none", id = "stage_retention",
                               stage = "not scheduled", title = "retention and discards")))
  for (p in names(expected)) {
    got <- .opal_form_parameter(p)
    want <- expected[[p]]
    expect_identical(names(got), fields, info = p)
    expect_identical(got$parameter, p)
    expect_setequal(got$quantity, want$q)
    expect_identical(got$engine, NA_character_)
    expect_identical(got$source, "parameter")
    expect_identical(got$transform, want$tr, info = p)
    expect_identical(got$scale, "none")
    expect_identical(c(got$engine_lower, got$engine_upper), c(-Inf, Inf))
    expect_true(got$reserved, info = p)
    expect_identical(c(got$id, got$stage, got$title), c(want$id, want$stage, want$title),
                     info = p)
  }
  # names the parameter registry holds, the four that belong to no form, unknown
  for (p in c("selectivity", "growth_L1", "catchability", "maturity", "selectivity_scale",
              "catch_sd", "initial_catch", "initial_recruitment_offset", "no_such")) {
    expect_null(.opal_form_parameter(p), info = p)
  }
})

test_that("stages, titles and ids of the forms this engine does not run (CONFIG-SPEC 9.5, 5.12a)", {
  later <- list(
    list("catchability", "analytic", "8", "catchability", "stage_catchability_form"),
    list("survival", "none", "not scheduled", "survival process error", "stage_survival_error"),
    list("movement", "matrix", "11b", "areas", "stage_area"),
    list("movement", "matrix_at_age", "11b", "areas", "stage_area"),
    list("recruitment_distribution", "shares", "11b", "areas", "stage_area"),
    list("ageing_error", "normal", "not scheduled", "age data", "stage_age_data"),
    list("retention", "logistic", "not scheduled", "retention and discards",
         "stage_retention"),
    list("discard_mortality", "vector", "not scheduled", "retention and discards",
         "stage_retention"))
  for (q in sel_quantities) {
    for (form in c("fixed", splines)) {
      later <- c(later, list(list(q, form, "5", "selectivity", "stage_selectivity_form")))
    }
  }
  for (x in later) {
    entry <- .opal_form(x[[1]], x[[2]])
    expect_identical(c(entry$stage, entry$title, entry$id), c(x[[3]], x[[4]], x[[5]]),
                     info = paste(x[[1]], x[[2]]))
  }
  now <- c(as.vector(outer(sel_quantities, c(parametric, "none"), paste)),
           "catchability estimated", "growth von_bertalanffy", "growth richards",
           "growth cessation", "growth_variability cv", "growth_variability sd",
           paste(vector_quantities, "vector"), "length_weight power",
           "stock_recruit beverton_holt")
  for (x in strsplit(now, " ")) {
    expect_identical(.opal_form(x[1], x[2])$stage, "1a", info = paste(x, collapse = " "))
  }
})

test_that("parameters, own parameters and default estimates (CONFIG-SPEC 5.12)", {
  cessation <- c("growth_L0", "growth_rmax", "growth_k_cessation", "growth_t50")
  entry <- .opal_form("growth", "cessation")
  expect_setequal(entry$own, cessation)
  expect_setequal(entry$estimate, cessation)
  expect_true(all(cessation %in% entry$parameters))
  expect_identical(.opal_form("growth", "richards")$own, "growth_richards_b")
  expect_setequal(.opal_form("growth_variability", "sd")$own, c("growth_sd_1", "growth_sd_2"))
  expect_identical(.opal_form("growth", "von_bertalanffy")$own, "growth_k_multiplier")
  # The 0.2.0 engine takes K multipliers with von Bertalanffy growth only.
  for (form in c("richards", "cessation")) {
    expect_false("growth_k_multiplier" %in% .opal_form("growth", form)$parameters)
  }
  expect_length(.opal_form("growth_variability", "cv")$own, 0L)
  expect_identical(.opal_form("catchability", "estimated")$parameters, "catchability")
  expect_identical(.opal_form("catchability", "estimated")$estimate, "catchability")
  expect_length(.opal_form("catchability", "analytic")$parameters, 0L)
  for (q in sel_quantities) {
    expect_identical(.opal_form(q, "fixed")$parameters,
                     if (q == "selectivity_age") "selectivity_at_age" else
                       "selectivity_at_length")
    expect_identical(.opal_form(q, "fixed")$count,
                     if (q == "selectivity_age") "age" else "length")
    expect_length(.opal_form(q, "none")$parameters, 0L)
  }
})

test_that("the registry is plain data: functions by name", {
  bad <- character()
  walk <- function(x, path) {
    if (is.function(x) || is.language(x) || is.environment(x)) {
      bad <<- c(bad, path)
    } else if (is.list(x)) {
      for (i in seq_along(x)) walk(x[[i]], paste0(path, "/", names(x)[i]))
    }
  }
  walk(get(".opal_forms", asNamespace("opal")), "")
  expect_identical(bad, character())
})

test_that("setup messages on implausible widths, in order (CONFIG-SPEC 5.12a)", {
  skip_on_cran()
  # Unchanged from 3c0a5322.
  cfg <- small_config()
  id <- "setup_selectivity_implausible_width"
  tail <- " Check the value, or set bounds on it."
  wide <- function(slot) paste0(
    slot, " of 'll' is 500 cm: the width exceeds the grid span, 90 cm; the curve is nearly flat over the grid.",
    tail)
  dn <- small_quiet(form(cfg, "selectivity_length", "ll", "double_normal"))
  dn$parameters$init[small_which(dn, "selectivity")] <- c(50, 0.5, 500, 500, 1e-3, 1e-3)
  expect_identical(small_text(opal_setup(dn), id),
                   c(wide("ascending_width"), wide("descending_width")))
  m <- cfg
  m$parameters$init[small_which(m, "selectivity")[1:2]] <- c(90, 60)
  expect_identical(small_text(opal_setup(m), id), paste0(
    "l95_minus_l50 of 'll' is 60 cm: L95 of 150 cm lies above the largest grid value, 105 cm; the curve never reaches 95% within the grid.",
    tail))
  dr <- small_quiet(form(cfg, "selectivity_length", "ll", "double_richards"))
  dr$parameters$init[small_which(dr, "selectivity")] <- c(90, 60, 1, 200, 100, 1)
  got <- small_text(opal_setup(dr), id)
  expect_identical(sub(" of 'll'.*", "", got),
                   c("ascending_l95_minus_l50", "descending_l05_minus_l50", "descending_offset"))
  expect_match(got[3], "the curve is still rising over the grid", fixed = TRUE)
})

test_that("a two-slot form: defaults of a version without rows", {
  skip_on_cran()
  local_form("selectivity_length", "toy_two_slot", toy_two_slot())
  set <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_two_slot"))
  bare <- set
  bare$parameters <- bare$parameters[-small_which(bare, "selectivity"), ]
  got <- small_rows(small_quiet(.opal_config_selectivity(bare))$cfg)
  want <- small_rows(set)
  for (column in c("index", "init", "lower", "upper", "estimate", "transform")) {
    expect_equal(got[[column]], want[[column]], info = column)
  }
})

test_that("a reserved toy form is content form() does not offer", {
  skip_on_cran()
  local_form("selectivity_length", "toy_reserved", toy_two_slot(
    reserved = TRUE, stage = "5", title = "selectivity", id = "stage_selectivity_form"))
  expect_true("toy_reserved" %in% .opal_form_names("selectivity_length"))
  expect_false("toy_reserved" %in% .opal_form_names("selectivity_length", reserved = FALSE))
  expect_length(small_text(form(small_config(), "selectivity_length", "ll",
                                  "toy_reserved"), "verb_option"), 1L)
})

test_that("a one-slot form", {
  skip_on_cran()
  local_form("selectivity_length", "toy_one", .opal_form_entry(
    parameters = "selectivity",
    slots = .opal_form_slot_table(slot = "mid", kind = "loc", estimate = TRUE)))
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_one"))
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 1L)
  expect_equal(small_rows(cfg)$init, small_mu)
  expect_identical(nrow(summary(cfg)$selectivity), 2L)
  expect_reaches_adapter(cfg, "toy_one")
})

test_that("an eight-slot form: no limit of six", {
  skip_on_cran()
  kind <- c("loc", "width", "dnwidth", "prob", "shape", "unused", "loc", "width")
  init <- c(0.5, -1, 0, 1, 0.25, 2, -0.5, 0.3)
  estimate <- rep(c(TRUE, FALSE), 4)
  local_form("selectivity_length", "toy_eight", .opal_form_entry(
    parameters = "selectivity",
    slots = .opal_form_slot_table(slot = paste0("s", 1:8), kind = kind, init = init,
                                  estimate = estimate, lower = -3, upper = 3)))
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_eight"))
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 8L)
  got <- small_rows(cfg)
  expect_identical(got$index, 1:8)
  expect_equal(got$init, small_natural(init, kind))
  expect_equal(got$lower, small_natural(rep(-3, 8), kind))
  expect_equal(got$upper, small_natural(rep(3, 8), kind))
  expect_identical(got$estimate, estimate)
  got <- small_quiet(parameter_values(cfg, "selectivity", version = "ll", slot = "s8",
                                        init = 7))
  expect_equal(small_rows(got)$init[8], 7)
  s <- summary(cfg)$selectivity
  expect_match(s$slots[s$version == "ll"], "s7 ")
  expect_reaches_adapter(cfg, "toy_eight")
  m <- cfg
  m$parameters <- m$parameters[-small_which(m, "selectivity")[8], ]
  expect_identical(small_text(opal_setup(m), "setup_parameter_value"), "Parameter 'selectivity' (version 'll') has 7 rows but needs one per slot of form \"toy_eight\" (8); element 8 is missing.")
})

test_that("an age-based toy form", {
  skip_on_cran()
  local_form("selectivity_age", "toy_age", toy_two_slot())
  expect_false("toy_age" %in% .opal_form_names("selectivity_length"))
  cfg <- small_quiet(form(small_config(), "selectivity_age", "ll", "toy_age"))
  got <- small_rows(cfg, quantity = "selectivity_age")
  expect_equal(got$init, c(8, stats::sd(1:15)))
  expect_identical(nrow(small_rows(cfg)), 0L)
  expect_reaches_adapter(cfg, "toy_age")
})

test_that("option rows are counted like value rows; none at all is reported", {
  skip_on_cran()
  local_form("selectivity_length", "toy_knots", toy_knots())
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_knots"))
  knots <- small_which(cfg, "toy_knot")
  m <- cfg
  m$parameters$index[knots[3]] <- 4L
  got <- small_text(opal_setup(m), "setup_parameter_value")
  expect_true(any(grepl("toy_knot", got) & grepl("outside 1-3", got)))
  m <- cfg
  m$parameters <- m$parameters[-knots, ]
  got <- small_text(opal_setup(m), "setup_parameter_value")
  expect_true(any(grepl("toy_knot", got)))
})

test_that("option rows out of order", {
  skip_on_cran()
  local_form("selectivity_length", "toy_knots", toy_knots())
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_knots"))
  rows <- c(small_which(cfg, "toy_knot"), small_which(cfg, "toy_value"))
  cfg$parameters[sort(rows), ] <- cfg$parameters[rows[c(6, 3, 5, 1, 4, 2)], ]
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 3L)
  expect_reaches_adapter(cfg, "toy_knots")
  got <- small_quiet(parameter_values(cfg, "toy_value", version = "ll", index = 2,
                                        init = 1.5))
  p <- small_rows(got)
  expect_equal(p$init[p$parameter == "toy_value" & p$index == 2], 1.5)
})

test_that("two versions with different numbers of knots in one model", {
  skip_on_cran()
  local_form("selectivity_length", "toy_knots", toy_knots())
  cfg <- small_config()
  for (f in c("ll", "ps")) {
    cfg <- small_quiet(form(cfg, "selectivity_length", f, "toy_knots"))
  }
  extra <- cfg$parameters[c(small_which(cfg, "toy_knot", "ps")[3],
                            small_which(cfg, "toy_value", "ps")[3]), ]
  extra$index <- 4L
  extra$init <- c(100, 0)
  cfg$parameters <- rbind(cfg$parameters, extra)
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ll"), 3L)
  expect_identical(.opal_form_count(cfg, "selectivity_length", "ps"), 4L)
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_option")
  expect_match(conditionMessage(e), "Selectivity form 'toy_knots'", fixed = TRUE)
  m <- cfg
  m$parameters <- m$parameters[-small_which(m, "toy_value", "ps")[4], ]
  expect_identical(small_text(opal_setup(m), "setup_parameter_value"), "Parameter 'toy_value' (version 'ps') has 3 rows but needs one per slot of form \"toy_knots\" (4); element 4 is missing.")
})

test_that("resetting and leaving a toy form with option rows (CONFIG-SPEC 7.2)", {
  skip_on_cran()
  local_form("selectivity_length", "toy_knots", toy_knots())
  base <- small_config()
  cfg <- small_quiet(form(base, "selectivity_length", "ll", "toy_knots"))
  extra <- cfg$parameters[small_which(cfg, "toy_knot")[3], ]
  extra$index <- 4L
  cfg$parameters <- rbind(cfg$parameters, extra)
  reset <- small_quiet(form(cfg, "selectivity_length", "ll", "toy_knots"))
  expect_identical(.opal_form_count(reset, "selectivity_length", "ll"), 3L)
  expect_identical(nrow(small_rows(reset)), 6L)
  back <- small_quiet(form(cfg, "selectivity_length", "ll", "logistic"))
  got <- small_rows(back)
  want <- small_rows(small_quiet(form(base, "selectivity_length", "ll", "logistic")))
  expect_identical(got$parameter, rep("selectivity", 6))
  expect_equal(got$init, want$init)
  expect_false(any(c("toy_knot", "toy_value") %in% back$parameters$parameter))
})

test_that("init and transform of a registry-only parameter", {
  skip_on_cran()
  local_form("selectivity_length", "toy_log", .opal_form_entry(
    parameters = "toy_log_value", count = "toy_log_knot",
    options = list(toy_log_knot = c(40, 80)), init = 0.25, estimate = "toy_log_value",
    transform = c(toy_log_value = "log")))
  spec <- .opal_form_parameter("toy_log_value")
  expect_identical(spec$transform, "log")
  expect_identical(spec$reserved, FALSE)
  expect_identical(.opal_form_parameter("toy_log_knot")$transform, "none")
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_log"))
  got <- small_rows(cfg)
  value <- got[got$parameter == "toy_log_value", ]
  expect_equal(value$init, c(0.25, 0.25))
  expect_identical(value$transform, c("log", "log"))
  expect_reaches_adapter(cfg, "toy_log")
})

test_that("two fleets sharing (mirroring) a toy version", {
  skip_on_cran()
  local_form("selectivity_length", "toy_two_slot", toy_two_slot())
  cfg <- small_quiet(vary(small_config(), "selectivity_length", "ps", by_mirror("ll")))
  got <- small_capture(form(cfg, "selectivity_length", "ps", "toy_two_slot"))
  expect_true(any(vapply(got$conditions, inherits, logical(1), "opal_verb_form_shared")))
  cfg <- got$value
  expect_identical(nrow(small_rows(cfg)), 2L)
  expect_identical(nrow(small_rows(cfg, "ps")), 0L)
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_setup_option")
  expect_match(conditionMessage(e), "Selectivity form 'toy_two_slot'", fixed = TRUE)
  back <- small_quiet(form(cfg, "selectivity_length", "ll", "logistic"))
  expect_identical(nrow(small_rows(back)), 6L)
})

test_that("a toy growth form: own parameters and required ones", {
  skip_on_cran()
  local_form("growth", "toy_growth", .opal_form_entry(
    parameters = c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                   "growth_ref_age_2"),
    own = "toy_rate", init = 0.5))
  expect_identical(.opal_form_names("growth", reserved = FALSE),
                   c("von_bertalanffy", "richards", "cessation", "toy_growth"))
  expect_true("toy_rate" %in% .opal_form_required("growth", "toy_growth"))
  cfg <- small_quiet(form(small_config(), "growth", form = "toy_growth"))
  v <- cfg$versions
  expect_identical(v$form[v$quantity == "growth"], "toy_growth")
  if (!"toy_rate" %in% cfg$parameters$parameter) {
    row <- cfg$parameters[cfg$parameters$parameter == "growth_k", ]
    row$parameter <- "toy_rate"
    row$transform <- "none"
    row$prior <- "none"
    row$prior_par1 <- row$prior_par2 <- NA_real_
    cfg$parameters <- rbind(cfg$parameters, row)
  }
  expect_reaches_adapter(cfg, message = "Growth form 'toy_growth' is not available on this engine.")
  # A single value: element 1 only.
  m <- cfg
  m$parameters$index[m$parameters$parameter == "toy_rate"] <- 99L
  expect_match(small_text(opal_setup(m), "setup_parameter_value"),
               "'toy_rate' (version 'base', element 99) is outside 1-1", fixed = TRUE)
  m <- cfg
  m$parameters <- m$parameters[m$parameters$parameter != "toy_rate", ]
  expect_identical(
    small_text(opal_setup(m), "setup_parameter_value"),
    "Parameter 'toy_rate' (version 'base') has no rows; growth form \"toy_growth\" needs it (biology() and form() write it).")
  m <- cfg
  m$parameters$init[m$parameters$parameter == "growth_ref_age_2"] <- 1
  expect_true(any(grepl("same reference age twice",
                        small_text(opal_setup(m), "setup_parameter_value"))))
  back <- small_quiet(form(cfg, "growth", form = "von_bertalanffy"))
  expect_false("toy_rate" %in% back$parameters$parameter)
  expect_identical(small_rows(back, "base", "growth")$parameter,
                   c("growth_L1", "growth_L2", "growth_k", "growth_ref_age_1",
                     "growth_ref_age_2"))
})

test_that("a second form of a vector quantity: its vectors are still checked", {
  skip_on_cran()
  local_form("maturity", "toy_vector", .opal_form_entry(parameters = "maturity"))
  cfg <- small_config()
  got <- small_quiet(form(cfg, "maturity", form = "toy_vector"))
  v <- got$versions
  expect_identical(v$form[v$quantity == "maturity"], "toy_vector")
  expect_equal(small_rows(got, "base", "maturity")$init, small_rows(cfg, "base", "maturity")$init)
  # The "vector" form keeps its length check and its basis.
  short <- cfg
  short$parameters <- short$parameters[-small_which(short, "maturity", "base")[2], ]
  expect_match(small_text(opal_setup(short), "setup_parameter_value"), "element 2 is missing",
               fixed = TRUE)
  basis <- cfg$versions$basis[cfg$versions$quantity == "maturity"]
  other <- setdiff(c("age", "length"), basis)
  got <- small_quiet(form(cfg, "maturity", form = "vector", basis = other))
  expect_identical(got$versions$basis[got$versions$quantity == "maturity"], other)
})

# K multipliers and new forms' edge cases -------------------------------------------------

# small_config() with K multipliers at ages 3 and 6.
multiplier_config <- function() {
  cfg <- small_config()
  row <- cfg$parameters[rep(which(cfg$parameters$parameter == "growth_k"), 2L), ]
  row$parameter <- "growth_k_multiplier"
  row$index <- c(3L, 6L)
  row$init <- c(0.8, 1.2)
  row$lower <- 0
  row$upper <- Inf
  row$prior <- "none"
  row$prior_par1 <- row$prior_par2 <- NA_real_
  row$estimate <- FALSE
  cfg$parameters <- rbind(cfg$parameters, row)
  cfg
}

test_that("K multipliers belong to von Bertalanffy growth", {
  skip_on_cran()
  cfg <- multiplier_config()
  expect_no_error(small_quiet(opal_setup(cfg)))
  multipliers <- function(cfg) cfg$parameters$init[cfg$parameters$parameter == "growth_k_multiplier"]
  # Setting the form it has keeps them, as every row without a default.
  expect_no_message(same <- form(cfg, "growth", form = "von_bertalanffy"))
  expect_identical(multipliers(same), c(0.8, 1.2))
  for (f in c("richards", "cessation")) {
    got <- small_text(form(cfg, "growth", form = f), "verb_form_reset")
    expect_identical(got, sprintf(paste0(
      "form(): growth version 'base' now has form \"%s\", which does not use ",
      "'growth_k_multiplier'; its rows are removed."), f))
    new <- small_quiet(form(cfg, "growth", form = f))
    expect_length(multipliers(new), 0L)
    expect_no_error(small_quiet(opal_obj(opal_setup(new))))
    # Rows written by hand.
    new$parameters <- rbind(
      new$parameters, cfg$parameters[cfg$parameters$parameter == "growth_k_multiplier", ])
    expect_identical(small_text(opal_setup(new), "setup_parameter_value"), sprintf(paste0(
      "Parameter 'growth_k_multiplier' (version 'base') is not used by growth form \"%s\"; ",
      "remove its rows, or set a form that uses it with form()."), f))
    # Setting the form it already has removes them too, and says so.
    expect_identical(small_text(form(new, "growth", form = f), "verb_form_reset")[1], got)
    expect_length(multipliers(small_quiet(form(new, "growth", form = f))), 0L)
  }
})

test_that("a growth_richards_b left over on von Bertalanffy growth is accepted", {
  skip_on_cran()
  # 0.2.0 parameter lists may hold it; the engine ignores it.
  src <- setup_legacy_sources()$opakapaka
  parameters <- c(src$parameters, list(richards_b = 1))
  map <- c(src$map, list(richards_b = factor(NA)))
  cfg <- small_quiet(opal_from_legacy(src$data, src$calendar, parameters, map))
  expect_true("growth_richards_b" %in% cfg$parameters$parameter)
  expect_no_error(small_quiet(opal_setup(cfg)))
})

test_that("a form with slots needs no location slot", {
  skip_on_cran()
  local_form("selectivity_length", "toy_decay", .opal_form_entry(
    "selectivity", engine = function(x, par) exp(-x / exp(par[1])),
    slots = .opal_form_slot_table(slot = "decay_width", kind = "width", estimate = TRUE),
    width_checks = c(decay_width = "flat")))
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_decay"))
  expect_reaches_adapter(cfg, "toy_decay")
  cfg$parameters$init[small_which(cfg, "selectivity")] <- 500
  expect_match(small_text(opal_setup(cfg), "setup_selectivity_implausible_width"),
               "decay_width of 'll' is 500 cm", fixed = TRUE)
})

test_that("option rows are fixed inputs with elements 1, 2, ...", {
  skip_on_cran()
  entry <- toy_knots()
  entry$options$toy_gradient <- 0
  local_form("selectivity_length", "toy_knots", entry)
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_knots"))
  expect_reaches_adapter(cfg, "toy_knots")
  for (p in c("toy_knot", "toy_gradient")) for (column in c("estimate", "random")) {
    m <- cfg
    m$parameters[[column]][small_which(m, p)[1]] <- TRUE
    expect_identical(small_text(opal_setup(m), "setup_parameter_value"), sprintf(paste0(
      "Parameter '%s' (version 'll') is a fixed input of form \"toy_knots\" and cannot be ",
      "estimated; set estimate = FALSE and random = FALSE."), p), info = paste(p, column))
  }
  for (index in c(99L, -5L)) {
    m <- cfg
    m$parameters$index[small_which(m, "toy_gradient")] <- index
    expect_match(small_text(opal_setup(m), "setup_parameter_value"),
                 sprintf("'toy_gradient' (version 'll', element %d) is outside 1-1", index),
                 fixed = TRUE)
  }
  # Rows of another group are not knots of the version.
  m <- cfg
  female <- m$parameters[small_which(m, "toy_knot"), ]
  female$group <- "female"
  m$parameters <- rbind(m$parameters, female)
  expect_identical(.opal_form_count(m, "selectivity_length", "ll"), 3L)
})

test_that("a parameter shared by a later and a current form is the current one's", {
  skip_on_cran()
  local_form("selectivity_length", "toy_linear", .opal_form_entry(
    "selectivity_spline_value", count = "selectivity_spline_knot",
    options = list(selectivity_spline_knot = c(30, 60, 90)),
    estimate = "selectivity_spline_value"))
  expect_false(.opal_form_parameter("selectivity_spline_knot")$reserved)
  expect_true(.opal_form_parameter("selectivity_spline_gradient_low")$reserved)
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_linear"))
  expect_reaches_adapter(cfg, "toy_linear")
})

test_that("starts from the data stay inside the bounds of the slots", {
  skip_on_cran()
  toy <- function(lower, upper) .opal_form_entry(
    "selectivity", start = function(g) c(-9, 9),
    slots = .opal_form_slot_table(slot = c("mid", "spread"), kind = c("loc", "width"),
                                  estimate = TRUE, lower = lower, upper = upper))
  start <- function(lower, upper) {
    local_form("selectivity_length", "toy_bounds", toy(lower, upper))
    cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_bounds"))
    expect_reaches_adapter(cfg, "toy_bounds")
    small_rows(cfg)$init
  }
  expect_equal(start(c(-2, -0.5), c(2, 0.5)), small_natural(c(-1.9, 0.45), c("loc", "width")))
  expect_equal(start(c(-12, -12), c(12, 12)), small_natural(c(-9, 9), c("loc", "width")))
  expect_equal(start(c(-7, -7), c(7, 7)), small_natural(c(-6.9, 6.9), c("loc", "width")))
  # A fixed slot keeps its start.
  local_form("selectivity_length", "toy_fixed", .opal_form_entry(
    "selectivity", start = function(g) c(0, 6.95),
    slots = .opal_form_slot_table(slot = c("mid", "spread"), kind = c("loc", "width"),
                                  estimate = c(TRUE, FALSE))))
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_fixed"))
  expect_equal(small_rows(cfg)$init, small_natural(c(0, 6.95), c("loc", "width")))
})

test_that("an optional parameter of a form with option rows may be left out", {
  skip_on_cran()
  local_form("selectivity_length", "toy_optional", .opal_form_entry(
    c("toy_value", "toy_weight"), optional = "toy_weight", count = "toy_knot",
    options = list(toy_knot = c(30, 60, 90)), estimate = "toy_value"))
  cfg <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_optional"))
  m <- cfg
  m$parameters <- m$parameters[-small_which(m, "toy_weight"), ]
  expect_reaches_adapter(m, "toy_optional")
  # Rows that are given are counted.
  m <- cfg
  m$parameters <- m$parameters[-small_which(m, "toy_weight")[2], ]
  expect_match(small_text(opal_setup(m), "setup_parameter_value"),
               "'toy_weight' (version 'll') has 2 rows", fixed = TRUE)
})

test_that("the 0.2.0 codes are read from the registry when they are used", {
  local_form("selectivity_length", "toy_two_slot", toy_two_slot(code = 4L))
  expect_identical(.opal_option_names(4L, "sel_type_f", "f", warn = FALSE), "toy_two_slot")
  # No file of the package reads the registry while it loads.
  root <- spec338_root()
  skip_if(is.null(root), "no source tree")
  env <- new.env(parent = baseenv())
  expect_no_error(sys.source(file.path(root, "R", "opal-legacy.R"), envir = env))
})

test_that("a catchability form without a 0.2.0 counterpart stops in the adapter", {
  skip_on_cran()
  local_form("catchability", "toy_q", .opal_form_entry("catchability", count = 1L, init = 1))
  cfg <- small_config()
  cfg$versions$form[cfg$versions$quantity == "catchability"] <- "toy_q"
  expect_reaches_adapter(
    cfg, message = "Catchability form 'toy_q' of 'cpue' is not available on this engine.")
})

test_that("defaults are written for versions with named slots only", {
  skip_on_cran()
  local_form("selectivity_length", "toy_knots", toy_knots())
  cfg <- small_config()
  cfg$parameters <- cfg$parameters[cfg$parameters$parameter != "selectivity", ]
  for (f in c("toy_knots", "fixed")) {
    cfg$versions$form[cfg$versions$quantity == "selectivity_length" &
                        cfg$versions$version == "ll"] <- f
    got <- small_quiet(.opal_config_selectivity(cfg))$cfg
    expect_identical(nrow(small_rows(got)), 0L)
    expect_identical(nrow(small_rows(got, "ps")), 6L)
  }
})

test_that("a reset keeps option rows that have no default, with one message", {
  skip_on_cran()
  resets <- function(cfg) {
    said <- small_capture(form(cfg, "selectivity_length", "ll", "toy_knots"))$conditions
    vapply(said, function(m) sub("\n$", "", conditionMessage(m)), character(1))
  }
  local_form("selectivity_length", "toy_knots", toy_knots())
  filled <- small_quiet(form(small_config(), "selectivity_length", "ll", "toy_knots"))
  rows <- small_rows(filled)
  # The knots have no default: nothing to reset to.
  local_form("selectivity_length", "toy_knots", toy_knots(knots = numeric()))
  expect_identical(resets(filled), paste0(
    "form(): selectivity_length version 'll' already has form \"toy_knots\"; its rows are kept, ",
    "because 'toy_knot' has no default."))
  expect_identical(small_rows(small_quiet(form(filled, "selectivity_length", "ll", "toy_knots"))),
                   rows)
  # Without knots, form() asks for them.
  empty <- filled
  empty$parameters <- empty$parameters[-small_which(empty, "toy_knot"), ]
  expect_match(small_text(form(empty, "selectivity_length", "ll", "toy_knots"),
                          "verb_form_values"), "needs 'toy_knot'", fixed = TRUE)
  # Another option has none: only its rows are kept.
  entry <- toy_knots()
  entry$options$toy_gradient <- numeric()
  local_form("selectivity_length", "toy_knots", entry)
  more <- filled
  row <- more$parameters[small_which(more, "toy_knot")[1], ]
  row$parameter <- "toy_gradient"
  row$init <- 0.3
  more$parameters <- rbind(more$parameters, row)
  more$parameters$init[small_which(more, "toy_value")] <- 2
  expect_identical(resets(more), paste0(
    "form(): selectivity_length version 'll' already has form \"toy_knots\"; its rows of ",
    "'toy_knot' and 'toy_value' are reset to their defaults; 'toy_gradient', without a default, ",
    "is kept."))
  got <- small_rows(small_quiet(form(more, "selectivity_length", "ll", "toy_knots")))
  expect_equal(got$init, c(rows$init, 0.3))
})
