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

toy_knots <- function() .opal_form_entry(
  "toy_value", count = "toy_knot", options = list(toy_knot = c(30, 60, 90)),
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
    expect_false(anyNA(slots), info = info)
    expect_true(all(slots$kind %in% names(.opal_sel_kinds)), info = info)
    expect_true(all(slots$init >= slots$lower & slots$init <= slots$upper), info = info)
    expect_true(all(names(entry$width_checks) %in% slots$slot), info = info)
  }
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
  entry <- toy_knots()
  entry$options <- list(toy_knot = numeric())
  local_form("selectivity_length", "toy_knots", entry)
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
  # The registry, the 0.2.0 names built from it, the 0.2.0 engine's own
  # functions, and .opal_growth_curve(), which calls get_growth() (until #299).
  allowed <- c(".opal_forms", ".opal_option_codes", ".opal_legacy_sel_forms",
               ".opal_legacy_growth_codes", "sel_length", "get_growth", ".is_growth_model",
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
