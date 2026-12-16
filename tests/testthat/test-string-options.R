# String option names (#245): exported functions accept names; the integer
# codes of 0.2.0 still work for one release and warn
# (`opal_fn_integer_code_deprecated`, CONFIG-SPEC section 7.1).

expect_code_deprecated <- function(expr, regexp) {
  w <- NULL
  withCallingHandlers(force(expr), warning = function(cnd) {
    w <<- cnd
    invokeRestart("muffleWarning")
  })
  expect_s3_class(w, "opal_fn_integer_code_deprecated")
  expect_match(conditionMessage(w), regexp, fixed = TRUE)
}

test_that("the code lookup holds the names the adapter uses", {
  expect_identical(.opal_option_codes$sel_type_f, .opal_legacy_sel_forms)
  expect_identical(.opal_option_codes$distribution, .opal_legacy_distributions)
  expect_identical(.opal_option_codes$sel_type_f, setdiff(names(.opal_forms$selectivity_length),
                                                          c("fixed", "cubic_spline",
                                                            "cubic_spline_monotone", "none")))
})

test_that("sel_length() takes names; integer codes warn", {
  len <- seq(20, 180, by = 4)
  par <- c(0.1, 0.2, 0, 0, 0, 0)
  expect_warning(by_name <- sel_length(len, par, "logistic"), NA)
  expect_identical(by_name, sel_logistic(len, par))
  expect_identical(sel_length(len, par, "double_normal"), sel_double_normal(len, par))
  expect_identical(sel_length(len, par, "double_richards"), sel_double_richards(len, par))
  expect_code_deprecated(sel_length(len, par, 1L), "sel_length(): integer sel_type codes are deprecated; use \"logistic\".")
  expect_identical(suppressWarnings(sel_length(len, par, 2L)), sel_double_normal(len, par))
  expect_error(sel_length(len, par, "spline"), "Unknown sel_type")
  expect_error(sel_length(len, par, 7L), "Unknown sel_type")
})

test_that("convert_*_selex take names; integer codes warn once per call", {
  len <- seq(20, 180, by = 2)
  ss3 <- rbind(c(100, 10, NA, NA, NA, NA), c(100, -5, 3, 4, -9, 9))
  forms <- c("logistic", "double_normal")
  by_name <- expect_warning(convert_ss3_selex_to_rtmb(ss3, forms, len), NA)
  expect_code_deprecated(convert_ss3_selex_to_rtmb(ss3, 1:2, len),
                         "use c(\"logistic\", \"double_normal\")")
  expect_identical(suppressWarnings(convert_ss3_selex_to_rtmb(ss3, 1:2, len)), by_name)
  back <- expect_warning(convert_rtmb_selex_to_ss3(by_name, forms, len), NA)
  expect_identical(back$type, forms)
  expect_code_deprecated(convert_rtmb_selex_to_ss3(by_name, 1:2, len), "convert_rtmb_selex_to_ss3()")
  expect_identical(suppressWarnings(convert_rtmb_selex_to_ss3(by_name, 1:2, len)), back)
  expect_error(convert_ss3_selex_to_rtmb(ss3, c("logistic", "spline"), len), "must be")
  expect_error(convert_ss3_selex_to_rtmb(ss3[2, , drop = FALSE], "double_richards", len), "no SS3 equivalent")
})

test_that("get_bias_adj_vector() takes a logical; 0 and 1 warn", {
  years <- 1:6
  args <- list(years = years, bias_years = c(1, 2, 3, 4), max_bias_adj = 0.8)
  on <- expect_warning(do.call(get_bias_adj_vector, c(args, list(do_rec_bias_ramp = TRUE))), NA)
  off <- expect_warning(do.call(get_bias_adj_vector, c(args, list(do_rec_bias_ramp = FALSE))), NA)
  expect_identical(off, rep(1, 6))
  expect_true(any(on < 1))
  expect_code_deprecated(do.call(get_bias_adj_vector, c(args, list(do_rec_bias_ramp = 1))),
                         "use TRUE")
  expect_code_deprecated(do.call(get_bias_adj_vector, c(args, list(do_rec_bias_ramp = 0))),
                         "use FALSE")
  expect_identical(suppressWarnings(do.call(get_bias_adj_vector, c(args, list(do_rec_bias_ramp = 1)))), on)
  expect_error(do.call(get_bias_adj_vector, c(args, list(do_rec_bias_ramp = "yes"))),
               "TRUE or FALSE")
  for (bad in list(2, NA, "1", c(TRUE, TRUE), logical(0))) {
    expect_error(do.call(get_bias_adj_vector, c(args, list(do_rec_bias_ramp = bad))),
                 class = "opal_fn_option", info = deparse(bad))
  }
})

# The synthetic weight data has bins narrower than the source bins, which
# prep_wf_data() reports; that warning is not what is tested here.
quiet_narrower <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("narrower", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  })
}

make_wide <- function(lower) {
  x <- data.frame(fishery = c(2L, 1L, 2L), year = c(1L, 1L, 2L),
                  month = 1L, ts = c(1L, 1L, 2L))
  for (i in seq_along(lower)) x[[as.character(lower[i])]] <- c(i, 16L - i, i + 2L)
  x
}

test_that("prep_lf_data() and prep_wf_data() take distribution names", {
  d <- synth_data()
  d$wt_bin_start <- 0
  d$wt_bin_width <- 0.1
  d$n_wt <- 15L
  lf <- make_wide(d$len_lower)
  wf <- make_wide(seq(0, by = 0.1, length.out = d$n_wt))
  dists <- c("multinomial", "dirichlet", "dirichlet_multinomial")
  for (i in 1:3) {
    expect_no_warning(by_name <- prep_lf_data(d, lf, lf_switch = dists[i]))
    expect_identical(by_name$lf_switch, i)
    expect_warning(prep_lf_data(d, lf, lf_switch = i), class = "opal_fn_integer_code_deprecated")
    expect_identical(suppressWarnings(prep_lf_data(d, lf, lf_switch = i)), by_name)
    wf_name <- quiet_narrower(prep_wf_data(d, wf, wf_switch = dists[i]))
    expect_identical(wf_name$wf_switch, i)
    expect_warning(quiet_narrower(prep_wf_data(d, wf, wf_switch = i)),
                   class = "opal_fn_integer_code_deprecated")
    expect_identical(suppressWarnings(prep_wf_data(d, wf, wf_switch = i)), wf_name)
  }
  expect_code_deprecated(prep_lf_data(d, lf, lf_switch = 2L), "prep_lf_data(): integer lf_switch codes are deprecated; use \"dirichlet\".")
  expect_code_deprecated(quiet_narrower(prep_wf_data(d, wf, wf_switch = 3L)), "use \"dirichlet_multinomial\"")
  expect_identical(expect_warning(prep_lf_data(d, lf), NA)$lf_switch, 1L)
  expect_error(prep_lf_data(d, lf, lf_switch = "poisson"), "must be")
  expect_error(quiet_narrower(prep_wf_data(d, wf, wf_switch = c("multinomial", "dirichlet"))), "single")
})

test_that("the engine never reaches the deprecation path", {
  skip_on_cran()
  # The data list keeps integer codes (engine contract); get_selectivity()
  # resolves them silently, once, outside the objective.
  d <- synth_full_data()
  expect_true(is.numeric(d$sel_type_f))
  expect_warning(obj <- synth_obj(d), NA)
  expect_warning(for (i in 1:3) obj$fn(obj$par), NA)
  expect_warning(obj$gr(obj$par), NA)
  # A bundled model, through the adapter and a fit's objective.
  cfg <- setup_legacy_config("opakapaka")
  expect_warning(setup <- suppressMessages(opal_setup(cfg)), NA)
  expect_warning(obj <- opal_rtmb(opal_obj(setup)), NA)
  expect_warning(obj$fn(obj$par), NA)
})

test_that("every reserved name in the form registry reaches its stage message", {
  cfg0 <- setup_legacy_config("opakapaka")
  fleet <- cfg0$data$fleets$fleet[1]
  add_version <- function(cfg, quantity, form, target) {
    cfg$versions <- rbind(cfg$versions, data.frame(
      quantity = quantity, version = "extra", form = form, basis = NA_character_,
      deviation = "none", effect = "fixed", origin = "user"))
    row <- cfg$version_map[1, ]
    row$quantity <- quantity
    row$target <- target
    row$step <- NA_integer_
    row$version <- "extra"
    cfg$version_map <- rbind(cfg$version_map, row)
    cfg
  }
  targets <- c(fleet = fleet, pool = "stock")
  checked <- 0L
  for (quantity in names(.opal_forms)) {
    for (form in names(.opal_forms[[quantity]])) {
      entry <- .opal_forms[[quantity]][[form]]
      if (identical(entry$stage, "1a")) next
      target <- .opal_form_targets[[quantity]]
      cfg <- cfg0
      if (quantity %in% cfg$versions$quantity) {
        cfg$versions$form[which(cfg$versions$quantity == quantity)[1]] <- form
      } else {
        cfg <- add_version(cfg, quantity, form,
                           if (is.na(target)) NA_character_ else targets[[target]])
      }
      e <- setup_error(cfg)
      expect_s3_class(e, paste0("opal_", entry$id))
      expect_match(conditionMessage(e), form, fixed = TRUE)
      checked <- checked + 1L
    }
  }
  expect_gt(checked, 8L)
  # Reserved parameters and components point at ids the specification lists.
  ids <- c(vapply(.opal_reserved_parameters, `[[`, "", "id"),
           vapply(.opal_reserved_components, `[[`, "", "id"),
           vapply(.opal_reserved_distributions, `[[`, "", "id"))
  expect_true(all(startsWith(ids, "stage_")))
  for (component in names(.opal_reserved_components)) {
    cfg <- cfg0
    extra <- cfg$likelihood[cfg$likelihood$component == "length_composition", ][1, ]
    extra$component <- component
    cfg$likelihood <- rbind(cfg$likelihood, extra)
    expect_s3_class(setup_error(cfg), paste0("opal_", .opal_reserved_components[[component]]$id))
  }
})

test_that("opal_setup() prepares compositions without a deprecation warning (review B1)", {
  skip_on_cran()
  for (model in c("opakapaka", "io_yft")) {
    cfg <- setup_legacy_config(model)
    cfg$legacy <- NULL  # no record: the adapter prepares the compositions again
    warned <- character()
    setup <- withCallingHandlers(
      suppressMessages(opal_setup(cfg)),
      warning = function(w) {
        warned <<- c(warned, class(w)[1])
        invokeRestart("muffleWarning")
      })
    expect_false("opal_fn_integer_code_deprecated" %in% warned, info = model)
    expect_false("fn_integer_code_deprecated" %in% setup$messages$id, info = model)
    expect_gt(setup$inputs$data$lf_switch, 0L)
    obj <- suppressWarnings(opal_rtmb(opal_obj(setup)))
    expect_warning(obj$fn(obj$par), NA)
  }
})

test_that("the prep functions accept only valid codes and one value (review S1)", {
  d <- synth_data()
  lf <- make_wide(d$len_lower)
  for (bad in list(4L, -1L, 99, c(1L, 1L), c(1L, 0L), c(0L, 0L), NA, 1.5, TRUE, NULL, "",
                   "Multinomial", character(0), c("multinomial", "dirichlet"))) {
    expect_error(prep_lf_data(d, lf, lf_switch = bad), class = "opal_fn_option",
                 info = deparse(bad))
  }
  expect_error(prep_lf_data(d, lf, lf_switch = 4L), "must be")
  # 0 is "off", with no warning; a factor is read as its label.
  expect_no_warning(off <- prep_lf_data(d, lf, lf_switch = 0L))
  expect_identical(off$lf_switch, 0L)
  expect_identical(prep_lf_data(d, lf, lf_switch = factor("dirichlet"))$lf_switch, 2L)
})

test_that("the converters check one form per row (review S3)", {
  len <- seq(20, 180, by = 2)
  ss3 <- rbind(c(100, 10, NA, NA, NA, NA), c(100, -5, 3, 4, -9, 9))
  expect_error(convert_ss3_selex_to_rtmb(ss3, c("logistic", "double_normal", "logistic"), len),
               class = "opal_fn_option_length")
  expect_error(convert_ss3_selex_to_rtmb(ss3, "logistic", len), "one form per row")
  par_sel <- rbind(c(0, 0, 0, 0, 0, 0), c(0, -5, 3, 4, -9, 9))
  expect_error(convert_rtmb_selex_to_ss3(par_sel, "double_normal", len),
               class = "opal_fn_option_length")
  expect_error(convert_rtmb_selex_to_ss3(par_sel, c("logistic", "logistic", "logistic"), len),
               "one form per row")
})

test_that("unknown option names are a classed error", {
  len <- seq(20, 180, by = 4)
  expect_error(sel_length(len, rep(0, 6), "spline"), class = "opal_fn_option")
  expect_error(sel_length(len, rep(0, 6), c("logistic", "logistic")), class = "opal_fn_option")
  expect_error(convert_ss3_selex_to_rtmb(matrix(0, 1, 6), "spline", len), class = "opal_fn_option")
  expect_identical(sel_length(len, rep(0, 6), factor("logistic")), sel_logistic(len, rep(0, 6)))
})

test_that("get_selectivity() checks one form per fishery (review F4)", {
  len <- seq(20, 180, by = 4)
  data <- list(n_fishery = 2L, n_year = 1L, n_age = length(len), sel_type_f = c(1L, 2L, 1L))
  expect_error(get_selectivity(data, matrix(0, 2, 6), diag(length(len)), len),
               class = "opal_fn_option_length")
})
