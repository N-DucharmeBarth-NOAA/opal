# Biological inputs and data-driven defaults (#246) ----------------------------------
#
# dev/CONFIG-SPEC.md sections 5.2 (n_age, the grid from growth), 5.5, 5.9
# (default rows and priors), 5.12 and 9.2. biology() validates the
# biological inputs a new stock supplies and returns them; opal_config()
# writes their rows (it knows dt, the length grid and n_age) and then the
# values derived from the data:
#
# * biology: versions "base" of growth, growth variability, the biology
#   vectors and length-weight, their version_map rows (target NA) and their
#   parameters rows (origin "user"; rules that fill an input not given,
#   "default"); the settings n_age and, without length compositions, the
#   length grid from growth;
# * stock-recruit rows per pool: B0 from the catch (origin "data"),
#   steepness and sigma_r from biology();
# * selectivity rows per fleet version: the form's slots, started from the
#   fleet's compositions (origin "data") through .opal_form_defaults(), the
#   same function form() uses, so per-form defaults live in one place;
# * under the default preset, 0.2.0's prior types and SDs (get_priors()) centred on the
#   starting values (.opal_default_priors()).
#
# Every rule is plain R before taping (DESIGN.md principle 2), per version
# and per pool, so partitions with their own versions (stage 11) get the
# same rules per version.

# Biological quantities that biology() writes as vectors (form "vector"),
# their biology() argument and parameter name.
.opal_biology_vectors <- c(
  natural_mortality = "natural_mortality", maturity = "maturity", fecundity = "fecundity",
  weight = "weight", spawning_potential = "spawning_potential", sex_ratio = "sex_ratio")

# The growth inputs biology() accepts, by form of the input.
.opal_growth_inputs <- list(reference = c("L1", "L2", "k", "A1", "A2"),
                            asymptotic = c("Linf", "k", "t0"))

#' Biological inputs of a new stock
#'
#' `biology()` collects the biological inputs that cannot be estimated
#' reliably from fishery data: growth and its variability, natural
#' mortality, maturity, the length-weight relationship and the
#' stock-recruitment steepness, in fishery terms. Give the result to
#' [opal_config()] (`opal_config(data, biology = biology(...))`), which
#' writes them as rows of the configuration tables, together with starting
#' values derived from the data.
#'
#' **Units.** Lengths are in the model's length units (`"cm"` by default),
#' weights in its mass units (`"kg"`), ages in years and rates per year
#' (CONFIG-SPEC section 5.12). Age class `k` is the age `min_age + (k - 1) *
#' dt` years, with `min_age = dt` (one step) by default; `opal_config(min_age =
#' 0)` makes the first class age 0.
#'
#' **Growth.** `growth` is either the reference lengths at reference ages,
#' `c(L1 = , L2 = , k = , A1 = , A2 = )` (the Schnute form opal uses: mean
#' lengths `L1` and `L2` at ages `A1` and `A2`, and the growth rate `k` per
#' year), or `c(Linf = , k = , t0 = )`, converted to `L1` and `L2` at the
#' first and last age classes. `growth_form` chooses the curve: von
#' Bertalanffy, Richards (`growth` also takes `b`, the shape; default 1, the
#' von Bertalanffy curve) or growth cessation (Maunder et al. 2018), whose
#' parameters start at the cessation curve closest to the von Bertalanffy
#' curve of `growth` (least squares at the age classes).
#'
#' **Variability.** `growth_cv` is the CV of length at the first and
#' second reference ages (one value for both). Between these ages it is linear in
#' mean length; at younger and older ages it is that of the nearest reference
#' age, as in Stock Synthesis. Under the legacy preset the straight line goes on
#' outside them, as in opal 0.2.0. With `growth_variability =
#' "sd"`, the SDs of length at the reference ages are written as well, at
#' the CV times the curve's length at `A1` and `A2` (SS3's
#' `CV_Growth_Pattern = 2`).
#'
#' **Vectors.** `natural_mortality`, `maturity`, `fecundity`, `weight`,
#' `spawning_potential` and `sex_ratio` each take
#' * one number: the same value at every age;
#' * a vector: one value per age class (its length sets `n_age` when
#'   `n_age` is not given);
#' * a data frame with columns `age` (years) or `length` (model length
#'   units) and `value`: values at those ages or lengths, interpolated
#'   linearly to the age classes or to the midpoints of the model length
#'   bins (constant beyond the first and last points);
#' * for `maturity` also a logistic curve, `c(length_50 = , length_95 = )`
#'   or `c(age_50 = , age_95 = )`: the lengths (ages) at 50% and 95%
#'   maturity.
#'
#' Natural mortality is annual. Without `fecundity` and
#' `spawning_potential`, fecundity is the weight (from `weight`, else from
#' `length_weight`), so spawning output is mature biomass and `B0` is in
#' tonnes under the default units. Its rows in `cfg$parameters` have no value
#' (`init` is `NA`): [opal_setup()] calculates the weight of the
#' configuration as it then is, so that it follows a change of growth, the
#' length-weight relationship or a setting. With as many length bins as age
#' classes it is the weight at age of the starting growth, also when growth is
#' estimated. `opal_setup(cfg)$inputs$data$fecundity` shows the values (with
#' `engine = "event_walk"`, `$engine_inputs$constants$fecundity`). A value
#' written in a row, with [parameter_values()] or in the table, is used as it is;
#' `parameter_values(cfg, "fecundity", init = NA)` restores the default. `sex_ratio` (the fraction of spawning
#' output counted, e.g. 0.5 for females only) is 1 by default.
#'
#' **Ages.** `n_age` is the number of age classes; the last is a plus
#' group. Without `n_age` and without a vector at age, it covers the ages
#' at which 1% of an unfished cohort survives natural mortality
#' (`log(100) / M` years, with `M` the mean of `natural_mortality`).
#'
#' @param natural_mortality Natural mortality per year (see Vectors).
#' @param growth Mean length at age: `c(L1 = , L2 = , k = , A1 = , A2 = )`
#'   or `c(Linf = , k = , t0 = )`, plus `b` for Richards growth.
#' @param growth_cv CV of length at the reference ages: one value, or two
#'   (at `A1` and at `A2`).
#' @param maturity Proportion mature (see Vectors).
#' @param length_weight `c(a = , b = )`: weight `a * length^b`, length in
#'   the model's length units and weight in its mass units.
#' @param steepness Beverton-Holt steepness (0.2-1).
#' @param sigma_r Standard deviation of log recruitment.
#' @param fecundity,weight,spawning_potential,sex_ratio Optional vectors
#'   (see Vectors). `weight` replaces the weight at age from
#'   `length_weight`; `spawning_potential` replaces sex ratio x maturity x
#'   fecundity.
#' @param n_age Number of age classes; `NULL` for the default (see Ages).
#' @param growth_form `"von_bertalanffy"`, `"richards"` or `"cessation"`.
#' @param growth_variability `"cv"` (CV linear in mean length) or `"sd"`
#'   (SD linear in mean length, constant below `A1` and above `A2`).
#' @return An `opal_biology` object: the validated inputs, for
#'   [opal_config()].
#' @seealso [opal_config()], [opal_config_parameters]
#' @examples
#' bio <- biology(natural_mortality = 0.4,
#'                growth = c(L1 = 30, L2 = 150, k = 0.3, A1 = 1, A2 = 10),
#'                growth_cv = 0.1,
#'                maturity = c(length_50 = 100, length_95 = 120),
#'                length_weight = c(a = 2e-5, b = 3),
#'                steepness = 0.8, n_age = 12)
#' bio
#' dat <- opal_data(
#'   catch = data.frame(fleet = "longline", year = 2001:2010,
#'                      value = seq(100, 300, length.out = 10), units = "t"),
#'   indices = data.frame(index = "longline_cpue", fleet = "longline",
#'                        year = 2001:2010, value = seq(1.5, 0.8, length.out = 10),
#'                        sd_log = 0.2))
#' cfg <- opal_config(dat, dt = 1, catch_method = "harvest_rate", biology = bio)
#' cfg$parameters[cfg$parameters$quantity %in% c("growth", "stock_recruit"),
#'                c("quantity", "parameter", "init", "estimate", "prior", "origin")]
#' @export
biology <- function(natural_mortality, growth, growth_cv, maturity, length_weight,
                    steepness, sigma_r = 0.6, fecundity = NULL, weight = NULL,
                    spawning_potential = NULL, sex_ratio = NULL, n_age = NULL,
                    growth_form = "von_bertalanffy", growth_variability = "cv") {
  missing_inputs <- c(
    natural_mortality = missing(natural_mortality), growth = missing(growth),
    growth_cv = missing(growth_cv), maturity = missing(maturity) && is.null(spawning_potential),
    length_weight = missing(length_weight), steepness = missing(steepness))
  if (any(missing_inputs)) {
    .opal_abort("config_biology_missing", sprintf(
      "biology(): a new stock needs %s; give %s.",
      .opal_enumerate(names(missing_inputs)[missing_inputs], max = 10L, quote = TRUE),
      if (sum(missing_inputs) == 1L) "it" else "them"))
  }
  problem <- function(argument, rule) {
    .opal_abort("config_biology", sprintf("biology(): `%s` must be %s.", argument, rule))
  }
  number <- function(x, argument, lower = -Inf, upper = Inf, rule) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < lower || x > upper) {
      problem(argument, rule)
    }
    as.numeric(x)
  }
  growth_form <- .opal_biology_option(growth_form, "growth_form",
                                      .opal_form_names("growth", reserved = FALSE))
  growth_variability <- .opal_biology_option(
    growth_variability, "growth_variability",
    .opal_form_names("growth_variability", reserved = FALSE))
  # `x` named otherwise than `known`, one set of names or a list of them, is told which name is wrong.
  other_names <- function(x, known) {
    wrong <- setdiff(names(unlist(x)), c(unlist(known), ""))
    if (!length(wrong)) return("")
    sprintf("; %s %s (upper and lower case count)", .opal_enumerate(sprintf("`%s`", wrong)),
            if (length(wrong) == 1L) "is not one of these names" else "are not among these names")
  }
  growth <- .opal_biology_growth(growth, growth_form, function(argument, rule) {
    problem(argument, paste0(rule, other_names(growth, list(.opal_growth_inputs, "b"))))
  })
  if (!is.numeric(growth_cv) || !length(growth_cv) %in% 1:2 || any(!is.finite(growth_cv)) ||
      any(growth_cv <= 0)) {
    problem("growth_cv", "one or two CVs > 0")
  }
  growth_cv <- rep_len(as.numeric(growth_cv), 2L)
  length_weight <- if (is.null(length_weight)) NULL else unlist(length_weight)
  if (is.null(length_weight) && is.null(weight)) {
    problem("length_weight", "c(a = , b = ), the weight-length relationship")
  }
  if (!is.null(length_weight) &&
      (!is.numeric(length_weight) || length(length_weight) != 2L ||
       !setequal(names(length_weight), c("a", "b")) || any(!is.finite(length_weight)) ||
       any(length_weight <= 0))) {
    problem("length_weight", paste0("c(a = , b = ) with a > 0 and b > 0",
                                    other_names(length_weight, c("a", "b"))))
  }
  if (!is.null(length_weight)) length_weight <- length_weight[c("a", "b")]
  steepness <- number(steepness, "steepness", 0.2, 1, "one number in 0.2-1")
  if (steepness <= 0.2) problem("steepness", "one number in 0.2-1 (above 0.2)")
  sigma_r <- number(sigma_r, "sigma_r", 0, Inf, "one number > 0")
  if (sigma_r <= 0) problem("sigma_r", "one number > 0")
  vectors <- list(
    natural_mortality = .opal_biology_vector(natural_mortality, "natural_mortality",
                                             lower = 0, problem = problem),
    maturity = if (!missing(maturity) && !is.null(maturity))
      .opal_biology_vector(maturity, "maturity", 0, 1, logistic = TRUE, function(argument, rule) {
        points <- c("length_50", "length_95", "age_50", "age_95")
        problem(argument, paste0(rule, if (!is.list(maturity) && length(maturity) == 2L) {
          other_names(maturity, points)
        }))
      }),
    fecundity = .opal_biology_vector(fecundity, "fecundity", lower = 0, problem = problem),
    weight = .opal_biology_vector(weight, "weight", lower = 0, problem = problem),
    spawning_potential = .opal_biology_vector(spawning_potential, "spawning_potential",
                                              lower = 0, problem = problem),
    sex_ratio = .opal_biology_vector(sex_ratio, "sex_ratio", 0, 1, problem = problem))
  if (all(vectors$natural_mortality$value == 0)) {
    problem("natural_mortality", "positive at some age")
  }
  if (!is.null(n_age)) {
    n_age <- number(n_age, "n_age", 2, Inf, "one whole number >= 2")
    if (n_age != round(n_age)) problem("n_age", "one whole number >= 2")
    n_age <- as.integer(n_age)
  }
  at_age <- vapply(vectors, function(v) !is.null(v) && v$kind == "age", logical(1))
  lengths <- unique(vapply(vectors[at_age], function(v) length(v$value), integer(1)))
  if (length(lengths) > 1L || (length(lengths) && !is.null(n_age) && lengths != n_age)) {
    problem(paste(names(vectors)[at_age], collapse = "`, `"), sprintf(
      "the same length as the age classes (%s)",
      if (is.null(n_age)) paste(lengths, collapse = " versus ") else
        sprintf("n_age = %d", n_age)))
  }
  structure(list(growth = growth, growth_form = growth_form, growth_cv = growth_cv,
                 growth_variability = growth_variability, length_weight = length_weight,
                 steepness = steepness, sigma_r = sigma_r, vectors = vectors, n_age = n_age),
            class = "opal_biology")
}

#' @export
print.opal_biology <- function(x, ...) {
  g <- x$growth
  cat("<opal_biology>\n")
  cat(sprintf("  growth: %s, %s\n", x$growth_form,
              paste(sprintf("%s = %s", names(g$input), format(g$input)), collapse = ", ")))
  cat(sprintf("  growth variability: %s, CV %s\n", x$growth_variability,
              paste(format(x$growth_cv), collapse = " and ")))
  for (name in names(x$vectors)) {
    v <- x$vectors[[name]]
    if (is.null(v)) next
    what <- switch(v$kind,
                   constant = format(v$value),
                   age = sprintf("%d values at age", length(v$value)),
                   table = sprintf("%d values at %s (interpolated)", length(v$value), v$basis),
                   logistic = sprintf("logistic in %s, 50%% at %s, 95%% at %s", v$basis,
                                      format(v$value[1]), format(v$value[2])))
    cat(sprintf("  %s: %s\n", name, what))
  }
  if (!is.null(x$length_weight)) {
    cat(sprintf("  length-weight: a = %s, b = %s\n", format(x$length_weight[["a"]]),
                format(x$length_weight[["b"]])))
  }
  cat(sprintf("  steepness %s, sigma_r %s, n_age %s\n", format(x$steepness),
              format(x$sigma_r), if (is.null(x$n_age)) "from M" else x$n_age))
  invisible(x)
}

.opal_biology_option <- function(x, argument, options) {
  if (!is.character(x) || length(x) != 1L || !(x %in% options)) {
    .opal_abort("config_biology", sprintf("biology(): `%s` must be %s.", argument,
                                          .opal_enumerate(options, quote = TRUE,
                                                          conjunction = "or")))
  }
  x
}

# The growth input, as list(kind, input, b): kind "reference" (L1, L2, k, A1,
# A2) or "asymptotic" (Linf, k, t0).
.opal_biology_growth <- function(growth, form, problem) {
  g <- unlist(growth)
  rule <- "c(L1 = , L2 = , k = , A1 = , A2 = ) or c(Linf = , k = , t0 = ), finite, with k > 0"
  if (!is.numeric(g) || is.null(names(g)) || any(!is.finite(g))) problem("growth", rule)
  b <- if ("b" %in% names(g)) g[["b"]] else 1
  if (!is.finite(b) || b == 0) problem("growth", paste(rule, "and b not 0"))
  if ("b" %in% names(g) && form != "richards") {
    problem("growth", "without `b` unless growth_form = \"richards\"")
  }
  g <- g[names(g) != "b"]
  kind <- NA_character_
  for (k in names(.opal_growth_inputs)) {
    if (setequal(names(g), .opal_growth_inputs[[k]])) kind <- k
  }
  if (is.na(kind) || g[["k"]] <= 0) problem("growth", rule)
  g <- g[.opal_growth_inputs[[kind]]]
  if (kind == "reference" &&
      !(g[["A2"]] > g[["A1"]] && g[["L2"]] > g[["L1"]] && g[["L1"]] > 0 && g[["A1"]] >= 0)) {
    problem("growth", "reference values with A2 > A1 >= 0 and L2 > L1 > 0")
  }
  if (kind == "asymptotic" && g[["Linf"]] <= 0) problem("growth", "with Linf > 0")
  list(kind = kind, input = g, b = b)
}

# A biology vector input as list(kind, basis, x, value): kind "constant"
# (one value at every age), "age" (one value per age class), "table"
# (values at ages or lengths, interpolated) or "logistic" (maturity: 50% and
# 95% points). NULL stays NULL.
.opal_biology_vector <- function(x, argument, lower = -Inf, upper = Inf, logistic = FALSE,
                                 problem) {
  if (is.null(x)) return(NULL)
  range_rule <- if (is.finite(upper)) sprintf("in %s-%s", lower, upper) else
    sprintf(">= %s", lower)
  rule <- sprintf(paste0(
    "one number, a vector at age, or a data frame with columns `age` or `length` and ",
    "`value`%s; values finite and %s"),
    if (logistic) ", or c(length_50 = , length_95 = ) or c(age_50 = , age_95 = )" else "",
    range_rule)
  check <- function(value) {
    if (!is.numeric(value) || !length(value) || any(!is.finite(value)) ||
        any(value < lower) || any(value > upper)) problem(argument, rule)
    as.numeric(value)
  }
  if (is.data.frame(x)) {
    basis <- intersect(c("age", "length"), names(x))
    if (length(basis) != 1L || !setequal(names(x), c(basis, "value")) || !nrow(x)) {
      problem(argument, rule)
    }
    at <- x[[basis]]
    if (!is.numeric(at) || any(!is.finite(at)) || any(at < 0) || anyDuplicated(at)) {
      problem(argument, paste0(rule, "; ages or lengths distinct, finite and >= 0"))
    }
    o <- order(at)
    return(list(kind = "table", basis = basis, x = as.numeric(at[o]),
                value = check(x$value[o])))
  }
  if (logistic && is.numeric(x) && !is.null(names(x)) && length(x) == 2L) {
    for (basis in c("length", "age")) {
      nm <- paste0(basis, c("_50", "_95"))
      if (setequal(names(x), nm)) {
        v <- as.numeric(x[nm])
        if (any(!is.finite(v)) || v[1] < 0 || v[2] == v[1]) {
          problem(argument, paste0(rule, "; the 50% and 95% points finite, >= 0 and distinct"))
        }
        return(list(kind = "logistic", basis = basis, x = NULL, value = v))
      }
    }
  }
  value <- check(x)
  if (length(value) == 1L) {
    return(list(kind = "constant", basis = "age", x = NULL, value = value))
  }
  list(kind = "age", basis = "age", x = NULL, value = value)
}

# Rows of the biology inputs (opal_config()) ----------------------------------------------

# The configuration with the rows of `bio` (an opal_biology) written:
# versions "base" and their version_map rows, the parameters rows, the
# settings n_age and (without a length grid) the grid from growth, and the
# stock-recruit rows of every pool. Returns list(cfg, derived, defaults):
# the messages' items.
.opal_config_biology <- function(cfg, bio) {
  dt <- .opal_setting(cfg, "dt")
  min_age <- .opal_setting(cfg, "min_age")
  units <- .opal_setting(cfg, "length_units")
  defaults <- character()
  vectors <- bio$vectors
  # Age classes.
  at_age <- Filter(function(v) !is.null(v) && v$kind == "age", vectors)
  n_age <- bio$n_age
  if (is.null(n_age) && length(at_age)) n_age <- length(at_age[[1]]$value)
  if (is.null(n_age)) {
    m <- mean(vectors$natural_mortality$value)
    oldest <- log(100) / m
    n_age <- max(2L, as.integer(ceiling((oldest - min_age) / dt - 1e-8)) + 1L)
    defaults <- c(defaults, sprintf(
      "n_age %d (age classes to %s years, where 1%% of an unfished cohort survives M = %s)",
      n_age, format(signif(min_age + (n_age - 1L) * dt, 4)), format(signif(m, 4))))
  }
  ages <- min_age + (seq_len(n_age) - 1L) * dt
  cfg <- .opal_config_set(cfg, "n_age", n_age)

  # Growth: reference lengths at reference ages.
  g <- bio$growth
  if (g$kind == "asymptotic") {
    A1 <- ages[1]
    A2 <- ages[n_age]
    vb <- function(a) g$input[["Linf"]] * (1 - exp(-g$input[["k"]] * (a - g$input[["t0"]])))
    if (vb(A1) <= 0) {
      .opal_abort("config_biology", sprintf(
        "biology(): `growth` gives a length <= 0 at the first age class (%s years): t0 = %s is not below it.",
        format(A1), format(g$input[["t0"]])))
    }
    reference <- c(L1 = vb(A1), L2 = vb(A2), k = g$input[["k"]], A1 = A1, A2 = A2)
  } else {
    reference <- g$input
  }
  .opal_check_reference_ages(reference, ages, bio$growth_form)
  growth <- .opal_growth_rows(cfg, reference, bio$growth_form, g$b, n_age, dt)
  if (any(!is.finite(growth$curve)) || any(growth$curve <= 0)) {
    .opal_abort("config_biology", sprintf(
      "biology(): `growth` gives a mean length <= 0 at age %s years; give reference values whose curve is positive at every age class (from %s years).",
      format(ages[which(!is.finite(growth$curve) | growth$curve <= 0)[1]]), format(ages[1])))
  }
  defaults <- c(defaults, growth$defaults)

  # Growth variability: CVs, and SDs at the reference lengths the engine
  # uses (opal_model()): L1 and L2 for von Bertalanffy and Richards, the
  # curve at A1 and A2 for cessation (Copilot C4 on PR 289: interpolating
  # the curve clamps L1 when A1 lies outside the age classes).
  curve <- growth$curve
  ref <- if (bio$growth_form == "cessation") .opal_curve_at(curve, ages, reference[c("A1", "A2")]) else
    unname(reference[c("L1", "L2")])
  gv <- list(.opal_parameter_rows("growth_variability", "growth_cv_1", bio$growth_cv[1], dt,
                                  version = "base", origin = "user"),
             .opal_parameter_rows("growth_variability", "growth_cv_2", bio$growth_cv[2], dt,
                                  version = "base", origin = "user"))
  if (bio$growth_variability == "sd") {
    gv <- c(gv, list(
      .opal_parameter_rows("growth_variability", "growth_sd_1", bio$growth_cv[1] * ref[1], dt,
                           version = "base", origin = "default"),
      .opal_parameter_rows("growth_variability", "growth_sd_2", bio$growth_cv[2] * ref[2], dt,
                           version = "base", origin = "default")))
    defaults <- c(defaults, sprintf(
      "growth SDs %s and %s %s (the CVs times the reference lengths, %s and %s %s)",
      format(signif(bio$growth_cv[1] * ref[1], 4)), format(signif(bio$growth_cv[2] * ref[2], 4)),
      units, format(signif(ref[1], 4)), format(signif(ref[2], 4)), units))
  }

  # The length grid from growth when the data set none (#241 hand-off).
  derived <- character()
  if (is.null(.opal_setting(cfg, "length_bin_count"))) {
    grid <- .opal_grid_from_growth(curve, bio$growth_cv)
    cfg <- .opal_config_set(cfg, "length_bin_start", grid$start)
    cfg <- .opal_config_set(cfg, "length_bin_width", grid$width)
    cfg <- .opal_config_set(cfg, "length_bin_count", grid$count)
    cfg <- .opal_config_set(cfg, "length_edge_tol", 1e-8 * grid$width)
    defaults <- c(defaults, sprintf(
      "length bins 0-%s %s by %s (no length compositions: to 3 SDs above the mean length of the oldest age class, %s %s)",
      format(grid$width * grid$count), units, format(grid$width),
      format(signif(curve[n_age], 4)), units))
  }
  mids <- .opal_grid_mids(cfg)

  # Biology vectors.
  vrows <- list()
  vers <- character()
  basis <- character()
  for (name in names(.opal_biology_vectors)) {
    v <- vectors[[name]]
    if (is.null(v)) next
    values <- .opal_biology_values(v, ages, mids)
    vrows[[name]] <- .opal_parameter_rows(name, .opal_biology_vectors[[name]], values$value, dt,
                                          version = "base", index = seq_along(values$value),
                                          origin = "user")
    vers <- c(vers, name)
    basis <- c(basis, values$basis)
  }
  if (is.null(vectors$spawning_potential) && is.null(vectors$fecundity)) {
    # Fecundity as weight, calculated by opal_setup(): the rows have no value.
    fec <- .opal_default_fecundity_layout(vectors$weight, ages, mids)
    vrows$fecundity <- .opal_parameter_rows("fecundity", "fecundity", rep(NA_real_, fec$n), dt,
                                            version = "base", index = seq_len(fec$n),
                                            origin = "default")
    vers <- c(vers, "fecundity")
    basis <- c(basis, fec$basis)
    defaults <- c(defaults, fec$what)
  }
  if (!is.null(vectors$spawning_potential)) {
    # opal_model() reads maturity and fecundity before the spawning
    # potential replaces their product: neutral rows (1 at every age) for
    # those not given (Copilot C2 on PR 289).
    neutral <- character()
    for (name in c("maturity", "fecundity")) {
      if (!is.null(vectors[[name]]) || name %in% vers) next
      vrows[[name]] <- .opal_parameter_rows(name, name, rep(1, n_age), dt, version = "base",
                                            index = seq_len(n_age), origin = "default")
      vers <- c(vers, name)
      basis <- c(basis, "age")
      neutral <- c(neutral, name)
    }
    if (length(neutral)) {
      defaults <- c(defaults, sprintf(
        "%s 1 at every age (not used: the spawning potential is given)",
        paste(neutral, collapse = " and ")))
    }
  }
  if (is.null(vectors$spawning_potential) && is.null(vectors$sex_ratio)) {
    vrows$sex_ratio <- .opal_parameter_rows("sex_ratio", "sex_ratio", rep(1, n_age), dt,
                                            version = "base", index = seq_len(n_age),
                                            origin = "default")
    vers <- c(vers, "sex_ratio")
    basis <- c(basis, "age")
    defaults <- c(defaults, "sex ratio 1 at every age (all spawning output counted)")
  }
  # opal 0.2.0's engine reads a biology vector whose length equals n_age as
  # at age (resolve_bio_vector()), so a vector at length on a grid with as
  # many bins as age classes would be misread (Copilot C1 on PR 289).
  # Defaults are written at age in that case (above); only vectors the
  # user gave at length are refused.
  given <- vers %in% names(Filter(Negate(is.null), vectors))
  if (any(basis == "length" & given) && length(mids) == n_age) {
    .opal_abort("config_biology", sprintf(
      "biology(): %s at length on a grid of %d length bins, as many as the age classes (n_age = %d): this engine would read them as at age. Change n_age or the length bins (opal_config(length_bins = )), or give the vectors at age.",
      .opal_enumerate(vers[basis == "length" & given], quote = TRUE), n_age, n_age))
  }
  lw <- list()
  if (!is.null(bio$length_weight)) {
    lw <- list(
      .opal_parameter_rows("length_weight", "length_weight_a", bio$length_weight[["a"]], dt,
                           version = "base", origin = "user"),
      .opal_parameter_rows("length_weight", "length_weight_b", bio$length_weight[["b"]], dt,
                           version = "base", origin = "user"))
  }

  # Versions and their map (population quantities: version "base", target NA).
  quantity <- c("growth", "growth_variability", vers, if (length(lw)) "length_weight")
  form <- c(bio$growth_form, bio$growth_variability, rep("vector", length(vers)),
            if (length(lw)) "power")
  vbasis <- c(NA_character_, NA_character_, basis, if (length(lw)) NA_character_)
  cfg <- .opal_config_add_versions(cfg, quantity, form, vbasis)

  # Stock-recruit rows per pool (B0 from the catch is set later).
  pools <- unique(cfg$spawning$pool)
  versions <- vapply(pools, function(p) {
    v <- cfg$version_map$version[cfg$version_map$quantity == "stock_recruit" &
                                   cfg$version_map$target %in% p]
    if (length(v)) v[1] else p
  }, character(1))
  sr <- list()
  for (v in unique(versions)) {
    sr <- c(sr, list(
      .opal_parameter_rows("stock_recruit", "B0", 1, dt, version = v, estimate = TRUE,
                           origin = "data"),
      .opal_parameter_rows("stock_recruit", "steepness", bio$steepness, dt, version = v,
                           origin = "user"),
      .opal_parameter_rows("stock_recruit", "sigma_r", bio$sigma_r, dt, version = v,
                           origin = "user")))
  }
  new <- do.call(rbind, c(sr, growth$rows, gv, unname(vrows), lw))
  cfg$parameters <- .opal_parameters_add(cfg$parameters, new)
  list(cfg = cfg, defaults = defaults, curve = curve)
}

# The default fecundity ------------------------------------------------------------------
#
# Without fecundity or a spawning potential, spawning output is mature biomass: fecundity is
# the weight. opal_config() writes the rows of that default without a value (init NA), and
# what builds a model or starts one from it fills them in with the weight of the
# configuration as it then is, so that nothing goes stale when growth, the length-weight
# relationship, `length_grid_tails` or `min_age` change (#435). A value that a user writes
# there stays, and the verbs keep the origin of a row that has none (.opal_origin_by_user()).

# Its number of elements, its basis and how the message of opal_config() names it: the basis of
# the weight vector given, else at length. With as many length bins as age classes it is at
# age, because the engine of 0.2.0 reads a vector of that length as at age
# (resolve_bio_vector()).
.opal_default_fecundity_layout <- function(weight, ages, mids) {
  biomass <- "calculated by opal_setup(); spawning output is mature biomass"
  if (!is.null(weight)) {
    w <- .opal_biology_values(weight, ages, mids)
    return(list(n = length(w$value), basis = w$basis,
                what = sprintf("fecundity as the weight vector given (%s)", biomass)))
  }
  if (length(mids) != length(ages)) {
    return(list(n = length(mids), basis = "length",
                what = sprintf("fecundity as weight at length (%s)", biomass)))
  }
  list(n = length(ages), basis = "age", what = sprintf(paste(
    "fecundity as weight at age (weight at length over the starting growth's length",
    "distribution at age, %s)"), biomass))
}

# The rows of `parameters` that hold the default: fecundity without a value that opal_config()
# wrote. NA over a value of the user, or in an import, is an error of the data.
.opal_is_default_fecundity <- function(cfg) {
  is.null(cfg$legacy) & .opal_rows_default_fecundity(cfg$parameters)
}
.opal_rows_default_fecundity <- function(rows) {
  rows$parameter == "fecundity" & is.na(rows$init) & !is.nan(rows$init) &
    rows$origin %in% c("default", "preset")
}

# The origin of the rows that opal_config() writes as defaults.
.opal_default_origin <- function(cfg) {
  if (identical(.opal_setting(cfg, "preset"), "legacy")) "preset" else "default"
}

# The origin of parameter rows that a verb writes: the user's, but for a default fecundity that
# still has no value, and for reference ages of growth without a value from the user (`valued`):
# origin "user" there ends the message on the ages of growth (setup_growth_ages).
.opal_origin_by_user <- function(rows, valued = FALSE) {
  ages <- rows$parameter %in% c("growth_ref_age_1", "growth_ref_age_2")
  ifelse(.opal_rows_default_fecundity(rows) | (ages & !valued), rows$origin, "user")
}

# What the fecundity that the model uses is: "default" when no element has a value; for the
# numbers that opal_config() wrote before #435, of origin "default" or "preset" (which a table
# edit does not change), "still the weight" or "no longer the weight"; else "other": given,
# imported, or not read because there is a spawning potential.
.opal_fecundity_state <- function(cfg) {
  p <- cfg$parameters
  rows <- .opal_rows_in_use(cfg, "fecundity")
  version <- unique(p$version[rows])
  if (length(version) != 1L || !is.null(cfg$legacy) ||
        length(.opal_rows_in_use(cfg, "spawning_potential")) ||
        !all(p$origin[rows] %in% c("default", "preset"))) return("other")
  if (all(is.na(p$init[rows]) & !is.nan(p$init[rows]))) return("default")
  if (anyNA(p$init[rows]) || is.null(.opal_weight_as_fecundity(cfg, version))) return("other")
  if (.opal_fecundity_is_weight(cfg)) "still the weight" else "no longer the weight"
}

# Whether the numbers of the fecundity in use are those of the weight, of any origin. Not where a
# spawning potential is read in its place.
.opal_fecundity_is_weight <- function(cfg) {
  rows <- .opal_rows_in_use(cfg, "fecundity")
  version <- unique(cfg$parameters$version[rows])
  if (length(version) != 1L || length(.opal_rows_in_use(cfg, "spawning_potential"))) return(FALSE)
  value <- cfg$parameters$init[rows]
  if (anyNA(value)) return(FALSE)
  weight <- .opal_weight_as_fecundity(cfg, version)
  !is.null(weight) && isTRUE(all.equal(value, weight, tolerance = 1e-8))
}

# What the default fecundity is made from, in words; NULL when the model has another one.
.opal_fecundity_text <- function(cfg) {
  if (.opal_fecundity_state(cfg) != "default") return(NULL)
  element <- .opal_fecundity_element(cfg, .opal_versions_in_use(cfg, "fecundity"))
  given <- length(.opal_versions_in_use(cfg, "weight")) > 0L
  paste0("the weight of the fish, calculated by opal_setup() from ",
         if (given) "the weight vector" else "length-weight",
         if (!given && element == "age class") " at the starting growth")
}

# The configuration with the default fecundity of the versions in use calculated; an error where
# it cannot be.
.opal_fill_default_fecundity <- function(cfg) {
  default <- .opal_is_default_fecundity(cfg)
  for (version in intersect(cfg$parameters$version[default],
                            .opal_versions_in_use(cfg, "fecundity"))) {
    rows <- which(default & cfg$parameters$version %in% version)
    weight <- .opal_weight_as_fecundity(cfg, version)
    if (is.null(weight)) .opal_default_fecundity_error(cfg, version)
    cfg$parameters$init[rows] <- weight[cfg$parameters$index[rows]]
  }
  cfg
}

.opal_default_fecundity_error <- function(cfg, version) {
  .opal_abort("setup_default_fecundity", sprintf(
    "Fecundity version '%s' has no values (init NA), which stands for the weight of the fish, but the weight cannot be calculated: that needs one length_weight (or a weight, not at age when fecundity is at length) for the whole population and every step, and for a fecundity at age also one growth and growth_variability. Give the fecundity, one value per %s: parameter_values(cfg, \"fecundity\", version = \"%s\", init = ).",
    version, .opal_fecundity_element(cfg, version), version))
}

# What an element of a version of fecundity is for.
.opal_fecundity_element <- function(cfg, version) {
  v <- cfg$versions[cfg$versions$quantity == "fecundity" & cfg$versions$version %in% version, ]
  if (identical(v$basis[1], "age")) "age class" else "length bin"
}

# The weight as the fecundity of `version`, on the basis of that version: the weight vector
# where the model has one, else a * length^b in the middle of the length bins, averaged over the
# lengths of each age at the starting growth for a fecundity at age. NULL when the
# configuration does not give one weight.
.opal_weight_as_fecundity <- function(cfg, version) {
  p <- cfg$parameters
  v <- cfg$versions
  value <- function(name) p$init[.opal_rows_in_use(cfg, name)]
  one <- function(quantity) length(.opal_versions_in_use(cfg, quantity)) == 1L
  basis_of <- function(quantity, version) {
    v$basis[v$quantity == quantity & v$version %in% version][1]
  }
  basis <- basis_of("fecundity", version)
  given <- .opal_versions_in_use(cfg, "weight")
  if (length(given)) {
    if (!one("weight")) return(NULL)
    weight <- value("weight")
    if (identical(basis_of("weight", given), basis)) return(weight)
    at_length <- identical(basis_of("weight", given), "length")
  } else {
    a <- value("length_weight_a")
    b <- value("length_weight_b")
    mids <- .opal_grid_mids(cfg)
    if (length(a) != 1L || length(b) != 1L || is.null(mids)) return(NULL)
    weight <- a * mids^b
    at_length <- TRUE
  }
  if (!at_length) return(NULL)
  if (!identical(basis, "age")) return(weight)
  if (!one("growth") || !one("growth_variability")) return(NULL)
  .opal_mean_over_lengths(cfg, weight)
}

# Values at the middle of the length bins averaged over the lengths of each age at the starting
# growth, as the engine does it with the growth it has. NULL without growth or length bins.
.opal_mean_over_lengths <- function(cfg, at_length) {
  cfg <- .opal_setup_in_use(cfg)
  mids <- .opal_grid_mids(cfg)
  curve <- .opal_config_growth_curve(cfg, adjusted = TRUE)
  sd_a <- if (!is.null(curve)) .opal_config_sd_at_age(cfg, curve)
  if (is.null(mids) || is.null(sd_a)) return(NULL)
  width <- .opal_setting(cfg, "length_bin_width")
  lower <- mids - width / 2
  key <- .opal_length_key(lower, lower + width, curve, sd_a, .opal_length_grid_tails(cfg))
  c(t(key) %*% at_length)
}

# A1 and A2 must be ages of age classes for the cessation curve and the SD
# model, which read the curve at them; they must lie inside the classes.
.opal_check_reference_ages <- function(reference, ages, form) {
  A <- reference[c("A1", "A2")]
  dt <- if (length(ages) > 1L) ages[2] - ages[1] else 1
  on_class <- abs((A - ages[1]) / dt - round((A - ages[1]) / dt)) <= 1e-8 &
    A >= ages[1] - 1e-8 & A <= ages[length(ages)] + 1e-8
  if (form == "cessation" && !all(on_class)) {
    .opal_abort("config_biology", sprintf(
      "biology(): cessation growth reads the curve at A1 and A2, which must be ages of age classes (%s, %s, ..., %s years); got A1 = %s, A2 = %s.",
      format(ages[1]), format(ages[2]), format(ages[length(ages)]), format(A[[1]]),
      format(A[[2]])))
  }
  invisible(TRUE)
}

# Mean length at the age classes from the growth rows' values, as the engine
# computes it. `first` is the age of the first class for growth, in steps
# (.opal_first_growth_age()); `adjust`, the K multipliers and the plus group's adjustment of
# von Bertalanffy growth, as arguments of get_growth().
# The switch names the forms because it calls the 0.2.0 engine's get_growth(). The
# `engine` functions of the form registry give the same curves from values on the log
# scale, so the start values derived here would change in their last digits: it goes
# with get_growth() (#309). A growth form from a user's script needs it before (#384).
.opal_growth_curve <- function(values, form, n_age, dt, first, adjust = list()) {
  e <- function(parameter) .opal_parameter_to_engine(values[[parameter]], parameter, dt)
  A1 <- .opal_whole_steps(e("growth_ref_age_1"))
  A2 <- .opal_whole_steps(e("growth_ref_age_2"))
  offset <- if (is.null(values$growth_age_offset)) 0 else e("growth_age_offset")
  switch(form,
         von_bertalanffy = do.call(get_growth, c(
           list(n_age, A1, A2, values$growth_L1, values$growth_L2, e("growth_k"),
                min_age = first), adjust)),
         richards = get_growth(n_age, A1, A2, values$growth_L1, values$growth_L2,
                               e("growth_k"), min_age = first, growth_model = "richards",
                               b = values$growth_richards_b),
         cessation = get_growth(n_age, A1, A2, min_age = first, growth_model = "cessation",
                                L0 = values$growth_L0, log_rmax = e("growth_rmax"),
                                log_k_gc = e("growth_k_cessation"), t50 = e("growth_t50"),
                                age_offset = offset))
}

# The curve at table ages `at` (ages of age classes, or between them).
.opal_curve_at <- function(curve, ages, at) {
  stats::approx(ages, curve, xout = unname(at), rule = 2)$y
}

# Growth rows of version "base" from the reference values: the rows every
# form has (L1, L2, k, A1, A2; fixed, as 0.2.0's get_map()), and the form's
# own (Richards b; cessation's L0, rmax, k and t50, started at the
# cessation curve closest to the von Bertalanffy curve of the reference
# values). Returns list(rows, curve, defaults).
.opal_growth_rows <- function(cfg, reference, form, b, n_age, dt) {
  r <- function(parameter, value, origin = "user", estimate = FALSE) {
    .opal_parameter_rows("growth", parameter, value, dt, version = "base", estimate = estimate,
                         origin = origin)
  }
  values <- list(growth_L1 = reference[["L1"]], growth_L2 = reference[["L2"]],
                 growth_k = reference[["k"]], growth_ref_age_1 = reference[["A1"]],
                 growth_ref_age_2 = reference[["A2"]])
  rows <- list(r("growth_L1", values$growth_L1), r("growth_L2", values$growth_L2),
               r("growth_k", values$growth_k), r("growth_ref_age_1", values$growth_ref_age_1),
               r("growth_ref_age_2", values$growth_ref_age_2))
  defaults <- character()
  first <- .opal_first_growth_age(cfg)
  vb_curve <- .opal_growth_curve(values, "von_bertalanffy", n_age, dt, first)
  if (form == "richards") {
    values$growth_richards_b <- b
    rows <- c(rows, list(r("growth_richards_b", b)))
  }
  if (form == "cessation") {
    start <- .opal_cessation_start(vb_curve, values, n_age, dt, first)
    values <- c(values, start)
    rows <- c(rows, lapply(names(start), function(p) {
      r(p, start[[p]], origin = "default", estimate = TRUE)
    }))
    defaults <- c(defaults, .opal_cessation_message(start, cfg))
  }
  list(rows = rows, curve = .opal_growth_curve(values, form, n_age, dt, first),
       defaults = defaults)
}

# Cessation growth started at the curve closest to a target curve (M2 from
# the #266 review): L0, rmax, k and t50 (table units) minimising the squared
# relative differences at the age classes, weighted 100 at the reference
# ages A1 and A2 so the curve passes near L1 and L2 there. BFGS from twelve
# starts (k and t50 on a grid; L0 and rmax from the line through the
# reference points); the best is kept. t50 is fitted on the log scale, so it
# stays inside its bounds (> 0). Plain R, before taping.
.opal_cessation_start <- function(target, values, n_age, dt, first) {
  offset <- if (is.null(values$growth_age_offset)) 0 else values$growth_age_offset / dt
  t <- first + seq_len(n_age) - 1 + offset
  # The age classes of the reference ages.
  A <- round(c(values$growth_ref_age_1, values$growth_ref_age_2) / dt) - first + 1
  A <- pmin(pmax(A, 1L), n_age)
  w <- rep(1, n_age)
  w[A] <- 100
  curve <- function(p) .growth_cessation(n_age, exp(p[1]), p[2], p[3], exp(p[4]), first, offset)
  objective <- function(p) {
    out <- sum(w * (curve(p) / target - 1)^2)
    if (is.finite(out)) out else 1e10
  }
  slope <- max((target[A[2]] - target[A[1]]) / max(A[2] - A[1], 1), 1e-6 * max(target))
  L0 <- max(target[A[1]] - slope * t[A[1]], 0.05 * target[A[1]])
  best <- NULL
  for (k in c(0.05, 0.15, 0.5, 1.5)) {
    for (f in c(0.3, 0.6, 1)) {
      fit <- stats::optim(c(log(L0), log(slope), log(k), log(f * max(t))), objective,
                          method = "BFGS", control = list(maxit = 2000, reltol = 1e-14))
      if (is.null(best) || fit$value < best$value) best <- fit
    }
  }
  p <- best$par
  list(growth_L0 = exp(p[1]), growth_rmax = exp(p[2]) / dt, growth_k_cessation = exp(p[3]) / dt,
       growth_t50 = exp(p[4]) * dt)
}

.opal_cessation_message <- function(start, cfg) {
  units <- .opal_setting(cfg, "length_units")
  sprintf(paste0("cessation growth started at the curve closest to the von Bertalanffy curve ",
                 "of the reference values (L0 %s %s, rmax %s %s per year, k %s per year, ",
                 "t50 %s years)"),
          format(signif(start$growth_L0, 4)), units, format(signif(start$growth_rmax, 4)),
          units, format(signif(start$growth_k_cessation, 4)),
          format(signif(start$growth_t50, 4)))
}

# A length grid from growth (no length compositions): from 0 to 3 SDs above
# the mean length of the oldest age class (SD = CV at A2 x length), with the
# smallest width of 1, 2 or 5 times a power of 10 that gives at most 60
# bins.
.opal_grid_from_growth <- function(curve, cv) {
  top <- max(curve) * (1 + 3 * cv[2])
  width <- NA_real_
  for (p in floor(log10(top / 60)) + 0:2) {
    for (m in c(1, 2, 5)) {
      w <- m * 10^p
      if (is.na(width) && ceiling(top / w - 1e-8) <= 60) width <- w
    }
  }
  list(start = 0, width = width, count = as.integer(ceiling(top / width - 1e-8)))
}

# Midpoints of the model length bins, or NULL without a grid.
.opal_grid_mids <- function(cfg) {
  start <- .opal_setting(cfg, "length_bin_start")
  width <- .opal_setting(cfg, "length_bin_width")
  count <- .opal_setting(cfg, "length_bin_count")
  if (is.null(start) || is.null(width) || is.null(count)) return(NULL)
  start + (seq_len(count) - 0.5) * width
}

# A biology vector at the age classes (`ages`, table years) or the model
# length bins (`mids`): list(value, basis).
.opal_biology_values <- function(v, ages, mids) {
  if (v$kind == "constant") return(list(value = rep(v$value, length(ages)), basis = "age"))
  if (v$kind == "age") return(list(value = v$value, basis = "age"))
  at <- if (v$basis == "age") ages else mids
  if (v$kind == "logistic") {
    value <- 1 / (1 + exp(-log(19) * (at - v$value[1]) / (v$value[2] - v$value[1])))
    return(list(value = value, basis = v$basis))
  }
  value <- if (length(v$x) == 1L) rep(v$value, length(at)) else
    stats::approx(v$x, v$value, xout = at, rule = 2)$y
  list(value = value, basis = v$basis)
}

# A global setting's row written or replaced (origin is not a settings
# column).
.opal_config_set <- function(cfg, name, value) {
  s <- cfg$settings
  i <- which(s$setting == name & is.na(s$target))
  if (length(i)) {
    s$value[[i[1]]] <- value
  } else {
    s <- rbind(s, .opal_data_frame(list(setting = name, target = NA_character_,
                                        value = list(value)), 1L))
  }
  # Settings in the order of .opal_settings_spec (as opal_config() writes them).
  s <- s[order(match(s$setting, names(.opal_settings_spec))), , drop = FALSE]
  row.names(s) <- NULL
  cfg$settings <- s
  cfg
}

# Versions "base" of population quantities and their version_map rows
# (target NA, step NA, group "all"), after the existing rows.
.opal_config_add_versions <- function(cfg, quantity, form, basis) {
  n <- length(quantity)
  cfg$versions <- rbind(cfg$versions, .opal_data_frame(list(
    quantity = quantity, version = rep("base", n), form = form, basis = basis,
    deviation = rep("none", n), effect = rep("fixed", n), origin = rep("user", n)), n))
  cfg$version_map <- rbind(cfg$version_map, .opal_data_frame(list(
    quantity = quantity, target = rep(NA_character_, n), step = rep(NA_integer_, n),
    month = rep(NA_integer_, n), group = rep(.opal_default_group, n), version = rep("base", n),
    origin = rep("user", n)), n))
  row.names(cfg$versions) <- row.names(cfg$version_map) <- NULL
  cfg
}

# Rows added to `parameters`, before the structural rows of #240 (index
# terms and recruitment deviations follow the population's quantities).
.opal_parameters_add <- function(p, new) {
  out <- rbind(new, p)
  row.names(out) <- NULL
  out
}
