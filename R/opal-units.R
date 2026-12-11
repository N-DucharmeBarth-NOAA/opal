# Named units of the observation tables (#255) ----------------------------------
#
# The catalogue of unit names that opal_data() accepts. Each name has a
# dimension (mass, count or length) and a factor to the base unit of its
# dimension (kg, individuals, cm). "weight" and "numbers" mean "already in
# the model's units" and are never converted (factor NA).

.opal_unit_catalogue <- structure(list(
  unit = c("weight", "numbers", "t", "kg", "lb", "n", "1000s", "cm", "mm", "in"),
  dimension = c("mass", "count", "mass", "mass", "mass", "count", "count",
                "length", "length", "length"),
  factor = c(NA, NA, 1000, 1, 0.45359237, 1, 1000, 1, 0.1, 2.54),
  base = c(NA, NA, "kg", "kg", "kg", "n", "n", "cm", "cm", "cm"),
  description = c("the model's weight units (no conversion)",
                  "the model's numbers units (no conversion)",
                  "tonnes", "kilograms", "pounds", "individuals",
                  "thousands of individuals", "centimetres", "millimetres", "inches")),
  class = "data.frame", row.names = c(NA, -10L))

# The model-unit keywords and the named units of each dimension.
.opal_unit_keywords <- c("weight", "numbers")

.opal_unit_names <- function(dimension) {
  cat <- .opal_unit_catalogue
  cat$unit[cat$dimension %in% dimension & !(cat$unit %in% .opal_unit_keywords)]
}

.opal_unit_dimension <- function(unit) {
  .opal_unit_catalogue$dimension[match(unit, .opal_unit_catalogue$unit)]
}

#' Units accepted in the observation tables
#'
#' `opal_units()` lists the unit names that [opal_data()] accepts in
#' `fleets$units`, `catch$units`, `indices$units` and `compositions$bin_units`:
#'
#' * mass: `"t"` (tonnes), `"kg"` (kilograms), `"lb"` (pounds);
#' * count: `"n"` (individuals), `"1000s"` (thousands of individuals);
#' * length: `"cm"` (centimetres), `"mm"` (millimetres), `"in"` (inches).
#'
#' Catch, fleet and index units are a mass or a count. Bin units are a
#' length for length compositions and a mass for weight compositions.
#' `"weight"` and `"numbers"` (catch, fleet and index units) mean the data
#' are already in the model's units: weight in the units of the
#' length-weight relationship times the units of recruitment, numbers in the
#' units of recruitment. They are never converted, as in opal 0.2.0.
#'
#' @param dimension `NULL` for every unit, or one or more of `"mass"`,
#'   `"count"` and `"length"`; anything else is an error with class
#'   `opal_units_argument` (and `opal_condition`).
#' `opal_units("mass")` includes `"weight"` and `opal_units("count")`
#' includes `"numbers"`: they are valid catch, fleet and index units, but not
#' bin units and not the model's unit settings, which take the named units
#' only.
#'
#' @return A data frame with one row per unit: `unit` (the name used in the
#'   tables), `dimension`, `factor` (multiply by it to convert to `base`),
#'   `base` (`"kg"`, `"n"` or `"cm"`) and `description`. `factor` and `base`
#'   are `NA` for `"weight"` and `"numbers"`.
#' @seealso [opal_data()]
#' @examples
#' opal_units()
#' opal_units("length")
#' @export
opal_units <- function(dimension = NULL) {
  cat <- .opal_unit_catalogue
  if (is.null(dimension)) return(cat)
  known <- c("mass", "count", "length")
  if (!is.character(dimension) || !length(dimension) || anyNA(dimension) ||
      !all(dimension %in% known)) {
    .opal_abort("units_argument", paste0(
      "opal_units(): `dimension` must be NULL or one or more of ",
      "\"mass\", \"count\" and \"length\"."))
  }
  out <- cat[cat$dimension %in% dimension, , drop = FALSE]
  row.names(out) <- NULL
  out
}

# Unit conversion (#255; setup's conversion is #243) ------------------------------
#
# A ratio r between two named units is applied by division when its
# reciprocal is a whole number (mm to cm: x / 10, kg to t: x / 1000), so the
# result is the correctly rounded decimal a user would type (300 mm is
# exactly 30 cm; x * 0.1 is not), by multiplication otherwise (whole r, or
# lb and in), and not at all when r is 1 (values stay identical).
.opal_unit_apply_ratio <- function(value, r) {
  if (r == 1) return(value)
  inverse <- 1 / r
  if (r < 1 && inverse == round(inverse)) value / inverse else value * r
}

# The factor of one named unit (not "weight" or "numbers"), optionally of a
# given dimension; an internal error otherwise.
.opal_unit_factor <- function(unit, dimension = NULL) {
  if (is.factor(unit)) unit <- as.character(unit)
  cat <- .opal_unit_catalogue
  i <- if (is.character(unit) && length(unit) == 1L && !is.na(unit)) match(unit, cat$unit) else NA
  if (is.na(i) || is.na(cat$factor[i]) || (!is.null(dimension) && cat$dimension[i] != dimension)) {
    stop("internal: '", paste(format(unit), collapse = "', '"), "' is not one named ",
         if (is.null(dimension)) "unit" else paste(dimension, "unit"), ".", call. = FALSE)
  }
  cat$factor[i]
}

# Convert values from one named unit to another of the same dimension; `from`
# and `to` are single names (callers loop over the units of a column).
.opal_unit_convert <- function(value, from, to) {
  if (is.factor(from)) from <- as.character(from)
  if (is.factor(to)) to <- as.character(to)
  f_from <- .opal_unit_factor(from)
  f_to <- .opal_unit_factor(to)
  if (.opal_unit_dimension(from) != .opal_unit_dimension(to)) {
    stop("internal: cannot convert '", from, "' to '", to, "'.", call. = FALSE)
  }
  .opal_unit_apply_ratio(value, f_from / f_to)
}

# Catch in a named mass unit to the model's biomass unit, mass_units x
# count_units (spec section 5.12): one ratio
# factor(unit) / (factor(mass_units) * factor(count_units)), applied once, so
# catch in t under the defaults (kg x 1000s) is returned unchanged.
.opal_unit_to_biomass <- function(value, unit, mass_units, count_units) {
  r <- .opal_unit_factor(unit, "mass") /
    (.opal_unit_factor(mass_units, "mass") * .opal_unit_factor(count_units, "count"))
  .opal_unit_apply_ratio(value, r)
}

# The name setup gives the model's biomass unit: "t" when mass x count is
# 1000 kg, "kg" when it is 1 kg, else "<mass_units> x <count_units>".
.opal_biomass_unit_name <- function(mass_units, count_units) {
  f <- .opal_unit_factor(mass_units, "mass") * .opal_unit_factor(count_units, "count")
  if (f == 1000) "t" else if (f == 1) "kg" else paste(mass_units, "x", count_units)
}
