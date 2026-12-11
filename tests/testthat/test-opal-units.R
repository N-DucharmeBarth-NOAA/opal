# Named units in the observation tables (#255): the catalogue, the names
# opal_data() accepts and the unit messages of dev/CONFIG-SPEC.md section 9.1.

units_catch <- function(units = "weight") {
  data.frame(fleet = rep(c("longline", "handline"), each = 2), year = rep(2001:2002, 2),
             value = c(120, 135, 40000, 42000), units = units)
}

units_index <- function(units = NA) {
  data.frame(index = "cpue", fleet = "longline", year = 2001:2003, value = c(1.2, 1, 0.9),
             sd_log = 0.2, units = units)
}

units_comp <- function(type = "length", bin_units = "mm", month = 3) {
  data.frame(fleet = "handline", type = type, year = 2002, month = month,
             bin_lower = c(200, 300, 400), bin_upper = c(300, 400, 500),
             count = c(5, 22, 31), bin_units = bin_units)
}

test_that("opal_units() lists the catalogue", {
  units <- opal_units()
  expect_named(units, c("unit", "dimension", "factor", "base", "description"))
  expect_identical(units$unit, c("weight", "numbers", "t", "kg", "lb", "n", "1000s",
                                 "cm", "mm", "in"))
  factor <- stats::setNames(units$factor, units$unit)
  expect_identical(unname(factor[c("t", "kg", "lb", "n", "1000s", "cm", "mm", "in")]),
                   c(1000, 1, 0.45359237, 1, 1000, 1, 0.1, 2.54))
  expect_true(all(is.na(factor[c("weight", "numbers")])))
  expect_identical(opal_units("length")$unit, c("cm", "mm", "in"))
  expect_identical(opal_units(c("mass", "count"))$unit,
                   c("weight", "numbers", "t", "kg", "lb", "n", "1000s"))
  expect_identical(row.names(opal_units("length")), c("1", "2", "3"))
  expect_error(opal_units("volume"), "opal_units\\(\\): `dimension` must be NULL",
               class = "opal_units_argument")
  expect_error(opal_units(NA), class = "opal_units_argument")
  expect_error(opal_units(character()), class = "opal_units_argument")
  expect_error(opal_units(factor("mass")), class = "opal_units_argument")
})

test_that("catch in t and in kg for different fleets validate", {
  dat <- opal_data(catch = units_catch(rep(c("t", "kg"), each = 2)))
  expect_identical(dat$fleets$units, c("t", "kg"))
  expect_identical(dat$catch$units, rep(c("t", "kg"), each = 2))
  expect_identical(summary(dat)$fleets$units, c("t", "kg"))
  # A named unit next to the model's units, from `fleets`.
  fleets <- data.frame(fleet = c("longline", "handline"), units = c("weight", "lb"))
  catch <- units_catch()
  catch$units <- NULL
  dat <- expect_no_message(opal_data(fleets = fleets, catch = catch))
  expect_identical(dat$catch$units, rep(c("weight", "lb"), each = 2))
})

test_that("every mass and count unit is accepted for catch, fleets and indices", {
  for (u in opal_units(c("mass", "count"))$unit) {
    dat <- opal_data(catch = units_catch(u), indices = units_index(u))
    expect_identical(unique(dat$catch$units), u)
    expect_identical(unique(dat$fleets$units), u)
    expect_identical(unique(dat$indices$units), u)
  }
  # A survey's units are kept as given; a fleet without catch rows may have none.
  dat <- opal_data(fleets = data.frame(fleet = c("longline", "survey"), units = c(NA, "1000s")),
                   indices = units_index())
  expect_identical(dat$fleets$units, c(NA, "1000s"))
  expect_identical(dat$indices$units, rep("numbers", 3))
})

test_that("a length composition in mm validates and records bin_units", {
  dat <- opal_data(compositions = units_comp())
  expect_named(dat$compositions, c("fleet", "type", "year", "month", "season", "sex",
                                   "bin_lower", "bin_upper", "count", "bin_units"))
  expect_identical(dat$compositions$bin_units, rep("mm", 3))
  expect_identical(dat$compositions$bin_lower, c(200, 300, 400))
  expect_identical(opal_data(dat), dat)
  for (u in opal_units("length")$unit) {
    expect_identical(opal_data(compositions = units_comp(bin_units = u))$compositions$bin_units,
                     rep(u, 3))
  }
  for (u in c("t", "kg", "lb")) {
    expect_identical(opal_data(compositions = units_comp("weight", u))$compositions$bin_units,
                     rep(u, 3))
  }
  # NA is the model's units; samples may differ from one another.
  comps <- rbind(units_comp(bin_units = NA), units_comp(bin_units = "in", month = 4),
                 units_comp("weight", "kg"))
  dat <- opal_data(compositions = comps)
  expect_identical(dat$compositions$bin_units, comps$bin_units)
  # A zero-row table keeps a given column.
  dat <- opal_data(compositions = units_comp()[0, ])
  expect_identical(names(dat$compositions)[10], "bin_units")
})

test_that("without bin_units the object is as before named units", {
  comps <- units_comp()
  comps$bin_units <- NULL
  dat <- opal_data(catch = units_catch(), indices = units_index(), compositions = comps)
  expect_named(dat$compositions, c("fleet", "type", "year", "month", "season", "sex",
                                   "bin_lower", "bin_upper", "count"))
  expect_identical(dat$compositions, .opal_data_frame(
    list(fleet = rep("handline", 3), type = rep("length", 3), year = rep(2002L, 3),
         month = rep(3L, 3), season = rep(NA_integer_, 3), sex = rep(NA_character_, 3),
         bin_lower = c(200, 300, 400), bin_upper = c(300, 400, 500), count = c(5, 22, 31)), 3L))
  expect_identical(opal_data(dat), dat)
})

test_that("data_units: names outside the catalogue", {
  expect_error(opal_data(catch = units_catch("tonnes")),
               "Units 'tonnes' are not allowed; use \"weight\" or \"numbers\" \\(the model's units\\) or a unit name: t, kg, lb \\(mass\\), n, 1000s \\(count\\).",
               class = "opal_data_units")
  expect_error(opal_data(fleets = data.frame(fleet = "a", units = "KG")), "Units 'KG'",
               class = "opal_data_units")
  expect_error(opal_data(indices = units_index("thousands")), class = "opal_data_units")
  expect_error(opal_data(compositions = units_comp(bin_units = "inch")),
               "Units 'inch' are not allowed as bin units; use cm, mm, in \\(lengths\\), t, kg, lb \\(weights\\), or NA for the model's units.",
               class = "opal_data_units")
  expect_error(opal_data(compositions = units_comp("weight", "weight")),
               "Units 'weight' are not allowed as bin units", class = "opal_data_units")
})

test_that("data_units_dimension", {
  expect_error(opal_data(catch = units_catch(c("t", "t", "cm", "cm"))),
               "`catch` rows 3 and 4 have units 'cm', a length; catch units are a mass or a count.",
               class = "opal_data_units_dimension")
  expect_error(opal_data(fleets = data.frame(fleet = "a", units = "mm")),
               "`fleets` row 1 has units 'mm', a length", class = "opal_data_units_dimension")
  expect_error(opal_data(indices = units_index("in")),
               "index units are a mass or a count", class = "opal_data_units_dimension")
  expect_error(opal_data(compositions = units_comp(bin_units = "kg")),
               "The length composition for fleet 'handline' in year 2002, month 3 has bin units 'kg', a mass; length bins take cm, mm and in.",
               class = "opal_data_units_dimension")
  expect_error(opal_data(compositions = units_comp("weight", "cm")),
               "has bin units 'cm', a length; weight bins take t, kg and lb.",
               class = "opal_data_units_dimension")
  expect_error(opal_data(compositions = units_comp("weight", "1000s")),
               "has bin units '1000s', a count", class = "opal_data_units_dimension")
})

test_that("data_units_mixed and data_index_units_mixed name the units", {
  expect_error(opal_data(catch = units_catch(c("t", "kg", "kg", "kg"))),
               "Fleet 'longline' has catch in both t and kg; use one unit per fleet.",
               class = "opal_data_units_mixed")
  expect_error(opal_data(catch = units_catch(c("weight", "t", "kg", "kg"))),
               "has catch in both weight and t", class = "opal_data_units_mixed")
  fleets <- data.frame(fleet = c("longline", "handline"), units = "kg")
  expect_error(opal_data(fleets = fleets, catch = units_catch("t")),
               "Fleet 'longline' has units \"kg\" in `fleets` but catch in \"t\"",
               class = "opal_data_units_mixed")
  expect_error(opal_data(indices = units_index(c("t", "kg", "lb"))),
               "Index 'cpue' has rows in t, kg and lb; use one unit per series.",
               class = "opal_data_index_units_mixed")
  expect_error(opal_data(indices = units_index(c("n", "1000s", "n"))),
               "Index 'cpue' has rows in both n and 1000s", class = "opal_data_index_units_mixed")
})

test_that("data_comp_bin_units_mixed", {
  expect_error(opal_data(compositions = units_comp(bin_units = c("mm", "cm", "mm"))),
               "The length composition for fleet 'handline' in year 2002, month 3 has bins in both mm and cm; use one bin unit per sample.",
               class = "opal_data_comp_bin_units_mixed")
  expect_error(opal_data(compositions = units_comp(bin_units = c("mm", NA, "mm"))),
               "has bins in both mm and the model's units \\(NA\\)",
               class = "opal_data_comp_bin_units_mixed")
})

test_that("unit conditions carry their id", {
  err <- tryCatch(opal_data(catch = units_catch("cm")), error = identity)
  expect_s3_class(err, "opal_condition")
  expect_identical(err$id, "data_units_dimension")
  expect_null(conditionCall(err))
})

test_that("NA index units take the series' unit", {
  dat <- opal_data(indices = units_index(c("t", NA, NA)))
  expect_identical(dat$indices$units, rep("t", 3))
  dat <- opal_data(indices = rbind(units_index(c(NA, "1000s", NA)),
                                   transform(units_index(), index = "other")))
  expect_identical(dat$indices$units, c(rep("1000s", 3), rep("numbers", 3)))
  expect_error(opal_data(indices = units_index(c("t", NA, "kg"))),
               "Index 'cpue' has rows in both t and kg;", class = "opal_data_index_units_mixed")
})

test_that("summary() shows bin units when they are given", {
  comps <- rbind(units_comp(), units_comp(bin_units = NA, month = 4),
                 transform(units_comp("weight", "kg"), fleet = "longline"))
  s <- summary(opal_data(catch = units_catch("t"), compositions = comps))
  expect_identical(s$fleets$bin_units, c("kg", "mm and model"))
  # A fleet without compositions has no bin units.
  catch <- rbind(units_catch("t"), transform(units_catch("t")[1, ], fleet = "trap"))
  s <- summary(opal_data(catch = catch, compositions = comps))
  expect_identical(s$fleets$bin_units, c("kg", "mm and model", NA))
  comps$bin_units <- NULL
  s <- summary(opal_data(catch = units_catch("t"), compositions = comps))
  expect_null(s$fleets$bin_units)
})

test_that("row messages agree in number", {
  expect_error(opal_data(catch = units_catch(c("cm", "cm", "t", "t"))),
               "`catch` rows 1 and 2 have units 'cm'", class = "opal_data_units_dimension")
  catch <- units_catch("t")
  catch$fleet[3] <- NA
  expect_error(opal_data(catch = catch), "`catch` row 3 has no fleet.",
               class = "opal_data_missing_value")
})

test_that("unit conversion is exact for decimal factors", {
  x <- seq(0, 2000, by = 0.5)
  expect_identical(.opal_unit_convert(x, "mm", "cm"), x / 10)
  expect_identical(.opal_unit_convert(300, "mm", "cm"), 30)
  expect_identical(.opal_unit_convert(x, "kg", "t"), x / 1000)
  expect_identical(.opal_unit_convert(x, "n", "1000s"), x / 1000)
  expect_identical(.opal_unit_convert(x, "t", "kg"), x * 1000)
  expect_identical(.opal_unit_convert(x, "cm", "cm"), x)
  expect_equal(.opal_unit_convert(1, "lb", "kg"), 0.45359237)
  expect_equal(.opal_unit_convert(10, "in", "mm"), 254)
  expect_error(.opal_unit_convert(1, "kg", "cm"), "cannot convert")
  expect_error(.opal_unit_convert(1, "weight", "t"), "is not one named unit")
  # Single names only; a factor is read as its text.
  expect_error(.opal_unit_convert(1, c("mm", "cm"), "cm"), "is not one named unit")
  expect_error(.opal_unit_convert(1, character(), "cm"), "is not one named unit")
  expect_error(.opal_unit_convert(1, NA_character_, "cm"), "is not one named unit")
  expect_identical(.opal_unit_convert(300, factor("mm"), factor("cm")), 30)
})

test_that("catch converts to the model's biomass unit with one ratio", {
  x <- c(0, 0.1, 1, 123.456, 1e6)
  # t under the defaults (kg x 1000s = t) is returned unchanged.
  expect_identical(.opal_unit_to_biomass(x, "t", "kg", "1000s"), x)
  expect_identical(.opal_unit_to_biomass(x, "kg", "kg", "1000s"), x / 1000)
  expect_identical(.opal_unit_to_biomass(x, "kg", "kg", "n"), x)
  expect_identical(.opal_unit_to_biomass(x, "t", "kg", "n"), x * 1000)
  expect_equal(.opal_unit_to_biomass(1000, "lb", "kg", "1000s"), 0.45359237)
  expect_error(.opal_unit_to_biomass(1, "n", "kg", "1000s"), "is not one named mass unit")
  expect_error(.opal_unit_to_biomass(1, "t", "weight", "1000s"), "is not one named mass unit")
  expect_identical(.opal_biomass_unit_name("kg", "1000s"), "t")
  expect_identical(.opal_biomass_unit_name("kg", "n"), "kg")
  expect_identical(.opal_biomass_unit_name("lb", "1000s"), "lb x 1000s")
})

test_that("a wrong index unit is reported on its own row", {
  expect_error(opal_data(indices = units_index(c("cm", NA, NA))),
               "`indices` row 1 has units 'cm'", class = "opal_data_units_dimension")
})
