# The bundled Opakapaka example and the fixed copy of its earlier inputs (#433).

test_that("the example differs from the fixed copy in its corrections only", {
  new <- opaka_quickstart_inputs()
  old <- opaka_fixed_inputs()
  corrected <- c("A1", "A2", "init_bias_adj_a", "bias_adj_y")
  expect_identical(names(new$data), names(old$data)[match(names(new$data), names(old$data))])
  expect_setequal(names(new$data), names(old$data))
  same <- setdiff(names(old$data), corrected)
  expect_identical(new$data[same], old$data[same])
  for (name in corrected) expect_false(identical(new$data[[name]], old$data[[name]]), info = name)
  expect_identical(new[c("parameters", "map")], old[c("parameters", "map")])
})

test_that("the youngest class has the length that Stock Synthesis gives to age 0", {
  skip_on_cran()
  inputs <- opaka_quickstart_inputs()
  expect_identical(inputs$data$age_a[1], 0)
  cfg <- suppressMessages(opal_from_legacy(inputs$data, list(first_year = 1949, dt = 1),
                                           inputs$parameters, inputs$map))
  # Stock Synthesis: 6.0 cm at age 0, Linf 67.5 cm, k 0.242.
  expect_equal(.opal_config_growth_curve(cfg), 67.5 - 61.5 * exp(-0.242 * (0:43)),
               tolerance = 1e-5)
  # Its unfished spawning biomass and recruitment, of the same biology.
  report <- opaka_obj(inputs)$report()
  expect_equal(report$B0 / report$R0, 4785.86 / exp(5.67638520257), tolerance = 1e-3)
})

test_that("the bias adjustment is that of the year in which the recruits come", {
  data <- opaka_quickstart_inputs()$data
  # Up from 1931 to 1974, level until 2021, a little of it in 2022, none later.
  ramp <- function(year) {
    share <- if (year <= 2021) min(max((year - 1931) / 43, 0), 1) else
      if (year == 2022) (2022.43 - 2022) / (2022.43 - 2021.88) else 0
    0.869 * share
  }
  # The fish of 1949 by age, and the deviations of 1949 to 2023: the recruits of 1950 to 2024.
  expect_equal(data$init_bias_adj_a, vapply(1949 - 0:43, ramp, 0))
  expect_equal(data$bias_adj_y, vapply(1950:2024, ramp, 0))
})
