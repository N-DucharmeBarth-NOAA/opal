# The bundled Opakapaka example and the fixed copy of its earlier inputs (#433).

test_that("the example differs from the fixed copy in its corrections only", {
  new <- opaka_quickstart_inputs()
  old <- opaka_fixed_inputs()
  changed <- function(part) {
    expect_setequal(names(new[[part]]), names(old[[part]]))
    Filter(function(name) !identical(new[[part]][[name]], old[[part]][[name]]), names(old[[part]]))
  }
  expect_setequal(changed("data"), c("A1", "A2", "init_bias_adj_a", "bias_adj_y", "cpue_data"))
  expect_identical(changed("parameters"), "log_cpue_tau")
  expect_identical(changed("map"), character())
  # Of the indices the values only.
  rows <- function(x) x$data$cpue_data[names(x$data$cpue_data) != "value"]
  expect_identical(rows(new), rows(old))
})

test_that("the indices have the observation error that the model assumes", {
  skip_on_cran()
  inputs <- opaka_quickstart_inputs()
  index <- inputs$data$cpue_data$index
  sd <- exp(inputs$parameters$log_cpue_tau)
  expect_equal(sd, c(0.2, 0.15))
  # data-raw/opaka-indices.R: the values without error, times one draw.
  error <- withr::with_seed(1949, rnorm(length(index), 0, sd[index]),
                            .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion")
  expected <- opaka_fixed_inputs()$data$cpue_data$value
  expect_equal(inputs$data$cpue_data$value, expected * exp(error), tolerance = 1e-12)
  # The residuals of the stored fit: a variance that the assumed one allows (99%).
  fit <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  residual <- log(fit$data$cpue_data$value / as.numeric(opal_report(fit)$cpue_pred))
  n <- as.vector(table(index))
  chi2 <- as.vector(tapply(residual^2, index, sum)) / sd^2
  expect_true(all(chi2 > qchisq(0.005, n) & chi2 < qchisq(0.995, n)))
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
