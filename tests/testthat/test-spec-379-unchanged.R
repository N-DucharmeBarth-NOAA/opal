# Specification tests of #379: imported bundled models are not changed (tables,
# inputs, objective, gradient) and get none of the new messages. Written from
# the issue and the accepted design only.

spec379_new_ids <- c("init_from_no_rows", "setup_bias_adjustment_fixed",
                     "verb_bias_adjustment", "verb_prior_moved", "obj_bundled_map_unused")

spec379_none_new <- function(expr) {
  value <- NULL
  seen <- character()
  value <- withCallingHandlers(suppressWarnings(expr), message = function(m) {
    seen <<- c(seen, intersect(class(m), paste0("opal_", spec379_new_ids)))
    invokeRestart("muffleMessage")
  })
  expect_identical(seen, character())
  value
}

for (model in c("opakapaka", "io_yft")) {
  test_that(paste("imported", model, "is unchanged and silent"), {
    src <- setup_legacy_sources()[[model]]
    cfg <- spec379_none_new(opal_from_legacy(src$data, src$calendar, src$parameters, src$map))
    setup <- spec379_none_new(opal_setup(cfg))
    for (field in c("bias_adj_y", "init_bias_adj_a")) {
      expect_identical(setup$inputs$data[[field]], src$data[[field]])
    }
    x <- spec379_quiet(opal_build(opal_obj(setup)))
    y <- spec379_quiet(opal_build(opal_obj(src$data, src$parameters, src$map)))
    a <- spec379_eval(x)
    b <- spec379_eval(y)
    expect_equal(a$value, b$value, tolerance = 1e-12)
    expect_equal(a$gradient, b$gradient, tolerance = 1e-10)
    # The model's own values have a row each.
    spec379_none_new(init_from(cfg, src$parameters, fixed = "replace"))
  })
}

test_that("an imported model with deviations fixed at 0 keeps its b", {
  src <- setup_legacy_sources()$opakapaka
  data <- src$data
  data$bias_adj_y <- rep(1, length(src$parameters$rdev_y))
  map <- src$map
  map$rdev_y <- factor(rep(NA, length(src$parameters$rdev_y)))
  parameters <- src$parameters
  parameters$rdev_y <- 0 * parameters$rdev_y
  cfg <- spec379_quiet(opal_from_legacy(data, src$calendar, parameters, map))
  expect_identical(unique(spec379_b(cfg)), 1)
  setup <- spec379_quiet(opal_setup(cfg))
  expect_equal(unname(setup$inputs$data$bias_adj_y), unname(data$bias_adj_y))
})
