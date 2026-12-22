# The rule for b on deviations the map fixes (#359), on a small model. Fixed at
# 0: b = 0. Fixed elsewhere: the b of the data, or the engine's default. The
# fits are small_bias_fit()'s (helper-bias-small.R).

# Runs opal_bias_adjust() under both forms; `vector` is the data vector
# expected (NULL for one left absent) at `positions`, and `changed` the number
# of fixed deviations the message gives (0: no message).
expect_rule <- function(x, name, expected, positions, changed) {
  for (form in c("values", "ramp")) {
    told <- list()
    y <- withCallingHandlers(
      suppressWarnings(opal_bias_adjust(x, form, max_refits = 2)),
      opal_bias_adjust_fixed = function(m) told[[length(told) + 1L]] <<- conditionMessage(m),
      message = function(m) invokeRestart("muffleMessage"))
    if (is.null(expected)) {
      expect_null(y$data[[name]], info = form)
    } else {
      expect_identical(y$data[[name]][positions], expected, info = form)
    }
    expect_length(told, as.integer(changed > 0L))
    if (changed > 0L) {
      one <- changed == 1L
      expect_match(told[[1L]], sprintf("%d [a-z]+ %s to 0: %s not", changed,
                                       if (one) "deviation" else "deviations",
                                       if (one) "it is" else "they are"))
    }
  }
}

test_that("one recruitment deviation fixed at 0 gets b = 0", {
  x <- small_bias_fit(rec_free = c(TRUE, FALSE))
  mt <- methot_taylor_ramp(x)
  expect_identical(mt$b_y[2], 0)
  expect_identical(mt$ramp_y[2], 0)
  expect_rule(x, "bias_adj_y", 0, 2L, 1L)
})

test_that("all recruitment deviations fixed at 0 get b = 0, with the vector absent or not", {
  for (vector in list(NULL, c(0.5, 0.7))) {
    x <- small_bias_fit(data = list(bias_adj_y = vector))
    mt <- methot_taylor_ramp(x)
    expect_identical(mt$b_y, c(0, 0))
    expect_identical(mt$ramp_y, c(0, 0))
    expect_rule(x, "bias_adj_y", c(0, 0), 1:2, 2L)
  }
})

test_that("a recruitment deviation fixed at another value keeps its b", {
  x <- small_bias_fit(rec = c(0.3, -0.2), data = list(bias_adj_y = c(0.5, 0.7)))
  mt <- methot_taylor_ramp(x)
  expect_identical(mt$b_y, c(0.5, 0.7))
  expect_identical(mt$ramp_y, c(0.5, 0.7))
  expect_rule(x, "bias_adj_y", c(0.5, 0.7), 1:2, 0L)
  # Without the vector it keeps the engine's default, 1.
  x <- small_bias_fit(rec = c(0.3, -0.2), data = list(bias_adj_y = NULL))
  expect_identical(methot_taylor_ramp(x)$b_y, c(1, 1))
  expect_rule(x, "bias_adj_y", NULL, 1:2, 0L)
})

test_that("initial ages follow the same rule", {
  n <- small_opal_object(FALSE)$data$n_age
  free <- rep(c(TRUE, FALSE), c(2L, n - 2L))
  supplied <- seq(0.1, 0.5, length.out = n)
  # Fixed at 0, some and all.
  x <- small_bias_fit(rec_free = c(TRUE, TRUE), init_free = free,
                 data = list(init_bias_adj_a = supplied))
  expect_identical(methot_taylor_ramp(x)$b_a[!free], numeric(n - 2L))
  expect_rule(x, "init_bias_adj_a", numeric(n - 2L), which(!free), n - 2L)
  x <- small_bias_fit(rec_free = c(TRUE, TRUE), init_free = FALSE,
                 data = list(init_bias_adj_a = supplied))
  expect_identical(methot_taylor_ramp(x)$b_a, numeric(n))
  expect_rule(x, "init_bias_adj_a", numeric(n), seq_len(n), n)
  # Fixed at 0 without the vector: already 0, so it stays absent.
  x <- small_bias_fit(rec_free = c(TRUE, TRUE), init_free = FALSE,
                 data = list(init_bias_adj_a = NULL))
  expect_rule(x, "init_bias_adj_a", NULL, seq_len(n), 0L)
  # Fixed at another value, with the vector and without it.
  x <- small_bias_fit(rec_free = c(TRUE, TRUE), init = 0.1, init_free = FALSE,
                 data = list(init_bias_adj_a = supplied))
  expect_identical(methot_taylor_ramp(x)$b_a, supplied)
  expect_rule(x, "init_bias_adj_a", supplied, seq_len(n), 0L)
  x <- small_bias_fit(rec_free = c(TRUE, TRUE), init = 0.1, init_free = FALSE,
                 data = list(init_bias_adj_a = NULL))
  expect_identical(methot_taylor_ramp(x)$b_a, numeric(n))
  expect_rule(x, "init_bias_adj_a", NULL, seq_len(n), 0L)
})
