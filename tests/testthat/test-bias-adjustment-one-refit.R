# The single refit that opal_bias_adjust() does by default (#359).

# The opakapaka quickstart fit with a bias adjustment of 1, of helper-spec-359.R.
defaults_opaka <- function() spec359_b_one_fit()

defaults_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

test_that("by default there is one refit, and a message says how far it is from settled", {
  expect_identical(formals(opal_bias_adjust)$max_refits, 1L)
  seen <- list()
  y <- withCallingHandlers(suppressWarnings(opal_bias_adjust(defaults_opaka())),
                           message = function(m) {
                             seen <<- c(seen, list(m))
                             invokeRestart("muffleMessage")
                           })
  record <- y$fit$diagnostics$bias_adjustment
  expect_identical(record$n_refits, 1L)
  expect_false(record$tolerance_met)
  told <- Filter(function(m) inherits(m, "opal_bias_adjust_approximate"), seen)
  expect_length(told, 1L)
  expect_false(any(vapply(seen, inherits, logical(1), "opal_bias_adjust_tolerance")))
  text <- conditionMessage(told[[1L]])
  change <- format(signif(record$max_change, 2))
  expect_match(text, paste("by at most", change), fixed = TRUE)
  expect_match(text, "opal_bias_adjust(fit, max_refits = 5)", fixed = TRUE)
  # The call to copy keeps the form.
  expect_message(suppressWarnings(opal_bias_adjust(defaults_opaka(), "ramp")),
                 'opal_bias_adjust(fit, form = "ramp", max_refits = 5)', fixed = TRUE,
                 class = "opal_bias_adjust_approximate")
})

test_that("nothing is said when one refit is enough", {
  settled <- defaults_quiet(opal_bias_adjust(defaults_opaka(), max_refits = 5))
  y <- NULL
  expect_no_message(suppressWarnings(y <- opal_bias_adjust(settled)),
                    class = "opal_bias_adjust_approximate")
  expect_true(y$fit$diagnostics$bias_adjustment$tolerance_met)
  expect_identical(y$fit$diagnostics$bias_adjustment$n_refits, 1L)
})
