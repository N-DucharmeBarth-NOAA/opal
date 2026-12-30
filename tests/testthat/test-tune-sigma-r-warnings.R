# What opal_tune_sigma_r() (#377) says about an answer that is in doubt, and how often it
# repeats the warnings of its refits. See helper-tune-sigma-r.R.

test_that("the record says why \"ss3\" has no standard error with b held", {
  fit <- tune_fit(tune_data(cv = 0.5))
  said <- tune_messages(x <- opal_tune_sigma_r(fit, "ss3", check = FALSE))
  record <- tuning(x)
  expect_identical(names(said), "opal_tune_sigma_r_found")
  expect_identical(record$se_log_sigma_r, NA_real_)
  expect_match(record$se_note, "Stock Synthesis holds it, the objective has no minimum")
  expect_lt(record$approximate_se, 0.5)
  # The other route: SS3's objective by hand, b held. Its slope is 0 at the answer, but
  # from there it goes down to either side.
  ss3 <- tune_ss3_objective(x)
  k <- which(names(ss3$par) == "log_sigma_r")
  expect_lt(min(eigen(ss3$he(ss3$par), only.values = TRUE)$values), -0.1)
  for (side in c(-0.05, 0.05)) {
    run <- nlminb(replace(ss3$par, k, ss3$par[[k]] + side), ss3$fn, ss3$gr,
                  lower = replace(rep(-Inf, length(ss3$par)), k, log(0.05)))
    expect_lt(run$objective, ss3$fn(ss3$par) - 0.01)
    expect_gt(sign(side) * (run$par[[k]] - ss3$par[[k]]), 0.1)
  }
  # Another reason has its own words; an ordinary answer and "update" have none.
  expect_match(.opal_sigma_se_note("no_hessian"), "could not be computed")
  for (method in c("update", "ss3")) {
    said <- tune_messages(x <- opal_tune_sigma_r(tune_base(), method, check = FALSE))
    expect_identical(names(said), "opal_tune_sigma_r_found")
    expect_identical(tuning(x)$se_note, NA_character_)
  }
  broken <- list(object = list(he = function(par) stop("no")), par = 1, position = 1L)
  local_mocked_bindings(.opal_sigma_free = function(x) broken)
  expect_identical(.opal_sigma_ss3_se(x, NULL, 0.4, 1e-3),
                   list(se = NA_real_, problem = "no_hessian"))
})

test_that("a refit that points away gives a warning and is recorded", {
  search <- .opal_sigma_search
  local_mocked_bindings(.opal_sigma_search = function(...) {
    found <- search(...)
    found$path <- rbind(.opal_sigma_path_row(log(0.9), 0.1, NA, 0), found$path)
    found
  })
  said <- tune_messages(x <- opal_tune_sigma_r(tune_base(), check = FALSE))
  expect_match(said[["opal_tune_sigma_r_several"]], "refit at 0.9 pointed away")
  expect_true(tuning(x)$several)
  expect_match(said[["opal_tune_sigma_r_found"]], "approximate standard error of `log\\(sigma_r\\)`")
})

test_that("the message on an answer gives its 95% interval", {
  # 0.5 exp(-0.196) and 0.5 exp(0.196).
  expect_message(.opal_inform_sigma_r_found(0.5, 0.1, "f", "ss3"),
                 "is 0.1, a 95% interval of 0.411 to 0.608.", fixed = TRUE,
                 class = "opal_tune_sigma_r_found")
})

test_that("the messages about all refits come once per call", {
  # A prior keeps sigma_r away from 0, so the fit has standard errors.
  inputs <- tune_data(cv = 0.2)
  inputs$map$log_sigma_r <- NULL
  inputs$data$priors <- c(inputs$data$priors, list(list(
    type = "normal", par1 = log(0.5), par2 = 0.05,
    index = match("log_sigma_r", names(inputs$parameters)))))
  fit <- tune_fit(inputs)
  expect_identical(tune_count(x <- opal_bias_adjust(fit, max_refits = 3, tolerance = 1e-9,
                                               check = FALSE)), 1L)
  expect_gt(x$fit$diagnostics$bias_adjustment$n_refits, 1L)

  # The warning of a refit about compositions without catch.
  refit <- .opal_sigma_refit
  local_mocked_bindings(.opal_sigma_refit = function(...) {
    .opal_warn("composition_no_catch", "no catch")
    refit(...)
  })
  warned <- 0
  withCallingHandlers(suppressMessages(opal_tune_sigma_r(tune_base(), check = FALSE)),
    opal_composition_no_catch = function(w) {
      warned <<- warned + 1
      invokeRestart("muffleWarning")
    })
  expect_identical(warned, 1)
})
