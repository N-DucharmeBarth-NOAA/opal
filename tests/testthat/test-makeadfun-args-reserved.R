# makeadfun_args: core arguments are set by opal; intern, integrate, profile
# and ADreport are unsupported.

small_opal_object_with <- function(makeadfun_args) {
  x <- small_opal_object()
  opal_obj(x$data, x$parameters, x$map, makeadfun_args = makeadfun_args)
}

test_that("opal_obj() rejects the core MakeADFun arguments", {
  for (name in c("func", "parameters", "map", "random", "silent")) {
    args <- stats::setNames(list(TRUE), name)
    expect_error(small_opal_object_with(args), "must not contain", info = name)
  }
})

for (name in c("intern", "integrate", "profile", "ADreport")) {
  test_that(paste0("opal_obj() rejects makeadfun_args$", name, " (unsupported)"), {
    args <- stats::setNames(list(TRUE), name)
    expect_error(small_opal_object_with(args),
                 paste0("cannot set ", name, ": opal does not support it"),
                 fixed = TRUE)
  })
}

test_that("unsupported names are listed together and opal_fit() applies the same check", {
  expect_error(small_opal_object_with(list(intern = TRUE, profile = "a")),
               "cannot set intern, profile: opal does not support them",
               fixed = TRUE)
  x <- opal_build(small_opal_object())
  obj <- opal_rtmb(x, fresh = TRUE)
  expect_error(
    opal_fit(data = x$data, obj = obj, opt = list(par = obj$par, objective = obj$fn(obj$par),
                                                   convergence = 0L),
             makeadfun_args = list(ADreport = TRUE)),
    "cannot set ADreport", fixed = TRUE)
})
