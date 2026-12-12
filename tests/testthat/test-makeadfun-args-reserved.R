# makeadfun_args: core arguments are set by opal; intern, integrate, profile
# and ADreport are unsupported.

small_opal_object_with <- function(makeadfun_args) {
  x <- small_opal_object()
  opal_obj(x$data, x$parameters, x$map, makeadfun_args = makeadfun_args)
}

test_that("opal_obj() rejects the core MakeADFun arguments", {
  for (name in c("func", "parameters", "map", "random", "silent")) {
    args <- stats::setNames(list(TRUE), name)
    expect_error(small_opal_object_with(args), paste0("must not contain: ", name),
                 fixed = TRUE, info = name)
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

test_that("abbreviated names are checked as MakeADFun would match them", {
  expect_error(small_opal_object_with(list(prof = "a")),
               "cannot set prof (profile)", fixed = TRUE)
  expect_error(small_opal_object_with(list(integ = TRUE)),
               "cannot set integ (integrate)", fixed = TRUE)
  expect_error(small_opal_object_with(list(ADrep = TRUE)),
               "cannot set ADrep (ADreport)", fixed = TRUE)
  expect_error(small_opal_object_with(list(par = list())),
               "must not contain: par (parameters)", fixed = TRUE)
  expect_error(small_opal_object_with(list(sil = FALSE)),
               "must not contain: sil (silent)", fixed = TRUE)
  expect_error(small_opal_object_with(list(int = TRUE)),
               "ambiguous name `int`", fixed = TRUE)
  # Other arguments, in full or abbreviated, pass.
  expect_s3_class(small_opal_object_with(list(ridge.correct = FALSE)), "opal_obj")
})

test_that("harmless default values of unsupported arguments stay valid", {
  x <- small_opal_object_with(list(intern = FALSE, integrate = NULL,
                                   profile = NULL, ADreport = FALSE))
  expect_s3_class(x, "opal_obj")
  expect_no_error(validate_opal_obj(x))
  expect_s3_class(opal_build(x), "opal_obj")
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file), add = TRUE)
  opal_save(x, file)
  expect_s3_class(opal_read(file), "opal_obj")
  # Non-default values are still rejected.
  expect_error(small_opal_object_with(list(intern = TRUE)), "cannot set intern")
  expect_error(small_opal_object_with(list(ADreport = TRUE)), "cannot set ADreport")
})
