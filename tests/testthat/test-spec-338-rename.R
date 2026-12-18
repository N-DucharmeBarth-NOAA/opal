# Spec tests (#338 B): "dirichlet_multinomial_saturating" becomes
# "dirichlet_multinomial_linear". From the brief and the accepted design only.

opaka_cfg <- function() spec338_memo("rename_cfg", setup_legacy_config("opakapaka"))

with_distribution <- function(value) {
  cfg <- opaka_cfg()
  j <- which(cfg$likelihood$component == "length_composition")
  cfg$likelihood$distribution[j] <- value
  cfg
}

test_that("B: the linear form is reserved, with the same reservation error and its new name", {
  e <- setup_error(with_distribution("dirichlet_multinomial_linear"))
  expect_s3_class(e, "opal_setup_errors")
  expect_s3_class(e, "opal_stage_distribution")
  expect_match(conditionMessage(e), "dirichlet_multinomial_linear", fixed = TRUE)
  expect_match(conditionMessage(e), "not scheduled", fixed = TRUE)
  expect_match(conditionMessage(e), "composition likelihood options", fixed = TRUE)
})

test_that("B: the old name is no longer reserved: an unknown distribution", {
  e <- setup_error(with_distribution("dirichlet_multinomial_saturating"))
  expect_s3_class(e, "opal_setup_option")
  expect_false(inherits(e, "opal_stage_distribution"))
  expect_match(conditionMessage(e), "dirichlet_multinomial_saturating", fixed = TRUE)
})

test_that("B: the supported distributions set up (valid input next to the rule)", {
  for (value in c("multinomial", "dirichlet", "dirichlet_multinomial")) {
    expect_s3_class(setup_quiet(with_distribution(value)), "opal_setup")
  }
})

test_that("B: weights() accepts neither reserved spelling and still offers the three engine forms", {
  cfg <- opaka_cfg()
  for (value in c("dirichlet_multinomial_linear", "dirichlet_multinomial_saturating")) {
    err <- tryCatch(weights(cfg, "length_composition", distribution = value), error = identity)
    expect_s3_class(err, "opal_verb_option")
    expect_match(conditionMessage(err), "\"dirichlet_multinomial\"", fixed = TRUE)
  }
  for (value in c("multinomial", "dirichlet", "dirichlet_multinomial")) {
    expect_s3_class(weights(cfg, "length_composition", distribution = value), "opal_config")
  }
})

test_that("B: the reservation is raised once per setup, whatever the rows (all composition rows set)", {
  cfg <- opaka_cfg()
  j <- which(cfg$likelihood$component %in% c("length_composition", "weight_composition"))
  cfg$likelihood$distribution[j] <- "dirichlet_multinomial_linear"
  e <- setup_error(cfg)
  expect_s3_class(e, "opal_stage_distribution")
  cfg$likelihood$distribution[j] <- "dirichlet_multinomial"
  expect_s3_class(setup_quiet(cfg), "opal_setup")
})

test_that("B: the old name is gone from the code, documentation and specification", {
  for (path in list(c("man", "weights.opal_config.Rd"), c("dev", "CONFIG-SPEC.md"))) {
    expect_false(grepl("dirichlet_multinomial_saturating", spec338_read(path[1L], path[2L]),
                       fixed = TRUE), info = path[2L])
  }
  r_files <- list.files(file.path(spec338_root(), "R"), full.names = TRUE)
  for (f in r_files) {
    expect_false(any(grepl("dirichlet_multinomial_saturating", readLines(f, warn = FALSE),
                           fixed = TRUE)), info = basename(f))
  }
})

test_that("B: CONFIG-SPEC reserves the linear form (CompError 1) and calls dirichlet_multinomial the saturating one (CompError 2)", {
  spec <- gsub("\\s+", " ", spec338_read("dev", "CONFIG-SPEC.md"))
  expect_match(spec, "`\"dirichlet_multinomial_linear\"` (SS3 CompError 1, `stage_distribution`",
               fixed = TRUE)
  expect_match(spec, "| `stage_distribution` * | the composition distribution `\"dirichlet_multinomial_linear\"`",
               fixed = TRUE)
  expect_match(spec, "CompError 2", fixed = TRUE)
  expect_match(spec, "saturating", fixed = TRUE)
  # The default form is not called linear any more.
  expect_false(grepl("\"dirichlet_multinomial\"` (0.2.0's linear form", spec, fixed = TRUE))
})

test_that("B: ?weights documents dirichlet_multinomial as the saturating form (CompError 2)", {
  rd <- gsub("\\s+", " ", spec338_read("man", "weights.opal_config.Rd"))
  expect_match(rd, "saturating", fixed = TRUE)
  expect_match(rd, "CompError 2", fixed = TRUE)
  expect_false(grepl("dirichlet_multinomial\"[^.]{0,60} linear form", rd))
})

test_that("B: the default-likelihood message does not call dirichlet_multinomial linear", {
  dat <- opal_data(
    catch = data.frame(fleet = "longline", year = 2001:2003, value = c(120, 135, 110), units = "t"),
    compositions = data.frame(fleet = "longline", type = "length", year = 2002,
                              bin_lower = c(50, 60, 70), bin_upper = c(60, 70, 80),
                              count = c(5, 12, 4)))
  messages <- character()
  withCallingHandlers(
    opal_config(dat, dt = 1, catch_method = "harvest_rate"),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
  text <- grep("Dirichlet-multinomial", messages, value = TRUE)
  expect_gte(length(text), 1L)
  expect_false(any(grepl("linear", text, fixed = TRUE)))
  expect_match(text, "n (1 + theta) / (n + theta)", fixed = TRUE, all = FALSE)
})
