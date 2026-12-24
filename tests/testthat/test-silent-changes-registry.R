# The #379 messages with the form registry of #297 (rulings 30 and 41).

local_registered <- function(form, entry, env = parent.frame()) {
  forms <- .opal_forms
  forms$selectivity_length$forms[[form]] <- entry
  testthat::local_mocked_bindings(.opal_forms = forms, .package = "opal", .env = env)
}

# A two-slot form whose first slot the curve does not read, with an adapter code so
# that init_from() takes it.
toy_unused_first <- function() .opal_form_entry(
  "selectivity", code = 4L,
  engine = function(x, par) stats::plogis((x - par[2]) / 10),
  slots = .opal_form_slot_table(slot = c("spare", "mid"), kind = c("unused", "loc"),
                                estimate = c(FALSE, TRUE)))

test_that("without selectivity rows, the slots the fleet's form reads are named", {
  cfg <- spec379_config()
  fit <- spec379_build(cfg)$parameters
  none <- cfg
  none$parameters <- cfg$parameters[cfg$parameters$parameter != "selectivity", ]
  out <- spec379_capture(init_from(none, fit), "init_from_no_rows")
  expect_identical(out$n, 1L)
  # Two slots of each logistic fleet, not the six the engine holds.
  expect_match(out$text, "par_sel", fixed = TRUE)
  for (fleet in cfg$data$fleets$fleet) {
    expect_match(out$text, sprintf("'%s'", fleet), fixed = TRUE)
  }
  lost <- .opal_init_lost("par_sel", matrix(0, 3, 6),
                          list(index = rep(1:6, each = 3)), rep(TRUE, 18), cfg,
                          list(n_fishery = 3L, sel_quantity = rep("selectivity_length", 3),
                               sel_form = rep("logistic", 3)))
  expect_identical(which(lost), 1:6)
})

test_that("a registered two-slot form: slots are read one by one", {
  local_registered("toy_unused_first", toy_unused_first())
  lost <- .opal_init_lost("par_sel", matrix(0, 2, 6),
                          list(index = rep(1:6, each = 2)), rep(TRUE, 12), NULL,
                          list(n_fishery = 2L,
                               sel_quantity = c("selectivity_length", "selectivity_age"),
                               sel_form = c("toy_unused_first", "logistic")))
  # Fleet 1 reads slot 2 only; fleet 2 (age selectivity) slots 1 and 2.
  expect_identical(which(lost), c(2L, 3L, 4L))

  cfg <- spec379_config()
  fit <- spec379_build(cfg)$parameters
  fleet <- cfg$data$fleets$fleet[1]
  toy <- spec379_quiet(form(cfg, "selectivity_length", fleet, "toy_unused_first"))
  version <- toy$version_map$version[toy$version_map$quantity == "selectivity_length" &
                                       toy$version_map$target == fleet]
  p <- toy$parameters
  mine <- p$parameter == "selectivity" & p$quantity == "selectivity_length" &
    p$version %in% version
  expect_identical(p$index[mine], 1:2)
  short <- toy
  short$parameters <- p[!mine, ]
  out <- spec379_capture(init_from(short, fit), "init_from_no_rows")
  expect_identical(out$n, 1L)
  expect_match(out$text, sprintf("par_sel) of version '%s'", version), fixed = TRUE)

  # The default prior of the read slot moves and is named by the form's slot name.
  i <- which(mine & toy$parameters$index == 2L)
  expect_identical(toy$parameters$prior[i], "normal")
  said <- spec379_capture(
    parameter_values(toy, "selectivity", version = version, slot = "mid",
                     init = toy$parameters$init[i] + 5), "verb_prior_moved")
  expect_identical(said$n, 1L)
  expect_match(said$text, "slot 'mid'", fixed = TRUE)
  cfg2 <- spec379_run(said$restore, said$value)
  expect_identical(cfg2$parameters$prior_par1[i], toy$parameters$prior_par1[i])
})

test_that("age selectivity priors are named by the age slot names", {
  cfg <- spec379_config()
  for (fleet in cfg$data$fleets$fleet) {
    cfg <- spec379_quiet(form(cfg, "selectivity_length", fleet, "none"))
    cfg <- spec379_quiet(form(cfg, "selectivity_age", fleet, "logistic"))
  }
  p <- cfg$parameters
  i <- which(p$quantity == "selectivity_age" & p$parameter == "selectivity" & p$index == 1L)
  said <- spec379_capture(
    parameter_values(cfg, "selectivity", quantity = "selectivity_age", slot = "a50",
                     init = p$init[i][1] + 1), "verb_prior_moved")
  expect_identical(said$n, 1L)
  expect_match(said$text, "slot 'a50'", fixed = TRUE)
  expect_match(said$restore, "slot = \"a50\"", fixed = TRUE)
  expect_no_match(said$text, "l50", fixed = TRUE)
  expect_no_match(said$restore, "l50", fixed = TRUE)
  cfg2 <- spec379_run(said$restore, said$value)
  expect_identical(cfg2$parameters$prior_par1[i][1], p$prior_par1[i][1])
})
