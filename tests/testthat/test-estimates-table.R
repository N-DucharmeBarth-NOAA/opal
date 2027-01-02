# The complete parameter table, opal_estimates() with start, bounds, gradient, fixed parameters
# and the choice of rows (#398). The counterparts of the tests of get_par_table() are here too.

# A fit on either engine at the start plus `shift`, with fixed, shared and random elements.
table_fit <- function(cfg, engine = "0.2.0", shift = numeric()) {
  spec348_attach(s301_object(cfg, engine = engine), shift)
}

# The groups of one vector by the engine's map: a list of places for each estimate, and the fixed.
table_groups <- function(fit) {
  lapply(stats::setNames(names(fit$parameters), names(fit$parameters)), function(block) {
    n <- length(fit$parameters[[block]])
    map <- fit$map[[block]]
    level <- if (is.null(map)) seq_len(n) else as.integer(factor(map))
    list(first = which(!is.na(level) & !duplicated(level)), fixed = which(is.na(level)),
         shared = sum(!is.na(level) & duplicated(level)))
  })
}

expect_every_element_once <- function(fit) {
  e <- as.data.frame(opal_estimates(fit, sdreport = FALSE, fixed = TRUE))
  groups <- table_groups(fit)
  for (block in names(groups)) {
    d <- e[e$internal == block, ]
    expect_setequal(d$place[d$status != "fixed"], groups[[block]]$first)
    expect_setequal(d$place[d$status == "fixed"], groups[[block]]$fixed)
    expect_identical(anyDuplicated(d$place), 0L, info = block)
  }
  expect_identical(sum(vapply(groups, function(g) g$shared, 1L)) + nrow(e),
                   sum(lengths(fit$parameters)))
  expect_identical(anyDuplicated(e$label), 0L)
  e
}

shared_config <- function() {
  cfg <- spec348_rich_config()
  p <- cfg$parameters
  cfg$parameters$share[p$parameter == "initial_f"] <- "one_f"
  cfg
}

test_that("with fixed = TRUE every element of the parameters is in the table once", {
  cfg <- shared_config()
  e <- expect_every_element_once(table_fit(cfg))
  expect_true(all(c("estimated", "fixed") %in% e$status))
  # The three fleets share one initial F: one row, which names the other two.
  f <- e[e$parameter %in% "initial_f", ]
  expect_identical(nrow(f), 1L)
  expect_match(f$shared, "PS 'big'")
  plain <- spec348_config()
  expect_every_element_once(table_fit(plain, "event_walk"))
  # Also with random effects, and for a fit without a configuration.
  plain$parameters$random[plain$parameters$parameter == "recruitment_deviation"] <- TRUE
  e <- expect_every_element_once(table_fit(plain, "event_walk"))
  expect_identical(sum(e$status == "random"), 16L)
  old <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  e <- expect_every_element_once(old)
  expect_true(all(is.na(e$parameter)))
  expect_true(all(c("log_h", "par_sel (place 2)") %in% e$label[e$status == "fixed"]))
})

test_that("fixed elements with one label are numbered, an estimate keeps its label", {
  # A catchability for each season gives the engine of 0.2.0 several creeps of one index.
  cfg <- spec348_quiet(vary(spec348_config(), "catchability", "2", by_seasons()))
  e <- opal_estimates(table_fit(cfg), sdreport = FALSE, fixed = TRUE)
  expect_identical(anyDuplicated(e$label), 0L)
  creep <- e$label[e$parameter %in% "index_creep" & e$target == "2"]
  expect_match(creep, "index_creep \\([1-9]\\)$")
  # Estimated for the second of them only.
  x <- s301_object(cfg, engine = "0.2.0")
  two <- which(x$configuration$setup$index_names == "2")
  map <- x$map
  map$cpue_creep <- factor(ifelse(seq_along(x$parameters$cpue_creep) == two[2], 1, NA))
  n <- length(x$bounds$lower) + 1L
  x <- s301_quiet(opal_build(opal_update(
    x, map = map, bounds = list(lower = rep(-Inf, n), upper = rep(Inf, n)))))
  one <- spec348_attach(x)
  plain <- opal_estimates(one, sdreport = FALSE)
  e <- opal_estimates(one, sdreport = FALSE, fixed = TRUE)
  expect_identical(plain$label, e$label[e$status != "fixed"])
  expect_true("2:index_creep" %in% plain$label)
  creep <- e$label[e$parameter %in% "index_creep" & e$target == "2"]
  expect_identical(creep, paste0("2:index_creep", c(" (1)", "", " (3)", " (4)")))
})

test_that("start, bounds and gradient are the engine's, in the units of the table", {
  old <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  sdr <- spec348_sdreport(old)
  e <- opal_estimates(old, sdreport = sdr)
  expect_equal(e$lower, unname(old$bounds$lower))
  expect_equal(e$upper, unname(old$bounds$upper))
  expect_equal(e$gradient, as.vector(sdr$gradient.fixed))

  fit <- table_fit(s301_config(estimate = c("B0", "recruitment_deviation")), "event_walk",
                   c(log_B0 = 0.1))
  gradient <- as.vector(opal_rtmb(fit, fresh = TRUE)$gr(fit$fit$opt$par))
  fit <- s301_quiet(opal_check(fit))
  e <- opal_estimates(fit, sdreport = FALSE, fixed = TRUE)
  B0 <- e[e$label == "B0", ]
  expect_equal(unlist(B0[c("start", "lower", "upper")], use.names = FALSE), c(660, 1, 1e6))
  expect_equal(B0$estimate, 660 * exp(0.1))
  s <- e[e$status != "fixed", ]
  expect_equal(s$gradient, gradient[match(s$engine_name, spec348_names(fit$fit$opt$par))],
               tolerance = 1e-6)
  expect_identical(s$gradient_ok, abs(s$gradient) <= 1e-3)
  expect_true(any(!s$gradient_ok))
  fixed <- e[e$status == "fixed", ]
  expect_true(all(is.na(c(fixed$se, fixed$gradient, fixed$lower, fixed$upper, fixed$gradient_ok))))
  expect_equal(fixed$start, fixed$estimate)
  h <- fixed[fixed$parameter == "steepness", ]
  expect_equal(h$estimate, 0.75)
  expect_equal(fixed$estimate[fixed$label == "cpue:catchability"], 1)
})

test_that("start is where the fit began", {
  x <- s301_object(s301_config(estimate = c("B0", "catchability")))
  start_of <- function(fit) opal_estimates(fit, sdreport = FALSE)$start
  expect_equal(start_of(s301_fit(x)), c(660, 1))
  p <- opal_rtmb(s301_quiet(opal_build(x)))$par
  moved <- s301_quiet(opal_fit(x, start = p + c(0.5, 0.2)))
  expect_equal(start_of(moved), c(660 * exp(0.5), exp(0.2)))
  # A fitted object goes on from its optimum.
  again <- s301_quiet(opal_fit(moved))
  expect_equal(start_of(again), opal_estimates(moved, sdreport = FALSE)$estimate)
})

test_that("bounds and gradient go to their estimates by name", {
  # The deviations are random effects, so that the rows are not in the order of opt$par.
  cfg <- s301_random(s301_config(estimate = c("B0", "catchability", "recruitment_deviation"),
                                 rec_lambda = 1))
  fit <- table_fit(cfg, "event_walk", c(log_B0 = 0.1))
  par <- fit$fit$opt$par
  e <- .opal_estimates_complete(as.data.frame(opal_estimates(fit, sdreport = FALSE))[1:20], NULL, fit,
                                .opal_estimates_context(NULL, fit), c(3, 7), FALSE)
  expect_identical(names(par), c("log_B0", "log_cpue_q"))
  expect_false(identical(which(e$status == "estimated"), 1:2))
  expect_equal(e$gradient[match(c("log_B0", "log_cpue_q"), e$internal)], c(3, 7))
  expect_true(all(is.na(e$gradient[e$status == "random"])))
  expect_equal(e$upper[match(c("log_B0", "log_cpue_q"), e$internal)], exp(unname(fit$bounds$upper)))
})

test_that("each option takes out its own rows and says how many", {
  cfg <- spec348_config()
  count <- function(fit, ...) nrow(opal_estimates(fit, sdreport = FALSE, ...))
  fit <- table_fit(cfg, "event_walk")
  n <- count(fit)
  e <- opal_estimates(fit, sdreport = FALSE, deviations = FALSE)
  expect_identical(nrow(e), n - 16L)
  expect_false(any(grepl("deviation", e$parameter)))
  expect_output(print(e), "Left out: 16 deviations")
  # They are estimates here, not random effects.
  expect_identical(count(fit, random = FALSE), n)
  expect_output(print(opal_estimates(fit, sdreport = FALSE)), "recruitment_deviation")

  cfg$parameters$random[cfg$parameters$parameter == "recruitment_deviation"] <- TRUE
  fit <- table_fit(cfg, "event_walk")
  expect_identical(count(fit), n)
  expect_identical(count(fit, random = FALSE), n - 16L)
  expect_identical(count(fit, deviations = FALSE), n - 16L)
  # Without a configuration the engine's names tell them.
  old <- suppressWarnings(opal_read(system.file("extdata", "opaka_quickstart_fit.rds",
                                                package = "opal")))
  e <- opal_estimates(old, sdreport = FALSE, deviations = FALSE)
  expect_identical(sort(e$engine_name),
                   sort(grep("rdev", spec348_names(old$fit$opt$par), value = TRUE, invert = TRUE)))
  for (argument in c("fixed", "deviations", "random")) {
    expect_error(do.call(opal_estimates, c(list(fit, sdreport = FALSE),
                                           stats::setNames(list(NA), argument))),
                 argument, class = "opal_estimates_argument")
  }
})

test_that("one-sided bounds, estimates at a bound and large gradients are told apart", {
  # Three years' deviations: at the lower bound, at the upper one, and between them.
  cfg <- s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)
  fit <- table_fit(cfg, "event_walk")
  names <- spec348_names(fit$fit$opt$par)
  i <- match(c("rdev_est[1]", "rdev_est[2]", "rdev_est[3]"), names)
  # A gradient of our own, so that every case is there: out of the bound, into the model, and none.
  table <- opal_estimates(fit, sdreport = FALSE)
  fit$bounds$lower[] <- -Inf
  fit$bounds$upper[] <- Inf
  value <- unname(fit$fit$opt$par[i])
  fit$bounds$lower[i[1]] <- value[1]
  fit$bounds$upper[i[2]] <- value[2]
  gradient <- rep(0, length(names))
  gradient[i] <- c(5, 5, 5)
  complete <- .opal_estimates_complete(
    as.data.frame(table)[1:20], NULL, fit, .opal_estimates_context(NULL, fit), gradient, FALSE)
  d <- complete[match(names[i], complete$engine_name), ]
  expect_equal(d$lower, c(value[1], -Inf, -Inf))
  expect_equal(d$upper, c(Inf, value[2], Inf))
  # Held at its lower bound; at its upper one but pushed back into the model; not at a bound.
  expect_identical(d$gradient_ok, c(TRUE, FALSE, FALSE))
  expect_true(all(complete$gradient_ok[!complete$engine_name %in% names[i]]))
})

test_that("a printed table is short, and hides no estimate that needs a look", {
  cfg <- s301_config(catch = rep(20, 30), value = rep(1, 5), sd = rep(0.2, 5),
                     estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)
  fit <- table_fit(cfg, "event_walk")
  e <- opal_estimates(fit, sdreport = FALSE)
  e$at_bound <- FALSE
  e$gradient_ok <- TRUE
  text <- utils::capture.output(print(e))
  expect_match(text, "... 25 more", fixed = TRUE, all = FALSE)
  expect_lt(length(text), 10L)
  expect_length(utils::capture.output(print(e, all = TRUE)), nrow(e) + 1L)
  k <- which(e$year == 2015 & e$parameter == "recruitment_deviation")
  e$at_bound[k] <- TRUE
  text <- utils::capture.output(print(e))
  expect_match(text, "recruitment_deviation\\[2015\\].*AT A BOUND", all = FALSE)
  expect_match(text, "... 24 more", fixed = TRUE, all = FALSE)
  # Left out, it is named.
  text <- utils::capture.output(print(.opal_estimates_choose(as.data.frame(e), FALSE, TRUE)))
  expect_match(text, "Left out: 30 deviations, of which .*recruitment_deviation\\[2015\\]", all = FALSE)
  # Rows or columns of it are a plain data frame, without that line.
  expect_identical(class(e[1:2, ]), "data.frame")
  expect_identical(class(e[c("label", "se")]), "data.frame")
  expect_null(attr(e[1:2, ], "left_out"))
})
