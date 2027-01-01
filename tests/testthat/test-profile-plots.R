# The terms of a profile by component and by fleet, and the plots of them.

plots_profile <- local({
  kept <- list()
  # B0 of the small model with two fleets, two indices, and compositions.
  function(random = FALSE) {
    key <- as.character(random)
    if (is.null(kept[[key]])) {
      cfg <- names_two_indices()
      cfg$parameters$estimate <- cfg$parameters$parameter %in% c("B0", "catchability",
                                                                 "recruitment_deviation")
      cfg <- s301_lognormal(s301_lognormal(cfg, "B0", 800, 0.5), "catchability", 1, 2)
      if (random) cfg <- s301_random(cfg)
      fit <- s301_fit(cfg, newton_steps = if (random) 0L else 3L)
      at <- names_estimates(fit)$estimate[names_estimates(fit)$label == "B0"]
      kept[[key]] <<- s301_quiet(opal_profile(fit, "B0", at * c(0.8, 1, 1.3)))
    }
    kept[[key]]
  }
})
plots_lines <- function(p) {
  d <- p$data[is.finite(p$data$change), ]
  d[order(as.character(d$panel), d$line, d$value), ]
}
plots_error <- function(code) conditionMessage(expect_error(code, class = "opal_profile_plot"))

test_that("the parts of each component add up to it, and are those of other functions", {
  x <- plots_profile()
  r <- opal_derived(x, "profile")
  expect_named(r$fleets, c("value", "component", "target", "objective"))
  for (i in 1:3) {
    value <- r$table$value[i]
    parts <- r$fleets[r$fleets$value == value, ]
    whole <- r$components[r$components$value == value, ]
    sums <- tapply(parts$objective, parts$component, sum)
    expect_equal(as.vector(sums), whole$objective[match(names(sums), whole$component)], tolerance = 1e-10)
    # A component without parts here is 0, a penalty or a density of deviations.
    rest <- setdiff(whole$component, names(sums))
    expect_true(all(whole$objective[match(intersect(rest, c("index", "prior", "length_composition",
                                                           "weight_composition")),
                                          whole$component)] == 0))
    expect_equal(sum(whole$objective), r$table$objective[i], tolerance = 1e-10)
    # Each data set as opal_data_weights() has it, and the components as the report.
    w <- as.data.frame(opal_data_weights(r$fits[[i]]))
    w <- w[!is.na(w$target), ]
    data <- parts[parts$component != "prior", ]
    expect_identical(paste(data$component, data$target), paste(w$component, w$target))
    expect_equal(data$objective, w$nll, tolerance = 1e-12)
    expect_equal(stats::setNames(whole$objective, whole$component),
                 opal_report(r$fits[[i]])$objective_terms, tolerance = 1e-12)
    # The prior of B0 by hand: normal on the log, median 800, SD 0.5.
    expect_equal(parts$objective[parts$target == "B0"],
                 -stats::dnorm(log(value), log(800), 0.5, log = TRUE), tolerance = 1e-10)
  }
  expect_setequal(r$fleets$target[r$fleets$component == "index"], c("cpue", "survey"))
  expect_true(all(c("B0", "catchability", "selectivity") %in%
                    r$fleets$target[r$fleets$component == "prior"]))
  # In the help: the terms side by side.
  wide <- stats::xtabs(objective ~ value + component, r$components)
  expect_equal(as.vector(rowSums(wide)), r$table$objective, tolerance = 1e-10)
  # By internal name the same terms, at the values on that scale.
  internal <- opal_derived(x, "profile", names = "internal")
  expect_equal(internal$fleets$value, log(r$fleets$value), tolerance = 1e-12)
  expect_identical(internal$fleets[-1], r$fleets[-1])
})

test_that("the weights of data and priors are in the parts", {
  cfg <- plots_profile()$config
  cfg <- weights(cfg, "index", target = "cpue", lambda = 0.5)
  cfg <- weights(cfg, "prior", lambda = 0.25)
  k <- cfg$parameters$parameter == "B0"
  cfg$parameters$prior_lambda[k] <- 2
  fit <- s301_attach(cfg)
  terms <- .opal_profile_terms(fit)
  B0 <- cfg$parameters$init[k]
  by <- stats::setNames(terms$fleets$objective, terms$fleets$target)
  expect_equal(by[["B0"]], -0.25 * 2 * stats::dnorm(log(B0), log(800), 0.5, log = TRUE))
  sums <- tapply(terms$fleets$objective, terms$fleets$component, sum)
  expect_equal(as.vector(sums), as.vector(terms$terms[names(sums)]), tolerance = 1e-10)
  expect_identical(sum(terms$terms), sum(opal_report(fit)$objective_terms))
  # One that counts for nothing has no row.
  none <- .opal_profile_terms(s301_attach(weights(cfg, "prior", lambda = 0)))
  expect_false("prior" %in% none$fleets$component)
  one <- cfg
  one$parameters$prior_lambda[k] <- 0
  expect_false("B0" %in% .opal_profile_terms(s301_attach(one))$fleets$target)
})

test_that("a plot by component has the change from the lowest value of each line", {
  x <- plots_profile()
  r <- opal_derived(x, "profile")
  p <- plot_opal_profile(x, type = "components", min_fraction = 0)
  expect_s3_class(p, "ggplot")
  d <- plots_lines(p)
  total <- d[d$line == "Total", ]
  expect_equal(total$change, r$table$objective - min(r$table$objective), tolerance = 1e-10)
  expect_identical(unique(d$line[d$sum]), "Total")
  index <- r$components$objective[r$components$component == "index"]
  expect_equal(d$change[d$line == "Indices"], index - min(index), tolerance = 1e-10)
  expect_identical(p$labels$x, "B0")
  expect_match(p$labels$y, "negative log-likelihood")
  # At the estimate of the fit, in each form of the names.
  at <- function(p) p$layers[[1]]$data$xintercept
  estimate <- names_estimates(x)
  expect_equal(at(p), estimate$estimate[estimate$label == "B0"], tolerance = 1e-12)
  internal <- plot_opal_profile(x, names = "internal", type = "components")
  expect_equal(at(internal), x$fit$parameters$log_B0[[1]], tolerance = 1e-12)
  expect_identical(internal$labels$x, "log_B0")
  # A line that changes and is left out is named; one that does not change is not.
  some <- plot_opal_profile(x, type = "components", min_fraction = 0.5)
  largest <- tapply(d$objective, d$line, function(y) max(y) - min(y))
  expect_setequal(unique(some$data$line), names(largest)[largest >= 0.5 * max(largest)])
  caption <- gsub("\n", " ", some$labels$caption)
  for (word in .opal_component_words) {
    expect_identical(grepl(word, caption, fixed = TRUE),
                     word %in% names(largest)[largest < 0.5 * max(largest)], info = word)
  }
  expect_false("Weight compositions" %in% d$line)
  expect_no_match(p$labels$caption, "Left out")
  # The thick line is the total.
  widths <- function(p) {
    lines <- Filter(function(l) inherits(l$geom, "GeomLine"), p$layers)
    vapply(lines, function(l) l$aes_params$linewidth, 1)
  }
  expect_identical(unique(p$layers[[2]]$data$line), "Total")
  expect_gt(widths(p)[1], 1.5 * widths(p)[2])
  # The default plot has the change from the fit.
  expect_equal(plot_opal_profile(x)$data$delta, r$table$delta)
})

test_that("a plot by fleet has a panel for each component, with the sum of its lines", {
  x <- plots_profile()
  p <- plot_opal_profile(x, type = "fleets", min_fraction = 0)
  d <- plots_lines(p)
  r <- opal_derived(x, "profile")
  expect_setequal(as.character(d$panel),
                  unname(.opal_component_words[unique(r$fleets$component)]))
  indices <- d[d$panel == "Indices", ]
  expect_setequal(indices$line, c("Sum", "cpue", "survey"))
  parts <- r$fleets[r$fleets$component == "index", ]
  cpue <- parts$objective[parts$target == "cpue"]
  both <- as.vector(tapply(parts$objective, parts$value, sum))
  expect_equal(indices$change[indices$line == "cpue"], cpue - min(cpue), tolerance = 1e-10)
  expect_equal(indices$change[indices$line == "Sum"], both - min(both), tolerance = 1e-10)
  one <- plot_opal_profile(x, type = "fleets", component = "prior", min_fraction = 0)
  expect_identical(levels(one$data$panel), "Priors")
  expect_true(all(c("B0", "catchability") %in% one$data$line))
  internal <- plot_opal_profile(x, names = "internal", type = "fleets", component = "prior",
                                min_fraction = 0)
  expect_true(all(c("log_B0", "log_cpue_q") %in% internal$data$line))
  # A profile that was stored without the table gets it from its points.
  before <- x
  result <- x$derived$profile$result
  before <- .opal_store_derived(x, "profile", result[names(result) != "fleets"], "fit", list())
  expect_null(opal_derived(before, "profile")$fleets)
  expect_equal(plot_opal_profile(before, type = "fleets", min_fraction = 0)$data, p$data)
  # It is drawn.
  file <- withr::local_tempfile(fileext = ".png")
  for (type in c("components", "fleets")) {
    expect_no_warning(ggplot2::ggsave(file, plot_opal_profile(x, type = type), width = 7, height = 4,
                                      dpi = 50))
  }
})

test_that("fleets have their labels, and one label of two fleets stays two lines", {
  lines <- function(labels) {
    result <- list(table = data.frame(value = 1:2, error = NA))
    fleets <- data.frame(value = rep(1:2, each = 3), component = "length_composition",
                         target = c("a", "b", "c"), objective = c(1, 2, 3, 2, 4, 8))
    .opal_fleet_lines(result, fleets, "length_composition", labels, internal = FALSE)
  }
  out <- lines(c(a = "Longline", b = "Troll", c = "Net"))
  expect_setequal(out$line, c("Sum", "Longline", "Troll", "Net"))
  expect_identical(out$objective[out$sum], c(6, 14))
  # A fleet of that name is not the sum.
  out <- lines(c(a = "Sum", b = "Troll", c = "Net"))
  expect_setequal(out$line, c("Sum", "Sum (a)", "Troll", "Net"))
  expect_identical(out$objective[out$line == "Sum"], c(6, 14))
  x <- plots_profile()
  setup <- x$configuration$setup
  n <- length(setup$fleets)
  x$configuration$setup$fleet_labels <- rep("Same", n)
  expect_identical(.opal_profile_fleet_labels(x),
                   stats::setNames(sprintf("Same (%s)", setup$fleets), setup$fleets))
  x$configuration$setup$fleet_labels <- c(NA, paste("Fleet", seq_len(n)[-1]))
  expect_identical(unname(.opal_profile_fleet_labels(x)),
                   c(setup$fleets[1], paste("Fleet", seq_len(n)[-1])))
})

test_that("lines have the order of the fleets, and each can be told from the others", {
  labels <- c(a = "First", b = "Second", c = "Third")
  expect_identical(.opal_ordered_lines(c("cpue", "Third", "First", "B0"), labels),
                   c("cpue", "First", "Third", "B0"))
  for (n in c(1, 3, 6, 7, 12, 22, 30)) {
    lines <- paste("line", seq_len(n))
    looks <- .opal_line_looks(lines)
    expect_identical(anyDuplicated(looks$colour), 0L)
    expect_false(4 %in% looks$shape)
    if (n <= 6) next
    # Two lines with colours that are next to each other in the sequence, or next but one.
    at <- match(looks$colour, .opal_label_colours(lines))
    close <- which(abs(outer(at, at, "-")) %in% 1:2, arr.ind = FALSE)
    pair <- arrayInd(close, c(n, n))
    same <- looks$type[pair[, 1]] == looks$type[pair[, 2]] &
      looks$shape[pair[, 1]] == looks$shape[pair[, 2]]
    expect_false(any(same), info = paste(n, "lines"))
  }
})

test_that("the fraction is that of the panel, and a panel of small parts keeps its sum", {
  lines <- data.frame(panel = rep(c("A", "B"), c(9, 4)),
                      line = c(rep(c("Sum", "a", "b"), each = 3), rep(c("c", "d"), each = 2)),
                      point = c(rep(1:3, 3), 1, 2, 1, 2),
                      objective = c(0, 100, 200, 0, 50, 100, 0, 50, 100, 0, 1, 0, 0.005),
                      sum = rep(c(TRUE, FALSE), c(3, 10)))
  kept <- function(fraction) unique(.opal_profile_changes(lines, fraction)$lines$line)
  # `c` is small beside panel A and the largest of panel B.
  expect_identical(kept(0.01), c("Sum", "a", "b", "c"))
  expect_identical(.opal_profile_changes(lines, 0.01)$left_out$line, "d")
  expect_identical(kept(0.6), c("Sum", "c"))
  expect_identical(.opal_profile_changes(lines, 0.6)$left_out$line, c("a", "b", "d"))
  expect_identical(nrow(.opal_profile_changes(lines, 0)$left_out), 0L)
  # Fleets that cancel each other keep their flat sum; a panel without any change goes.
  lines$objective[1:9] <- c(10, 10, 10, 0, 5, 10, 10, 5, 0)
  lines$objective[10:13] <- 3
  expect_identical(kept(0.01), c("Sum", "a", "b"))
})

test_that("one fitted value is drawn as points, in each plot and without messages of ggplot2", {
  x <- plots_profile()
  result <- x$derived$profile$result
  first <- result$table$value[1]
  one <- result
  one$table <- one$table[1, ]
  one$components <- one$components[one$components$value == first, ]
  one$fleets <- one$fleets[one$fleets$value == first, ]
  gap <- one
  gap$table <- result$table[1:2, ]
  gap$table[2, c("objective", "delta")] <- NA
  gap$table$error[2] <- "no fit"
  file <- withr::local_tempfile(fileext = ".png")
  for (r in list(one, gap)) {
    y <- .opal_store_derived(x, "profile", r, "fit", list())
    for (type in c("total", "components", "fleets")) {
      p <- plot_opal_profile(y, type = type)
      expect_silent(ggplot2::ggsave(file, p, width = 5, height = 4, dpi = 50))
      if (type == "total") next
      expect_true(all(p$data$change[!is.na(p$data$change)] == 0))
      expect_match(p$labels$caption, "Nothing changes between the values", fixed = TRUE)
    }
  }
})

test_that("the vertical line is at the estimate of what was profiled", {
  x <- plots_profile()
  estimates <- names_estimates(x)
  label <- "recruitment_deviation[2003]"
  at <- estimates$estimate[estimates$label == label]
  y <- s301_quiet(opal_profile(x, label, at + c(-0.1, 0.1), name = "deviation"))
  line <- function(...) plot_opal_profile(y, "deviation", type = "components", ...)$layers[[1]]$data$xintercept
  expect_equal(line(), at, tolerance = 1e-12)
  expect_equal(line(names = "internal"), at, tolerance = 1e-12)
  expect_gt(abs(at - estimates$estimate[estimates$label == "recruitment_deviation[2002]"]), 1e-6)
})

test_that("a value that was not fitted is a gap, and a failed check a cross", {
  x <- plots_profile()
  result <- x$derived$profile$result
  value <- result$table$value
  drop <- function(d) d[d$value != value[2], ]
  result$table$objective[2] <- result$table$delta[2] <- NA
  result$table$error[2] <- "no fit"
  result$table$passes <- c(TRUE, FALSE, FALSE)
  result$components <- drop(result$components)
  result$fleets <- drop(result$fleets)
  y <- .opal_store_derived(x, "profile", result, "fit", list())
  for (type in c("components", "fleets")) {
    p <- plot_opal_profile(y, type = type, min_fraction = 0)
    id <- paste(p$data$panel, p$data$line)
    expect_true(all(table(id) == 3L))
    expect_true(all(is.na(p$data$change[p$data$value == value[2]])))
    expect_true(all(is.finite(p$data$change[p$data$value != value[2]])))
    # No line joins the two that were fitted: each group of the drawn layer is broken there.
    drawn <- ggplot2::layer_data(p, 2L)
    drawn <- drawn[order(drawn$PANEL, drawn$group, drawn$x), ]
    expect_true(all(is.na(drawn$y[seq(2, nrow(drawn), by = 3)])))
    crosses <- ggplot2::layer_data(p, 5L)
    expect_identical(unique(crosses$shape), 4)
    expect_identical(unique(crosses$x), value[3])
    points <- ggplot2::layer_data(p, 4L)
    expect_identical(unique(points$x), value[1])
    expect_false(4 %in% points$shape)
    expect_match(gsub("\n", " ", p$labels$caption), "Crosses: points that did not pass the checks.")
    expect_no_match(plot_opal_profile(x, type = type)$labels$caption, "Crosses")
  }
  result$table$objective <- result$table$delta <- NA_real_
  result$table$error <- "no fit"
  result["components"] <- result["fleets"] <- list(NULL)
  none <- .opal_store_derived(x, "profile", result, "fit", list())
  expect_identical(plot_opal_profile(none, type = "components")$labels$subtitle,
                   "No value could be fitted.")
  expect_identical(plot_opal_profile(none, type = "fleets")$labels$subtitle,
                   "No value could be fitted.")
})

test_that("lines join the points in each plot, or not", {
  x <- plots_profile()
  geoms <- function(...) {
    vapply(plot_opal_profile(x, ...)$layers, function(l) class(l$geom)[1], "")
  }
  for (type in c("total", "components", "fleets")) {
    expect_true("GeomLine" %in% geoms(type = type))
    expect_false("GeomLine" %in% geoms(type = type, line = FALSE))
    expect_true(all(c("GeomPoint") %in% geoms(type = type, line = FALSE)))
  }
  # One line, also through a point that did not pass, and broken at a value that was not fitted.
  result <- x$derived$profile$result
  result$table <- result$table[c(1, 2, 3, 3), ]
  result$table$value <- c(4, 1, 2, 3)
  result$table$delta <- c(3, 2, NA, 1)
  result$table$passes <- c(TRUE, FALSE, FALSE, TRUE)
  y <- .opal_store_derived(x, "profile", result, "fit", list())
  p <- plot_opal_profile(y)
  drawn <- ggplot2::layer_data(p, 2L)
  expect_equal(drawn$x, 1:4)
  expect_equal(drawn$y, c(2, NA, 1, 3))
  expect_identical(length(unique(drawn$group)), 1L)
  expect_error(plot_opal_profile(x, line = NA), "TRUE or FALSE", class = "opal_profile_plot")
  expect_match(plot_opal_profile(x, type = "fleets")$labels$caption, "its own axis")
  expect_no_match(plot_opal_profile(x, type = "components")$labels$caption, "its own axis")
})

test_that("with random effects the plot says what the components leave", {
  x <- plots_profile(random = TRUE)
  r <- opal_derived(x, "profile")
  p <- plot_opal_profile(x, type = "components", min_fraction = 0)
  d <- p$data
  rest <- d$objective[d$line == "Integration of random effects"]
  expect_length(rest, 3L)
  expect_equal(rest + as.vector(tapply(r$components$objective, r$components$value, sum)),
               r$table$objective, tolerance = 1e-10)
  expect_false("Integration of random effects" %in%
                 plot_opal_profile(plots_profile(), type = "components", min_fraction = 0)$data$line)
})

test_that("0.2.0's engine has the plot by component, and wrong arguments are said", {
  fit <- s301_fit(s301_object(profile_config(), engine = "0.2.0"))
  at <- fit$fit$parameters$log_B0[[1]]
  old <- s301_quiet(opal_profile(fit, "log_B0", at + c(-0.2, 0, 0.3)))
  p <- plot_opal_profile(old, type = "components", min_fraction = 0)
  expect_true(all(c("Total", "Indices", "Recruitment deviations") %in% p$data$line))
  expect_equal(p$layers[[1]]$data$xintercept, at)
  expect_identical(p$labels$x, "log_B0[1]")
  expect_match(plots_error(plot_opal_profile(old, type = "fleets")), "use type = \"components\"",
               fixed = TRUE)
  x <- plots_profile()
  expect_match(plots_error(plot_opal_profile(x, type = "components", component = "index")),
               "is for type = \"fleets\"", fixed = TRUE)
  for (wrong in list("indices", 1, character(), NA_character_)) {
    expect_match(plots_error(plot_opal_profile(x, type = "fleets", component = wrong)),
                 "one or more of \"index\"", fixed = TRUE)
  }
  for (wrong in list(-0.1, 1, NA_real_, "a", c(0.1, 0.2))) {
    expect_match(plots_error(plot_opal_profile(x, min_fraction = wrong)), "from 0 to below 1",
                 fixed = TRUE)
  }
  expect_match(plots_error(.opal_profile_panels("weight_composition", data.frame(component = "index"))),
               "no term of \"weight_composition\". It has \"index\"", fixed = TRUE)
  expect_match(plots_error(.opal_profile_panels(NULL, NULL)), "nothing to show by fleet", fixed = TRUE)
})
