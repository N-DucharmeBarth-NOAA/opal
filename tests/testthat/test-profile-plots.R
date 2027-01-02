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
  expect_identical(internal$fleets[c("component", "objective")], r$fleets[c("component", "objective")])
  # A name and its number belong together, also in the priors.
  prior <- r$fleets$component == "prior"
  expect_identical(internal$fleets$target[!prior], r$fleets$target[!prior])
  expect_identical(r$fleets$target[prior][1:2], c("B0", "catchability"))
  expect_identical(internal$fleets$target[prior][1:2], c("log_B0", "log_cpue_q"))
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
  for (component in c("index", "length_composition")) {
    off <- .opal_profile_terms(s301_attach(weights(cfg, component, lambda = 0)))
    expect_false(component %in% off$fleets$component)
    expect_true(setdiff(c("index", "length_composition"), component) %in% off$fleets$component)
  }
  # Of two indices, the one with a weight.
  off <- .opal_profile_terms(s301_attach(weights(cfg, "index", target = "cpue", lambda = 0)))
  expect_identical(off$fleets$target[off$fleets$component == "index"], "survey")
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
  # Short, so that it is whole in a small plot; the caption says what it is.
  expect_identical(p$labels$y, "Change in objective")
  expect_match(p$labels$caption, "negative log-likelihood with the priors and penalties")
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
  largest <- largest[names(largest) != "Total"]
  expect_setequal(unique(some$data$line), c("Total", names(largest)[largest >= 0.5 * max(largest)]))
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
    .opal_fleet_lines(result, fleets, "length_composition", labels)
  }
  out <- lines(c(a = "Longline", b = "Troll", c = "Net"))
  expect_setequal(out$line, c("Sum", "Longline", "Troll", "Net"))
  expect_identical(out$objective[out$sum], c(6, 14))
  # A fleet of that name is not the sum.
  out <- lines(c(a = "Sum", b = "Troll", c = "Net"))
  expect_setequal(out$line, c("Sum", "Sum (a)", "Troll", "Net"))
  expect_identical(out$objective[out$line == "Sum"], c(6, 14))
  cfg <- plots_profile()$config
  ids <- cfg$data$fleets$fleet
  cfg$data$fleets$label <- rep("Same", length(ids))
  expect_identical(.opal_profile_fleet_labels(s301_object(cfg)),
                   stats::setNames(sprintf("Same (%s)", ids), ids))
  cfg$data$fleets$label <- paste("Fleet", seq_along(ids))
  expect_identical(unname(.opal_profile_fleet_labels(s301_object(cfg))),
                   paste("Fleet", seq_along(ids)))
})

test_that("lines have the order of the fleets, and each can be told from the others", {
  labels <- c(a = "First", b = "Second", c = "Third")
  expect_identical(.opal_ordered_lines(c("cpue", "Third", "First", "B0"), labels),
                   c("cpue", "First", "Third", "B0"))
  for (n in c(1:6, 7:50)) {
    lines <- paste("line", seq_len(n))
    looks <- .opal_line_looks(lines)
    expect_identical(anyDuplicated(looks$colour), 0L)
    expect_false(4 %in% looks$shape)
    if (n <= 6) next
    at <- match(looks$colour, .opal_label_colours(lines))
    expect_identical(sort(at), seq_len(n))
    # Lines that follow each other have distant colours.
    expect_gt(min(abs(diff(at))), 1)
    # Three places or less apart in the sequence: another type, and another point for a plot
    # without lines.
    close <- which(abs(outer(at, at, "-")) %in% 1:3)
    pair <- arrayInd(close, c(n, n))
    expect_false(any(looks$type[pair[, 1]] == looks$type[pair[, 2]]), info = paste(n, "lines"))
    expect_false(any(looks$shape[pair[, 1]] == looks$shape[pair[, 2]]), info = paste(n, "lines"))
  }
  expect_identical(anyDuplicated(.opal_line_looks(1:6)[c("type", "shape")]), 0L)
})

test_that("a plot has the fleets in the order of the configuration", {
  # The first fleet is left out of the length compositions, and is in the next panel.
  x <- plots_profile()
  result <- x$derived$profile$result
  value <- result$table$value
  part <- function(component, target, change) {
    data.frame(value = value, component = component, target = target, objective = change * 0:2)
  }
  fleets <- x$config$data$fleets$fleet[1:2]
  one <- rbind(part("length_composition", fleets[1], 0.001), part("length_composition", fleets[2], 1),
               part("weight_composition", fleets[1], 1), part("weight_composition", fleets[2], 1))
  result$fleets <- one[order(match(one$value, value)), ]
  y <- .opal_store_derived(x, "profile", result, "fit", list())
  p <- plot_opal_profile(y, type = "fleets")
  expect_identical(unique(p$data$line[!p$data$sum]), fleets[2:1])
  expect_identical(p$scales$get_scales("colour")$limits, c("Sum", fleets))
  expect_match(gsub("\n", " ", p$labels$caption), sprintf("%s (length compositions)", fleets[1]),
               fixed = TRUE)
})

test_that("the fraction is that of the largest single line of the panel", {
  lines <- data.frame(panel = rep(c("A", "B"), c(12, 6)),
                      line = c(rep(c("Sum", "a", "b", "fixed"), each = 3), rep(c("Sum", "c", "d"), each = 2)),
                      point = c(rep(1:3, 4), rep(1:2, 3)),
                      objective = c(0, 100, 200, 0, 50, 100, 0, 50, 100, 7, 7, 7, 0, 1.005, 0, 1, 0, 0.005),
                      sum = rep(c(TRUE, FALSE, TRUE, FALSE), c(3, 9, 2, 4)))
  kept <- function(fraction) {
    d <- .opal_profile_changes(lines, fraction)$lines
    unique(paste(d$panel, d$line))
  }
  left <- function(fraction) .opal_profile_changes(lines, fraction)$left_out$line
  # `c` is small beside panel A and the largest of panel B; `fixed` goes without a word.
  expect_identical(kept(0.01), c("A Sum", "A a", "A b", "B Sum", "B c"))
  expect_identical(left(0.01), "d")
  # Two equal halves of a sum: each is the largest line.
  expect_identical(kept(0.9), kept(0.01))
  expect_identical(left(0), character())
  # A sum beside its only line that changes says nothing more.
  lines$objective[lines$line == "d"] <- 3
  expect_identical(kept(0), c("A Sum", "A a", "A b", "B c"))
  # Fleets that cancel each other keep their flat sum; a panel without any change goes.
  lines$objective[1:9] <- c(10, 10, 10, 0, 5, 10, 10, 5, 0)
  lines$objective[13:18] <- 3
  expect_identical(kept(0.01), c("A Sum", "A a", "A b"))
  # Nothing changes at all: the sums.
  lines$objective <- 3
  expect_identical(kept(0.01), c("A Sum", "B Sum"))
  # By component the total stays beside one line.
  one <- data.frame(panel = "", line = rep(c("Total", "Priors"), each = 2), point = 1:2,
                    objective = c(5, 6, 1, 2), sum = rep(c(TRUE, FALSE), each = 2))
  expect_identical(unique(.opal_profile_changes(one, 0.01)$lines$line), c("Total", "Priors"))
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
      expect_match(p$labels$caption, "Only one value was fitted", fixed = TRUE)
      # No component that the model does not have.
      expect_false("Weight compositions" %in% p$data$line)
    }
  }
})

test_that("the vertical line is at the estimate of what was profiled, on the scale of the names", {
  x <- plots_profile()
  estimates <- names_estimates(x)
  # The second of its vector, and on the log scale there.
  label <- "survey:catchability"
  at <- estimates$estimate[estimates$label == label]
  y <- s301_quiet(opal_profile(x, label, at * c(0.9, 1.1), name = "q"))
  line <- function(...) {
    layers <- plot_opal_profile(y, "q", ...)$layers
    Filter(function(l) inherits(l$geom, "GeomVline"), layers)[[1]]$data$xintercept
  }
  for (type in c("total", "components", "fleets")) {
    expect_equal(line(type = type), at, tolerance = 1e-12)
    expect_equal(line(type = type, names = "internal"), x$fit$parameters$log_cpue_q[[2]],
                 tolerance = 1e-12)
  }
  expect_gt(abs(diff(x$fit$parameters$log_cpue_q)), 0.1)
  expect_gt(abs(at - log(at)), 0.1)
})

test_that("numbers of the axis are readable, small and large", {
  expect_identical(.opal_axis_numbers(c(NA, 1e6, 2500000)), c(NA, "1,000,000", "2,500,000"))
  expect_identical(.opal_axis_numbers(c(1.1e-8, 1.2e-8)), c("1.1e-08", "1.2e-08"))
  expect_identical(.opal_axis_numbers(c(-0.5, 0, 0.5)), c("-0.5", "0.0", "0.5"))
  expect_identical(.opal_axis_numbers(c(900, 1000)), c("900", "1,000"))
  # The plot has them.
  for (type in c("total", "components", "fleets")) {
    labels <- plot_opal_profile(plots_profile(), type = type)$scales$get_scales("x")$labels
    expect_identical(labels(c(1.1e-8, 1.2e-8)), c("1.1e-08", "1.2e-08"))
    expect_identical(labels(c(0, 2e6)), c("0", "2,000,000"))
  }
})

test_that("a table that a profile does not have stays away, by either name", {
  # No index, composition or prior that counts.
  cfg <- s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1)
  cfg <- weights(cfg, "index", lambda = 0)
  fit <- s301_attach(cfg)
  result <- list(table = data.frame(value = c(600, 700), objective = c(1, 2), delta = c(0, 1),
                                    max_gradient = 0, max_gradient_kkt = 0, passes = TRUE,
                                    error = NA_character_),
                 components = data.frame(value = c(600, 700), component = "recruitment",
                                         objective = c(1, 2)),
                 fits = list(.opal_point_store(fit), .opal_point_store(fit)), parameter = "B0",
                 reference_objective = 1, fleets = NULL, labels = "B0", unit = NA_character_,
                 names = "internal", internal = list(parameter = "log_B0", element = 1L,
                                                     mapped_elements = 1L, labels = "log_B0",
                                                     values = log(c(600, 700))))
  expect_null(.opal_profile_terms(fit)$fleets)
  stored <- function(result) .opal_store_derived(fit, "profile", result, "fit", list())
  for (names in c("internal", "readable")) {
    expect_null(opal_derived(stored(result), "profile", names = names)$fleets)
    # Also one that was stored before there was such a table.
    for (y in list(stored(result), stored(result[names(result) != "fleets"]))) {
      expect_match(plots_error(plot_opal_profile(y, names = names, type = "fleets")),
                   "nothing to show by fleet", fixed = TRUE)
    }
  }
  result$table[c("objective", "delta")] <- NA_real_
  result$table$error <- "no fit"
  result["components"] <- list(NULL)
  none <- opal_derived(stored(result), "profile", names = "internal")
  expect_null(none$components)
  expect_null(none$fleets)
  # Arguments are checked also when there is nothing to draw.
  expect_match(plots_error(plot_opal_profile(stored(result), type = "fleets", component = "x")),
               "one or more of", fixed = TRUE)
})

test_that("where no point passed the checks, the legend has crosses, without a warning", {
  x <- plots_profile()
  result <- x$derived$profile$result
  result$table$passes <- FALSE
  y <- .opal_store_derived(x, "profile", result, "fit", list())
  file <- withr::local_tempfile(fileext = ".png")
  for (type in c("components", "fleets")) for (line in c(TRUE, FALSE)) {
    p <- plot_opal_profile(y, type = type, line = line)
    expect_silent(ggplot2::ggsave(file, p, width = 5, height = 4, dpi = 50))
    scale <- p$scales$get_scales("shape")
    expect_identical(unique(unname(scale$palette(length(scale$limits)))), 4)
  }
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
    crosses <- ggplot2::layer_data(p, 6L)
    halo <- ggplot2::layer_data(p, 5L)
    expect_identical(unique(halo$colour), "white")
    expect_identical(halo[c("x", "y", "shape")], crosses[c("x", "y", "shape")])
    expect_gt(min(halo$stroke), max(crosses$stroke))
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
  drawn <- ggplot2::layer_data(p, 3L)
  expect_equal(drawn$x, 1:4)
  expect_equal(drawn$y, c(2, NA, 1, 3))
  expect_identical(length(unique(drawn$group)), 1L)
  expect_error(plot_opal_profile(x, line = NA), "TRUE or FALSE", class = "opal_profile_plot")
  expect_match(plot_opal_profile(x, type = "fleets")$labels$caption, "its own axis")
  expect_no_match(plot_opal_profile(x, type = "fleets", component = "index")$labels$caption,
                  "its own axis")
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
               "no term of \"weight_composition\" that counts. It has \"index\"", fixed = TRUE)
  expect_match(plots_error(.opal_profile_panels(NULL, NULL)), "nothing to show by fleet", fixed = TRUE)
})

test_that("a fixed parameter is answered with a grid, whose call works", {
  fit <- s301_fit(s301_config())
  said <- function(...) conditionMessage(expect_error(opal_profile(fit, ...),
                                                      class = "opal_profile_parameter"))
  text <- said("steepness", 0.7)
  expect_match(text, "'steepness' is not estimated in this fit, so it has no profile. ", fixed = TRUE)
  expect_identical(sub("^.*To compare", "", said("log_h", log(0.7), names = "internal")),
                   sub("^.*To compare", "", text))
  call <- sub("[.]\\s*$", "", sub("^.*for example ", "", text))
  grid <- s301_quiet(eval(parse(text = call), list(x = fit)))
  expect_identical(grid$summary$model, c("as_fitted", "lower"))
  expect_true(all(is.na(grid$summary$error)))
  expect_equal(exp(grid$models$lower$fit$parameters$log_h[[1]]), 0.675, tolerance = 1e-12)
  expect_equal(grid$models$as_fitted$fit$opt$objective, fit$fit$opt$objective, tolerance = 1e-6)
  # One of several values, and one that is 0: in words.
  for (label in c("recruitment_deviation[2003]", "a:a50", "cpue:index_creep")) {
    expect_match(said(label, 0.1), "with a configuration for each: see ?opal_grid.", fixed = TRUE)
  }
  # opal_grid() takes no point of a profile.
  point <- opal_derived(profile_quiet(s301_fit(s301_config(estimate = c("B0", "catchability"))),
                                      "cpue:catchability", 1), "profile")$fits[[1]]
  text <- conditionMessage(expect_error(opal_profile(point, "steepness", 0.7),
                                        class = "opal_profile_parameter"))
  expect_no_match(text, "opal_grid")
})

test_that("the parts add up also with the uncentred catchability and hyperstability", {
  cfg <- s301_quiet(setting(plots_profile()$config, "catchability_unit", "uncentred"))
  k <- cfg$parameters$parameter == "index_hyperstability"
  cfg$parameters$init[k] <- 0.7
  fit <- s301_attach(cfg)
  terms <- .opal_profile_terms(fit)
  sums <- tapply(terms$fleets$objective, terms$fleets$component, sum)
  expect_equal(as.vector(sums), as.vector(terms$terms[names(sums)]), tolerance = 1e-10)
  expect_equal(sum(terms$terms), fit$fit$opt$objective, tolerance = 1e-10)
  expect_gt(abs(sums[["index"]] - .opal_profile_terms(s301_attach(plots_profile()$config))$terms[["index"]]),
            1)
})

test_that("a panel of one term that does not change has no line, and the plot says so", {
  # The one prior is on a fixed parameter.
  cfg <- setting(s301_config(estimate = c("B0", "recruitment_deviation"), rec_lambda = 1,
                             preset = "legacy"), "prior_mapped_only", FALSE)
  x <- s301_quiet(opal_profile(s301_fit(s301_lognormal(cfg, "steepness", 0.75, 0.1)), "B0",
                               c(600, 700, 900)))
  prior <- opal_derived(x, "profile")$fleets
  prior <- prior[prior$component == "prior", ]
  expect_identical(unique(prior$target), "steepness")
  expect_lt(diff(range(prior$objective)), 1e-12)
  p <- plot_opal_profile(x, type = "fleets", component = "prior")
  expect_false(any(vapply(p$layers, function(l) inherits(l$geom, c("GeomLine", "GeomPoint")), NA)))
  expect_identical(p$labels$subtitle, "Nothing changes between the values that were fitted.")
  expect_identical(p$labels$x, "B0")
  file <- withr::local_tempfile(fileext = ".png")
  expect_silent(ggplot2::ggsave(file, p, width = 5, height = 4, dpi = 50))
  # Beside a panel that changes it is not there.
  expect_identical(unique(plot_opal_profile(x, type = "fleets")$data$line), "cpue")
  # With one value nothing is known to change, so the term is shown.
  one <- s301_quiet(opal_profile(x, "B0", 700, name = "one"))
  expect_identical(unique(plot_opal_profile(one, "one", type = "fleets", component = "prior")$data$line),
                   "steepness")
})
