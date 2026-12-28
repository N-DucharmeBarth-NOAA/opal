# Spec tests of opal #299 for four cases that had no hand-worked test (the audit of the
# engine's settings, 2026-12-24). walk_events() and walk_model() are helper-engine-walk.R's,
# s299_model() is helper-spec-299.R's.

s299a_equal <- function(x, y, tolerance = 1e-10) {
  expect_equal(as.numeric(unname(x)), as.numeric(unname(y)), tolerance = tolerance)
}

test_that("a removal that owns an interval from 0.25 to 0.75 gets M for half a step", {
  empty <- data.frame(step = integer(), fraction = numeric())
  events <- .opal_engine_events(
    list(steps = data.frame(step = 1L), biology = data.frame(biology = 1L)),
    index = cbind(empty, obs = integer(), index = character()),
    accumulators = cbind(empty, form = character(), fleet = character()),
    catch = data.frame(step = 1L, fraction = 0.25, fraction_end = 0.75, fleet = "a"))
  s <- events[events$kind == "survival", ]
  s299a_equal(s$fraction, c(0, 0.25, 0.75))
  s299a_equal(s$fraction_end, c(0.25, 0.75, 1))
  expect_identical(s$fished, c(TRUE, FALSE, TRUE))

  m <- walk_model(events, removals = data.frame(
    event = events$event[events$kind == "removal"], catch = 1, in_weight = FALSE,
    selectivity = 1L, accumulator = NA_integer_))
  seen <- list()
  # A method that takes a tenth at once and then applies the M of its interval.
  tenth <- function(N, catch, in_weight, selectivity, selected_weight, mortality_in_interval,
                    options) {
    seen <<- list(N = N, M = mortality_in_interval)
    list(numbers = 0.9 * N * exp(-mortality_in_interval), catch_at_age = list(0.1 * N),
         available = list(0.1 * N), catch = sum(0.1 * N),
         harvest_rate = 0.1, cap = 1, penalty = 0)
  }
  out <- walk_run(m, removal = tenth)
  # M = log 2 a step; (100, 50, 50) at the start.
  N <- c(100, 50, 50)
  s299a_equal(seen$N, N * 2^-0.25)
  s299a_equal(seen$M, rep(log(2) / 2, 3))
  # 2^-0.25 before and after, 2^-0.5 by the method; then ageing and settlement.
  left <- 0.9 * N / 2
  s299a_equal(out$numbers[-1, 1, 2], c(left[1], left[2] + left[3]))
  s299a_equal(out$numbers_unfished[-1, 1, 2], c(50, 50))
})

test_that("intervals that differ in the 5th digit each have their own survival", {
  ev <- walk_events(2, list(list(list(kind = "index", fraction = 0.12341, ref = 1L)),
                            list(list(kind = "index", fraction = 0.12342, ref = 2L))))
  m <- walk_model(ev, index = data.frame(selectivity = c(1L, 1L), in_weight = FALSE))
  out <- walk_run(m)
  # Unfished (100, 50, 50) at the start of both steps; the index sees ages 2 and 3, 100 fish,
  # after 0.12341 and 0.12342 of M = log 2.
  s299a_equal(out$vulnerable, 100 * 2^-c(0.12341, 0.12342) + 1e-6, tolerance = 1e-12)
})

test_that("length bins of unequal width: the key, and selectivity and weight at their mids", {
  s299_register()
  forms <- .opal_forms
  forms$selectivity_length$forms$s299_mid <- .opal_form_entry(
    "selectivity", engine = function(x, par) x * par[1])
  local_mocked_bindings(.opal_forms = forms)
  x <- s299_model(sel = list(one = c(0, 0, 0)),
                  index = data.frame(step = 1, fraction = 0, fleet = "one"))
  # Bins 0-20, 20-30 and 30-70.
  x$length_bins <- list(lower = c(0, 20, 30), upper = c(20, 30, 70), mid = c(10, 25, 50))
  s <- which(x$versions$quantity == "selectivity_age")
  x$versions$quantity[s] <- "selectivity_length"
  x$versions$form[s] <- "s299_mid"
  x$versions$basis[s] <- "length"
  x$selectivity <- engine_selectivity_table(at_length = x$versions$version[s])
  x$version_values <- x$version_values[x$version_values$version != s, ]
  x$version_values <- rbind(x$version_values, data.frame(
    version = s, index = 1L, parameter = "par_sel", position = 1L))
  x$parameters$par_sel <- 0.01
  # Lengths 10, 30 and 40 at ages 1 to 3 (L1 = 10, L2 = 40, k = log 2), SD 5.
  x$versions$form[x$versions$quantity == "growth_variability"] <- "sd"
  x$parameters$log_L1 <- log(10)
  x$parameters$log_L2 <- log(40)
  x$parameters$log_k <- log(log(2))
  x$parameters$log_SD1 <- x$parameters$log_SD2 <- log(5)
  x$version_values$parameter[x$version_values$parameter %in% c("log_CV1", "log_CV2")] <-
    c("log_SD1", "log_SD2")
  # Weight is the length of the bin (a = b = 1).
  x$biology$weight <- NA_integer_
  x$constants$lw_a <- 1
  x$constants$lw_b <- 1

  curves <- .opal_engine_curves(x$parameters, x)
  # The share of each age in each bin: the normal between the edges, over the bins.
  key <- vapply(c(10, 30, 40), function(L) {
    p <- diff(pnorm(c(0, 20, 30, 70), L, 5))
    p / (sum(p) + 1e-12)
  }, numeric(3))
  s299a_equal(curves$biology[[1]]$key[[1]]$value, key, tolerance = 1e-12)
  s299a_equal(curves$selectivity[[1]][[s]], colSums(key * c(0.1, 0.25, 0.5)),
              tolerance = 1e-12)
  s299a_equal(curves$biology[[1]]$weight, colSums(key * c(10, 25, 50)), tolerance = 1e-12)
})

# Two steps in which `biology` row 2 is that of steps 0 and 1, and row 1 that of step 2.
# Row 2: M = log 2, weight 1, 2, 3, fecundity 0, 1, 2. Row 1: M = log 4, ten times both.
s299a_second_row_first <- function() {
  x <- s299_model(S = c(0.5, 0.5, 0.5), w = c(1, 2, 3), f = c(0, 1, 2), B0 = 150, h = 0.6,
                  n_step = 2L, sel = list(one = c(1, 1, 1), f = c(0, 1, 1)),
                  index = data.frame(step = 1:2, fraction = 0, fleet = "one", in_weight = TRUE),
                  initial_f = c(f = log(2)))
  other <- x$biology
  other$biology <- 1L
  x$biology$biology <- 2L
  new <- list(natural_mortality = list("M", rep(log(4), 3)),
              weight = list("weight", c(10, 20, 30)),
              fecundity = list("fecundity", c(0, 10, 20)))
  for (q in names(new)) {
    n <- max(x$versions$version) + 1L
    row <- x$versions[x$versions$version == other[[q]], ]
    row$version <- n
    row$name <- "later"
    x$versions <- rbind(x$versions, row)
    name <- new[[q]][[1]]
    x$constants[[name]] <- c(x$constants[[name]], new[[q]][[2]])
    x$version_values <- rbind(x$version_values, data.frame(
      version = n, index = 1:3, parameter = name, position = 4:6))
    other[[q]] <- n
  }
  x$biology <- rbind(other, x$biology)
  step1 <- !is.na(x$events$biology) & x$events$step <= 1L
  x$events$biology[step1] <- 2L
  x
}

test_that("the initial state and step 1 use the biology they name, not row 1", {
  s299_register()
  x <- s299a_second_row_first()
  r <- .opal_engine(x$parameters, x, keep_history = TRUE)
  # Unfished (1, 1/2, 1/2) per recruit, 1.5 of spawning output: R0 = 100. F = log 2 takes
  # half at ages 2 and 3: (1, 1/2, 1/6), 5/6 of output, R = 120 - 30 / (5/6) = 84.
  s299a_equal(r$R0, 100)
  s299a_equal(r$numbers_unfished[, 1, 1], c(100, 50, 50))
  s299a_equal(r$numbers[, 1, 1], c(84, 42, 14))
  s299a_equal(r$spawning_output[1], 42 + 2 * 14)
  # Step 1: weight 1, 2, 3, survival 1/2.
  s299a_equal(r$vulnerable[1], 210 + 1e-6)
  SB2 <- 42 + 2 * 28
  R2 <- 120 * SB2 / (30 + SB2)
  s299a_equal(r$spawning_output[2], SB2)
  s299a_equal(r$numbers[, 1, 2], c(R2, 42, 28))
  # Step 2: weight 10, 20, 30, survival 1/4, fecundity 0, 10, 20.
  s299a_equal(r$vulnerable[2], 10 * R2 + 20 * 42 + 30 * 28 + 1e-6)
  s299a_equal(r$spawning_output[3], 10 * R2 / 4 + 20 * (42 + 28) / 4)

  # The youngest class's share, were it to spawn: fecundity 1, 1, 2 in row 2 and survival
  # 1/2, so 1 of 1 + 1/2 + 1.
  x$constants$fecundity <- c(1, 1, 2, 5, 10, 20)
  s299a_equal(.opal_engine_youngest_spawning(x), 0.4)
})
