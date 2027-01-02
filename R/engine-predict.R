# Residuals of models with random effects in the new engine (#300) ----------------------
#
# dev/ENGINE-SPEC.md R7. RTMB's oneStepPredict() integrates the random effects out and gives
# for each observation, given those before it, the density at the observed value and the
# integrals (sums, for counts) below and above it. The functions here ask for them and return
# their logs relative to the density: the columns of .opal_count_tails(), plus the `reason` why
# there are none. An evaluation that fails is a blank residual, never a number.
#
# Sources
# * One-step-ahead residuals: Thygesen et al. (2017); for compositions Trijoulet et al.
#   (2023). oneStepPredict() and tmbprofile(): TMB (Kristensen et al. 2016) and RTMB.
# * The ends of the walks, the repeats for outliers, the shift of the log indices and the
#   logits of the shares: opal 0.2.4 (R/opal-residuals.R, #393).

.opal_reason <- list(
  failed = "could not be calculated: the model has no finite value at a possible observation",
  unchecked = "could not be calculated: the steps of the calculation cannot be checked",
  nonfinite = "non-finite residual",
  integral = "could not be calculated: an extreme outlier, or a failure of the integration",
  steps = "could not be calculated: it depends on the steps of the calculation",
  mode = "could not be calculated: the random effects given the observations before were not found",
  catchability = paste0(
    "informs catchability: the first value of one without an informative prior; if the next ones are ",
    "all off on one side, look at this one"),
  only = paste0(
    "informs catchability: the only value of one without an informative prior, so it says nothing of ",
    "the fit"),
  empty = "expected share almost zero: residual cannot be calculated")

.opal_reason_outlier <- function(above) {
  paste0("extreme outlier: beyond the range of the calculation (far ",
         ifelse(above, "above", "below"), " its prediction)")
}

# The largest log ratio of the other values' probability to that of the observed one for
# which RTMB's integrals are read: exp(709) is the largest number R can hold.
.opal_reach <- 650

# The checked call of RTMB -------------------------------------------------------------

# RTMB's predictions of the observations `subset` of `name`, given those in `conditional`
# and those before each in `subset`. `object` is a model made by .opal_engine_object().
# Value: one row for each, with `below`, `at` and `above`, and the `reason` of a failure;
# `short` marks a walk that ended because it had made the largest number of steps, and `past` is
# how far its last step went beyond the change of the objective (`ytol`) that ends it.
#
# With `walk` RTMB evaluates the model at points up and down from the observed value until
# the probability is small, or at an end of `range`, and then sums or integrates over them.
#
# WORKAROUND. If the model fails at one of these points, TMB 1.9.25 stops the walk there as if
# it had reached the end, and gives a finite but wrong integral without a warning (reported to
# TMB: https://github.com/kaskr/adcomp/issues/428). The only sign is the line "y is NA: break",
# which tmbprofile() prints when its own argument `trace` is above 1. So `tra = 2` below, which R
# passes on to it as `trace`, and .opal_read_walks() reads what is printed. When TMB itself warns
# of such a walk, or returns NaN for it, .opal_read_walks() and .opal_walks_readable() are
# replaced by that.
.opal_predict <- function(object, name, subset, conditional = NULL, walk = TRUE, ...) {
  clock <- object$env$opal_clock
  scale <- object$env$logit_scale
  # What the result depends on besides the fit. Only the Dirichlet, which has no walk, uses the scale.
  piece <- list(name, subset, conditional, walk, list(...),
                if (!walk) list(scale$by[subset], scale$times))
  .opal_checkpoint(clock$store, piece, function() {
    on.exit(.opal_clock_tick(clock, name, subset))
    .opal_predict_now(object, name, subset, conditional, walk, ...)
  }, .opal_clock_expected(clock, name, subset),
  read = function() .opal_clock_skip(clock, name, subset))
}

.opal_predict_now <- function(object, name, subset, conditional, walk, ...) {
  n <- length(subset)
  blank <- function(reason) {
    data.frame(below = rep(NaN, n), at = NaN, above = NaN, reason = reason, short = FALSE,
               past = 0)
  }
  if (walk && !.opal_walks_readable()) return(blank(.opal_reason$unchecked))
  # RTMB prints the failure of one observation and goes on, but stops when all have failed. Its
  # own residuals, which are not used, can be NaN in the tails.
  old <- options(show.error.messages = FALSE)
  on.exit(options(old), add = TRUE)
  ask <- function(...) {
    withCallingHandlers(
      tryCatch(RTMB::oneStepPredict(object, observation.name = name,
                                    method = "oneStepGeneric", subset = subset,
                                    conditional = conditional, parallel = FALSE, ...),
               error = identity),
      warning = function(w) {
        if (is.call(conditionCall(w)) && identical(conditionCall(w)[[1L]], quote(qnorm))) {
          invokeRestart("muffleWarning")
        }
      })
  }
  if (walk) {
    printed <- utils::capture.output(q <- ask(trace = TRUE, tra = 2, ...))
  } else {
    q <- ask(trace = FALSE, ...)
  }
  if (inherits(q, "error")) {
    if (!identical(conditionCall(q), quote(pred$nlcdf.lower))) stop(q)
    q <- data.frame(nll = rep(NaN, n), nlcdf.lower = NaN, nlcdf.upper = NaN)
  }
  # RTMB's lower integral of a count includes the observed one.
  discrete <- isTRUE(list(...)$discrete)
  below <- if (discrete) log(pmax(exp(q$nll - q$nlcdf.lower) - 1, 0)) else q$nll - q$nlcdf.lower
  out <- data.frame(below = below, at = if (discrete) 0 else -Inf, above = q$nll - q$nlcdf.upper,
                    reason = "", short = FALSE, past = 0)
  if (walk) {
    walks <- .opal_read_walks(printed, n)
    # An incomplete walk has no value in RTMB either.
    if (is.null(walks) || any(walks$incomplete & !is.na(out$below))) {
      return(blank(.opal_reason$unchecked))
    }
    out[c("short", "past")] <- walks[c("short", "past")]
    failed <- walks$incomplete | walks$failed
    out$reason[failed] <- .opal_reason$failed
  }
  out$reason[out$reason == "" & (is.na(out$below) | is.na(out$above))] <- .opal_reason$nonfinite
  out[out$reason != "", c("below", "at", "above")] <- NaN
  out
}

# What oneStepPredict() printed for `n` observations: for each its position, "profile up", the
# lines of the walk up, "profile down" and those of the walk down. Value: for each whether the
# walk `failed` at a point; was `incomplete`, because the model fails at the observed value
# itself; or was `short`; and `past`, both as in .opal_predict(). NULL if anything else was
# printed: then nothing is known.
.opal_read_walks <- function(printed, n) {
  start <- which(startsWith(printed, "["))
  if (!identical(printed[start], paste("[1]", seq_len(n))) || start[1L] != 1L) return(NULL)
  number <- "(Inf|[0-9]+[.][0-9]+)"
  step <- grepl(paste0("^(halve|double) step size [(]to -?", number, "[)]$"), printed)
  change <- grepl(paste0("^delta y=", number, " > ", number, ": break$"), printed)
  bound <- printed %in% c("below minimum value: break", "above maximum value: break")
  # An infinite value is a failure too.
  failure <- printed == "y is NA: break" | (change & startsWith(printed, "delta y=Inf"))
  end <- change | bound | failure
  up <- printed == "profile up"
  down <- printed == "profile down"
  if (!all(step | end | up | down | seq_along(printed) %in% start)) return(NULL)
  past <- rep(0, length(printed))
  past[change] <- vapply(regmatches(printed[change], gregexpr(number, printed[change])),
                         function(x) as.numeric(x[1L]) - as.numeric(x[2L]), 1)
  # In letters: a walk is u, its steps and an end or none, then the same from d.
  letter <- ifelse(up, "u", ifelse(down, "d", ifelse(step, "s", ifelse(failure, "f", "e"))))
  of <- findInterval(seq_along(printed), start)
  walk <- vapply(split(letter[-start], factor(of[-start], seq_len(n))), paste, "", collapse = "")
  whole <- grepl("^us*[ef]?ds*[ef]?$", walk)
  incomplete <- walk %in% c("", "u")
  if (!all(whole | incomplete)) return(NULL)
  data.frame(failed = grepl("f", walk, fixed = TRUE), incomplete = incomplete, row.names = NULL,
             short = whole & !grepl("^us*[ef]ds*[ef]$", walk),
             past = vapply(split(past, factor(of, seq_len(n))), max, 1))
}

# Whether TMB prints a failed walk as .opal_read_walks() expects: once per session, with three
# observations of a model that fails above the first, not at all, and at the last.
.opal_walks_readable <- function() {
  if (is.null(.opal_walks$readable)) {
    .opal_walks$readable <- .opal_with_tape_settings(.opal_try_walks())
  }
  .opal_walks$readable
}
.opal_walks <- new.env(parent = emptyenv())

.opal_warn_unreadable <- function() {
  if (.opal_walks_readable()) return(invisible(NULL))
  .opal_warn("osa_steps_unreadable", paste0(
    "RTMB's calculation of residuals with random effects cannot be checked for failures with ",
    "the installed TMB (", utils::packageVersion("TMB"), "), so there are no such residuals of ",
    "indices and counts."))
}

.opal_try_walks <- function() {
  .opal_walks$readable <- TRUE
  on.exit(.opal_walks$readable <- NULL)
  y <- c(1, 1, 1)
  model <- function(p) {
    y <- RTMB::OBS(y)
    if (!inherits(y, "osa")) return(sum(y) + p$u^2)
    on <- y@keep[, 1L]
    at <- on[1L] * (1 - on[2L]) * (y@x[1L] - 1) + on[3L]
    sum(on * (y@x - 1)^2) + p$u^2 + 1e-9 * sqrt(0.5 - at)
  }
  object <- RTMB::MakeADFun(model, list(u = 0), random = "u", silent = TRUE)
  q <- tryCatch(.opal_predict(object, "y", 1:3, discrete = TRUE, range = c(0, 3), seed = 1L,
                              adaptive = FALSE, ytol = 25, maxit = 3), error = identity)
  if (inherits(q, "error")) return(FALSE)
  identical(q$reason, c(.opal_reason$failed, "", .opal_reason$failed)) &&
    isTRUE(all.equal(unlist(q[2L, 1:3]), c(below = -1, at = 0, above = log(exp(-1) + exp(-4)))))
}

# One call for the `cells`, in ascending order, that have none of `others` between them: RTMB
# has either all or none of the observations that are not asked for in all residuals of a call.
# Neighbours of another `group` also get their own call, and so do parts of a long run that
# `part` gives different numbers (.opal_clock_parts()), so that progress can be shown.
.opal_predict_runs <- function(cells, others, ask, group = rep(1, length(cells)),
                               part = rep(1, length(cells))) {
  stopifnot(!is.unsorted(cells, strictly = TRUE))
  runs <- findInterval(cells, sort(others))
  new <- c(TRUE, diff(runs) != 0 | diff(group) != 0 | diff(part) != 0)
  out <- do.call(rbind, lapply(split(cells, cumsum(new)[seq_along(cells)]),
                               function(k) ask(k, seq_len(k[1L] - 1L))))
  row.names(out) <- NULL
  out
}

# Compositions -------------------------------------------------------------------------

# What the calculation of a residual has to know about the model beforehand: which Dirichlet bins
# are expected to be all but empty, the scale of their logits, and how far to sum the counts of a
# Dirichlet-multinomial. All of it depends on the shapes theta x p of the bin and of those after
# it. They are taken at the random effects found from the observations before that bin, as the
# residual is. At those fitted to all data a later sample decided: it blanked an ordinary residual,
# or ended a sum too early, 0.96 for -0.21 (#300).
#
# `p` and `theta` by record: theta x p `of` the bin and `after` it. With random effects `p` has a
# column and `theta` an element for each bin, the values before it (.opal_given_before()), NaN if
# there are none.
.opal_bin_shapes <- function(p, theta, record, bin) {
  p <- p[[record]]
  theta <- theta[[record]]
  shape <- if (is.matrix(p)) theta[bin] * p[, bin] else theta * p
  list(of = shape[bin], after = sum(shape[-seq_len(bin)]))
}

# `p` and `theta` before each bin that .opal_bin_shapes() is asked for: one inner optimisation, of
# the model given the `comp_obs` before the bin, also those of its own sample, and all of the other
# series. Each starts from the random effects in `parameters`, so that a residual does not depend
# on which others are asked for. The multinomial has no shapes. `inputs` and `data` are those of
# .opal_residual_data(), with the `logit` of the records; `observed` are the values that RTMB is
# given (.opal_observe_logits()); `expected(parameters)` gives `p` and `theta` by record.
#
# The model is that of oneStepPredict(): the observations have the class that RTMB's OBS() gives
# them there, with the indicators as the parameters.
.opal_given_before <- function(inputs, objective, parameters, observed, data, expected,
                               clock = NULL) {
  r <- data$records
  table <- data$table
  bins <- r$obs_end - r$obs_start + 1L
  none <- is.na(r$dispersion)
  p <- lapply(seq_len(nrow(r)), function(s) if (!none[s]) matrix(NaN, bins[s], bins[s]))
  theta <- lapply(seq_len(nrow(r)), function(s) if (!none[s]) rep(NaN, bins[s]))
  j <- match(table$record, r$record)
  k <- which(table$reason == "" & !none[j])
  if (!length(k)) return(list(p = p, theta = theta))

  n <- length(observed)
  marked <- methods::getClass("osa", where = asNamespace("RTMB"))
  model <- function(q) {
    given <- RTMB::AD(q$given)
    dim(given) <- c(n, 1L)
    attr(given, "ord") <- seq_len(n) - 1
    q$given <- NULL
    inputs$comp_obs <- methods::new(marked, x = observed, keep = given)
    objective(q, inputs)
  }
  fixed <- setdiff(names(parameters), inputs$random)
  map <- c(lapply(parameters[fixed], function(x) factor(rep(NA, length(x)))),
           inputs$map[intersect(names(inputs$map), inputs$random)])
  object <- RTMB::MakeADFun(model, c(parameters, list(given = rep(1, n))), map = map,
                            random = inputs$random, silent = TRUE)
  object$env$random.start <- expression(par[random])
  one <- function(i) {
    # TMB gives no finite value if the inner optimisation fails.
    value <- object$fn(as.numeric(seq_len(n) < table$cell[i]))
    .opal_clock_before(clock)
    if (!is.finite(value)) return(NULL)
    at <- expected(object$env$parList(par = object$env$last.par)[names(parameters)])
    list(p = at$p[[j[i]]], theta = at$theta[[j[i]]])
  }
  for (block in split(k, .opal_clock_blocks(clock, length(k)))) {
    at <- .opal_checkpoint(clock$store, list("before", block), function() lapply(block, one),
                           sum(utils::head(clock$left$before, length(block))),
                           read = function() .opal_clock_skip_before(clock, length(block)))
    for (b in which(!vapply(at, is.null, NA))) {
      i <- block[b]
      p[[j[i]]][, table$bin[i]] <- at[[b]]$p
      theta[[j[i]]][table$bin[i]] <- at[[b]]$theta
    }
  }
  list(p = p, theta = theta)
}

# RTMB varies each Dirichlet observation as the logit of the bin's share of what the bins before
# it leave: the beta density of the share can be infinite at 0 and 1, that of the logit is smooth,
# and a residual is the same on any increasing scale. For each Dirichlet record the observed
# logits, `at`, its `cells`, and the `scale`: a step of 1 of RTMB is `by` x `times` on that of the
# logit. `scale` is an environment, one for all records, so that .opal_scale_logits() and
# .opal_predict_shares() can change it without another object. The scale of a bin matters only
# while RTMB varies that bin: the others are at their observed values.
.opal_logits <- function(records, comp_obs) {
  scale <- new.env(parent = emptyenv())
  scale$by <- rep(1, length(comp_obs))
  scale$times <- 1
  lapply(seq_len(nrow(records)), function(i) {
    if (records$distribution[i] != "dirichlet") return(NULL)
    cells <- records$obs_start[i]:records$obs_end[i]
    x <- comp_obs[cells]
    list(at = c(log(x[-length(x)]) - log(rev(cumsum(rev(x)))[-1L]), 0), cells = cells,
         scale = scale)
  })
}
.opal_observe_logits <- function(object, records) {
  for (i in which(records$distribution == "dirichlet")) {
    object$env$obs$comp_obs[records$logit[[i]]$cells] <- records$logit[[i]]$at
    object$env$logit_scale <- records$logit[[i]]$scale
  }
  object
}
# The SD of the logit of each bin given the random effects before it, and at most 1. integrate()
# starts from the observation with points at fixed distances, from 0.004 to 230: it missed the peak
# of a density much narrower than 1 (5.5 where 5.0 is exact, with a concentration of 1e6). With a
# small concentration the logit's SD is large, but the density still bends within about 1.
.opal_scale_logits <- function(object, data, p, theta) {
  r <- data$records
  j <- match(data$table$record, r$record)
  for (i in which(data$table$reason == "" & r$distribution[j] %in% "dirichlet")) {
    shape <- .opal_bin_shapes(p, theta, j[i], data$table$bin[i])
    by <- sqrt(trigamma(r$n[j[i]] * shape$of) + trigamma(r$n[j[i]] * shape$after))
    # A bin without shapes gets no residual.
    if (!is.na(by)) object$env$logit_scale$by[data$table$cell[i]] <- min(by, 1)
  }
}

# The predictions for the rows `k` of `data$table`, `data` as made by .opal_residual_data(),
# with the random effects integrated out; other series are held at their values. `p` and
# `theta` as for .opal_bin_shapes(). Counts and proportions need calls of their own.
.opal_predict_compositions <- function(object, data, p, theta) {
  .opal_scale_logits(object, data, p, theta)
  r <- data$records
  table <- data$table
  j <- match(table$record, r$record)
  counts <- .opal_composition_is(r$distribution, "counts")
  drawn <- table$cell[table$drawn]
  function(k) {
    out <- data.frame(below = rep(NaN, length(k)), at = NaN, above = NaN, reason = "")
    some <- counts[j[k]]
    if (any(some)) {
      cells <- table$cell[k[some]]
      ytol <- .opal_count_walk(r, data$comp_obs, table[k[some], ], j[k[some]], p, theta)
      out[some, ] <- .opal_predict_counts(object, cells, setdiff(drawn, cells),
                                          max(r$n[counts]), ytol)
    }
    if (any(!some)) {
      cells <- table$cell[k[!some]]
      shares <- .opal_predict_shares(object, cells, setdiff(drawn, cells))
      # With almost no concentration, in the bin or in all after it, the density of the logit is
      # too wide and flat to integrate, which says nothing about the observation.
      small <- vapply(k[!some], function(i) {
        r$n[j[i]] * min(unlist(.opal_bin_shapes(p, theta, j[i], table$bin[i]))) < 1e-3
      }, logical(1))
      shares$reason[shares$reason != "" & small] <- .opal_reason$empty
      out[!some, ] <- shares
    }
    out
  }
}

# How far a sum over counts goes: until the probability has changed by exp(ytol). What lies
# below exp(-25) of the probability of the observed count does not matter. A beta-binomial
# with shapes a and b far below 1, for the bin and for those after it, has nearly all its
# probability at 0 and at all n fish left. Between them it falls to about 4a / n of that at 0,
# or 4b / n of that at n; a walk of 25 + log(n / (4 max(a, b))) that stops there has missed less
# than exp(-25). `rows` are the rows of the residuals' table that are asked for.
.opal_count_walk <- function(records, comp_obs, rows, j, p, theta) {
  deep <- which(records$distribution[j] == "dirichlet_multinomial")
  gap <- vapply(deep, function(i) {
    s <- j[i]
    left <- sum(comp_obs[(records$obs_start[s] + rows$bin[i] - 1L):records$obs_end[s]])
    log(left / (4 * max(unlist(.opal_bin_shapes(p, theta, s, rows$bin[i])))))
  }, numeric(1))
  min(25 + max(0, gap), .opal_reach)
}

# Counts: the sums over whole numbers up and down from the observed one. They have to go one
# past the `largest` sample: otherwise RTMB takes a bin with all the fish for the start of an
# upper tail. If the other counts together are more than exp(ytol) times as probable, the count
# is an outlier, and the sum is made again with a longer reach. `others` have a residual that is
# not asked for. The bins without a residual do not matter: given those before, they are certain.
.opal_predict_counts <- function(object, cells, others, largest, ytol = 25) {
  .opal_warn_unreadable()
  ask <- function(ytol) function(subset, conditional) {
    .opal_predict(object, "comp_obs", subset, conditional, discrete = TRUE, seed = 1L,
                  range = c(0, largest + 1), adaptive = FALSE, ytol = ytol, maxit = largest + 1)
  }
  out <- .opal_predict_runs(cells, others, ask(ytol), part = .opal_clock_parts(object, "comp_obs", cells))
  above <- function(ytol) which(pmax(out$below, out$above) > ytol)
  for (k in above(ytol)) {
    out[k, ] <- ask(.opal_reach)(cells[k], seq_len(cells[k] - 1L))
  }
  k <- above(.opal_reach)
  out$reason[k] <- .opal_reason_outlier(out$below[k] > out$above[k])
  out[c("below", "at", "above", "reason")]
}

# Proportions: RTMB integrates the density itself (splineApprox = FALSE) and gives no value if
# it fails anywhere. A spline through the points of a walk would miss the sharp bend that the
# density has when a bin's concentration is far below 1. The integral can also fail for an
# observation far in the tail, from about 7 on; RTMB does not tell the two apart.
#
# It can also be finite and wrong, if the bulk of the density is thousands of steps from the
# observation, with a strong random effect: -2.38 where -8.66 is exact. A residual above 1 in
# size is therefore calculated again with the logit on 0.6 times the scale, given the same
# observations, and is blank if the second is or if the two differ by more than 0.01. Rarely the
# second integral fails for an ordinary value, so the reason is that of any failed integral.
# An integral of exactly 0 leaves no size to compare (NaN), which also gives a blank.
.opal_predict_shares <- function(object, cells, others) {
  ask <- function(subset, conditional) {
    .opal_predict(object, "comp_obs", subset, conditional, walk = FALSE, discrete = FALSE,
                  range = c(-Inf, Inf), splineApprox = FALSE, seed = NULL)
  }
  size <- function(q) .opal_tail_residual(as.matrix(q[c("below", "at", "above")]), 0.5)
  out <- .opal_predict_runs(cells, others, ask, part = .opal_clock_parts(object, "comp_obs", cells))
  out$reason[out$reason != ""] <- .opal_reason$integral
  z <- size(out)
  again <- which(out$reason == "" & !((abs(z) <= 1) %in% TRUE))
  if (length(again)) {
    scale <- object$env$logit_scale
    on.exit(scale$times <- 1)
    scale$times <- 0.6
    second <- .opal_predict_runs(cells[again], c(others, cells[-again]), ask)
    differ <- second$reason != "" | !((abs(size(second) - z[again]) <= 0.01) %in% TRUE)
    out$reason[again[differ]] <- .opal_reason$integral
  }
  out[out$reason != "", c("below", "at", "above")] <- NaN
  out[c("below", "at", "above", "reason")]
}

# Indices ------------------------------------------------------------------------------

# Added to the log indices and their means for residuals with random effects: RTMB also
# integrates the mean of an observation, which fails when it is near 0.
.opal_index_shift <- 100

# The residuals of the values `cells` of `index_obs`, with a `reason` for a blank one. `sd`
# holds the SD of each value given the random effects. `given` are values that come before all
# others, wherever they are in the series (.opal_informs_catchability()); they are in `others`.
#
# RTMB evaluates the model at points up and down from the observation until the objective has
# changed by `ytol`, and integrates a spline through them. Its result can be finite and wrong in
# two ways, and nothing fails in either:
#
# * The points are too far apart. RTMB's own steps grow where the objective changes little and
#   can then jump over a sharp bend: 2.57 where 0 is exact (#300, and in 0.2.4). The steps here
#   have one length, a part of the SD of the index. The density of the log index is that of its
#   mean, blurred by the index error, so it has no detail much finer than that SD. A residual
#   is accepted when steps of half the length change it by at most 0.01, and is the one of the
#   shorter steps; else the steps are halved again.
# * The walk ends too early. That of an outlier ends before the bulk of the distribution, and
#   its residual came out near 3 to 4 whatever its size. A residual above 2 is therefore
#   computed with longer and longer walks until two of them agree. The walks get longer by
#   small factors, because the integration can miss the part near the observation in a walk
#   much longer than needed. The objective of a far outlier changes so much in one step that
#   two walks can end at the same point; the steps are halved until none goes past its end by
#   more than 10, less than the difference between any two walks.
#
# A walk with a failed point ends all this: the residual is blank, also if two walks would
# agree. So does one of `.opal_index_points` steps. With large random effects (a sigma_R of 1,
# in a short series also 0.6) the inner optimum can change from one minimum to another along
# the walk. The Laplace density then has a jump, and two step lengths may not agree; or it has
# no finite value beside the jump, which short steps meet more often. The latter is why a step
# of 0.06 gave worse residuals than one of 0.3 in 0.2.4, where such a failure was not seen.
#
# The random effects fitted to all data are not used here. `sd` would depend on them only if the
# extra SD of an index were itself a random effect, and it sets no more than the first steps.
#
# RTMB's method "cdf" would be faster, but its Laplace approximation is of a normal
# distribution function, a step where the index error is small next to the random effects: 0.7
# for an exact residual of 0.5 (0.2.4).
.opal_index_points <- 10000
.opal_predict_index <- function(object, cells, others, sd, given = integer()) {
  .opal_warn_unreadable()
  observed <- object$env$obs$index_obs
  object$env$obs$index_obs <- observed + .opal_index_shift
  on.exit(object$env$obs$index_obs <- observed)
  lengths <- c(10, 30, 45, 70, 100, 150, 225, 340, 500, .opal_reach)
  predict <- function(k, conditional, step, ytol = lengths[1L]) {
    q <- .opal_predict(object, "index_obs", k, sort(union(given, conditional)), discrete = FALSE, seed = NULL,
                       adaptive = FALSE, h = step, ytol = ytol, maxit = .opal_index_points)
    z <- .opal_tail_residual(as.matrix(q[1:3]), 0.5)
    q$reason[q$reason == "" & q$short] <- .opal_reason$integral
    z[q$reason != ""] <- NaN
    # An integration that failed may work for another walk.
    q$reason[q$reason == .opal_reason$nonfinite] <- ""
    data.frame(residual = z, reason = q$reason, past = q$past)
  }
  # The residual of value `k` from the walk `a`, of length `i` and with steps of `step`.
  settle <- function(k, a) {
    again <- function(i, step) {
      cbind(predict(k, seq_len(k - 1L), step, lengths[i]), i = i, step = step)
    }
    smallest <- a$step / 2^20
    repeat {
      while (a$reason == "" && a$past > 10 && a$step > smallest) a <- again(a$i, a$step / 2)
      if (a$reason == "" && a$past > 10) a$reason <- .opal_reason$steps
      if (a$reason != "" || (a$i == 1L && isTRUE(abs(a$residual) <= 2))) return(a)
      if (a$i == length(lengths)) {
        # The walk of 500 ends too early beyond about 31, and the longest, beyond about 35,
        # still gives more than 30. Anything else is a failure of the calculation.
        z <- a$residual
        a$reason <- if (is.finite(z) && abs(z) > 30) .opal_reason_outlier(z > 0) else
          .opal_reason$nonfinite
        return(a)
      }
      # This walk goes further than the last one, which was not more than 10 past its end.
      last <- a
      a <- again(a$i + 1L, a$step)
      if (a$reason == "" && isTRUE(abs(a$residual - last$residual) < 1e-3)) return(a)
    }
  }
  # Neighbours whose SDs differ by at most 3 times share a call and the shortest of their steps.
  group <- rep(1, length(sd))
  for (j in seq_along(sd)[-1L]) {
    near <- range(sd[c(which(group == group[j - 1L] & seq_along(sd) < j), j)])
    group[j] <- group[j - 1L] + (near[2L] > 3 * near[1L])
  }
  step <- stats::ave(sd / 2, group, FUN = min)
  walk <- function(step) {
    q <- .opal_predict_runs(cells, others, function(k, conditional) {
      predict(k, conditional, step[match(k[1L], cells)])
    }, group, .opal_clock_parts(object, "index_obs", cells))
    cbind(q, i = 1L, step = step)
  }
  coarse <- walk(step)
  fine <- walk(step / 2)
  out <- fine[c("residual", "reason")]
  for (j in seq_along(cells)) {
    a <- settle(cells[j], coarse[j, ])
    agree <- FALSE
    for (halving in 1:5) {
      if (a$reason != "" || agree) break
      b <- if (a$i == 1L && a$step == 2 * fine$step[j]) fine[j, ] else
        cbind(predict(cells[j], seq_len(cells[j] - 1L), a$step / 2, lengths[a$i]), i = a$i,
              step = a$step / 2)
      # The shorter steps can show an outlier that the first ones missed.
      if (a$i == 1L) b <- settle(cells[j], b)
      agree <- isTRUE(abs(b$residual - a$residual) <= 0.01)
      a <- b
    }
    if (a$reason == "" && !agree) a$reason <- .opal_reason$steps
    out[j, ] <- a[c("residual", "reason")]
  }
  out$residual[out$reason != ""] <- NA
  out
}
