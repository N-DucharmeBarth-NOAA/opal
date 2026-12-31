# Models and an own list of names for the tests of estimates, data weights, comparisons and
# start values of the new engine (test-names-v7.R, test-compare-v7.R).

# Setup refuses several versions over time and partitions until their stage; the engine and
# the outputs have them already.
names_all_stages <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(.opal_setup_stage_checks = list(), .package = "opal", .env = env)
}

names_attach <- function(cfg, engine = "event_walk") s301_attach(s301_object(cfg, engine = engine))
names_estimates <- function(x, ...) as.data.frame(opal_estimates(x, sdreport = FALSE, ...))

# Growth by sex, its variability by morph, M that changes in 2003, selectivity of fleet a by sex.
names_parts <- function() {
  by <- parts_by
  by$a <- c("female", "male")
  cfg <- s301_quiet(initial_state(parts_config(by, late = TRUE), initial_f = c(a = 0.1, b = 0.2)))
  free <- c("growth_L1", "growth_k", "growth_cv_1", "initial_f")
  cfg$parameters$estimate[cfg$parameters$parameter %in% free] <- TRUE
  cfg
}

# Two versions of catchability and of the selectivity of fleet a.
names_late <- function() {
  cfg <- vary(engine_config(), "catchability", "cpue", by = by_blocks(2003))
  s301_quiet(vary(cfg, "selectivity_length", "a", by = by_blocks(2004)))
}

# The names of the estimated rows of `cfg` from its table alone, row by row, for annual models
# from 2001 on whose selectivities are logistic.
names_by_hand <- function(cfg) {
  p <- cfg$parameters[cfg$parameters$estimate, ]
  versions <- tapply(cfg$parameters$version, cfg$parameters$quantity,
                     function(v) length(unique(v)))
  vapply(seq_len(nrow(p)), function(i) {
    r <- p[i, ]
    slot <- r$parameter == "selectivity"
    letter <- if (r$quantity == "selectivity_age") "a" else "l"
    name <- if (!slot) r$parameter else
      gsub("x", letter, c("x50", "x95_minus_x50"), fixed = TRUE)[r$index]
    if (r$parameter == "recruitment_deviation") name <- sprintf("%s[%d]", name, 2000L + r$index)
    owner <- if (!is.na(r$target)) r$target else
      if (slot || r$quantity == "catchability" || versions[[r$quantity]] > 1L) r$version
    if (length(owner)) paste0(owner, ":", name) else name
  }, "")
}

# Standard errors on the engine's scale, by the names of opal_estimates(): from the Hessian by
# differences of the gradient.
names_engine_se <- function(fit) {
  r <- opal_rtmb(fit)
  par <- fit$fit$opt$par
  H <- vapply(seq_along(par), function(i) {
    h <- replace(0 * par, i, 1e-5)
    as.vector(r$gr(par + h) - r$gr(par - h)) / 2e-5
  }, numeric(length(par)))
  stats::setNames(sqrt(diag(solve((H + t(H)) / 2))), names_expanded(par))
}

# Two indices, "cpue" and "survey", the second 1000 times the first.
names_two_indices <- function() {
  data <- engine_data()
  second <- data$indices
  second$index <- "survey"
  second$value <- 1000 * second$value
  data$indices <- rbind(data$indices, second)
  engine_config(data = data)
}

# A fit of 0.2.0's engine to them with one value of catchability, q, for both.
names_one_q <- function(q, cfg = names_two_indices()) {
  x <- s301_object(cfg, engine = "0.2.0")
  priors <- x$data$priors
  priors$log_cpue_q[c("par1", "par2")] <- lapply(priors$log_cpue_q[c("par1", "par2")], `[`, 1L)
  k <- names(opal_rtmb(s301_quiet(opal_build(x)))$par) == "log_cpue_q"
  k <- !(k & duplicated(k))
  s301_attach(s301_quiet(opal_update(
    x, parameters = replace(x$parameters, "log_cpue_q", log(q)), priors = priors,
    bounds = lapply(x$bounds[c("lower", "upper")], `[`, k))))
}

# "a", "b[1]", "b[2]": the names of the estimated parameters with their number in each vector.
names_expanded <- function(par) {
  name <- names(par)
  number <- stats::ave(seq_along(name), name, FUN = seq_along)
  ifelse(name %in% name[duplicated(name)], sprintf("%s[%d]", name, number), name)
}

# The tables of what the terms and inputs of two fits are made of that are not the same.
names_tables <- function(a, b) {
  how <- .opal_table_differences(a, b)
  names(how)[how != "no"]
}

# `x`, an object of the new engine, as it was stored while the engine called the recruitment
# deviations "rdev_y": the vector and its elements in every place, and the identities and
# checksums that go with these names.
names_former <- function(x) {
  former <- function(v) {
    old <- function(n) sub("^rdev_est($|\\[)", "rdev_y\\1", n)
    if (!is.null(names(v))) names(v) <- old(names(v))
    if (is.character(v)) v[] <- old(v)
    if (is.list(v)) v[] <- lapply(v, former)
    v
  }
  now <- unlist(x$identity)
  k <- setdiff(names(x), c("config", "identity"))
  x[k] <- former(unclass(x)[k])
  names_identified(x, now)
}

# `x` as a version of opal with another engine made it: the signature is not this one's.
names_signed <- function(x) {
  now <- unlist(x$identity)
  x$model$signature <- strrep("0", 32)
  names_identified(x, now)
}

# `x` with the identities of what it holds, also in its checks, which had those in `now`.
names_identified <- function(x, now) {
  x$identity <- .opal_obj_identity(x)
  x$validation[] <- lapply(x$validation, function(r) {
    r$identity <- lapply(r$identity, function(id) unlist(x$identity)[match(id, now)][[1]])
    r$payload_id <- .opal_obj_hash(r[setdiff(names(r), "payload_id")])
    r
  })
  x
}
