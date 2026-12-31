# Reported quantities and their standard errors worked out beside the engine (#303), for
# test-outputs-v7*.R. The model is that of helper-spec-301.R: its walk in plain R, s301_walk().

# A model with a prior on B0, so that every parameter is informed. `random`: the recruitment
# deviations are random effects.
outputs_config <- function(random = FALSE, ...) {
  cfg <- s301_config(estimate = c("B0", "catchability", "recruitment_deviation"),
                     rec_lambda = 1, ...)
  cfg <- s301_lognormal(cfg, "B0", 700, 0.3)
  if (random) s301_random(cfg) else cfg
}

# `cfg$outputs` with rows of every kind that the new engine reports.
outputs_table <- function(cfg = outputs_config(), ages = c(2, 3), by_partition = FALSE) {
  out <- cfg$outputs
  out$adreport <- TRUE
  more <- out[c(6, 6), ]
  more$age_lower[1] <- ages[1]
  more$age_upper[1] <- ages[2]
  more$quantity[2] <- "vulnerable_biomass"
  more$target[2] <- "cpue"
  out <- rbind(out, more)
  out$by_partition <- by_partition
  row.names(out) <- NULL
  out
}

# The values of outputs_table() by hand at `log_B0` and `rdev`, in the order of the table.
# A sixth step without catch has the numbers at the end of the fifth.
outputs_by_hand <- function(log_B0, rdev, b = 1, catch = c(40, 60, 80, 60, 20)) {
  walk <- function(catch) {
    s301_walk(log_B0 = log_B0, rdev = c(rdev, 0), b = rep(b, 6), catch = catch)
  }
  fished <- walk(c(catch, 0))
  N <- do.call(rbind, fished$N)
  SB <- fished$SB[1:6]
  SB0 <- walk(numeric(6))$SB[1:6]
  c(SB, SB0, SB / exp(log_B0), SB / SB0, N[, 1], rowSums(N), N[, 2] + N[, 3], fished$V[1:5])
}

# The Jacobian of `f` at `x` by central differences.
outputs_jacobian <- function(f, x, h = 1e-5) {
  vapply(seq_along(x), function(i) {
    d <- replace(numeric(length(x)), i, h)
    (f(x + d) - f(x - d)) / (2 * h)
  }, f(x))
}

# Standard errors of `f(par)` with the covariance `V` of the fixed effects. `par` has first
# the fixed effects, then the random ones, for which `H` is the Hessian of the joint objective in
# the same order: the variance given the fixed effects, plus what these add, through the
# modes too (Kass and Steffey 1989).
outputs_se <- function(f, par, V, H = NULL) {
  J <- outputs_jacobian(f, par)
  k <- seq_len(nrow(V))
  if (is.null(H)) return(sqrt(rowSums((J %*% V) * J)))
  C <- solve(H[-k, -k])
  A <- J[, k] - J[, -k] %*% C %*% H[-k, k]
  sqrt(rowSums((J[, -k] %*% C) * J[, -k]) + rowSums((A %*% V) * A))
}

# `x` with other rows of `outputs`, and the stored table.
outputs_of <- function(x, table) {
  opal_derived(suppressMessages(opal_update(x, outputs = table)), "outputs")
}

# Fits are made once.
outputs_fit <- local({
  kept <- list()
  function(random = FALSE) {
    key <- as.character(random)
    if (is.null(kept[[key]])) kept[[key]] <<- s301_fit(outputs_config(random))
    kept[[key]]
  }
})
