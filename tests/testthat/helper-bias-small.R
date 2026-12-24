# A small penalised fit for the bias adjustment tests (#359): `rec` and `init`
# are the deviations' values and `*_free` which are estimated; `data` sets or
# (NULL) removes the b vectors.

small_bias_quiet <- function(expr) suppressMessages(suppressWarnings(expr))

small_bias_fit <- function(rec = c(0, 0), rec_free = c(FALSE, FALSE), init = 0, init_free = TRUE,
                      data = list()) {
  x <- small_opal_object(FALSE)
  d <- x$data
  for (name in names(data)) d[[name]] <- data[[name]]
  p <- x$parameters
  p$rdev_y <- rec
  p$init_rdev_a <- rep_len(init, d$n_age)
  level <- function(free) factor(replace(rep(NA, length(free)), free, seq_len(sum(free))))
  map <- x$map
  map$rdev_y <- level(rec_free)
  map$init_rdev_a <- level(rep_len(init_free, d$n_age))
  small_bias_quiet(opal_fit(opal_obj(d, p, map), newton_steps = 5L))
}

