# The article vignettes/io-yft-new-interface.qmd (#248): its stored fits are
# still the optima of the models it builds, and Part 2's configuration gives
# fit C2's objective. The article's own chunks are run, so a change to the
# article is tested; the tests skip when the package sources (vignettes/) are
# not available, as in an installed-package run.

cache <- readRDS(system.file("extdata", "io_yft_new_interface_cache.rds", package = "opal"))
qmd_path <- test_path("..", "..", "vignettes", "io-yft-new-interface.qmd")

chunk_code <- function(label) {
  qmd <- readLines(qmd_path)
  start <- which(qmd == paste0("#| label: ", label))
  stopifnot(length(start) == 1L)
  end <- start + which(qmd[-seq_len(start)] == "```")[1]
  code <- qmd[(start + 1L):(end - 1L)]
  code[!grepl("^#\\|", code)]
}

part2_env <- function(relabel = TRUE) {
  env <- list2env(list(d = io_yft_data, p = io_yft_parameters, cache = cache,
                       est = cache$c2$parameters), parent = globalenv())
  eval(parse(text = chunk_code("c2-data")), env)
  env$obs2 <- env$prepare(io_yft_obs, relabel = relabel)
  for (step in c("c2-biology", "c2-weights", "c2-q", "c2-selectivity", "c2-growth",
                 "c2-bias", "c2-initial", "c2-priors")) {
    eval(parse(text = chunk_code(step)), env)
  }
  env
}

test_that("Part 2's configuration gives C2's objective up to the listed priors", {
  skip_on_cran()
  skip_if_not(file.exists(qmd_path), "package sources not available")
  env <- suppressMessages(suppressWarnings(part2_env()))
  est <- cache$c2$parameters
  est17 <- est
  est17$par_sel <- est$par_sel[1:17, ]
  est17$log_lf_tau <- est$log_lf_tau[1:17]
  est17$log_init_F_f <- est$log_init_F_f[1:17]
  cfg <- init_from(env$cfg2, est17)
  new <- suppressWarnings(opal_rtmb(opal_obj(suppressMessages(opal_setup(cfg)))))
  legacy <- suppressWarnings(opal_rtmb(opal_obj(io_yft_data, est, io_yft_map)))
  expect_length(new$par, 310L)
  expect_identical(length(legacy$par), 310L)
  # the stored estimates give the stored objective through the legacy path
  expect_equal(legacy$fn(legacy$par), cache$c2$objective, tolerance = 1e-10)
  # the terms the interface can express are equal
  rn <- new$report()
  rl <- legacy$report()
  for (term in c("lp_cpue", "lp_lf", "lp_rec", "lp_init_rec", "lp_penalty")) {
    expect_equal(sum(rn[[term]]), sum(rl[[term]]), tolerance = 1e-9, info = term)
  }
  # the prior 0.2.0 carries without a row: log_lf_tau of the 20 fisheries,
  # unused under multinomial compositions (a constant)
  extra <- sum(-dnorm(est$log_lf_tau, 0, 2, log = TRUE))
  expect_equal(new$fn(new$par) + extra, legacy$fn(legacy$par), tolerance = 1e-9)
  # the gradients agree, so a refit stays at the estimates (cached refit)
  expect_lt(max(abs(new$gr(new$par))), 1e-3)
  expect_equal(cache$c2$refit$B0, exp(est$log_B0), tolerance = 1e-4)
  expect_equal(cache$c2$refit$objective, new$fn(new$par), tolerance = 1e-6)
})

test_that("Part 1's stored estimates are the optimum of the article's models", {
  skip_on_cran()
  bio <- biology(natural_mortality = 0.6,
                 growth = c(L1 = 22, L2 = 144, k = 0.5, A1 = 0.25, A2 = 7),
                 growth_cv = 0.1, maturity = c(length_50 = 75, length_95 = 100),
                 length_weight = c(a = 2.459e-05, b = 2.9667), steepness = 0.8)
  cfg <- suppressMessages(opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate",
                                      biology = bio))
  cfg <- weights(cfg, "length_composition", "llcpue", tails = "accumulate")
  for (nm in c("dirichlet_multinomial", "multinomial")) {
    this <- if (nm == "multinomial") {
      weights(cfg, "length_composition", distribution = "multinomial")
    } else {
      cfg
    }
    this <- init_from(this, cache$part1[[nm]]$parameters)
    obj <- suppressWarnings(opal_rtmb(opal_obj(suppressMessages(opal_setup(this)))))
    expect_equal(obj$fn(obj$par), cache$part1[[nm]]$objective, tolerance = 1e-8, info = nm)
    expect_lt(max(abs(obj$gr(obj$par))), 1e-3, label = paste("gradient,", nm))
  }
})
