# Writes inst/extdata/io_yft_new_interface_cache.rds: the fitted estimates the
# article "io-yft-new-interface" starts from, so that it renders in about three
# minutes instead of refitting (opal issue #248).
#
#   c2        the estimates of fit C2 ("LEN" of io_yft_data) as a 0.2.0
#             parameter list (the layout of io_yft_parameters, 20 fisheries),
#             extracted from opal-sandbox's
#             case-studies/io-yft/vignettes/data/io-yft-workflow-fit.rds
#             (an opal_obj stored with save_opal_fit(), opal 0.2.0 at
#             02a0ad2, contract v6; `fit$fit$parameters`, lists of one
#             element flattened). Its objective through the legacy path is
#             14406.5848092 with the package's io_yft_data.
#             `refit` and `refit_unchanged`: B0, terminal depletion and
#             objective of `opal_fit(newton_steps = 5L)` from those estimates
#             on the article's Part 2 model, and on the same model with the
#             data unchanged (the article's last section). The models are
#             built by running the article's own chunks (read from the .qmd).
#   part1     the two fits of Part 1 (default configuration; Dirichlet-
#             multinomial and multinomial compositions, each from the default
#             starting values by one `opal_fit(newton_steps = 5L)` call) as
#             parameter lists with their optimiser result, objective and
#             terminal depletion. The configuration is the article's own: the
#             `biology`, `config` and `weights-tails` chunks are run (read from
#             the .qmd), so the article, the test and the cache cannot drift.
#             tests/testthat/test-io-yft-new-interface-part1.R checks that the
#             estimates are still the optimum of the article's model.
#
# Run from the repository root (R without the repository's .Rprofile, which
# activates renv: `Rscript --no-init-file`), giving the path to the sandbox's
# stored fit:
#   Rscript --no-init-file data-raw/generate-io-yft-new-interface-cache.R \
#     /path/to/opal-sandbox/case-studies/io-yft/vignettes/data/io-yft-workflow-fit.rds
# The fits take about 8 minutes.

pkgload::load_all(quiet = TRUE)
stored <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(!is.na(stored), file.exists(stored))

# Static depletion (spawning biomass / B0) at the start of the last step; the
# report holds one more element, the step after the end.
terminal_depletion <- function(rep) {
  n <- length(rep$static_depletion_y)
  rep$static_depletion_y[n - 1L]
}
flat <- function(pl) lapply(pl, function(x) if (is.list(x)) unlist(x) else x)

# C2 ---------------------------------------------------------------------------
f <- opal_read(stored)
c2 <- flat(f$fit$parameters)
stopifnot(identical(names(c2), names(io_yft_parameters)))
chk <- suppressWarnings(opal_rtmb(opal_obj(io_yft_data, c2, io_yft_map)))
c2_objective <- chk$fn(chk$par)
# the reference of the tests: the same model with the initial F of the three
# mirrored index fisheries (18-20) removed (the configuration has one index fleet)
est_ref <- c2
est_ref$log_init_F_f[18:20] <- -Inf
ref <- suppressWarnings(opal_rtmb(opal_obj(io_yft_data, est_ref, io_yft_map)))
c2_objective_reference <- ref$fn(ref$par)
stopifnot(abs(c2_objective - f$fit$opt$objective) < 1e-6, length(chk$par) == 310L)

# The article's Part 2 chunks, run on `obs2` ----------------------------------
qmd <- readLines("vignettes/io-yft-new-interface.qmd")
chunk_code <- function(label) {
  start <- which(qmd == paste0("#| label: ", label))
  stopifnot(length(start) == 1L)
  end <- start + which(qmd[-seq_len(start)] == "```")[1]
  code <- qmd[(start + 1L):(end - 1L)]
  code[!grepl("^#\\|", code)]
}
steps <- c("c2-biology", "c2-weights", "c2-q", "c2-selectivity", "c2-growth", "c2-bias",
           "c2-initial", "c2-priors", "c2-init")
cache <- list(c2 = list(parameters = c2))
env0 <- list2env(list(d = io_yft_data, p = io_yft_parameters, est = c2, cache = cache),
                 parent = globalenv())
eval(parse(text = chunk_code("c2-data")), env0)           # defines prepare()
refit_c2 <- function(relabel) {
  env <- list2env(as.list(env0), parent = globalenv())
  env$obs2 <- env0$prepare(io_yft_obs, relabel = relabel)
  for (s in steps) eval(parse(text = chunk_code(s)), env)
  obj <- suppressMessages(suppressWarnings(opal_obj(opal_setup(env$cfg2))))
  at_c2 <- suppressWarnings(opal_rtmb(obj))
  start <- list(objective = at_c2$fn(at_c2$par), lp_lf = sum(at_c2$report()$lp_lf))
  fit <- suppressWarnings(opal_fit(obj, newton_steps = 5L))
  rep <- opal_report(fit)
  list(at_c2_estimates = start, B0 = rep$B0, terminal_depletion = terminal_depletion(rep),
       objective = fit$fit$opt$objective, passes = isTRUE(fit$validation$fit$passes))
}
c2_refit <- refit_c2(TRUE)
c2_refit_unchanged <- refit_c2(FALSE)

# Part 1 -----------------------------------------------------------------------
env1 <- new.env(parent = globalenv())
for (label in c("biology", "config", "weights-tails")) {
  suppressMessages(eval(parse(text = chunk_code(label)), env1))
}
cfg <- env1$cfg1
fit_part1 <- function(cfg) {
  obj <- suppressMessages(suppressWarnings(opal_obj(opal_setup(cfg))))
  fit <- suppressWarnings(opal_fit(obj, newton_steps = 5L))
  stopifnot(isTRUE(fit$validation$fit$passes))
  rep <- opal_report(fit)
  list(parameters = flat(fit$fit$parameters), opt = fit$fit$opt,
       objective = fit$fit$opt$objective,
       terminal_depletion = terminal_depletion(rep))
}
dm <- fit_part1(cfg)
mn <- fit_part1(weights(cfg, "length_composition", distribution = "multinomial"))

saveRDS(list(
  created = format(Sys.time(), tz = "UTC", usetz = TRUE),
  source = list(c2 = "opal-sandbox case-studies/io-yft/vignettes/data/io-yft-workflow-fit.rds",
                md5 = unname(tools::md5sum(stored)),
                opal = "0.2.0 02a0ad2 (contract v6)"),
  c2 = list(parameters = c2, objective = c2_objective,
            objective_reference = c2_objective_reference, refit = c2_refit,
            refit_unchanged = c2_refit_unchanged),
  part1 = list(dirichlet_multinomial = dm, multinomial = mn)),
  "inst/extdata/io_yft_new_interface_cache.rds", compress = "xz", version = 3L)
