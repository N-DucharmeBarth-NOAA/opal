# Writes inst/extdata/io_yft_new_interface_cache.rds: the fitted estimates the
# article "io-yft-new-interface" starts from, so that it renders in about three
# minutes instead of refitting (opal issue #248).
#
#   c2        the estimates of fit C2 ("LEN" of io_yft_data) as a 0.2.0
#             parameter list (the layout of io_yft_parameters, 20 fisheries),
#             read from the bundled inst/extdata/io_yft_multistart.rds
#             (`models$LEN$optima$minimum_1$parameters`, the Newton-polished
#             optimum of the cross-model article's LEN fit; lists of one
#             element flattened), so the script needs no outside file. Its
#             objective through the legacy path is 14406.5847983, the stored
#             one, and the script stops if it is not. `objective_reference`:
#             the same model with the initial F of the three mirrored index
#             fisheries (18-20) removed, the reference of the tests.
#             `refit` and `refit_unchanged`: B0, terminal depletion and
#             objective of `opal_fit(newton_steps = 5L)` from those estimates
#             on the article's Part 2 model, and on the same model with the
#             data unchanged (the article's last section). The models are
#             built by running the article's own chunks (read from the .qmd).
#   refined   the refined model of the article's second half (its `r-*` chunks),
#             fitted from the default starting values by one
#             `opal_fit(newton_steps = 5L)` call; same fields as `part1`.
#   part1     the two fits of Part 1 (default configuration; Dirichlet-
#             multinomial and multinomial compositions, each from the default
#             starting values by one `opal_fit(newton_steps = 5L)` call) as
#             parameter lists with their optimiser result, objective and
#             terminal depletion. The configuration is the article's own: the
#             `biology` and `config` chunks are run (read from
#             the .qmd), so the article, the test and the cache cannot drift.
#             tests/testthat/test-io-yft-new-interface-part1.R checks that the
#             estimates are still the optimum of the article's model. The
#             multinomial configuration is the article's `switch-multinomial`
#             chunk, run on the Dirichlet-multinomial one.
#
# Run from the repository root (R without the repository's .Rprofile, which
# activates renv: `Rscript --no-init-file`):
#   Rscript --no-init-file data-raw/generate-io-yft-new-interface-cache.R
# The fits take about 8 minutes.

pkgload::load_all(quiet = TRUE)
multistart_file <- "inst/extdata/io_yft_multistart.rds"
stopifnot(file.exists(multistart_file))

# Static depletion (spawning biomass / B0) at the start of the last step; the
# report holds one more element, the step after the end.
terminal_depletion <- function(rep) {
  n <- length(rep$static_depletion_y)
  rep$static_depletion_y[n - 1L]
}
flat <- function(pl) lapply(pl, function(x) if (is.list(x)) unlist(x) else x)

# C2 ---------------------------------------------------------------------------
len_optimum <- readRDS(multistart_file)$models$LEN$optima$minimum_1
c2 <- flat(len_optimum$parameters)
stopifnot(identical(names(c2), names(io_yft_parameters)))
chk <- suppressWarnings(opal_rtmb(opal_obj(io_yft_data, c2, io_yft_map)))
c2_objective <- chk$fn(chk$par)
c2_terms <- vapply(c("lp_cpue", "lp_lf", "lp_rec"), function(n) sum(chk$report()[[n]]),
                   numeric(1))
# the reference of the tests: the same model with the initial F of the three
# mirrored index fisheries (18-20) removed (the configuration has one index fleet)
est_ref <- c2
est_ref$log_init_F_f[18:20] <- -Inf
ref <- suppressWarnings(opal_rtmb(opal_obj(io_yft_data, est_ref, io_yft_map)))
c2_objective_reference <- ref$fn(ref$par)
stopifnot(abs(c2_objective - len_optimum$objective) < 1e-6, length(chk$par) == 310L)

# The article's Part 2 chunks, run on `obs2` ----------------------------------
# the chunks of both articles (labels are unique across them)
qmd <- c(readLines("vignettes/io-yft-new-interface.qmd"),
         readLines("dev/vignettes/io-yft-matches-0.2.0.qmd"))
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
eval(parse(text = chunk_code("c2-data")), env0)           # defines prepare() and obs2
refit_c2 <- function(relabel) {
  env <- list2env(as.list(env0), parent = globalenv())
  # the chunk's own obs2 (relabelled); the unchanged data only for relabel = FALSE
  if (!relabel) env$obs2 <- env0$prepare(io_yft_obs, relabel = FALSE)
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
c2_B0 <- c2_refit$B0
c2_depletion <- c2_refit$terminal_depletion
c2_refit_unchanged <- refit_c2(FALSE)
# the refits pass the fit check; the relabelled one stays at C2's estimates
stopifnot(c2_refit$passes, c2_refit_unchanged$passes,
          abs(c2_refit$objective - c2_refit$at_c2_estimates$objective) < 1e-5,
          c2_refit_unchanged$objective <= c2_refit_unchanged$at_c2_estimates$objective + 1e-8)

# Part 1 -----------------------------------------------------------------------
env1 <- new.env(parent = globalenv())
for (label in c("biology", "config")) {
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
       terminal_depletion = terminal_depletion(rep), B0 = rep$B0,
       terms = vapply(c("lp_cpue", "lp_lf", "lp_rec"), function(n) sum(rep[[n]]), numeric(1)))
}
# the refined model of the article's second half: its chunks, from the default
# starting values (about 3 minutes)
envr <- new.env(parent = globalenv())
suppressMessages(invisible(lapply(c("data", "r-biology", "r-weights", "r-q", "r-selectivity",
                                    "r-mirror", "r-growth", "r-bias"),
                                  function(label) eval(parse(text = chunk_code(label)), envr))))
refined <- fit_part1(envr$cfg_r)
stopifnot(length(refined$opt$par) == 310L)
# the article's comparison table: C2 (the legacy path at the stored estimates)
# against the refined model
refined$comparison <- data.frame(
  row.names = c("C2 (opal 0.2.0)", "refined model"),
  B0 = c(c2_B0, refined$B0),
  terminal_depletion = c(c2_depletion, refined$terminal_depletion),
  rbind(c2_terms, refined$terms))

dm <- fit_part1(cfg)
suppressMessages(eval(parse(text = chunk_code("switch-multinomial")), env1))
mn <- fit_part1(env1$cfg1_mn)

saveRDS(list(
  created = format(Sys.time(), tz = "UTC", usetz = TRUE),
  source = list(c2 = "inst/extdata/io_yft_multistart.rds, models$LEN$optima$minimum_1",
                md5 = unname(tools::md5sum(multistart_file))),
  c2 = list(parameters = c2, objective = c2_objective, terms = c2_terms,
            objective_reference = c2_objective_reference, refit = c2_refit,
            refit_unchanged = c2_refit_unchanged),
  part1 = list(dirichlet_multinomial = dm, multinomial = mn),
  refined = refined),
  "inst/extdata/io_yft_new_interface_cache.rds", compress = "xz", version = 3L)
