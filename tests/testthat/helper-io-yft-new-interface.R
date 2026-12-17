# Shared by test-io-yft-new-interface-part1.R and -part2.R (#248): the stored
# fits of vignettes/io-yft-new-interface.qmd and the article's own chunks,
# which the tests run so that article, cache and tests cannot drift apart.

# The article's source: under OPAL_SOURCE_ROOT when set (CI runs the tests from
# the installed package, as R CMD check and covr do), else the checkout. Where
# a source tree is meant to exist (OPAL_SOURCE_ROOT set, or a vignettes/
# directory next to tests/) the article must be there: a missing or renamed
# file fails the tests instead of skipping them. An installed package with
# neither skips.
io_yft_article_path <- function(which = c("user", "dev")) {
  which <- match.arg(which)
  root <- Sys.getenv("OPAL_SOURCE_ROOT")
  if (!nzchar(root)) root <- test_path("..", "..")
  file.path(root, "vignettes",
            c(user = "io-yft-new-interface.qmd", dev = "io-yft-matches-0.2.0.qmd")[[which]])
}

io_yft_require_article <- function() {
  paths <- c(io_yft_article_path("user"), io_yft_article_path("dev"))
  has_sources <- nzchar(Sys.getenv("OPAL_SOURCE_ROOT")) || dir.exists(dirname(paths[1]))
  if (!has_sources) testthat::skip("package sources not available")
  for (path in paths) {
    testthat::expect_true(file.exists(path), info = paste("the article is missing:", path))
  }
  if (!all(file.exists(paths))) testthat::skip("an article is missing (reported above)")
  invisible(paths)
}

# Part 1's default configuration written out, so that the tests that need no
# article source use it; test-io-yft-new-interface-part1.R checks that it is
# identical to the article's own chunks where the source is available.
io_yft_part1_direct_config <- function() {
  bio <- biology(natural_mortality = 0.6,
                 growth = c(L1 = 22, L2 = 144, k = 0.5, A1 = 0.25, A2 = 7),
                 growth_cv = 0.1, maturity = c(length_50 = 75, length_95 = 100),
                 length_weight = c(a = 2.459e-05, b = 2.9667), steepness = 0.8)
  cfg <- suppressMessages(opal_config(io_yft_obs, dt = 0.25, catch_method = "harvest_rate",
                                      biology = bio))
  weights(cfg, "length_composition", "llcpue", tails = "accumulate")
}

io_yft_article_cache <- function() {
  file <- system.file("extdata", "io_yft_new_interface_cache.rds", package = "opal")
  testthat::expect_true(nzchar(file), info = "the article's cache is not installed")
  if (!nzchar(file)) testthat::skip("the cache is missing (reported above)")
  readRDS(file)
}

io_yft_chunk_code <- function(label) {
  # the chunks of both articles; labels are unique across them
  qmd <- c(readLines(io_yft_article_path("user")), readLines(io_yft_article_path("dev")))
  start <- which(qmd == paste0("#| label: ", label))
  stopifnot(length(start) == 1L)
  end <- start + which(qmd[-seq_len(start)] == "```")[1]
  code <- qmd[(start + 1L):(end - 1L)]
  code[!grepl("^#\\|", code)]
}

io_yft_eval_chunks <- function(labels, env) {
  for (label in labels) eval(parse(text = io_yft_chunk_code(label)), env)
  env
}

# Static depletion at the start of the last step (the report has n_year + 1
# elements), as in the article and the cache.
io_yft_terminal_depletion <- function(report) {
  report$static_depletion_y[length(report$static_depletion_y) - 1L]
}

# The article's Part 1 configuration (default preset, Dirichlet-multinomial).
io_yft_part1_config <- function() {
  env <- new.env(parent = globalenv())
  suppressMessages(io_yft_eval_chunks(c("biology", "config", "weights-tails"), env))
  env$cfg1
}

# Part 1's multinomial configuration: the article's own `switch-multinomial`
# chunk on its Dirichlet-multinomial configuration.
io_yft_part1_multinomial_config <- function() {
  env <- new.env(parent = globalenv())
  suppressMessages(io_yft_eval_chunks(c("biology", "config", "weights-tails",
                                        "switch-multinomial"), env))
  env$cfg1_mn
}

# The article's Part 2 configuration up to the priors, on `relabel`led or
# unchanged data, with C2's estimates placed (chunk "c2-init").
io_yft_part2_config <- function(cache, relabel = TRUE) {
  env <- list2env(list(d = io_yft_data, p = io_yft_parameters, cache = cache,
                       est = cache$c2$parameters), parent = globalenv())
  suppressMessages(suppressWarnings({
    eval(parse(text = io_yft_chunk_code("c2-data")), env)   # defines prepare() and obs2
    # the chunk's own obs2 for relabelled data; unchanged data only on request
    if (!relabel) env$obs2 <- env$prepare(io_yft_obs, relabel = FALSE)
    io_yft_eval_chunks(c("c2-biology", "c2-weights", "c2-q", "c2-selectivity", "c2-growth",
                         "c2-bias", "c2-initial", "c2-priors", "c2-init"), env)
  }))
  env$cfg2
}

opal_setup_quiet <- function(cfg) suppressMessages(suppressWarnings(opal_setup(cfg)))

# The refined model of the user article (chunks r-*), from the default
# starting values.
io_yft_refined_config <- function() {
  env <- new.env(parent = globalenv())
  suppressMessages(suppressWarnings(io_yft_eval_chunks(
    c("data", "r-biology", "r-weights", "r-q", "r-selectivity", "r-mirror", "r-growth",
      "r-bias"), env)))
  env$cfg_r
}
