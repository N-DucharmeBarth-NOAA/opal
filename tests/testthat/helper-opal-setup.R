# Configurations for the opal_setup() tests (#243).

# The bundled 0.2.0 models as configurations (opal_from_legacy()), cached.
setup_legacy_sources <- function() {
  if (is.null(.opal_test_cache$setup_legacy_sources)) {
    quick <- opaka_quickstart_inputs()
    wcpo <- get_data("wcpo_bet", include_parameters = TRUE)
    .opal_test_cache$setup_legacy_sources <- list(
      opal_baseline = list(data = opal_baseline_data, parameters = opal_baseline_parameters,
                           map = opal_baseline_map,
                           calendar = list(first_year = 1952, dt = 0.25)),
      opakapaka = list(data = quick$data, parameters = quick$parameters, map = quick$map,
                       calendar = list(first_year = 1949, dt = 1)),
      wcpo_bet = list(data = wcpo$data, parameters = wcpo$parameters,
                      map = get_map(wcpo$parameters),
                      calendar = list(first_year = 1952, dt = 0.25)),
      io_yft = list(data = io_yft_data, parameters = io_yft_parameters, map = io_yft_map,
                    calendar = list(first_year = 1, dt = 0.25)))
  }
  .opal_test_cache$setup_legacy_sources
}

setup_legacy_config <- function(model = "opakapaka") {
  key <- paste0("setup_legacy_cfg_", model)
  if (is.null(.opal_test_cache[[key]])) {
    src <- setup_legacy_sources()[[model]]
    .opal_test_cache[[key]] <- suppressMessages(suppressWarnings(
      opal_from_legacy(src$data, src$calendar, src$parameters, src$map)))
  }
  .opal_test_cache[[key]]
}

# opal_setup() with its messages and warnings muffled.
setup_quiet <- function(cfg) suppressMessages(suppressWarnings(opal_setup(cfg)))

# The condition opal_setup() stops with.
setup_error <- function(cfg) {
  tryCatch(suppressMessages(suppressWarnings(opal_setup(cfg))),
           opal_setup_errors = function(e) e)
}

# A small default-preset configuration with biology (#246's biology()), or a
# skip before #246.
setup_small_config <- function(data, ...) {
  testthat::skip_if_not(exists("biology", mode = "function"), "needs biology() (#246)")
  bio <- biology(natural_mortality = 0.2, growth = c(Linf = 100, k = 0.2, t0 = 0),
                 growth_cv = c(0.1, 0.1), maturity = c(length_50 = 50, length_95 = 70),
                 length_weight = c(a = 1e-5, b = 3), steepness = 0.8)
  suppressMessages(suppressWarnings(opal_config(data, dt = 1, catch_method = "harvest_rate",
                                                biology = bio, ...)))
}
