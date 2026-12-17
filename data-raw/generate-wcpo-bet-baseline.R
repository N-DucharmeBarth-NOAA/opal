# Build the bundled WCPO bigeye baseline: opal_baseline_{data,parameters,map,bounds}
# and opal_baseline (#321).
#
# The model is the retained 15-fishery diagnostic model presented to WCPFC SC22
# ("directional_moderate"). It uses the same data and the same 15 fleets as
# `wcpo_bet_*`; this script rebuilds it from those raw inputs. The SC22 results
# were made with opal 0.0.3 and their scripts are not in this repository, so the
# settings are written out below, ported from the cache that opal-documentation
# holds (assets/cached/bet/bet_reweight_directional_moderate/wf_index_results.rds).
# The package build never reads that cache. `OPAL_SC22_CACHE` points an optional
# check at it (see the end of the script).
#
# Differences from the raw MFCL inputs:
# * MFCL's missing-catch code -1 (fleet 12, step 265, 2018 Q1) is set to 0.
#   The engine fishes -1 as zero, so the objective is unchanged, but
#   `opal_check()` reports an invalid observed catch otherwise.
# * `opal_baseline_parameters` holds the SC22 *estimates* (the cache has no
#   separate start values), so a refit from them converges at once.
# * `opal_baseline_bounds` are the SC22 bounds: log_B0 [12, 22], log q [log(0.1), log(10)],
#   recruitment deviations +-5 and per-slot selectivity bounds. Under opal's
#   default bounds one selectivity slot moves past SC22's bound and the refit
#   fails the harvest-penalty check, so the model ships with its bounds.
#
# Run from the repository root (needs the dplyr, tidyr and RTMB packages):
#   Rscript --no-init-file data-raw/generate-wcpo-bet-baseline.R
# Expected objective at the stored estimates: 4087.164083.

suppressPackageStartupMessages({
  library(dplyr)
  if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) {
    pkgload::load_all(".", quiet = TRUE)
  } else {
    library(opal)
  }
})

# ---- SC22 settings (directional_moderate) -------------------------------

# Composition data: fleets used, and the input sample size divisor
# (`var_adjust`: effective N = raw N / var_adjust).
lf_fisheries  <- 8:14
wf_fisheries  <- c(1, 2, 3, 4, 6, 7, 15)
lf_var_adjust <- rep(400, 15L); lf_var_adjust[c(8, 10)] <- c(25000, 1600)
wf_var_adjust <- rep(10000, 15L); wf_var_adjust[c(3, 6, 7)] <- 40000

# Four seasonal CPUE indices (one per quarter, each with its own q), assigned in
# the order of the rows of `wcpo_bet_data$cpue_data`.
n_index <- 4L

# Selectivity: estimated slots of `par_sel` (15 fleets x 6 slots), numbered in
# the order of the estimated vector; NA slots are fixed at the values of
# `par_sel_fixed` below.
map_sel <- matrix(c(13, 14, 15, 17, NA, 20, 21, 1, 2, 4, 6, 8, 10, 11, 12, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, 7, NA, NA, NA, NA, NA, NA, NA, 18, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, 16, 19, NA, NA, NA, NA, 3, 5, NA, 9, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA), nrow = 15L, ncol = 6L)

# Fixed `par_sel` slots (NA where `map_sel` estimates the slot). These are not the
# `wcpo_bet_parameters` values: SC22 shifted the fixed slots of columns 3 and 4
# by -4.0098066 (rule not recorded), so they are written out as stored.
par_sel_fixed <- matrix(c(NA, NA, NA, NA, -0.75358482742052402, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, -5, -5, -5, -5, -5, -5, -5, -5, -5, -5, NA, -5, -5, -5, -1.1036870635861351, -1.8011827944002672, -1.7950527944002665, -1.5082627944002667, NA, -14.681542794400267, -1.3115427944002667, -1.7718727944002666, -3.9660327944002667, -2.388742794400267, -3.7423427944002672, 0, -5.8130027944002673, -1.4023527944002669, -3.299802794400267, 0, -11.323032794400266, -12.640752794400267, NA, NA, -8.7224617944002674, -1.4675827944002666, -1.0814227944002672, -3.5627127944002668, NA, NA, 0, NA, -4.0231027944002671, -3.501122794400267, 0, -9, -9, -9, -9, -9, -9, -9, -9, -9, -495, 0, -9, -9, -9, 0, 0.99870000000000003, 1.4567600000000001, -495, -495, 5.8491, 0.88961100000000004, -1.2924800000000001, -9, -9, -9, 0, -9, -9, -9, 0), nrow = 15L, ncol = 6L)

# Estimates (SC22 maximum likelihood), full precision.
est <- list(
  log_B0 = 13.67967842306313,
  log_cpue_q = c(0.066135330705908463, -0.12567036860560901, -0.10100472525941033, 0.075223512236534937),
  par_sel = c(
    -0.83839139455787715, -0.71259933516977025, -2.950636273482715,
    -1.2622339174096855, -2.683327592931406, 1.7230060940112777,
    -0.047033684709760305, -0.86706689835517747, -2.9938678466013018,
    -0.52008024084435411, -1.0487778852765863, -0.1635217615023225,
    0.070221986099738426, 0.19993688158210612, 1.1263535875269743,
    -6.6333184332803761, 0.47330003336794479, -2.4617891165600208,
    -6.6333184332803761, 0.73859923799209903, 0.28572800282528565),  # by slot number in `map_sel`
  rdev_y = c(
    0.11967822046408008, 0.15926247668757507, 0.2112769445017606,
    0.26772340392926963, 0.31737574052563905, 0.35602370824523522,
    0.38765797838609478, 0.41658492149337528, 0.44572974434539459,
    0.47788619003814004, 0.50832238803052976, 0.51337491694924853,
    0.4634572285517416, 0.36803365687628992, 0.2670833188772872,
    0.18538625314080392, 0.11852614437090002, 0.054824512285683635,
    -0.0057592485558106993, -0.056650429833961312, -0.093995273052845787,
    -0.11910010582125363, -0.13404965530800714, -0.14014823074013805,
    -0.14128578605642392, -0.14329019033591137, -0.14868771618866433,
    -0.15753924333981176, -0.16993225312529023, -0.18240245843841679,
    -0.18924550456283459, -0.18539274721082352, -0.16893905262529105,
    -0.1461809481607145, -0.13099630683990457, -0.13641614960682116,
    -0.16679651198089185, -0.2104485117461514, -0.24554462790773166,
    -0.25972528122693916, -0.25685470744368555, -0.2437221027447285,
    -0.2227859129273041, -0.19457607691285053, -0.16553863024373033,
    -0.15140719039298306, -0.16751007158926245, -0.20088655031471558,
    -0.19664092862737437, -0.10181559683119627, -0.06923667458065505,
    -0.32468923596474936, -0.34044305509760181, -0.32369033907679168,
    -0.30885372230581348, -0.36227673329189303, -0.33037429617175695,
    -0.28332004433381258, -0.21614072549336977, -0.13976241069868681,
    -0.24693761067370554, -0.41946145312208655, -0.4719531937850574,
    -0.59135561960291583, -0.63590501063844529, -0.55890694216471992,
    -0.45139301970676493, -0.57513378259672332, -0.5190382957325862,
    -0.26963368105609442, 0.28104779608951896, -0.12764089319285107,
    -0.24421908671889103, -0.40979138289053596, -0.57302269362822134,
    -0.61464228086552586, -0.6056504075652861, -0.49132100794367539,
    -0.26589308727084443, -0.41858108166573704, -0.50750874688391689,
    -0.45044360805597311, -0.4168451023425267, -0.40296219112840137,
    -0.30566811889171563, -0.10615903729107931, -0.021682383352647293,
    -0.25324845765049675, -0.23120376020480282, -0.21972557521381991,
    -0.20784878378446278, -0.16326398418286428, 0.16830136164658344,
    0.12700719201040106, -0.18066616053774889, -0.22396420722058114,
    -0.32415837023625171, -0.41504583296311659, -0.41027769232723216,
    -0.36831061890423117, -0.34737408188472096, -0.3284214520758636,
    -0.37322835505031093, -0.48473536200497797, -0.56155064792939136,
    -0.66615003275963802, -0.69318199275512804, -0.6732551498233692,
    -0.63871618105151129, -0.56817070417425597, -0.47726910710325859,
    -0.39017312102586865, -0.31187238550766144, -0.25549158756639329,
    -0.21498033862190122, -0.21915669797761805, -0.21478998894563386,
    -0.15526788007104397, -0.10061229023444043, -0.20410933083182881,
    -0.14615994278991515, -0.1271762243446348, -0.14487518645104069,
    -0.16648427586000686, -0.18016712969757057, -0.16760934104502384,
    -0.12984649666862119, -0.17122429173279907, -0.12641542864789021,
    -0.10679390858286135, -0.041140270286135268, 0.070524127767120207,
    0.095673040730069658, -0.050503544388260144, -0.11699835993323769,
    -0.22288761190838388, -0.29672628537277901, -0.32315303613880342,
    -0.31993100516258105, -0.24721120703820279, -0.14167665474618094,
    -0.09544158016386603, 0.61357768846519978, 0.34949816820409235,
    0.15206699172690938, 0.14337852281561242, 0.40103258553457238,
    0.049481241219335899, 0.016353552029668851, 0.021389042727265051,
    0.083842537182517121, 0.16481697512181626, 0.20534737326760796,
    0.25765491905820559, 0.21360847142233216, 0.11173783756207652,
    -0.0084138625995458741, -0.04927161008852729, 0.044330338700314303,
    0.0338581701110275, 0.079775286880278906, 0.21190636715612512,
    0.2566105537117222, -0.24212243791464341, -0.34981484043866318,
    -0.17230327020036676, -0.19495394178187248, -0.30779096339698836,
    -0.15084856278585002, 0.12335343991211606, 0.74595829155565574,
    0.43235272121379947, 0.45681574545490755, 0.28646288142316706,
    0.12930863599295109, 0.13758748549834826, 0.20057368551965743,
    0.22757448935242267, 0.39967702186544812, -0.014564930068944659,
    -0.11354007082447906, -0.13799145527171786, 0.0015407695803697132,
    0.21072297671174436, 0.46377748006141256, 0.43722570029559754,
    0.1695006560424408, 0.014526237782302788, -0.035299806742346118,
    0.084279788177975254, 0.53254220766360949, 0.5574509411347921,
    0.50888819318379264, 0.54111637182584627, 0.53008213109287117,
    0.23163269206814499, 0.013055669019204295, -0.085500588860414353,
    -0.023406545428141072, 0.13041602753088358, 0.41768826751143612,
    0.71389700789369204, 0.3774426957333431, 0.03733469771426693,
    -0.089081552729044111, -0.086874213560788255, 0.074068523452585716,
    0.28708562934663862, 0.66985232543244144, 0.81691549595943902,
    0.24270599478100696, 0.089501844068060152, 0.059077119107811285,
    0.081388490278219275, 0.16958195648413904, 0.28384847338687302,
    0.28717876264265513, 0.057807647832458793, 0.049214802772930465,
    0.14126505002330234, 0.36741096481370444, 0.41134962651360174,
    0.1991578625054321, 0.091554835352448447, 0.0094682720589072556,
    0.010809947271062237, 0.085331161304949957, 0.26389610419386189,
    0.46409726828940201, 0.46022220095318289, 0.19497367262666412,
    0.060434521488075071, 0.10900827490617464, 0.05542374346674965,
    0.11040831236852347, 0.02374740262367497, 0.011597331680976361,
    0.19944276393457502, 0.31430033546976988, 0.39778853053589014,
    1.0948160337441157, 0.70261202808789391, 0.45253590395827731,
    0.47646934513031364, 0.35833981286853378, 0.24907163195958551,
    0.26400513089680983, 0.14426507028629493, -0.035771410492226874,
    0.12796848689801965, -0.00067623149155655057, 0.033821698026784738,
    0.13521942523930391, 0.36241171506861558, 0.28522404882998087,
    0.1602652674964932, 0.17784602812666589, 0.35761621488392409,
    0.27289471316137881, -0.012968541998384169, 0.099269972716125601,
    0.25323540400443151, 0.12676267527557997, -0.084321672294455641,
    -0.043801833072016343, 0.025627162001154349, -0.014766511536345358,
    -2.2843522889215571e-08))

# Bounds. The selectivity bounds are by slot number in `map_sel`.
sel_lower <- c(-1.7211924033860029, -1.7211924033860029, -6.6333184332803761, -1.7211924033860029, -6.6333184332803761, -1.8136906252750291, -17.825316955164407, -1.7211924033860029, -6.6333184332803761, -1.7211924033860029, -1.7211924033860029, -1.8136906252750291, -1.7211924033860029, -1.7211924033860029, -1.7211924033860029, -6.6333184332803761, -1.7211924033860029, -6.6333184332803761, -6.6333184332803761, -1.7211924033860029, -1.7211924033860029)
sel_upper <- c(1.7230060940112777, 1.7230060940112777, -0.019612794400266864, 1.7230060940112777, -0.019612794400266864, 1.7230060940112777, 2.204801701222058, 1.7230060940112777, -0.019612794400266864, 1.7230060940112777, 1.7230060940112777, 1.7230060940112777, 1.7230060940112777, 1.7230060940112777, 1.7230060940112777, -0.019612794400266864, 1.7230060940112777, -0.019612794400266864, -0.019612794400266864, 1.7230060940112777, 1.7230060940112777)

# ---- Build the data -----------------------------------------------------

data <- opal::wcpo_bet_data
data$n_index <- n_index
data$cpue_data$index <- rep(seq_len(n_index), length.out = nrow(data$cpue_data))

wide <- function(x) {
  x |>
    tidyr::pivot_wider(id_cols = c(fishery, year, month, ts), names_from = bin,
                       values_from = value, values_fill = 0) |>
    dplyr::arrange(fishery, ts)
}
data <- prep_lf_data(data, wide(opal::wcpo_bet_lf), lf_keep_fisheries = lf_fisheries,
                     lf_var_adjust = lf_var_adjust)
data$lf_switch <- 1L
data$wt_bin_start <- 1
data$wt_bin_width <- 1
data$n_wt <- 200L
data <- prep_wf_data(data, wide(opal::wcpo_bet_wf), wf_keep_fisheries = wf_fisheries,
                     wf_var_adjust = wf_var_adjust, wf_switch = "multinomial")
data$priors <- list()  # no priors, as in SC22

# MFCL's missing-catch code (-1) is no catch.
bad <- which(data$catch_obs_ysf < 0, arr.ind = TRUE)
stopifnot(nrow(bad) == 1L, bad[1L, 1L] == 265L, bad[1L, ncol(bad)] == 12L)  # step 265, fleet 12
data$catch_obs_ysf[data$catch_obs_ysf < 0] <- 0

# ---- Parameters and map -------------------------------------------------

w <- opal::wcpo_bet_parameters
stopifnot(identical(is.na(par_sel_fixed), !is.na(map_sel)))
par_sel <- par_sel_fixed
par_sel[!is.na(map_sel)] <- est$par_sel[map_sel[!is.na(map_sel)]]
parameters <- list(
  log_B0         = est$log_B0,
  log_h          = as.numeric(w$log_h),
  log_sigma_r    = as.numeric(w$log_sigma_r),
  log_cpue_q     = est$log_cpue_q,
  cpue_creep     = rep(as.numeric(w$cpue_creep), n_index),
  log_cpue_tau   = rep(log(1e-8), n_index),  # index CV is the only error
  log_cpue_omega = rep(as.numeric(w$log_cpue_omega), n_index),
  log_lf_tau     = rep(log(0.1), data$n_fishery),
  log_wf_tau     = rep(0, data$n_fishery),
  log_L1         = as.numeric(w$log_L1),
  log_L2         = as.numeric(w$log_L2),
  log_k          = as.numeric(w$log_k),
  log_CV1        = as.numeric(w$log_CV1),
  log_CV2        = as.numeric(w$log_CV2),
  par_sel        = par_sel,
  rdev_y         = est$rdev_y)

na <- function(n) factor(rep(NA, n))
map <- list(
  log_h          = factor(NA),
  log_sigma_r    = factor(NA),
  log_cpue_q     = factor(seq_len(n_index)),
  cpue_creep     = na(n_index),
  log_cpue_tau   = na(n_index),
  log_cpue_omega = na(n_index),
  log_lf_tau     = na(data$n_fishery),
  log_wf_tau     = na(data$n_fishery),
  log_L1         = factor(NA),
  log_L2         = factor(NA),
  log_k          = factor(NA),
  log_CV1        = factor(NA),
  log_CV2        = factor(NA),
  par_sel        = factor(map_sel),
  rdev_y         = factor(seq_along(est$rdev_y)))

# ---- Bounds, in the order of the estimated parameters --------------------

n_rdev <- length(est$rdev_y)
opal_baseline_bounds <- list(
  lower = c(log_B0 = 12, rep(log(0.1), n_index), sel_lower, rep(-5, n_rdev)),
  upper = c(log_B0 = 22, rep(log(10), n_index), sel_upper, rep(5, n_rdev)))
names(opal_baseline_bounds$lower) <- names(opal_baseline_bounds$upper) <-
  c("log_B0", rep("log_cpue_q", n_index), rep("par_sel", length(sel_lower)),
    rep("rdev_y", n_rdev))

# ---- Check and save ------------------------------------------------------

assessment <- opal_obj(data = data, parameters = parameters, map = map)
obj <- opal_rtmb(assessment, fresh = TRUE)
stopifnot(identical(names(obj$par), names(opal_baseline_bounds$lower)))
set.seed(123)
t_fn <- system.time(nll <- obj$fn(obj$par))
t_gr <- system.time(gr <- obj$gr(obj$par))
# Median timings over 20 evaluations at slightly perturbed parameters (avoids the
# tape's caching), as the baseline.qmd comparison does with bench::mark().
timed <- function(fun) {
  par1 <- obj$par
  stats::median(vapply(seq_len(20), function(i) {
    system.time(fun(par1 + stats::runif(length(par1), -1e-10, 1e-10)))[["elapsed"]]
  }, numeric(1)))
}
fn_median <- timed(obj$fn)
gr_median <- timed(obj$gr)
# The report at the stored estimates (after the timing runs, report() with no
# argument would use the last perturbed vector).
rep <- obj$report(obj$par)
cat("objective at the stored estimates:", format(nll, digits = 10), "\n")
stopifnot(abs(nll - 4087.164083) < 1e-5)
cat("max |gradient|:", format(max(abs(gr)), digits = 3), "\n")

# Optional: compare with opal-documentation's SC22 cache (not needed to build).
cache <- Sys.getenv("OPAL_SC22_CACHE", unset = "")
if (nzchar(cache) && file.exists(cache)) {
  r <- readRDS(cache)[[1]]
  stopifnot(identical(unname(r$fit$bounds$lower), unname(opal_baseline_bounds$lower)),
            identical(unname(r$fit$bounds$upper), unname(opal_baseline_bounds$upper)),
            identical(r$fit$map, map))
  p <- r$par_list; attr(p, "check.passed") <- NULL
  stopifnot(identical(p, parameters))
  d <- r$fit$data
  same <- vapply(names(d), function(n) identical(d[[n]], data[[n]]), logical(1))
  cat("data fields differing from the cache:", names(d)[!same], "\n")
}

opal_baseline_data <- data
opal_baseline_parameters <- parameters
opal_baseline_map <- map
opal_baseline <- list(
  timestamp    = Sys.time(),
  description  = "WCPO bigeye, SC22 retained model (directional_moderate)",
  platform     = .Platform$OS.type,
  opal_version = as.character(utils::packageVersion("opal")),
  dimensions   = list(n_year = data$n_year, n_age = data$n_age,
                      n_fishery = data$n_fishery, n_season = data$n_season,
                      n_len = data$n_len, n_lf = data$n_lf, n_wt = data$n_wt,
                      n_wf = data$n_wf),
  nll          = nll,
  gradient     = gr,
  max_gr       = max(abs(gr)),
  timing       = list(fn_elapsed = t_fn[["elapsed"]], gr_elapsed = t_gr[["elapsed"]],
                      fn_median = fn_median, gr_median = gr_median),
  report       = rep[c("number_ysa", "spawning_biomass_y", "catch_pred_fya",
                       "catch_pred_ysf", "hrate_ysa", "hrate_ysfa", "sel_fya",
                       "lp_prior", "lp_penalty", "lp_rec", "lp_cpue", "lp_lf",
                       "lp_wf")],
  par_values   = obj$par)

for (nm in c("opal_baseline_data", "opal_baseline_parameters", "opal_baseline_map",
             "opal_baseline_bounds", "opal_baseline")) {
  save(list = nm, file = file.path("data", paste0(nm, ".rda")), compress = "xz",
       version = 2)
}
cat("saved data/opal_baseline*.rda\n")
