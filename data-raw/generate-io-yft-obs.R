# Writes data/io_yft_obs.rda: the observations of the simulated Indian Ocean
# yellowfin case (see ?io_yft_obs) as calendar-time long tables, an opal_data
# object (#247; dev/CONFIG-SPEC.md section 3).
#
# Source: data-raw/io-yft-ss3-data.ss, the observed-data part (lines 1-1775)
# of data.ss_new of the SS3 model in opal-sandbox
# (case-studies/io-yft/model-files/ss3/xx-io-yft-sim-iattc-sample-tree-4/,
# last changed in sandbox commit 389d0e37e5cd116bfbe6b360d9cfbd4274794d8f).
# Base R only: the package has no SS3 reader (converters are stage 4).
#
# Calendar (user decision, 2026-12-11): SS3 step k = 1..256 is calendar year
# 1952 + (k - 1) %/% 4, quarter (k - 1) %% 4 + 1, stored as `season` with an
# explicit seasons table (quarters from January).
#
# Run from the repository root (the paths are relative to it). The script loads
# the package source with pkgload; the repository's .Rprofile activates renv,
# which tries to reach CRAN, so run R without it:
#   Rscript --no-init-file data-raw/generate-io-yft-obs.R
# (with the libraries in R_LIBS_USER if pkgload is not on the default path).

pkgload::load_all(quiet = TRUE)

first_year <- 1952L
n_per_year <- 4L
top_edge <- 205 # top of the model length grid (len_upper of io_yft_data)

lines <- readLines("data-raw/io-yft-ss3-data.ss")
fields <- function(x) {
  x <- trimws(sub("#.*", "", x))
  as.numeric(strsplit(x, "[ \t]+")[[1]])
}
rows <- function(from, n) do.call(rbind, lapply(lines[from + seq_len(n) - 1L], fields))
find <- function(pattern, start = 1L) {
  which(grepl(pattern, lines) & seq_along(lines) >= start)[1]
}

# calendar ---------------------------------------------------------------
cal_year <- function(k) first_year + (k - 1L) %/% n_per_year
cal_season <- function(k) as.integer((k - 1L) %% n_per_year + 1L)

# fleets -----------------------------------------------------------------
fleet_names <- strsplit(lines[find("^fishing_gi_1%")], "%", fixed = TRUE)[[1]]
stopifnot(length(fleet_names) == 17L, fleet_names[17] == "llcpue")
fisheries <- fleet_names[1:16]

fleets <- data.frame(
  fleet = fleet_names,
  type = c(rep("fishery", 16), "survey"),
  # Decision, not stated in the file: data.ss_new says only "units of catch:
  # 2 = num". SS3 numbers are thousands of fish by convention (SS3 user
  # manual), which is also the model's default count_units and io_yft_data's.
  units = c(rep("1000s", 16), NA),
  label = NA_character_,
  area = NA_character_,
  stringsAsFactors = FALSE
)
fleets$label <- fleet_names

# catch: 256 lines of 16 fleets, then step and season --------------------
i <- find("^#_catch_biomass")
cm <- rows(i + 1L, 256L)
stopifnot(all(cm[, 17] == 1:256), all(cm[, 18] == 1))
catch <- do.call(rbind, lapply(1:16, function(f) {
  keep <- cm[, f] > 0
  data.frame(fleet = fisheries[f], year = cal_year(cm[keep, 17]),
             month = NA_integer_, season = cal_season(cm[keep, 17]),
             value = cm[keep, f], units = "1000s", stringsAsFactors = FALSE)
}))
catch$year <- as.integer(catch$year)

# index: one lognormal series, SE of log(obs) given -----------------------
i <- find("^#_year seas index obs err")
n_cpue <- as.integer(fields(lines[find("#_N_cpue_and_surveyabundance_observations")])[1])
stopifnot(n_cpue == 176L)
cp <- rows(i + 1L, n_cpue)
stopifnot(all(cp[, 3] == 17))
indices <- data.frame(
  index = "llcpue", fleet = "llcpue", year = as.integer(cal_year(cp[, 1])),
  month = NA_integer_, season = cal_season(cp[, 1]),
  value = cp[, 4], sd_log = cp[, 5], units = "numbers",
  stringsAsFactors = FALSE)

# length compositions: SS3's data length bins, plus bin to the grid top
i <- find("^#Yr Seas Flt/Svy Gender Part Nsamp")
n_len_obs <- as.integer(fields(lines[i - 1L])[1])
lower <- fields(lines[i - 2L])
stopifnot(length(lower) == 39L, n_len_obs == 1114L)
upper <- c(lower[-1], top_edge)
lc <- rows(i + 1L, n_len_obs)
stopifnot(all(lc[, 2] == 1), all(lc[, 4] == 0), all(lc[, 5] == 0),
          ncol(lc) == 6 + 39)
comp_rows <- function(fleet, step, nsamp, vec, lower, upper) {
  data.frame(fleet = fleet, type = "length", year = as.integer(cal_year(step)),
             month = NA_integer_, season = cal_season(step), sex = NA_character_,
             bin_lower = lower, bin_upper = upper,
             count = vec / sum(vec) * nsamp, bin_units = "cm",
             stringsAsFactors = FALSE)
}
len <- lapply(seq_len(nrow(lc)), function(r) {
  comp_rows(fleet_names[lc[r, 3]], lc[r, 1], lc[r, 6], lc[r, 7:45], lower, upper)
})

# generalised size compositions of the index fleet (SS3 sizefreq, method 1)
i <- find("^#_Sizefreq bins")
# SS3 marks the first bin with a negative sign (-30); the lower edge is 30
sf_bins <- abs(fields(lines[i + 1L]))
stopifnot(length(sf_bins) == 14L)
n_sf <- as.integer(fields(lines[i - 1L])[1])
stopifnot(n_sf == 127L)
sf <- rows(i + 3L, n_sf)
stopifnot(all(sf[, 1] == 1), all(sf[, 3] == 1), all(sf[, 4] == 17),
          all(sf[, 5] == 0), all(sf[, 6] == 0), ncol(sf) == 7 + 14)
sf_upper <- c(sf_bins[-1], top_edge)
size <- lapply(seq_len(nrow(sf)), function(r) {
  comp_rows("llcpue", sf[r, 2], sf[r, 7], sf[r, 8:21], sf_bins, sf_upper)
})
compositions <- do.call(rbind, c(len, size))
compositions <- compositions[order(compositions$fleet, compositions$year,
                                   compositions$season, compositions$bin_lower), ]
rownames(compositions) <- NULL

seasons <- data.frame(season = rep(1:4, each = 3), month = 1:12)

io_yft_obs <- opal_data(fleets = fleets, catch = catch, indices = indices,
                        compositions = compositions, seasons = seasons)
stopifnot(inherits(io_yft_obs, "opal_data"))
save(io_yft_obs, file = "data/io_yft_obs.rda", compress = "xz", version = 2)
