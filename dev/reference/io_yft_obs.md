# Indian Ocean yellowfin tuna (simulated) observations in calendar time

The observations behind
[io_yft_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/io_yft_data.md)
as the long tables of
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md):
catch, the longline abundance index and length compositions, dated in
calendar time with no model indices. `io_yft_data` holds the same
observations indexed by model step.

## Usage

``` r
io_yft_obs
```

## Format

An
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)
object: a list of the tables `fleets` (17 rows), `catch` (3642 rows),
`indices` (176 rows), `compositions` (45224 rows: 1114 fishery length
samples of 39 bins and 127 index size samples of 14 bins) and `seasons`
(12 rows).

## Source

Observed data of the SS3 model described in
[io_yft_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/io_yft_data.md),
prepared by `data-raw/generate-io-yft-obs.R` from
`data-raw/io-yft-ss3-data.ss`, a copy of the observed part of
`data.ss_new` in opal-sandbox (sandbox commit
389d0e37e5cd116bfbe6b360d9cfbd4274794d8f).

## Details

**Calendar.** The SS3 model runs 256 quarterly steps. Step `k` (1–256)
is calendar year `1952 + (k - 1) %/% 4` and quarter `(k - 1) %% 4 + 1`,
so the data cover 1952–2015. The quarter is the `season` of each row,
with an explicit `seasons` table of four seasons of three months from
January. The simulated data have no real calendar; 1952 is a convention.

**Fleets.** Sixteen fisheries (SS3 names such as `fishing_ll_1`) and one
survey, `llcpue`, which collected the index and its size compositions.
Catch is in numbers of fish (SS3 fleet catch units 2). The files do not
state a scale: `"1000s"` is the package's convention, SS3's usual one
(thousands of fish), the default `count_units` of the model and the
scale of
[io_yft_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/io_yft_data.md).
Zero catch is not stored: an absent catch row means no catch (a fleet
with no rows stays in `fleets`).

**Index.** One series, `llcpue`, quarterly from step 81 (1972 Q1). It is
a relative index, in numbers (`"numbers"`) with catchability estimated,
and `sd_log` is the standard error of log(index) that SS3 uses.
Quarterly rows put the survey at the middle of the quarter, as SS3's
survey timing of 0.5 within the step does. In stage 1a of the
configuration, observations are still evaluated at the start of the step
(`f = 0`); the quarter midpoint applies from stage 6.
[io_yft_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/io_yft_data.md)
splits the index into four quarterly series, each with its own
catchability, and scales each series by its mean (as the legacy fit
does); both are model choices and not part of the data.

**Compositions.** Length compositions of the fisheries are on SS3's 39
data length bins (5 cm from 10 cm to 195 cm, then 195–198 cm and a plus
group from 198 cm; SS3's population grid is finer, 2 cm),
`bin_units = "cm"`. `count` is the proportion times SS3's input sample
size (1114 samples); SS3's variance adjustment is configuration. The
plus group's upper edge, 205 cm, is the top of the model length grid (a
model choice carried in the data, to be settled with the composition-bin
handling of setup). The index fleet's generalised size compositions (127
samples, 14 bins from 30 cm, plus group from 160 cm) are on their own
bins.

## See also

[io_yft_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/io_yft_data.md),
[`opal_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_data.md)

## Examples

``` r
data(io_yft_obs)
opal_data(io_yft_obs)$fleets
#>              fleet    type units           label area
#> 1     fishing_gi_1 fishery 1000s    fishing_gi_1 <NA>
#> 2     fishing_gi_4 fishery 1000s    fishing_gi_4 <NA>
#> 3     fishing_hd_1 fishery 1000s    fishing_hd_1 <NA>
#> 4     fishing_ll_1 fishery 1000s    fishing_ll_1 <NA>
#> 5     fishing_ll_2 fishery 1000s    fishing_ll_2 <NA>
#> 6     fishing_ll_3 fishery 1000s    fishing_ll_3 <NA>
#> 7     fishing_ll_4 fishery 1000s    fishing_ll_4 <NA>
#> 8  fishing_other_1 fishery 1000s fishing_other_1 <NA>
#> 9  fishing_other_4 fishery 1000s fishing_other_4 <NA>
#> 10    fishing_bb_1 fishery 1000s    fishing_bb_1 <NA>
#> 11    fishing_ps_1 fishery 1000s    fishing_ps_1 <NA>
#> 12    fishing_ps_2 fishery 1000s    fishing_ps_2 <NA>
#> 13    fishing_ps_4 fishery 1000s    fishing_ps_4 <NA>
#> 14  fishing_trol_1 fishery 1000s  fishing_trol_1 <NA>
#> 15  fishing_trol_2 fishery 1000s  fishing_trol_2 <NA>
#> 16  fishing_trol_4 fishery 1000s  fishing_trol_4 <NA>
#> 17          llcpue  survey  <NA>          llcpue <NA>
if (FALSE) { # \dontrun{
plot(io_yft_obs)
} # }
```
