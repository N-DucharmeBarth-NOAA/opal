# West Central Pacific Ocean Bigeye Tuna (WCPO BET) Assessment Data

A comprehensive list containing biological parameters, catch and CPUE
data, and Bayesian prior specifications prepared for RTMB (R Template
Model Builder) stock assessment modeling of western central Pacific
bigeye tuna.

## Usage

``` r
wcpo_bet_data
```

## Format

A list with 25 named elements combining dimensions, biological
parameters, observed data (catch and CPUE), and Bayesian priors for RTMB
model initialization.

## Source

Prepared from MFCL (Multifan-CL) model outputs and frequency files, with
biological parameters and priors derived from assessment modeling.

## Details

### Data structure (25 list elements)

**Age and time dimensions:**

- age_a:

  Vector of integer ages (1:40). Length = 40.

- n_age:

  Number of age classes (40).

- n_season:

  Number of seasons per year (1).

- n_fishery:

  Number of fisheries/fleets (15).

- n_year:

  Number of years in model (268, equivalent to 67 years x 4 quarters).

- first_yr:

  First year designation in model (1, representing 1952).

- last_yr:

  Last year designation in model (268, representing 2018).

- years:

  Vector of model years (1:268).

**Length structure:**

- len_bin_start:

  First length bin lower edge (10 cm).

- len_bin_width:

  Width of each length bin (2 cm).

- n_len:

  Total number of length bins (95).

**Catch data:**

- first_yr_catch:

  First year with catch data (1).

- catch_units_f:

  Numeric vector of unit codes by fishery (15 elements). 1 = metric tons
  (fisheries 8-14), 2 = thousands of fish (fisheries 1-7, 15).

- catch_obs_ysf:

  Three-dimensional array of observed catch (268 years x 1 season x 15
  fisheries). Dimensions follow (year, season, fishery). Units follow
  catch_units_f.

**CPUE data:**

- cpue_switch:

  Indicator for CPUE inclusion (1 = included).

- cpue_data:

  Tibble with 268 rows and 8 columns containing the standardized CPUE
  observations of one index:

  - `year`: Calendar year (1952-2018)

  - `month`: Quarter month (2, 5, 8, 11 for Q1-Q4)

  - `ts`: Sequential timestep (1-268)

  - `fishery`: Fleet identifier (15 in every row)

  - `metric`: Data type ("cpue")

  - `units`: Unit code (2 in every row)

  - `value`: Normalized CPUE observations

  - `se`: Log-space standard error of CPUE observations

**Biological parameters:**

- lw_a:

  Length-weight allometric coefficient (6.48e-05).

- lw_b:

  Length-weight allometric exponent (2.78).

- maturity:

  Maturity at length vector (95 elements). Ogive-based maturity
  probabilities by length bin.

- fecundity:

  Fecundity at length vector (95 elements). Relative fecundity by length
  bin.

- M:

  Natural mortality at age vector (40 elements). Age-specific
  instantaneous mortality rates.

**Growth reference ages:**

- A1:

  Age of the length `exp(log_L1)` (1).

- A2:

  Age of the length `exp(log_L2)` (40).

**Selectivity:**

- sel_type_f:

  Selectivity function type by fishery (15 elements). Integer codes
  representing selectivity curve shapes: 1 = logistic, 2 =
  double-normal, 3 = double Richards. Curves are evaluated on length;
  the optional `sel_basis_f` data element (1 = length, 2 = age)
  evaluates them on age instead (see
  [`get_selectivity()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_selectivity.md)).

**Priors:**

- priors:

  List of 8 Bayesian prior specifications, each containing:

  - `type`: Prior distribution type ("normal", etc.)

  - `par1`: First parameter (mean or location)

  - `par2`: Second parameter (std dev or scale)

  - `index`: Parameter index in the model

  Priors cover: log_B0, log_cpue_q, par_sel, log_L1, log_L2, log_k,
  log_CV1, log_CV2.

## Note

These are the raw MFCL inputs. `catch_obs_ysf` holds MFCL's
missing-catch code `-1` for fleet 12 in step 265 (2018 Q1); the engine
fishes it as zero.
[opal_baseline_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_data.md)
has it set to 0. The list has no compositions: add them from
[wcpo_bet_lf](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/wcpo_bet_lf.md)
and
[wcpo_bet_wf](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/wcpo_bet_wf.md)
with
[`prep_lf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_lf_data.md)
and
[`prep_wf_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/prep_wf_data.md),
after setting the weight bins (`wt_bin_start = 1`, `wt_bin_width = 1`,
`n_wt = 200`). With
[wcpo_bet_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/wcpo_bet_parameters.md)
the objective is not finite at the bundled `log_B0`;
[`get_data()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_data.md)
shows how to build the model. For a fitted example use
[opal_baseline_data](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_baseline_data.md).

## Examples

``` r
if (FALSE) { # \dontrun{
  data(wcpo_bet_data)
  str(wcpo_bet_data)
  # Access catch data
  head(wcpo_bet_data$cpue_data)
  # Get biological parameters
  wcpo_bet_data$M
} # }
```
