# 'Opakapaka Stock Assessment Data

A comprehensive list containing biological parameters, catch and CPUE
data, and Bayesian prior specifications prepared for RTMB (R Template
Model Builder) stock assessment modeling. Extracted from a Stock
Synthesis 3 (SS3) model and converted to opal data conventions.

## Usage

``` r
opaka_data
```

## Format

A named list combining dimensions, biological parameters, observed data
(catch and CPUE), and Bayesian priors for RTMB model initialization.

## Source

Extracted from Stock Synthesis 3 (SS3 v3.30.19) model input files
(`data_echo.ss_new`, `control.ss_new`). Historical data only
(1949-2023), forecast period excluded. The SS3 model is from the
Opaka_simulation project of the NOAA Pacific Islands Fisheries Science
Center (<https://github.com/noaa-pifsc/Opaka_simulation>; report by M.
Oshima, M. Nadon, J. Syslo, H. Ma and F. Carvalho). It is a
single-species model developed for research and to support the
assessment of the main Hawaiian Islands Deep 7 bottomfish complex (Syslo
et al. 2024); it has not been used for management.

## Details

### Data structure

**Age and time dimensions:**

- age_a:

  Vector of integer ages (1:44). Length = 44. Internal opal ages mapping
  to SS3 ages 0-43 (opal age `i` = SS3 age `i - 1`).

- n_age:

  Number of age classes (44).

- n_season:

  Number of seasons per year (1).

- n_fishery:

  Number of fisheries/fleets (3).

- n_year:

  Number of years in model (75, representing 1949-2023).

- first_yr:

  First year designation in model (1, representing 1949).

- last_yr:

  Last year designation in model (75, representing 2023).

- years:

  Vector of model years (1:75).

**Length structure:**

- len_bin_start:

  First length bin lower edge (5 cm).

- len_bin_width:

  Width of each length bin (5 cm).

- n_len:

  Total number of length bins (17).

**Catch data:**

- first_yr_catch:

  First year with catch data (1).

- catch_units_f:

  Numeric vector of unit codes by fishery (3 elements). All fisheries
  use units = 1 (biomass).

- catch_obs_ysf:

  Three-dimensional array of observed catch (75 years x 1 season x 3
  fisheries). Dimensions follow (year, season, fishery). Fleet 3
  (ResFish survey) has zero catch.

**CPUE data:**

- cpue_switch:

  Indicator for CPUE inclusion (1 = included).

- n_index:

  Number of CPUE indices (2).

- cpue_data:

  Tibble with 82 rows and 9 columns containing CPUE observations from
  two fleets:

  - `year`: Calendar year (1949-2023)

  - `month`: Observation month (7 for Comm fleet, 1 for ResFish)

  - `ts`: Sequential timestep (1-75)

  - `fishery`: Fleet identifier (1 = Comm, 3 = ResFish)

  - `index`: Integer index identifier (1 for Comm, 2 for ResFish)

  - `metric`: Data type ("cpue")

  - `units`: Unit code (1 for biomass)

  - `value`: CPUE observations

  - `se`: Log-space standard error (0.0001 in every row)

  Comm fleet (fleet 1) covers 1949-2023 (75 obs). ResFish survey
  (fleet 3) covers 2017-2023 (7 obs).

**Biological parameters:**

- lw_a:

  Length-weight allometric coefficient (1.75e-05).

- lw_b:

  Length-weight allometric exponent (2.99).

- maturity:

  Maturity at length vector (17 elements). Logistic maturity
  probabilities at each data length bin midpoint (Mat50 = 40.7 cm, slope
  = -2.26).

- fecundity:

  Fecundity at length vector (17 elements). Fecundity equals weight at
  each length bin midpoint (fecundity option: eggs = Wt).

- M:

  Natural mortality at age vector (44 elements). Constant instantaneous
  rate (0.135) across all ages.

**Growth reference ages (Schnute parameterization):**

- A1:

  Reference age for L1 (1). Corresponds to SS3 age 0.

- A2:

  Reference age for L2 (44 = n_age). Corresponds to SS3 age 43.

**Selectivity:**

- sel_type_f:

  Selectivity function type by fishery (3 elements). Integer codes: 1 =
  logistic, 2 = double-normal, 3 = double Richards. Curves are evaluated
  on length; the optional `sel_basis_f` data element (1 = length, 2 =
  age) evaluates them on age instead (see
  [`get_selectivity()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/get_selectivity.md)).

**Priors:**

- priors:

  List of 8 Bayesian prior specifications, each containing:

  - `type`: Prior distribution type ("normal" for all)

  - `par1`: First parameter (the mean, 0 for all)

  - `par2`: Second parameter (the standard deviation, 0.2 for all)

  - `index`: Position in this list of priors, not in
    [opaka_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_parameters.md)

  Priors cover: log_B0, log_cpue_q, par_sel, log_L1, log_L2, log_k,
  log_CV1, log_CV2.

### Fleet definitions

- Fleet 1 (Comm):

  Commercial fishery. Catch fleet with logistic selectivity. CPUE and
  length composition data available 1949-2023.

- Fleet 2 (Non_comm):

  Non-commercial fishery. Catch fleet with logistic selectivity (fixed
  parameters). Catch data only, no CPUE or compositions.

- Fleet 3 (ResFish):

  Research fishery survey. Survey fleet with double-normal selectivity.
  CPUE and length composition data available 2017-2023.

### Growth conversion

Growth parameters were converted from the SS3 standard von Bertalanffy
parameterization (L_at_Amin = 6.0 at age 0, Linf = 67.5 at age 999, k =
0.242) to the opal Schnute parameterization with A1 = 1 and A2 = n_age.
The conversion is exact to machine precision (~1e-14). The VB growth
coefficient k is unchanged between parameterizations.

## Note

These are raw inputs:
[`opal_obj()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opal_obj.md)
does not build them as they are.
[`opaka_quickstart_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_quickstart_inputs.md)
makes the model's data list from them: it sets the ages to 0-43
(`age_a`, `min_age`, and `A1` and `A2` with them), adds the sex ratio,
the length compositions of
[opaka_lf](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_lf.md)
and the recruitment bias adjustment, and replaces `priors`, whose
indices do not match the parameter list.

## References

Syslo, J., Oshima, M., Ma, H., Ducharme-Barth, N., Nadon, M. and
Carvalho, F. 2024. Benchmark stock assessment for the main Hawaiian
Islands Deep 7 bottomfish complex in 2024 with catch projections through
2029. NOAA Tech. Memo. NMFS-PIFSC-157.
[doi:10.25923/5ssg-8d54](https://doi.org/10.25923/5ssg-8d54)

## See also

[`opaka_quickstart_inputs()`](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_quickstart_inputs.md)
for the model inputs made from these data,
[opaka_parameters](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_parameters.md)
for the parameter values,
[opaka_lf](https://n-ducharmebarth-noaa.github.io/opal/dev/reference/opaka_lf.md)
for length frequency composition data.

## Examples

``` r
if (FALSE) { # \dontrun{
  data(opaka_data)
  str(opaka_data)
  # Access catch data
  head(opaka_data$cpue_data)
  # Get biological parameters
  opaka_data$M
  # Check dimensions
  cat("Ages:", opaka_data$n_age, "\n")
  cat("Years:", opaka_data$n_year, "\n")
  cat("Fleets:", opaka_data$n_fishery, "\n")
  cat("Length bins:", opaka_data$n_len, "\n")
} # }
```
