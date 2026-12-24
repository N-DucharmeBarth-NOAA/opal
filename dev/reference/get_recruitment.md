# Calculate recruitment

Computes recruitment from the Beverton-Holt curve (Beverton and Holt
1957), with log-normal deviations and the bias correction
`-bias_adj * sigma_r^2 / 2`.

## Usage

``` r
get_recruitment(sbio, rdev, B0, alpha, beta, sigma_r = 0.6, bias_adj = 1)
```

## Arguments

- sbio:

  Spawning biomass.

- rdev:

  Recruitment deviations.

- B0:

  Unfished biomass.

- alpha, beta:

  Beverton-Holt stock recruitment parameters.

- sigma_r:

  Lognormal SD of recruitment deviations.

- bias_adj:

  Bias adjustment scalar (typically year-specific) applied to the
  lognormal correction term.

## Value

Recruitment value (numeric).

## References

Beverton, R.J.H. and Holt, S.J. 1957. On the dynamics of exploited fish
populations. Fishery Investigations Series II, 19. Reprinted 1993,
[doi:10.1007/978-94-011-2106-4](https://doi.org/10.1007/978-94-011-2106-4)

Mace, P.M. and Doonan, I.J. 1988. A generalised bioeconomic simulation
model for fish population dynamics (the steepness form of the curve).
New Zealand Fisheries Assessment Research Document 88/4.
