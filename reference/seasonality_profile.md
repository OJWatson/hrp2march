# Annual seasonal profile from Fourier terms

The daily profile of mosquito emergence over a year, built from the
Fourier terms of rainfall as `hrp2malaRia`'s `seasonality()` builds it:
the terms are summed over the 365 days of the year, normalised to a mean
of 1 and floored at 0.001. Give the result to
[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md)
as `season`.

## Usage

``` r
seasonality_profile(ss)
```

## Arguments

- ss:

  the 7 Fourier terms of rainfall: the intercept, then the cosine and
  sine terms of the first, second and third harmonics (in the order
  `a0, a1, b1, a2, b2, a3, b3`: `hrp2malaRia`'s `ss`, and the
  `seasonal_a0` ... `seasonal_b3` rows of its `DRC` data).

## Value

365 daily multipliers of mosquito emergence for the days of the year
1-365.

## Examples

``` r
# Haut-Katanga's terms from `hrp2malaRia`'s DRC data
ss <- c(0.2854, 0.3200, 0.0413, 0.0058, 0.0118, -0.0318, -0.0276)
season <- seasonality_profile(ss)
range(season)
#> [1] 0.001000 2.035965
which.max(season)
#> [1] 356
```
