# hrp2march

hrp2march is a deterministic twin of
[hrp2malaRia](https://github.com/OJWatson/hrp2malaRia), the
individual-based model of the spread of pfhrp2/3 deleted malaria
parasites under selection by rapid diagnostic tests. It follows the
expected population instead of simulating people, written in
[odin2](https://mrc-ide.github.io/odin2/) and compiled with
[dust2](https://mrc-ide.github.io/dust2/). A 20 year scenario takes well
under a minute on one core and gives prevalence, clinical, severe and
fatal malaria, and the deleted share of parasites, with RDT switches,
time-varying diagnostics, fevers and seasonality.

The twin’s version number follows the hrp2malaRia version it mirrors by
default (0.2.2), and `ibm_version = "0.2.3"` follows hrp2malaRia 0.2.3.

## Installation

The package compiles its model on installation, so it needs a C++
toolchain.

``` r

# install.packages("remotes")
remotes::install_github("OJWatson/hrp2march")
```

The dependencies dust2, monty, odin2 and malariaEquilibrium are not on
CRAN. They are installed from GitHub (mrc-ide) through the package’s
`DESCRIPTION`, or as binaries from the [mrc-ide
r-universe](https://mrc-ide.r-universe.dev).

## Example

``` r

library(hrp2march)

# the RDT misses deleted strains: they are selected for
pars <- hrp2march_parameters(EIR = 20, ft = 0.4, rdt_det = 0, n_age = 24, n_het = 3, K = 4)
run <- hrp2march_run(pars, days = 10 * 365, every = 30)
plot(run$out$day / 365, run$out$freq_strain, type = "l", xlab = "years", ylab = "deleted share of strains")
```

The default grid is finer (and slower to set up: tens of seconds). See
[`vignette("hrp2march")`](https://ojwatson.github.io/hrp2march/articles/hrp2march.md)
to get started.

## Articles

- [Getting
  started](https://ojwatson.github.io/hrp2march/articles/hrp2march.html):
  running the model and its inputs
- [How the twin is
  built](https://ojwatson.github.io/hrp2march/articles/model.html): the
  model and where it follows hrp2malaRia
- [Validation](https://ojwatson.github.io/hrp2march/articles/validation.html):
  the twin against a bank of hrp2malaRia runs

The checks behind the validation article are in `validation/`.

## Development

The model is `inst/odin/hrp2march_generator.R`. After changing it, run
`odin2::odin_package(".")` to regenerate `R/dust.R`, `R/cpp11.R`, `src/`
and `inst/dust/` (all committed), then `devtools::document()`.
