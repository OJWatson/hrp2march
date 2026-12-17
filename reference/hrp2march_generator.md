# The compiled model

The `odin2` generator of the twin, compiled when the package is
installed from `inst/odin/hrp2march_generator.R`.
[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md)
uses it. It can also be given to
[`dust2::dust_system_create()`](https://mrc-ide.github.io/dust2/reference/dust_system_create.html)
with the output of
[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md),
to work with the system directly (for example to set the state or read a
different set of variables).

## Format

A `dust_system_generator`.

## See also

[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md),
[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md)

## Examples

``` r
pars <- hrp2march_parameters(EIR = 20, n_age = 12, n_het = 2, K = 3)
sys <- dust2::dust_system_create(hrp2march_generator, pars, n_particles = 1)
dust2::dust_system_set_state_initial(sys)
dust2::dust_system_run_to_time(sys, 30)
```
