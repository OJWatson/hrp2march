# Getting started with hrp2march

[`hrp2march`](https://github.com/OJWatson/hrp2march) is a deterministic
version of [`hrp2malaRia`](https://github.com/OJWatson/hrp2malaRia), the
individual-based model (IBM) of the spread of pfhrp2/3 deleted malaria
parasites under selection by rapid diagnostic tests (RDTs). It follows
the average of the IBM’s population instead of simulating people, so a
20 year scenario is one run of well under a minute and gives one answer,
with no seeds. One model gives prevalence, clinical, severe and fatal
malaria, and the deleted share of the parasites, and it can switch
diagnostics part-way through a scenario.

The twin’s version number follows the `hrp2malaRia` version it mirrors
by default. The [model
article](https://ojwatson.github.io/hrp2march/articles/model.html) on
the package site describes how it is built, and the [validation
article](https://ojwatson.github.io/hrp2march/articles/validation.html)
compares it with a bank of IBM runs.

## A first run

[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md)
builds the inputs of one run, including the start state, and
[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md)
runs them. The start is the model’s equilibrium at the transmission you
ask for, with 6% of strains deleted. `EIR` is `hrp2malaRia`’s annual EIR
input, and `ft` the share of fevers for which treatment is sought. With
`rdt_det = 0` an RDT never detects a host that carries only deleted
strains, so a clinical case with deleted strains alone goes untreated
(unless microscopy or non-adherence to the test result treats it), and
deleted strains are selected for.

The default grid (`n_age = 120` age groups, `n_het = 5` biting classes
and `K = 5` strains) takes tens of seconds to set up and a few more to
run 20 years. This vignette uses a coarser grid so that it builds
quickly.

``` r

grid <- list(n_age = 24, n_het = 3, K = 4)
pars <- do.call(hrp2march_parameters, c(list(EIR = 20, ft = 0.4, rdt_det = 0), grid))
run <- hrp2march_run(pars, days = 10 * 365, every = 30)
```

`run$out` has one row per saved day. Here, one every 30 days.

``` r

head(run$out[c("day", "freq_strain", "pfpr_210", "inc_all", "sev_all")])
#>   day freq_strain  pfpr_210     inc_all      sev_all
#> 1  30  0.06019170 0.4210183 0.001804706 2.224727e-05
#> 2  60  0.06046416 0.4218998 0.001806063 2.226432e-05
#> 3  90  0.06076729 0.4225644 0.001807095 2.227646e-05
#> 4 120  0.06108959 0.4230597 0.001807709 2.228292e-05
#> 5 150  0.06142391 0.4234305 0.001808089 2.228625e-05
#> 6 180  0.06176576 0.4237109 0.001808331 2.228779e-05
```

``` r

par_default()
plot(run$out$day / 365, run$out$freq_strain, type = "l", lwd = 2, ylim = c(0.05, 0.12),
     xlab = "years", ylab = "deleted share of strains")
```

![Deleted share of strains rising over ten
years](hrp2march_files/figure-html/first-plot-1.png)

The outputs are:

| Output | Meaning |
|----|----|
| `freq_strain` | deleted share of the strains carried by hosts |
| `freq_res`, `freq_inoc` | deleted share of the infectious reservoir, and of new inoculations |
| `prev_all`, `prev_u5`, `pfpr_210`, `pcr_210`, `pcr_all` | prevalence of infection (all ages, under 5), and microscopy and PCR prevalence in 2-10 year olds and in all ages |
| `inc_all`, `inc_u5`, `mono_clin` | clinical cases per person per day (all ages, under 5), and the share of cases carrying only deleted strains |
| `sev_all`, `sev_u5`, `dth_all`, `dth_u5` | severe cases and deaths per person per day |
| `eir_yr`, `eir_adult`, `eir_expected` | annual EIR |
| `S_tot` … `P_tot`, `N_tot` | share of the population in each state, and the total (1) |
| `mstr_D` … `mstr_T` | mean strains per host in each infected state |
| `mic_use`, `mono_win`, `trig` | microscopy use in force, the switch window’s share of deletion-only cases, and the day the switch triggered |

[`?hrp2march_run`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md)
gives each definition. Rates are per person per day, so multiply by 365
for a year. `run$state` is the final state: pass it as `state` to
[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md)
to continue the run.

## Strength of selection

Three diagnostics decide how often a deletion-only case is treated:
`rdt_det`, the chance the RDT detects it, `microscopy_use`, the share of
cases tested by microscopy, and `rdt_nonadherence`, the share of
negative results treated anyway. `fitness` weights the deleted strains’
share of new infections relative to wild-type, and `init_freq` sets
their starting share. Here are three levels of selection, from strong,
where the RDT misses every deletion-only case, to weak.

``` r

levels <- list(strong = list(rdt_det = 0, microscopy_use = 0, rdt_nonadherence = 0),
               central = list(rdt_det = 0.25, microscopy_use = 0.3, rdt_nonadherence = 0.1),
               weak = list(rdt_det = 0.5, microscopy_use = 0.5, rdt_nonadherence = 0.2))
sel <- lapply(levels, function(d)
  hrp2march_run(do.call(hrp2march_parameters, c(list(EIR = 20), d, grid)), 10 * 365, every = 30)$out)
```

``` r

par_default()
matplot(sel$strong$day / 365, sapply(sel, `[[`, "freq_strain"), type = "l", lty = 1, lwd = 2, col = c(2, 4, 3),
        xlab = "years", ylab = "deleted share of strains")
legend("topleft", names(sel), lty = 1, lwd = 2, col = c(2, 4, 3), bty = "n")
```

![Deleted share over ten years at three strengths of
selection](hrp2march_files/figure-html/selection-plot-1.png)

## Time-varying diagnostics and the RDT switch

`ft`, `rdt_det`, `rdt_nonadherence` and `microscopy_use` take a vector
of values at knot times `tt` (days, the first 0). A value holds from the
day after its knot. Here microscopy is introduced for half of cases
after three years.

``` r

step <- hrp2march_run(do.call(hrp2march_parameters, c(list(EIR = 20, rdt_det = 0, tt = c(0, 3 * 365),
                                                        microscopy_use = c(0, 0.5)), grid)), 10 * 365, every = 30)$out
```

``` r

par_default()
plot(step$day / 365, sel$strong$freq_strain, type = "l", lwd = 2, col = 2, ylim = range(sel$strong$freq_strain),
     xlab = "years", ylab = "deleted share of strains")
lines(step$day / 365, step$freq_strain, lwd = 2, col = 1)
legend("topleft", c("constant", "microscopy for half of cases from year 3"), lty = 1, lwd = 2, col = c(2, 1), bty = "n")
```

![Selection slowing after microscopy is introduced at year
three](hrp2march_files/figure-html/step-plot-1.png)

`hrp2malaRia`‘s threshold switch changes the diagnostic within the run.
Once the share of the last 365 days’ clinical cases that carry only
deleted strains passes `switch_threshold`, microscopy use becomes
`switch_microscopy_use` `switch_delay` years later. The twin evaluates
the rule on its expected cases, so it triggers where that share first
crosses the threshold. The window must hold a full year of cases, so the
earliest trigger is day 366.

``` r

sw <- hrp2march_run(do.call(hrp2march_parameters, c(list(EIR = 20, rdt_det = 0, switch_threshold = 0.05,
                                                      switch_delay = 1, switch_microscopy_use = 1), grid)),
                    15 * 365, every = 30)
trig <- tail(sw$out$trig, 1)
c(trigger_year = trig / 365, microscopy_from_year = (trig + 365) / 365)
#>         trigger_year microscopy_from_year 
#>             10.33425             11.33425
```

``` r

par_default()
plot(sw$out$day / 365, sw$out$freq_strain, type = "l", lwd = 2, xlab = "years", ylab = "deleted share of strains")
abline(v = c(trig, trig + 365) / 365, lty = c(2, 3))
legend("topleft", c("switch triggers", "microscopy in force"), lty = c(2, 3), bty = "n")
```

![Deleted share levelling off after the
switch](hrp2march_files/figure-html/switch-plot-1.png)

## Non-malarial fevers

Setting `nmf = TRUE` adds non-malarial fevers by `hrp2malaRia`’s age
bands. Treatment is sought for a fever with probability `ft`, so
infected hosts with a fever are tested and, if the RDT misses their
deleted strains, left untreated, while others are treated and cleared.
Treated fevers lower prevalence and strengthen selection.

``` r

fev <- hrp2march_run(do.call(hrp2march_parameters, c(list(EIR = 20, rdt_det = 0, nmf = TRUE), grid)),
                     10 * 365, every = 30)$out
rbind(fevers_off = c(pfpr_210 = sel$strong$pfpr_210[1], deleted_share_year_10 = sel$strong$freq_strain[120]),
      fevers_on = c(pfpr_210 = fev$pfpr_210[1], deleted_share_year_10 = fev$freq_strain[120]))
#>             pfpr_210 deleted_share_year_10
#> fevers_off 0.4210183             0.1148371
#> fevers_on  0.3870173             0.1840897
```

## Seasonality

`season` takes 365 daily multipliers of mosquito emergence, which
[`seasonality_profile()`](https://ojwatson.github.io/hrp2march/reference/seasonality_profile.md)
builds from the seven Fourier terms of rainfall, as `hrp2malaRia` does
(its `DRC` data holds them by province). The start state has no
seasonality, so run a burn-in first with `burn_years`: it runs the years
before time 0 under the reference burn-in (every strain detected, no
selection) with the seasonal cycle, so that the run starts at a point on
the yearly cycle. `season_t0` sets the day of the year the run starts
on. The slow part of settling is immunity adjusting to the lower annual
transmission, and a strong seasonal profile needs 15 or more years to
repeat to 0.1%, so a short burn-in leaves a drift.

``` r

ss <- c(0.2854, 0.3200, 0.0413, 0.0058, 0.0118, -0.0318, -0.0276)   # Haut-Katanga, hrp2malaRia's DRC data
season <- seasonality_profile(ss)
seasonal <- hrp2march_run(do.call(hrp2march_parameters, c(list(EIR = 20, rdt_det = 0, season = season), grid)),
                          days = 2 * 365, every = 5, burn_years = 5)
```

``` r

par_default()
plot(seasonal$out$day / 365, 365 * seasonal$out$inc_all, type = "l", lwd = 2, xlab = "years", ylab = "clinical cases per person per year")
```

![Incidence cycling yearly with the
rains](hrp2march_files/figure-html/season-plot-1.png)

The density of mosquitoes is kept and emergence varies around it, so the
realised annual EIR falls under a strongly seasonal profile.
