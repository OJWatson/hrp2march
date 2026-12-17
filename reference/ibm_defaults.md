# hrp2malaRia's default constants

The human and mosquito constants of `hrp2malaRia` 0.2.3 that the twin
uses, at `hrp2malaRia`'s defaults. Any of them can be changed by passing
it by name to
[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md)
or
[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md),
under the name used here or under `hrp2malaRia`'s own name (for example
`d_T = 6`, or `d.T = 6`; `uV = 14`, or `u.V = 14`). A name with dots
that is not one of `hrp2malaRia`'s is read with its dots as underscores.

## Usage

``` r
ibm_defaults()
```

## Value

A named list of the constants:

|  |  |  |  |
|----|----|----|----|
| name | `hrp2malaRia` | meaning | default |
| `d_death` | `d.death` | mean life expectancy (years) | 21 |
| `a0` | `a.0` | age scale of the biting rate, which is 1 - `rho` exp(-age / `a0`) relative to adults (days) | 2920 (8 x 365) |
| `rho` | `rho` | reduction of the biting rate at birth, in that age factor | 0.85 |
| `zeta_sd` | `zeta.sd` | variance of the log of each person's relative biting rate | 1.67 |
| `mu0` | `mu.0` | daily death rate of adult mosquitoes | 0.132 |
| `a_k` | `a.k` | daily rate at which a mosquito bites humans | 0.30677 |
| `delay_mos` | `delay.mos` | extrinsic incubation period of mosquitoes (days) | 10 |
| `delay_gam` | `delay.gam` | delay from a host's infection to its infectiousness to mosquitoes (days) | 12 |
| `d_E` | `d.E` | latent liver-stage period (days); also the number of daily age groups at the start of life | 12 |
| `d_T` | `d.T` | mean duration of treated clinical disease, T (days) | 5 |
| `d_D` | `d.D` | mean duration of untreated clinical disease, D (days) | 5 |
| `d_U` | `d.U` | mean duration of sub-patent infection, U (days) | 110 |
| `d_P` | `d.P` | mean duration of prophylaxis after treatment, P (days) | 25 |
| `d_A` | `d.A` | mean duration of asymptomatic patent infection, A (days) | 195 (200 - `d_D`) |
| `d1` | `d.1` | chance an infection is detected by microscopy at full blood-stage immunity | 0.160527 |
| `d_ID` | `d.ID` | mean duration (inverse decay rate) of blood-stage immunity ID (days) | 3650 |
| `ID0` | `I.D0` | scale of ID in the chance of detection | 1.577533 |
| `kD` | `k.D` | shape of ID in the chance of detection | 0.476614 |
| `uD` | `u.D` | refractory period of ID: days after a boost in which infections do not boost it | 9.44512 |
| `aD` | `a.D` | age scale of the age factor of detection (days) | 8001.99 |
| `fD0` | `f.D0` | age factor of detection at birth | 0.007055 |
| `gD` | `g.D` | shape of the age factor of detection | 4.8183 |
| `b0` | `b.0` | chance an infectious bite infects, without pre-erythrocytic immunity IB | 0.590076 |
| `b1` | `b.1` | that chance at full IB, relative to `b0` | 0.5 |
| `d_B` | `d.B` | mean duration (inverse decay rate) of IB (days) | 3650 |
| `IB0` | `I.B0` | scale of IB in the chance of infection | 43.8787 |
| `kB` | `k.B` | shape of IB in the chance of infection | 2.15506 |
| `uB` | `u.B` | refractory period of IB: days after a boost in which bites do not boost it | 7.19919 |
| `phi0` | `phi.0` | chance an infection is clinical, without clinical immunity | 0.791666 |
| `phi1` | `phi.1` | that chance at full clinical immunity, relative to `phi0` | 0.000737 |
| `d_CA` | `d.CA` | mean duration (inverse decay rate) of acquired clinical immunity ICA (days) | 10950 |
| `IC0` | `I.C0` | scale of clinical immunity in the chance of clinical disease | 18.02366 |
| `kC` | `k.C` | shape of clinical immunity in the chance of clinical disease | 2.36949 |
| `uC` | `u.C` | refractory period of ICA (days) | 6.06349 |
| `PM` | `P.M` | a newborn's maternal clinical immunity, as a share of the mean ICA of 20-21 year olds | 0.774368 |
| `d_CM` | `d.CM` | mean duration of maternal clinical immunity (days) | 67.6952 |
| `th0` | `theta.0` | chance an infection is severe, without severe immunity | 0.0749886 |
| `th1` | `theta.1` | that chance at full severe immunity, relative to `th0` | 0.0001191 |
| `IV0` | `I.V0` | scale of severe immunity in the chance of severe disease | 1.09629 |
| `kV` | `k.V` | shape of severe immunity in the chance of severe disease | 2.00048 |
| `fV0` | `f.V0` | age factor of severe disease at birth | 0.141195 |
| `aV` | `a.V` | age scale of the age factor of severe disease (days) | 2493.41 |
| `gV` | `g.V` | shape of the age factor of severe disease | 2.91282 |
| `uV` | `u.V` | refractory period of acquired severe immunity IVA (days) | 11.4321 |
| `d_VA` | `d.VA` | mean duration of IVA (days) | 10950 |
| `PVM` | `P.VM` | a newborn's maternal severe immunity, as a share of the mean IVA of 20-21 year olds | 0.195768 |
| `d_VM` | `d.VM` | mean duration of maternal severe immunity (days) | 76.8365 |
| `g1` | `g.1` | exponent of an A host's chance of detection in its infectiousness to mosquitoes | 1.82425 |
| `cD` | `c.D` | infectiousness to mosquitoes of D (and of A at full detection) | 0.0676909 |
| `cU` | `c.U` | infectiousness to mosquitoes of U | 0.0062 |
| `cT` | `c.T` | infectiousness to mosquitoes of T | 0.0217965 (0.322 x `cD`) |

The refractory periods (`uB`, `uC`, `uD`, `uV`) must be at least 1 day.

## Details

The validation against `hrp2malaRia` covers these defaults only: other
values run, and follow the same equations, but are not checked against
the individual-based model.

As in `hrp2malaRia`, `cT` defaults to 0.322 `cD` and `d_A` to 200 -
`d_D` (`hrp2malaRia`'s `d.I - d.D`), so they follow a changed `cD` or
`d_D` unless they are given too. The delays `delay_mos`, `delay_gam` and
`d_E` are rounded to whole days, as `hrp2malaRia` rounds them to its
daily time step, and must each be at least 2 days.

## See also

[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md),
[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md)

## Examples

``` r
p <- ibm_defaults()
p$d_T
#> [1] 5

# a longer treated episode, by either name
pars <- hrp2march_parameters(EIR = 20, d.T = 6, n_age = 12, n_het = 2, K = 3)
```
