# Model inputs: hrp2malaRia's defaults, the age x heterogeneity grid, and the strain-layer
# constants with the p1 table. The start state is the model's own equilibrium (equilibrium.R).

#' hrp2malaRia's default constants
#'
#' The human and mosquito constants of `hrp2malaRia` 0.2.3 that the twin uses, at `hrp2malaRia`'s defaults. Any of them can
#' be changed by passing it by name to [hrp2march_parameters()] or [hrp2march_run()], under the name used here or under
#' `hrp2malaRia`'s own name (for example `d_T = 6`, or `d.T = 6`; `uV = 14`, or `u.V = 14`). A name with dots that is
#' not one of `hrp2malaRia`'s is read with its dots as underscores.
#'
#' The validation against `hrp2malaRia` covers these defaults only: other values run, and follow the same equations,
#' but are not checked against the individual-based model.
#'
#' As in `hrp2malaRia`, `cT` defaults to 0.322 `cD` and `d_A` to 200 - `d_D` (`hrp2malaRia`'s `d.I - d.D`), so they
#' follow a changed `cD` or `d_D` unless they are given too. The delays `delay_mos`, `delay_gam` and `d_E` are rounded
#' to whole days, as `hrp2malaRia` rounds them to its daily time step, and must each be at least 2 days.
#'
#' @return A named list of the constants:
#'
#'   | name | `hrp2malaRia` | meaning | default |
#'   |---|---|---|---|
#'   | `d_death` | `d.death` | mean life expectancy (years) | 21 |
#'   | `a0` | `a.0` | age scale of the biting rate, which is 1 - `rho` exp(-age / `a0`) relative to adults (days) | 2920 (8 x 365) |
#'   | `rho` | `rho` | reduction of the biting rate at birth, in that age factor | 0.85 |
#'   | `zeta_sd` | `zeta.sd` | variance of the log of each person's relative biting rate | 1.67 |
#'   | `mu0` | `mu.0` | daily death rate of adult mosquitoes | 0.132 |
#'   | `a_k` | `a.k` | daily rate at which a mosquito bites humans | 0.30677 |
#'   | `delay_mos` | `delay.mos` | extrinsic incubation period of mosquitoes (days) | 10 |
#'   | `delay_gam` | `delay.gam` | delay from a host's infection to its infectiousness to mosquitoes (days) | 12 |
#'   | `d_E` | `d.E` | latent liver-stage period (days); also the number of daily age groups at the start of life | 12 |
#'   | `d_T` | `d.T` | mean duration of treated clinical disease, T (days) | 5 |
#'   | `d_D` | `d.D` | mean duration of untreated clinical disease, D (days) | 5 |
#'   | `d_U` | `d.U` | mean duration of sub-patent infection, U (days) | 110 |
#'   | `d_P` | `d.P` | mean duration of prophylaxis after treatment, P (days) | 25 |
#'   | `d_A` | `d.A` | mean duration of asymptomatic patent infection, A (days) | 195 (200 - `d_D`) |
#'   | `d1` | `d.1` | chance an infection is detected by microscopy at full blood-stage immunity | 0.160527 |
#'   | `d_ID` | `d.ID` | mean duration (inverse decay rate) of blood-stage immunity ID (days) | 3650 |
#'   | `ID0` | `I.D0` | scale of ID in the chance of detection | 1.577533 |
#'   | `kD` | `k.D` | shape of ID in the chance of detection | 0.476614 |
#'   | `uD` | `u.D` | refractory period of ID: days after a boost in which infections do not boost it | 9.44512 |
#'   | `aD` | `a.D` | age scale of the age factor of detection (days) | 8001.99 |
#'   | `fD0` | `f.D0` | age factor of detection at birth | 0.007055 |
#'   | `gD` | `g.D` | shape of the age factor of detection | 4.8183 |
#'   | `b0` | `b.0` | chance an infectious bite infects, without pre-erythrocytic immunity IB | 0.590076 |
#'   | `b1` | `b.1` | that chance at full IB, relative to `b0` | 0.5 |
#'   | `d_B` | `d.B` | mean duration (inverse decay rate) of IB (days) | 3650 |
#'   | `IB0` | `I.B0` | scale of IB in the chance of infection | 43.8787 |
#'   | `kB` | `k.B` | shape of IB in the chance of infection | 2.15506 |
#'   | `uB` | `u.B` | refractory period of IB: days after a boost in which bites do not boost it | 7.19919 |
#'   | `phi0` | `phi.0` | chance an infection is clinical, without clinical immunity | 0.791666 |
#'   | `phi1` | `phi.1` | that chance at full clinical immunity, relative to `phi0` | 0.000737 |
#'   | `d_CA` | `d.CA` | mean duration (inverse decay rate) of acquired clinical immunity ICA (days) | 10950 |
#'   | `IC0` | `I.C0` | scale of clinical immunity in the chance of clinical disease | 18.02366 |
#'   | `kC` | `k.C` | shape of clinical immunity in the chance of clinical disease | 2.36949 |
#'   | `uC` | `u.C` | refractory period of ICA (days) | 6.06349 |
#'   | `PM` | `P.M` | a newborn's maternal clinical immunity, as a share of the mean ICA of 20-21 year olds | 0.774368 |
#'   | `d_CM` | `d.CM` | mean duration of maternal clinical immunity (days) | 67.6952 |
#'   | `th0` | `theta.0` | chance an infection is severe, without severe immunity | 0.0749886 |
#'   | `th1` | `theta.1` | that chance at full severe immunity, relative to `th0` | 0.0001191 |
#'   | `IV0` | `I.V0` | scale of severe immunity in the chance of severe disease | 1.09629 |
#'   | `kV` | `k.V` | shape of severe immunity in the chance of severe disease | 2.00048 |
#'   | `fV0` | `f.V0` | age factor of severe disease at birth | 0.141195 |
#'   | `aV` | `a.V` | age scale of the age factor of severe disease (days) | 2493.41 |
#'   | `gV` | `g.V` | shape of the age factor of severe disease | 2.91282 |
#'   | `uV` | `u.V` | refractory period of acquired severe immunity IVA (days) | 11.4321 |
#'   | `d_VA` | `d.VA` | mean duration of IVA (days) | 10950 |
#'   | `PVM` | `P.VM` | a newborn's maternal severe immunity, as a share of the mean IVA of 20-21 year olds | 0.195768 |
#'   | `d_VM` | `d.VM` | mean duration of maternal severe immunity (days) | 76.8365 |
#'   | `g1` | `g.1` | exponent of an A host's chance of detection in its infectiousness to mosquitoes | 1.82425 |
#'   | `cD` | `c.D` | infectiousness to mosquitoes of D (and of A at full detection) | 0.0676909 |
#'   | `cU` | `c.U` | infectiousness to mosquitoes of U | 0.0062 |
#'   | `cT` | `c.T` | infectiousness to mosquitoes of T | 0.0217965 (0.322 x `cD`) |
#'
#'   The refractory periods (`uB`, `uC`, `uD`, `uV`) must be at least 1 day.
#' @seealso [hrp2march_parameters()], [hrp2march_run()]
#' @examples
#' p <- ibm_defaults()
#' p$d_T
#'
#' # a longer treated episode, by either name
#' pars <- hrp2march_parameters(EIR = 20, d.T = 6, n_age = 12, n_het = 2, K = 3)
#' @export
ibm_defaults <- function() {
  # demography and biting: mean life (years), the age factor of biting (a0, rho), the variance of log biting rate
  list(d_death = 21, a0 = 8 * 365, rho = 0.85, zeta_sd = 1.67,

       # mosquitoes' daily death and biting rates, then the delays: extrinsic incubation, the look-back of
       # infectiousness to mosquitoes, and the latent period
       mu0 = 0.132, a_k = 0.30677, delay_mos = 10, delay_gam = 12, d_E = 12,

       # mean durations of T, D, U, P and A
       d_T = 5, d_D = 5, d_U = 110, d_P = 25, d_A = 195,

       # blood-stage immunity ID and detection by microscopy: detection at full immunity, decay, scale, shape,
       # refractory period, and the age factor
       d1 = 0.160527, d_ID = 3650, ID0 = 1.577533, kD = 0.476614, uD = 9.44512,
       aD = 8001.99, fD0 = 0.007055, gD = 4.8183,

       # pre-erythrocytic immunity IB: the chance a bite infects, decay, scale, shape, refractory period
       b0 = 0.590076, b1 = 0.5, d_B = 3650, IB0 = 43.8787, kB = 2.15506, uB = 7.19919,

       # clinical immunity ICA: the chance of clinical disease, decay, scale, shape, refractory period; maternal
       # ICM: a newborn's share of its mother's ICA, and its decay
       phi0 = 0.791666, phi1 = 0.000737, d_CA = 10950, IC0 = 18.02366, kC = 2.36949,
       uC = 6.06349, PM = 0.774368, d_CM = 67.6952,

       # severe immunity IVA: the chance of severe disease, scale, shape, age factor, refractory period, decay;
       # maternal IVM: share and decay
       th0 = 0.0749886, th1 = 0.0001191, IV0 = 1.09629, kV = 2.00048, fV0 = 0.141195, aV = 2493.41, gV = 2.91282,
       uV = 11.4321, d_VA = 10950, PVM = 0.195768, d_VM = 76.8365,

       # infectiousness to mosquitoes: A's exponent on its detection, then D, U and T
       g1 = 1.82425, cD = 0.0676909, cU = 0.0062, cT = 0.322 * 0.0676909)
}

# hrp2malaRia's own name of each constant in ibm_defaults()
ibm_names <- c(d_death = "d.death", a0 = "a.0", rho = "rho", zeta_sd = "zeta.sd", mu0 = "mu.0", a_k = "a.k",
               delay_mos = "delay.mos", delay_gam = "delay.gam", d_E = "d.E", d_T = "d.T", d_D = "d.D", d_U = "d.U",
               d_P = "d.P", d_A = "d.A", d1 = "d.1", d_ID = "d.ID", ID0 = "I.D0", kD = "k.D", uD = "u.D", aD = "a.D",
               fD0 = "f.D0", gD = "g.D", b0 = "b.0", b1 = "b.1", d_B = "d.B", IB0 = "I.B0", kB = "k.B", uB = "u.B",
               phi0 = "phi.0", phi1 = "phi.1", d_CA = "d.CA", IC0 = "I.C0", kC = "k.C", uC = "u.C", PM = "P.M",
               d_CM = "d.CM", th0 = "theta.0", th1 = "theta.1", IV0 = "I.V0", kV = "k.V", fV0 = "f.V0", aV = "a.V",
               gV = "g.V", uV = "u.V", d_VA = "d.VA", PVM = "P.VM", d_VM = "d.VM", g1 = "g.1", cD = "c.D",
               cU = "c.U", cT = "c.T")

# ibm_defaults() with the named values in x put in place, by our names or hrp2malaRia's
ibm_constants <- function(x = list()) {
  p <- ibm_defaults()
  if (length(x) == 0) return(p)

  # every value needs a name
  nm <- names(x)
  if (is.null(nm) || any(is.na(nm) | nm == "")) {
    stop("every IBM constant passed in ... must be named (see ibm_defaults())", call. = FALSE)
  }

  # our name as it is, else hrp2malaRia's name, else the name with dots as underscores
  key <- ifelse(nm %in% names(p), nm,
                ifelse(nm %in% ibm_names, names(ibm_names)[match(nm, ibm_names)], gsub(".", "_", nm, fixed = TRUE)))

  # stop on names that are none of these, and on a constant given twice
  bad <- !key %in% names(p)
  if (any(bad)) {
    stop("unknown argument(s) or IBM constant(s): ", paste(nm[bad], collapse = ", "),
         ". The IBM constants are listed by ibm_defaults()", call. = FALSE)
  }
  if (anyDuplicated(key)) {
    stop("IBM constant(s) given more than once: ", paste(unique(key[duplicated(key)]), collapse = ", "), call. = FALSE)
  }

  # each a single finite number
  ok <- vapply(x, function(v) is.numeric(v) && length(v) == 1 && is.finite(v), TRUE)
  if (!all(ok)) stop("IBM constants must be single finite numbers: ", paste(nm[!ok], collapse = ", "), call. = FALSE)

  # as in hrp2malaRia, cT and d_A follow cD and d_D unless they are given themselves
  if ("cD" %in% key && !"cT" %in% key) p$cT <- 0.322 * x[[match("cD", key)]]
  if ("d_D" %in% key && !"d_A" %in% key) p$d_A <- 200 - x[[match("d_D", key)]]

  # the values in place
  p[key] <- unname(x)
  p
}

# n_age + 1 edges (years): one group per anchor interval, the rest by width in log(1 + age)
age_edges <- function(n_age, max_age = 100) {
  # edges every grid keeps, so that the IBM's reporting windows fall on group edges
  anchors <- c(0, 1, 2, 5, 10, 15, 20, 21, 30, 40, 60, 80, max_age)
  lo <- anchors[-length(anchors)]; hi <- anchors[-1]

  # each interval's share of the groups beyond one each, by its width in log(1 + age)
  share <- (log1p(hi) - log1p(lo)) / log1p(max_age) * (n_age - length(lo))

  # one group per interval plus the whole part of its share; the groups left over go to the largest remainders
  cnt <- 1 + floor(share)
  top <- order(share - floor(share), decreasing = TRUE)[seq_len(n_age - sum(cnt))]
  cnt[top] <- cnt[top] + 1

  # edges evenly spaced in age within each interval, then the top
  c(unlist(lapply(seq_along(lo), function(i) lo[i] + (hi[i] - lo[i]) * (seq_len(cnt[i]) - 1) / cnt[i])),
    max_age)
}

# share of each group [lo, hi) that lies in the window [a, b)
overlap <- function(lo, hi, a, b) pmax(0, pmin(hi, b) - pmax(lo, a)) / (hi - lo)

# P(exactly one wild-type | n strains, wild-type present) when the deleted mean is d:
# a zero-truncated binomial in the wild-type count. Exact solve by bisection on r = 1 - s.
p1_exact <- function(n, d) {
  # the wild-type mean
  m <- n - d

  # r is the chance a strain is deleted: its zero-truncated wild-type mean n (1 - r) / (1 - r^n) must equal m
  lo <- rep(0, length(n)); hi <- rep(1 - 1e-12, length(n))
  for (it in 1:100) {
    r <- (lo + hi) / 2
    up <- n * (1 - r) / (1 - r^n) > m
    lo[up] <- r[up]; hi[!up] <- r[!up]
  }
  r <- (lo + hi) / 2

  # P(exactly one wild-type) = n (1 - r) r^(n - 1) / (1 - r^n), which is m r^(n - 1)
  out <- m * r^(n - 1)

  # a mean of one wild-type or less: exactly one; every strain wild-type: never one alone; exact for one or
  # two strains (with two, exactly one is wild-type when one is deleted)
  out[m <= 1] <- 1; out[m >= n] <- 0
  out[n <= 2] <- pmin(pmax(d[n <= 2], 0), 1)
  out[n <= 1] <- 1
  out
}

# p1 on a grid of z = log(m) / log(n) (m = n - d, the wild-type mean) and v = log(n - 2)
p1_table <- function(n_z = 201, n_v = 61, n_max = 200) {
  # the grid, and the strain count n at each v
  z <- seq(0, 1, length.out = n_z); v <- seq(0, log(n_max - 2), length.out = n_v)
  g <- expand.grid(z = z, v = v); n <- exp(g$v) + 2

  # p1 at each grid point, with the table's sizes, v's step and the largest count
  list(tab = matrix(p1_exact(n, n - exp(g$z * log(n))), n_z, n_v),
       n_z = n_z, n_v = n_v, dv = v[2], n_max = n_max)
}

# E[1/n] over the tail's shifted-geometric counts (n = K + j, P(j) = pk (1 - pk)^j, pk = 1 / (nbar - K + 1))
# on a grid of u = log(nbar - K + 1), for the tail's reservoir split; a column per state, negative binomial of size
# r[l] (mean nbar - K) where r[l] is not 1
inv_table <- function(K, r = rep(1, 4), n_inv = 121, n_max = 400) {
  # the grid of u, and the counts above K summed over
  u <- seq(0, log(n_max), length.out = n_inv); j <- 0:40000

  # one column: E[1/n] at each u for a geometric (r = 1), else a negative binomial with mean x = e^u - 1
  col <- function(r) if (r == 1) vapply(exp(-u), function(pk) if (pk >= 1) 1 / K else sum(pk * exp(j * log1p(-pk)) / (K + j)), 0) else
    vapply(expm1(u), function(x) if (x <= 0) 1 / K else sum(dnbinom(j, size = r, mu = x) / (K + j)), 0)

  # a column per distinct shape, then one per state
  ur <- unique(r); tab <- vapply(ur, col, numeric(n_inv))
  list(n_inv = n_inv, du_inv = u[2], inv_tab = tab[, match(r, ur), drop = FALSE])
}

#' The model's lookup of the chance of exactly one wild-type strain
#'
#' Hosts that carry wild-type strains are tracked by their summed number of deleted strains, so the model needs the chance
#' that exactly one strain is wild-type given the strain count and that sum. It reads a table built from a
#' zero-truncated binomial in the wild-type count (exact for one or two strains) and interpolates it bilinearly. This
#' function is the same lookup in R, for checking.
#'
#' @param n strain count of the host (counts above the table's maximum are capped).
#' @param d mean number of deleted strains among hosts with that count.
#' @param tb the lookup table, from the model's table builder; the default is the table the model uses.
#' @return The chance that exactly one strain is wild-type, the same length as `n`.
#' @examples
#' p1_closure(n = c(1, 2, 5, 20), d = c(0, 0.5, 3, 15))
#' @export
p1_closure <- function(n, d, tb = p1_table()) {
  # the count capped at the table's largest, and the wild-type mean kept between 1 and n
  n <- pmin(n, tb$n_max); m <- pmin(pmax(n - d, 1), n)

  # the position on the table: rows by z, columns by v, each as whole part and fraction
  z <- log(m) / log(n) * (tb$n_z - 1); iz <- pmin(floor(z), tb$n_z - 2); fz <- z - iz
  v <- log(n - 2) / tb$dv; iv <- pmin(floor(v), tb$n_v - 2); fv <- v - iv
  t <- tb$tab

  # bilinear interpolation; exact for one and two strains, as in the model
  out <- (1 - fz) * ((1 - fv) * t[cbind(iz + 1, iv + 1)] + fv * t[cbind(iz + 1, iv + 2)]) +
    fz * ((1 - fv) * t[cbind(iz + 2, iv + 1)] + fv * t[cbind(iz + 2, iv + 2)])
  out[n <= 2] <- pmin(pmax(d[n <= 2], 0), 1)
  out[n <= 1] <- 1
  out
}


#' Annual seasonal profile from Fourier terms
#'
#' The daily profile of mosquito emergence over a year, built from the Fourier terms of rainfall as `hrp2malaRia`'s
#' `seasonality()` builds it: the terms are summed over the 365 days of the year, normalised to a mean of 1 and floored
#' at 0.001. Give the result to [hrp2march_parameters()] as `season`.
#'
#' @param ss the 7 Fourier terms of rainfall: the intercept, then the cosine and sine terms of the first, second and
#'   third harmonics (in the order `a0, a1, b1, a2, b2, a3, b3`: `hrp2malaRia`'s `ss`, and the `seasonal_a0` ...
#'   `seasonal_b3` rows of its `DRC` data).
#' @return 365 daily multipliers of mosquito emergence for the days of the year 1-365.
#' @examples
#' # Haut-Katanga's terms from `hrp2malaRia`'s DRC data
#' ss <- c(0.2854, 0.3200, 0.0413, 0.0058, 0.0118, -0.0318, -0.0276)
#' season <- seasonality_profile(ss)
#' range(season)
#' which.max(season)
#' @export
seasonality_profile <- function(ss) {
  # the rainfall's Fourier series over the days of the year
  x <- 1:365
  r <- ss[1] + ss[2] * cos(2 * pi * x / 365) + ss[4] * cos(2 * 2 * pi * x / 365) + ss[6] * cos(3 * 2 * pi * x / 365) +
    ss[3] * sin(2 * pi * x / 365) + ss[5] * sin(2 * 2 * pi * x / 365) + ss[7] * sin(3 * 2 * pi * x / 365)

  # normalised to a mean of 1, and floored at 0.001
  r <- r / mean(r)
  r[r < 0.001] <- 0.001
  r
}

#' Build the parameters of one run
#'
#' Sets up the age and biting-heterogeneity grid, the strain layer, `hrp2malaRia`'s human and mosquito constants, the
#' diagnostics, and the start state. The start is the model's equilibrium without seasonality, with every strain
#' detected and full adherence (as the burn-in of the reference runs), and with deleted strains at `init_freq`. The
#' result goes to [hrp2march_run()].
#'
#' @details
#' Solving the start state is the slow part of a scenario: tens of seconds at the default grid (`K = 8`, `n_age = 120`,
#' `n_het = 5`) and a couple of seconds for a small one such as `n_age = 12, n_het = 2, K = 3`. The start depends on `EIR`,
#' the first value of `ft`, `init_freq`, `nmf` and the grid and closure settings. It does not depend on `rdt_det`,
#' `rdt_nonadherence`, `microscopy_use`, `fitness`, the switch or `season`, so those elements of the returned list
#' (`rdt_v`, `nad_v`, `mic_v`, `fitness`, `sw_*`, `seas`) can be changed afterwards to rerun the same start under other
#' diagnostics.
#'
#' @param EIR `hrp2malaRia`'s `EIR` input, per year: it sets the mosquito density by `hrp2malaRia`'s formula. The realised
#'   EIR is an output (`eir_adult` matches `hrp2malaRia`'s `S.dEIR` x 365). With seasonality the density is kept and
#'   emergence varies around it, as in `hrp2malaRia`, so the realised annual EIR shifts.
#' @param K strain-count cap (at least 3): levels hold 1 to K - 1 strains, and a tail holds K or more. The cost grows
#'   linearly in K.
#' @param n_age number of age groups after the first `d_E` days of life (12 by default), which have a group each, so the
#'   grid has `n_age + d_E` groups. The default is accurate; `n_age = 12` is a coarse grid for quick checks.
#' @param n_het number of biting-heterogeneity classes (Gauss-Hermite nodes of the log-normal).
#' @param max_age oldest age in years, `hrp2malaRia`'s `max.age`.
#' @param ft,rdt_det,rdt_nonadherence,microscopy_use the diagnostics: the share of fevers for which treatment is
#'   sought, the chance an RDT detects a host with only deleted strains, the share of non-adherence to a negative test
#'   (treated anyway), and the share of cases tested by microscopy. Each is a single value, or a vector of values at the
#'   knot times `tt` (days). A value holds from its knot time, that is from day `tt + 1`, so `hrp2malaRia`'s value for
#'   day d of a run is the knot at time d - 1.
#' @param tt knot times in days, the first 0 and increasing, for time-varying `ft`, `rdt_det`, `rdt_nonadherence` and
#'   `microscopy_use`.
#' @param switch_threshold,switch_delay,switch_microscopy_use `hrp2malaRia`'s threshold switch. Once the share of the last
#'   365 days' clinical cases that carry only deleted strains exceeds `switch_threshold` (`NA`: no switch), microscopy
#'   use becomes `switch_microscopy_use` after `switch_delay` years. The window must hold a full 365 days, so the
#'   switch cannot trigger before day 366.
#' @param season `NULL` for no seasonality, or 365 daily multipliers of mosquito emergence for the days of the year 1-365,
#'   for example from [seasonality_profile()].
#' @param season_t0 `hrp2malaRia`'s global time (days) at the twin's time 0, which sets the day of the year the run starts
#'   on: its time at seeding for the reference runs' staging (burn-in, then continuation), 0 for a fresh run.
#' @param fitness relative fitness of deleted strains (`hrp2malaRia`'s `fitness`): it weights their share of the
#'   reservoir when a new infection's strain is drawn.
#' @param init_freq deleted share of strains at the start, assigned to strains independently.
#' @param nmf include non-malarial fevers (`hrp2malaRia`'s `include.nmf`).
#' @param fever_age_breaks,annual_nmf,nmf_multiplier `hrp2malaRia`'s `fever.age.breaks` (years), `annual.nmf.per.age.bracket`
#'   (fevers per person per year, for each of which treatment is sought with probability `ft`) and `nmf.multiplier`.
#' @param ica_var carry the within-cell variance of clinical immunity (a boost renewal process) and take the clinical
#'   probability phi as its mean over a log-normal with that variance, and the same for severe immunity, with severe
#'   probability theta over an atom at zero (the never-boosted share) plus a gamma for the rest. `FALSE`: phi and theta
#'   at the cell's mean immunity.
#' @param imm_state carry clinical, blood-stage and severe immunity by infection state, with phi and theta by the source
#'   state of the infection and detection and infectiousness of A and U hosts at their own blood-stage immunity.
#'   `FALSE`: cell means.
#' @param n_q normal quadrature nodes for the variance closure.
#' @param tail_r shape of the strain-count tail (counts of K or more), a single value or one for each of the states D,
#'   A, U and T: the size r of a negative binomial for the count above K, so the share of the tail at exactly K is
#'   (1 + x / r)^-r for a tail mean of K + x. 1 (the default) is the shifted geometric; larger r is closer to Poisson.
#' @param ... `hrp2malaRia` constants to change from their defaults, by name (for example `d_T = 6`, `d.T = 6` or
#'   `uV = 14`); see [ibm_defaults()] for every constant, its meaning and its default.
#' @return A named list of the model's inputs, followed by its start state (`S0`, `P0`, `a0`, ... `rd0`), to pass to
#'   [hrp2march_run()] or to [dust2::dust_system_create()] with [hrp2march_generator]. `n_age` in the list is the number
#'   of groups of the whole grid, daily groups included. The diagnostics are held as values at the knots (`tt`, `ft_v`,
#'   `rdt_v`, `mic_v`, `nad_v`).
#' @examples
#' # a small grid, for speed
#' pars <- hrp2march_parameters(EIR = 20, n_age = 12, n_het = 2, K = 3)
#' pars$n_age
#'
#' # strong selection, with microscopy replacing the RDT once deletion-only cases pass 5% of cases
#' hrp2march_parameters(EIR = 20, rdt_det = 0, switch_threshold = 0.05, switch_delay = 1,
#'                      n_age = 12, n_het = 2, K = 3)$sw_thr
#'
#' # the treatment rate steps from 0.4 to 0.6 after one year
#' pars <- hrp2march_parameters(EIR = 20, tt = c(0, 365), ft = c(0.4, 0.6),
#'                              n_age = 12, n_het = 2, K = 3)
#'
#' # a longer refractory period of severe immunity than hrp2malaRia's default
#' pars <- hrp2march_parameters(EIR = 20, uV = 14.5, n_age = 12, n_het = 2, K = 3)
#' @export
hrp2march_parameters <- function(EIR = 20, K = 8, n_age = 120, n_het = 5, max_age = 100,
                                 ft = 0.4, rdt_det = 1, rdt_nonadherence = 0, microscopy_use = 0,
                                 tt = 0, switch_threshold = NA, switch_delay = 0, switch_microscopy_use = 1,
                                 season = NULL, season_t0 = 0,
                                 fitness = 1, init_freq = 0.06, nmf = FALSE,
                                 fever_age_breaks = c(-0.1, 1, 2, 3, 4, 5, 7, 9, 11, 13, 15, 20, 25, 30, 101),
                                 annual_nmf = c(2.235, 1.841, 1.503, 1.175, 0.928, 0.67, 0.486, 0.512, 0.475,
                                                0.429, 0.652, 0.747, 0.804, 0.789),
                                 nmf_multiplier = 1,
                                 ica_var = TRUE, imm_state = TRUE, n_q = 9, tail_r = 1, ...) {
  # checks on the strain cap and the tail shape
  stopifnot(K >= 3, length(tail_r) %in% c(1, 4), all(tail_r > 0))

  # hrp2malaRia's constants, with any given in ... in place
  p <- ibm_constants(list(...))

  # the delays in whole days, as the IBM rounds them to its daily step; the model's lags need at least 2 days each
  d_E <- round(p$d_E); d_gam <- round(p$delay_gam); d_mos <- round(p$delay_mos)
  if (min(d_E, d_gam, d_mos) < 2) stop("d_E, delay_gam and delay_mos must each be at least 2 days", call. = FALSE)

  # the refractory periods, less a day, must not be negative
  if (min(p$uB, p$uC, p$uD, p$uV) < 1) stop("the refractory periods uB, uC, uD and uV must be at least 1 day", call. = FALSE)

  ## grid and demography: a group per day for the first d.E days of life (everyone moves on daily),
  ## then age_edges() from there
  e <- age_edges(n_age, max_age); n_nb <- d_E

  # edges in years: one a day up to d.E days, then the grid's edges beyond them
  edges <- c((0:n_nb) / 365, e[e > (n_nb + 0.5) / 365])

  # groups of the whole grid, daily groups included
  n_age <- length(edges) - 1

  # each group's lower and upper edges and its width, in days
  lo <- edges[-length(edges)] * 365; hi <- edges[-1] * 365; w <- hi - lo

  # daily chance of death, from the mean life
  mu <- 1 - exp(-1 / (p$d_death * 365))

  # daily chance of ageing into the next group: the rate at which the exponential age distribution leaves a
  # group of this width; in the daily groups every survivor moves on
  r_age <- mu / expm1(mu * w)
  r_age[seq_len(n_nb)] <- 1 - mu

  # second-order ageing: from a group's centre to its upper edge, less half a day, over the distance
  # between the centres of it and the group below; 0 in the daily groups and the group after them
  th <- c(0, (w[-1] - 1) / (w[-n_age] + w[-1])); th[seq_len(n_nb + 1)] <- 0

  # share of people in each group at the steady state of births, ageing and death
  prop <- numeric(n_age); prop[1] <- 1 / (r_age[1] + mu)
  for (i in seq_len(n_age)[-1]) prop[i] <- prop[i - 1] * r_age[i - 1] / (r_age[i] + mu)
  prop <- prop / sum(prop)

  # age factor of biting, 1 - rho exp(-age / a0), averaged over each group; pie_a: relative to the population mean
  psi <- 1 - p$rho * p$a0 / w * (exp(-lo / p$a0) - exp(-hi / p$a0))
  pie_a <- psi / sum(prop * psi)

  # biting classes: Gauss-Hermite nodes and weights for a log-normal of variance zeta_sd and mean 1
  gq <- malariaEquilibrium::gq_normal(n_het)
  zeta <- exp(gq$nodes * sqrt(p$zeta_sd) - p$zeta_sd / 2)

  ## relative biting rate wb, and the same as weight in the reservoir wr: each host's age factor times its zeta
  wb <- wr <- outer(pie_a, zeta)

  # daily fever probability by age band, averaged over each group's ages
  fb <- fever_age_breaks * 365
  fb[length(fb)] <- Inf   # the top band is open ended

  # with fevers: each band's daily chance, weighted by the share of the group's ages in that band
  pf <- if (nmf) vapply(seq_len(n_age), function(i)
    sum(overlap(lo[i], hi[i], fb[-length(fb)], fb[-1]) * -expm1(-nmf_multiplier * annual_nmf / 365)), 0) else rep(0, n_age)
  pd_res <- 1 - (1 - mu - c(rep(0, n_age - 1), r_age[n_age]))^(d_gam - 1)   # P(death within d.gam - 1 days)

  ## strain layer
  # the p1 table; K levels: 1 to K - 1 strains, then the pooled level, counted at K
  tb <- p1_table()
  nl <- K
  nn <- c(1:(K - 1), K)

  # the p1 table's column index and fraction for a count n, and its row scale (n_z - 1) / log(n); 0 below
  # three strains, where p1 is exact
  vidx <- function(n) {
    v <- ifelse(n >= 3, log(pmax(n, 3) - 2) / tb$dv, 0)
    iv <- pmin(floor(v), tb$n_v - 2)
    list(iv = as.integer(iv), fv = v - iv, lz = ifelse(n >= 3, (tb$n_z - 1) / log(pmax(n, 3)), 0))
  }

  # ... for each level, and for n = K
  vl <- vidx(nn); vK <- vidx(K)

  ## one day's progression: the daily chance of leaving each state, from its mean duration (the IBM's within-day
  ## chains are built from these below)
  pr <- 1 - exp(-1 / c(D = p$d_D, A = p$d_A, U = p$d_U, T = p$d_T, P = p$d_P))
  mv0 <- (0.4212434 + 0.018553 + 0.006762714) * EIR + 0.5143586   # the IBM's mv_eq

  # knot times of the diagnostics: the first at 0, increasing, and each input one value or one per knot
  tt <- as.numeric(tt); n_tt <- length(tt)
  stopifnot(tt[1] == 0, !is.unsorted(tt, strictly = TRUE), is.null(season) || length(season) == 365,
            lengths(list(ft, rdt_det, rdt_nonadherence, microscopy_use)) %in% c(1, n_tt))   # one value, or one per knot
  if (n_tt == 1) tt <- c(tt, tt + 1)   # interpolate() wants two knots

  # each input as a value per knot
  rep_t <- function(x) rep_len(as.numeric(x), length(tt))

  # leading zeros of the model's newborn cohort arrays: it reads back refX + 2 places from the birth row, so one more
  # than the longest refractory period less a day (refB, refC, refD, refV below)
  n_pad <- max(floor(c(p$uB, p$uC, p$uD, p$uV) - 1)) + 1

  pars <- list(
    # grid and strain-layer sizes, and the lags in days: of bites, of the reservoir that infects mosquitoes,
    # the extrinsic incubation, and of the strain draw (delay.gam + delay.mos + d.E - 1)
    n_age = n_age, n_het = n_het, K = K, n_lev = nl, n_z = tb$n_z, n_v = tb$n_v,
    n_lag = d_E - 1, lag_g = d_gam - 1, d_mos = d_mos,
    n_res = d_gam + d_mos + d_E - 1, n_tt = length(tt), n_nb = n_nb,
    r_age = r_age, th = th, wb = wb, wr = wr,

    # the age factor of detection at each group's middle, and maternal clinical immunity's decay averaged over
    # the group
    fd = 1 - (1 - p$fD0) / (1 + ((lo + hi) / 2 / p$aD)^p$gD),
    icm_f = p$d_CM / w * (exp(-lo / p$d_CM) - exp(-hi / p$d_CM)),

    # severe disease: the age factor at the group's middle (as fd) and the maternal decay averaged over it (as icm_f);
    # deaths per severe case as postie (hospitalised severe / 0.8, treated relative risk 0.58 against a baseline coverage
    # of 0.1, case fatality 0.065 in hospital and 0.60 outside)
    fv = 1 - (1 - p$fV0) / (1 + ((lo + hi) / 2 / p$aV)^p$gV),
    ivm_f = p$d_VM / w * (exp(-lo / p$d_VM) - exp(-hi / p$d_VM)),
    th0 = p$th0, th1 = p$th1, IV0 = p$IV0, kV = p$kV, PVM = p$PVM, eV = exp(-1 / p$d_VA),
    uv = p$uV - 1, refV = floor(p$uV - 1), frcV = p$uV - 1 - floor(p$uV - 1),

    # a never-boosted host's chance a boost is allowed: none in its first refV days (as if boosted at birth), then the
    # daily groups' cohort rule with only the birth "boost"
    bv0 = ifelse(seq_len(n_age) <= n_nb, (1 - (p$uV - 1 - floor(p$uV - 1))) * (seq_len(n_age) > floor(p$uV - 1)) +
                   (p$uV - 1 - floor(p$uV - 1)) * (seq_len(n_age) > floor(p$uV - 1) + 1), 1),
    sev_rr = 0.58, sev_sc = (0.8 * 0.065 + 0.2 * 0.60) / 0.8 / (0.1 * 0.58 + 0.9),

    # the reservoir looks d.gam days back, and hosts who die within d.gam - 1 days count for nothing in it
    ps_res = 1 - pd_res,

    # the IBM's age windows in whole days: under 5 below 5 years, 2-10 and adults strictly above
    mask20 = overlap(lo, hi, 20 * 365, 21 * 365), w_u5 = overlap(lo, hi, 0, 5 * 365),
    w_210 = overlap(lo, hi, 2 * 365 + 1, 10 * 365),
    w_ad = overlap(lo, hi, 18 * 365 + 1, max_age * 365),
    het_wt = gq$weights, mu = mu,

    # by level: strain count (K for the pooled level), strains counted per host (0 for the pooled level, whose strains
    # are summed apart) and the daily chance a host loses a strain; a single strain is never lost (ln = 0 at n = 1),
    # and the pooled level's loss is found in the model
    nn = nn, cn = c(1:(K - 1), 0), ln = c(0, 1 - exp(-(2:(K - 1)) / (p$d_A + p$d_U)), 0),

    # 1 / n and (n - 1) / n by level (0 for the pooled level), and the p1 lookup constants
    inv_n = c(1 / (1:(K - 1)), 0), fdn = c((0:(K - 2)) / (1:(K - 1)), 0),
    lz = vl$lz, fvl = vl$fv, ivl = vl$iv,

    # reservoir weights: an a host (1) and each deleted strain of a b host (1 / n); 0 for the pooled level
    wa_res = c(rep(1, K - 1), 0), wn_res = c(1 / (1:(K - 1)), 0),

    # the p1 table, its lookup constants at n = K, and each strain's daily loss rate
    p1_tab = tb$tab, lzK = vK$lz, fvK = vK$fv, ivK = vK$iv,
    mu_s = 1 / (p$d_A + p$d_U),

    # one day's progression of an uninfected host, passing on through the next states within the day
    cDD = 1 - pr[["D"]], cDA = pr[["D"]] * (1 - pr[["A"]]), cDU = pr[["D"]] * pr[["A"]] * (1 - pr[["U"]]),
    cDS = pr[["D"]] * pr[["A"]] * pr[["U"]], cAA = 1 - pr[["A"]], cAU = pr[["A"]] * (1 - pr[["U"]]),
    cAS = pr[["A"]] * pr[["U"]], cUU = 1 - pr[["U"]], cUS = pr[["U"]],
    cTT = 1 - pr[["T"]], cTP = pr[["T"]] * (1 - pr[["P"]]), cTS = pr[["T"]] * pr[["P"]],
    cPP = 1 - pr[["P"]], cPS = pr[["P"]],

    # daily decay of IB, ICA and ID; their refractory periods less a day, also split into whole days and the
    # fraction left
    eB = exp(-1 / p$d_B), eC = exp(-1 / p$d_CA), eD = exp(-1 / p$d_ID),
    ub = p$uB - 1, uc = p$uC - 1, ud = p$uD - 1,
    refB = floor(p$uB - 1), refC = floor(p$uC - 1), refD = floor(p$uD - 1),
    frcB = p$uB - 1 - floor(p$uB - 1), frcC = p$uC - 1 - floor(p$uC - 1), frcD = p$uD - 1 - floor(p$uD - 1),

    # padding and rows of the model's newborn cohort arrays: the zeros, the birth, then a row per daily group
    n_pad = n_pad, n_cb = n_pad + n_nb + 1,

    # infection, clinical, detection and infectiousness constants
    b0 = p$b0, b1 = p$b1, IB0 = p$IB0, kB = p$kB,
    phi0 = p$phi0, phi1 = p$phi1, IC0 = p$IC0, kC = p$kC, PM = p$PM,
    d1 = p$d1, ID0 = p$ID0, kD = p$kD, cD = p$cD, cU = p$cU, cT = p$cT, g1 = p$g1,

    # mosquitoes, with the chance of surviving the extrinsic incubation
    a_k = p$a_k, mu0 = p$mu0, mv0 = mv0, surv0 = exp(-p$mu0 * p$delay_mos),

    # the diagnostics at the knots, fitness, and the daily fever chance by group
    tt = tt, ft_v = rep_t(ft), rdt_v = rep_t(rdt_det), mic_v = rep_t(microscopy_use),
    nad_v = rep_t(rdt_nonadherence), fitness = fitness, pf = pf,

    # the threshold switch: off without a threshold (sw_thr is then unused)
    sw_on = as.integer(!is.null(switch_threshold) && !is.na(switch_threshold)),
    sw_thr = if (is.null(switch_threshold) || is.na(switch_threshold)) 1 else switch_threshold,
    sw_del = round(365 * switch_delay), sw_mic = switch_microscopy_use,

    # the seasonal profile (all 1 without seasonality), and the IBM's global time at the run's time 0
    seas = if (is.null(season)) rep(1, 365) else season, seas_t0 = season_t0)

  ## within-cell spread of clinical immunity: the variance closure with its quadrature and the daily-geometric T and
  ## P stays; immunity by infection state
  gqv <- malariaEquilibrium::gq_normal(n_q); qT <- pars$cTT; qP <- pars$cPP
  pars <- c(pars, list(ica_var = as.integer(ica_var),
                       n_q = n_q, zq = gqv$nodes, wq = gqv$weights,
                       # days followed after a boost for the Fano factors: day 0 to the longer refractory day plus one
                       n_look = max(pars$refC, pars$refV) + 2,
                       mT_ = 1 / (1 - qT), mP_ = 1 / (1 - qP), vT_ = qT / (1 - qT)^2, vP_ = qP / (1 - qP)^2,
                       imm_state = as.integer(imm_state), ez = c(pars$eC, pars$eD, pars$eV)))

  # the pooled count's shape by state, and its E[1/n] table
  tail_r <- rep_len(as.numeric(tail_r), 4)
  pars <- c(pars, inv_table(K, tail_r), list(tail_nb = as.integer(any(tail_r != 1)), tail_r = tail_r))

  # the start state: the model's own equilibrium (equilibrium.R)
  c(pars, equilibrium_start(pars, prop, init_freq))
}
