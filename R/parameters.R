# Model inputs: hrp2malaRia's defaults, the age x heterogeneity grid, and the strain-layer
# constants with the p1 table. The start state is the model's own equilibrium (equilibrium.R).

ibm_defaults <- function() {
  list(d_death = 21, a0 = 8 * 365, rho = 0.85, zeta_sd = 1.67,
       mu0 = 0.132, a_k = 0.30677, delay_mos = 10, delay_gam = 12, d_E = 12,
       d_T = 5, d_D = 5, d_U = 110, d_P = 25, d_A = 195,
       d1 = 0.160527, d_ID = 3650, ID0 = 1.577533, kD = 0.476614, uD = 9.44512,
       aD = 8001.99, fD0 = 0.007055, gD = 4.8183,
       b0 = 0.590076, b1 = 0.5, d_B = 3650, IB0 = 43.8787, kB = 2.15506, uB = 7.19919,
       phi0 = 0.791666, phi1 = 0.000737, d_CA = 10950, IC0 = 18.02366, kC = 2.36949,
       uC = 6.06349, PM = 0.774368, d_CM = 67.6952,
       th0 = 0.0749886, th1 = 0.0001191, IV0 = 1.09629, kV = 2.00048, fV0 = 0.141195, aV = 2493.41, gV = 2.91282,
       uV = 11.4321, d_VA = 10950, PVM = 0.195768, d_VM = 76.8365,
       g1 = 1.82425, cD = 0.0676909, cU = 0.0062, cT = 0.322 * 0.0676909)
}

# n_age + 1 edges (years): one group per anchor interval, the rest by width in log(1 + age)
age_edges <- function(n_age, max_age = 100) {
  anchors <- c(0, 1, 2, 5, 10, 15, 20, 21, 30, 40, 60, 80, max_age)
  lo <- anchors[-length(anchors)]; hi <- anchors[-1]
  share <- (log1p(hi) - log1p(lo)) / log1p(max_age) * (n_age - length(lo))
  cnt <- 1 + floor(share)
  top <- order(share - floor(share), decreasing = TRUE)[seq_len(n_age - sum(cnt))]
  cnt[top] <- cnt[top] + 1
  c(unlist(lapply(seq_along(lo), function(i) lo[i] + (hi[i] - lo[i]) * (seq_len(cnt[i]) - 1) / cnt[i])),
    max_age)
}

overlap <- function(lo, hi, a, b) pmax(0, pmin(hi, b) - pmax(lo, a)) / (hi - lo)

# P(exactly one wild-type | n strains, wild-type present) when the deleted mean is d:
# a zero-truncated binomial in the wild-type count. Exact solve by bisection on r = 1 - s.
p1_exact <- function(n, d) {
  m <- n - d
  lo <- rep(0, length(n)); hi <- rep(1 - 1e-12, length(n))
  for (it in 1:100) {
    r <- (lo + hi) / 2
    up <- n * (1 - r) / (1 - r^n) > m
    lo[up] <- r[up]; hi[!up] <- r[!up]
  }
  r <- (lo + hi) / 2
  out <- m * r^(n - 1)
  out[m <= 1] <- 1; out[m >= n] <- 0
  out[n <= 2] <- pmin(pmax(d[n <= 2], 0), 1)
  out[n <= 1] <- 1
  out
}

# p1 on a grid of z = log(m) / log(n) (m = n - d, the wild-type mean) and v = log(n - 2)
p1_table <- function(n_z = 201, n_v = 61, n_max = 200) {
  z <- seq(0, 1, length.out = n_z); v <- seq(0, log(n_max - 2), length.out = n_v)
  g <- expand.grid(z = z, v = v); n <- exp(g$v) + 2
  list(tab = matrix(p1_exact(n, n - exp(g$z * log(n))), n_z, n_v),
       n_z = n_z, n_v = n_v, dv = v[2], n_max = n_max)
}

# E[1/n] over the tail's shifted-geometric counts (n = K + j, P(j) = pk (1 - pk)^j, pk = 1 / (nbar - K + 1))
# on a grid of u = log(nbar - K + 1), for the tail's reservoir split; a column per state, negative binomial of size
# r[l] (mean nbar - K) where r[l] is not 1
inv_table <- function(K, r = rep(1, 4), n_inv = 121, n_max = 400) {
  u <- seq(0, log(n_max), length.out = n_inv); j <- 0:40000
  col <- function(r) if (r == 1) vapply(exp(-u), function(pk) if (pk >= 1) 1 / K else sum(pk * exp(j * log1p(-pk)) / (K + j)), 0) else
    vapply(expm1(u), function(x) if (x <= 0) 1 / K else sum(dnbinom(j, size = r, mu = x) / (K + j)), 0)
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
  n <- pmin(n, tb$n_max); m <- pmin(pmax(n - d, 1), n)
  z <- log(m) / log(n) * (tb$n_z - 1); iz <- pmin(floor(z), tb$n_z - 2); fz <- z - iz
  v <- log(n - 2) / tb$dv; iv <- pmin(floor(v), tb$n_v - 2); fv <- v - iv
  t <- tb$tab
  out <- (1 - fz) * ((1 - fv) * t[cbind(iz + 1, iv + 1)] + fv * t[cbind(iz + 1, iv + 2)]) +
    fz * ((1 - fv) * t[cbind(iz + 2, iv + 1)] + fv * t[cbind(iz + 2, iv + 2)])
  out[n <= 2] <- pmin(pmax(d[n <= 2], 0), 1)
  out[n <= 1] <- 1
  out
}


#' Annual seasonal profile from Fourier terms
#'
#' The daily profile of mosquito emergence over a year, built from the Fourier terms of rainfall as hrp2malaRia's
#' `seasonality()` builds it: the terms are summed over the 365 days of the year, normalised to a mean of 1 and floored
#' at 0.001. Give the result to [hrp2march_parameters()] as `season`.
#'
#' @param ss the 7 Fourier terms of rainfall: the intercept, then the cosine and sine terms of the first, second and
#'   third harmonics (in the order `a0, a1, b1, a2, b2, a3, b3`: hrp2malaRia's `ss`, and the `seasonal_a0` ...
#'   `seasonal_b3` rows of its `DRC` data).
#' @return 365 daily multipliers of mosquito emergence for the days of the year 1-365.
#' @examples
#' # Haut-Katanga's terms from hrp2malaRia's DRC data
#' ss <- c(0.2854, 0.3200, 0.0413, 0.0058, 0.0118, -0.0318, -0.0276)
#' season <- seasonality_profile(ss)
#' range(season)
#' which.max(season)
#' @export
seasonality_profile <- function(ss) {
  x <- 1:365
  r <- ss[1] + ss[2] * cos(2 * pi * x / 365) + ss[4] * cos(2 * 2 * pi * x / 365) + ss[6] * cos(3 * 2 * pi * x / 365) +
    ss[3] * sin(2 * pi * x / 365) + ss[5] * sin(2 * 2 * pi * x / 365) + ss[7] * sin(3 * 2 * pi * x / 365)
  r <- r / mean(r)
  r[r < 0.001] <- 0.001
  r
}

#' Build the parameters of one run
#'
#' Sets up the age and biting-heterogeneity grid, the strain layer, hrp2malaRia's human and mosquito constants, the
#' diagnostics, and the start state. The start is the model's equilibrium without seasonality, with every strain
#' detected and full adherence (as the burn-in of the reference runs), and with deleted strains at `init_freq`. The
#' result goes to [hrp2march_run()].
#'
#' @details
#' Solving the start state is the slow part of a scenario: tens of seconds at the default grid (`K = 5`, `n_age = 120`,
#' `n_het = 5`) and a couple of seconds for a small one such as `n_age = 12, n_het = 2, K = 3`. The start depends on `EIR`,
#' the first value of `ft`, `init_freq`, `nmf` and the grid and closure settings. It does not depend on `rdt_det`,
#' `rdt_nonadherence`, `microscopy_use`, `fitness`, the switch or `season`, so those elements of the returned list
#' (`rdt_v`, `nad_v`, `mic_v`, `fitness`, `sw_*`, `seas`) can be changed afterwards to rerun the same start under other
#' diagnostics.
#'
#' @param EIR hrp2malaRia's `EIR` input, per year: it sets the mosquito density by hrp2malaRia's formula. The realised
#'   EIR is an output (`eir_adult` matches hrp2malaRia's `S.dEIR` x 365). With seasonality the density is kept and
#'   emergence varies around it, as in hrp2malaRia, so the realised annual EIR shifts.
#' @param K strain-count cap (at least 3): levels hold 1 to K - 1 strains, and a tail holds K or more. The cost grows
#'   linearly in K.
#' @param n_age number of age groups after the first d.E (12) days of life, which have a group each, so the grid has
#'   `n_age + 12` groups. The default is accurate; `n_age = 12` is a coarse grid for quick checks.
#' @param n_het number of biting-heterogeneity classes (Gauss-Hermite nodes of the log-normal).
#' @param max_age oldest age in years, hrp2malaRia's `max.age`.
#' @param ft,rdt_det,rdt_nonadherence,microscopy_use the diagnostics: the share of fevers for which treatment is
#'   sought, the chance an RDT detects a host with only deleted strains, the share of non-adherence to a negative test
#'   (treated anyway), and the share of cases tested by microscopy. Each is a single value, or a vector of values at the
#'   knot times `tt` (days). A value holds from its knot time, that is from day `tt + 1`, so hrp2malaRia's value for
#'   day d of a run is the knot at time d - 1.
#' @param tt knot times in days, the first 0 and increasing, for time-varying `ft`, `rdt_det`, `rdt_nonadherence` and
#'   `microscopy_use`.
#' @param switch_threshold,switch_delay,switch_microscopy_use hrp2malaRia's threshold switch. Once the share of the last
#'   365 days' clinical cases that carry only deleted strains exceeds `switch_threshold` (`NA`: no switch), microscopy
#'   use becomes `switch_microscopy_use` after `switch_delay` years. The window must hold a full 365 days, so the
#'   switch cannot trigger before day 366.
#' @param season `NULL` for no seasonality, or 365 daily multipliers of mosquito emergence for the days of the year 1-365,
#'   for example from [seasonality_profile()].
#' @param season_t0 hrp2malaRia's global time (days) at the twin's time 0, which sets the day of the year the run starts
#'   on: its time at seeding for the reference runs' staging (burn-in, then continuation), 0 for a fresh run.
#' @param fitness relative fitness of deleted strains (hrp2malaRia's `fitness`): it weights their share of the
#'   reservoir when a new infection's strain is drawn.
#' @param init_freq deleted share of strains at the start, assigned to strains independently.
#' @param nmf include non-malarial fevers (hrp2malaRia's `include.nmf`).
#' @param fever_age_breaks,annual_nmf,nmf_multiplier hrp2malaRia's `fever.age.breaks` (years), `annual.nmf.per.age.bracket`
#'   (fevers per person per year, for each of which treatment is sought with probability `ft`) and `nmf.multiplier`.
#' @param ibm_version the hrp2malaRia behaviour to follow, `"0.2.2"` (the default) or `"0.2.3"`. Version 0.2.3 fixes
#'   these: newborns are bitten at their own rate, not their predecessor's, for their first d.E (12) days; hosts who
#'   died within the d.gam - 1 days the reservoir looks back no longer count in it (0.2.2 counts them, and A hosts with a
#'   newborn's immunity, so fully infectious); a new infection's strain is drawn from the reservoir d.E + delay.mos days
#'   earlier, not delay.mos; under-5 cases, severe cases and deaths count ages below 5 years, as their denominator does
#'   (0.2.2: up to 5 years and a day); the top fever age band is open ended.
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
#' @export
hrp2march_parameters <- function(EIR = 20, K = 5, n_age = 120, n_het = 5, max_age = 100,
                                 ft = 0.4, rdt_det = 1, rdt_nonadherence = 0, microscopy_use = 0,
                                 tt = 0, switch_threshold = NA, switch_delay = 0, switch_microscopy_use = 1,
                                 season = NULL, season_t0 = 0,
                                 fitness = 1, init_freq = 0.06, nmf = FALSE,
                                 fever_age_breaks = c(-0.1, 1, 2, 3, 4, 5, 7, 9, 11, 13, 15, 20, 25, 30, 101),
                                 annual_nmf = c(2.235, 1.841, 1.503, 1.175, 0.928, 0.67, 0.486, 0.512, 0.475,
                                                0.429, 0.652, 0.747, 0.804, 0.789),
                                 nmf_multiplier = 1, ibm_version = "0.2.2",
                                 ica_var = TRUE, imm_state = TRUE, n_q = 9, tail_r = 1) {
  stopifnot(K >= 3, ibm_version %in% c("0.2.2", "0.2.3"), length(tail_r) %in% c(1, 4), all(tail_r > 0))
  v23 <- ibm_version == "0.2.3"; newborn_bite_lag <- !v23
  p <- ibm_defaults()
  ## grid and demography: a group per day for the first d.E days of life (everyone moves on daily),
  ## then age_edges() from there
  e <- age_edges(n_age, max_age); n_nb <- p$d_E
  edges <- c((0:n_nb) / 365, e[e > (n_nb + 0.5) / 365])
  n_age <- length(edges) - 1
  lo <- edges[-length(edges)] * 365; hi <- edges[-1] * 365; w <- hi - lo
  mu <- 1 - exp(-1 / (p$d_death * 365))
  r_age <- mu / expm1(mu * w)
  r_age[seq_len(n_nb)] <- 1 - mu
  # second-order ageing: from a group's centre to its upper edge, less half a day, over the distance
  # between the centres of it and the group below; 0 in the daily groups and the group after them
  th <- c(0, (w[-1] - 1) / (w[-n_age] + w[-1])); th[seq_len(n_nb + 1)] <- 0
  prop <- numeric(n_age); prop[1] <- 1 / (r_age[1] + mu)
  for (i in seq_len(n_age)[-1]) prop[i] <- prop[i - 1] * r_age[i - 1] / (r_age[i] + mu)
  prop <- prop / sum(prop)
  psi <- 1 - p$rho * p$a0 / w * (exp(-lo / p$a0) - exp(-hi / p$a0))
  pie_a <- psi / sum(prop * psi)
  gq <- malariaEquilibrium::gq_normal(n_het)
  zeta <- exp(gq$nodes * sqrt(p$zeta_sd) - p$zeta_sd / 2)
  ## Relative biting rate wb, and reservoir weight wr. With newborn_bite_lag a newborn is bitten at its
  ## predecessor's rate for d.E days, so in the daily groups the het index is the predecessor's class: the
  ## age factor of the dead (age-weighted by deaths) times their zeta, as one log-normal with those two
  ## moments on the same nodes. Its own (independent) zeta averages to sum(het_wt * zeta) in the reservoir.
  dth <- mu * prop; dth[n_age] <- dth[n_age] + r_age[n_age] * prop[n_age]
  m1 <- sum(dth * pie_a) / sum(dth); s2 <- log(sum(dth * pie_a^2) / sum(dth) / m1^2) + p$zeta_sd
  nb <- seq_len(n_nb)
  wb <- wr <- outer(pie_a, zeta)
  wb[nb, ] <- rep(exp(log(m1) - s2 / 2 + sqrt(s2) * gq$nodes), each = n_nb)
  wr[nb, ] <- pie_a[nb] * sum(gq$weights * zeta)
  if (!newborn_bite_lag) wb <- wr <- outer(pie_a, zeta)
  # daily fever probability by age band, averaged over each group's ages
  fb <- fever_age_breaks * 365
  if (v23) fb[length(fb)] <- Inf   # open-ended top band
  pf <- if (nmf) vapply(seq_len(n_age), function(i)
    sum(overlap(lo[i], hi[i], fb[-length(fb)], fb[-1]) * -expm1(-nmf_multiplier * annual_nmf / 365)), 0) else rep(0, n_age)
  pd_res <- 1 - (1 - mu - c(rep(0, n_age - 1), r_age[n_age]))^(p$delay_gam - 1)   # P(death within d.gam - 1 days)
  ## strain layer
  tb <- p1_table()
  nl <- K
  nn <- c(1:(K - 1), K)
  vidx <- function(n) {
    v <- ifelse(n >= 3, log(pmax(n, 3) - 2) / tb$dv, 0)
    iv <- pmin(floor(v), tb$n_v - 2)
    list(iv = as.integer(iv), fv = v - iv, lz = ifelse(n >= 3, (tb$n_z - 1) / log(pmax(n, 3)), 0))
  }
  vl <- vidx(nn); vK <- vidx(K)
  ## one day's progression probabilities, with the IBM's within-day chains
  pr <- 1 - exp(-1 / c(D = p$d_D, A = p$d_A, U = p$d_U, T = p$d_T, P = p$d_P))
  mv0 <- (0.4212434 + 0.018553 + 0.006762714) * EIR + 0.5143586   # the IBM's mv_eq
  tt <- as.numeric(tt); n_tt <- length(tt)
  stopifnot(tt[1] == 0, !is.unsorted(tt, strictly = TRUE), is.null(season) || length(season) == 365,
            lengths(list(ft, rdt_det, rdt_nonadherence, microscopy_use)) %in% c(1, n_tt))   # one value, or one per knot
  if (n_tt == 1) tt <- c(tt, tt + 1)   # interpolate() wants two knots
  rep_t <- function(x) rep_len(as.numeric(x), length(tt))

  pars <- list(
    n_age = n_age, n_het = n_het, K = K, n_lev = nl, n_z = tb$n_z, n_v = tb$n_v,
    n_lag = p$d_E - 1, lag_g = p$delay_gam - 1, d_mos = p$delay_mos,
    n_res = p$delay_gam + p$delay_mos - 1 + if (v23) p$d_E else 0, n_tt = length(tt), n_nb = n_nb, i_mix = if (newborn_bite_lag) n_nb + 1 else 0,
    r_age = r_age, th = th, wb = wb, wr = wr,
    fd = 1 - (1 - p$fD0) / (1 + ((lo + hi) / 2 / p$aD)^p$gD),
    icm_f = p$d_CM / w * (exp(-lo / p$d_CM) - exp(-hi / p$d_CM)),
    # severe disease: the age factor at the group's middle (as fd) and the maternal decay averaged over it (as icm_f);
    # deaths per severe case as postie (hospitalised severe / 0.8, treated relative risk 0.58 against a baseline coverage
    # of 0.1, case fatality 0.065 in hospital and 0.60 outside)
    fv = 1 - (1 - p$fV0) / (1 + ((lo + hi) / 2 / p$aV)^p$gV),
    ivm_f = p$d_VM / w * (exp(-lo / p$d_VM) - exp(-hi / p$d_VM)),
    th0 = p$th0, th1 = p$th1, IV0 = p$IV0, kV = p$kV, PVM = p$PVM, eV = exp(-1 / p$d_VA),
    uv = p$uV - 1, refV = floor(p$uV - 1), frcV = p$uV - 1 - floor(p$uV - 1),   # the model unrolls refV = 10
    # a never-boosted host's chance a boost is allowed: none in its first refV days (as if boosted at birth), then the
    # daily groups' cohort rule with only the birth "boost"
    bv0 = ifelse(seq_len(n_age) <= n_nb, (1 - (p$uV - 1 - floor(p$uV - 1))) * (seq_len(n_age) > floor(p$uV - 1)) +
                   (p$uV - 1 - floor(p$uV - 1)) * (seq_len(n_age) > floor(p$uV - 1) + 1), 1),
    sev_rr = 0.58, sev_sc = (0.8 * 0.065 + 0.2 * 0.60) / 0.8 / (0.1 * 0.58 + 0.9),
    # P(death within delay.gam - 1 days): the IBM counts these A hosts' infectiousness with a newborn's immunity
    pd_A = if (v23) rep(0, n_age) else pd_res,
    ps_res = if (v23) 1 - pd_res else rep(1, n_age),   # 0.2.3: those who die meanwhile count for nothing
    # the IBM's age windows in whole days: cases to 5 years and a day, 2-10 and adults strictly above
    mask20 = overlap(lo, hi, 20 * 365, 21 * 365), w_u5 = overlap(lo, hi, 0, 5 * 365),
    w_u5c = overlap(lo, hi, 0, 5 * 365 + if (v23) 0 else 1), w_210 = overlap(lo, hi, 2 * 365 + 1, 10 * 365),
    w_ad = overlap(lo, hi, 18 * 365 + 1, max_age * 365),
    het_wt = gq$weights, mu = mu,
    # a single strain is never lost (ln = 0 at n = 1)
    nn = nn, cn = c(1:(K - 1), 0), ln = c(0, 1 - exp(-(2:(K - 1)) / (p$d_A + p$d_U)), 0),
    inv_n = c(1 / (1:(K - 1)), 0), fdn = c((0:(K - 2)) / (1:(K - 1)), 0),
    lz = vl$lz, fvl = vl$fv, ivl = vl$iv,
    wa_res = c(rep(1, K - 1), 0), wn_res = c(1 / (1:(K - 1)), 0),
    p1_tab = tb$tab, lzK = vK$lz, fvK = vK$fv, ivK = vK$iv,
    mu_s = 1 / (p$d_A + p$d_U),
    cDD = 1 - pr[["D"]], cDA = pr[["D"]] * (1 - pr[["A"]]), cDU = pr[["D"]] * pr[["A"]] * (1 - pr[["U"]]),
    cDS = pr[["D"]] * pr[["A"]] * pr[["U"]], cAA = 1 - pr[["A"]], cAU = pr[["A"]] * (1 - pr[["U"]]),
    cAS = pr[["A"]] * pr[["U"]], cUU = 1 - pr[["U"]], cUS = pr[["U"]],
    cTT = 1 - pr[["T"]], cTP = pr[["T"]] * (1 - pr[["P"]]), cTS = pr[["T"]] * pr[["P"]],
    cPP = 1 - pr[["P"]], cPS = pr[["P"]],
    eB = exp(-1 / p$d_B), eC = exp(-1 / p$d_CA), eD = exp(-1 / p$d_ID),
    ub = p$uB - 1, uc = p$uC - 1, ud = p$uD - 1,
    refB = floor(p$uB - 1), refC = floor(p$uC - 1), refD = floor(p$uD - 1),
    frcB = p$uB - 1 - floor(p$uB - 1), frcC = p$uC - 1 - floor(p$uC - 1), frcD = p$uD - 1 - floor(p$uD - 1),
    n_pad = 12, n_cb = 12 + n_nb + 1,
    b0 = p$b0, b1 = p$b1, IB0 = p$IB0, kB = p$kB,
    phi0 = p$phi0, phi1 = p$phi1, IC0 = p$IC0, kC = p$kC, PM = p$PM,
    d1 = p$d1, ID0 = p$ID0, kD = p$kD, cD = p$cD, cU = p$cU, cT = p$cT, g1 = p$g1,
    a_k = p$a_k, mu0 = p$mu0, mv0 = mv0, surv0 = exp(-p$mu0 * p$delay_mos),
    tt = tt, ft_v = rep_t(ft), rdt_v = rep_t(rdt_det), mic_v = rep_t(microscopy_use),
    nad_v = rep_t(rdt_nonadherence), fitness = fitness, pf = pf,
    sw_on = as.integer(!is.null(switch_threshold) && !is.na(switch_threshold)),
    sw_thr = if (is.null(switch_threshold) || is.na(switch_threshold)) 1 else switch_threshold,
    sw_del = round(365 * switch_delay), sw_mic = switch_microscopy_use,
    seas = if (is.null(season)) rep(1, 365) else season, seas_t0 = season_t0)
  ## within-cell spread of clinical immunity: the variance closure with its quadrature and the daily-geometric T and
  ## P stays; immunity by infection state
  gqv <- malariaEquilibrium::gq_normal(n_q); qT <- pars$cTT; qP <- pars$cPP
  pars <- c(pars, list(ica_var = as.integer(ica_var),
                       n_q = n_q, zq = gqv$nodes, wq = gqv$weights, n_oc = pars$refC + 2,   # the model unrolls refC = 5
                       mT_ = 1 / (1 - qT), mP_ = 1 / (1 - qP), vT_ = qT / (1 - qT)^2, vP_ = qP / (1 - qP)^2,
                       imm_state = as.integer(imm_state), ez = c(pars$eC, pars$eD, pars$eV)))
  tail_r <- rep_len(as.numeric(tail_r), 4)
  pars <- c(pars, inv_table(K, tail_r), list(tail_nb = as.integer(any(tail_r != 1)), tail_r = tail_r))
  c(pars, equilibrium_start(pars, prop, init_freq))
}
