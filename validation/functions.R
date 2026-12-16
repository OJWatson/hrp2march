# One reference bank run with hrp2malaRia: a burn-in, then the same population continued with
# deleted strains set to 6% of all strains. Returns one row per monthly storage time from 2 years
# before seeding to the end, with rates per person per year and `year` measured from seeding.

run_bank <- function(id, set, eir, ft, rdt_det, microscopy_use, rdt_nonadherence, fitness, nmf,
                     switch_threshold, switch_delay, seed, N = 1e5, burn_years = 40, years = 20,
                     season = NA, step_input = NA, step_year = NA, step_to = NA) {

  set.seed(seed)

  # seasonal profile: Fourier terms of a DRC province from the package's own data, passed to both
  # calls (a continuation without ss runs with no seasonality)
  ss <- if (is.na(season)) NULL else unlist(hrp2malaRia::DRC[1:7, season])

  # a step in ft or rdt.nonadherence step_year years after seeding, as one value per day of the
  # continuation (365 * years + 1 rounded up to a multiple of storage)
  n_days <- ceiling((365 * years + 1) / 30) * 30
  stepped <- function(x, input) {
    if (is.na(step_input) || step_input != input) return(x)
    rep(c(x, step_to), c(round(365 * step_year), n_days - round(365 * step_year)))
  }

  # burn-in as in the old bank: the setting's transmission, treatment and NMF, but the package's
  # default diagnostics and fitness (rdt.det 1, no microscopy, full adherence, fitness 1), so
  # deleted strains carry no advantage or cost before seeding
  burn <- hrp2malaRia::hrp2_Simulation(
    EIR = eir / 365, ft = ft, include.nmf = nmf, N = N, years = burn_years, time.step = 1,
    storage = 30, max.age = 100, d.CM = 67.7, strains.0 = 20, ss = ss
  )
  seed_t <- max(burn$Time)

  # continuation: reload needs a non-NULL ID, the population itself comes through direct.input
  res <- hrp2malaRia::hrp2_Simulation(
    ID = "burn-in", direct.input = burn, desired.freq = 0.06,
    EIR = eir / 365, ft = stepped(ft, "ft"), include.nmf = nmf, N = N, years = years, time.step = 1,
    storage = 30, max.age = 100, d.CM = 67.7, ss = ss,
    rdt.det = rdt_det, microscopy.use = microscopy_use,
    rdt.nonadherence = stepped(rdt_nonadherence, "rdt_nonadherence"),
    fitness = fitness,
    switch.threshold = if (is.na(switch_threshold)) NULL else switch_threshold,
    switch.delay = if (is.na(switch_delay)) 0 else switch_delay
  )
  rm(burn)

  # the full result keeps the burn-in series; S.Status (time in each state) is only in the full
  # result, not in just_storage_results output
  keep <- res$S.Times > seed_t - 2 * 365.25
  status <- t(res$S.Status[, keep, drop = FALSE])
  colnames(status) <- paste0("s_", c("S", "D", "A", "U", "T", "P"))
  clin_mono <- res$S.Clin.Mono.D[keep] / res$S.Incidence[keep]
  clin_mono[is.na(clin_mono)] <- 0

  data.frame(
    id = id, seed = seed, set = set, eir = eir, ft = ft, rdt_det = rdt_det,
    microscopy_use = microscopy_use, rdt_nonadherence = rdt_nonadherence, fitness = fitness,
    nmf = nmf, switch_threshold = switch_threshold, switch_delay = switch_delay,
    years_after = years, season = season, step_input = step_input, step_year = step_year,
    step_to = step_to,
    year = (res$S.Times[keep] - seed_t) / 365,
    pfpr_210 = res$S.Micro.210[keep],
    pcr_210 = res$S.PCR.210[keep],
    pcr_all = res$S.PCR.All[keep],
    prev_all = res$S.Prev.All[keep],
    inc = res$S.Incidence[keep] * 365,
    inc_05 = res$S.Incidence.05[keep] * 365,
    severe = res$S.Severe[keep] * 365,
    severe_05 = res$S.Severe.05[keep] * 365,
    deaths = res$S.Deaths[keep] * 365,
    deaths_05 = res$S.Deaths.05[keep] * 365,
    freq = res$S.N.Dels[keep],
    clin_mono = clin_mono,
    eir_adult = res$S.dEIR[keep] * 365,
    microscopy_use_t = res$S.Microscopy.Use[keep],
    status,
    switch_trigger = (res$Switch.Trigger.Time - seed_t) / 365,
    switch_time = (res$Switch.Time - seed_t) / 365
  )
}
