# Run the twin at every bank setting (NMF off and on, the threshold switch, seasonality, long runs and steps in
# the inputs) and run the checks on the twin
# itself (conservation, flat start, neutrality, strain cap, run time). Saves twin.rds (the bank's long format,
# seed NA) and twin_checks.rds (the check results 04_compare.R scores). About 45 minutes on 12 cores.
# Run from the package root, with hrp2march installed (the compiled model loads like any package).
bank_name <- "bank"
K <- 8                      # strain cap of the twin used for every comparison
K_ref <- 30                 # cap the strain-cap claim compares against

library(hrp2march)
dir <- "validation"
stem <- sub("bank$", "", bank_name)                  # prefix of the output files (none for "bank")
bank <- readRDS(file.path(dir, paste0(bank_name, ".rds")))
settings <- read.csv(file.path(dir, "bank_settings.csv"))
settings <- settings[settings$id %in% bank$id, ]

## the twin at one setting ----
ts <- settings
out_cols <- c("freq_strain", "prev_all", "pfpr_210", "pcr_210", "inc_all", "inc_u5", "mono_clin",
              "eir_adult", "S_tot", "D_tot", "A_tot", "U_tot", "T_tot", "P_tot",
              "pcr_all", "sev_all", "sev_u5", "dth_all", "dth_u5")
sw_delay <- function(s) if (is.na(s$switch_delay)) 0 else s$switch_delay   # as the bank's call
has <- function(s, v) !is.null(s[[v]]) && !is.na(s[[v]])                      # the new settings' columns
# the bank's burn-in years, and the IBM's time at seeding (the burn-in call's last time: 365 x years + 1 rounded up to a
# multiple of the storage interval, 30), which fixes the day of the year for seasonal settings
burn_years <- if (is.null(attr(bank, "design")$burn_in_years)) 40 else attr(bank, "design")$burn_in_years
seed_t <- ceiling((365 * burn_years + 1) / 30) * 30
drc <- if (any(!is.na(settings$season))) { e <- new.env(); utils::data("DRC", package = "hrp2malaRia", envir = e); e$DRC }

twin_setting <- function(s) {
  grid <- sort(bank$year[bank$id == s$id & bank$seed == min(bank$seed[bank$id == s$id])])
  days <- max(round(grid * 365))
  # a step in ft or rdt_nonadherence step_year years after seeding: the IBM's new value from day round(365 x step_year) + 1
  step <- function(x, input) if (has(s, "step_input") && s$step_input == input) c(x, s$step_to) else x
  tt <- if (has(s, "step_input")) c(0, round(365 * s$step_year)) else 0
  # seasonal settings: the province's profile, the IBM's phase at seeding, and the bank's burn-in from the start
  season <- if (has(s, "season")) seasonality_profile(unlist(drc[1:7, s$season]))
  p <- hrp2march_parameters(EIR = s$eir, K = K, ft = step(s$ft, "ft"), rdt_det = s$rdt_det,
                            rdt_nonadherence = step(s$rdt_nonadherence, "rdt_nonadherence"), tt = tt,
                            microscopy_use = s$microscopy_use, fitness = s$fitness, init_freq = 0.06, nmf = s$nmf,
                            switch_threshold = s$switch_threshold, switch_delay = sw_delay(s),
                            season = season, season_t0 = if (is.null(season)) 0 else seed_t)
  r <- hrp2march_run(p, days, burn_years = if (is.null(season)) 0 else burn_years)
  o <- r$out
  trig <- tail(o$trig, 1); trig <- if (trig > 0) trig else NA   # the trigger day, NA if never
  # before seeding the twin sits at its start, under the burn-in's diagnostics (every strain detected: deaths)
  o0 <- hrp2march_run(modifyList(p, list(rdt_v = 1 + 0 * p$rdt_v, nad_v = 0 * p$nad_v, mic_v = 0 * p$mic_v)), 1)$out
  # mean over the 30 days to each storage time, as the IBM's series
  end <- pmax(round(grid * 365), 1); start <- pmax(end - 29, 1)
  wmean <- function(x) { cs <- c(0, cumsum(x)); (cs[end + 1] - cs[start]) / (end - start + 1) }
  w <- lapply(o[out_cols], wmean); w$clin_mono <- wmean(o$mono_clin * o$inc_all) / wmean(o$inc_all)
  pre <- grid < 0
  w <- lapply(w, function(x) replace(x, pre, NA))
  for (v in setdiff(out_cols, c("freq_strain", "mono_clin"))) w[[v]][pre] <- o0[[v]][1]
  if (!is.null(season)) {   # seasonal: the burn-in's 30-day means at the storage times before seeding
    bd <- nrow(r$burn); eb <- bd + round(grid[pre] * 365); sb <- eb - 29
    cb <- function(x) { cs <- c(0, cumsum(x)); (cs[eb + 1] - cs[sb]) / 30 }
    for (v in setdiff(out_cols, c("freq_strain", "mono_clin"))) w[[v]][pre] <- cb(r$burn[[v]])
  }
  data.frame(id = s$id, seed = NA_integer_, set = s$set, eir = s$eir, ft = s$ft, rdt_det = s$rdt_det,
             microscopy_use = s$microscopy_use, rdt_nonadherence = s$rdt_nonadherence, fitness = s$fitness,
             nmf = s$nmf, switch_threshold = s$switch_threshold, switch_delay = s$switch_delay, year = grid,
             pfpr_210 = w$pfpr_210, pcr_210 = w$pcr_210, pcr_all = w$pcr_all, prev_all = w$prev_all,
             inc = 365 * w$inc_all, inc_05 = 365 * w$inc_u5, severe = 365 * w$sev_all, severe_05 = 365 * w$sev_u5,
             deaths = 365 * w$dth_all, deaths_05 = 365 * w$dth_u5, freq = w$freq_strain, clin_mono = w$clin_mono,
             eir_adult = w$eir_adult, microscopy_use_t = ifelse(pre, 0, o$mic_use[end]),
             s_S = w$S_tot, s_D = w$D_tot, s_A = w$A_tot, s_U = w$U_tot, s_T = w$T_tot, s_P = w$P_tot,
             switch_trigger = trig / 365, switch_time = (trig + round(365 * sw_delay(s))) / 365)
}

## checks on the twin itself, fevers off and on, timed on one core before the parallel work ----
neutral <- lapply(seq_len(6), function(i) {
  e <- rep(c(2, 20, 100), 2)[i]; nmf <- i > 3
  p <- hrp2march_parameters(EIR = e, K = K, ft = 0.4, rdt_det = 1, fitness = 1, init_freq = 0.06, nmf = nmf)
  secs <- system.time(o <- hrp2march_run(p, 20 * 365)$out)[["elapsed"]]
  chk <- c("pfpr_210", "pcr_210", "pcr_all", "prev_all", "inc_all", "sev_all", "dth_all", "eir_adult")
  list(eir = e, nmf = nmf, secs = secs, cons = max(abs(o$N_tot - 1)), neutral = max(abs(o$freq_strain - 0.06)),
       flat = sapply(chk, function(v) max(abs(o[[v]] / o[[v]][1] - 1))))
})
neutral_f <- expand.grid(f0 = c(0.06, 0.5, 0.9), eir = c(2, 200), nmf = c(FALSE, TRUE))   # away from a low deleted share
neutral_f$drift <- unlist(parallel::mclapply(seq_len(nrow(neutral_f)), function(i) {
  p <- hrp2march_parameters(EIR = neutral_f$eir[i], K = K, ft = 0.4, rdt_det = 1, fitness = 1, init_freq = neutral_f$f0[i],
                            nmf = neutral_f$nmf[i])
  max(abs(hrp2march_run(p, 20 * 365)$out$freq_strain - neutral_f$f0[i]))
}, mc.cores = 12))
slope_k <- function(e, k, nmf = FALSE) {                 # selection coefficient of a strong-selection run
  o <- hrp2march_run(hrp2march_parameters(EIR = e, K = k, ft = 0.4, rdt_det = 0, init_freq = 0.06, nmf = nmf), 20 * 365)$out
  f <- tapply(o$freq_strain, ceiling(o$day / 365), mean)
  unname(coef(lm(log(f / (1 - f)) ~ I(seq_along(f))))[2])
}
cap <- expand.grid(eir = c(2, 20, 100), K = sort(unique(c(3, 5, K, 10, K_ref))))
cap$twin <- unlist(parallel::mclapply(seq_len(nrow(cap)), function(i) slope_k(cap$eir[i], cap$K[i]), mc.cores = 12))
cap_nmf <- expand.grid(eir = c(2, 20, 100), K = c(K, K_ref))  # fevers on: reported beside the claim, not scored
cap_nmf$twin <- unlist(parallel::mclapply(seq_len(nrow(cap_nmf)), function(i) slope_k(cap_nmf$eir[i], cap_nmf$K[i], TRUE), mc.cores = 6))

## the twin at every setting, and save ----
twin <- do.call(rbind, parallel::mclapply(split(ts, ts$id), twin_setting, mc.cores = 12))
rownames(twin) <- NULL
attr(twin, "design") <- list(K = K, n_age = 132, n_het = 5, init_freq = 0.06, hrp2march = as.character(packageVersion("hrp2march")),
                             ica_var = TRUE, imm_state = TRUE)                    # the closures, as hrp2march_parameters()
saveRDS(twin, file.path(dir, paste0(stem, "twin.rds")), compress = "xz")
saveRDS(list(neutral = neutral, neutral_f = neutral_f, cap = cap, cap_nmf = cap_nmf, K = K, K_ref = K_ref),
        file.path(dir, paste0(stem, "twin_checks.rds")))
