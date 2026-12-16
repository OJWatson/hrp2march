# A small grid (24 age groups, 2 heterogeneity classes, strain cap 3) whose start state solves in about 2 seconds.
# Parameters are cached, so a build shared by several tests is solved once.
.pars_cache <- new.env()
small_pars <- function(...) {
  args <- list(n_age = 12, n_het = 2, K = 3, ...)
  key <- paste(deparse(args), collapse = "")
  if (is.null(.pars_cache[[key]])) .pars_cache[[key]] <- do.call(hrp2march_parameters, args)
  .pars_cache[[key]]
}

run_small <- function(days, ..., every = 1, burn_years = 0) {
  hrp2march_run(small_pars(...), days, every = every, burn_years = burn_years)$out
}

output_names <- c("freq_strain", "freq_res", "freq_inoc", "prev_all", "prev_u5", "pfpr_210", "pcr_210", "inc_all",
                  "inc_u5", "mono_clin", "eir_yr", "eir_adult", "eir_expected", "S_tot", "D_tot", "A_tot", "U_tot",
                  "T_tot", "P_tot", "N_tot", "mstr_D", "mstr_A", "mstr_U", "mstr_T", "pcr_all", "sev_all", "sev_u5",
                  "dth_all", "dth_u5", "mic_use", "mono_win", "trig")

# the largest relative change of a series from its first value
max_rel_change <- function(x) max(abs(x / x[1] - 1))
