#' The compiled model
#'
#' The `odin2` generator of the twin, compiled when the package is installed from `inst/odin/hrp2march_generator.R`.
#' [hrp2march_run()] uses it. It can also be given to [dust2::dust_system_create()] with the output of
#' [hrp2march_parameters()], to work with the system directly (for example to set the state or read a different set
#' of variables).
#'
#' @format A `dust_system_generator`.
#' @seealso [hrp2march_run()], [hrp2march_parameters()]
#' @examples
#' pars <- hrp2march_parameters(EIR = 20, n_age = 12, n_het = 2, K = 3)
#' sys <- dust2::dust_system_create(hrp2march_generator, pars, n_particles = 1)
#' dust2::dust_system_set_state_initial(sys)
#' dust2::dust_system_run_to_time(sys, 30)
#' @name hrp2march_generator
#' @export hrp2march_generator
NULL

# the model's outputs, in the order the run returns them
output_names <- c("freq_strain", "freq_res", "freq_inoc", "prev_all", "prev_u5", "pfpr_210",
                  "pcr_210", "inc_all", "inc_u5", "mono_clin", "eir_yr", "eir_adult",
                  "eir_expected",
                  "S_tot", "D_tot", "A_tot", "U_tot", "T_tot", "P_tot", "N_tot",
                  "mstr_D", "mstr_A", "mstr_U", "mstr_T",
                  "pcr_all", "sev_all", "sev_u5", "dth_all", "dth_u5", "mic_use", "mono_win", "trig")

#' Run the model
#'
#' Runs the twin day by day from the start state in `pars`, or from `state`, and returns the daily outputs. A day's
#' outputs describe its start state, except incidence, severe cases and deaths, which are the day's.
#'
#' @param pars the parameter list from [hrp2march_parameters()], or `NULL` (the default) to build it from `...`.
#' @param days number of days to run. Name it when `pars` is left out (`hrp2march_run(days = 365, EIR = 5)`).
#' @param state optional full state vector to start from, for example the `state` returned by an earlier run, which
#'   continues that run with `pars` (time restarts at 0, so time-varying inputs and the switch window count from the
#'   restart).
#' @param every save the outputs every this many days (from day `every`).
#' @param burn_years years to run first, before time 0, as the reference runs' burn-in: every strain detected, full
#'   adherence, no microscopy, fitness 1, no switch, and `ft` at its first value. The run then continues from that
#'   state with `pars`, with the switch window emptied (as `hrp2malaRia` does at seeding). Use it for a seasonal start,
#'   where the burn-in settles the model into its yearly cycle.
#' @param ... used when `pars` is `NULL`: arguments of [hrp2march_parameters()], including any `hrp2malaRia` constant by
#'   name (see [ibm_defaults()]). Not allowed together with `pars`, which has already been built.
#' @return A list with
#'   * `out`: a data frame with one row per saved day, the column `day` and the outputs in the table below;
#'   * `state`: the final state vector;
#'   * `burn`: the burn-in's outputs as `out` (NULL when `burn_years = 0`).
#'
#'   | Output | Meaning |
#'   | --- | --- |
#'   | `freq_strain` | deleted share of the strains carried by hosts |
#'   | `freq_res`, `freq_inoc` | deleted share of the infectious reservoir, and of new inoculations |
#'   | `prev_all`, `prev_u5` | prevalence of infection, all ages and under 5 |
#'   | `pfpr_210`, `pcr_210` | microscopy and PCR prevalence in 2-10 year olds |
#'   | `pcr_all` | PCR prevalence, all ages |
#'   | `inc_all`, `inc_u5` | clinical cases per person per day, all ages and under 5 |
#'   | `mono_clin` | share of clinical cases carrying only deleted strains |
#'   | `sev_all`, `sev_u5` | severe cases per person per day |
#'   | `dth_all`, `dth_u5` | deaths per person per day |
#'   | `eir_yr` | annual EIR of the population |
#'   | `eir_adult` | annual EIR of over-18s, as `hrp2malaRia`'s `S.dEIR` x 365 (at most one bite a day) |
#'   | `eir_expected` | expected infectious bites per over-18 per year |
#'   | `S_tot`, `D_tot`, `A_tot`, `U_tot`, `T_tot`, `P_tot`, `N_tot` | share of the population susceptible, clinically diseased, asymptomatic, subpatent, treated, in prophylaxis, and the population total (1) |
#'   | `mstr_D`, `mstr_A`, `mstr_U`, `mstr_T` | mean strains per host in each infected state |
#'   | `mic_use` | microscopy use in force, after any switch |
#'   | `mono_win` | the switch window's share of deletion-only clinical cases |
#'   | `trig` | the day the threshold switch triggered, 0 before |
#' @examples
#' # a small grid, for speed; strong selection against deleted strains (the RDT misses them)
#' pars <- hrp2march_parameters(EIR = 20, rdt_det = 0, n_age = 12, n_het = 2, K = 3)
#' run <- hrp2march_run(pars, days = 3 * 365, every = 30)
#' run$out[c("day", "freq_strain", "pfpr_210", "inc_all")]
#'
#' # the same, building the parameters in the call, with a longer treated episode
#' run <- hrp2march_run(days = 3 * 365, every = 30, EIR = 20, rdt_det = 0, d_T = 6,
#'                      n_age = 12, n_het = 2, K = 3)
#' @export
hrp2march_run <- function(pars = NULL, days, state = NULL, every = 1, burn_years = 0, ...) {
  # pars must be a parameter list or NULL (an unnamed number first is most likely days)
  if (!is.null(pars) && !is.list(pars)) {
    stop("pars must be the list from hrp2march_parameters(); name days when leaving pars out", call. = FALSE)
  }

  # the parameters: given, or built from ...; not both, since a built list already holds its inputs
  if (is.null(pars)) {
    pars <- hrp2march_parameters(...)
  } else if (...length() > 0) {
    stop("give either pars or arguments for hrp2march_parameters() in ..., not both", call. = FALSE)
  }

  # the system at the start state in pars, and where each variable sits in its state vector
  sys <- dust2::dust_system_create(hrp2march_generator, pars, n_particles = 1)
  dust2::dust_system_set_state_initial(sys)
  ix <- dust2::dust_unpack_index(sys)
  burn <- NULL

  # burn-in: the same run with every strain detected, full adherence, no microscopy, ft at its first value,
  # fitness 1 and no switch
  if (burn_years > 0) {
    pb <- pars
    pb$rdt_v[] <- 1; pb$nad_v[] <- 0; pb$mic_v[] <- 0; pb$ft_v[] <- pars$ft_v[1]; pb$fitness <- 1; pb$sw_on <- 0L
    pb$seas_t0 <- (pars$seas_t0 - round(365 * burn_years)) %% 365   # so that it ends on the day of the year pars starts at

    # run it, keep its outputs, and carry its final state on with the switch window emptied, as the IBM at
    # seeding
    b <- hrp2march_run(pb, round(365 * burn_years), state, every)
    burn <- b$out; state <- b$state
    state[c(ix$clin_hist, ix$mono_hist, ix$trig)] <- 0
  }

  # start from the given state, or the burn-in's
  if (!is.null(state)) dust2::dust_system_set_state(sys, state)

  # the outputs, saved every `every` days
  idx <- unlist(ix[output_names])
  times <- seq(every, days, by = every)

  # run, with one row per saved day
  y <- dust2::dust_system_simulate(sys, times, index_state = idx)
  out <- data.frame(day = times, t(matrix(y, nrow = length(idx))))
  names(out) <- c("day", output_names)
  list(out = out, state = dust2::dust_system_state(sys), burn = burn)
}
