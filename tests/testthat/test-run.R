test_that("a run returns the documented outputs on the saved days", {
  r <- hrp2march_run(small_pars(), 60, every = 10)
  expect_named(r, c("out", "state", "burn"))
  expect_equal(names(r$out), c("day", output_names))
  expect_equal(r$out$day, seq(10, 60, by = 10))
  expect_true(all(is.finite(as.matrix(r$out))))
  expect_null(r$burn)
  expect_type(r$state, "double")
})

test_that("the generator is what the run uses", {
  expect_s3_class(hrp2march_generator, "dust_system_generator")
  sys <- dust2::dust_system_create(hrp2march_generator, small_pars(), n_particles = 1)
  dust2::dust_system_set_state_initial(sys)
  dust2::dust_system_run_to_time(sys, 30)
  expect_equal(dust2::dust_system_state(sys), hrp2march_run(small_pars(), 30)$state)
})

test_that("the start state is flat without selection, with fevers off and on and for both ibm versions", {
  for (args in list(list(), list(nmf = TRUE), list(ibm_version = "0.2.3"), list(init_freq = 0.5))) {
    o <- do.call(run_small, c(list(2 * 365), args))
    for (v in c("pfpr_210", "pcr_210", "pcr_all", "prev_all", "inc_all", "sev_all", "dth_all", "eir_adult")) {
      expect_lt(max_rel_change(o[[v]]), 1e-6)
    }
    expect_equal(o$freq_strain, rep(if (is.null(args$init_freq)) 0.06 else args$init_freq, nrow(o)), tolerance = 1e-9)
  }
})

test_that("the population is conserved in every kind of run", {
  runs <- list(
    run_small(2 * 365, rdt_det = 0),
    run_small(2 * 365, nmf = TRUE, rdt_det = 0),
    run_small(2 * 365, rdt_det = 0, switch_threshold = 0.03, switch_delay = 0.5),
    run_small(2 * 365, tt = c(0, 100), ft = c(0.4, 0.8), rdt_det = c(1, 0)),
    run_small(2 * 365, ibm_version = "0.2.3", rdt_det = 0))
  for (o in runs) {
    expect_equal(o$N_tot, rep(1, nrow(o)), tolerance = 1e-10)
    expect_equal(unname(rowSums(o[c("S_tot", "D_tot", "A_tot", "U_tot", "T_tot", "P_tot")])), o$N_tot, tolerance = 1e-10)
    for (v in c("prev_all", "prev_u5", "pfpr_210", "pcr_210", "mono_clin", "freq_strain")) {
      expect_true(all(o[[v]] >= 0 & o[[v]] <= 1))
    }
  }
})

test_that("outputs order as the epidemiology says", {
  lo <- hrp2march_run(small_pars(EIR = 2), 1)$out
  hi <- hrp2march_run(small_pars(EIR = 20), 1)$out
  expect_lt(lo$pfpr_210, hi$pfpr_210)
  expect_lt(lo$inc_all, hi$inc_all)
  expect_lt(lo$eir_adult, hi$eir_adult)
  expect_gt(hi$pcr_210, hi$pfpr_210)         # PCR finds subpatent infection that microscopy misses
  expect_gt(hi$pcr_all, hi$pfpr_210 * 0)
  expect_gt(hi$inc_all, hi$sev_all)          # severe cases are a share of infections, fewer than clinical ones
  expect_gt(hi$sev_all, hi$dth_all)
})

test_that("non-malarial fevers, which are treated, lower prevalence", {
  off <- hrp2march_run(small_pars(), 1)$out
  on <- hrp2march_run(small_pars(nmf = TRUE), 1)$out
  expect_lt(on$pfpr_210, off$pfpr_210)
  expect_lt(on$prev_all, off$prev_all)
})

test_that("continuing from a saved state equals one longer run", {
  p <- small_pars(rdt_det = 0)
  first <- hrp2march_run(p, 100)
  second <- hrp2march_run(p, 100, state = first$state)
  whole <- hrp2march_run(p, 200)
  expect_equal(second$out[, -1], whole$out[101:200, -1], ignore_attr = TRUE, tolerance = 1e-12)
  expect_equal(second$state, whole$state, tolerance = 1e-12)
})

test_that("a burn-in is returned and is run before time 0", {
  p <- small_pars(rdt_det = 0)
  r <- hrp2march_run(p, 120, every = 30, burn_years = 1)
  expect_equal(r$burn$day, seq(30, 365, by = 30))
  expect_equal(names(r$burn), names(r$out))
  # the burn-in is selection free, so deleted strains hold their share into the run, which then selects
  expect_equal(r$burn$freq_strain, rep(0.06, nrow(r$burn)), tolerance = 1e-9)
  expect_lt(abs(r$out$freq_strain[1] - 0.06), 1e-3)
  expect_gt(r$out$freq_strain[4], r$out$freq_strain[1])
  expect_true(all(r$out$trig == 0))
  # the switch window is emptied at the start of the run
  first <- hrp2march_run(p, 5, burn_years = 1)$out
  expect_equal(first$mono_win[1], 0)
})

test_that("two ibm versions both run and differ", {
  a <- run_small(365, ibm_version = "0.2.2")
  b <- run_small(365, ibm_version = "0.2.3")
  expect_true(all(is.finite(as.matrix(b))))
  expect_false(isTRUE(all.equal(a$inc_u5, b$inc_u5, tolerance = 1e-12)))
  expect_false(isTRUE(all.equal(a$sev_all, b$sev_all, tolerance = 1e-12)))
})
