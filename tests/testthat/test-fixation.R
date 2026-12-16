# Deleted strains held at fixation, or at loss, for decades. At fixation under strong selection nothing is detected, so T and
# P empty out to round-off; the second-order ageing must then neither be limited by nor apply a slope to an empty state (before
# the fix the model went non-finite by year 27 on this grid).
masses <- c("S", "P", "a", "b", "bD", "An", "Bn", "MI")
end_state <- function(days, ...) {
  sys <- dust2::dust_system_create(hrp2march_generator(), small_pars(...), n_particles = 1)
  dust2::dust_system_set_state_initial(sys); dust2::dust_system_run_to_time(sys, days)
  list(s = dust2::dust_system_state(sys), ix = dust2::dust_unpack_index(sys))
}

test_that("the deleted share stays at 1 for decades with every output finite and every mass non-negative", {
  for (v in c("0.2.2", "0.2.3")) {
    r <- end_state(30 * 365, EIR = 5, ft = 0.9, rdt_det = 0, init_freq = 0.9, ibm_version = v)
    expect_true(all(is.finite(r$s)))
    expect_equal(r$s[r$ix$freq_strain], 1, tolerance = 1e-12)
    expect_gt(min(r$s[unlist(r$ix[masses])]), -1e-15)
    expect_lt(abs(r$s[r$ix$N_tot] - 1), 1e-10)
  }
})

test_that("the deleted share dies out under a fitness cost with every output finite and every mass non-negative", {
  r <- end_state(20 * 365, EIR = 20, ft = 0.4, rdt_det = 1, fitness = 0.8, init_freq = 0.01)
  expect_true(all(is.finite(r$s)))
  expect_lt(r$s[r$ix$freq_strain], 1e-3)
  expect_gt(min(r$s[unlist(r$ix[masses])]), -1e-15)
  expect_lt(abs(r$s[r$ix$N_tot] - 1), 1e-10)
})
