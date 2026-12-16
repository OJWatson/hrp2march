test_that("without selection deleted strains are neutral: their share does not move", {
  for (f in c(0.06, 0.5, 0.9)) {
    o <- run_small(2 * 365, init_freq = f)
    expect_equal(o$freq_strain, rep(f, nrow(o)), tolerance = 1e-9)
  }
  o <- run_small(2 * 365, nmf = TRUE, init_freq = 0.5)
  expect_equal(o$freq_strain, rep(0.5, nrow(o)), tolerance = 1e-9)
})

test_that("an RDT that misses deleted strains selects for them", {
  o <- run_small(4 * 365, rdt_det = 0)
  expect_true(all(diff(o$freq_strain[seq(365, 4 * 365, by = 365)]) > 0))
  expect_gt(o$freq_strain[4 * 365], 0.06 + 0.01)
  expect_gt(o$mono_clin[4 * 365], o$mono_clin[1])
})

test_that("anything that treats deletion-only cases as readily as the rest removes the selection", {
  for (o in list(run_small(365, rdt_det = 0, microscopy_use = 1), run_small(365, rdt_det = 0, rdt_nonadherence = 1),
                 run_small(365, rdt_det = 1))) {
    expect_equal(o$freq_strain, rep(0.06, nrow(o)), tolerance = 1e-9)
  }
  weaker <- run_small(4 * 365, rdt_det = 0.5)
  stronger <- run_small(4 * 365, rdt_det = 0)
  expect_lt(weaker$freq_strain[4 * 365], stronger$freq_strain[4 * 365])
})

test_that("less fit deleted strains lose ground", {
  o <- run_small(2 * 365, fitness = 0.5)
  expect_lt(o$freq_strain[2 * 365], 0.06)
  expect_lt(o$freq_inoc[2 * 365], o$freq_res[2 * 365])   # the draw of a new strain is weighted against them
})
