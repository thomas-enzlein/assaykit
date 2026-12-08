mk_peaks <- function(mz, intensity) {
  new_ms_peaks(tibble::tibble(
    spectrum_id = "s1",
    sample_id = "s1",
    peak_id = paste0("p", seq_along(mz)),
    mz = mz,
    intensity = intensity,
    snr = 10
  ))
}

test_that("a resolved isotope ladder becomes one envelope", {
  mz <- 3261.535 + 0:5 * isotope_spacing()
  int <- c(500, 1000, 900, 650, 400, 150)
  env <- find_envelopes(mk_peaks(mz, int), mode = "reflector")
  expect_equal(nrow(env), 1)
  expect_equal(env$charge, 1)
  expect_equal(env$n_isotopes, 6)
  expect_equal(env$mono_mz, 3261.535, tolerance = 1e-6)
  expect_equal(env$mono_shift, 0)
  expect_equal(env$intensity_sum, sum(int))
})

test_that("weak leading contaminant peaks are trimmed", {
  # a low-abundance contaminant one isotope spacing below M+0 of the peptide
  mz <- c(3260.533, 3261.535 + 0:4 * isotope_spacing())
  int <- c(20, 500, 1000, 900, 650, 400)
  env <- find_envelopes(mk_peaks(mz, int), mode = "reflector")
  expect_equal(nrow(env), 1)
  expect_equal(env$mono_mz, 3261.535, tolerance = 1e-6)
  expect_equal(env$n_isotopes, 5)
})

test_that("linear mode treats every peak as its own envelope", {
  mz <- 3261.535 + 0:5 * isotope_spacing()
  env <- find_envelopes(mk_peaks(mz, rep(1000, 6)), mode = "linear")
  expect_equal(nrow(env), 6)
  expect_true(all(env$n_isotopes == 1))
  expect_equal(env$mono_mz, mz)
})

test_that("separate ladders are separate envelopes", {
  sp <- isotope_spacing()
  ladder <- function(seq, n = 4) {
    mz0 <- peptide_mz(seq, "mono")
    list(mz = mz0 + (0:(n - 1)) * sp,
         int = isotope_distribution(composition(seq), n_isotopes = n)$probability * 1e5)
  }
  a <- ladder("DAEFRHDSGYEVHHQKLVFFAEDVGSNK")       # Ab1-28
  b <- ladder("DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVV") # Ab1-40
  env <- find_envelopes(mk_peaks(c(a$mz, b$mz), c(a$int, b$int)), mode = "reflector")
  expect_equal(nrow(env), 2)
  expect_equal(sort(env$mono_mz), sort(c(a$mz[1], b$mz[1])), tolerance = 1e-6)
})

test_that("charge is inferred from a 0.5 Da ladder", {
  mz <- 3012.915 + 0:5 * (isotope_spacing() / 2)
  env <- find_envelopes(mk_peaks(mz, c(400, 800, 1000, 900, 600, 300)), mode = "reflector",
                        max_charge = 2)
  expect_equal(nrow(env), 1)
  expect_equal(env$charge, 2)
})

test_that("a monoisotopic peak can be inferred from the intensity profile", {
  # ladder starts at M+1; the shape says the first peak is not M+0
  sp <- isotope_spacing()
  comp <- c(C = 227, H = 363, N = 64, O = 75, S = 2)
  theo <- isotope_distribution(comp, n_isotopes = 8)
  int <- theo$probability[2:6] * 10000
  mz <- 5000 + 1:5 * sp
  env <- find_envelopes(mk_peaks(mz, int), mode = "reflector")
  expect_equal(nrow(env), 1)
  expect_equal(env$mono_shift, 1)
  expect_equal(env$mono_mz, 5000, tolerance = 0.05)
})
