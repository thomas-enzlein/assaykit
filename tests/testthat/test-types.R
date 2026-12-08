test_that("ms_spectra enforces its contract", {
  s1 <- MALDIquant::createMassSpectrum(mass = 1:5, intensity = 1:5)
  s2 <- MALDIquant::createMassSpectrum(mass = 1:5, intensity = 5:1)
  samples <- tibble::tibble(spectrum_id = c("a", "b"), sample_id = c("a", "b"))

  x <- new_ms_spectra(list(a = s1, b = s2), samples, mode = "linear")
  expect_s3_class(x, "ms_spectra")
  expect_equal(length(x), 2)
  expect_equal(names(x), c("a", "b"))
  expect_equal(sp_mode(x), "linear")

  expect_error(new_ms_spectra(list(a = s1), samples), "has 2 rows but")
  expect_error(new_ms_spectra(list(a = s1, b = s2), samples[1, ]), "has 1 rows but")
  expect_error(new_ms_spectra(list(a = s1, b = s2), transform(samples, spectrum_id = "a")),
               "must be unique")
  expect_error(new_ms_spectra(list(a = s1, b = 1), samples), "not MassSpectrum")
})

test_that("subsetting keeps spectra and sample table in lockstep", {
  s1 <- MALDIquant::createMassSpectrum(mass = 1:5, intensity = 1:5)
  s2 <- MALDIquant::createMassSpectrum(mass = 1:5, intensity = 5:1)
  samples <- tibble::tibble(spectrum_id = c("a", "b"), sample_id = c("a", "b"))
  x <- new_ms_spectra(list(a = s1, b = s2), samples)
  y <- x[2]
  expect_equal(names(y), "b")
  expect_equal(sp_samples(y)$spectrum_id, "b")
})

test_that("match_window carries the mass convention and tolerance", {
  a <- match_window(ppm = 10, mode = "mono")
  expect_s3_class(a, "match_window")
  expect_equal(a$mode, "mono")
  expect_equal(match_window_da(a, 1000), 0.01, tolerance = 1e-12)
  b <- match_window(da = 2, mode = "avg", max_isotope_shift = 0)
  expect_equal(match_window_da(b, 1000), 2)
  expect_error(match_window(ppm = -1), "positive")
})

test_that("peak and envelope tables require their columns", {
  expect_error(new_ms_peaks(tibble::tibble(mz = 1)), "missing column")
  good <- tibble::tibble(
    spectrum_id = "s", sample_id = "s", peak_id = "p1", mz = 100,
    intensity = 1, snr = 3
  )
  expect_s3_class(new_ms_peaks(good), "ms_peaks")
  expect_error(
    new_ms_envelopes(tibble::tibble(spectrum_id = "s", sample_id = "s")),
    "missing column"
  )
})

test_that("default accuracy follows the acquisition mode", {
  expect_equal(default_match_window("reflector")$mode, "mono")
  expect_equal(default_match_window("reflector")$ppm, 15)
  expect_equal(default_match_window("linear")$mode, "avg")
  expect_equal(default_match_window("linear")$da, 2)
})
