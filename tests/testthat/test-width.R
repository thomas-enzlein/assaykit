test_that("peak_width recovers a known Gaussian width", {
  mz <- seq(4280, 4320, length.out = 6000)
  y <- 1000 * exp(-(mz - 4300)^2 / (2 * 0.2^2)) + 1
  s <- MALDIquant::createMassSpectrum(mz, y)
  x <- new_ms_spectra(list(s), tibble::tibble(spectrum_id = "s1", sample_id = "s1"),
                      mode = "reflector")
  p <- new_ms_peaks(tibble::tibble(spectrum_id = "s1", sample_id = "s1",
                                   peak_id = "p1", mz = 4300, intensity = 1000, snr = 100))
  w <- peak_width(x, p)
  expect_equal(w$fwhm_mz, 2.3548 * 0.2, tolerance = 0.01)
  expect_equal(w$resolution, 4300 / w$fwhm_mz)
  expect_equal(w$asymmetry, 1, tolerance = 0.05)
})

test_that("peak_width returns NA when the half-maximum is never crossed", {
  mz <- seq(4280, 4320, length.out = 1000)
  s <- MALDIquant::createMassSpectrum(mz, rep(100, length(mz)))
  x <- new_ms_spectra(list(s), tibble::tibble(spectrum_id = "s1", sample_id = "s1"),
                      mode = "reflector")
  p <- new_ms_peaks(tibble::tibble(spectrum_id = "s1", sample_id = "s1",
                                   peak_id = "p1", mz = 4300, intensity = 100, snr = 10))
  w <- peak_width(x, p)
  expect_true(is.na(w$fwhm_mz))
})

test_that("set_msd_fwhm writes the attribute", {
  f <- tempfile(fileext = ".msd")
  writeLines('<mSD version="2.2"><description><title>t</title></description><peaklist><peak mz="4300.000000" intensity="1" baseline="0" sn="10"/></peaklist></mSD>', f)
  w <- tibble::tibble(spectrum_id = "s1", peak_id = "p1", mz = 4300,
                      fwhm_mz = 0.471, resolution = 9129, asymmetry = 1)
  assaykit:::set_msd_fwhm(f, w)
  doc <- xml2::read_xml(f)
  expect_equal(xml2::xml_attr(xml2::xml_find_first(doc, "//peak"), "fwhm"), "0.471000")
})
