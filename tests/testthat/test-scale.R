test_that("rescale_spectra multiplies intensities and records the step", {
  s <- MALDIquant::createMassSpectrum(1:10, 1:10)
  x <- new_ms_spectra(list(s), tibble::tibble(spectrum_id = "s1", sample_id = "s1"))
  y <- rescale_spectra(x, 1000)
  expect_equal(MALDIquant::intensity(sp_spectra(y)[[1]]), (1:10) * 1000)
  expect_equal(provenance(y)$fun, "rescale_spectra")
  expect_error(rescale_spectra(x, -1), "positive")
})
