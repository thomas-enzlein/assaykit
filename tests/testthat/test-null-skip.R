test_that("NULL means skip for the optional processing steps", {
  s <- MALDIquant::createMassSpectrum(seq(1, 200), rep(1, 200))
  x <- new_ms_spectra(list(s),
                      tibble::tibble(spectrum_id = "s1", sample_id = "s1"),
                      mode = "linear")
  y <- process_spectra(x,
                       smooth_method = NULL,
                       baseline_method = NULL,
                       internal_standard = NULL,
                       normalize_method = "none",
                       average_by = NULL,
                       intensity_scale = NULL)
  expect_equal(MALDIquant::intensity(sp_spectra(y)[[1]]), rep(1, 200))
})
