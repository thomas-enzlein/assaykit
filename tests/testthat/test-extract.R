test_that("read_processing_from_msd returns the recorded steps", {
  s <- MALDIquant::createMassSpectrum(seq(1, 200), rep(1, 200))
  x <- new_ms_spectra(list(s),
                      tibble::tibble(spectrum_id = "s1", sample_id = "s1"),
                      mode = "linear")
  x <- smooth_spectra(x, method = "MovingAverage", half_window = 5)

  d <- tempfile()
  dir.create(d)
  write_msd(x, d, prefix = "t")
  f <- list.files(d, pattern = "\\.msd$", full.names = TRUE)[1]
  expect_true(nzchar(f))

  r <- read_processing_from_msd(f)
  expect_true("smooth_spectra" %in% r$fun)
  p <- r$params[[which(r$fun == "smooth_spectra")]]
  expect_equal(p$method, "MovingAverage")
  expect_equal(p$half_window, "5")
})
