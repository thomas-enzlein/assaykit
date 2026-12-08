test_that("the calibrant mix carries auditable monoisotopic masses", {
  cal <- read_calibrants()
  expect_equal(nrow(cal), 8)
  expect_true(all(c("name", "mono", "avg") %in% names(cal)))
  expect_equal(cal$mono[cal$name == "Ab1_28"], 3261.5348, tolerance = 1e-4)
  expect_equal(cal$mono[cal$name == "ACTH_18_39"], 2465.1983, tolerance = 1e-4)
  expect_equal(cal$mono[cal$name == "Insulin_bovine"], 5730.6081, tolerance = 1e-3)
  # the calibrant masses must agree with the species chemistry
  expect_equal(
    cal$mono[cal$name == "Ab1_40"],
    peptide_mz("DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVV", "mono"),
    tolerance = 1e-6
  )
})

test_that("M+0 is recovered from a ladder with missing low isotopes", {
  sp <- isotope_spacing()
  m0 <- 3261.5348
  obs <- m0 + (2:7) * sp # M+0 and M+1 are not detected
  est <- ladder_offset(obs, m0)
  expect_equal(est[["k0"]], 2)
  expect_equal(est[["n"]], 6)
  expect_equal(est[["m0_obs"]], m0, tolerance = 0.01)
  expect_equal(est[["spacing_obs"]], sp, tolerance = 0.002)
})

test_that("a small axis offset is measured, not absorbed into the anchor", {
  sp <- isotope_spacing()
  m0 <- 3261.5348
  obs <- m0 + 0.2 + 0:5 * sp
  est <- ladder_offset(obs, m0)
  expect_equal(est[["m0_obs"]] - m0, 0.2, tolerance = 0.01)
})

test_that("too short or too far ladders are rejected", {
  sp <- isotope_spacing()
  m0 <- 3261.5348
  expect_null(ladder_offset(m0 + 0:1 * sp, m0))          # 2 peaks < min 3
  expect_null(ladder_offset(m0 + 40 + 0:5 * sp, m0))     # wrong calibrant
})

test_that("two internal anchors correct offset and scale", {
  theo <- c(3000, 4500)
  obs <- 1.002 * theo + 0.5
  s <- MALDIquant::createMassSpectrum(mass = obs, intensity = c(100, 100))
  x <- new_ms_spectra(list(a = s), tibble::tibble(spectrum_id = "a", sample_id = "a"),
                      mode = "reflector")
  anchors <- tibble::tibble(spectrum_id = "a", mz_obs = obs, mz_theo = theo)
  out <- recalibrate_spectra(x, anchors)
  expect_equal(unname(MALDIquant::mass(sp_spectra(out)[[1]])), theo, tolerance = 1e-6)
  expect_equal(sp_acquisition(out)$calibration$source, "internal-anchors")
})

test_that("one internal anchor can only shift", {
  theo <- 3261.5348
  s <- MALDIquant::createMassSpectrum(mass = theo + 1.5, intensity = 100)
  x <- new_ms_spectra(list(a = s), tibble::tibble(spectrum_id = "a", sample_id = "a"),
                      mode = "reflector")
  anchors <- tibble::tibble(spectrum_id = "a", mz_obs = theo + 1.5, mz_theo = theo)
  out <- recalibrate_spectra(x, anchors)
  expect_equal(MALDIquant::mass(sp_spectra(out)[[1]]), theo, tolerance = 1e-9)
})

test_that("external calibration reports a transfer check", {
  # a calibrant spectrum with three ladders, and a sample spectrum with the same
  # axis; the transfer check should be small
  sp <- isotope_spacing()
  mz <- seq(2000, 3500, by = 0.02)
  make <- function(peaks) {
    int <- numeric(length(mz))
    for (p in peaks) int <- int + 100 * exp(-((mz - p)^2) / (2 * 0.05^2))
    int <- int + 1
    MALDIquant::createMassSpectrum(mz, int)
  }
  ladder <- function(m0, n = 5) m0 + 0:n * sp
  cal_spec <- make(c(ladder(2093.0862), ladder(2465.1983), ladder(3261.5348)))
  samp_spec <- make(c(ladder(3261.5348), ladder(3300)))
  cal <- new_ms_spectra(list(c = cal_spec), tibble::tibble(spectrum_id = "c", sample_id = "c"),
                        mode = "reflector")
  samp <- new_ms_spectra(list(s = samp_spec), tibble::tibble(spectrum_id = "s", sample_id = "s"),
                         mode = "reflector")
  out <- calibrate_external(samp, cal, degree = 1, snr = 3, half_window = 5)
  cb <- sp_acquisition(out)$calibration
  expect_equal(cb$source, "external-calibrant")
  expect_true(nrow(cb$anchors) >= 2)
  expect_true(is.numeric(cb$residual_sd))
})
