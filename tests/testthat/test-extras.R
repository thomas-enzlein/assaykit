make_spec <- function(center = 3261.5, height = 1000, id = "s1", sample = "s1",
                      spot = "a", isotopes = 1L) {
  offsets <- (seq_len(isotopes) - 1L) * isotope_spacing()
  mz <- seq(center - 30, center + 30, by = 0.05)
  int <- rep(20, length(mz))
  for (i in seq_along(offsets)) {
    int <- int + height * exp(-i + 1) / 2 * stats::dnorm(mz, center + offsets[i], 0.25)
  }
  s <- MALDIquant::createMassSpectrum(mz, int)
  new_ms_spectra(
    list(s),
    tibble::tibble(spectrum_id = id, sample_id = sample, spot = spot,
                   mode = "reflector", mz_min = min(mz), mz_max = max(mz)),
    mode = "reflector"
  )
}

test_that("snr_at reports the nearest peak and S/N", {
  x <- make_spec()
  d <- snr_at(x, 3261.5, window = 2)
  expect_equal(nrow(d), 1)
  expect_equal(d$spectrum_id, "s1")
  expect_equal(d$observed, 3261.5, tolerance = 0.2)
  expect_gt(d$snr, 3)
  expect_true(is.na(snr_at(x, 4000, window = 2)$snr))
})

test_that("qc_summary adds internal_standard columns when a target is given", {
  x <- make_spec()
  q <- qc_summary(x, target = 3261.5)
  expect_true(all(c("n_peaks", "n_envelopes", "standard_offset_da", "standard_snr") %in% names(q)))
  expect_equal(nrow(q), 1)
})

test_that("average_spots averages within groups", {
  a <- make_spec(id = "a", spot = "a", height = 1000)
  b <- make_spec(id = "b", spot = "b", height = 3000)
  both <- new_ms_spectra(
    c(sp_spectra(a), sp_spectra(b)),
    rbind(sp_samples(a), sp_samples(b)),
    mode = "reflector"
  )
  p <- average_spots(both, by = "sample_id", normalize = "none")
  expect_equal(length(p), 1)
  expect_equal(unname(sp_samples(p)$n_pooled), 2)
  expect_equal(sum(MALDIquant::intensity(sp_spectra(p)[[1]])),
               mean(c(sum(MALDIquant::intensity(sp_spectra(a)[[1]])),
                      sum(MALDIquant::intensity(sp_spectra(b)[[1]])))),
               tolerance = 1e-6)
})

test_that("normalize_spectra by envelope scales the envelope sum to the target", {
  x <- make_spec(isotopes = 3L)
  out <- normalize_spectra(x, method = "is", target = 3261.5, tolerance = 2,
                           by = "envelope")
  env <- find_envelopes(pick_peaks(out))
  hit <- which.min(abs(env$mono_mz - 3261.5))
  expect_equal(env$intensity_sum[hit], 1, tolerance = 1e-6)
  out2 <- normalize_spectra(x, method = "is", target = 3261.5, tolerance = 2,
                            by = "apex")
  expect_equal(max(MALDIquant::intensity(sp_spectra(out2)[[1]])), 1, tolerance = 1e-6)
})

test_that("calibration_report flags extrapolation", {
  x <- make_spec()
  acq <- sp_acquisition(x)
  acq$calibration <- list(
    source = "external",
    anchors = tibble::tibble(mz_obs = c(2093, 2465, 3147), mz_theo = c(2093, 2465, 3147)),
    residual_sd = 0.1,
    transfer = tibble::tibble(ppm = -100)
  )
  x <- new_ms_spectra(sp_spectra(x), sp_samples(x), mode = "reflector", acquisition = acq)
  r <- calibration_report(x)
  expect_equal(nrow(r$anchors), 3)
  expect_true("loo_da" %in% names(r$anchors))
  expect_false(r$coverage$covered)
})

test_that("plot_profile returns a stacked ggplot", {
  q <- tibble::tibble(
    sample_id = rep(c("A", "B"), each = 3),
    species = rep(c("Ab1_40", "Ab1_42", "Ab1_42Ox"), 2),
    rel_percent = c(50, 30, 20, 40, 40, 20),
    intensity = 1
  )
  p <- plot_profile(q)
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 6)
  expect_true("sample" %in% names(p$data))
})
test_that("min_relative drops trace species", {
  a <- tibble::tibble(
    sample_id = "s",
    species_id = c("C99|Ab1_28", "C99|Ab1_40"),
    species = c("Ab1_28", "Ab1_40"),
    species_family = "Ab", modification = "none", charge = 1L,
    intensity_sum = c(1000, 5), max_intensity = c(1000, 5),
    is_primary = TRUE
  )
  expect_equal(nrow(profile_species(a, exclude = "Ab1_28", internal_standard = "Ab1_28",
                                     min_relative = 0.01)), 0)
  q <- profile_species(a, exclude = "Ab1_28", internal_standard = "Ab1_28", min_relative = 0.001)
  expect_equal(q$species, "Ab1_40")
  expect_equal(q$rel_percent, 100)
})
