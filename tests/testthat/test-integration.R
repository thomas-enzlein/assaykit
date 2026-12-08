# Integration test on the two supplied data sets. Skipped when the data are not
# found next to (or above) the package, for example on CRAN.

find_upwards <- function(name, start = ".", levels = 5L) {
  p <- normalizePath(start, mustWork = FALSE)
  for (i in seq_len(levels)) {
    cand <- file.path(p, name)
    if (dir.exists(cand)) return(normalizePath(cand, winslash = "/"))
    p <- dirname(p)
  }
  NA_character_
}

rp_dir <- find_upwards("20261020_Adam_IPs_RP")
lp_dir <- file.path(find_upwards("20261020_Adam_IPs"), "TOF")

species_for_demo <- function() {
  st <- species_table(read_substrates()[read_substrates()$substrate == "C99", ])
  new_species_table(as.data.frame(st)[
    st$modification == "none" &
      (grepl("^Ab1_", st$species) | st$species_family %in% c("AICD", "Substrate")), ])
}

test_that("reflector data is recalibrated and assigned at ppm level", {
  skip_if_not(dir.exists(rp_dir), "RP data not available")
  species <- species_for_demo()
  sp <- read_bruker(rp_dir, samples = "C99_DMSO_NA_n6_r1", verbose = FALSE)
  expect_equal(sp_mode(sp), "reflector")
  sp <- smooth_spectra(sp) |> baseline_spectra()
  before <- offset_from_species(find_envelopes(pick_peaks(sp, half_window = 12)), species)
  sp <- recalibrate_by_species(sp, species, method = "quadratic", window_da = 4,
                         snr = 3, half_window = 12)
  sp <- normalize_spectra(sp, method = "tic") |> average_spots()
  peaks <- pick_peaks(sp, snr = 3, half_window = 12)
  env <- find_envelopes(peaks)
  expect_gt(sum(env$n_isotopes > 1), 0)
  candidates <- match_species(env, species, match_window(ppm = 15, mode = "mono",
                                               max_isotope_shift = 1))
  expect_gt(sum(candidates$is_best), 2)
  expect_true(all(abs(candidates$error_ppm) <= 15))
  expect_true("Ab1_28" %in% candidates$species[candidates$is_best])
  expect_gt(abs(attr(before, "overall")[["offset_da"]]), 0.5)
})

test_that("linear data is assigned with average masses", {
  skip_if_not(dir.exists(lp_dir), "LP data not available")
  species <- species_for_demo()
  sp <- read_bruker(lp_dir, samples = "C99_DMSO_NA_n6_r1", verbose = FALSE)
  expect_equal(sp_mode(sp), "linear")
  sp <- smooth_spectra(sp) |> baseline_spectra() |>
    normalize_spectra(method = "tic") |> average_spots()
  peaks <- pick_peaks(sp, snr = 3)
  env <- find_envelopes(peaks)
  expect_true(all(env$n_isotopes == 1))
  candidates <- match_species(env, species, match_window(da = 2, mode = "avg",
                                               max_isotope_shift = 0))
  expect_true("Ab1_28" %in% candidates$species[candidates$is_best])
})

test_that("missing data are reported instead of guessed", {
  s <- MALDIquant::createMassSpectrum(mass = 1:10, intensity = 1:10)
  x <- new_ms_spectra(list(a = s), tibble::tibble(spectrum_id = "a", sample_id = "a"),
                      mode = "linear")
  expect_error(default_match_window("mixed"), "no safe default")
  empty <- tempfile()
  dir.create(empty)
  expect_error(read_bruker(empty), "No sample directories")
})
