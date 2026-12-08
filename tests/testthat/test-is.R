test_that("the spiked standard is measured and used for calibration", {
  mz <- seq(3200, 3300, by = 0.01)
  internal_standard <- 3262.535 # the true Ab1-28 mass plus a +1 Da acquisition offset
  int <- numeric(length(mz))
  for (k in 0:4) {
    centre <- internal_standard + k * isotope_spacing()
    int <- int + 500 * exp(-((mz - centre)^2) / (2 * 0.05^2))
  }
  set.seed(1)
  int <- int + abs(stats::rnorm(length(mz), 0, 5))
  s <- MALDIquant::createMassSpectrum(mz, int)
  x <- new_ms_spectra(list(a = s), tibble::tibble(spectrum_id = "a", sample_id = "a"),
                      mode = "reflector")
  species <- species_table(subs = read_substrates()[read_substrates()$substrate == "C99", ],
                           variants = "core")

  off <- standard_offset(x, species, internal_standard = "Ab1_28")
  # offset_da is the correction added to the axis, so an observed peak 1 Da
  # too high yields -1
  expect_equal(off$offset_da, -1, tolerance = 0.01)
  expect_equal(off$offset_ppm, -1 / 3261.535 * 1e6, tolerance = 5)

  fixed <- calibrate_by_standard(x, species, internal_standard = "Ab1_28")
  env <- find_envelopes(pick_peaks(fixed))
  expect_true(any(abs(env$mono_mz - 3261.535) < 0.02))
  expect_equal(sp_acquisition(fixed)$calibration$source, "internal_standard")
})

test_that("the internal standard is excluded from the relative profile", {
  mk <- function(species, mz, int) {
    new_species_table(tibble::tibble(
      species_id = paste0("C99|", species), species = species, substrate = "C99",
      species_family = "Ab", start = 1L, end = 28L, sequence = "DAEFRHDSGYEVHHQKLVFFAEDVGSNK",
      modification = "none", charge = 1L, mz_mono = mz, mz_avg = mz + 2,
      composition = list(c(C = 1, H = 1, N = 1, O = 1, S = 0, P = 0)), n_carbons = 1L
    ))
  }
  sp <- mk(c("Ab1_28", "Ab1_40"), c(3261.535, 4328.156))
  env <- new_ms_envelopes(tibble::tibble(
    spectrum_id = "s", sample_id = "s", envelope_id = c("e1", "e2"), charge = 1L,
    mono_mz = c(3261.535, 4328.156), mono_intensity = 500,
    intensity_sum = c(5000, 2000), max_intensity = 1000,
    apex_mz = c(3262.5, 4329.2), centroid_mz = c(3262.5, 4329.2),
    n_isotopes = 5L, span_mz = 4, mono_shift = 0L, iso_score = 1,
    mz_first = c(3261.535, 4328.156), mz_last = c(3265.5, 4332.2)
  ))
  candidates <- match_species(env, sp, match_window(ppm = 15, mode = "mono"))
  best <- assign_best(candidates, env)
  q <- profile_species(best, species_families = "Ab", exclude = "Ab1_28",
                        internal_standard = "Ab1_28")
  expect_equal(nrow(q), 1)
  expect_equal(q$species, "Ab1_40")
  expect_equal(q$rel_percent, 100)
  expect_false("conc" %in% names(q))
  expect_equal(q$label, "Ab1_40 (100.0%)")

  lab <- label_assignments(best, q)
  expect_true("label" %in% names(lab))
  expect_equal(lab$label[lab$species == "Ab1_40"], "Ab1_40 (100.0%)")
  # the excluded standard falls back to its species name in the MSD annotation
  expect_true(is.na(lab$label[lab$species == "Ab1_28"]))
})

test_that("species presets differ in size and scope", {
  subs <- read_substrates()[read_substrates()$substrate == "C99", ]
  full <- species_table(subs, variants = "all")
  core <- species_table(subs, variants = "core")
  expect_lt(nrow(core), nrow(full))
  expect_true(all(core$modification == "none"))
  expect_true(all(grepl("^Ab1_", core$species[core$species_family == "Ab"])))
  expect_equal(nrow(core), 33)
})
