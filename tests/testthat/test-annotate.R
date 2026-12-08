make_species <- function(species, mz_mono, species_family = "Ab") {
  new_species_table(tibble::tibble(
    species_id = paste0("C99|", species),
    species = species,
    substrate = "C99",
    species_family = species_family,
    start = 1L,
    end = 28L,
    sequence = "DAEFRHDSGYEVHHQKLVFFAEDVGSNK",
    modification = "none",
    charge = 1L,
    mz_mono = mz_mono,
    mz_avg = mz_mono + 2,
    composition = list(c(C = 100, H = 150, N = 30, O = 40, S = 1, P = 0)),
    n_carbons = 100L
  ))
}

make_env <- function(mono_mz, charge = 1L, n = 5L) {
  new_ms_envelopes(tibble::tibble(
    spectrum_id = "s1",
    sample_id = "s1",
    envelope_id = "s1_e1",
    charge = charge,
    mono_mz = mono_mz,
    mono_intensity = 500,
    intensity_sum = 5000,
    max_intensity = 1000,
    apex_mz = mono_mz + 1,
    centroid_mz = mono_mz + 1,
    n_isotopes = n,
    span_mz = (n - 1) * isotope_spacing(),
    mono_shift = 0L,
    iso_score = 0.99,
    mz_first = mono_mz,
    mz_last = mono_mz + (n - 1) * isotope_spacing()
  ))
}

test_that("exact matches are found and tolerance works", {
  sp <- make_species(c("Ab1_28", "Ab1_40"), c(3261.535, 4328.156))
  env <- make_env(3261.535)
  candidates <- match_species(env, sp, match_window(ppm = 15, mode = "mono"))
  expect_equal(nrow(candidates), 1)
  expect_equal(candidates$species, "Ab1_28")
  expect_equal(candidates$error_ppm, 0, tolerance = 1e-6)
  expect_true(candidates$is_best)

  env_off <- make_env(3261.535 * (1 + 20e-6))
  expect_equal(nrow(match_species(env_off, sp, match_window(ppm = 15, mode = "mono"))), 0)
  expect_equal(nrow(match_species(env_off, sp, match_window(ppm = 50, mode = "mono"))), 1)
})

test_that("a missing monoisotopic peak is matched with an isotope shift", {
  sp <- make_species("Ab1_28", 3261.535)
  env <- make_env(3261.535 + isotope_spacing())
  candidates <- match_species(env, sp, match_window(ppm = 15, mode = "mono", max_isotope_shift = 2))
  expect_equal(nrow(candidates), 1)
  expect_equal(candidates$isotope_shift, 1)
  expect_equal(candidates$error_ppm, 0, tolerance = 1)
})

test_that("near-isobaric species are flagged as ambiguous", {
  sp <- make_species(c("X", "Y"), c(4000.000, 4000.010))
  env <- make_env(4000.002)
  candidates <- match_species(env, sp, match_window(ppm = 20, mode = "mono", ambiguity = 0.01))
  expect_equal(nrow(candidates), 2)
  expect_equal(sum(candidates$is_best), 1)
  expect_true(all(candidates$ambiguous))
  expect_equal(candidates$rank, 1:2)
})

test_that("assign_best returns one row per envelope and keeps unassigned ones", {
  sp <- make_species("Ab1_28", 3261.535)
  env <- new_ms_envelopes(dplyr::bind_rows(
    as.data.frame(make_env(3261.535)),
    as.data.frame(make_env(5000))
  ))
  env$envelope_id <- c("e1", "e2")
  candidates <- match_species(env, sp, match_window(ppm = 15, mode = "mono"))
  best <- assign_best(candidates, env)
  expect_equal(nrow(best), 2)
  expect_equal(sum(!is.na(best$species_id)), 1)
  expect_true(best$is_primary[!is.na(best$species_id)])
  expect_equal(nrow(profile_species(best, species_families = "Ab")), 1)
})

test_that("profile_species computes percentages within a species_family", {
  sp <- make_species(c("Ab1_28", "Ab1_40"), c(3261.535, 4328.156))
  env <- make_env(3261.535)
  env2 <- make_env(4328.156)
  env2$envelope_id <- "s1_e2"
  env2$intensity_sum <- 2000
  candidates <- match_species(new_ms_envelopes(dplyr::bind_rows(
    as.data.frame(env), as.data.frame(env2)
  )), sp, match_window(ppm = 15, mode = "mono"))
  best <- assign_best(candidates, new_ms_envelopes(dplyr::bind_rows(
    as.data.frame(env), as.data.frame(env2)
  )))
  q <- profile_species(best, species_families = "Ab")
  expect_equal(sum(q$rel_percent), 100, tolerance = 1e-6)
  expect_equal(q$rel_percent[q$species == "Ab1_28"], 5000 / 7000 * 100, tolerance = 1e-6)
})
