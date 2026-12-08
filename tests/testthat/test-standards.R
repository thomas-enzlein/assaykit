test_that("add_standard accepts a sequence or one mass", {
  st <- species_table(read_substrates(substrate = "C99"))

  st2 <- add_standard(st, "AngII", "DRVYIHPF")
  expect_true("AngII" %in% st2$species)
  expect_true(is.finite(st2$mz_mono[st2$species == "AngII"]))

  st3 <- add_standard(st, mz_avg = 3263.465)
  expect_equal(st3$species[st3$substrate == "standard"], "internal_standard")
  expect_true(is.na(st3$mz_mono[st3$substrate == "standard"]))
  expect_equal(st3$mz_avg[st3$substrate == "standard"], 3263.465)
  expect_error(add_standard(st3, mz_avg = 1), "already")
})

test_that("resolve_spike handles numbers and mode-specific masses", {
  st <- species_table(read_substrates(substrate = "C99"))
  r <- assaykit:::resolve_spike(3263.465, st, "linear")
  expect_equal(r$internal_standard, "internal_standard")
  expect_equal(r$species$mz_avg[r$species$species == "internal_standard"], 3263.465)

  st2 <- add_standard(st, "mono_only", mz_mono = 1000)
  expect_error(assaykit:::resolve_spike("mono_only", st2, "linear"), "mz_avg")
})

test_that("analyse_spectra enforces the substrate column", {
  s <- MALDIquant::createMassSpectrum(seq(1, 200), rep(1, 200))
  x <- new_ms_spectra(list(s),
                      tibble::tibble(spectrum_id = "s1", sample_id = "s1"),
                      mode = "linear")
  st <- species_table(read_substrates(substrate = "C99"))
  expect_error(analyse_spectra(x, st), "substrate")

  x2 <- add_sample_info(x, substrate = "C99T")
  expect_error(analyse_spectra(x2, st), "substrate")

  st2 <- species_table(read_substrates(substrate = c("C99", "C99T")))
  x3 <- add_sample_info(x, substrate = "C99")
  expect_error(analyse_spectra(x3, st2), "split")
})
