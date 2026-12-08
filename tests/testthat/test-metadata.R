make_meta_sp <- function() {
  s <- MALDIquant::createMassSpectrum(1:10, 1:10)
  new_ms_spectra(
    list(s, s),
    tibble::tibble(spectrum_id = c("a", "b"),
                   sample_id = c("C99_DMSO_NA_n6_r1", "C99_GSM3_1uM_n1_r1")),
    mode = "linear")
}

test_that("template parsing fills columns", {
  x <- make_meta_sp()
  y <- add_sample_info(x, parse = "{substrate}_{treatment}_{concentration}_n{experiment}_r{replicate}")
  smp <- sp_samples(y)
  expect_equal(smp$substrate, c("C99", "C99"))
  expect_equal(smp$treatment, c("DMSO", "GSM3"))
  expect_equal(smp$concentration, c("NA", "1uM"))
  expect_equal(smp$experiment, c("6", "1"))
  expect_true("add_sample_info" %in% provenance(y)$fun)
})

test_that("constrained fields and optional segments work", {
  x <- make_meta_sp()
  y <- add_sample_info(x, parse = "{substrate}_{condition:[^_]+_[^_]+}_n{experiment}_r{replicate}")
  expect_equal(sp_samples(y)$condition, c("DMSO_NA", "GSM3_1uM"))
  y2 <- add_sample_info(x, parse = "{substrate}_{treatment}_{concentration}_n{experiment}_r{replicate}[_{extra}]")
  expect_true(is.na(sp_samples(y2)$extra[1]))
})

test_that("sheet join, scalar recycling and named vectors", {
  x <- make_meta_sp()
  info <- tibble::tibble(sample_id = c("C99_DMSO_NA_n6_r1", "C99_GSM3_1uM_n1_r1"),
                         plate = c("P1", "P2"))
  expect_equal(sp_samples(add_sample_info(x, info = info))$plate, c("P1", "P2"))
  expect_error(add_sample_info(x, info = info[1, ]), "no row for")
  expect_equal(sp_samples(add_sample_info(x, plate = "P1"))$plate, c("P1", "P1"))
  v <- c("C99_DMSO_NA_n6_r1" = "P1", "C99_GSM3_1uM_n1_r1" = "P2")
  expect_equal(sp_samples(add_sample_info(x, plate = v))$plate, c("P1", "P2"))
  expect_error(add_sample_info(x, plate = c("P1", "P2")), "named")
})

test_that("unmatched names fail loudly", {
  x <- make_meta_sp()
  expect_error(add_sample_info(x, parse = "{a}_{b}"), "does not match")
})

