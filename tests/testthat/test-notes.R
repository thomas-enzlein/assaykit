test_that("msd_notes records IS, concentration and extra lines", {
  s <- MALDIquant::createMassSpectrum(3261.5 + 0:2, c(100, 80, 40))
  x <- new_ms_spectra(list(s), tibble::tibble(spectrum_id = "s1", sample_id = "s1"),
                      mode = "reflector")
  txt <- assaykit:::msd_notes(x, 1, internal_standard = "Ab1_28",
                              is_concentration = 90, extra = "extra line")
  expect_match(txt, "assaykit")
  expect_match(txt, "internal standard: Ab1_28")
  expect_match(txt, "spiked concentration: 90")
  expect_match(txt, "extra line")
})

test_that("set_msd_notes replaces the notes block", {
  f <- tempfile(fileext = ".msd")
  writeLines('<mSD version="2.2"><description><notes>empty</notes></description></mSD>', f)
  assaykit:::set_msd_notes(f, "assaykit test note")
  txt <- xml2::xml_text(xml2::xml_find_first(xml2::read_xml(f), "//notes"))
  expect_match(txt, "assaykit test note")
})
