test_that("composition_formula formats a composition", {
  expect_equal(as.character(assaykit:::composition_formula(
    c(C = 194, H = 295, N = 53, O = 58, S = 1, P = 0))), "C194H295N53O58S")
  expect_equal(as.character(assaykit:::composition_formula(c(C = 1, H = 2))), "CH2")
})

test_that("annotation XML carries the formula", {
  row <- data.frame(species = "Ab1_40", apex_mz = 4332.1, max_intensity = 1,
                    mz_theo = 4330.8, charge = 1, formula = "C194H295N53O58S",
                    label = "Ab1_40 (59.6%)", stringsAsFactors = FALSE)
  x <- assaykit:::annotation_xml(row)
  expect_match(x, 'formula="C194H295N53O58S"')
  expect_match(x, "Ab1_40 \\(59.6%\\)")
})

test_that("native sequences block is written for mMass", {
  f <- tempfile(fileext = ".msd")
  writeLines('<mSD version="2.2"><description><title>t</title></description><spectrum points="0"></spectrum></mSD>', f)
  st <- species_table(read_substrates(substrate = "C99"))
  assaykit:::set_msd_sequences(f, st)
  doc <- xml2::read_xml(f)
  expect_equal(xml2::xml_text(xml2::xml_find_first(doc, "//sequences/sequence/title")), "C99")
  seq <- xml2::xml_text(xml2::xml_find_first(doc, "//sequences/sequence/seq"))
  expect_equal(seq, st$substrate_sequence[1])
  expect_equal(xml2::xml_attr(xml2::xml_find_first(doc, "//seq"), "type"), "aminoacids")
})
test_that("peaklist peaks are tagged with envelope grouping", {
  f <- tempfile(fileext = ".msd")
  writeLines('<mSD version="2.2"><description><title>t</title></description><peaklist><peak mz="3261.535" intensity="1" baseline="0" sn="10"/><peak mz="3262.537" intensity="0.8" baseline="0" sn="8"/><peak mz="3500" intensity="0.1" baseline="0" sn="3"/></peaklist></mSD>', f)
  env <- new_ms_envelopes(tibble::tibble(
    spectrum_id = "s1", sample_id = "s1", envelope_id = "e1", charge = 1L,
    mono_mz = 3261.535, mono_intensity = 1, intensity_sum = 1.8, max_intensity = 1,
    apex_mz = 3261.535, centroid_mz = 3261.535, n_isotopes = 2L, span_mz = 1,
    mono_shift = 0L, iso_score = 1, mz_first = 3261.535, mz_last = 3262.537))
  assaykit:::set_msd_peak_groups(f, env, "s1")
  doc <- xml2::read_xml(f)
  p <- xml2::xml_find_all(doc, "//peak")
  expect_equal(xml2::xml_attr(p[[1]], "group"), "e1")
  expect_equal(xml2::xml_attr(p[[2]], "isotope"), "1")
  expect_true(is.na(xml2::xml_attr(p[[3]], "group")))
})

test_that("sequence matches carry intensity, charge, formula and accession", {
  f <- tempfile(fileext = ".msd")
  writeLines('<mSD version="2.2"><description><title>t</title></description><spectrum points="0"></spectrum></mSD>', f)
  st <- species_table(read_substrates(substrate = "C99"))

  ann <- tibble::tibble(
    species_id = st$species_id[st$species == "Ab1_40"], species = "Ab1_40",
    apex_mz = 4332.1, mz_theo = 4330.8, charge = 1L, max_intensity = 1.5,
    formula = "C194H295N53O58S", label = "Ab1_40 (60.0%)"
  )
  assaykit:::set_msd_sequences(f, st, ann, accession = "sampleX")
  doc <- xml2::read_xml(f)
  m <- xml2::xml_find_first(doc, "//match")
  expect_equal(xml2::xml_attr(m, "formula"), "C194H295N53O58S")
  expect_equal(xml2::xml_attr(m, "charge"), "1")
  expect_equal(xml2::xml_attr(m, "sequenceRange"), "1-40")
  expect_equal(xml2::xml_text(xml2::xml_find_first(doc, "//accession")), "sampleX")
})
