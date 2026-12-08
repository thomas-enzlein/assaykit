test_that("monoisotopic and average masses are deterministic and correct", {
  seq <- "DAEFRHDSGYEVHHQKLVFFAEDVGSNK" # Abeta 1-28
  mono <- peptide_mz(seq, "mono")
  avg <- peptide_mz(seq, "avg")
  expect_equal(mono, 3261.535, tolerance = 0.01)
  expect_equal(avg, 3263.465, tolerance = 0.01)
  # repeated calls must return exactly the same value
  expect_identical(peptide_mz(seq, "mono"), mono)
  expect_identical(peptide_mz(seq, "avg"), avg)
  # the average mass of a peptide is above its monoisotopic mass
  expect_gt(avg, mono)
})

test_that("composition counts elements of a peptide", {
  comp <- composition("GK")
  expect_equal(unname(comp[["C"]]), 2 + 6)
  expect_equal(unname(comp[["N"]]), 1 + 2)
  # one water added for the free termini
  expect_equal(unname(comp[["O"]]), 1 + 1 + 1)
})

test_that("charge states and adducts are applied", {
  seq <- "DAEFRHDSGYEVHHQKLVFFAEDVGSNK"
  m1 <- peptide_mz(seq, "mono", charge = 1)
  m2 <- peptide_mz(seq, "mono", charge = 2)
  expect_lt(m2, m1)
  expect_equal((m1 * 1 + 1.007276466579) / 2, m2, tolerance = 1e-6)
  expect_gt(peptide_mz(seq, "mono", adduct = "Na"), m1)
  expect_error(peptide_mz(seq, adduct = "X"), "Unknown adduct")
})

test_that("modifications are composition deltas", {
  mods <- modifications()
  pE <- mods[mods$modification == "pE", ]
  expect_equal(pE$N, -1)
  expect_equal(pE$H, -3)
  # pyroglutamate is an NH3 loss, not a water loss
  base <- peptide_mz("QDAEFR", "mono")
  comp <- composition("QDAEFR") + c(C = 0, H = pE$H, N = pE$N, O = 0, S = 0, P = 0)
  expect_equal(composition_mz(comp, "mono") - base, -17.026549, tolerance = 1e-4)
})

test_that("isotope distributions are normalised and deterministic", {
  comp <- composition("DAEFRHDSGYEVHHQKLVFFAEDVGSNK")
  d1 <- isotope_distribution(comp, n_isotopes = 8)
  d2 <- isotope_distribution(comp, n_isotopes = 8)
  expect_equal(sum(d1$probability), 1, tolerance = 1e-8)
  expect_identical(d1, d2)
  expect_equal(d1$k, 0:7)
  expect_equal(d1$mz_offset[2], isotope_spacing(), tolerance = 1e-12)
})

test_that("species_table covers the expected fragment space", {
  st <- species_table(read_substrates(substrate = "C99"), variants = "all")
  expect_s3_class(st, "species_table")
  expect_false(anyDuplicated(st$species_id) > 0)
  ab28 <- st[st$species == "Ab1_28", ]
  expect_equal(ab28$mz_mono, 3261.535, tolerance = 0.01)
  expect_equal(ab28$mz_avg, 3263.465, tolerance = 0.01)
  # both charge states of AICD are present and named like the legacy table
  expect_true("AICD49_99[2H+]" %in% st$species)
  # unmodified Ab1-* space: 8 starts x 27 ends
  expect_equal(sum(st$species_family == "Ab" & st$modification == "none"), 8 * 27)
})

test_that("pyroglutamate is only offered where it can form", {
  st <- species_table(read_substrates(substrate = "C99"), variants = "all")
  pe <- st[st$modification == "pE", ]
  expect_true(nrow(pe) > 0)
  expect_true(all(pe$start %in% c(3L, 11L)))   # N-terminal Glu only
  expect_false(any(grepl("^Ab1_.*pE$", pe$species)))
})

test_that("rules can be supplied per substrate", {
  subs <- read_substrates()[read_substrates()$substrate %in% c("C99", "Neurexin"), ]
  nrn <- nchar(subs$sequence[subs$substrate == "Neurexin"])
  rules <- list(
    C99 = fragment_rules(ab_starts = 1L, ab_ends = 28L, c99_end = 99L),
    Neurexin = list(Substrate = list(starts = 1L, ends = nrn, charge = 1L,
                                     mods = character()))
  )
  st <- species_table(subs, rules = rules)
  expect_true(any(st$substrate == "C99" & st$species_family == "Ab"))
  # the Neurexin substrate must not receive Abeta fragment families
  expect_false(any(st$substrate == "Neurexin" & st$species_family == "Ab"))
  expect_true(all(st$substrate[st$species_family == "Ab"] == "C99"))

  # a function(substrate) form is accepted too
  st2 <- species_table(
    subs,
    rules = function(s) if (s == "C99") fragment_rules() else NULL
  )
  expect_true(any(st2$substrate == "C99"))
  expect_false(any(st2$substrate == "Neurexin"))
})

test_that("adducts are generated with correct masses and names", {
  subs <- read_substrates()[read_substrates()$substrate == "C99", ]
  st <- species_table(subs, variants = "core", adducts = c("H", "Na"))
  expect_equal(nrow(st), 2 * 33)
  expect_true(all(c("Ab1_40", "Ab1_40[Na+]") %in% st$species))
  h <- st[st$species == "Ab1_40", ]
  na <- st[st$species == "Ab1_40[Na+]", ]
  expect_equal(na$mz_mono - h$mz_mono, 22.989218 - 1.007276, tolerance = 1e-6)
  expect_equal(na$adduct, "Na")
  expect_error(species_table(subs, variants = "core", adducts = "X"), "adducts")
})

test_that("species_in_range filters on the requested mass convention", {
  st <- species_table(read_substrates(substrate = "C99"), variants = "all")
  sub <- species_in_range(st, c(4000, 4400), mode = "mono", species_family = "Ab")
  expect_true(all(sub$mz_mono >= 4000 & sub$mz_mono <= 4400))
  expect_true(all(sub$species_family == "Ab"))
})
