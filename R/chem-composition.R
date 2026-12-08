# Chemistry: composition, masses and isotope models --------------------------
#
# Everything in this file is deterministic. Masses are computed from atom
# counts, never from Monte Carlo isotope sampling. The same sequence therefore
# always returns the same monoisotopic and average mass, which is a prerequisite
# for ppm-level assignment of reflector data.

# Monoisotopic and average atomic masses (Da)
.atomic_mass <- list(
  mono = c(C = 12.000000000, H = 1.007825032, N = 14.003074005, O = 15.994914620,
           S = 31.972071000, P = 30.973761630),
  avg  = c(C = 12.010700000, H = 1.007940000, N = 14.006700000, O = 15.999400000,
           S = 32.065000000, P = 30.973762000)
)

# Mass of a proton (Da)
.proton <- 1.007276466579

# Mass added by a singly charged adduct, relative to the neutral molecule
.adduct_mass <- c(H = 1.007276466579, Na = 22.989218, K = 38.963158)

# Residue compositions (free amino acid minus H2O)
.residues <- tibble::tribble(
  ~code, ~code3, ~name,          ~C,  ~H,  ~N, ~O, ~S,
  "G",   "Gly",  "Glycine",      2L,  3L,  1L,  1L,  0L,
  "A",   "Ala",  "Alanine",      3L,  5L,  1L,  1L,  0L,
  "S",   "Ser",  "Serine",       3L,  5L,  1L,  2L,  0L,
  "P",   "Pro",  "Proline",      5L,  7L,  1L,  1L,  0L,
  "V",   "Val",  "Valine",       5L,  9L,  1L,  1L,  0L,
  "T",   "Thr",  "Threonine",    4L,  7L,  1L,  2L,  0L,
  "C",   "Cys",  "Cysteine",     3L,  5L,  1L,  1L,  1L,
  "L",   "Leu",  "Leucine",      6L, 11L,  1L,  1L,  0L,
  "I",   "Ile",  "Isoleucine",   6L, 11L,  1L,  1L,  0L,
  "N",   "Asn",  "Asparagine",   4L,  6L,  2L,  2L,  0L,
  "D",   "Asp",  "Aspartate",    4L,  5L,  1L,  3L,  0L,
  "Q",   "Gln",  "Glutamine",    5L,  8L,  2L,  2L,  0L,
  "K",   "Lys",  "Lysine",       6L, 12L,  2L,  1L,  0L,
  "E",   "Glu",  "Glutamate",    5L,  7L,  1L,  3L,  0L,
  "M",   "Met",  "Methionine",   5L,  9L,  1L,  1L,  1L,
  "H",   "His",  "Histidine",    6L,  7L,  3L,  1L,  0L,
  "F",   "Phe",  "Phenylalanine",9L,  9L,  1L,  1L,  0L,
  "R",   "Arg",  "Arginine",     6L, 12L,  4L,  1L,  0L,
  "Y",   "Tyr",  "Tyrosine",     9L,  9L,  1L,  2L,  0L,
  "W",   "Trp",  "Tryptophan",  11L, 10L,  2L,  1L,  0L
)

#' Amino acid residue table
#'
#' @return A tibble with one row per amino acid and its residue composition.
#' @export
amino_acids <- function() {
  .residues
}

#' Elemental composition of a peptide
#'
#' @param sequence Character, one-letter amino acid sequence.
#' @param water Logical, add one H2O (the free peptide termini). Set to `FALSE`
#'   to obtain the summed residue composition.
#'
#' @return Named numeric vector with elements `C`, `H`, `N`, `O`, `S`, `P`.
#' @export
#'
#' @examples
#' composition("DAEFRHDSGYEVHHQKLVFFAEDVGSNK")[["C"]]
composition <- function(sequence, water = TRUE) {
  if (length(sequence) != 1L || !is.character(sequence)) {
    rlang::abort("`sequence` must be a single character string.")
  }
  residues <- strsplit(sequence, "", fixed = TRUE)[[1]]
  unknown <- setdiff(residues, .residues$code)
  if (length(unknown) > 0) {
    rlang::abort(sprintf(
      "Unknown amino acid code(s) in `sequence`: %s.", paste(unique(unknown), collapse = ", ")
    ))
  }
  idx <- match(residues, .residues$code)
  comp <- c(
    C = sum(.residues$C[idx]),
    H = sum(.residues$H[idx]),
    N = sum(.residues$N[idx]),
    O = sum(.residues$O[idx]),
    S = sum(.residues$S[idx]),
    P = 0
  )
  if (water) {
    comp[["H"]] <- comp[["H"]] + 2
    comp[["O"]] <- comp[["O"]] + 1
  }
  comp
}

#' Mass of an elemental composition
#'
#' @param composition Named numeric vector as returned by [composition()].
#' @param mode `"mono"` or `"avg"`.
#' @param charge Integer charge state (default 1).
#' @param adduct `"H"`, `"Na"` or `"K"`.
#'
#' @return Numeric m/z of the ion.
#' @export
composition_mz <- function(composition, mode = c("mono", "avg"), charge = 1, adduct = "H") {
  mode <- match.arg(mode)
  if (!adduct %in% names(.adduct_mass)) {
    rlang::abort(sprintf("Unknown adduct `%s`; use one of %s.", adduct, paste(names(.adduct_mass), collapse = ", ")))
  }
  masses <- .atomic_mass[[mode]]
  elements <- intersect(names(composition), names(masses))
  neutral <- sum(composition[elements] * masses[elements])
  (neutral + charge * .adduct_mass[[adduct]]) / charge
}

#' Mass of a peptide ion
#'
#' @param sequence Character, one-letter amino acid sequence.
#' @param mode `"mono"` or `"avg"`.
#' @param charge Integer charge state.
#' @param adduct `"H"`, `"Na"` or `"K"`.
#'
#' @return Numeric m/z.
#' @export
#'
#' @examples
#' # Abeta 1-28, [M+H]+
#' peptide_mz("DAEFRHDSGYEVHHQKLVFFAEDVGSNK", mode = "mono")
peptide_mz <- function(sequence, mode = c("mono", "avg"), charge = 1, adduct = "H") {
  mode <- match.arg(mode)
  composition_mz(composition(sequence), mode = mode, charge = charge, adduct = adduct)
}

#' Isotope spacing used for assignment
#'
#' The spacing of an isotope ladder divided by the charge. The default is the
#' average spacing of the M+1 ... M+n peaks of a peptide, not the mass difference
#' between 13C and 12C, because M+1 also contains 15N, 17O and 33S.
#'
#' @return Numeric, in Dalton.
#' @export
isotope_spacing <- function() {
  getOption("assaykit.isotope_spacing", 1.00235)
}

#' Theoretical isotope distribution of a composition
#'
#' Convolves binomial incorporations of the heavy isotopes of C, H, N, O and S.
#' The result is deterministic and sums to one. `k` is the number of extra
#' neutrons relative to the monoisotopic peak.
#'
#' @param composition Named numeric vector as returned by [composition()].
#' @param charge Integer charge state.
#' @param n_isotopes Integer, number of isotope peaks to return.
#'
#' @return A tibble with columns `k`, `mz_offset` and `probability`.
#' @export
isotope_distribution <- function(composition, charge = 1, n_isotopes = 8) {
  n_isotopes <- as.integer(n_isotopes)
  if (n_isotopes < 1) rlang::abort("`n_isotopes` must be >= 1.")
  # (number of atoms, probability, neutron shift) for each element
  channels <- list(
    C = c(n = composition[["C"]], p = 0.0107,  s = 1),
    H = c(n = composition[["H"]], p = 0.000115, s = 1),
    N = c(n = composition[["N"]], p = 0.00364, s = 1),
    O = c(n = composition[["O"]], p = 0.00205, s = 2),
    S = c(n = composition[["S"]], p = 0.0425,  s = 2)
  )
  dist <- 1
  for (ch in channels) {
    n <- as.integer(ch[["n"]])
    if (is.na(n) || n <= 0) next
    p <- ch[["p"]]
    s <- as.integer(ch[["s"]])
    peak <- stats::dbinom(0:min(n, n_isotopes), size = n, prob = p)
    conv <- numeric(length(dist) + length(peak) * s - 1)
    for (j in seq_along(peak)) {
      if (peak[j] == 0) next
      conv[(j - 1) * s + seq_along(dist)] <- conv[(j - 1) * s + seq_along(dist)] +
        dist * peak[j]
    }
    dist <- conv
  }
  dist <- dist / sum(dist)
  keep <- seq_len(min(length(dist), n_isotopes))
  prob <- as.numeric(dist[keep])
  # renormalise over the returned range, so the column is a distribution again
  prob <- prob / sum(prob)
  tibble::tibble(
    k = keep - 1L,
    mz_offset = (keep - 1L) * isotope_spacing() / charge,
    probability = prob
  )
}
