# Chemistry: substrates, modifications and species tables --------------------
#
# The species table is the single source of truth for "what could be there".
# It is generated from sequences and rules, never hand-edited, and it carries
# both mass conventions so that linear and reflector data are matched with the
# same vocabulary.

#' Read substrate sequences
#'
#' Reads a substrates CSV with the columns `substrate`, `name` and `sequence`.
#' The default file ships with the package.
#'
#' @param file Path to a substrates CSV, or `NULL` for the shipped file.
#' @param substrate Optional character vector of substrate names to keep.
#'
#' @return A tibble with one row per substrate.
#' @export
read_substrates <- function(file = NULL, substrate = NULL) {
  if (is.null(file)) {
    file <- system.file("extdata", "substrates.csv", package = "assaykit")
    if (!nzchar(file)) file <- file.path("inst", "extdata", "substrates.csv")
  }
  if (!file.exists(file)) {
    rlang::abort(sprintf("Substrate file not found: %s", file))
  }
  x <- utils::read.csv(file, stringsAsFactors = FALSE)
  required <- c("substrate", "name", "sequence")
  missing <- setdiff(required, names(x))
  if (length(missing) > 0L) {
    rlang::abort(sprintf("Substrate file is missing column(s): %s.",
                         paste(missing, collapse = ", ")))
  }
  x <- tibble::as_tibble(x)
  if (!is.null(substrate)) {
    unknown <- setdiff(substrate, x$substrate)
    if (length(unknown) > 0L) {
      rlang::abort(sprintf(
        "Unknown substrate(s): %s. Available: %s.",
        paste(unknown, collapse = ", "), paste(x$substrate, collapse = ", ")))
    }
    x <- x[x$substrate %in% substrate, , drop = FALSE]
  }
  x
}

#' Define a substrate
#'
#' Builds a one-row substrate definition for a sequence that is not in a
#' substrate file. Use [read_substrates()] for the registry and
#' [species_table()] to turn the result into expected ions.
#'
#' @param name Character, short name used in `species_id` and the MSD.
#' @param sequence Character, amino-acid sequence (one-letter code).
#' @param description Optional longer description.
#'
#' @return A one-row tibble with `substrate`, `name` and `sequence`.
#' @export
substrate <- function(name, sequence, description = NA_character_) {
  if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
    rlang::abort("`name` must be a single non-empty string.")
  }
  if (!is.character(sequence) || length(sequence) != 1L || !nzchar(sequence)) {
    rlang::abort("`sequence` must be a single non-empty string.")
  }
  if (grepl("[^A-Z]", sequence)) {
    rlang::abort("`sequence` must contain upper-case amino-acid letters only.")
  }
  tibble::tibble(substrate = name, name = description, sequence = sequence)
}

#' Modification rules
#'
#' Modifications are composition deltas, not fixed Dalton offsets. That matters
#' because the same modification has a different mass in monoisotopic and average
#' convention (for example pyroglutamate is -17.0265 Da monoisotopic but
#' -17.0310 Da average, not -18.015 Da).
#'
#' `n_terminal` restricts a modification to fragments whose first residue can
#' actually carry it. Pyroglutamate, for instance, forms only from N-terminal Gln
#' or Glu (Abeta pE3, Abeta pE11), so offering it on an Asp1 fragment creates
#' candidates that cannot exist.
#'
#' @return A tibble with the columns `modification`, `C`, `H`, `N`, `O`, `S`,
#'   `P`, `description`, `legacy_da` and `n_terminal`.
#' @export
modifications <- function() {
  tibble::tribble(
    ~modification, ~C,  ~H,  ~N,  ~O,  ~S,  ~P,  ~description,                              ~legacy_da, ~n_terminal,
    "Ox",           0L,   0L,   0L,   1L,   0L,   0L, "oxidation (+O)",                              15.999, NA_character_,
    "pE",           0L,  -3L,  -1L,   0L,   0L,   0L, "pyroglutamate (-NH3) at N-terminal Gln/Glu", -18.015, "Q|E",
    "P",            0L,   1L,   0L,   3L,   0L,   1L, "phosphorylation (+HPO3)",                     79.9799, NA_character_,
    "NO",           0L,   0L,   1L,   2L,   0L,   0L, "nitration (+NO2)",                            45, NA_character_
  )
}

#' Default fragment rules
#'
#' The rules describe which fragments of a substrate are expected: the Abeta
#' family (N-terminal cleavages combined with C-terminal cleavages), the AICD
#' family (two N-termini, C-terminus of the C99 moiety, 1+ and 2+ charge) and the
#' intact substrate.
#'
#' @param ab_ends Integer vector, C-terminal positions of the Abeta fragments.
#' @param ab_starts Integer vector, N-terminal positions of the Abeta fragments.
#' @param c99_end Integer, last residue of the C99 moiety (the 3xFLAG tag starts
#'   after this position).
#'
#' @return A named list of rules.
#' @export
fragment_rules <- function(ab_starts = c(1:5, 11, 17, 19),
                           ab_ends = 23:49,
                           c99_end = 99L) {
  list(
    Ab = list(starts = ab_starts, ends = ab_ends, charge = 1L,
              mods = c("Ox", "pE", "P", "NO")),
    AICD = list(starts = 49:50, ends = c99_end, charge = c(1L, 2L),
                mods = character()),
    Substrate = list(starts = 1L, ends = c99_end, charge = c(1L, 2L),
                     mods = character())
  )
}

#' Build the species table
#'
#' Creates one row per expected species and charge state, with a deterministic
#' monoisotopic and average m/z, the fragment sequence, its elemental
#' composition and the full parent sequence.
#'
#' Two variants are provided:
#'
#' * `"core"` - unmodified Ab1-* fragments plus AICD and the intact substrate.
#'   Use it for routine work, where each additional candidate only adds
#'   ambiguity.
#' * `"all"` - every N- and C-terminal fragment of the Abeta family plus all
#'   modifications and adducts. This is a combinatorial set (hundreds of rows)
#'   and is meant for discovery, not routine quantification.
#'
#' @param subs Substrate table from [read_substrates()] or [substrate()].
#' @param rules Fragment rules, see [fragment_rules()]. Three forms are
#'   accepted: one rule set for every substrate; a `function(substrate)`
#'   returning a rule set; or a named list of rule sets keyed by substrate.
#'   Ignored when `variants = "core"`.
#' @param mods Modification table, see [modifications()]. Ignored when
#'   `variants = "core"`.
#' @param species_families Character vector, restrict to these families.
#' @param variants `"core"` or `"all"`, see Details.
#' @param adducts Character vector of adducts to generate: any of `"H"`, `"Na"`,
#'   `"K"`.
#'
#' @return An object of class `species_table`.
#' @export
species_table <- function(subs, rules = fragment_rules(),
                          mods = modifications(), species_families = NULL,
                          variants = c("core", "all"), adducts = "H") {
  variants <- match.arg(variants)
  if (!is.data.frame(subs) ||
      !all(c("substrate", "sequence") %in% names(subs))) {
    rlang::abort("`subs` must be a substrate table from `read_substrates()` or `substrate()`.")
  }
  if (!all(adducts %in% c("H", "Na", "K"))) {
    rlang::abort("`adducts` must be a subset of \"H\", \"Na\", \"K\".")
  }
  if (variants == "core" && missing(rules) && missing(mods)) {
    rules <- lapply(fragment_rules(ab_starts = 1L, ab_ends = 23:49, c99_end = 99L),
                    function(r) {
                      r$mods <- character()
                      r
                    })
    mods <- NULL
  }
  mods <- if (is.null(mods)) tibble::tibble() else mods
  zero_mod <- tibble::tibble(
    modification = "none", C = 0L, H = 0L, N = 0L, O = 0L, S = 0L, P = 0L,
    n_terminal = NA_character_
  )

  per_substrate <- is.list(rules) && length(rules) > 0 && !is.null(names(rules)) &&
    all(names(rules) %in% subs$substrate)
  rules_for <- function(substrate) {
    if (is.function(rules)) return(rules(substrate))
    if (per_substrate) return(rules[[substrate]])
    rules
  }

  out <- list()
  for (i in seq_len(nrow(subs))) {
    substrate_name <- subs$substrate[i]
    sequence <- subs$sequence[i]
    n_res <- nchar(sequence)
    sub_rules <- rules_for(substrate_name)
    if (is.null(sub_rules) || length(sub_rules) == 0) next
    if (!is.null(species_families)) {
      sub_rules <- sub_rules[intersect(names(sub_rules), species_families)]
    }
    for (species_family in names(sub_rules)) {
      rule <- sub_rules[[species_family]]
      ends <- if (is.null(rule$ends)) n_res else rule$ends
      ends <- ends[ends <= n_res]
      for (start in rule$starts) {
        for (end in ends) {
          if (end < start || end > n_res) next
          fragment <- substr(sequence, start, end)
          base <- composition(fragment)
          applicable <- if (length(rule$mods) && is.data.frame(mods) && nrow(mods) > 0) {
            dplyr::filter(mods, .data$modification %in% rule$mods)
          } else {
            zero_mod[0, , drop = FALSE]
          }
          mod_table <- dplyr::bind_rows(
            zero_mod,
            dplyr::select(applicable, dplyr::any_of(names(zero_mod)))
          )
          for (charge in rule$charge) {
            for (m in seq_len(nrow(mod_table))) {
              mod_row <- mod_table[m, ]
              mod_name <- mod_row$modification
              if (!is.na(mod_row$n_terminal) &&
                  !grepl(mod_row$n_terminal, substr(fragment, 1, 1))) next
              comp <- base + c(
                C = mod_row$C, H = mod_row$H, N = mod_row$N,
                O = mod_row$O, S = mod_row$S, P = mod_row$P
              )
              for (adduct in adducts) {
                tag <- paste0(if (charge > 1L) charge else "", adduct, "+")
                suffix <- if (adduct == "H" && charge == 1L) "" else paste0("[", tag, "]")
                species <- paste0(
                  species_family, start, "_", end,
                  if (mod_name != "none") mod_name else "",
                  suffix
                )
                out[[length(out) + 1L]] <- tibble::tibble(
                  species_id = paste0(substrate_name, "|", species),
                  species = species,
                  substrate = substrate_name,
                  substrate_sequence = sequence,
                  species_family = species_family,
                  start = as.integer(start),
                  end = as.integer(end),
                  sequence = fragment,
                  modification = mod_name,
                  charge = as.integer(charge),
                  adduct = adduct,
                  composition = list(comp),
                  n_carbons = unname(comp[["C"]]),
                  mz_mono = composition_mz(comp, mode = "mono", charge = charge, adduct = adduct),
                  mz_avg = composition_mz(comp, mode = "avg", charge = charge, adduct = adduct)
                )
              }
            }
          }
        }
      }
    }
  }
  if (length(out) == 0) rlang::abort("Species table would be empty; check the fragment rules.")
  tbl <- dplyr::bind_rows(out) |>
    dplyr::distinct(.data$species_id, .keep_all = TRUE) |>
    dplyr::arrange(.data$substrate, .data$species_family, .data$start, .data$end,
                   .data$modification, .data$charge)
  new_species_table(tbl)
}

#' Add a standard species
#'
#' Appends an ion that is not a substrate fragment (an internal standard, a
#' calibrant) to a species table. Give either a sequence (masses are computed
#' from it) or explicit masses.
#'
#' @param species A `species_table`.
#' @param name Character, display name.
#' @param sequence Optional peptide sequence; masses are computed from it.
#' @param mz_mono,mz_avg Numeric masses, required when `sequence` is `NULL`.
#' @param adduct Adduct, default `"H"`.
#' @param charge Integer charge, default `1`.
#'
#' @return A `species_table` with the extra row.
#' @export
add_standard <- function(species, name = "internal_standard", sequence = NULL,
                         mz_mono = NULL, mz_avg = NULL,
                         adduct = "H", charge = 1L) {
  if (!inherits(species, "species_table")) {
    rlang::abort("`species` must be a species_table.")
  }
  if (is.null(name) || !nzchar(name)) name <- "internal_standard"
  if (!is.character(name) || length(name) != 1L) {
    rlang::abort("`name` must be a single string.")
  }
  if (!is.null(sequence)) {
    comp <- composition(sequence)
    mz_mono <- composition_mz(comp, mode = "mono", charge = charge, adduct = adduct)
    mz_avg <- composition_mz(comp, mode = "avg", charge = charge, adduct = adduct)
    fragment <- sequence
    n_carbons <- unname(comp[["C"]])
  } else {
    if (is.null(mz_mono) && is.null(mz_avg)) {
      rlang::abort("Give `sequence`, or at least one of `mz_mono` and `mz_avg`.")
    }
    comp <- NA
    fragment <- NA_character_
    n_carbons <- NA_integer_
  }
  row <- tibble::tibble(
    species_id = paste0("standard|", name),
    species = name,
    substrate = "standard",
    substrate_sequence = NA_character_,
    species_family = "standard",
    start = NA_integer_,
    end = NA_integer_,
    sequence = fragment,
    modification = "none",
    charge = as.integer(charge),
    adduct = adduct,
    composition = list(comp),
    n_carbons = as.integer(n_carbons),
    mz_mono = if (is.null(mz_mono)) NA_real_ else as.numeric(mz_mono),
    mz_avg = if (is.null(mz_avg)) NA_real_ else as.numeric(mz_avg)
  )
  if (row$species_id %in% species$species_id) {
    rlang::abort(sprintf("`%s` is already in the species table.", name))
  }
  new_species_table(dplyr::bind_rows(tibble::as_tibble(species), row))
}

#' Subset a species table by m/z
#'
#' @param x A `species_table`.
#' @param mz_range Numeric vector of length two.
#' @param mode `"mono"` or `"avg"`, the column to filter on.
#' @param substrate Optional substrate filter.
#' @param species_family Optional family filter.
#'
#' @return A `species_table`.
#' @export
species_in_range <- function(x, mz_range, mode = c("mono", "avg"),
                             substrate = NULL, species_family = NULL) {
  mode <- match.arg(mode)
  col <- if (mode == "mono") x$mz_mono else x$mz_avg
  keep <- col >= mz_range[1] & col <= mz_range[2]
  if (!is.null(substrate)) keep <- keep & x$substrate %in% substrate
  if (!is.null(species_family)) keep <- keep & x$species_family %in% species_family
  new_species_table(x[keep, , drop = FALSE])
}
