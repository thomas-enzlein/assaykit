# Quantification layer -------------------------------------------------------

#' Quantify assigned species
#'
#' Aggregates envelope intensities per sample and species. For reflector data the
#' envelope sum is the correct quantity (the monoisotopic peak alone is only a
#' fraction of the signal); for linear data the envelope is a single peak, so
#' both options coincide.
#'
#' The internal standard is removed from the relative product profile with
#' `exclude`; it is **not** used to convert intensities into concentrations. A
#' single internal_standard cannot correct for species-specific ionisation, suppression and
#' recovery, so absolute concentrations are not reported. The relative profile is
#' the quantity that is supported by the data.
#'
#' @param assignments Assignment table as returned by [assign_best()].
#' @param by Character, column used to aggregate spectra (default `sample_id`).
#' @param species_families Character vector of families to keep, e.g. `"Ab"`.
#' @param intensity `"envelope"` (sum of the isotope envelope) or `"apex"`
#'   (intensity of the highest peak).
#' @param exclude Character vector of species to remove from the relative
#'   profile, typically the spiked internal standard.
#' @param internal_standard Character, species used as internal standard; it must be
#'   present among the assignments and is excluded from the profile.
#' @param min_relative Numeric or `NULL`. When given, species whose intensity is
#'   below this fraction of the internal standard are dropped before the profile
#'   is computed. Use it to stop trace peaks from being reported as a 100 %
#'   profile; a group left with no species yields no rows.
#'
#' @return A tibble with the grouping column, species, intensity, `rel_percent`
#'   and `label`. No concentration column is produced.
#' @export
profile_species <- function(assignments, by = "sample_id", species_families = NULL,
                             intensity = c("envelope", "apex"),
                             exclude = NULL, internal_standard = NULL,
                             min_relative = NULL) {
  intensity <- match.arg(intensity)
  required <- c(by, "species_id", "species", "species_family", "intensity_sum", "max_intensity")
  missing <- setdiff(required, names(assignments))
  if (length(missing) > 0) {
    rlang::abort(sprintf(
      "`assignments` is missing column(s): %s. Did you call assign_best()?",
      paste(missing, collapse = ", ")
    ))
  }
  df <- dplyr::filter(assignments, !is.na(.data$species_id))
  if ("is_primary" %in% names(df)) df <- dplyr::filter(df, .data$is_primary)
  if (nrow(df) == 0) rlang::abort("No assigned species left to quantify.")
  df$value <- if (intensity == "envelope") df$intensity_sum else df$max_intensity

  if (!is.null(internal_standard) && !any(df$species == internal_standard)) {
    rlang::abort(sprintf("Internal standard `%s` is not among the assignments.", internal_standard))
  }
  is_ref <- NULL
  if (!is.null(min_relative)) {
    if (is.null(internal_standard)) {
      rlang::abort("`internal_standard` is required when `min_relative` is set.")
    }
    is_ref <- df |>
      dplyr::filter(.data$species == internal_standard) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
      dplyr::summarise(is_intensity = sum(.data$value), .groups = "drop")
  }
  if (!is.null(exclude)) df <- dplyr::filter(df, !.data$species %in% exclude)
  if (!is.null(species_families)) df <- dplyr::filter(df, .data$species_family %in% species_families)
  if (nrow(df) == 0) rlang::abort("No assigned species left after `exclude`/`species_families`.")

  out <- df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(by, "species_id", "species", "species_family",
                                                  "modification", "charge")))) |>
    dplyr::summarise(intensity = sum(.data$value), .groups = "drop")
  if (!is.null(is_ref)) {
    out <- dplyr::left_join(out, is_ref, by = by) |>
      dplyr::filter(.data$intensity >= min_relative * .data$is_intensity) |>
      dplyr::select(-"is_intensity")
  }
  out |>
    dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
    dplyr::mutate(
      rel_percent = .data$intensity / sum(.data$intensity) * 100,
      label = sprintf("%s (%.1f%%)", .data$species, .data$rel_percent)
    ) |>
    dplyr::ungroup() |>
    dplyr::arrange(dplyr::across(dplyr::all_of(by)), dplyr::desc(.data$intensity))
}

#' Attach quantification labels to assignments
#'
#' Joins the `label` column of a quantification table (for example
#' `"Ab1_40 (35.4%)"`) onto the per-envelope assignment table, so that
#' [write_msd()] can annotate the spectra with percentages. The internal_standard is normally
#' excluded from the percentages by [profile_species()].
#'
#' @param assignments Assignment table from [assign_best()].
#' @param profile Quantification table from [profile_species()].
#' @param by Character, grouping column shared by both tables.
#'
#' @return `assignments` with an additional `label` column.
#' @export
label_assignments <- function(assignments, profile, by = "sample_id") {
  if (!"label" %in% names(profile)) rlang::abort("`profile` must contain a `label` column.")
  keys <- intersect(c(by, "species_id"), names(assignments))
  dplyr::left_join(
    assignments,
    dplyr::select(profile, dplyr::all_of(c(keys, "label"))),
    by = keys
  )
}

#' Per-spectrum QC counts (internal)
#'
#' @param spectra An `ms_spectra` object.
#' @param peaks An `ms_peaks` object.
#' @param envelopes An `ms_envelopes` object.
#'
#' @return A tibble with one row per spectrum.
#' @noRd
qc_counts <- function(spectra, peaks, envelopes) {
  check_ms_spectra(spectra)
  pk <- peaks |>
    dplyr::group_by(.data$spectrum_id) |>
    dplyr::summarise(
      n_peaks = dplyr::n(),
      median_snr = stats::median(.data$snr, na.rm = TRUE),
      .groups = "drop"
    )
  env <- envelopes |>
    dplyr::group_by(.data$spectrum_id) |>
    dplyr::summarise(
      n_envelopes = dplyr::n(),
      median_isotopes = stats::median(.data$n_isotopes, na.rm = TRUE),
      .groups = "drop"
    )
  samples <- dplyr::select(sp_samples(spectra), dplyr::any_of(c(
    "spectrum_id", "sample_id", "spot", "mode", "mz_min", "mz_max"
  )))
  samples |>
    dplyr::left_join(pk, by = "spectrum_id") |>
    dplyr::left_join(env, by = "spectrum_id")
}
