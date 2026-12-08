# Annotation layer -----------------------------------------------------------
#
# Matching is explicit about the mass convention. Reflector data is matched on
# monoisotopic masses in ppm, linear data on average masses in Dalton. The
# result is always a long candidate table; the "one species per peak" decision
# is a separate, reversible step (assign_best()).

#' Default accuracy for an acquisition mode
#'
#' @param mode `"linear"`, `"reflector"` or an `ms_spectra` object.
#'
#' @return An `match_window` object.
#' @export
default_match_window <- function(mode = c("linear", "reflector")) {
  if (inherits(mode, "ms_spectra")) mode <- sp_mode(mode)
  if (!mode %in% c("linear", "reflector")) {
    rlang::abort(sprintf(
      "Acquisition mode `%s` has no safe default; pass an `match_window` object explicitly.",
      mode
    ))
  }
  switch(mode,
    linear = match_window(da = 2, mode = "avg", max_isotope_shift = 0L),
    reflector = match_window(ppm = 15, mode = "mono", max_isotope_shift = 2L)
  )
}

#' Match isotope envelopes against a species table
#'
#' Every species whose mass falls inside the search window is reported as a
#' candidate. Isotope shifts are allowed, so a species can still be found when
#' its M+0 peak is not observed. No species names are ever concatenated; the
#' ambiguity of an envelope is expressed by `n_candidates` and `margin_da`.
#'
#' @param envelopes An `ms_envelopes` object.
#' @param species A `species_table`.
#' @param match_window An `match_window` object; defaults to [default_match_window()] of the mode
#'   recorded on `envelopes`.
#' @param window_da Optional numeric search window, overriding the automatic
#'   window derived from `match_window`.
#'
#' @return An `ms_hits` object.
#' @export
match_species <- function(envelopes, species, match_window = NULL, window_da = NULL) {
  if (!inherits(envelopes, "ms_envelopes")) rlang::abort("`envelopes` must be an ms_envelopes object.")
  if (!inherits(species, "species_table")) rlang::abort("`species` must be a species_table.")
  if (is.null(match_window)) {
    match_window <- default_match_window(attr(envelopes, "mode") %||% "unknown")
  }
  if (!inherits(match_window, "match_window")) rlang::abort("`match_window` must be an accuracy object.")
  mzcol <- if (match_window$mode == "mono") "mz_mono" else "mz_avg"
  th <- species[[mzcol]]
  spacing <- isotope_spacing()

  rows <- vector("list", nrow(envelopes))
  for (i in seq_len(nrow(envelopes))) {
    env <- envelopes[i, , drop = FALSE]
    mono <- env$mono_mz
    z <- max(1L, env$charge)
    tol_i <- match_window_da(match_window, mono)
    win <- window_da %||% (tol_i + match_window$max_isotope_shift * spacing / z + 0.01)
    cand <- which(abs(th - mono) <= win)
    if (length(cand) == 0L) next
    hits_i <- lapply(cand, function(k) {
      shifts <- 0:match_window$max_isotope_shift
      errs <- mono - (th[k] + shifts * spacing / z)
      j <- which.min(abs(errs))
      err <- errs[j]
      if (abs(err) > match_window_da(match_window, th[k])) return(NULL)
      sid <- species$species_id[k]
      spc <- species$species[k]
      fam <- species$species_family[k]
      mod <- species$modification[k]
      chg <- species$charge[k]
      tibble::tibble(
        spectrum_id = env$spectrum_id,
        sample_id = env$sample_id,
        envelope_id = env$envelope_id,
        species_id = sid,
        species = spc,
        species_family = fam,
        modification = mod,
        charge = chg,
        mz_obs = mono,
        mz_theo = th[k],
        isotope_shift = as.integer(shifts[j]),
        error_da = err,
        error_ppm = err / th[k] * 1e6
      )
    })
    hits_i <- dplyr::bind_rows(hits_i)
    if (nrow(hits_i) == 0L) next
    hits_i <- dplyr::arrange(hits_i, abs(.data$error_da), .data$isotope_shift, .data$species_id)
    hits_i$rank <- seq_len(nrow(hits_i))
    hits_i$is_best <- hits_i$rank == 1L
    hits_i$n_candidates <- nrow(hits_i)
    hits_i$margin_da <- if (nrow(hits_i) >= 2L) {
      abs(hits_i$error_da[2]) - abs(hits_i$error_da[1])
    } else {
      NA_real_
    }
    hits_i$ambiguous <- nrow(hits_i) >= 2L &
      !is.na(hits_i$margin_da) & hits_i$margin_da <= match_window$ambiguity
    rows[[i]] <- hits_i
  }
  tbl <- dplyr::bind_rows(rows)
  if (nrow(tbl) == 0L) {
    tbl <- tibble::tibble(
      spectrum_id = character(), sample_id = character(), envelope_id = character(),
      species_id = character(), species = character(), species_family = character(),
      modification = character(), charge = integer(), mz_obs = numeric(),
      mz_theo = numeric(), isotope_shift = integer(), error_da = numeric(),
      error_ppm = numeric(), rank = integer(), is_best = logical(),
      n_candidates = integer(), margin_da = numeric(), ambiguous = logical()
    )
  }
  out <- new_ms_hits(tbl)
  attr(out, "match_window") <- match_window
  attr(out, "window_da") <- window_da
  out
}

#' Reduce the candidate table to one assignment per envelope
#'
#' The result carries the envelope intensities, so it can be quantified without
#' joining anything back. Envelopes without a candidate are kept with
#' `species_id = NA` unless `include_unassigned = FALSE`.
#'
#' @param candidates An `ms_hits` object.
#' @param envelopes The `ms_envelopes` object that was matched.
#' @param include_unassigned Logical, keep envelopes without a candidate.
#'
#' @return A tibble with one row per envelope.
#' @export
assign_best <- function(candidates, envelopes, include_unassigned = TRUE) {
  if (!inherits(candidates, "ms_hits")) rlang::abort("`candidates` must be an ms_hits object.")
  if (!inherits(envelopes, "ms_envelopes")) rlang::abort("`envelopes` must be an ms_envelopes object.")
  info <- tibble::tibble(
    envelope_id = envelopes$envelope_id,
    spectrum_id = envelopes$spectrum_id,
    mono_mz = envelopes$mono_mz,
    apex_mz = envelopes$apex_mz,
    intensity_sum = envelopes$intensity_sum,
    max_intensity = envelopes$max_intensity,
    n_isotopes = envelopes$n_isotopes,
    envelope_charge = envelopes$charge
  )
  best <- dplyr::filter(candidates, .data$is_best)
  best <- dplyr::left_join(best, info, by = c("envelope_id", "spectrum_id"))
  if (include_unassigned) {
    unassigned <- info[!info$envelope_id %in% best$envelope_id, , drop = FALSE]
    sample_of <- stats::setNames(envelopes$sample_id, envelopes$envelope_id)
    if (nrow(unassigned) > 0L) {
      best <- dplyr::bind_rows(
        best,
        tibble::tibble(
          spectrum_id = unassigned$spectrum_id,
          sample_id = unname(sample_of[unassigned$envelope_id]),
          envelope_id = unassigned$envelope_id,
          species_id = NA_character_,
          species = NA_character_,
          species_family = NA_character_,
          modification = NA_character_,
          charge = unassigned$envelope_charge,
          mz_obs = unassigned$mono_mz,
          mz_theo = NA_real_,
          isotope_shift = NA_integer_,
          error_da = NA_real_,
          error_ppm = NA_real_,
          rank = NA_integer_,
          is_best = FALSE,
          n_candidates = 0L,
          margin_da = NA_real_,
          ambiguous = FALSE,
          mono_mz = unassigned$mono_mz,
          apex_mz = unassigned$apex_mz,
          intensity_sum = unassigned$intensity_sum,
          max_intensity = unassigned$max_intensity,
          n_isotopes = unassigned$n_isotopes,
          envelope_charge = unassigned$envelope_charge
        )
      )
    }
  }
  best <- dplyr::arrange(best, .data$spectrum_id, .data$species_id, abs(.data$error_ppm))
  # a species must not be counted twice in one spectrum when a ladder split
  best <- dplyr::mutate(
    dplyr::group_by(best, .data$spectrum_id, .data$species_id),
    is_primary = dplyr::row_number() == 1L,
    .after = "is_best"
  )
  best <- dplyr::ungroup(best)
  best$is_primary[is.na(best$species_id)] <- FALSE
  best <- dplyr::arrange(best, .data$spectrum_id, .data$mz_obs)
  attr(best, "match_window") <- attr(candidates, "match_window")
  best
}

#' Estimate the systematic mass offset of a data set
#'
#' Matches envelopes coarsely against the species table and reports the most
#' frequent offset per spectrum (the mode of the error distribution of the
#' strongest envelopes). A large offset - more than the intended ppm tolerance -
#' means the spectra need recalibration before strict assignment.
#'
#' @param envelopes An `ms_envelopes` object.
#' @param species A `species_table`.
#' @param match_window An `match_window` object; defaults to the mode of `envelopes`.
#' @param window_da Numeric, coarse search window.
#' @param top_n Integer, number of strongest envelopes per spectrum used for the
#'   estimate.
#' @param bin_da Numeric, bin width of the offset histogram.
#'
#' @return A tibble with one row per spectrum and the attribute `overall`.
#' @export
offset_from_species <- function(envelopes, species, match_window = NULL, window_da = 3,
                            top_n = 25L, bin_da = 0.02) {
  if (is.null(match_window)) match_window <- default_match_window(attr(envelopes, "mode") %||% "unknown")
  mzcol <- if (match_window$mode == "mono") "mz_mono" else "mz_avg"
  th <- sort(species[[mzcol]])
  split_idx <- split(seq_len(nrow(envelopes)), envelopes$spectrum_id)
  rows <- lapply(names(split_idx), function(id) {
    idx <- split_idx[[id]]
    sub <- envelopes[idx, , drop = FALSE]
    sub <- sub[order(sub$intensity_sum, decreasing = TRUE), , drop = FALSE]
    sub <- utils::head(sub, top_n)
    mono <- sub$mono_mz
    d <- vapply(mono, function(x) {
      j <- which.min(abs(th - x))
      if (length(j) == 0L || abs(th[j] - x) > window_da) NA_real_ else x - th[j]
    }, numeric(1))
    ok <- !is.na(d)
    if (!any(ok)) {
      return(tibble::tibble(
        spectrum_id = id, n_matches = 0L, offset_da = NA_real_,
        offset_mad = NA_real_, offset_ppm = NA_real_
      ))
    }
    d <- d[ok]
    mono <- mono[ok]
    w <- sub$intensity_sum[ok]
    bins <- round(d / bin_da) * bin_da
    score <- tapply(w, bins, sum)
    mode_bin <- as.numeric(names(score)[which.max(score)])
    in_bin <- abs(d - mode_bin) <= bin_da
    tibble::tibble(
      spectrum_id = id,
      n_matches = sum(in_bin),
      offset_da = stats::median(d[in_bin]),
      offset_mad = stats::mad(d[in_bin]),
      offset_ppm = stats::median(d[in_bin] / mono[in_bin]) * 1e6
    )
  })
  out <- dplyr::bind_rows(rows)
  attr(out, "overall") <- c(
    offset_da = stats::median(out$offset_da, na.rm = TRUE),
    offset_mad = stats::median(out$offset_mad, na.rm = TRUE)
  )
  out
}
