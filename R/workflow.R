# Workflow: preprocessing and analysis ---------------------------------------


#' Measure the mass error of the spiked internal standard
#'
#' The internal standard has a known identity because it was added, so its
#' measured mass error is a real calibration measurement. Note what a single
#' anchor can and cannot do: it measures the offset **at one m/z**, it cannot
#' measure the scale of the mass axis. If the axis is compressed or stretched,
#' spectra calibrated only on the internal_standard will still be off by hundreds of ppm at
#' other masses.
#'
#' @param spectra An `ms_spectra` object, ideally smoothed and baseline-corrected.
#' @param species A `species_table`. Restrict it to the substrate of the sample
#'   (e.g. `species_in_range(st, ...)` or a single-substrate table) so that the
#'   internal_standard name is unique.
#' @param internal_standard Character, name of the spiked species (default `"Ab1_28"`).
#' @param match_window An `match_window` object; defaults to the mode of `spectra`.
#' @param window_da Numeric, how far the internal_standard may be from its expected position.
#' @param min_isotopes Integer, minimum envelope size. The default depends on
#'   the mode: `1` for linear data (an unresolved peak is one envelope) and `2`
#'   for reflector data (which rejects single noise peaks).
#' @param snr,half_window Peak-picking settings.
#'
#' @return A tibble with one row per spectrum: `expected`, `observed`,
#'   `offset_da`, `offset_ppm` and `n_isotopes`.
#' @export
standard_offset <- function(spectra, species, internal_standard, match_window = NULL,
                         window_da = 3, min_isotopes = NULL, snr = 3, half_window = 5) {
  check_ms_spectra(spectra)
  if (is.null(match_window)) match_window <- default_match_window(sp_mode(spectra))
  if (is.null(min_isotopes)) min_isotopes <- if (match_window$mode == "avg") 1L else 2L
  mzcol <- if (match_window$mode == "mono") "mz_mono" else "mz_avg"
  expected <- species[[mzcol]][species$species == internal_standard]
  if (length(expected) == 0L) {
    rlang::abort(sprintf("Species `%s` not found in the species table.", internal_standard))
  }
  if (length(expected) > 1L) expected <- expected[1]
  env <- find_envelopes(pick_peaks(spectra, snr = snr, half_window = half_window))
  split_idx <- split(seq_len(nrow(env)), env$spectrum_id)
  rows <- lapply(names(split_idx), function(id) {
    d <- env[split_idx[[id]], , drop = FALSE]
    d <- d[d$n_isotopes >= min_isotopes, , drop = FALSE]
    if (nrow(d) == 0) return(NULL)
    j <- which.min(abs(d$mono_mz - expected))
    if (abs(d$mono_mz[j] - expected) > window_da) return(NULL)
    tibble::tibble(
      spectrum_id = id,
      expected = expected,
      observed = d$mono_mz[j],
      offset_da = expected - d$mono_mz[j],
      offset_ppm = (expected - d$mono_mz[j]) / expected * 1e6,
      n_isotopes = d$n_isotopes[j]
    )
  })
  out <- dplyr::bind_rows(rows)
  if (nrow(out) == 0L) {
    rlang::abort(sprintf("internal_standard `%s` not found in any spectrum (window %g Da).", internal_standard, window_da))
  }
  out
}

#' Calibrate on the spiked internal standard
#'
#' Shifts every spectrum so that the internal_standard lands on its theoretical mass. This is
#' the only calibration that does not assume the identity of an endogenous
#' species, and it is the right first step for reflector data. It corrects the
#' offset, not the scale: check the residual error at other masses afterwards
#' (see [recalibrate_by_species()]).
#'
#' @param spectra An `ms_spectra` object.
#' @param species A `species_table`.
#' @param internal_standard Character, name of the spiked species.
#' @param ... Passed to [standard_offset()].
#'
#' @return An `ms_spectra` object with corrected mass axes; the measured offsets
#'   are stored in `acquisition$calibration`.
#' @export
calibrate_by_standard <- function(spectra, species, internal_standard, ...) {
  off <- standard_offset(spectra, species, internal_standard = internal_standard, ...)
  da <- stats::setNames(rep(0, length(spectra)), names(spectra))
  da[off$spectrum_id] <- off$offset_da
  sp <- shift_spectra(spectra, da, record = FALSE)
  sp$acquisition$calibration <- list(source = "internal_standard", internal_standard = internal_standard, offsets = off)
  record_step(sp, "calibrate_by_standard",
              list(internal_standard = internal_standard,
                   offsets = off$offset_da,
                   max_offset_da = max(abs(off$offset_da))), n_in = length(spectra))
}

#' Refine the mass calibration against putative species
#'
#' **This assumes the identity of endogenous species.** It is a consistency
#' refinement, not a calibration: an envelope becomes an anchor because it is
#' close to a species in the table, which is also the hypothesis being tested.
#' Use it only after a trustworthy calibration ([calibrate_by_standard()] or a
#' multi-point calibrant), and only when the sample biology makes the putative
#' species unambiguous. A wrong anchor set gives a wrong but self-consistent
#' answer.
#'
#' Reflector data is often offset by several hundred ppm because the acquisition
#' calibration is stale. The error is usually not constant: it grows with m/z, so
#' a single lock-mass shift cannot remove it and averaging uncorrected spots
#' smears the isotope pattern. This function fits the remaining mass error on the
#' anchor pairs:
#'
#' * `method = "linear"` fits `mz_theo ~ mz_obs`, `"quadratic"` adds a squared
#'   term (needed when the acquisition calibration curve bends over the observed
#'   range). A global model is fitted per pass; a spectrum with enough anchors
#'   gets its own fit, otherwise the global model plus a per-spectrum intercept
#'   is used.
#' * `method = "shift"` applies the most frequent constant offset per spectrum.
#'
#' Anchor pairs are restricted to real isotope ladders and to unique matches, and
#' outliers are removed before the fit is applied. Passes are repeated until the
#' largest residual is below `tolerance_da`.
#'
#' @param spectra An `ms_spectra` object, ideally already smoothed and
#'   baseline-corrected.
#' @param species A `species_table`.
#' @param match_window An `match_window` object; defaults to the mode of `spectra`.
#' @param method `"linear"`, `"quadratic"` or `"shift"`.
#' @param window_da Numeric, coarse search window for anchor pairs.
#' @param tolerance_da Numeric, stop when all anchors are within this residual.
#' @param max_iter Integer, maximum number of correction passes.
#' @param min_isotopes Integer, envelopes used as anchors must have at least this
#'   many isotope peaks (1 accepts single peaks; 2 is much more reliable).
#' @param snr,half_window Peak-picking settings used to find the anchors.
#'
#' @return An `ms_spectra` object with corrected mass axes. The applied
#'   corrections are stored in `acquisition$calibration` (with
#'   `source = "species-refinement"`) and `acquisition$calibration_history`.
#' @export
recalibrate_by_species <- function(spectra, species, match_window = NULL,
                             method = c("linear", "quadratic", "shift"),
                             window_da = 4, tolerance_da = 0.05, max_iter = 3L,
                             min_isotopes = 2L, snr = 3, half_window = 5) {
  check_ms_spectra(spectra)
  method <- match.arg(method)
  degree <- if (method == "quadratic") 2L else 1L
  if (is.null(match_window)) match_window <- default_match_window(sp_mode(spectra))
  sp <- spectra
  history <- list()
  for (iter in seq_len(max_iter)) {
    peaks <- pick_peaks(sp, snr = snr, half_window = half_window)
    env <- find_envelopes(peaks)
    # after the first pass the data are close to calibrated, so a wide window
    # would only re-admit wrong anchors
    win <- if (iter == 1L) window_da else min(window_da, 0.5)
    pairs <- anchor_pairs(env, species, match_window = match_window, window_da = win,
                          min_isotopes = min_isotopes)
    if (nrow(pairs) < 2L) {
      rlang::warn("Not enough anchor pairs for recalibration; spectra left unchanged.")
      break
    }
    if (method %in% c("linear", "quadratic")) {
      fitted <- robust_mass_fit(pairs, degree = degree)
      if (is.null(fitted)) {
        rlang::warn("Anchor pairs do not span a usable mass range; spectra left unchanged.")
        break
      }
      global_fit <- fitted$fit
      inlier <- fitted$inlier
      fits <- stats::setNames(vector("list", length(sp)), names(sp))
      intercepts <- stats::setNames(rep(0, length(sp)), names(sp))
      applied <- stats::setNames(rep(0, length(sp)), names(sp))
      for (id in names(sp)) {
        idx <- which(inlier & pairs$spectrum_id == id)
        own <- NULL
        min_own <- if (degree == 2L) 5L else 3L
        if (length(idx) >= min_own && diff(range(pairs$mz_obs[idx])) > 500) {
          cand <- mass_model_fit(pairs[idx, , drop = FALSE], degree)
          if (!is.null(cand) &&
              max(abs(stats::predict(cand, pairs[idx, , drop = FALSE]) -
                        pairs$mz_theo[idx])) < 0.2) {
            own <- cand
          }
        }
        if (is.null(own)) {
          fits[[id]] <- global_fit
          intercepts[[id]] <- stats::median(fitted$residuals[idx])
          if (!is.finite(intercepts[[id]])) intercepts[[id]] <- 0
        } else {
          fits[[id]] <- own
        }
        if (length(idx) > 0) {
          applied[[id]] <- stats::median(pairs$mz_theo[idx] - pairs$mz_obs[idx])
        }
      }
      intercepts <- pmax(pmin(intercepts, 1), -1)
      if (max(abs(applied)) <= tolerance_da) {
        history[[iter]] <- list(pairs = pairs, max_applied_da = max(abs(applied)),
                                per_spectrum_intercept = intercepts)
        break
      }
      spectra_new <- lapply(seq_along(sp), function(i) {
        s <- sp_spectra(sp)[[i]]
        id <- names(sp)[i]
        new_mass <- stats::predict(fits[[id]], data.frame(mz_obs = MALDIquant::mass(s))) +
          intercepts[[id]]
        if (!all(is.finite(new_mass))) return(s)
        s@mass <- new_mass
        s
      })
      names(spectra_new) <- names(sp)
      history[[iter]] <- list(pairs = pairs, max_applied_da = max(abs(applied)),
                              per_spectrum_intercept = intercepts,
                              global_coefficients = stats::coef(global_fit))
    } else {
      offsets <- offset_from_species(env, species, match_window = match_window, window_da = window_da)
      da <- offsets$offset_da[match(names(sp), offsets$spectrum_id)]
      da[is.na(da)] <- 0
      history[[iter]] <- list(offset = stats::setNames(da, names(sp)))
      if (max(abs(da)) <= tolerance_da) break
      sp <- shift_spectra(sp, stats::setNames(da, names(sp)), record = FALSE)
      sp <- record_step(sp, "recalibrate_by_species",
                        list(method = method, iteration = iter), n_in = length(spectra))
      next
    }
    sp <- replace_spectra(sp, spectra_new)
    sp <- record_step(sp, "recalibrate_by_species",
                      list(method = method, iteration = iter,
                           max_applied_da = max(abs(applied))), n_in = length(spectra))
  }
  if (length(history) > 0L) {
    sp$acquisition$calibration <- history[[length(history)]]
    sp$acquisition$calibration$source <- "species-refinement"
  }
  sp$acquisition$calibration_history <- history
  sp
}

#' Confident observed/theoretical anchor pairs
#' @noRd
anchor_pairs <- function(envelopes, species, match_window, window_da = 4, min_isotopes = 2L) {
  mzcol <- if (match_window$mode == "mono") "mz_mono" else "mz_avg"
  th <- species[[mzcol]]
  ok_env <- envelopes$n_isotopes >= max(1L, min_isotopes)
  env <- envelopes[ok_env, , drop = FALSE]
  if (nrow(env) == 0L) {
    return(tibble::tibble(spectrum_id = character(), mz_obs = numeric(), mz_theo = numeric()))
  }
  rows <- lapply(seq_len(nrow(env)), function(i) {
    d <- abs(th - env$mono_mz[i])
    o <- order(d)
    if (d[o[1]] > window_da) return(NULL)
    # reject matches that are not unique within 0.3 Da
    if (length(o) > 1 && (d[o[2]] - d[o[1]]) < 0.3) return(NULL)
    tibble::tibble(
      spectrum_id = env$spectrum_id[i],
      mz_obs = env$mono_mz[i],
      mz_theo = th[o[1]]
    )
  })
  dplyr::bind_rows(rows)
}

#' Fit a mass model of degree 1 or 2
#' @noRd
mass_model_fit <- function(pairs, degree = 1L) {
  if (nrow(pairs) < (degree + 2L)) return(NULL)
  f <- stats::as.formula(if (degree == 2L) {
    mz_theo ~ mz_obs + I(mz_obs^2)
  } else {
    mz_theo ~ mz_obs
  })
  fit <- stats::lm(f, data = pairs)
  if (!all(is.finite(stats::coef(fit)))) return(NULL)
  fit
}

#' Robust mass fit with sigma clipping
#'
#' Returns the fit together with residuals for *all* pairs and an `inlier`
#' mask, so callers can align them with the input rows after outliers were
#' removed from the fit.
#' @noRd
robust_mass_fit <- function(pairs, degree = 1L, clip_da = 0.3, max_iter = 2L) {
  if (nrow(pairs) < (degree + 2L) || diff(range(pairs$mz_obs)) < 100) return(NULL)
  keep <- rep(TRUE, nrow(pairs))
  fit <- mass_model_fit(pairs, degree)
  if (is.null(fit)) return(NULL)
  for (i in seq_len(max_iter)) {
    r <- pairs$mz_theo - stats::predict(fit, newdata = pairs)
    thr <- max(clip_da, 3 * stats::mad(r[keep], na.rm = TRUE))
    keep <- is.finite(r) & abs(r) <= thr
    fit <- mass_model_fit(pairs[keep, , drop = FALSE], degree)
    if (is.null(fit)) return(NULL)
  }
  residuals_all <- pairs$mz_theo - stats::predict(fit, newdata = pairs)
  list(fit = fit, residuals = residuals_all, inlier = keep)
}

# Resolve a internal_standard name or mass to a species-table entry
# @noRd
resolve_spike <- function(internal_standard, species, mode) {
  if (is.null(internal_standard)) return(list(species = species, internal_standard = NULL))
  if (is.numeric(internal_standard)) {
    if (length(internal_standard) != 1L) rlang::abort("`internal_standard` must be a single number.")
    nm <- "internal_standard"
    if (nm %in% species$species) {
      rlang::abort("`internal_standard` is already in the species table.")
    }
    species <- add_standard(species, name = nm,
      mz_mono = if (identical(mode, "reflector")) as.numeric(internal_standard) else NA_real_,
      mz_avg = if (identical(mode, "linear")) as.numeric(internal_standard) else NA_real_)
    return(list(species = species, internal_standard = nm))
  }
  if (!is.character(internal_standard) || length(internal_standard) != 1L) {
    rlang::abort("`internal_standard` must be a species name or a number.")
  }
  hit <- which(species$species == internal_standard)
  if (length(hit) == 0L) {
    rlang::abort(sprintf("`%s` is not in the species table; use add_standard() or give a number.", internal_standard))
  }
  col <- if (identical(mode, "linear")) "mz_avg" else "mz_mono"
  if (is.na(species[[col]][hit[1]])) {
    rlang::abort(sprintf("`%s` has no %s mass for %s data.", internal_standard, col, mode))
  }
  list(species = species, internal_standard = internal_standard)
}

#' Preprocess spectra
#'
#' The standard processing chain: smoothing, baseline, internal_standard calibration,
#' normalisation, averaging/pooling and rescaling. Every step can be skipped by
#' passing `NULL` (or `"none"` for the method arguments).
#'
#' @param spectra An `ms_spectra` object.
#' @param species Optional `species_table`, required when `internal_standard` is given.
#' @param smooth_method Smoothing method, or `NULL` to skip.
#' @param smooth_half_window Smoothing half window.
#' @param baseline_method Baseline method, or `NULL` to skip.
#' @param internal_standard Internal standard name (looked up in `species`) or numeric m/z,
#'   or `NULL` to skip internal_standard calibration.
#' @param normalize_method `"is"`, `"tic"` or `"none"`.
#' @param normalize_target Target m/z; when `NULL` and `internal_standard` is a species name,
#'   the internal_standard mass for the acquisition mode is used.
#' @param normalize_tolerance Matching tolerance for the target.
#' @param normalize_by `"apex"` or `"envelope"`.
#' @param average_by Sample-table column to average/pool by, or `NULL`.
#' @param intensity_scale Numeric rescale factor, or `NULL`.
#' @param verbose Logical, print one progress line per step.
#'
#' @return An `ms_spectra` object.
#' @export
process_spectra <- function(spectra, species = NULL,
                            smooth_method = "SavitzkyGolay",
                            smooth_half_window = 5,
                            baseline_method = "TopHat",
                            internal_standard = NULL,
                            normalize_method = c("internal_standard", "is", "tic", "none"),
                            normalize_target = NULL,
                            normalize_tolerance = 2,
                            normalize_by = c("apex", "envelope"),
                            average_by = "sample_id",
                            intensity_scale = NULL,
                            verbose = FALSE) {
  say <- function(...) if (verbose) message(format(Sys.time(), "[%H:%M:%S] "), ...)
  check_ms_spectra(spectra)
  normalize_method <- match.arg(normalize_method)
  if (identical(normalize_method, "is")) normalize_method <- "internal_standard"
  normalize_by <- match.arg(normalize_by)
  resolved <- resolve_spike(internal_standard, species, sp_mode(spectra))
  species <- resolved$species
  internal_standard <- resolved$internal_standard
  sp <- spectra
  if (!is.null(smooth_method)) {
    say("smoothing")
    sp <- smooth_spectra(sp, method = smooth_method, half_window = smooth_half_window)
  }
  if (!is.null(baseline_method)) {
    say("baseline")
    sp <- baseline_spectra(sp, method = baseline_method)
  }
  if (!is.null(internal_standard)) {
    if (is.null(species)) {
      rlang::abort("`species` is required when `internal_standard` is given.")
    }
    say("internal_standard calibration")
    sp <- calibrate_by_standard(sp, species, internal_standard = internal_standard)
  }
  if (normalize_method != "none") {
    if (normalize_method == "internal_standard" && is.null(normalize_target) &&
        !is.null(internal_standard) && !is.null(species) && is.character(internal_standard)) {
      col <- if (identical(sp_mode(sp), "linear")) "mz_avg" else "mz_mono"
      hit <- which(species$species == internal_standard)
      if (length(hit) > 0L) normalize_target <- species[[col]][hit[1]]
    }
    say("normalising")
    sp <- normalize_spectra(sp, method = normalize_method,
                            target = normalize_target,
                            tolerance = normalize_tolerance,
                            by = normalize_by)
  }
  if (!is.null(average_by)) {
    say("averaging by ", average_by)
    sp <- average_spots(sp, by = average_by)
  }
  if (!is.null(intensity_scale) && intensity_scale != 1) {
    say("rescaling to ", intensity_scale)
    sp <- rescale_spectra(sp, intensity_scale)
  }
  say("done")
  sp
}

#' Analyse spectra
#'
#' Peaks, isotope envelopes, matching against a species table, assignment,
#' relative profile and QC. The sample table must carry a `substrate` column
#' (see [add_sample_info()]); the run must contain exactly one substrate.
#'
#' @param spectra An `ms_spectra` object, preprocessed.
#' @param species A `species_table`.
#' @param snr,half_window Peak picking settings.
#' @param max_charge Maximum charge considered for envelopes.
#' @param match_window Optional `match_window`; `NULL` derives it from the mode.
#' @param intensity `"envelope"` or `"apex"`.
#' @param internal_standard Internal standard species name, or `NULL`.
#' @param exclude Species left out of the relative profile. Defaults to `internal_standard`.
#' @param min_relative Minimum intensity relative to the internal_standard, or `NULL`.
#' @param species_families Optional character vector of families to profile.
#' @param is_concentration Optional spiked concentration, recorded in the MSD
#'   notes only.
#' @param verbose Logical, print one progress line per step.
#'
#' @return An object of class `assay_result`.
#' @export
analyse_spectra <- function(spectra, species,
                            snr = 3, half_window = 5, max_charge = 2L,
                            match_window = NULL,
                            intensity = c("envelope", "apex"),
                            internal_standard = NULL, exclude = internal_standard, min_relative = NULL,
                            species_families = NULL,
                            is_concentration = NULL,
                            verbose = FALSE) {
  say <- function(...) if (verbose) message(format(Sys.time(), "[%H:%M:%S] "), ...)
  check_ms_spectra(spectra)
  if (!inherits(species, "species_table")) rlang::abort("`species` must be a species_table.")
  intensity <- match.arg(intensity)
  resolved <- resolve_spike(internal_standard, species, sp_mode(spectra))
  species <- resolved$species
  internal_standard <- resolved$internal_standard

  smp <- sp_samples(spectra)
  if (!"substrate" %in% names(smp)) {
    rlang::abort("Samples carry no `substrate` column. Add it with `add_sample_info()`.")
  }
  if (anyNA(smp$substrate)) {
    rlang::abort("`substrate` is missing for some spectra.")
  }
  known <- setdiff(unique(species$substrate), "standard")
  if (length(known) > 1L) {
    rlang::abort(sprintf(
      "The species table spans several substrates (%s); split the run per substrate.",
      paste(known, collapse = ", ")))
  }
  bad <- setdiff(unique(smp$substrate), known)
  if (length(bad) > 0L) {
    rlang::abort(sprintf(
      "Samples use substrate(s) %s, but the species table describes %s.",
      paste(bad, collapse = ", "), paste(known, collapse = ", ")))
  }

  sp <- spectra
  say("peak picking")
  peaks <- pick_peaks(sp, snr = snr, half_window = half_window)
  say("envelopes")
  envelopes <- find_envelopes(peaks, max_charge = max_charge)
  match_window <- match_window %||% default_match_window(sp_mode(sp))
  say("matching")
  candidates <- match_species(envelopes, species, match_window = match_window)
  assignments <- assign_best(candidates, envelopes)
  say("profile")
  profile <- tryCatch(
    profile_species(assignments, species_families = species_families,
                    intensity = intensity, exclude = exclude,
                    internal_standard = internal_standard, min_relative = min_relative),
    error = function(e) {
      rlang::inform(sprintf("no quantifiable species: %s", conditionMessage(e)))
      NULL
    }
  )
  say("QC")
  qc_target <- NULL
  if (!is.null(internal_standard) && is.character(internal_standard)) {
    col <- if (identical(sp_mode(sp), "linear")) "mz_avg" else "mz_mono"
    hit <- which(species$species == internal_standard)
    if (length(hit) > 0L) qc_target <- species[[col]][hit[1]]
  }
  qc <- qc_summary(sp, peaks, envelopes, target = qc_target)
  if (!is.null(profile)) assignments <- label_assignments(assignments, profile)
  sp <- record_step(sp, "analyse_spectra",
                    list(snr = snr, half_window = half_window,
                         max_charge = max_charge,
                         match_window = paste(format(match_window), collapse = " "),
                         internal_standard = internal_standard, exclude = exclude,
                         min_relative = min_relative,
                         species_families = species_families),
                    n_in = length(sp))
  structure(
    list(
      spectra = sp, peaks = peaks, envelopes = envelopes, candidates = candidates,
      assignments = assignments, profile = profile, qc = qc,
      library = species, internal_standard = internal_standard, is_concentration = is_concentration,
      match_window = match_window
    ),
    class = "assay_result"
  )
}

#' @export
print.assay_result <- function(x, ...) {
  cat(sprintf(
    "<assay_result> mode %s | %d spectrum/spectra | %d peaks | %d envelopes | %d assigned (%.0f%%) | %d ambiguous\n",
    sp_mode(x$spectra), length(x$spectra), nrow(x$peaks), nrow(x$envelopes),
    sum(!is.na(x$assignments$species_id)),
    100 * mean(!is.na(x$assignments$species_id)),
    sum(x$assignments$ambiguous, na.rm = TRUE)
  ))
  cat("accuracy:", format(x$match_window), "\n")
  invisible(x)
}

#' @export
format.match_window <- function(x, ...) {
  tol <- if (is.null(x$da)) sprintf("%g ppm", x$ppm) else sprintf("%g Da", x$da)
  sprintf("%s, %s masses", tol, x$mode)
}

#' Write the results of a run
#'
#' @param result An `assay_result`.
#' @param dir Character, output directory.
#' @param prefix Character, file name prefix.
#'
#' @return Invisibly, a tibble of written files.
#' @export
write_assay <- function(result, dir, prefix = "") {
  if (!inherits(result, "assay_result")) rlang::abort("`result` must be an assay_result.")
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  msd <- write_msd(
    result$spectra, dir = dir, peaks = result$peaks,
    assignments = result$assignments, prefix = prefix,
    internal_standard = result$internal_standard,
    is_concentration = result$is_concentration,
    species = result$library,
    envelopes = result$envelopes
  )
  tfile <- function(x) {
    sep <- if (nzchar(prefix) && !grepl("_$", prefix)) "_" else ""
    file.path(dir, paste0(prefix, sep, x, ".tsv"))
  }
  tsv <- c(
    assignments = write_tsv(result$assignments, tfile("assignments")),
    candidates = write_tsv(result$candidates, tfile("candidates")),
    profile = if (!is.null(result$profile)) {
      write_tsv(result$profile, tfile("quantification"))
    } else {
      NA_character_
    },
    qc = write_tsv(result$qc, tfile("qc"))
  )
  invisible(list(msd = msd, tables = tsv))
}
