# Spectra layer: preprocessing verbs -----------------------------------------
#
# Every verb takes an ms_spectra object, returns an ms_spectra object and
# appends exactly one provenance record. Verbs never reorder, rename or drop
# spectra silently: the sample table and the spectrum list stay in lockstep.

#' Smooth spectra
#'
#' @param x An `ms_spectra` object.
#' @param method Smoothing method, see `MALDIquant::smoothIntensity()`.
#' @param half_window Integer half window size.
#'
#' @return An `ms_spectra` object.
#' @export
smooth_spectra <- function(x, method = "SavitzkyGolay", half_window = 5) {
  check_ms_spectra(x)
  n_in <- length(x)
  spectra <- MALDIquant::smoothIntensity(sp_spectra(x), method = method,
                                         halfWindowSize = half_window)
  names(spectra) <- names(x)
  out <- replace_spectra(x, spectra)
  record_step(out, "smooth_spectra", list(method = method, half_window = half_window), n_in)
}

#' Remove the baseline
#'
#' @param x An `ms_spectra` object.
#' @param method Baseline method, see `MALDIquant::removeBaseline()`.
#' @param ... Passed on to `MALDIquant::removeBaseline()`.
#'
#' @return An `ms_spectra` object.
#' @export
baseline_spectra <- function(x, method = "TopHat", ...) {
  check_ms_spectra(x)
  n_in <- length(x)
  spectra <- MALDIquant::removeBaseline(sp_spectra(x), method = method, ...)
  names(spectra) <- names(x)
  out <- replace_spectra(x, spectra)
  record_step(out, "baseline_spectra", list(method = method), n_in)
}

#' Trim the mass range
#'
#' @param x An `ms_spectra` object.
#' @param mz_range Numeric vector of length two.
#'
#' @return An `ms_spectra` object.
#' @export
trim_spectra <- function(x, mz_range) {
  check_ms_spectra(x)
  if (length(mz_range) != 2 || mz_range[1] >= mz_range[2]) {
    rlang::abort("`mz_range` must be a numeric vector of length two, low < high.")
  }
  n_in <- length(x)
  spectra <- MALDIquant::trim(sp_spectra(x), range = mz_range)
  names(spectra) <- names(x)
  out <- replace_spectra(x, spectra)
  record_step(out, "trim_spectra", list(mz_range = mz_range), n_in)
}

#' Normalize spectra
#'
#' @param x An `ms_spectra` object.
#' @param method `"tic"`, `"max"`, `"is"` (internal standard) or `"none"`.
#' @param target Numeric m/z of the internal standard, required for `"is"`.
#' @param tolerance Numeric tolerance for finding the internal standard.
#' @param tol_ppm Logical, interpret `tolerance` as ppm.
#' @param on_missing `"drop"` (remove spectra without an internal standard) or
#'   `"keep"` (leave them unscaled).
#' @param by `"apex"` (single peak) or `"envelope"` (summed isotope envelope) as
#'   the intensity measure.
#'
#' @return An `ms_spectra` object.
#' @export
normalize_spectra <- function(x, method = c("tic", "max", "internal_standard", "is", "none"),
                              target = NULL, tolerance = 0.5, tol_ppm = FALSE,
                              on_missing = c("drop", "keep"),
                              by = c("apex", "envelope")) {
  check_ms_spectra(x)
  method <- match.arg(method)
  if (identical(method, "is")) method <- "internal_standard"
  on_missing <- match.arg(on_missing)
  by <- match.arg(by)
  n_in <- length(x)
  spectra <- sp_spectra(x)

  if (method == "none") {
    return(record_step(x, "normalize_spectra", list(method = method), n_in))
  }

  if (method == "internal_standard") {
    if (is.null(target)) rlang::abort("`target` is required for method = \"internal_standard\".")
    tol <- if (tol_ppm) target * tolerance * 1e-6 else tolerance
    if (by == "apex") {
      factors <- vapply(spectra, function(s) {
        peaks <- MALDIquant::detectPeaks(s, method = "SuperSmoother", SNR = 3)
        if (length(peaks) == 0) return(NA_real_)
        m <- MALDIquant::mass(peaks)
        hit <- which.min(abs(m - target))
        if (abs(m[hit] - target) > tol) NA_real_ else MALDIquant::intensity(peaks)[hit]
      }, numeric(1))
    } else {
      hw <- if (identical(sp_mode(x), "linear")) 5 else 12
      env <- find_envelopes(pick_peaks(x, snr = 3, half_window = hw))
      factors <- vapply(names(x), function(id) {
        e <- env[env$spectrum_id == id, ]
        if (nrow(e) == 0) return(NA_real_)
        hit <- which.min(abs(e$mono_mz - target))
        if (abs(e$mono_mz[hit] - target) > tol) NA_real_ else e$intensity_sum[hit]
      }, numeric(1))
    }
    if (all(is.na(factors))) {
      rlang::abort(sprintf("Internal standard %.4f not found in any spectrum.", target))
    }
    missing <- is.na(factors)
    if (any(missing)) {
      msg <- sprintf(
        "Internal standard %.4f not found in %d spectrum/spectra: %s",
        target, sum(missing), paste(names(x)[missing], collapse = ", ")
      )
      if (on_missing == "drop") {
        rlang::warn(paste(msg, "- dropped."))
      } else {
        rlang::warn(paste(msg, "- kept unscaled."))
        factors[missing] <- 1
      }
    }
    spectra <- lapply(seq_along(spectra), function(i) {
      s <- spectra[[i]]
      s@intensity <- MALDIquant::intensity(s) / factors[i]
      s
    })
    names(spectra) <- names(x)
    if (on_missing == "drop" && any(missing)) {
      x <- x[!missing]
      spectra <- spectra[!missing]
    }
    out <- replace_spectra(x, spectra)
    return(record_step(out, "normalize_spectra",
                       list(method = method, target = target, tolerance = tolerance,
                            tol_ppm = tol_ppm, on_missing = on_missing, by = by), n_in))
  }

  spectra <- MALDIquant::calibrateIntensity(
    spectra,
    method = if (method == "tic") "TIC" else "max"
  )
  names(spectra) <- names(x)
  out <- replace_spectra(x, spectra)
  record_step(out, "normalize_spectra", list(method = method), n_in)
}

#' Shift the mass axis by a constant offset
#'
#' A constant shift is the first-order correction for linear data and for
#' reflector data that is systematically offset. For a proper recalibration use
#' [recalibrate_spectra()].
#'
#' @param x An `ms_spectra` object.
#' @param da Numeric, the shift in Dalton. Either a single value or a vector
#'   named by `spectrum_id`.
#' @param record Logical, add the step to the provenance (default `TRUE`). Set to
#'   `FALSE` when the shift is an implementation detail of a calibration, so the
#'   provenance records the intent rather than the internal call.
#'
#' @return An `ms_spectra` object.
#' @export
shift_spectra <- function(x, da, record = TRUE) {
  check_ms_spectra(x)
  n_in <- length(x)
  ids <- names(x)
  if (length(da) == 1 && is.null(names(da))) da <- stats::setNames(rep(da, length(ids)), ids)
  if (!all(ids %in% names(da))) {
    rlang::abort("`da` must be a single value or a vector named by spectrum_id covering all spectra.")
  }
  spectra <- sp_spectra(x)
  for (i in seq_along(spectra)) {
    spectra[[i]]@mass <- MALDIquant::mass(spectra[[i]]) + da[[ids[i]]]
  }
  out <- replace_spectra(x, spectra)
  if (!record) return(out)
  record_step(out, "shift_spectra", list(da = da), n_in)
}

#' Recalibrate spectra against anchor masses
#'
#' Fits a linear or quadratic mass correction per spectrum using observed peaks
#' close to known anchor masses. This is the recommended replacement for a
#' single lock-mass shift, especially for reflector data.
#'
#' @param x An `ms_spectra` object.
#' @param anchors Numeric vector of anchor m/z values.
#' @param method `"linear"` or `"quadratic"`.
#' @param tolerance_da Numeric, how far an anchor may be from the observed peak.
#' @param snr Numeric, peak-picking SNR for finding the anchors.
#' @param min_anchors Integer, spectra with fewer matches are left unchanged.
#' @param max_residual_da Numeric, fits with a larger maximum residual are
#'   rejected and the spectrum is left unchanged.
#'
#' @return An `ms_spectra` object; the fitted coefficients and residuals are
#'   stored in `acquisition$calibration`.
#' @export
recalibrate_spectra <- function(x, anchors, method = c("linear", "quadratic"),
                                tolerance_da = 2, snr = 3, min_anchors = 3,
                                max_residual_da = 1) {
  if (is.data.frame(anchors)) {
    deg <- if (identical(method, "quadratic")) 2L else 1L
    return(calibrate_by_anchors(x, anchors, degree = deg,
                                max_residual_da = max_residual_da))
  }
  check_ms_spectra(x)
  method <- match.arg(method)
  n_in <- length(x)
  spectra <- sp_spectra(x)
  ids <- names(x)
  cal <- list()
  for (i in seq_along(spectra)) {
    s <- spectra[[i]]
    obs <- MALDIquant::mass(MALDIquant::detectPeaks(s, method = "SuperSmoother", SNR = snr))
    if (length(obs) == 0) next
    idx <- vapply(anchors, function(a) {
      j <- which.min(abs(obs - a))
      if (length(j) == 0 || abs(obs[j] - a) > tolerance_da) NA_integer_ else j
    }, integer(1))
    ok <- !is.na(idx)
    use <- if (method == "quadratic" && sum(ok) >= 4) ok else ok
    obs_use <- obs[idx[use]]
    anchor_use <- anchors[use]
    if (length(obs_use) < min_anchors) {
      rlang::warn(sprintf(
        "Only %d anchor(s) matched in %s; spectrum left unchanged.",
        length(obs_use), ids[i]
      ))
      next
    }
    fit <- if (method == "quadratic" && length(obs_use) >= 4) {
      stats::lm(anchor_use ~ obs_use + I(obs_use^2))
    } else {
      stats::lm(anchor_use ~ obs_use)
    }
    resid <- max(abs(stats::residuals(fit)))
    if (resid > max_residual_da) {
      rlang::warn(sprintf(
        "Calibration residual %.3f Da in %s exceeds `max_residual_da`; spectrum left unchanged.",
        resid, ids[i]
      ))
      next
    }
    new_mass <- stats::predict(fit, newdata = data.frame(obs_use = MALDIquant::mass(s)))
    s@mass <- new_mass
    spectra[[i]] <- s
    cal[[ids[i]]] <- list(
      coefficients = stats::coef(fit),
      n_anchors = length(obs_use),
      max_residual_da = resid
    )
  }
  out <- replace_spectra(x, spectra)
  out <- record_step(out, "recalibrate_spectra",
                     list(anchors = anchors, method = method, tolerance_da = tolerance_da,
                          n_calibrated = length(cal)), n_in)
  out$acquisition$calibration <- cal
  out
}


#' Subset spectra
#'
#' @param x An `ms_spectra` object.
#' @param sample Character vector of `sample_id` values to keep.
#' @param spectrum Character vector of `spectrum_id` values to keep.
#'
#' @return An `ms_spectra` object.
#' @export
subset_spectra <- function(x, sample = NULL, spectrum = NULL) {
  check_ms_spectra(x)
  samples <- sp_samples(x)
  keep <- rep(TRUE, nrow(samples))
  if (!is.null(sample)) keep <- keep & samples$sample_id %in% sample
  if (!is.null(spectrum)) keep <- keep & samples$spectrum_id %in% spectrum
  if (!any(keep)) rlang::abort("Selection is empty.")
  x[keep]
}

# helpers -------------------------------------------------------------------

#' @noRd
check_ms_spectra <- function(x, arg = "x") {
  if (!inherits(x, "ms_spectra")) {
    rlang::abort(sprintf("`%s` must be an ms_spectra object; see read_bruker().", arg))
  }
  invisible(x)
}

#' Rescale intensities by a constant factor
#'
#' A linear rescaling of the intensity axis. Useful to bring intensities into a
#' range that is readable in other software: after normalisation to the internal
#' standard (IS = 1) every product is below 1 and is displayed as 0 in tables
#' that print integers. Rescaling to `factor` makes the IS equal to `factor`.
#' Relative intensities and percentages are unchanged.
#'
#' @param x An `ms_spectra` object.
#' @param factor Numeric, positive multiplier (default 1).
#'
#' @return An `ms_spectra` object with scaled intensities; the step is recorded
#'   in the provenance.
#' @export
rescale_spectra <- function(x, factor = 1) {
  check_ms_spectra(x)
  if (!is.numeric(factor) || length(factor) != 1L || is.na(factor) || factor <= 0) {
    rlang::abort("`factor` must be a single positive number.")
  }
  n_in <- length(x)
  spectra <- sp_spectra(x)
  for (i in seq_along(spectra)) {
    spectra[[i]]@intensity <- MALDIquant::intensity(spectra[[i]]) * factor
  }
  out <- replace_spectra(x, spectra)
  record_step(out, "rescale_spectra", list(factor = factor), n_in)
}

#' @noRd
replace_spectra <- function(x, spectra) {
  new_ms_spectra(
    spectra = spectra,
    samples = sp_samples(x),
    mode = sp_mode(x),
    acquisition = sp_acquisition(x),
    provenance = x$provenance
  )
}
