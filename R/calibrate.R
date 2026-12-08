# Calibration: external ------------------------------------------------------
#
# An external calibration transfers the mass axis of a calibrant spot to the
# sample spectra. It is only valid if the two share the same acquisition
# calibration, which cannot be assumed - so calibrate_external() ends with a
# transfer check: after applying the fit, the spiked standard should be back on
# its theoretical mass. If it is not, the calibrant and the samples were measured
# on different axes and the fit must not be used as the only calibration.

#' Estimate a calibrant's monoisotopic position from its isotope ladder
#'
#' The first detected peak of an envelope is not necessarily M+0, and its
#' position is noisy. Regressing all detected ladder peaks on their isotope index
#' gives both the M+0 position and the local isotope spacing with much better
#' precision.
#'
#' @param obs_mz Numeric vector of observed peak positions of one envelope.
#' @param m0 Numeric, expected monoisotopic m/z.
#' @param spacing Numeric, expected isotope spacing.
#' @param tol Numeric, tolerance for assigning a predicted ladder position.
#' @param max_k0 Integer, how many unobserved M+0 isotopes are allowed.
#' @param min_isotopes Integer, minimum ladder length.
#'
#' @return Named numeric vector with `k0`, `n`, `rmsd`, `m0_obs`, `spacing_obs`,
#'   or `NULL` if no ladder was found.
#' @export
ladder_offset <- function(obs_mz, m0, spacing = isotope_spacing(),
                               tol = 0.35, max_k0 = 5L, min_isotopes = 3L) {
  obs_mz <- sort(obs_mz)
  best <- NULL
  for (k0 in 0:max_k0) {
    pred <- m0 + (k0 + 0:9) * spacing
    idx <- vapply(pred, function(p) {
      j <- which.min(abs(obs_mz - p))
      if (length(j) && abs(obs_mz[j] - p) <= tol) j else NA_integer_
    }, integer(1))
    n <- 0L
    while (n < length(idx) && !is.na(idx[n + 1L])) n <- n + 1L
    if (n < min_isotopes) next
    obs <- obs_mz[idx[1:n]]
    rmsd <- sqrt(mean((obs - pred[1:n])^2))
    if (is.null(best) || rmsd < best$rmsd) {
      best <- list(k0 = k0, n = n, obs = obs, rmsd = rmsd)
    }
  }
  if (is.null(best)) return(NULL)
  fit <- stats::lm(best$obs ~ I(best$k0 + 0:(best$n - 1)))
  c(
    k0 = best$k0, n = best$n, rmsd = best$rmsd,
    m0_obs = unname(stats::coef(fit)[1]),
    spacing_obs = unname(stats::coef(fit)[2])
  )
}

#' Calibrate spectra externally on a calibrant spot
#'
#' Detects the calibrants in `calibration_spectra`, estimates each monoisotopic
#' position from its isotope ladder, fits `mz_theo ~ mz_obs` (linear or
#' quadratic) and applies the fit to `spectra`.
#'
#' The result carries `acquisition$calibration`, including the anchor table, the
#' fit coefficients and - when `spike_species` and `species` are supplied - the
#' **transfer check**: the offset of the spiked standard after calibration. A
#' large transfer offset means the calibrant spot and the samples do not share
#' the same mass axis; the fit then describes the calibrant, not the samples.
#'
#' @param spectra An `ms_spectra` object to calibrate.
#' @param calibration_spectra An `ms_spectra` object of the CAL spot(s).
#' @param calibrants Calibrant table, see [read_calibrants()].
#' @param degree `1` or `2`.
#' @param snr,half_window Peak-picking settings for the calibrant spectra.
#' @param tol_da Numeric, tolerance for the ladder assignment.
#' @param max_k0 Integer, unobserved M+0 positions allowed.
#' @param min_isotopes Integer, minimum ladder length per calibrant.
#' @param max_residual_da Numeric, anchors with a larger fit residual are
#'   rejected.
#' @param internal_standard Character, spiked species used for the transfer check.
#' @param species A `species_table` used to measure the internal_standard.
#' @param transfer_warn_ppm Numeric, warn when the transfer check exceeds this.
#'
#' @return An `ms_spectra` object with the calibrated mass axes.
#' @export
calibrate_external <- function(spectra, calibration_spectra,
                               calibrants = NULL, degree = 2L,
                               snr = 5, half_window = 10, tol_da = 0.35,
                               max_k0 = 5L, min_isotopes = 3L,
                               max_residual_da = 0.5, internal_standard = NULL,
                               species = NULL, transfer_warn_ppm = 100) {
  check_ms_spectra(spectra)
  check_ms_spectra(calibration_spectra)
  if (is.null(calibrants)) calibrants <- assaykit::read_calibrants()
  if (!all(c("name", "mono") %in% names(calibrants))) {
    rlang::abort("`calibrants` must contain `name` and `mono`.")
  }

  cpeaks <- pick_peaks(calibration_spectra, snr = snr, half_window = half_window)
  cenv <- find_envelopes(cpeaks)
  pd <- as.data.frame(cpeaks)
  ed <- as.data.frame(cenv)

  anchors <- list()
  for (i in seq_len(nrow(ed))) {
    k <- which.min(abs(calibrants$mono - ed$mono_mz[i]))
    if (abs(calibrants$mono[k] - ed$mono_mz[i]) > 6) next
    d <- pd[pd$spectrum_id == ed$spectrum_id[i] &
              pd$mz >= ed$mz_first[i] - 0.3 & pd$mz <= ed$mz_last[i] + 0.3, ]
    est <- ladder_offset(d$mz, calibrants$mono[k], tol = tol_da,
                              max_k0 = max_k0, min_isotopes = min_isotopes)
    if (is.null(est)) next
    anchors[[length(anchors) + 1L]] <- tibble::tibble(
      spectrum_id = ed$spectrum_id[i],
      calibrant = calibrants$name[k],
      mz_obs = est[["m0_obs"]],
      mz_theo = calibrants$mono[k],
      n_isotopes = est[["n"]],
      rmsd = est[["rmsd"]]
    )
  }
  anchors <- dplyr::bind_rows(anchors)
  if (nrow(anchors) < 3) {
    rlang::abort(sprintf(
      "Only %d calibrant anchor(s) found; at least 3 are needed for an external calibration.",
      nrow(anchors)
    ))
  }
  if (diff(range(anchors$mz_obs)) < 800) {
    rlang::abort("Calibrant anchors span less than 800 Da; the scale cannot be determined.")
  }

  deg <- if (degree == 2L && nrow(anchors) >= 5) 2L else 1L
  f <- if (deg == 2L) mz_theo ~ mz_obs + I(mz_obs^2) else mz_theo ~ mz_obs
  fit <- stats::lm(f, data = anchors)
  for (i in 1:2) {
    r <- stats::residuals(fit)
    keep <- abs(r) <= max(0.25, 3 * stats::mad(r))
    if (sum(keep) >= 3) fit <- stats::lm(f, data = anchors[keep, , drop = FALSE])
  }
  resid <- anchors$mz_theo - stats::predict(fit, newdata = anchors)
  anchors$residual_da <- resid
  if (max(abs(resid)) > max_residual_da) {
    rlang::warn(sprintf(
      "Largest calibrant residual is %.2f Da (> `max_residual_da`); the calibration is weak.",
      max(abs(resid))
    ))
  }

  specs <- sp_spectra(spectra)
  for (i in seq_along(specs)) {
    specs[[i]]@mass <- stats::predict(fit, data.frame(mz_obs = MALDIquant::mass(specs[[i]])))
  }
  names(specs) <- names(spectra)
  out <- replace_spectra(spectra, specs)
  out <- record_step(out, "calibrate_external",
                     list(degree = deg, n_anchors = nrow(anchors),
                          residual_sd = stats::sd(resid)), n_in = length(spectra))

  transfer <- NULL
  if (!is.null(internal_standard) && !is.null(species)) {
    transfer <- suspect_offset_safe(out, species, internal_standard)
    if (!is.null(transfer) && abs(transfer[["ppm"]]) > transfer_warn_ppm) {
      rlang::warn(sprintf(
        paste0("Transfer check: the internal_standard is %.0f ppm off after external calibration, so the ",
               "calibrant and the samples do not share the same mass axis."),
        transfer[["ppm"]]
      ))
    }
  }

  out$acquisition$calibration <- list(
    source = "external-calibrant",
    coefficients = stats::coef(fit),
    degree = deg,
    anchors = anchors,
    residual_sd = stats::sd(resid),
    residual_max = max(abs(resid)),
    transfer = transfer
  )
  out
}

#' Calibrate each spectrum on known internal anchors
#'
#' Generalises [calibrate_by_standard()] to two or more anchors per spectrum. One
#' anchor can only translate the axis; **two anchors at different masses also
#' correct the scale** of that spectrum. This is the per-spot correction that a
#' single internal standard cannot provide.
#'
#' @param spectra An `ms_spectra` object.
#' @param anchors Data frame with `spectrum_id`, `mz_obs` and `mz_theo`: the
#'   measured and theoretical mass of each anchor in each spectrum.
#' @param degree `1` (straight line, needs >= 2 anchors) or `2` (needs >= 3).
#' @param max_residual_da Numeric; spectra whose fit residual exceeds this keep
#'   their original axis.
#'
#' @return An `ms_spectra` object; the per-spectrum fits are stored in
#'   `acquisition$calibration`.
#' @noRd
calibrate_by_anchors <- function(spectra, anchors, degree = 1L, max_residual_da = 0.3) {
  check_ms_spectra(spectra)
  required <- c("spectrum_id", "mz_obs", "mz_theo")
  missing <- setdiff(required, names(anchors))
  if (length(missing) > 0) {
    rlang::abort(sprintf("`anchors` is missing column(s): %s.", paste(missing, collapse = ", ")))
  }
  specs <- sp_spectra(spectra)
  cal <- list()
  for (id in names(spectra)) {
    a <- anchors[anchors$spectrum_id == id, , drop = FALSE]
    if (nrow(a) == 0) next
    if (nrow(a) == 1) {
      shift <- a$mz_theo[1] - a$mz_obs[1]
      specs[[id]]@mass <- MALDIquant::mass(specs[[id]]) + shift
      cal[[id]] <- list(shift = shift, n_anchors = 1L)
      next
    }
    deg <- if (degree == 2L && nrow(a) >= 3) 2L else 1L
    f <- if (deg == 2L) mz_theo ~ mz_obs + I(mz_obs^2) else mz_theo ~ mz_obs
    fit <- stats::lm(f, data = a)
    if (max(abs(stats::residuals(fit))) > max_residual_da) {
      rlang::warn(sprintf("Anchor fit residual in %s exceeds `max_residual_da`; spectrum unchanged.", id))
      next
    }
    specs[[id]]@mass <- unname(stats::predict(fit, data.frame(mz_obs = MALDIquant::mass(specs[[id]]))))
    cal[[id]] <- list(coefficients = stats::coef(fit), degree = deg, n_anchors = nrow(a))
  }
  names(specs) <- names(spectra)
  out <- replace_spectra(spectra, specs)
  out$acquisition$calibration <- list(source = "internal-anchors", fits = cal)
  record_step(out, "calibrate_by_anchors",
              list(degree = degree, n_spectra_calibrated = length(cal)), n_in = length(spectra))
}

suspect_offset_safe <- function(spectra, species, internal_standard) {
  tryCatch({
    off <- standard_offset(spectra, species, internal_standard = internal_standard)
    c(ppm = stats::median(off$offset_ppm), da = stats::median(off$offset_da),
      n = nrow(off))
  }, error = function(e) NULL)
}
