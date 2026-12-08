#' Signal-to-noise at target masses
#'
#' Reports the nearest peak to each target mass in every spectrum, together with
#' its distance and S/N. Use it to answer "is this species absent, or just below
#' the detection threshold?".
#'
#' @param spectra An `ms_spectra` object.
#' @param mz Numeric vector of target masses.
#' @param window Numeric, how far a peak may be from the target (Da).
#' @param snr Numeric, peak-picking S/N threshold used to build the peak list.
#'
#' @return A tibble with `spectrum_id`, `sample_id`, `target`, `observed`,
#'   `delta`, `intensity` and `snr` (all `NA` when nothing is inside `window`).
#' @export
snr_at <- function(spectra, mz, window = 2, snr = 1) {
  check_ms_spectra(spectra)
  peaks <- pick_peaks(spectra, snr = snr)
  smp <- sp_samples(spectra)
  if (nrow(peaks) == 0L) {
    return(tibble::tibble(
      spectrum_id = character(), sample_id = character(), target = numeric(),
      observed = numeric(), delta = numeric(), intensity = numeric(), snr = numeric()
    ))
  }
  by_spec <- split(peaks, peaks$spectrum_id)

  out <- lapply(mz, function(target) {
    rows <- lapply(by_spec, function(d) {
      j <- which.min(abs(d$mz - target))
      inside <- nrow(d) > 0 && abs(d$mz[j] - target) <= window
      tibble::tibble(
        spectrum_id = d$spectrum_id[1],
        target = target,
        observed = if (inside) d$mz[j] else NA_real_,
        delta = if (inside) d$mz[j] - target else NA_real_,
        intensity = if (inside) d$intensity[j] else NA_real_,
        snr = if (inside) d$snr[j] else NA_real_
      )
    })
    dplyr::bind_rows(rows)
  })
  out <- dplyr::bind_rows(out)
  out$sample_id <- smp$sample_id[match(out$spectrum_id, smp$spectrum_id)]
  dplyr::relocate(out, dplyr::any_of("sample_id"), .after = "spectrum_id")
}

#' Per-spectrum QC summary
#'
#' Peak and envelope counts plus, when a target is supplied, the internal
#' standard's observed position, offset and S/N.
#'
#' @param spectra An `ms_spectra` object.
#' @param peaks Optional `ms_peaks`; detected when `NULL`.
#' @param envelopes Optional `ms_envelopes`; detected when `NULL`.
#' @param target Optional numeric, expected position of the internal standard.
#' @param snr Numeric, S/N threshold used when peaks are detected internally.
#'
#'
#' @return A tibble with one row per spectrum.
#' @export
qc_summary <- function(spectra, peaks = NULL, envelopes = NULL, target = NULL,
                       snr = 3) {
  check_ms_spectra(spectra)
  if (is.null(peaks)) peaks <- pick_peaks(spectra, snr = snr)
  if (is.null(envelopes)) envelopes <- find_envelopes(peaks)
  qc <- qc_counts(spectra, peaks, envelopes)
  if (nrow(peaks) > 0L) {
    w <- peak_width(spectra, peaks)
    if (nrow(w) > 0L) {
      ws <- w |>
        dplyr::group_by(.data$spectrum_id) |>
        dplyr::summarise(
          median_fwhm = stats::median(.data$fwhm_mz, na.rm = TRUE),
          median_resolution = stats::median(.data$resolution, na.rm = TRUE),
          .groups = "drop"
        )
      qc <- dplyr::left_join(qc, ws, by = "spectrum_id")
    }
  }
  if (!is.null(target)) {
    s <- snr_at(spectra, target, window = 2)
    s <- dplyr::select(s, dplyr::all_of(c(
      "spectrum_id", "observed", "delta", "snr"
    )))
    names(s)[names(s) == "observed"] <- "standard_observed"
    names(s)[names(s) == "delta"] <- "standard_offset_da"
    names(s)[names(s) == "snr"] <- "standard_snr"
    qc <- dplyr::left_join(qc, s, by = "spectrum_id")
  }
  qc
}

#' Calibration report
#'
#' Summarises the anchors of the current calibration: residuals, leave-one-out
#' errors and, most importantly, whether the anchor range covers the measured
#' mass range. A calibration whose anchors all sit below the analyte is an
#' extrapolation.
#'
#' @param spectra An `ms_spectra` object carrying calibration provenance.
#'
#' @return An object of class `calibration_report`: a list with `anchors`,
#'   `coverage`, `transfer`, `residual_sd` and `source`.
#' @export
calibration_report <- function(spectra) {
  check_ms_spectra(spectra)
  cal <- sp_acquisition(spectra)$calibration
  if (is.null(cal) || is.null(cal$anchors) || nrow(cal$anchors) == 0) {
    return(structure(list(anchors = NULL, coverage = NULL), class = "calibration_report"))
  }
  a <- tibble::as_tibble(cal$anchors)
  if (all(c("mz_obs", "mz_theo") %in% names(a)) && nrow(a) >= 2) {
    fit <- stats::lm(mz_theo ~ mz_obs, data = a)
    a$residual_da <- stats::residuals(fit)
    a$loo_da <- if (nrow(a) >= 3) {
      vapply(seq_len(nrow(a)), function(i) {
        f <- stats::lm(mz_theo ~ mz_obs, data = a[-i, ])
        stats::predict(f, data.frame(mz_obs = a$mz_obs[i])) - a$mz_theo[i]
      }, numeric(1))
    } else {
      rep(NA_real_, nrow(a))
    }
  }
  rng <- range(sp_samples(spectra)$mz_min, sp_samples(spectra)$mz_max, na.rm = TRUE)
  coverage <- tibble::tibble(
    anchor_min = min(a$mz_obs), anchor_max = max(a$mz_obs),
    sample_min = rng[1], sample_max = rng[2],
    covered = rng[1] >= min(a$mz_obs) && rng[2] <= max(a$mz_obs)
  )
  structure(
    list(anchors = a, coverage = coverage, transfer = cal$transfer,
         residual_sd = cal$residual_sd, source = cal$source,
         degree = cal$degree %||% NA_integer_),
    class = "calibration_report"
  )
}

#' @export
print.calibration_report <- function(x, ...) {
  if (is.null(x$anchors)) {
    cat("<calibration_report> no calibration recorded\n")
    return(invisible(x))
  }
  cat(sprintf("<calibration_report> source: %s | %d anchor(s) | residual sd %s\n",
              x$source %||% "unknown", nrow(x$anchors),
              if (is.null(x$residual_sd)) "NA" else sprintf("%.3f Da", x$residual_sd)))
  print(tibble::as_tibble(x$anchors))
  cov <- x$coverage
  if (!is.null(cov)) {
    cat(sprintf("anchor range %.1f-%.1f | sample range %.1f-%.1f -> %s\n",
                cov$anchor_min, cov$anchor_max, cov$sample_min, cov$sample_max,
                if (cov$covered) "covered" else "EXTRAPOLATED"))
  }
  invisible(x)
}
