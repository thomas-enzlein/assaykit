# Plotting -------------------------------------------------------------------

#' Plot a spectrum
#'
#' Draws one MALDI spectrum as a `ggplot`. The `MassSpectrum` method draws the
#' spectrum itself; the `ms_spectra` method selects one spectrum and filters the
#' overlays by `spectrum_id`.
#'
#' @param x A `MassSpectrum` (single spectrum) or an `ms_spectra` object.
#' @param spectrum_id For `ms_spectra`, which spectrum to draw (default: the
#'   first).
#' @param mz_range Optional numeric vector of length two, the mass range to draw.
#' @param peaks Optional data frame with `mz` and `intensity`, drawn as points.
#' @param assignments Optional data frame with `mz` and `label`, drawn as text.
#' @param annotations Optional data frame with `mz`, drawn as dashed lines.
#' @param title Optional plot title; for `ms_spectra` it defaults to the
#'   spectrum id.
#' @param max_labels Integer, maximum number of assignment labels drawn.
#' @param ... Ignored.
#'
#' @return A `ggplot` object.
#' @export
plot_spectrum <- function(x, ...) UseMethod("plot_spectrum")

#' @export
#' @rdname plot_spectrum
plot_spectrum.MassSpectrum <- function(x, mz_range = NULL, peaks = NULL,
                                       assignments = NULL, annotations = NULL,
                                       title = NULL, max_labels = 40L, ...) {
  df <- tibble::tibble(mz = MALDIquant::mass(x),
                       intensity = MALDIquant::intensity(x))
  if (!is.null(mz_range)) {
    df <- dplyr::filter(df, .data$mz >= mz_range[1], .data$mz <= mz_range[2])
  }
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$mz, y = .data$intensity)) +
    ggplot2::geom_line(colour = "grey35", linewidth = 0.4) +
    ggplot2::labs(x = "m/z", y = "Intensity", title = title) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())

  if (!is.null(peaks) && nrow(peaks) > 0) {
    pk <- peaks
    if (!is.null(mz_range)) {
      pk <- pk[pk$mz >= mz_range[1] & pk$mz <= mz_range[2], , drop = FALSE]
    }
    p <- p + ggplot2::geom_point(
      data = pk, ggplot2::aes(x = .data$mz, y = .data$intensity),
      colour = "steelblue", size = 1, inherit.aes = FALSE)
  }
  if (!is.null(annotations) && nrow(annotations) > 0) {
    p <- p + ggplot2::geom_vline(
      data = annotations, ggplot2::aes(xintercept = .data$mz),
      linetype = "dashed", colour = "firebrick", linewidth = 0.3,
      inherit.aes = FALSE)
  }
  if (!is.null(assignments) && nrow(assignments) > 0) {
    ann <- assignments
    if (!is.null(mz_range)) {
      ann <- ann[ann$mz >= mz_range[1] & ann$mz <= mz_range[2], , drop = FALSE]
    }
    if (nrow(ann) > 0) {
      ann$y <- max(df$intensity, na.rm = TRUE) * 1.02
      p <- p + ggplot2::geom_text(
        data = ann, ggplot2::aes(x = .data$mz, y = .data$y, label = .data$label),
        inherit.aes = FALSE, angle = 90, vjust = 0, size = 2.6, hjust = 0)
    }
  }
  p
}

#' @export
#' @rdname plot_spectrum
plot_spectrum.ms_spectra <- function(x, spectrum_id = NULL, mz_range = NULL,
                                     peaks = NULL, assignments = NULL,
                                     annotations = NULL, title = NULL,
                                     max_labels = 40L, ...) {
  check_ms_spectra(x)
  ids <- names(x)
  id <- spectrum_id %||% ids[1]
  if (!id %in% ids) rlang::abort(sprintf("Unknown `spectrum_id`: %s", id))
  spec <- sp_spectra(x)[[match(id, ids)]]

  if (!is.null(peaks) && "spectrum_id" %in% names(peaks)) {
    peaks <- dplyr::filter(peaks, .data$spectrum_id == id)
  }
  if (!is.null(assignments) && "spectrum_id" %in% names(assignments)) {
    assignments <- dplyr::filter(assignments, .data$spectrum_id == id,
                                 !is.na(.data$species_id))
    if (!"mz" %in% names(assignments) && "mz_obs" %in% names(assignments)) {
      assignments$mz <- assignments$mz_obs
    }
    if (!"label" %in% names(assignments)) assignments$label <- assignments$species
    if ("intensity_sum" %in% names(assignments)) {
      assignments <- assignments[order(-assignments$intensity_sum), , drop = FALSE]
    }
    assignments <- utils::head(assignments, max_labels)
  }
  plot_spectrum(spec, mz_range = mz_range, peaks = peaks,
                assignments = assignments, annotations = annotations,
                title = title %||% id, max_labels = max_labels)
}

#' Plot isotope envelopes of one spectrum
#'
#' @param peaks An `ms_peaks` object.
#' @param envelopes An `ms_envelopes` object.
#' @param spectrum_id Character, which spectrum to plot.
#' @param mz_range Numeric vector of length two.
#'
#' @return A `ggplot` object.
#' @export
plot_envelopes <- function(peaks, envelopes, spectrum_id, mz_range = NULL) {
  pk <- dplyr::filter(peaks, .data$spectrum_id == !!spectrum_id)
  env <- dplyr::filter(envelopes, .data$spectrum_id == !!spectrum_id,
                       .data$n_isotopes > 1)
  if (nrow(env) == 0) {
    rlang::abort("No multi-peak envelope in this spectrum; nothing to draw.")
  }
  if (!is.null(mz_range)) {
    env <- dplyr::filter(env, .data$mz_first >= mz_range[1], .data$mz_last <= mz_range[2])
    pk <- dplyr::filter(pk, .data$mz >= mz_range[1], .data$mz <= mz_range[2])
  }
  lab <- dplyr::filter(env, .data$mono_shift == 0)
  p <- ggplot2::ggplot(pk, ggplot2::aes(x = .data$mz, y = .data$intensity)) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$envelope_id), shape = 21, size = 2.5,
                        colour = "grey20") +
    ggplot2::geom_text(
      data = lab, ggplot2::aes(label = paste0("z=", .data$charge)),
      angle = 90, vjust = 0, size = 2.5
    ) +
    ggplot2::labs(x = "m/z", y = "Intensity", title = spectrum_id,
                  fill = "envelope", colour = "envelope") +
    ggplot2::theme_minimal(base_size = 11)
  p
}
