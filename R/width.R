#' Peak width from the profile
#'
#' Measures the observed full width at half maximum (FWHM) of every detected
#' peak directly from the profile, with no assumption about what the peak is.
#' It is the textbook half-maximum method: walk outwards from the apex while the
#' intensity stays above half of it, interpolate both crossings, subtract.
#'
#' In linear mode a detected peak is usually the whole unresolved isotope
#' envelope, so the value is the envelope width. In reflector mode it is a single
#' isotope peak where isotopes are resolved, and the width of the composite where
#' they are not. The name `fwhm_mz` describes the observed feature, not a
#' molecular species.
#'
#' @param spectra An `ms_spectra` object (ideally smoothed and
#'   baseline-corrected, the same spectra the peaks were detected on).
#' @param peaks An `ms_peaks` object.
#' @param window_da Optional numeric, half window searched around each peak. When
#'   `NULL`, `max_window_frac * mz` is used.
#' @param max_window_frac Numeric, half window as a fraction of the peak m/z
#'   (default 2 %).
#'
#' @return A tibble with one row per peak: `spectrum_id`, `peak_id`, `mz`,
#'   `fwhm_mz`, `resolution` (`mz / fwhm_mz`) and `asymmetry` (right/left width at
#'   half maximum). Widths are `NA` when a crossing is not found inside the
#'   window (weak or merged peaks).
#' @export
peak_width <- function(spectra, peaks, window_da = NULL, max_window_frac = 0.02) {
  check_ms_spectra(spectra)
  if (!inherits(peaks, "ms_peaks")) {
    rlang::abort("`peaks` must be an ms_peaks object.")
  }
  ids <- names(spectra)
  profiles <- sp_spectra(spectra)
  out <- vector("list", length(ids))
  for (k in seq_along(ids)) {
    id <- ids[k]
    pk <- peaks[peaks$spectrum_id == id, , drop = FALSE]
    if (nrow(pk) == 0L) next
    s <- profiles[[k]]
    m <- MALDIquant::mass(s)
    y <- MALDIquant::intensity(s)
    n <- length(m)
    rows <- lapply(seq_len(nrow(pk)), function(i) {
      mz0 <- pk$mz[i]
      a0 <- pk$intensity[i]
      j <- which.min(abs(m - mz0))
      if (is.na(a0) || a0 <= 0) {
        return(c(fwhm = NA_real_, left = NA_real_, right = NA_real_))
      }
      hw <- if (is.null(window_da)) max_window_frac * mz0 else window_da
      half <- 0.5 * a0
      walk <- function(direction) {
        k <- j
        while (TRUE) {
          k <- k + direction
          if (k < 1L || k > n) return(c(NA_real_, NA_real_))
          if (m[k] < mz0 - hw || m[k] > mz0 + hw) return(c(NA_real_, NA_real_))
          if (y[k] <= half) {
            k2 <- k - direction
            if (y[k] == y[k2]) return(c(m[k], m[k]))
            cross <- m[k2] + (half - y[k2]) * (m[k] - m[k2]) / (y[k] - y[k2])
            return(c(cross, m[k]))
          }
        }
      }
      l <- walk(-1L)
      r <- walk(1L)
      c(fwhm = r[1] - l[1], left = l[1], right = r[1])
    })
    rows <- do.call(rbind, rows)
    out[[k]] <- tibble::tibble(
      spectrum_id = id,
      peak_id = pk$peak_id,
      mz = pk$mz,
      fwhm_mz = unname(rows[, "fwhm"]),
      resolution = unname(pk$mz / rows[, "fwhm"]),
      asymmetry = unname((rows[, "right"] - pk$mz) / (pk$mz - rows[, "left"]))
    )
  }
  dplyr::bind_rows(out)
}

#' Tag peaklist peaks with their FWHM
#'
#' Adds a `fwhm` attribute to each `<peak>` element, which mMass displays in its
#' peak table.
#'
#' @param file Character, path to an MSD file.
#' @param widths A tibble from [peak_width()] for this spectrum.
#'
#' @return Invisibly, `file`.
#' @noRd
set_msd_fwhm <- function(file, widths) {
  if (is.null(widths) || nrow(widths) == 0L) return(invisible(file))
  doc <- xml2::read_xml(file, options = "NOBLANKS")
  nodes <- xml2::xml_find_all(doc, "//peaklist/peak")
  if (length(nodes) == 0L) return(invisible(file))
  mz <- round(widths$mz, 6)
  fw <- widths$fwhm_mz
  for (node in nodes) {
    p <- suppressWarnings(round(as.numeric(xml2::xml_attr(node, "mz")), 6))
    if (is.na(p)) next
    j <- match(p, mz)
    if (is.na(j) || is.na(fw[j])) next
    xml2::xml_set_attr(node, "fwhm", sprintf("%.6f", fw[j]))
  }
  xml2::write_xml(doc, file = file, encoding = "utf-8", options = "format")
  invisible(file)
}
