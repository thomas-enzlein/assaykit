# Peaks and isotope envelopes ------------------------------------------------
#
# Peak picking is delegated to MALDIquant; everything above it works on plain
# tibbles. find_envelopes() is the piece that makes reflector data tractable: it
# groups peaks into isotope ladders, infers the charge from the spacing and
# extrapolates the monoisotopic position even when the M+0 peak is not observed.

#' Detect peaks
#'
#' @param x An `ms_spectra` object.
#' @param method Peak-picking method, see `MALDIquant::detectPeaks()`.
#' @param snr Signal-to-noise threshold.
#' @param half_window Integer half window size.
#' @param min_intensity Numeric, drop peaks below this intensity.
#'
#' @return An `ms_peaks` object.
#' @export
pick_peaks <- function(x, method = "SuperSmoother", snr = 3, half_window = 5,
                       min_intensity = 0) {
  check_ms_spectra(x)
  spectra <- sp_spectra(x)
  peaks <- MALDIquant::detectPeaks(spectra, method = method, SNR = snr,
                                   halfWindowSize = half_window)
  samples <- sp_samples(x)
  ids <- names(x)
  mz <- unlist(lapply(peaks, MALDIquant::mass), use.names = FALSE)
  if (is.null(mz)) mz <- numeric()
  intensity <- unlist(lapply(peaks, MALDIquant::intensity), use.names = FALSE)
  snr_vec <- unlist(lapply(peaks, MALDIquant::snr), use.names = FALSE)
  counts <- lengths(peaks)
  spectrum_id <- rep(ids, times = counts)
  peak_id <- paste0(spectrum_id, "_p", sequence(counts))
  sample_of <- stats::setNames(samples$sample_id, samples$spectrum_id)
  out <- tibble::tibble(
    spectrum_id = spectrum_id,
    sample_id = unname(sample_of[spectrum_id]),
    peak_id = peak_id,
    mz = as.numeric(mz),
    intensity = as.numeric(intensity),
    snr = as.numeric(snr_vec)
  )
  out <- dplyr::filter(out, .data$intensity >= min_intensity)
  out <- new_ms_peaks(out)
  attr(out, "mode") <- sp_mode(x)
  attr(out, "params") <- list(method = method, snr = snr, half_window = half_window)
  out
}

#' Group peaks into isotope envelopes
#'
#' Resolved isotope ladders are detected from the spacing of neighbouring peaks.
#' The charge state follows from the spacing (`1.00235 / charge`). The
#' monoisotopic position is the lowest observed peak, corrected by the number of
#' unobserved low-mass isotopes inferred from the intensity profile. In linear
#' mode every peak becomes a single-peak envelope, so linear and reflector data
#' share one downstream representation.
#'
#' @param peaks An `ms_peaks` object.
#' @param mode `"auto"` (use the mode recorded by [pick_peaks()]), `"linear"` or
#'   `"reflector"`.
#' @param max_charge Integer, highest charge state considered.
#' @param spacing_tol Numeric, tolerance for the isotope spacing in Dalton.
#' @param max_shift Integer, number of potentially unobserved M+0 isotopes.
#'
#' @return An `ms_envelopes` object.
#' @export
find_envelopes <- function(peaks, mode = c("auto", "linear", "reflector"),
                           max_charge = 2L, spacing_tol = 0.06, max_shift = 2L) {
  if (!inherits(peaks, "ms_peaks")) rlang::abort("`peaks` must be an ms_peaks object.")
  mode <- match.arg(mode)
  if (mode == "auto") mode <- attr(peaks, "mode") %||% "unknown"
  if (!mode %in% c("linear", "reflector", "unknown")) {
    rlang::abort("`mode` must be linear, reflector or unknown.")
  }
  spacing <- isotope_spacing()
  split_ids <- split(seq_len(nrow(peaks)), peaks$spectrum_id)

  out <- vector("list", length(split_ids))
  for (k in seq_along(split_ids)) {
    idx <- split_ids[[k]]
    sub <- peaks[idx, , drop = FALSE]
    sub <- sub[order(sub$mz), , drop = FALSE]
    chains <- if (mode == "linear") {
      # unresolved data: every detected peak is one envelope
      as.list(seq_len(nrow(sub)))
    } else {
      chain_isotopes(sub$mz, spacing = spacing, tol = spacing_tol, max_charge = max_charge)
    }
    chains <- lapply(chains, trim_weak_lead, int = sub$intensity)
    rows <- lapply(seq_along(chains), function(j) {
      cidx <- chains[[j]]
      envelope_row(sub, cidx, j, spacing, max_shift)
    })
    out[[k]] <- dplyr::bind_rows(rows)
  }
  tbl <- dplyr::bind_rows(out)
  if (nrow(tbl) == 0L) {
    tbl <- tibble::tibble(
      spectrum_id = character(), sample_id = character(), envelope_id = character(),
      charge = integer(), mono_mz = numeric(), mono_intensity = numeric(),
      intensity_sum = numeric(), max_intensity = numeric(), apex_mz = numeric(),
      centroid_mz = numeric(), n_isotopes = integer(), span_mz = numeric(),
      mono_shift = integer(), iso_score = numeric(), mz_first = numeric(),
      mz_last = numeric()
    )
  }
  out <- new_ms_envelopes(tbl)
  attr(out, "mode") <- mode
  out
}

#' Assign peaks of one spectrum to isotope chains
#' @noRd
chain_isotopes <- function(mz, spacing = isotope_spacing(), tol = 0.03, max_charge = 2L) {
  n <- length(mz)
  assigned <- integer(n)
  chains <- list()
  next_id <- 1L
  # pass 1: singly charged ladders, the dominant case
  for (pass in rev(seq_len(max_charge))) {
    sp <- spacing / pass
    free <- which(assigned == 0L)
    for (start in free) {
      if (assigned[start] != 0L) next
      chain <- start
      assigned[start] <- next_id
      j <- start
      repeat {
        target <- mz[j] + sp
        cand <- which(assigned == 0L & abs(mz - target) <= tol)
        if (length(cand) == 0L) break
        nxt <- cand[which.min(abs(mz[cand] - target))]
        assigned[nxt] <- next_id
        chain <- c(chain, nxt)
        j <- nxt
      }
      # keep only ladders; single peaks are collected in the final pass
      if (length(chain) >= 2L) {
        chains[[length(chains) + 1L]] <- sort(chain)
        next_id <- next_id + 1L
      } else {
        assigned[chain] <- 0L
      }
    }
  }
  # pass 2: everything still free becomes a single-peak envelope
  free <- which(assigned == 0L)
  for (i in free) {
    chains[[length(chains) + 1L]] <- i
  }
  chains
}

#' Drop weak leading peaks from an isotope chain
#'
#' Matrix clusters and noise often sit just below a peptide envelope and share
#' its spacing, which would merge them into one ladder and move the monoisotopic
#' position. A genuine M+0 peak is not an order of magnitude weaker than its
#' M+1 neighbour, a contaminant is.
#' @noRd
trim_weak_lead <- function(idx, int, ratio = 0.2) {
  if (length(idx) < 2L) return(idx)
  int <- int[idx]
  k <- 1L
  while (k < length(idx) && int[k] < ratio * int[k + 1L]) k <- k + 1L
  idx[k:length(idx)]
}

#' Summary row for one envelope
#' @noRd
envelope_row <- function(sub, idx, j, spacing, max_shift) {
  mz <- sub$mz[idx]
  int <- sub$intensity[idx]
  n <- length(idx)
  gaps <- diff(mz)
  charge <- if (n >= 2) {
    est <- spacing / stats::median(gaps, na.rm = TRUE)
    as.integer(max(1L, min(4L, round(est))))
  } else {
    1L
  }
  sp <- spacing / charge

  # infer how many low-mass isotopes are missing, using the expected shape
  shift <- 0L
  iso_score <- NA_real_
  if (n >= 3 && max_shift > 0) {
    n_c <- max(10, round(0.0455 * (mz[1] - 18)))
    approx_comp <- c(C = n_c, H = round(n_c * 1.6), N = round(n_c * 0.28),
                     O = round(n_c * 0.33), S = max(1, round(n_c * 0.01)))
    theo <- isotope_distribution(approx_comp, charge = charge, n_isotopes = n + max_shift)
    obs <- int / sum(int)
    scores <- vapply(0:min(max_shift, n - 2L), function(s) {
      np <- length(obs)
      p <- theo$probability[(s + 1):(s + np)]
      p <- p / sum(p)
      # squared distance is more discriminative for a shifted shape than
      # correlation, which is nearly blind to a one-isotope shift
      1 - sqrt(mean((obs - p)^2))
    }, numeric(1))
    # prefer the smallest shift that explains the profile; only shift when the
    # improvement is clear, otherwise a flat profile would be shifted randomly
    best <- max(scores)
    shift <- as.integer(min(which(scores >= best - 0.01)) - 1L)
    iso_score <- scores[which.max(scores)]
  }

  tibble::tibble(
    spectrum_id = sub$spectrum_id[1],
    sample_id = sub$sample_id[1],
    envelope_id = paste0(sub$spectrum_id[1], "_e", j),
    charge = charge,
    mono_mz = mz[1] - shift * sp,
    mono_intensity = if (shift == 0L) int[1] else NA_real_,
    intensity_sum = sum(int),
    max_intensity = max(int),
    apex_mz = mz[which.max(int)],
    centroid_mz = sum(mz * int) / sum(int),
    n_isotopes = n,
    span_mz = mz[n] - mz[1],
    mono_shift = shift,
    iso_score = iso_score,
    mz_first = mz[1],
    mz_last = mz[n]
  )
}

#' Attach envelope membership to peaks
#'
#' Adds `envelope_id` and `charge` to an `ms_peaks` table. Useful for plotting
#' and for per-peak QC.
#'
#' @param peaks An `ms_peaks` object.
#' @param envelopes An `ms_envelopes` object.
#'
#' @return `peaks` with the additional columns `envelope_id` and `charge`.
#' @export
label_peak_envelopes <- function(peaks, envelopes) {
  peaks$envelope_id <- NA_character_
  peaks$charge <- NA_integer_
  for (i in seq_len(nrow(envelopes))) {
    sel <- peaks$spectrum_id == envelopes$spectrum_id[i] &
      peaks$mz >= envelopes$mz_first[i] - 1e-6 &
      peaks$mz <= envelopes$mz_last[i] + 1e-6
    peaks$envelope_id[sel] <- envelopes$envelope_id[i]
    peaks$charge[sel] <- envelopes$charge[i]
  }
  peaks
}
