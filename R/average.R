#' Average spectra within groups
#'
#' Groups spectra by a sample-table column and averages them into one spectrum
#' per group. Each spectrum can be normalised by the internal standard first, so
#' one high-standard spot cannot dominate the pool, and spectra can be weighted
#' by their standard S/N.
#'
#' @param x An `ms_spectra` object.
#' @param by Character, column of the sample table that defines the group
#'   (default `sample_id`).
#' @param method `"mean"`, `"median"` or `"sum"`.
#' @param normalize `"internal_standard"` (normalise each spectrum by the
#'   standard first) or `"none"`.
#' @param target Numeric, expected standard position; required when
#'   `normalize = "internal_standard"` or `weights = "snr"`.
#' @param tolerance Numeric, matching tolerance for the standard (Da).
#' @param weights `"none"` (equal weights) or `"snr"` (weight by standard S/N);
#'   weights are ignored for `method = "median"`.
#' @param on_missing Passed to [normalize_spectra()]: drop spectra without the
#'   standard, or keep them unscaled.
#' @param min_spectra Integer, minimum number of spectra per group.
#' @param verbose Logical, print one line per group.
#'
#' @return An `ms_spectra` object with one spectrum per group.
#' @export
average_spots <- function(x, by = "sample_id", method = c("mean", "median", "sum"),
                          normalize = c("none", "internal_standard"),
                          target = NULL, tolerance = 2,
                          weights = c("none", "snr"),
                          on_missing = c("drop", "keep"), min_spectra = 1L,
                          verbose = FALSE) {
  check_ms_spectra(x)
  method <- match.arg(method)
  normalize <- match.arg(normalize)
  weights <- match.arg(weights)
  on_missing <- match.arg(on_missing)
  n_in <- length(x)

  samples <- sp_samples(x)
  if (!by %in% names(samples)) {
    rlang::abort(sprintf("Column `%s` not found in the sample table.", by))
  }
  groups <- as.character(samples[[by]])
  if (anyNA(groups)) rlang::abort("The grouping column contains missing values.")

  if (normalize == "internal_standard") {
    if (is.null(target)) {
      rlang::abort("`target` is required when normalize = \"internal_standard\".")
    }
    x <- normalize_spectra(x, method = "internal_standard", target = target,
                           tolerance = tolerance, on_missing = on_missing)
    samples <- sp_samples(x)
    groups <- as.character(samples[[by]])
  }

  w <- rep(1, length(x))
  if (weights == "snr") {
    if (is.null(target)) {
      rlang::abort("`target` is required when weights = \"snr\".")
    }
    s <- snr_at(x, target, window = 2)
    w <- s$snr[match(names(x), s$spectrum_id)]
    w[is.na(w) | w <= 0] <- 1
  }

  split_idx <- split(seq_along(x), groups)
  too_few <- lengths(split_idx) < min_spectra
  if (any(too_few)) {
    rlang::abort(sprintf(
      "Group(s) with fewer than %d spectrum/spectra: %s",
      min_spectra, paste(names(split_idx)[too_few], collapse = ", ")
    ))
  }

  spectra <- sp_spectra(x)
  ref <- MALDIquant::mass(spectra[[1]])
  out_spec <- list()
  out_rows <- list()
  for (g in names(split_idx)) {
    idx <- split_idx[[g]]
    if (verbose) {
      message(format(Sys.time(), "[%H:%M:%S] "), "averaging ", g,
              " (", length(idx), " spectra)")
    }
    ints <- vapply(spectra[idx], function(s) {
      stats::approx(MALDIquant::mass(s), MALDIquant::intensity(s),
                    xout = ref, rule = 2)$y
    }, numeric(length(ref)))
    if (is.null(dim(ints))) ints <- matrix(ints, ncol = 1)
    avg <- switch(method,
      mean = {
        ww <- w[idx]
        ww <- ww / sum(ww)
        as.numeric(ints %*% ww)
      },
      median = apply(ints, 1, stats::median, na.rm = TRUE),
      sum = rowSums(ints)
    )
    out_spec[[g]] <- MALDIquant::createMassSpectrum(ref, avg)
    first <- samples[idx[1], , drop = FALSE]
    first$spectrum_id <- g
    first$sample_id <- g
    first$n_pooled <- length(idx)
    first$n_points <- length(ref)
    first$mz_min <- min(ref)
    first$mz_max <- max(ref)
    out_rows[[g]] <- first
  }

  out <- new_ms_spectra(
    spectra = out_spec,
    samples = dplyr::bind_rows(out_rows),
    mode = sp_mode(x),
    acquisition = sp_acquisition(x),
    provenance = x$provenance
  )
  record_step(out, "average_spots",
              list(by = by, method = method, normalize = normalize,
                   weights = weights, n_pooled = lengths(split_idx)),
              n_in)
}
