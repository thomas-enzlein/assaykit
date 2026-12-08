# Input: Bruker flex ---------------------------------------------------------
#
# read_bruker() is the only place that knows the Bruker directory layout. It
# returns a validated ms_spectra object whose sample table carries the
# acquisition mode of every spectrum. Everything downstream relies on that
# `mode` column instead of on folder-name heuristics.

#' Read Bruker flex spectra
#'
#' Walks `dir/<sample>/<spot>/<version>/<mode>/fid`, imports every spectrum and
#' records sample, spot, acquisition mode and the calibration coefficients from
#' `acqus`.
#'
#' @param dir Character, directory that contains one sub-directory per sample.
#' @param samples Optional character vector of sample directories to read.
#' @param exclude Character vector of directory names to skip (calibration).
#' @param mode `"auto"` (infer from the `1SLin` / `1SRef` folder), `"linear"` or
#'   `"reflector"`.
#' @param verbose Logical, print progress.
#'
#' @return An `ms_spectra` object.
#' @export
#'
#' @examples
#' \dontrun{
#' sp <- read_bruker("20261020_Adam_IPs_RP")
#' sp
#' }
read_bruker <- function(dir,
                        samples = NULL,
                        exclude = c("CAL", "Cal", "cal"),
                        mode = c("auto", "linear", "reflector"),
                        verbose = TRUE) {
  mode <- match.arg(mode)
  if (!dir.exists(dir)) rlang::abort(sprintf("Directory not found: %s", dir))

  sample_dirs <- list.dirs(dir, recursive = FALSE, full.names = TRUE)
  sample_ids <- basename(sample_dirs)
  keep <- !grepl("^\\.", sample_ids)
  if (!is.null(samples)) {
    # an explicit request wins over `exclude` (e.g. samples = "CAL")
    keep <- keep & sample_ids %in% samples
  } else {
    keep <- keep & !sample_ids %in% exclude
  }
  sample_dirs <- sample_dirs[keep]
  sample_ids <- sample_ids[keep]
  if (length(sample_dirs) == 0) {
    rlang::abort(sprintf("No sample directories found in %s.", dir))
  }

  spectra <- list()
  rows <- list()
  acqus_cache <- list()
  used_ids <- character()

  for (i in seq_along(sample_dirs)) {
    sample_dir <- sample_dirs[i]
    sample_id <- sample_ids[i]
    fids <- list.files(sample_dir, pattern = "^fid$", recursive = TRUE, full.names = TRUE)
    if (length(fids) == 0) {
      rlang::warn(sprintf("No `fid` files in %s; sample skipped.", sample_dir))
      next
    }
    fids <- sort(fids)
    acq <- read_acqus(file.path(dirname(fids[1]), "acqus"))
    acqus_cache[[sample_id]] <- acq
    if (verbose) {
      message(sprintf("[%d/%d] %s: %d spectrum/spectra", i, length(sample_dirs), sample_id, length(fids)))
    }
    for (fid in fids) {
      rel <- sub(paste0("^", gsub("\\\\", "/", sample_dir), "/?"), "", gsub("\\\\", "/", fid))
      parts <- strsplit(rel, "/", fixed = TRUE)[[1]]
      spot <- if (length(parts) >= 1) parts[1] else NA_character_
      version <- if (length(parts) >= 3) parts[2] else NA_character_
      mode_dir <- if (length(parts) >= 4) parts[3] else NA_character_
      detected <- detect_mode(mode_dir)
      spec <- MALDIquantForeign::importBrukerFlex(path = fid, verbose = FALSE)[[1]]
      id <- paste(sample_id, spot, sep = "_")
      if (id %in% used_ids) {
        id <- paste(id, version, sep = "_v")
      }
      used_ids <- c(used_ids, id)
      spectra[[id]] <- spec
      rows[[length(rows) + 1L]] <- tibble::tibble(
        spectrum_id = id,
        sample_id = sample_id,
        spot = spot,
        version = version,
        mode = detected,
        file = fid,
        instrument = acq$instrument,
        n_points = length(MALDIquant::mass(spec)),
        mz_min = min(MALDIquant::mass(spec)),
        mz_max = max(MALDIquant::mass(spec)),
        cal_ml1 = acq$ml1,
        cal_ml2 = acq$ml2,
        cal_ml3 = acq$ml3
      )
      if (mode != "auto" && detected != mode && detected != "unknown") {
        rlang::warn(sprintf(
          "Spectrum %s was acquired in %s mode but `mode = \"%s\"` was requested.",
          id, detected, mode
        ))
      }
    }
  }

  if (length(spectra) == 0) rlang::abort("No spectra could be imported.")

  samples_tbl <- dplyr::bind_rows(rows)
  detected_modes <- unique(samples_tbl$mode)
  object_mode <- if (mode != "auto") {
    mode
  } else if (length(detected_modes) == 1) {
    detected_modes
  } else {
    rlang::warn(sprintf(
      "Mixed acquisition modes detected (%s); downstream defaults will not be reliable.",
      paste(detected_modes, collapse = ", ")
    ))
    "mixed"
  }

  out <- new_ms_spectra(
    spectra = spectra,
    samples = samples_tbl,
    mode = object_mode,
    acquisition = list(
      source = normalizePath(dir, winslash = "/", mustWork = FALSE),
      read_at = Sys.time(),
      acqus = acqus_cache,
      polarity = {
        pol <- unique(stats::na.omit(vapply(acqus_cache, function(a) a[["polarity"]], numeric(1))))
        if (length(pol) > 1L) {
          rlang::warn("Mixed polarity across samples; MSD polarity will be omitted.")
          NA_integer_
        } else if (length(pol) == 1L) {
          as.integer(pol)
        } else {
          NA_integer_
        }
      }
    )
  )
  record_step(out, "read_bruker", list(dir = dir, mode = mode), n_in = length(sample_dirs))
}

#' Guess the acquisition mode from the Bruker version folder
#' @noRd
detect_mode <- function(folder) {
  if (is.na(folder)) return("unknown")
  if (grepl("Ref", folder, ignore.case = TRUE)) return("reflector")
  if (grepl("Lin", folder, ignore.case = TRUE)) return("linear")
  "unknown"
}

#' Read scalar calibration parameters from a Bruker `acqus` file
#' @noRd
read_acqus <- function(path) {
  out <- list(ml1 = NA_real_, ml2 = NA_real_, ml3 = NA_real_,
              td = NA_integer_, dw = NA_real_, instrument = NA_character_,
              polarity = NA_integer_)
  if (!file.exists(path)) return(out)
  lines <- readLines(path, warn = FALSE)
  lines <- grep("^##", lines, value = TRUE)
  # keep only single-line scalar assignments
  kv <- strsplit(lines, "=", fixed = TRUE)
  keys <- vapply(kv, function(x) sub("^##\\$?", "", trimws(x[1])), character(1))
  vals <- vapply(kv, function(x) paste(x[-1], collapse = "="), character(1))
  names(vals) <- keys
  num <- function(key, default = NA_real_) {
    v <- vals[[key]]
    if (is.null(v)) return(default)
    v <- trimws(v)
    if (grepl("^<", v) || grepl("^\\(", v)) return(default)
    suppressWarnings(as.numeric(v))
  }
  out$ml1 <- num("ML1")
  out$ml2 <- num("ML2")
  out$ml3 <- num("ML3")
  out$td <- as.integer(num("TD"))
  out$dw <- num("DW")
  out$polarity <- as.integer(num("POLARI"))
  inst <- vals[["INSTRUM"]]
  if (!is.null(inst)) out$instrument <- gsub("^<|>$", "", trimws(inst))
  out
}
