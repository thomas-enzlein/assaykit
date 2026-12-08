# Output layer ---------------------------------------------------------------
#
# Writing is separated from analysis. MSD annotation is done in one XML pass per
# file instead of one read/write cycle per annotated peak.

#' Write spectra as Bruker MSD files
#'
#' @param x An `ms_spectra` object.
#' @param dir Character, output directory (created if needed).
#' @param peaks Optional `ms_peaks` object, exported with the spectra.
#' @param assignments Optional assignment table from [assign_best()], used to
#'   write annotations into the MSD files.
#' @param prefix Character, file name prefix.
#' @param suffix Character, file name suffix (default `"_avg"`).
#' @param overwrite Logical, overwrite existing files.
#' @param internal_standard Character, spiked internal standard, recorded in the MSD
#'   `<notes>` block.
#' @param is_concentration Numeric, spiked concentration of the standard, in any
#'   unit; recorded in `<notes>` only (it is not used for quantification).
#' @param notes Character, replace the automatic `<notes>` block.
#' @param notes_extra Character vector of extra lines appended to `<notes>`.
#' @param species Optional `species_table`, used to write the elemental
#'   `formula` of each annotation and the `sequenceRange` of sequence matches.
#' @param envelopes Optional `ms_envelopes`, used to tag peaklist peaks with
#'   `group`, `isotope` and `charge` so mMass can show isotope groups.
#' @param fwhm Logical, write the half-maximum width of every peak.
#' @param charge `"auto"` (write charge only when measured), `"assume"` (write
#'   the estimated charge) or `"omit"`.
#'
#' @return Invisibly, a tibble with `spectrum_id` and `file`.
#' @export
write_msd <- function(x, dir, peaks = NULL, assignments = NULL, prefix = "",
                      suffix = "_avg", overwrite = TRUE,
                      internal_standard = NULL, is_concentration = NULL,
                      notes = NULL, notes_extra = NULL,
                      species = NULL, envelopes = NULL, fwhm = TRUE,
                      charge = c("auto", "assume", "omit")) {
  charge <- match.arg(charge)
  check_ms_spectra(x)
  if (!is.null(assignments) && is.null(peaks)) {
    rlang::abort("`peaks` are required to write annotations into MSD files.")
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  write_charge <- switch(charge,
    auto = !identical(sp_mode(x), "linear"),
    assume = TRUE,
    omit = FALSE
  )
  sp_formula <- NULL
  if (!is.null(species) && inherits(species, "species_table")) {
    sp_formula <- stats::setNames(
      vapply(species$composition, composition_formula, character(1)),
      species$species_id
    )
  }
  widths <- if (isTRUE(fwhm) && !is.null(peaks)) peak_width(x, peaks) else NULL
  files <- character(length(x))
  for (i in seq_along(x)) {
    id <- names(x)[i]
    spec <- sp_spectra(x)[[i]]
    file <- file.path(dir, paste0(prefix, id, suffix, ".msd"))
    pk <- NULL
    if (!is.null(peaks)) {
      sub <- dplyr::filter(peaks, .data$spectrum_id == id)
      if (nrow(sub) > 0L) {
        pk <- MALDIquant::createMassPeaks(
          mass = sub$mz, intensity = sub$intensity, snr = sub$snr
        )
      }
    }
    if (is.null(pk)) {
      MALDIquantForeign::exportMsd(x = spec, file = file, force = overwrite)
    } else {
      MALDIquantForeign::exportMsd(x = spec, peaks = pk, file = file, force = overwrite)
    }
    ann <- NULL
    if (!is.null(assignments)) {
      ann <- dplyr::filter(assignments, .data$spectrum_id == id, !is.na(.data$species_id))
      if (!is.null(sp_formula) && nrow(ann) > 0L) {
        ann$formula <- unname(sp_formula[ann$species_id])
      }
      if (!write_charge && nrow(ann) > 0L) ann$charge <- NA_integer_
      if (nrow(ann) > 0L) annotate_msd_file(file, ann)
    }
    txt <- if (is.null(notes)) {
      msd_notes(x, i, internal_standard = internal_standard,
                is_concentration = is_concentration, extra = notes_extra)
    } else {
      paste(c(notes, notes_extra), collapse = "\n")
    }
    set_msd_notes(file, txt)
    if (!is.null(species) && inherits(species, "species_table")) {
      set_msd_sequences(file, species, assignments = ann,
                        accession = sp_samples(x)$sample_id[i],
                        charge = write_charge)
    }
    if (!is.null(envelopes)) {
      set_msd_peak_groups(file, envelopes, spectrum_id = id, charge = write_charge)
    }
    if (!is.null(widths)) {
      set_msd_fwhm(file, dplyr::filter(widths, .data$spectrum_id == id))
    }
    files[i] <- file
  }
  invisible(tibble::tibble(spectrum_id = names(x), file = files))
}

#' Build the `<notes>` block for one spectrum
#'
#' Records software version, mode, sample/spectrum, raw file, internal standard
#' and its spiked concentration, calibration summary, the processing chain and
#' the acquisition parameters available.
#' @noRd
msd_notes <- function(x, i, internal_standard = NULL, is_concentration = NULL,
                      extra = NULL) {
  smp <- sp_samples(x)[i, ]
  acq <- sp_acquisition(x)
  prov <- provenance(x)
  if (is.null(prov)) prov <- empty_provenance()

  lines <- c(
    sprintf("assaykit %s | mode %s | written %s",
            as.character(utils::packageVersion("assaykit")), sp_mode(x),
            format(Sys.time(), "%Y-%m-%d %H:%M")),
    sprintf("sample: %s | spectrum: %s%s",
            smp$sample_id, smp$spectrum_id,
            if ("spot" %in% names(smp) && !is.na(smp$spot)) paste0(" | spot: ", smp$spot) else ""),
    if ("file" %in% names(smp) && !is.na(smp$file)) sprintf("raw file: %s", smp$file),
    if (!is.null(internal_standard)) {
      sprintf("internal standard: %s%s", internal_standard,
              if (!is.null(is_concentration)) sprintf(" | spiked concentration: %s", is_concentration) else "")
    },
    if (!is.null(acq$acquired) || !is.null(acq$instrument)) {
      sprintf("acquisition: %s%s",
              acq$instrument %||% "unknown instrument",
              if (!is.null(acq$acquired)) paste0(" | ", acq$acquired) else "")
    },
    if (!is.null(acq$polarity) && !is.na(acq$polarity)) {
      sprintf("polarity: %s (from acqus POLARI)", if (acq$polarity > 0) "positive" else "negative")
    } else {
      "polarity: unknown (no POLARI in acqus)"
    },
    calibration_note(acq$calibration),
    if (identical(sp_mode(x), "linear")) {
      "charge: not measured in linear mode (isotopes unresolved); 1+ assumed for matching and masses"
    } else {
      "charge: from isotope spacing (reflector)"
    },
    if (nrow(prov) > 0) "processing:",
    if (nrow(prov) > 0) vapply(seq_len(nrow(prov)), function(k) {
      sprintf("  %d. %s (%s)%s", prov$step[k], prov$fun[k],
              provenance_counts(prov$fun[k], prov$n_in[k], prov$n_out[k]),
              format_params(prov$params[[k]]))
    }, character(1)),
    extra,
    if (nrow(prov) > 0) "config:",
    if (nrow(prov) > 0) "  schema 1",
    if (nrow(prov) > 0) vapply(seq_len(nrow(prov)), function(k) {
      trimws(sprintf("  step %d %s %s", prov$step[k], prov$fun[k],
                     params_exact(prov$params[[k]])))
    }, character(1))
  )
  paste(lines[!is.na(lines) & nzchar(lines)], collapse = "\n")
}

#' Format the in/out counts of a processing step
#' @noRd
provenance_counts <- function(fun, n_in, n_out) {
  plural <- function(n, unit) {
    if (is.na(n)) return(paste("NA", unit))
    word <- if (n == 1L) unit else if (identical(unit, "spectrum")) "spectra" else paste0(unit, "s")
    sprintf("%d %s", n, word)
  }
  if (identical(fun, "read_bruker")) {
    sprintf("%s -> %s", plural(n_in, "sample"), plural(n_out, "spectrum"))
  } else {
    sprintf("%d -> %s", n_in, plural(n_out, "spectrum"))
  }
}

#' @noRd
# Exact key=value rendering for the machine-readable config block
# @noRd
params_exact <- function(p) {
  if (is.null(p) || length(p) == 0) return("")
  p <- p[!vapply(p, is.null, logical(1))]
  if (length(p) == 0) return("")
  fmt <- function(v) {
    if (is.data.frame(v)) return(sprintf("<%d rows>", nrow(v)))
    if (is.numeric(v)) return(paste(format(v, digits = 15, trim = TRUE), collapse = ","))
    if (is.logical(v)) return(paste(ifelse(v, "TRUE", "FALSE"), collapse = ","))
    paste0("'", paste(as.character(v), collapse = ","), "'")
  }
  paste(names(p), vapply(p, fmt, character(1)), sep = "=", collapse = " ")
}

format_params <- function(p) {
  if (is.null(p) || length(p) == 0) return("")
  p <- p[!vapply(p, is.null, logical(1))]
  if (length(p) == 0) return("")
  txt <- vapply(p, function(v) {
    if (is.data.frame(v)) return(sprintf("<%d rows>", nrow(v)))
    if (is.numeric(v) && length(v) > 3) {
      return(sprintf("%.4g..%.4g (n=%d)", min(v, na.rm = TRUE), max(v, na.rm = TRUE), length(v)))
    }
    if (length(v) > 3) return(sprintf("<%d values>", length(v)))
    paste(format(v, trim = TRUE), collapse = "/")
  }, character(1))
  paste0(": ", paste(names(p), txt, sep = "=", collapse = ", "))
}

#' @noRd
calibration_note <- function(cal) {
  if (is.null(cal)) return(NA_character_)
  n_anch <- if (!is.null(cal$anchors)) nrow(cal$anchors) else 0L
  sprintf("calibration: %s%s%s%s",
          cal$source %||% "unknown",
          if (n_anch > 0) sprintf(" | %d anchor(s)", n_anch) else "",
          if (!is.null(cal$residual_sd)) sprintf(" | residual %.2f Da", cal$residual_sd) else "",
          if (!is.null(cal$transfer)) sprintf(" | transfer %+.0f ppm", cal$transfer[["ppm"]]) else "")
}

#' Replace the `<notes>` block of an MSD file
#' @noRd
set_msd_notes <- function(file, notes) {
  doc <- xml2::read_xml(file, options = "NOBLANKS")
  node <- xml2::xml_find_first(doc, "//notes")
  if (inherits(node, "xml_missing")) {
    desc <- xml2::xml_find_first(doc, "//description")
    if (inherits(desc, "xml_missing")) return(invisible(file))
    node <- xml2::xml_add_child(desc, "notes")
  }
  xml2::xml_set_text(node, notes)
  d <- xml2::xml_find_first(doc, "//date")
  if (!inherits(d, "xml_missing") && is.na(xml2::xml_attr(d, "value"))) {
    xml2::xml_set_attr(d, "value", format(Sys.time(), "%Y-%m-%dT%H:%M:%S"))
  }
  xml2::write_xml(doc, file = file, encoding = "utf-8", options = "format")
  invisible(file)
}

#' Add annotations to an existing MSD file
#'
#' Reads the XML once, appends all annotations and writes the file once.
#'
#' @param file Character, path to an MSD file.
#' @param ann Data frame with columns `species`, `apex_mz`, `max_intensity`,
#'   `mz_theo` and `charge`.
#'
#' @return Invisibly, `file`.
#' @export
annotate_msd_file <- function(file, ann) {
  required <- c("species", "apex_mz", "max_intensity", "mz_theo", "charge")
  missing <- setdiff(required, names(ann))
  if (length(missing) > 0) {
    rlang::abort(sprintf("`ann` is missing column(s): %s.", paste(missing, collapse = ", ")))
  }
  doc <- xml2::read_xml(file, options = "NOBLANKS")
  node <- xml2::xml_find_first(doc, "//annotations")
  if (inherits(node, "xml_missing")) {
    spec_node <- xml2::xml_find_first(doc, "//spectrum")
    if (inherits(spec_node, "xml_missing")) spec_node <- doc
    node <- xml2::xml_add_child(spec_node, xml2::read_xml("<annotations/>"))
  }
  for (i in seq_len(nrow(ann))) {
    xml2::xml_add_child(node, xml2::read_xml(annotation_xml(ann[i, ])))
  }
  xml2::write_xml(doc, file = file, encoding = "utf-8", options = "format")
  invisible(file)
}

#' One `<annotation>` element as a string
#'
#' Uses the `label` column when present (for example `"Ab1_40 (35.4%)"` from
#' [label_assignments()]), otherwise the species name.
#' @noRd
annotation_xml <- function(row) {
  fmt <- function(x) format(x, nsmall = 6, scientific = FALSE, trim = TRUE)
  label <- if ("label" %in% names(row) && !is.na(row$label)) row$label else row$species
  attrs <- c(
    sprintf("peakMZ=\"%s\"", fmt(row$apex_mz)),
    sprintf("peakIntensity=\"%s\"", fmt(row$max_intensity)),
    sprintf("peakBaseline=\"%s\"", fmt(0))
  )
  if ("charge" %in% names(row) && !is.na(row$charge)) {
    attrs <- c(attrs, sprintf("charge=\"%s\"", row$charge))
  }
  if ("formula" %in% names(row) && !is.na(row$formula) && nzchar(row$formula)) {
    attrs <- c(attrs, sprintf("formula=\"%s\"", row$formula))
  }
  attrs <- c(attrs, sprintf("calcMZ=\"%s\"", fmt(row$mz_theo)))
  paste0("<annotation ", paste(attrs, collapse = " "), ">", label, "</annotation>")
}

#' Elemental formula from a composition vector
#' @noRd
composition_formula <- function(comp) {
  if (is.null(comp) || length(comp) == 0) return("")
  order <- c("C", "H", "N", "O", "S", "P")
  comp <- comp[intersect(order, names(comp))]
  comp <- comp[!is.na(comp) & comp != 0]
  if (length(comp) == 0) return("")
  paste0(names(comp), ifelse(comp == 1, "", comp), collapse = "")
}

#' Write a native `<sequences>` block (mMass reads it)
#' @noRd
set_msd_sequences <- function(file, species, assignments = NULL,
                              accession = NULL, charge = TRUE) {
  doc <- xml2::read_xml(file, options = "NOBLANKS")
  root <- xml2::xml_root(doc)
  old <- xml2::xml_find_first(root, "sequences")
  if (!inherits(old, "xml_missing")) xml2::xml_remove(old)
  sp_tab <- species
  if (!"substrate_sequence" %in% names(sp_tab)) return(invisible(file))
  subs <- unique(sp_tab[!is.na(sp_tab$substrate_sequence),
                        c("substrate", "substrate_sequence")])
  if (nrow(subs) == 0L) return(invisible(file))
  seqs <- xml2::xml_add_child(root, "sequences")
  for (i in seq_len(nrow(subs))) {
    s <- xml2::xml_add_child(seqs, "sequence")
    xml2::xml_set_attr(s, "index", i - 1L)
    tnode <- xml2::xml_add_child(s, "title")
    xml2::xml_set_text(tnode, subs$substrate[i])
    if (!is.null(accession) && !is.na(accession)) {
      anode <- xml2::xml_add_child(s, "accession")
      xml2::xml_set_text(anode, accession)
    }
    qnode <- xml2::xml_add_child(s, "seq")
    xml2::xml_set_attr(qnode, "type", "aminoacids")
    xml2::xml_set_text(qnode, subs$substrate_sequence[i])
    if (!is.null(assignments) && nrow(assignments) > 0L) {
      mnodes <- xml2::xml_add_child(s, "matches")
      for (k in seq_len(nrow(assignments))) {
        row <- sp_tab[sp_tab$species_id == assignments$species_id[k], , drop = FALSE]
        if (nrow(row) == 0L || !identical(row$substrate[1], subs$substrate[i])) next
        if (is.na(row$start[1]) || is.na(row$end[1])) next
        mnode <- xml2::xml_add_child(mnodes, "match")
        xml2::xml_set_attr(mnode, "peakMZ", sprintf("%.6f", assignments$apex_mz[k]))
        if ("mz_theo" %in% names(assignments)) {
          xml2::xml_set_attr(mnode, "calcMZ", sprintf("%.6f", assignments$mz_theo[k]))
        }
        xml2::xml_set_attr(mnode, "sequenceRange",
                           sprintf("%d-%d", row$start[1], row$end[1]))
        if ("max_intensity" %in% names(assignments)) {
          xml2::xml_set_attr(mnode, "peakIntensity",
                             sprintf("%.6f", assignments$max_intensity[k]))
        }
        if (charge && "charge" %in% names(assignments) &&
            !is.na(assignments$charge[k])) {
          xml2::xml_set_attr(mnode, "charge", assignments$charge[k])
        }
        if ("formula" %in% names(assignments) && !is.na(assignments$formula[k])) {
          xml2::xml_set_attr(mnode, "formula", assignments$formula[k])
        }
        lab <- if ("label" %in% names(assignments) && !is.na(assignments$label[k])) {
          assignments$label[k]
        } else {
          assignments$species[k]
        }
        xml2::xml_set_text(mnode, lab)
      }
    }
  }
  xml2::write_xml(doc, file = file, encoding = "utf-8", options = "format")
  invisible(file)
}

#' Write a table as TSV
#'
#' @param x A data frame or tibble.
#' @param file Character, output path.
#' @param drop_list_cols Logical, silently drop list columns (they cannot be
#'   written as flat text).
#'
#' @return Invisibly, `file`.
#' @export
write_tsv <- function(x, file, drop_list_cols = TRUE) {
  if (!is.data.frame(x)) rlang::abort("`x` must be a data frame.")
  if (drop_list_cols) {
    x <- x[, !vapply(x, is.list, logical(1)), drop = FALSE]
  }
  utils::write.table(x, file = file, sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "NA")
  invisible(file)
}

#' Write the species table as TSV
#'
#' @param species A `species_table`.
#' @param file Character, output path.
#'
#' @return Invisibly, `file`.
#' @export
write_species_table <- function(species, file) {
  write_tsv(as.data.frame(species), file)
}

#' Tag peaklist peaks with envelope grouping
#'
#' Adds `group` (envelope ID), `isotope` (index relative to the monoisotopic
#' peak) and `charge` to each `<peak>` that belongs to an envelope, so mMass can
#' display and deisotope the peaks as groups.
#'
#' @param file Character, path to an MSD file.
#' @param envelopes An `ms_envelopes` object.
#' @param spectrum_id Character, which spectrum's peaks to tag.
#'
#' @return Invisibly, `file`.
#' @noRd
set_msd_peak_groups <- function(file, envelopes, spectrum_id, charge = TRUE) {
  doc <- xml2::read_xml(file, options = "NOBLANKS")
  nodes <- xml2::xml_find_all(doc, "//peaklist/peak")
  if (length(nodes) == 0) return(invisible(file))
  e <- envelopes[envelopes$spectrum_id == spectrum_id, , drop = FALSE]
  if (nrow(e) == 0) return(invisible(file))
  for (node in nodes) {
    mz <- suppressWarnings(as.numeric(xml2::xml_attr(node, "mz")))
    if (is.na(mz)) next
    hit <- which(mz >= e$mz_first - 0.01 & mz <= e$mz_last + 0.01)
    if (length(hit) == 0) next
    j <- hit[which.min(abs(e$mono_mz[hit] - mz))]
    xml2::xml_set_attr(node, "group", e$envelope_id[j])
    iso <- round((mz - e$mono_mz[j]) / isotope_spacing())
    xml2::xml_set_attr(node, "isotope", max(0L, as.integer(iso)))
    if (charge && "charge" %in% names(e)) {
      xml2::xml_set_attr(node, "charge", e$charge[j])
    }
  }
  xml2::write_xml(doc, file = file, encoding = "utf-8", options = "format")
  invisible(file)
}

#' Set or remove the polarity attribute of an MSD spectrum
#' @noRd
set_msd_polarity <- function(file, polarity) {
  doc <- xml2::read_xml(file, options = "NOBLANKS")
  node <- xml2::xml_find_first(doc, "//spectrum")
  if (inherits(node, "xml_missing")) return(invisible(file))
  if (is.null(polarity) || is.na(polarity)) {
    xml2::xml_set_attr(node, "polarity", NULL)
  } else {
    xml2::xml_set_attr(node, "polarity", as.integer(sign(polarity)))
  }
  xml2::write_xml(doc, file = file, encoding = "utf-8", options = "format")
  invisible(file)
}
