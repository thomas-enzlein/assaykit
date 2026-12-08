#' assaykit: a tidy architecture for MALDI MS assay processing
#'
#' The package is organised in layers. Each layer only calls the layer below it:
#'
#' * **chem** - deterministic masses, compositions, isotope models and species
#'   tables (`R/chem-*.R`).
#' * **io** - reading Bruker flex data and writing MSD/TSV output
#'   (`R/io-*.R`).
#' * **spectra** - preprocessing verbs on `ms_spectra` objects
#'   (`R/spectra-verbs.R`).
#' * **peaks** - peak picking and isotope-envelope detection
#'   (`R/peaks.R`).
#' * **annotate** - matching envelopes against a species table
#'   (`R/annotate.R`).
#' * **quantify** - species intensities, relative amounts and QC
#'   (`R/quantify.R`).
#' * **plot / workflow** - presentation and composition of the verbs
#'   (`R/plot.R`, `R/workflow.R`).
#'
#' Data moves between layers in four validated containers: `ms_spectra`,
#' `ms_peaks`, `ms_envelopes` and `ms_hits` (see `R/types.R`).
#'
#' @keywords internal
#' @import MALDIquant
#' @import MALDIquantForeign
#' @import dplyr
#' @import ggplot2
#' @import tibble
#' @import tidyr
#' @importFrom rlang abort warn inform .data enquo
#' @importFrom xml2 read_xml xml_children xml_name xml_add_child xml_add_sibling write_xml
#' @importFrom utils head
"_PACKAGE"
