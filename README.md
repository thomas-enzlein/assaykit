# assaykit

A layered toolkit for MALDI MS assay processing, for both **linear**
(average-mass) and **reflector** (monoisotopic) data. It covers chemistry, I/O,
spectral preprocessing, peak and isotope-envelope detection, species assignment,
relative profiling, export (Bruker MSD, TSV) and plotting, with explicit data
contracts and a provenance record for every processing step.

It is a re-design of the ideas in `AssaySupport`, not a wrapper around it.

## Install

```r
install.packages("assaykit", repos = NULL, type = "source")
```

## Quick start

```r
library(assaykit)

# chemistry: 33 core ions of C99
st <- read_substrates(substrate = "C99") |> species_table()

sp <- read_bruker("20261020_Adam_IPs/TOF", samples = "C99_DMSO_NA_n6_r1") |>
  add_sample_info(parse = "{substrate}_{condition:[^_]+_[^_]+}_n{experiment}_r{replicate}") |>
  process_spectra(st,
    smooth_method = "SavitzkyGolay", smooth_half_window = 5,
    baseline_method = "TopHat",
    internal_standard = "Ab1_28",
    normalize_method = "internal_standard", normalize_tolerance = 2,
    average_by = "sample_id",
    intensity_scale = 1000)

res <- analyse_spectra(sp, st,
  snr = 3, half_window = 5, max_charge = 2L,
  match_window = match_window(da = 2, mode = "avg"),
  internal_standard = "Ab1_28", exclude = "Ab1_28", min_relative = 0.01)

write_assay(res, "out", prefix = "demo_")
plot_profile(res$profile)
```

For reflector data use `match_window(ppm = 15, mode = "mono")` and the
monoisotopic target of the same internal_standard (3261.535). For a whole folder, pool
replicates with `average_by = "condition"`; see `adam_lp_workflow.R`.

## Layers

```
workflow   process_spectra(), analyse_spectra(), write_assay()
metadata   add_sample_info()          (sample sheet, name template, literals)
plot       plot_spectrum(), plot_envelopes(), plot_profile()
quantify   profile_species(), qc_summary(), peak_width(), snr_at()
annotate   match_species(), assign_best(), offset_from_species(), match_window(),
           calibration_report()
peaks      pick_peaks(), find_envelopes()
spectra    smooth / baseline / trim / normalize / rescale / shift /
           recalibrate / average / subset
io         read_bruker(), write_msd(), annotate_msd_file(), write_tsv()
chem       composition(), peptide_mz(), isotope_distribution(),
           read_substrates(), substrate(), species_table(), add_standard()
```

A layer may only call layers below it. Every spectrum-processing verb takes an
`ms_spectra`, returns an `ms_spectra` and appends one provenance record.

## Data contracts

| object | meaning | key invariant |
| --- | --- | --- |
| `ms_spectra` | spectra + sample table | equal lengths, unique `spectrum_id` |
| `ms_peaks` | one row per peak | `(spectrum_id, peak_id)` unique |
| `ms_envelopes` | one row per isotope envelope | `charge >= 1`, `mono_mz` present |
| `ms_hits` | long candidate table | `rank`, `is_best`, `error_ppm` |
| `species_table` | expected ions | unique `species_id`, `mz_mono` and `mz_avg` |
| `match_window` | assignment tolerance | mass convention + ppm/Da + isotope shifts |

## Rules

- `process_spectra()` and `analyse_spectra()` take explicit arguments; `NULL`
  (or `"none"`) skips an optional step.
- `analyse_spectra()` requires a `substrate` column in the sample table and a
  single-substrate run; a sample/chemistry mismatch is an error.
- No absolute concentrations: `profile_species()` returns relative percentages.
  The spiked concentration is metadata for the MSD notes only.
- The MSD carries the species sequences, matches, formulas, FWHM and the
  processing provenance; there is no separate config object to hand over.

## Tests

```r
devtools::test("assaykit")
```

Integration tests run on the supplied data when the folders are found next to
the package; otherwise they are skipped.
