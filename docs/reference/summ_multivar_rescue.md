# Summarize and Map Multivariate Evolutionary Rescue Outputs

Summarize and Map Multivariate Evolutionary Rescue Outputs

## Usage

``` r
summ_multivar_rescue(
  rescue_res,
  data_rescue,
  template_rast,
  boundary_vect = NULL,
  lambda = c(1.1, 1.3),
  use_plasticity = TRUE,
  prob_thr = 0.95,
  diff_thr = 0.9,
  write_files = FALSE,
  out_dir = NULL,
  tag = NULL,
  plot = TRUE
)
```

## Arguments

- rescue_res:

  Output list returned by \`run_multivar_rescue()\` (single scenario or
  named \`list\` of scenario results).

- data_rescue:

  The \`data.frame\` or named \`list\` of \`data.frame\`s used in
  \`run_multivar_rescue()\`.

- template_rast:

  A single-layer \`terra::SpatRaster\` matching the spatial grid of
  \`data_rescue\` (e.g., \`suitability_T0\` or \`binary_T0\`).

- boundary_vect:

  Optional \`terra::SpatVector\` boundary for plotting overlays (e.g.,
  \`M\`).

- lambda:

  Numeric scalar or 2-element range matching the \`lambda\` passed to
  \`run_multivar_rescue()\` (default: \`c(1.1, 1.3)\`), used to
  reconstruct mean realized \`lambda\` rasters when \`sims\` are
  available (\`keep_sims = TRUE\`).

- use_plasticity:

  Logical; if \`TRUE\` (default), computes realized \`lambda\` using
  \`b\` and \`k\` (handling \`k = 0\` as zero cost). If \`FALSE\`, sets
  realized \`lambda = lambda_max\`.

- prob_thr:

  Numeric probability threshold for binary rescue classification
  (default: \`0.95\`).

- diff_thr:

  Numeric \`mean - sd\` threshold for binary rescue classification
  (default: \`0.90\`).

- write_files:

  Logical; if \`TRUE\`, saves GeoTIFF rasters and CSV area summary
  tables.

- out_dir:

  Directory path where outputs are saved when \`write_files = TRUE\`.
  When summarizing multiple scenarios, per-scenario subdirectories are
  created automatically.

- tag:

  Optional character suffix appended to output filenames (e.g.,
  \`"sp1"\`).

- plot:

  Logical; if \`TRUE\`, plots output rasters.

## Value

For a single scenario, returns a list containing \`rasters\` (named list
of \`SpatRaster\` objects) and \`areas\` (\`data.frame\` of rescued
trailing-edge area in km² and \`list\` of such lists—one per scenario.
