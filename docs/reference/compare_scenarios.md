# Compare Evolutionary Rescue Results Across Multiple Scenarios

Aggregates rescued trailing-edge area tables and builds spatial
consensus rasters (number and proportion of scenarios predicting rescue)
across a named multi-scenario output list returned by
[`summ_univar_rescue()`](https://pereirafw.github.io/haldaneR/reference/summ_univar_rescue.md)
or
[`summ_multivar_rescue()`](https://pereirafw.github.io/haldaneR/reference/summ_multivar_rescue.md).

## Usage

``` r
compare_scenarios(
  post_res,
  var = NULL,
  boundary_vect = NULL,
  plot = TRUE,
  write_files = FALSE,
  out_dir = NULL,
  tag = NULL
)
```

## Arguments

- post_res:

  Named `list` of scenario results returned by
  [`summ_univar_rescue()`](https://pereirafw.github.io/haldaneR/reference/summ_univar_rescue.md)
  or
  [`summ_multivar_rescue()`](https://pereirafw.github.io/haldaneR/reference/summ_multivar_rescue.md)
  (must contain at least 2 scenarios).

- var:

  Optional character string specifying which binary rescue layer to
  aggregate for consensus mapping when `post_res` comes from
  [`summ_univar_rescue()`](https://pereirafw.github.io/haldaneR/reference/summ_univar_rescue.md)
  (e.g., `"bio_1"`). If `NULL` (default), uses `binRescue` for
  multivariate outputs or `binRescue_all` (cells rescued in all modeled
  traits) for univariate outputs.

- boundary_vect:

  Optional
  [`terra::SpatVector`](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  boundary for plotting overlays.

- plot:

  Logical; if `TRUE` (default), plots the consensus map and a grouped
  bar chart of rescued trailing-edge area (%) by scenario.

- write_files:

  Logical; if `TRUE`, saves the combined area CSV and consensus GeoTIFF
  rasters to `out_dir`.

- out_dir:

  Directory path where outputs are saved when `write_files = TRUE`.

- tag:

  Optional character suffix appended to output filenames.

## Value

A named `list` containing:

- `areas_all`: Combined `data.frame` of rescued area (km2 and %) across
  all scenarios.

- `consensus_count`:
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  giving the number of scenarios predicting rescue in each trailing-edge
  cell.

- `consensus_prop`:
  [`terra::SpatRaster`](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  giving the proportion (0 to 1) of scenarios predicting rescue across
  the scenarios where that cell is on the trailing edge.
