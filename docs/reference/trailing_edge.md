# Identify Trailing Edge and Range Changes Between Two Time Periods

Compares present (\`T0\`) and future (\`T1\`) binary species geographic
range rasters to classify cells into range \*\*loss\*\* (trailing edge),
\*\*gain\*\* (leading edge), and \*\*stable\*\* areas, and computes the
area (km²) and percentage of each class relative to the baseline
(\`T0\`) range.

## Usage

``` r
trailing_edge(
  binary_T0,
  binary_T1,
  boundaries = NULL,
  plot_rasters = TRUE,
  save_rasters = FALSE,
  out_dir = NULL
)
```

## Arguments

- binary_T0:

  A single-layer \`terra::SpatRaster\` representing the baseline binary
  range (\`1\` = suitable, \`0\` = unsuitable) for \`T0\`.

- binary_T1:

  Either a single \`terra::SpatRaster\` or a named \`list\` of
  \`terra::SpatRaster\` objects representing future binary range(s) for
  \`T1\`.

- boundaries:

  Optional \`terra::SpatVector\` polygon boundary for geographic
  context.

- plot_rasters:

  Logical; if \`TRUE\`, plots the range change and trailing edge rasters
  side by side. Default is \`TRUE\`.

- save_rasters:

  Logical; if \`TRUE\`, writes \`changes\` and \`trailing_edge\` GeoTIFF
  rasters to \`out_dir\`. Default is \`FALSE\`.

- out_dir:

  Character path to the output directory. Required when \`save_rasters =
  TRUE\`.

## Value

If a single \`binary_T1\` is provided, returns a list containing: -
\`summary\`: a \`data.frame\` with columns \`value\` (\`1\`, \`2\`,
\`3\`), \`layer\` (\`"loss"\`, \`"gain"\`, \`"stable"\`), \`area\`
(km²), and \`perc\` ( the \`T0\` baseline range \`loss + stable\`). -
\`changes_raster\`: \`SpatRaster\` coded \`0\` (unsuitable), \`1\`
(loss), \`2\` (gain), and \`3\` (stable). - \`trailing_edge_raster\`:
binary \`SpatRaster\` (\`1\` = trailing edge / loss, \`0\` = otherwise).
If a named \`list\` is provided for \`binary_T1\`, returns a named
\`list\` of such results—one per scenario.

## Details

Supports either a single \`T1\` scenario (\`SpatRaster\`) or multiple
\`T1\` scenarios (a named \`list\` of \`SpatRaster\` objects, such as
different GCMs or SSPs).
