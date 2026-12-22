# Prepare Spatial Data for Evolutionary Rescue Simulations

Validates, aggregates, and converts present (\`T0\`) and future (\`T1\`)
environmental variables, continuous suitability, and binary suitable
rasters, and optional species occurrence records, into standardized
\`data.frame\` objects ready for \`uni_fit_landscape()\`,
\`multi_fit_landscape()\`, \`run_univar_rescue()\`, and
\`run_multivar_rescue()\`.

## Usage

``` r
data_rescue(
  occ = NULL,
  x = "x",
  y = "y",
  species = NULL,
  var_T0,
  var_T1,
  suitability_T0,
  suitability_T1,
  binary_T0,
  binary_T1,
  res = NULL,
  write_file = FALSE,
  out_dir = NULL,
  seed = 21
)
```

## Arguments

- occ:

  Optional \`data.frame\` containing species occurrence coordinates. If
  provided, occurrences are rasterized into a binary \`presence\` column
  (\`1\` = presence, \`0\` = absence). Default is \`NULL\`.

- x:

  Character string naming the longitude/x-coordinate column in \`occ\`.
  Default is \`"x"\`.

- y:

  Character string naming the latitude/y-coordinate column in \`occ\`.
  Default is \`"y"\`.

- species:

  Optional character string specifying the species name, added as a
  \`species\` column in the output \`data.frame\`(s). Default is
  \`NULL\`.

- var_T0:

  A \`terra::SpatRaster\` with one or more environmental variable layers
  for the baseline/present period (\`T0\`).

- var_T1:

  Either a single \`terra::SpatRaster\` (one scenario) or a named
  \`list\` of \`terra::SpatRaster\` objects (multiple GCM/SSP scenarios)
  for the future period (\`T1\`). Layer names should match \`var_T0\`.

- suitability_T0:

  A single-layer \`terra::SpatRaster\` of habitat suitability for
  \`T0\`.

- suitability_T1:

  Either a single \`terra::SpatRaster\` or a named \`list\` of
  \`terra::SpatRaster\` objects matching the names of \`var_T1\`.

- binary_T0:

  A single-layer \`terra::SpatRaster\` of the binary suitable range
  (\`1\` = suitable, \`0\` = unsuitable) for \`T0\`.

- binary_T1:

  Either a single \`terra::SpatRaster\` or a named \`list\` of
  \`terra::SpatRaster\` objects matching the names of \`var_T1\`.

- res:

  Optional numeric scalar (square cells) or 2-element vector \`c(xres,
  yres)\` specifying a coarser target spatial resolution for
  aggregation, expressed in the \*\*same units (CRS) as the input
  rasters\*\* (e.g., decimal degrees for lon/lat rasters, or meters for
  projected rasters).Continuous layers (\`var\`, \`suitability\`) are
  aggregated with \`fun = "mean"\`, and binary range maps (\`binary\`)
  with \`fun = "max"\`. Throws an error if finer than the original
  raster resolution.

- write_file:

  Logical; if \`TRUE\`, saves the output as an \`.RDS\` file
  (\`data_rescue.RDS\`) inside \`out_dir\`. Default is \`FALSE\`.

- out_dir:

  Character path to the output directory. Required when \`write_file =
  TRUE\`.

- seed:

  Optional integer seed reserved for reproducibility. Default is \`21\`.

## Value

If a single \`T1\` scenario is provided, returns a \`data.frame\` with
columns \`x\`, \`y\`, \`\<var\>\_T0\`, \`\<var\>\_T1\`,
\`suitability_T0\`, \`suitability_T1\`, \`binary_T0\`, \`binary_T1\`,
and (when supplied) \`presence\`, \`species\`, and \`scenario\`. If
multiple \`T1\` scenarios are provided as named lists, returns a named
\`list\` of such \`data.frame\`s—one per scenario.

## Details

Supports either a single future scenario (\`SpatRaster\` inputs) or
multiple future scenarios (named \`list\`s of \`SpatRaster\` objects,
such as different GCMs or SSPs).
