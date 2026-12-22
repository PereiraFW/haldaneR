# Plot Multivariate Evolutionary Rescue in Environmental and Geographic Space

Visualizes where multivariate evolutionary rescue occurs in 2D
environmental space (Panel A) and geographic space (Panel B), optionally
overlaying a niche ellipsoid. Supports single scenarios (\`data.frame\`)
or multiple scenarios (named \`list\` of \`data.frame\`s from
\`data_rescue()\`).

## Usage

``` r
plot_multivar_rescue(
  post_multi,
  data_rescue,
  var_name = c("bio_1", "bio_12"),
  boundaries = NULL,
  xlab = NULL,
  ylab = NULL,
  ylim = NULL,
  ell = NULL,
  jitter = TRUE,
  seed = NULL,
  save_plot = FALSE,
  out_file = "Figures/Fig_EG-space_multidim.png"
)
```

## Arguments

- post_multi:

  Output list returned by \`summ_multivar_rescue()\` (single scenario or
  named \`list\` of scenario results).

- data_rescue:

  The \`data.frame\` or named \`list\` of \`data.frame\`s used in
  \`run_multivar_rescue()\`.

- var_name:

  Character vector of length 2 specifying the two environmental
  variables to plot on the x- and y-axes (e.g., \`c("bio_1",
  "bio_12")\`).

- boundaries:

  Optional \`terra::SpatVector\` polygon boundary for geographic
  context.

- xlab:

  Character label for the x-axis (variable 1 in \`T1\`).

- ylab:

  Character label for the y-axis (variable 2 in \`T1\`).

- ylim:

  Optional numeric vector of length 2 specifying y-axis limits for Panel
  A.

- ell:

  Optional ellipsoid object (or named list of ellipsoid objects matching
  \`names(data_rescue)\`) containing \`\$cov_matrix\`, \`\$centroid\`,
  and \`\$cl\` (confidence level) to overlay an environmental niche
  ellipse in Panel A. Just make sense when working with virtual species,
  as we really know how the ellipsoid is

- jitter:

  Logical; if \`TRUE\` (default), adds uniform jitter equal to half the
  minimum non-zero step size of each variable to remove rounding
  banding.

- seed:

  Optional integer seed for reproducible jittering.

- save_plot:

  Logical; if \`TRUE\`, saves the two-panel figure(s) as 600 DPI PNG(s).

- out_file:

  File path used when \`save_plot = TRUE\`.

## Value

Invisibly returns the cleaned environmental plotting \`data.frame\`
(single scenario) or a named \`list\` of \`data.frame\`s (multiple
scenarios).

## Details

When 3 or more traits are modeled, call \`plot_multivar_rescue()\`
separately for each trait pair of interest.
