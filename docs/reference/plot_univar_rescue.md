# Plot Univariate Evolutionary Rescue Overlap in Environmental and Geographic Space

Plot Univariate Evolutionary Rescue Overlap in Environmental and
Geographic Space

## Usage

``` r
plot_univar_rescue(
  post_res,
  data_rescue,
  var_name = c("bio_1", "bio_12"),
  boundaries = NULL,
  xlab = NULL,
  ylab = NULL,
  ylim = NULL,
  jitter = TRUE,
  seed = NULL,
  save_plot = FALSE,
  out_file = "Figures/Fig_univar_rescue.png",
  ell = NULL
)
```

## Arguments

- post_res:

  Output list returned by \`summ_univar_rescue()\` (single scenario or
  named \`list\` of scenario results).

- data_rescue:

  The \`data.frame\` or named \`list\` of \`data.frame\`s used in
  \`run_univar_rescue()\`.

- var_name:

  Character vector of length 1 or 2 specifying the environmental
  variable(s) to plot (e.g., \`"bio_1"\` or \`c("bio_1", "bio_12")\`).
  When 3 or more traits are modeled, call \`plot_univar_rescue()\`
  separately for each trait pair of interest.

- boundaries:

  Optional \`terra::SpatVector\` polygon boundary for geographic
  context.

- xlab:

  Character label for the x-axis (variable 1 in \`T1\`).

- ylab:

  Character label for the y-axis (variable 2 in \`T1\` for 2D plots, or
  \`"Density"\` for 1D plots).

- ylim:

  Optional numeric vector of length 2 specifying y-axis limits.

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

- ell:

  Optional ellipsoid object (or named list of ellipsoid objects matching
  \`names(data_rescue)\`) containing \`\$cov_matrix\`, \`\$centroid\`,
  and \`\$cl\` to overlay on the 2D environmental space panel. Just make
  sense when working with virtual species, as we really know how the
  ellipsoid is

## Value

Invisibly returns the cleaned environmental plotting \`data.frame\`
(single scenario) or a named \`list\` of \`data.frame\`s (multiple
scenarios).
