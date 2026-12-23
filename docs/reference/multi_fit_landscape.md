# Estimate multivariate adaptive landscape covariance matrix (Omega), considering correlations between/among environmentally associated traits

Computes 1D adaptive landscape widths (\\\omega^2\\) for each variable
in \`var_name\` and pairwise 2D kernel density surfaces
(\`MASS::kde2d\`) for every unique pair of variables pooled across
suitable areas in \`T0\` and \`T1\` (\`binary_T0 == 1 \| binary_T1 ==
1\`), assembling the full \\n \times n\\ adaptive landscape covariance
matrices (\`omega_matrix\` and \`omega_raw\`).

## Usage

``` r
multi_fit_landscape(
  data_rescue,
  var_name,
  group_label = "range",
  full_width = c("half-max", "quarter-max"),
  h_fact = 2,
  grid_n = 200,
  plot = TRUE,
  save_plot = FALSE,
  write_file = FALSE,
  out_dir = NULL,
  fig_dir = NULL
)
```

## Arguments

- data_rescue:

  A \`data.frame\` or named \`list\` of \`data.frame\`s returned by
  \`data_rescue()\`, containing \`binary_T0\`, \`binary_T1\`, and
  \`\<var\>\_T0\` / \`\<var\>\_T1\` columns.

- var_name:

  Character vector of at least 2 environmental variable base names
  (e.g., \`c("bio_1", "bio_12")\` or \`c("bio_1", "bio_12", "bio_4")\`).

- group_label:

  Character label appended to plot subtitles (default: \`"range"\`).
  When multiple scenarios are supplied, each scenario name is appended
  automatically.

- full_width:

  Character string specifying the density threshold: \`"half-max"\`
  (default; \\0.5 \times \max(f)\\) or \`"quarter-max"\` (\\0.25 \times
  \max(f)\\). \`half-max\` represent a stronger stabilizing selection,
  while \`quarter-max\` returns a wider width, moderate stabilizing
  selecetion.

- h_fact:

  Numeric multiplier applied to \`MASS::bandwidth.nrd()\` smoothing
  bandwidths (default: \`2\`).

- grid_n:

  Integer grid resolution per axis for \`MASS::kde2d()\` (default:
  \`200\`).

- plot:

  Logical; if \`TRUE\` (default), draws a 2D density plot for each
  variable pair.

- save_plot:

  Logical; if \`TRUE\`, saves each pairwise 2D density plot as a 600 DPI
  PNG inside \`fig_dir\`. Default is \`FALSE\`.

- write_file:

  Logical; if \`TRUE\`, saves the returned list as
  \`multi_fit_landscape.RDS\` inside \`out_dir\`. Default is \`FALSE\`.

- out_dir:

  Character path to the data output directory. Required when
  \`write_file = TRUE\`.

- fig_dir:

  Character path to the figure output directory. Required when
  \`save_plot = TRUE\`.

## Value

For a single scenario, returns a list containing \`omega_matrix\`,
\`omega_raw\`, \`cor_matrix\`, \`w2\`, \`optima\`, \`peaks\`,
\`var_details\`, and \`pairs\`. For multiple scenarios, returns a named
\`list\` of such lists—one per scenario.

## Details

Supports either a single \`data.frame\` (one scenario) or a named
\`list\` of \`data.frame\`s returned by \`data_rescue()\` (multiple
GCM/SSP/time-horizon scenarios), computing a separate adaptive landscape
per scenario.
