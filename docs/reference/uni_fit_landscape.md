# Estimate adaptive landscape width (omega2) for one or more independent environmentally associated traits (or, ignoring correlation between/among them)

Computes the width of the adaptive landscape (\\\omega^2\\) for one or
more environmental variables from kernel density estimates pooled across
suitable areas in \`T0\` and \`T1\` (\`binary_T0 == 1 \| binary_T1 ==
1\`), using either Full Width at Half Maximum (\`"half-max"\`) or
Quarter Maximum (\`"quarter-max"\`).

## Usage

``` r
uni_fit_landscape(
  data_rescue,
  var_name = "Environmental Variable",
  group_label = "range",
  full_width = c("half-max", "quarter-max"),
  plot = TRUE,
  save_plot = FALSE,
  write_file = FALSE,
  fig_dir = NULL,
  out_dir = NULL
)
```

## Arguments

- data_rescue:

  A \`data.frame\` or named \`list\` of \`data.frame\`s returned by
  \`data_rescue()\`, containing \`binary_T0\`, \`binary_T1\`, and
  \`\<var\>\_T0\` / \`\<var\>\_T1\` columns.

- var_name:

  Character vector of environmental variable base names (e.g.,
  \`c("bio_1", "bio_12")\`).

- group_label:

  Character label appended to plot titles and warning messages (default:
  \`"range"\`). When multiple scenarios are supplied, each scenario name
  is appended automatically.

- full_width:

  Character string specifying the density threshold: \`"half-max"\`
  (default; \\0.5 \times \max(f)\\) or \`"quarter-max"\` (\\0.25 \times
  \max(f)\\). \`half-max\` represent a stronger stabilizing selection,
  while \`quarter-max\` returns a wider width, moderate stabilizing
  selecetion.

- plot:

  Logical; if \`TRUE\` (default), plots histograms with kernel density
  curves and threshold crossings in the active graphics device.

- save_plot:

  Logical; if \`TRUE\`, saves the multi-panel figure as a 600 DPI PNG
  inside \`fig_dir\`. Default is \`FALSE\`.

- write_file:

  Logical; if \`TRUE\`, saves the returned list as an \`.RDS\` file
  inside \`out_dir\`. Default is \`FALSE\`.

- fig_dir:

  Character path to the figure output directory. Required when
  \`save_plot = TRUE\`.

- out_dir:

  Character path to the data output directory. Required when
  \`write_file = TRUE\`.

## Value

For a single scenario, returns a named \`list\` with one element per
variable in \`var_name\` (\`fw\`, \`x_max\`, \`x_opt\`, \`sd_weighted\`,
\`x_left\`, \`x_right\`, \`w2\`). For multiple scenarios, returns a
named \`list\` of such lists—one per scenario.

## Details

Supports either a single \`data.frame\` (one scenario) or a named
\`list\` of \`data.frame\`s returned by \`data_rescue()\` (multiple
GCM/SSP/time-horizon scenarios), computing a separate adaptive landscape
per scenario.
