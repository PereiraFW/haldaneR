# Run spatially explicit univariate evolutionary rescue simulations

Runs evolutionary rescue simulations independently for each
environmentally associated trait across the trailing edge. If ranges are
specified for any active evolutionary/demographic parameter (or when
\`sd_source = "both"\`), the equations run following a Monte Carlo
approach by randomly sampling values within those ranges across \`nsim\`
iterations (spatially autocorrelated when \`spatial_autocorr = TRUE\`,
or independently when \`spatial_autocorr = FALSE\`). If all active
parameters are defined as fixed scalars (and \`sd_source =
"binary_T0"\`), the equations run deterministically just once (\`nsim =
1\`), skipping spatial field generation. Supports either a single
scenario (\`data.frame\`) or multiple GCM/SSP/time-horizon scenarios
(named \`list\` of \`data.frame\`s from \`data_rescue()\`).

## Usage

``` r
run_univar_rescue(
  data_rescue,
  var_name,
  landscape,
  sd_source = c("binary_T0", "both"),
  occ_col = NULL,
  nsim = 1000,
  spatial_autocorr = TRUE,
  rho = 0.9,
  neigh = 10,
  h2 = c(0.2, 0.4),
  FST = c(0.1, 0.25),
  use_plasticity = TRUE,
  b = c(0.1, 0.4),
  k = c(0.4, 0.6),
  g = c(60, 75),
  lambda = c(1.1, 1.3),
  keep_sims = FALSE,
  verbose = TRUE,
  seed = 21
)
```

## Arguments

- data_rescue:

  A \`data.frame\` or named \`list\` of \`data.frame\`s returned by
  \`data_rescue()\`.

- var_name:

  Character vector of variable base names (e.g., \`c("bio_1",
  "bio_12")\`).

- landscape:

  Output list from \`uni_fit_landscape()\` (single scenario or named
  list matching \`data_rescue\`).

- sd_source:

  Character string: \`"binary_T0"\` (default; fixed phenotypic SD per
  variable from \`binary_T0 == 1\`) or \`"both"\` (varies spatially
  between \`binary_T0\` SD and occurrence SD from \`occ_col\`).

- occ_col:

  Character string naming the occurrence column in \`data_rescue\`.
  Required when \`sd_source = "both"\`.

- nsim:

  Integer number of Monte Carlo simulations (default: \`1000\`).
  Automatically overridden to \`1\` if all active parameters are fixed
  scalars and \`sd_source = "binary_T0"\`.

- spatial_autocorr:

  Logical; if \`TRUE\` (default), generates spatially autocorrelated
  parameter fields by solving \`A = I - rho \* W\` across the union of
  suitable cells. If \`FALSE\`, skips the spatial operator and samples
  parameter values independently across cells (\`stats::runif()\`),
  which is much faster for large rasters or quick tests.

- rho:

  Spatial autoregressive coefficient (default: \`0.9\`).

- neigh:

  Neighborhood search radius in coordinate units (default: \`10\`).

- h2:

  Heritability: either a single numeric value (e.g., \`0.3\`), a
  2-element range vector (e.g., \`c(0.2, 0.4)\`), or a list (named by
  \`var_name\` or positional of length \`length(var_name)\`) giving a
  scalar or 2-element range per trait (e.g., \`list(bio_1 = 0.25, bio_12
  = c(0.3, 0.4))\`).

- FST:

  Fixation index: numeric scalar or 2-element range (default: \`c(0.1,
  0.25)\`).

- use_plasticity:

  Logical; if \`TRUE\` (default), incorporates phenotypic plasticity
  (\`b\`) and its cost curvature (\`k\`). If \`FALSE\`, both \`b\` and
  \`k\` are ignored and the equations run without plasticity (\`b = 0\`,
  \`lambda = lambda_max\`).

- b:

  Reaction norm slope (plasticity): numeric scalar or 2-element range
  (default: \`c(0.1, 0.4)\`). Required when \`use_plasticity = TRUE\`
  and must satisfy \\0 \< b \le 1\\.

- k:

  Plasticity cost curvature: numeric scalar or 2-element range (default:
  \`c(0.4, 0.6)\`). Must satisfy \\k \ge 0\\.

- g:

  Generation count elapsed between \`T0\` and \`T1\`: either a single
  numeric scalar (e.g., \`60\`), a 2-element range vector (default:
  \`c(60, 75)\`), or—when running multiple time horizons—a list (named
  by scenario names in \`data_rescue\` or positional of equal length)
  giving a scalar or 2-element range per scenario (e.g.,
  \`list(MPI_2061_2080 = c(40, 50), MPI_2081_2100 = c(60, 75))\`).

- lambda:

  Intrinsic growth rate: numeric scalar or 2-element range (default:
  \`c(1.1, 1.3)\`). Scaled spatially by habitat suitability
  (\`suit_rg\`).

- keep_sims:

  Logical; if \`TRUE\`, attaches full trailing-edge simulation matrices
  under \`sims\`. Default is \`FALSE\` to keep output objects compact.

- verbose:

  Logical; if \`TRUE\` (default), prints progress messages.

- seed:

  Optional integer seed for reproducibility (default: \`21\`).

## Value

For a single scenario, returns a list with \`summary\`, \`cell_stats\`
(a named list of \`data.frame\`s, one per variable in \`var_name\`),
\`idx_trailing\`, \`idx_conserv\`, \`n_total\`, \`var_name\`, and (when
\`keep_sims = TRUE\`) \`sims\` containing \`spatial_shared\` and
\`spatial_vars\`. For multiple scenarios, returns a named \`list\` of
such lists—one per scenario.

## Details

When multiple scenarios are provided with at least one ranged parameter
and \`spatial_autocorr = TRUE\`, the sparse spatial autocorrelation
operator (\`A = I - rho \* W\`) and the shared spatially correlated
parameter fields (\`h2\`, \`FST\`, \`b\`, \`k\`, \`g\`) are solved
\*\*once\*\* across the union of all suitable cells and reused across
every scenario.
