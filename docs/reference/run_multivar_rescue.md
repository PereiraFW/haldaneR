# Run spatially explicit multivariate evolutionary rescue simulations

Computes multivariate critical rates of environmental change across two
or more environmental dimensions. If ranges are specified for any active
evolutionary/demographic parameter, the equations run following a Monte
Carlo approach by randomly sampling values within those ranges across
\`nsim\` iterations (spatially autocorrelated when \`spatial_autocorr =
TRUE\`, or independently when \`spatial_autocorr = FALSE\`). If all
active parameters are defined as fixed scalars, the equations run
deterministically just once (\`nsim = 1\`), skipping spatial field
generation.

## Usage

``` r
run_multivar_rescue(
  data_rescue,
  var_name,
  landscape,
  use_scaled_omega = TRUE,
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

  Output list from \`multi_fit_landscape()\` (single scenario or named
  list matching \`data_rescue\`), containing \`\$omega_matrix\` (or
  \`\$omega_raw\`).

- use_scaled_omega:

  Logical; if \`TRUE\` (default), uses \`landscape\$omega_matrix\`.

- sd_source:

  Character string specifying how phenotypic SD (\`sdT0\`) is
  parameterized: currently supports \`"binary_T0"\`.

- occ_col:

  Optional character string naming the occurrence column in
  \`data_rescue\`.

- nsim:

  Integer number of Monte Carlo simulations (default: \`1000\`).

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

  Heritability: scalar, 2-element range, or list per trait.

- FST:

  Fixation index: numeric scalar or 2-element range (default: \`c(0.1,
  0.25)\`).

- use_plasticity:

  Logical; if \`TRUE\` (default), incorporates \`b\` and \`k\`.

- b:

  Reaction norm slope (plasticity): scalar or 2-element range (default:
  \`c(0.1, 0.4)\`).

- k:

  Plasticity cost curvature: scalar or 2-element range (default:
  \`c(0.4, 0.6)\`).

- g:

  Generation count elapsed between \`T0\` and \`T1\`: scalar, 2-element
  range, or list per scenario (default: \`c(60, 75)\`).

- lambda:

  Intrinsic growth rate: scalar or 2-element range (default: \`c(1.1,
  1.3)\`).

- keep_sims:

  Logical; if \`TRUE\`, attaches full trailing-edge simulation matrices.

- verbose:

  Logical; if \`TRUE\` (default), prints progress messages.

- seed:

  Optional integer seed for reproducibility (default: \`21\`).

## Value

For a single scenario, returns a list with \`summary\`, \`cell_stats\`,
\`idx_trailing\`, \`idx_conserv\`, \`n_total\`, \`var_name\`, and (when
\`keep_sims = TRUE\`) \`sims\`. For multiple scenarios, returns a named
\`list\` of such lists—one per scenario.

## Details

When multiple scenarios are provided with at least one ranged parameter
and \`spatial_autocorr = TRUE\`, the sparse spatial autocorrelation
operator (\`A = I - rho \* W\`) and the shared spatially correlated
parameter fields (\`h2\`, \`FST\`, \`b\`, \`k\`, \`g\`) are solved
\*\*once\*\* across the union of all suitable cells and reused across
every scenario.

Supports either a single scenario (\`data.frame\`) or multiple
GCM/SSP/time-horizon scenarios (named \`list\` of \`data.frame\`s from
\`data_rescue()\`).
