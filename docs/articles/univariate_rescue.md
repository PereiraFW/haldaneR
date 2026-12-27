# 2. Univariate evolutionary rescue

## Simulate evolutionary rescue for each trait independently

This section is for cases in which the objective is to run evolutionary
rescue simulations for just one environmentally associated trait or for
multiple independent traits (i.e., without considering correlations
between/among traits).

``` r

library(haldaneR)
library(terra)

ext_dir <- system.file("extdata", package = "haldaneR")

bios            <- terra::rast(file.path(ext_dir, "bios.tif"))
bios_585        <- terra::rast(file.path(ext_dir, "bios_585.tif"))
pred_rast       <- terra::rast(file.path(ext_dir, "pred_rast.tif"))
pred_585_rast   <- terra::rast(file.path(ext_dir, "pred_585_rast.tif"))
binary_rast     <- terra::rast(file.path(ext_dir, "binary_rast.tif"))
binary_rast_585 <- terra::rast(file.path(ext_dir, "binary_rast_585.tif"))
pampa           <- terra::vect(file.path(ext_dir, "pampa.gpkg"))
occ             <- readRDS(file.path(ext_dir, "occ.rds"))
ell             <- readRDS(file.path(ext_dir, "ell_niche.rds"))

dr_res <- data_rescue(
  occ            = occ,
  x              = "x",
  y              = "y",
  species        = unique(occ$species),
  var_T0         = bios,
  var_T1         = bios_585,
  suitability_T0 = pred_rast$suitability_trunc,
  suitability_T1 = pred_585_rast$suitability_trunc,
  binary_T0      = binary_rast,
  binary_T1      = binary_rast_585,
  write_file     = FALSE
)
```

## Estimate stabilizing selection fitness landscape

Compute univariate stabilizing selection widths ($`\omega^2`$)
independently for bio_1 and bio_12. The fitness landscape is calculated
based on the full-width at quarter maximum, “quarter-max” (default), a
moderate stabilizing selection, or on the full-width at half maximum,
“half-max”, a stronger stabilizing selection (narrower tolerances).

``` r

fit_landscape <- uni_fit_landscape(
  data_rescue = dr_res,
  var_name    = c("bio_1", "bio_12"),
  full_width  = "quarter-max",
  write_file  = FALSE,
  save_plot   = FALSE
)
```

![](univariate_rescue_files/figure-html/uni-landscape-1.png)

``` r

fit_landscape_hm <- uni_fit_landscape(
  data_rescue = dr_res,
  var_name    = c("bio_1", "bio_12"),
  full_width  = "half-max",
  write_file  = FALSE,
  save_plot   = FALSE
)
```

![](univariate_rescue_files/figure-html/uni-landscape-2.png)

## Run univariate evolutionary rescue simulations

Runs evolutionary rescue simulations independently for each
environmentally associated trait across the trailing edge. If ranges are
specified for any active evolutionary/demographic parameter (or when
`sd_source = "both"`), the equations run following a Monte Carlo
approach by randomly sampling values within those ranges across `nsim`
iterations (spatially autocorrelated when `spatial_autocorr = TRUE`, or
independently when `spatial_autocorr = FALSE`). If all active parameters
are defined as fixed scalars (and `sd_source = "binary_T0"`), the
equations run deterministically just once (`nsim = 1`), skipping spatial
field generation. Supports either a single scenario (`data.frame`) or
multiple GCM/SSP/time-horizon scenarios (named `list` of `data.frame`s
from
[`data_rescue()`](https://pereirafw.github.io/haldaneR/reference/data_rescue.md)).

When multiple scenarios are provided with at least one ranged parameter
and `spatial_autocorr = TRUE`, the sparse spatial autocorrelation
operator (`A = I - rho * W`) and the shared spatially correlated
parameter fields (`h2`, `FST`, `b`, `k`, `g`) are solved **once** across
the union of all suitable cells and reused across every scenario.

``` r

mser_univar_res <- run_univar_rescue(
  data_rescue = dr_res,
  landscape = fit_landscape,
  var_name    = c("bio_1", "bio_12"),
  nsim        = 200, # number of simulations (considering ranges of parameters)
  spatial_autocorr = TRUE, # generate parameter values with spatial autocorrelation
  rho = 0.5, # strength of autocorrelation structure
  neigh = 10, # number of neighboring cells
  lambda = c(1, 1.5), # min and max intrinsic growth rates
  h2 = c(0.2, 0.4), # heritability of the trait (equal for each trait)
  FST = c(0.1, 0.15), # Fixation index (decreases population tolerances)
  use_plasticity = TRUE, # run equation considering phenotypic plasticity
  b = c(0.1, 0.4), # linear reaction norm of phenotypic plasticity 
  k = c(0.45, 0.55), # cost of plasticity (moderate)
  g = c(60, 75), # number of generations (about one per year from 2020 to 2081-2100)
  sd_source  = "binary_T0", # phenotypic SDs are obtained from binary range in baseline
  seed = 21
)
```

## Summarize simmulation results

Summarize and map univariate evolutionary rescue outputs

``` r

post_res <- summ_univar_rescue(
  rescue_res    = mser_univar_res,
  data_rescue   = dr_res,
  template_rast = bios[[1]],
  var_name      = c("bio_1", "bio_12"),
  boundaries = pampa,
  write_files   = FALSE,
  plot          = TRUE
)
```

![](univariate_rescue_files/figure-html/univar-summ-1.png)![](univariate_rescue_files/figure-html/univar-summ-2.png)

    #> Full 'b' and 'k' matrices not stored (keep_sims = FALSE); using lambda_max for 'rTrailTotal_lambda'.

    post_res$areas
    #>          rescue     area      perc
    #> 1         bio_1 11883.59  8.390079
    #> 2        bio_12 68240.61 48.179386
    #> 3 all_variables 11883.59  8.390079

## Plot evolutionary rescue in environmental and geographic spaces

Let’s visualize where in the environmental and geographic spaces there
are potential for evolutionary rescue for each one of the two niche
dimensions considered, as well as overlapping areas in both E and G
spaces. We’re plotting the niche ellipsoid because the example is based
on a virtual species that we know the “true” fundamental niche.

``` r

plot_univar_rescue(
  post_res    = post_res,
  data_rescue = dr_res,
  var_name    = c("bio_1", "bio_12"),
  boundaries  = pampa,
  xlab        = "Mean annual temperature (bio 1) - 2081-2100 SSP5-8.5",
  ylab        = "Mean annual precipitation (bio 12)\n2081-2100 SSP5-8.5",
  ell         = ell,
  jitter      = TRUE,
  seed        = 21,
  save_plot   = FALSE
)
```

![](univariate_rescue_files/figure-html/univar-plot-1.png)
