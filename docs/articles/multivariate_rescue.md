# 3. Multivariate evolutionary rescue

## Simulate evolutionary rescue for each trait independently

Run multivariate evolutionary rescue simulations for correlated
environmentally associated traits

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
occ             <- utils::read.csv(file.path(ext_dir, "occ.csv"))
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

## Estimate 2D stabilizing selection fitness landscape ($`\mathbf{\Omega}`$)

Computes 1D adaptive landscape widths () for each variable in `var_name`
and pairwise 2D kernel density surfaces for every unique pair of
variables pooled across suitable areas in `T0` and `T1`, assembling the
full adaptive landscape covariance matrices (`omega_matrix`).

The fitness landscape is calculated based on the full-width at quarter
maximum, “quarter-max” (default), a weaker stabilizing selection, or on
the full-width at half maximum, “half-max”, a stronger stabilizing
selection (narrower tolerances).

``` r

fit_landscape2D <- multi_fit_landscape(
  data_rescue = dr_res,
  var_name    = c("bio_1", "bio_12"),
  full_width  = "quarter-max",
  write_file  = FALSE,
  save_plot   = FALSE
)
```

![](multivariate_rescue_files/figure-html/multi-landscape-1.png)

``` r
fit_landscape2D$omega_matrix
#>            bio_1     bio_12
#> bio_1   13.03228   806.7399
#> bio_12 806.73988 99072.1659

fit_landscape2D_hm <- multi_fit_landscape(
  data_rescue = dr_res,
  var_name    = c("bio_1", "bio_12"),
  full_width  = "half-max",
  write_file  = FALSE,
  save_plot   = FALSE
)
```

![](multivariate_rescue_files/figure-html/multi-landscape-2.png)

``` r
fit_landscape2D_hm$omega_matrix
#>             bio_1     bio_12
#> bio_1    7.706626   341.0602
#> bio_12 341.060183 29943.5113
```

## Run univariate evolutionary rescue simulations

Computes multivariate critical rates of environmental change across two
or more environmental dimensions. If ranges are specified for any active
evolutionary/demographic parameter, the equations run following a Monte
Carlo approach by randomly sampling values within those ranges across
`nsim` iterations (spatially autocorrelated when
`spatial_autocorr = TRUE`, or independently when
`spatial_autocorr = FALSE`). If all active parameters are defined as
fixed scalars, the equations run deterministically just once
(`nsim = 1`), skipping spatial field generation.

When multiple scenarios are provided with at least one ranged parameter
and `spatial_autocorr = TRUE`, the sparse spatial autocorrelation
operator (`A = I - rho * W`) and the shared spatially correlated
parameter fields (`h2`, `FST`, `b`, `k`, `g`) are solved **once** across
the union of all suitable cells and reused across every scenario.

``` r
mser_multivar_res <- run_multivar_rescue(
  data_rescue = dr_res,
  var_name    = c("bio_1", "bio_12"),
  landscape   = fit_landscape2D,
  nsim        = 200,
  lambda      = c(1, 1.5),
  FST         = c(0.1, 0.15),
  k           = c(0.45, 0.55),
  sd_source   = "binary_T0",
  seed        = 21
))
```

## Summarize simmulation results

Summarize and map multivariate evolutionary rescue outputs

``` r

post_multi <- summ_multivar_rescue(
  rescue_res    = mser_multivar_res,
  data_rescue   = dr_res,
  template_rast = bios[[1]],
  boundary_vect = pampa,
  write_files   = FALSE,
  plot          = TRUE
)
```

![](multivariate_rescue_files/figure-html/multivar-summ-1.png)

``` r

post_multi$areas
#>           rescue     area     perc
#> 1 bio_1 + bio_12 7933.184 5.601004
```

## Plot overlap in environmental and geographic space

Let’s visualize where in the environmental and geographic spaces there
are potential for evolutionary rescue for each one of the two niche
dimensions considered, as well as overlapping areas in both E and G
spaces. We’re plotting the niche ellipsoid because the example is based
on a virtual species that we know the “true” fundamental niche.

``` r

plot_multivar_rescue(
  post_multi  = post_multi,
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

![](multivariate_rescue_files/figure-html/multivar-plot-1.png)
