# 5. Comparing multiple scenarios

## Compare evolutionary rescue across multiple climate scenarios

In biodiversity forecasting, climate change projections represent a
major source of uncertainty, as we don’t know what is the scenario that
will represent better the future. Thus, different emissions pathways
(SSPs) and Global Circulation Models (GCMs) can be considered in
haldaneR worflow. Here, we illustrate such functionalities by including
two contrasting SSPs (SSP2-4.5 and SSP5-8.5) and two GCMs (MPI-ESM1-2-HR
and HadGEM3-GC31-LL) for the same time horizon (2081-2100).

In haldaneR, bundling future scenarios into named list objects allows
the functions to process all scenarios consistently and efficiently
while sharing the same spatially autocorrelated parameter fields across
replicates.

``` r
library(haldaneR)
library(terra)

ext_dir <- system.file("extdata", package = "haldaneR")

# Baseline (present)
bios                    <- terra::rast(file.path(ext_dir, "bios.tif"))
pred_rast               <- terra::rast(file.path(ext_dir, "pred_rast.tif"))
binary_rast             <- terra::rast(file.path(ext_dir, "binary_rast.tif"))

# MPI-ESM1-2-HR (2081-2100)
bios_245                <- terra::rast(file.path(ext_dir, "bios_245.tif"))
pred_245_rast           <- terra::rast(file.path(ext_dir, "pred_245_rast.tif"))
binary_rast_245         <- terra::rast(file.path(ext_dir, "binary_rast_245.tif"))

bios_585                <- terra::rast(file.path(ext_dir, "bios_585.tif"))
pred_585_rast           <- terra::rast(file.path(ext_dir, "pred_585_rast.tif"))
binary_rast_585         <- terra::rast(file.path(ext_dir, "binary_rast_585.tif"))

# HadGEM3-GC31-LL (2081-2100)
bios_hadgem3_245        <- terra::rast(file.path(ext_dir, "bios_hadgem3_245.tif"))
pred_hadgem3_245_rast   <- terra::rast(file.path(ext_dir, "pred_hadgem3_245_rast.tif"))
binary_rast_hadgem3_245 <- terra::rast(file.path(ext_dir, "binary_rast_hadgem3_245.tif"))

bios_hadgem3_585        <- terra::rast(file.path(ext_dir, "bios_hadgem3_585.tif"))
pred_hadgem3_585_rast   <- terra::rast(file.path(ext_dir, "pred_hadgem3_585_rast.tif"))
binary_rast_hadgem3_585 <- terra::rast(file.path(ext_dir, "binary_rast_hadgem3_585.tif"))

# Vector, occurrences, and niche ellipsoid
pampa <- terra::vect(file.path(ext_dir, "pampa.gpkg"))
occ   <- utils::read.csv(file.path(ext_dir, "occ.csv"))
ell   <- readRDS(file.path(ext_dir, "ell_niche.rds"))
```

## Prepare data objects for all scenarios

Build a data_rescue object for each GCM × SSP combination and combine
them into a single named list (dr_list).

``` r

dr_mpi_245 <- data_rescue(
  occ            = occ,
  x              = "x",
  y              = "y",
  species        = unique(occ$species),
  var_T0         = bios,
  var_T1         = bios_245,
  suitability_T0 = pred_rast$suitability_trunc,
  suitability_T1 = pred_245_rast$suitability_trunc,
  binary_T0      = binary_rast,
  binary_T1      = binary_rast_245,
  write_file     = FALSE
)

dr_mpi_585 <- data_rescue(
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

dr_hadgem3_245 <- data_rescue(
  occ            = occ,
  x              = "x",
  y              = "y",
  species        = unique(occ$species),
  var_T0         = bios,
  var_T1         = bios_hadgem3_245,
  suitability_T0 = pred_rast$suitability_trunc,
  suitability_T1 = pred_hadgem3_245_rast$suitability_trunc,
  binary_T0      = binary_rast,
  binary_T1      = binary_rast_hadgem3_245,
  write_file     = FALSE
)

dr_hadgem3_585 <- data_rescue(
  occ            = occ,
  x              = "x",
  y              = "y",
  species        = unique(occ$species),
  var_T0         = bios,
  var_T1         = bios_hadgem3_585,
  suitability_T0 = pred_rast$suitability_trunc,
  suitability_T1 = pred_hadgem3_585_rast$suitability_trunc,
  binary_T0      = binary_rast,
  binary_T1      = binary_rast_hadgem3_585,
  write_file     = FALSE
)

dr_list <- list(
  MPI_SSP245     = dr_mpi_245,
  MPI_SSP585     = dr_mpi_585,
  HadGEM3_SSP245 = dr_hadgem3_245,
  HadGEM3_SSP585 = dr_hadgem3_585
)
```

## Identify range changes and trailing edges

trailing_edge() natively accepts a named list of future binary rasters,
computing range loss, gain, and stable areas for every scenario in one
call.

``` r

te_res <- trailing_edge(
  binary_T0 = binary_rast,
  binary_T1 = list(
    MPI_SSP245     = binary_rast_245,
    MPI_SSP585     = binary_rast_585,
    HadGEM3_SSP245 = binary_rast_hadgem3_245,
    HadGEM3_SSP585 = binary_rast_hadgem3_585
  ),
  boundaries   = pampa,
  save_rasters = FALSE
)
```

![](compare_scenarios_files/figure-html/trailing-edge-1.png)![](compare_scenarios_files/figure-html/trailing-edge-2.png)![](compare_scenarios_files/figure-html/trailing-edge-3.png)![](compare_scenarios_files/figure-html/trailing-edge-4.png)

``` r

te_summary_all <- do.call(rbind, lapply(te_res, `[[`, "summary"))
rownames(te_summary_all) <- NULL
te_summary_all
#>    value  layer         area        perc       scenario
#> 1      1   loss  59756.91660 23.24983488     MPI_SSP245
#> 2      2   gain  21059.82088  8.19381899     MPI_SSP245
#> 3      3 stable 197263.90491 76.75016512     MPI_SSP245
#> 4      1   loss 141638.61066 55.10783517     MPI_SSP585
#> 5      2   gain  18267.05349  7.10722711     MPI_SSP585
#> 6      3 stable 115382.21085 44.89216483     MPI_SSP585
#> 7      1   loss 121026.25777 47.08811413 HadGEM3_SSP245
#> 8      2   gain  21402.98141  8.32733367 HadGEM3_SSP245
#> 9      3 stable 135994.56374 52.91188587 HadGEM3_SSP245
#> 10     1   loss 254571.42351 99.04700406 HadGEM3_SSP585
#> 11     2   gain     71.60569  0.02785988 HadGEM3_SSP585
#> 12     3 stable   2449.39800  0.95299594 HadGEM3_SSP585
```

## Estimate 2D stabilizing selection fitness landscapes ($`\mathbf{\Omega}`$)

Fit the 2D adaptive landscape (“quarter-max”) for each scenario in
dr_list.

``` r

fit_landscape2D <- lapply(names(dr_list), function(scen) {
  res <- multi_fit_landscape(
    data_rescue = dr_list[[scen]],
    var_name    = c("bio_1", "bio_12"),
    full_width  = "quarter-max",
    write_file  = FALSE,
    save_plot   = FALSE
  )
  graphics::mtext(scen, side = 3, line = 0.5, font = 2)
  res
})
```

![](compare_scenarios_files/figure-html/multi-landscape-1.png)![](compare_scenarios_files/figure-html/multi-landscape-2.png)![](compare_scenarios_files/figure-html/multi-landscape-3.png)![](compare_scenarios_files/figure-html/multi-landscape-4.png)

``` r
names(fit_landscape2D) <- names(dr_list)
```

## Run multivariate evolutionary rescue simulations

When multiple scenarios are provided with at least one ranged parameter
and spatial_autocorr = TRUE, the sparse spatial autocorrelation operator
(A = I - rho \* W) and the shared spatially correlated parameter fields
(h2, FST, b, k, g) are solved once across the union of all suitable
cells and reused across every scenario.

``` r


mser_multivar_all <- run_multivar_rescue(
  data_rescue = dr_list,
  var_name    = c("bio_1", "bio_12"),
  landscape   = fit_landscape2D,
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

## Summarize simulation results

Summarize and map multivariate evolutionary rescue outputs across all
four scenarios.

``` r

post_multi <- summ_multivar_rescue(
  rescue_res    = mser_multivar_all,
  data_rescue   = dr_list,
  template_rast = bios[[1]],
  boundaries    = pampa,
  write_files   = FALSE,
  plot          = TRUE
)
```

![](compare_scenarios_files/figure-html/multivar-summ-1.png)![](compare_scenarios_files/figure-html/multivar-summ-2.png)![](compare_scenarios_files/figure-html/multivar-summ-3.png)![](compare_scenarios_files/figure-html/multivar-summ-4.png)

## Compare scenarios and compute GCM consensus by SSP

se compare_scenarios() to aggregate rescued trailing-edge areas and
build spatial consensus rasters showing where MPI-ESM1-2-HR and
HadGEM3-GC31-LL agree within each SSP pathway:

- consensus_count == 2 (consensus_prop == 1): both GCMs predict rescue.
- consensus_count == 1 (consensus_prop == 0.5): only one GCM predicts
  rescue.
- consensus_count == 0 (consensus_prop == 0): neither GCM predicts

``` r

# Consensus for SSP2-4.5 (MPI-ESM1-2-HR vs HadGEM3-GC31-LL)
comp_ssp245 <- compare_scenarios(
  post_res      = post_multi[c("MPI_SSP245", "HadGEM3_SSP245")],
  boundary_vect = pampa,
  plot          = TRUE,
  write_files   = FALSE,
  tag           = "multivar_SSP245"
)
```

![](compare_scenarios_files/figure-html/compare-ssp245-1.png)![](compare_scenarios_files/figure-html/compare-ssp245-2.png)

``` r

# Consensus for SSP5-8.5 (MPI-ESM1-2-HR vs HadGEM3-GC31-LL)
comp_ssp585 <- compare_scenarios(
  post_res      = post_multi[c("MPI_SSP585", "HadGEM3_SSP585")],
  boundary_vect = pampa,
  plot          = TRUE,
  write_files   = FALSE,
  tag           = "multivar_SSP585"
)
```

![](compare_scenarios_files/figure-html/compare-ssp585-1.png)![](compare_scenarios_files/figure-html/compare-ssp585-2.png)

``` r

areas_by_ssp <- rbind(
  transform(comp_ssp245$areas_all, ssp = "SSP2-4.5"),
  transform(comp_ssp585$areas_all, ssp = "SSP5-8.5")
)
areas_by_ssp
#>         scenario         rescue      area      perc      ssp
#> 1     MPI_SSP245 bio_1 + bio_12  6002.843 10.045437 SSP2-4.5
#> 2 HadGEM3_SSP245 bio_1 + bio_12 18292.823 15.114756 SSP2-4.5
#> 3     MPI_SSP585 bio_1 + bio_12  8447.711  5.964271 SSP5-8.5
#> 4 HadGEM3_SSP585 bio_1 + bio_12     0.000  0.000000 SSP5-8.5
```

## Compare scenarios and compute consensus across GCMs and SSPs

se compare_scenarios() to aggregate rescued trailing-edge areas and
build spatial consensus rasters showing where GCMs and SSPs agree.

- consensus_count == 4 (consensus_prop == 1): all SSPs and GCMs predict
  rescue.
- consensus_count == 3 (consensus_prop == 0.75): three outof four SSPs
  or GCMs.
- consensus_count == 2 (consensus_prop == 0.5): two SSPs or GCMs
- consensus_count == 1 (consensus_prop == 0.25): just one SSP or GCM
- consensus_count == 0 (consensus_prop == 0): neither GCM predicts

``` r

## consensus across all GCMs and SSPs

comp_res <- compare_scenarios(
  post_res      = post_multi,
  boundary_vect = pampa,
  plot          = TRUE,
  write_files   = FALSE
)
```

![](compare_scenarios_files/figure-html/compare-all-1.png)![](compare_scenarios_files/figure-html/compare-all-2.png)

``` r

# Inspect combined area summary across all 4 scenarios
comp_res$areas_all
#>         scenario         rescue      area      perc
#> 1     MPI_SSP245 bio_1 + bio_12  6002.843 10.045437
#> 2     MPI_SSP585 bio_1 + bio_12  8447.711  5.964271
#> 3 HadGEM3_SSP245 bio_1 + bio_12 18292.823 15.114756
#> 4 HadGEM3_SSP585 bio_1 + bio_12     0.000  0.000000
```
