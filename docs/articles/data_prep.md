# 1. Data preparation and trailing edge

## Setup and loading example data

haldaneR includes a virtual-species dataset for the Pampa/Uruguayan
savanna ecoregion under baseline and future (MPI-ESM1-2-HR, SSP5-8.5,
2081–2100) climate conditions in inst/extdata/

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
```

## Preview required inputs to run the whole workflow

Before running data_rescue(), here is how the baseline and future
ecological niche model outputs look across the accessible area (Pampa).
Notice the contraction in suitable area between T0 and T1, which defines
the trailing edge.

IMPORTANT: Ensure that you use outputs from rigorously developed
ecological niche models (ENMs), as subsequent analyses will depend on
these models. Furthermore, the “trailing edge” should reflect areas
where potential populations are presumed to currently exist. In other
words, do not include areas of loss located too far from the species’
known distribution, as it makes no sense to estimate the potential for
evolutionary rescue in such regions.

``` r

old_par <- graphics::par(no.readonly = TRUE)
graphics::par(mfrow = c(2, 2), mar = c(2.5, 2.5, 2.5, 3.5))

terra::plot(pred_rast$suitability_trunc,
            main = "Suitability (baseline)", axes = FALSE, box = TRUE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(pred_585_rast$suitability_trunc,
            main = "Suitability (2081-2100 SSP5-8.5)", axes = FALSE, box = TRUE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(binary_rast,
            col = c("#d9d9d9", "#15616d"),
            main = "Potential Distribution (baseline)",
            axes = FALSE, box = TRUE, legend = FALSE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(binary_rast_585,
            col = c("#d9d9d9", "#15616d"),
            main = "Potential Distribution (2081-2100 SSP5-8.5)",
            axes = FALSE, box = TRUE, legend = FALSE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)
```

![](data_prep_files/figure-html/enm-preview-1.png)

``` r

graphics::par(old_par)
```

## Organize simulation inputs with data_rescue()

Combine occurrence records, environmental layers (T0 and T1), and
suitability outputs into the data frame expected by the downstream
functions.

``` r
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

head(dr_res)
#>             x         y bio_1_T0 bio_12_T0 suitability_T0 binary_T0 presence
#> 67  -52.87500 -27.45833 18.22867      1919              0         0        0
#> 68  -52.79167 -27.45833 18.34100      1902              0         0        0
#> 69  -52.70833 -27.45833 18.45596      1880              0         0        0
#> 70  -52.62500 -27.45833 17.80446      1902              0         0        0
#> 158 -53.54167 -27.54167 19.05862      1876              0         0        0
#> 159 -53.45833 -27.54167 18.74892      1896              0         0        0
#>     bio_1_T1 bio_12_T1 suitability_T1 binary_T1     species
#> 67      22.1    2224.3              0         0 Lorem_ipsum
#> 68      22.2    2213.4              0         0 Lorem_ipsum
#> 69      22.4    2192.5              0         0 Lorem_ipsum
#> 70      21.7    2221.9              0         0 Lorem_ipsum
#> 158     23.0    2148.3              0         0 Lorem_ipsum
#> 159     22.7    2173.8              0         0 Lorem_ipsum
```

## Identify the trailing edge with trailing_edge()

Compare baseline (T0) and future (T1) binary geographic range maps to
inspect areas of stability, expansion (i.e., leading edge), and
contraction (i.e., trailing edge)

``` r

te_res <- trailing_edge(
  binary_T0    = binary_rast,
  binary_T1    = binary_rast_585,
  boundaries = pampa,
  save_rasters = FALSE
)
```

![](data_prep_files/figure-html/trailing-edge-1.png)

## Saving outputs locally

In your own projects, set write_file = TRUE in data_rescue() and
save_rasters = TRUE in trailing_edge() with your desired output
directory (e.g., out_dir = “Results/”).
