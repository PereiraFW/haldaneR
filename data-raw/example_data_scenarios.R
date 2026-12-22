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

# Vector and occurrences
pampa                   <- terra::vect(file.path(ext_dir, "pampa.gpkg"))
occ                     <- utils::read.csv(file.path(ext_dir, "occ.csv"))

old_par <- graphics::par(no.readonly = TRUE)
graphics::par(mfrow = c(2, 3), mar = c(2.5, 2.5, 2.5, 3.5))

# Row 1: Continuous suitability
terra::plot(pred_rast$suitability_trunc,
            main = "Suitability (Baseline)", axes = FALSE, box = TRUE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(pred_245_rast$suitability_trunc,
            main = "Suitability (MPI SSP2-4.5)", axes = FALSE, box = TRUE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(pred_585_rast$suitability_trunc,
            main = "Suitability (MPI SSP5-8.5)", axes = FALSE, box = TRUE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

plot.new()

terra::plot(pred_hadgem3_245_rast$suitability_trunc,
            main = "Suitability (HadGEM3 SSP2-4.5)", axes = FALSE, box = TRUE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(pred_hadgem3_585_rast$suitability_trunc,
            main = "Suitability (HadGEM3 SSP5-8.5)", axes = FALSE, box = TRUE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

# Row 2: Binary potential distribution
terra::plot(binary_rast,
            col = c("#d9d9d9", "#15616d"),
            main = "Binary (Baseline)",
            axes = FALSE, box = TRUE, legend = FALSE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(binary_rast_245,
            col = c("#d9d9d9", "#15616d"),
            main = "Binary (MPI SSP2-4.5)",
            axes = FALSE, box = TRUE, legend = FALSE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(binary_rast_585,
            col = c("#d9d9d9", "#15616d"),
            main = "Binary (MPI SSP5-8.5)",
            axes = FALSE, box = TRUE, legend = FALSE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

plot.new()

terra::plot(binary_rast_hadgem3_245,
            col = c("#d9d9d9", "#15616d"),
            main = "Binary (HadGEM3 SSP2-4.5)",
            axes = FALSE, box = TRUE, legend = FALSE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

terra::plot(binary_rast_hadgem3_585,
            col = c("#d9d9d9", "#15616d"),
            main = "Binary (HadGEM3 SSP5-8.5)",
            axes = FALSE, box = TRUE, legend = FALSE)
terra::plot(pampa, col = NA, border = "black", lwd = 0.4, add = TRUE)

graphics::par(old_par)

#

# MPI-ESM1-2-HR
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

# HadGEM3-GC31-LL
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

#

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

te_summary_all <- do.call(rbind, lapply(te_res, `[[`, "summary"))
rownames(te_summary_all) <- NULL
te_summary_all

#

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
names(fit_landscape2D) <- names(dr_list)

#

mser_multivar_res <- run_multivar_rescue(
  data_rescue = dr_list,
  var_name    = c("bio_1", "bio_12"),
  landscape   = fit_landscape2D,
  nsim        = 200,
  lambda      = c(1, 1.5),
  FST         = c(0.1, 0.15),
  k           = c(0.45, 0.55),
  sd_source   = "binary_T0",
  seed        = 21
)

saveRDS(mser_multivar_res, "vignettes/data-objects/mser_multivar_all.rds")

#

post_multi <- summ_multivar_rescue(
  rescue_res    = mser_multivar_res,
  data_rescue   = dr_list,
  template_rast = bios[[1]],
  boundaries    = pampa,
  write_files   = FALSE,
  plot          = TRUE
)

areas_all <- do.call(rbind, lapply(names(post_multi), function(scen) {
  df <- post_multi[[scen]]$areas
  df$scenario <- scen
  df
}))
rownames(areas_all) <- NULL
areas_all

#

plot_multivar_rescue(
  post_multi  = post_multi,
  data_rescue = dr_list,
  var_name    = c("bio_1", "bio_12"),
  boundaries  = pampa,
  xlab        = "Mean annual temperature (bio 1)",
  ylab        = "Mean annual precipitation (bio 12)",
  ell         = ell,
  jitter      = TRUE,
  seed        = 21,
  save_plot   = FALSE
)

## consensus across all GCMs and SSPs

comp_res <- compare_scenarios(
  post_res      = post_multi,
  boundary_vect = pampa,
  plot          = TRUE,
  write_files   = FALSE
)

# Inspect combined area summary across all 4 scenarios
comp_res$areas_all

# Separated by SSP
# Consensus for SSP2-4.5 (MPI-ESM1-2-HR vs HadGEM3-GC31-LL)
comp_ssp245 <- compare_scenarios(
  post_res      = post_multi[c("MPI_SSP245", "HadGEM3_SSP245")],
  boundary_vect = pampa,
  plot          = TRUE,
  write_files   = FALSE,
  tag           = "multivar_SSP245"
)

# Consensus for SSP5-8.5 (MPI-ESM1-2-HR vs HadGEM3-GC31-LL)
comp_ssp585 <- compare_scenarios(
  post_res      = post_multi[c("MPI_SSP585", "HadGEM3_SSP585")],
  boundary_vect = pampa,
  plot          = TRUE,
  write_files   = FALSE,
  tag           = "multivar_SSP585"
)

