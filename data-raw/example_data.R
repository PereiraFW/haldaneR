# Code to prepare lightweight example data for `haldaneR` inside `inst/extdata/`

dir.create("inst/extdata", recursive = TRUE, showWarnings = FALSE)
dir.create("data-raw/figures", recursive = TRUE, showWarnings = FALSE)

# Load packages
library(nicheR)
library(terra)
library(geodata)

# Save original plotting parameters
original_par <- par(no.readonly = TRUE)

# Global bioclimatic variables ("bio") at 5 arc-minutes
bio <- worldclim_global(var = "bio", res = 5, path = "data-raw/climate")

# Subset only bio 1 and bio 12
bio <- rast(c("data-raw/climate/wc2.1_5m/wc2.1_5m_bio_1.tif", "data-raw/climate/wc2.1_5m/wc2.1_5m_bio_12.tif"))
bios <- bio[[c("wc2.1_5m_bio_1", "wc2.1_5m_bio_12")]]

# Load the Uruguayan savanna/Pampa ecoregion (WWF) shapefile
# (accessible area of the virtual species)
pampa <- vect("inst/extdata/pampa.gpkg")

# Crop and mask variables
bios <- crop(bios, pampa, mask = TRUE)
names(bios) <- c("bio_1", "bio_12")

par(mfrow = c(1, 2))
plot(bios[[1]], main = "bio 1")
plot(pampa, col = NA, border = "black", add = TRUE)
plot(bios[[2]], main = "bio 12")
plot(pampa, col = NA, border = "black", add = TRUE)
par(mfrow = c(1, 1))

writeRaster(bios, "inst/extdata/bios.tif", overwrite = TRUE)

# Convert raster to data frame (retaining xy coordinates)
bios_df <- as.data.frame(bios, xy = TRUE)
write.csv(bios_df, "inst/extdata/bios_df.csv", row.names = FALSE)

# Define environmental ranges for the virtual species
env_range <- data.frame(
  bio_1  = c(16, 22),
  bio_12 = c(1200, 1600)
)

# Build the ellipsoid
ell <- build_ellipsoid(range = env_range)

# Inspect the allowable covariance range and update covariance
ell$cov_limits
ell <- update_ellipsoid_covariance(ell, c("bio_1-bio_12" = 30))

# Visualize with background data
plot_ellipsoid(
  ell, background = bios_df, dim = c(1, 2), bg_sample = 5000,
  pch = ".", cex_bg = 3, col_bg = "#d9d9d9", lwd = 3,
  col_ell = "#15616d", lty = 6,
  fixed_lims = list(xlim = c(14, 22), ylim = c(800, 2000))
)

nicheR::add_data(
  as.data.frame(t(ell$centroid)),
  x = "bio_1", y = "bio_12",
  pts_col = "#15616d", cex = 2, pch = 18
)

# Save ellipsoid
save_nicheR(ell, file = "inst/extdata/ell_niche.rds", overwrite = TRUE)

# --------------------------------------------------------------------------- #
# Baseline suitability predictions
# --------------------------------------------------------------------------- #

pred_df <- predict(ell, newdata = bios_df[, ell$var_names])

pred_rast <- predict(
  ell,
  newdata = bios[[ell$var_names]],
  include_suitability = TRUE,
  suitability_truncated = TRUE,
  include_mahalanobis = TRUE,
  mahalanobis_truncated = TRUE,
  adjust_truncation_level = 0.99,
  keep_data = TRUE
)
plot(pred_rast)

# Plot suitability in E-space (limits tuned for Pampa virtual species)
plot_ellipsoid(
  ell,
  prediction = pred_df,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  pal = hcl.colors(100, palette = "Viridis"),
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (baseline)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

# Binary suitability
binary_rast <- (pred_rast$suitability_trunc > 0) * 1

terra::plot(
  binary_rast,
  axes = FALSE, box = TRUE,
  col  = c("#d9d9d9", "#15616d"),
  main = "Potential Distribution (baseline)"
)

# Save baseline outputs
write.csv(pred_df, "inst/extdata/pred_df.csv", row.names = FALSE)
writeRaster(pred_rast, "inst/extdata/pred_rast.tif", overwrite = TRUE)
writeRaster(binary_rast, "inst/extdata/binary_rast.tif", overwrite = TRUE)

# --------------------------------------------------------------------------- #
# Future scenario: MPI-ESM1-2-HR SSP5-8.5 (2081-2100)
# --------------------------------------------------------------------------- #

# --------------------------------------------------------------------------- #
# Future scenario: MPI-ESM1-2-HR SSP5-8.5 (2081-2100)
# --------------------------------------------------------------------------- #

MPI_2100_SSP585 <- geodata::cmip6_world(
  model = "MPI-ESM1-2-HR",
  ssp   = "585",
  time  = "2081-2100",
  var   = "bioc",
  res   = 5,
  path = "data-raw/climate"
)

bios_585 <- MPI_2100_SSP585[[c(1, 12)]]
names(bios_585) <- c("bio_1", "bio_12")


# Crop and mask
bios_585 <- crop(bios_585, pampa, mask = TRUE)
plot(bios_585)
writeRaster(bios_585, "inst/extdata/bios_585.tif", overwrite = TRUE)

# Convert raster to data frame (retaining xy coordinates)
bios_585_df <- as.data.frame(bios_585, xy = TRUE)
write.csv(bios_585_df, "inst/extdata/bios_585_df.csv", row.names = FALSE)

# Future predictions
pred_585_df <- predict(ell, newdata = bios_585_df[, ell$var_names])

pred_585_rast <- predict(
  ell,
  newdata = bios_585,
  include_suitability = TRUE,
  suitability_truncated = TRUE,
  include_mahalanobis = TRUE,
  mahalanobis_truncated = TRUE,
  adjust_truncation_level = 0.99,
  keep_data = TRUE
)
plot(pred_585_rast)

# Jittered copy for E-space plotting to avoid rounding banding
pred_585_plot <- pred_585_df
set.seed(42)
pred_585_plot$bio_1  <- pred_585_plot$bio_1  + runif(nrow(pred_585_plot), -0.05, 0.05)
pred_585_plot$bio_12 <- pred_585_plot$bio_12 + runif(nrow(pred_585_plot), -0.05, 0.05)


png("data-raw/figures/Suitability_E-space_scenarios.png",
    units = "in", width = 8, height = 12, res = 600)

par(mfrow = c(2, 1))

plot_ellipsoid(
  ell,
  prediction = pred_df,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  pal = hcl.colors(100, palette = "Viridis"),
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (baseline)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

plot_ellipsoid(
  ell,
  prediction = pred_585_plot,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (2081-2100 SSP585)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

dev.off()

# Binary suitability (future)
binary_rast_585 <- (pred_585_rast$suitability_trunc > 0) * 1

png("data-raw/figures/BinSuit_scenarios.png",
    units = "in", width = 8, height = 12, res = 600)

par(mfrow = c(2, 1))

terra::plot(
  binary_rast,
  axes = FALSE, box = TRUE,
  col  = c("#d9d9d9", "#15616d"),
  main = "Potential Distribution (baseline)"
)

terra::plot(
  binary_rast_585,
  axes = FALSE, box = TRUE,
  col  = c("#d4d4d4", "#15616d"),
  main = "Potential Distribution (2081-2100 SSP5-8.5)"
)

dev.off()

par(mfrow = c(1, 1))

# Save future outputs
write.csv(pred_585_df, "inst/extdata/pred_585_df.csv", row.names = FALSE)
writeRaster(pred_585_rast, "inst/extdata/pred_585_rast.tif", overwrite = TRUE)
writeRaster(binary_rast_585, "inst/extdata/binary_rast_585.tif", overwrite = TRUE)

# --------------------------------------------------------------------------- #
# Future scenario: HadGEM3-GC31-LL SSP5-8.5 (2081-2100)
# --------------------------------------------------------------------------- #

HadGEM3_2100_SSP585 <- geodata::cmip6_world(
  model = "HadGEM3-GC31-LL",
  ssp   = "585",
  time  = "2081-2100",
  var   = "bioc",
  res   = 5,
  path  = "data-raw/climate"
)

HadGEM3_2100_SSP585 <- rast("data-raw/climate/climate/wc2.1_5m/wc2.1_5m_bioc_HadGEM3-GC31-LL_ssp585_2081-2100.tif")

bios_hadgem3_585 <- HadGEM3_2100_SSP585[[c(1, 12)]]
names(bios_hadgem3_585) <- c("bio_1", "bio_12")

# Crop and mask
bios_hadgem3_585 <- crop(bios_hadgem3_585, pampa, mask = TRUE)
plot(bios_hadgem3_585)
writeRaster(bios_hadgem3_585, "inst/extdata/bios_hadgem3_585.tif", overwrite = TRUE)

# Convert raster to data frame (retaining xy coordinates)
bios_hadgem3_585_df <- as.data.frame(bios_hadgem3_585, xy = TRUE)
write.csv(bios_hadgem3_585_df, "inst/extdata/bios_hadgem3_585_df.csv", row.names = FALSE)

# Future predictions
pred_hadgem3_585_df <- predict(ell, newdata = bios_hadgem3_585_df[, ell$var_names])

pred_hadgem3_585_rast <- predict(
  ell,
  newdata = bios_hadgem3_585,
  include_suitability = TRUE,
  suitability_truncated = TRUE,
  include_mahalanobis = TRUE,
  mahalanobis_truncated = TRUE,
  adjust_truncation_level = 0.99,
  keep_data = TRUE
)
plot(pred_hadgem3_585_rast)

# Jittered copy for E-space plotting to avoid rounding banding
pred_hadgem3_585_plot <- pred_hadgem3_585_df
set.seed(42)
pred_hadgem3_585_plot$bio_1  <- pred_hadgem3_585_plot$bio_1  + runif(nrow(pred_hadgem3_585_plot), -0.05, 0.05)
pred_hadgem3_585_plot$bio_12 <- pred_hadgem3_585_plot$bio_12 + runif(nrow(pred_hadgem3_585_plot), -0.05, 0.05)

png("data-raw/figures/Suitability_E-space_HadGEM3_scenarios.png",
    units = "in", width = 8, height = 12, res = 600)

par(mfrow = c(2, 1))

plot_ellipsoid(
  ell,
  prediction = pred_df,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  pal = hcl.colors(100, palette = "Viridis"),
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (baseline)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

plot_ellipsoid(
  ell,
  prediction = pred_hadgem3_585_plot,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (HadGEM3 2081-2100 SSP585)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

dev.off()

# Binary suitability (future)
binary_rast_hadgem3_585 <- (pred_hadgem3_585_rast$suitability_trunc > 0) * 1

png("data-raw/figures/BinSuit_HadGEM3_scenarios.png",
    units = "in", width = 8, height = 12, res = 600)

par(mfrow = c(2, 1))

terra::plot(
  binary_rast,
  axes = FALSE, box = TRUE,
  col  = c("#d9d9d9", "#15616d"),
  main = "Potential Distribution (baseline)"
)

terra::plot(
  binary_rast_hadgem3_585,
  axes = FALSE, box = TRUE,
  col  = c("#d9d9d9", "#15616d"),
  main = "Potential Distribution (HadGEM3 2081-2100 SSP5-8.5)"
)

dev.off()

par(mfrow = c(1, 1))

# Save future outputs
write.csv(pred_hadgem3_585_df, "inst/extdata/pred_hadgem3_585_df.csv", row.names = FALSE)
writeRaster(pred_hadgem3_585_rast, "inst/extdata/pred_hadgem3_585_rast.tif", overwrite = TRUE)
writeRaster(binary_rast_hadgem3_585, "inst/extdata/binary_rast_hadgem3_585.tif", overwrite = TRUE)

# --------------------------------------------------------------------------- #
# Future scenario: MPI-ESM1-2-HR SSP2-4.5 (2081-2100)
# --------------------------------------------------------------------------- #

MPI_2100_SSP245 <- geodata::cmip6_world(
  model = "MPI-ESM1-2-HR",
  ssp   = "245",
  time  = "2081-2100",
  var   = "bioc",
  res   = 5,
  path  = "data-raw/climate"
)

bios_245 <- MPI_2100_SSP245[[c(1, 12)]]
names(bios_245) <- c("bio_1", "bio_12")

# Crop and mask
bios_245 <- crop(bios_245, pampa, mask = TRUE)
plot(bios_245)
writeRaster(bios_245, "inst/extdata/bios_245.tif", overwrite = TRUE)

# Convert raster to data frame (retaining xy coordinates)
bios_245_df <- as.data.frame(bios_245, xy = TRUE)
write.csv(bios_245_df, "inst/extdata/bios_245_df.csv", row.names = FALSE)

# Future predictions
pred_245_df <- predict(ell, newdata = bios_245_df[, ell$var_names])

pred_245_rast <- predict(
  ell,
  newdata = bios_245,
  include_suitability = TRUE,
  suitability_truncated = TRUE,
  include_mahalanobis = TRUE,
  mahalanobis_truncated = TRUE,
  adjust_truncation_level = 0.99,
  keep_data = TRUE
)
plot(pred_245_rast)

# Jittered copy for E-space plotting to avoid rounding banding
pred_245_plot <- pred_245_df
set.seed(42)
pred_245_plot$bio_1  <- pred_245_plot$bio_1  + runif(nrow(pred_245_plot), -0.05, 0.05)
pred_245_plot$bio_12 <- pred_245_plot$bio_12 + runif(nrow(pred_245_plot), -0.05, 0.05)

png("data-raw/figures/Suitability_E-space_MPI_SSP245_scenarios.png",
    units = "in", width = 8, height = 12, res = 600)

par(mfrow = c(2, 1))

plot_ellipsoid(
  ell,
  prediction = pred_df,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  pal = hcl.colors(100, palette = "Viridis"),
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (baseline)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

plot_ellipsoid(
  ell,
  prediction = pred_245_plot,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (MPI-ESM1-2-HR 2081-2100 SSP2-4.5)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

dev.off()

# Binary suitability (future)
binary_rast_245 <- (pred_245_rast$suitability_trunc > 0) * 1

png("data-raw/figures/BinSuit_MPI_SSP245_scenarios.png",
    units = "in", width = 8, height = 12, res = 600)

par(mfrow = c(2, 1))

terra::plot(
  binary_rast,
  axes = FALSE, box = TRUE,
  col  = c("#d9d9d9", "#15616d"),
  main = "Potential Distribution (baseline)"
)

terra::plot(
  binary_rast_245,
  axes = FALSE, box = TRUE,
  col  = c("#d9d9d9", "#15616d"),
  main = "Potential Distribution (MPI-ESM1-2-HR 2081-2100 SSP2-4.5)"
)

dev.off()

par(mfrow = c(1, 1))

# Save future outputs
write.csv(pred_245_df, "inst/extdata/pred_245_df.csv", row.names = FALSE)
writeRaster(pred_245_rast, "inst/extdata/pred_245_rast.tif", overwrite = TRUE)
writeRaster(binary_rast_245, "inst/extdata/binary_rast_245.tif", overwrite = TRUE)

# --------------------------------------------------------------------------- #
# Future scenario: HadGEM3-GC31-LL SSP2-4.5 (2081-2100)
# --------------------------------------------------------------------------- #

HadGEM3_2100_SSP245 <- geodata::cmip6_world(
  model = "HadGEM3-GC31-LL",
  ssp   = "245",
  time  = "2081-2100",
  var   = "bioc",
  res   = 5,
  path  = "data-raw/climate"
)

# If re-loading from disk after download:
# HadGEM3_2100_SSP245 <- rast("data-raw/climate/climate/wc2.1_5m/wc2.1_5m_bioc_HadGEM3-GC31-LL_ssp245_2081-2100.tif")

bios_hadgem3_245 <- HadGEM3_2100_SSP245[[c(1, 12)]]
names(bios_hadgem3_245) <- c("bio_1", "bio_12")

# Crop and mask
bios_hadgem3_245 <- crop(bios_hadgem3_245, pampa, mask = TRUE)
plot(bios_hadgem3_245)
writeRaster(bios_hadgem3_245, "inst/extdata/bios_hadgem3_245.tif", overwrite = TRUE)

# Convert raster to data frame (retaining xy coordinates)
bios_hadgem3_245_df <- as.data.frame(bios_hadgem3_245, xy = TRUE)
write.csv(bios_hadgem3_245_df, "inst/extdata/bios_hadgem3_245_df.csv", row.names = FALSE)

# Future predictions
pred_hadgem3_245_df <- predict(ell, newdata = bios_hadgem3_245_df[, ell$var_names])

pred_hadgem3_245_rast <- predict(
  ell,
  newdata = bios_hadgem3_245,
  include_suitability = TRUE,
  suitability_truncated = TRUE,
  include_mahalanobis = TRUE,
  mahalanobis_truncated = TRUE,
  adjust_truncation_level = 0.99,
  keep_data = TRUE
)
plot(pred_hadgem3_245_rast)

# Jittered copy for E-space plotting to avoid rounding banding
pred_hadgem3_245_plot <- pred_hadgem3_245_df
set.seed(42)
pred_hadgem3_245_plot$bio_1  <- pred_hadgem3_245_plot$bio_1  + runif(nrow(pred_hadgem3_245_plot), -0.05, 0.05)
pred_hadgem3_245_plot$bio_12 <- pred_hadgem3_245_plot$bio_12 + runif(nrow(pred_hadgem3_245_plot), -0.05, 0.05)

png("data-raw/figures/Suitability_E-space_HadGEM3_SSP245_scenarios.png",
    units = "in", width = 8, height = 12, res = 600)

par(mfrow = c(2, 1))

plot_ellipsoid(
  ell,
  prediction = pred_df,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  pal = hcl.colors(100, palette = "Viridis"),
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (baseline)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

plot_ellipsoid(
  ell,
  prediction = pred_hadgem3_245_plot,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "Suitability in E-space (HadGEM3 2081-2100 SSP2-4.5)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

dev.off()

# Binary suitability (future)
binary_rast_hadgem3_245 <- (pred_hadgem3_245_rast$suitability_trunc > 0) * 1

png("data-raw/figures/BinSuit_HadGEM3_SSP245_scenarios.png",
    units = "in", width = 8, height = 12, res = 600)

par(mfrow = c(2, 1))

terra::plot(
  binary_rast,
  axes = FALSE, box = TRUE,
  col  = c("#d9d9d9", "#15616d"),
  main = "Potential Distribution (baseline)"
)

terra::plot(
  binary_rast_hadgem3_245,
  axes = FALSE, box = TRUE,
  col  = c("#d9d9d9", "#15616d"),
  main = "Potential Distribution (HadGEM3 2081-2100 SSP2-4.5)"
)

dev.off()

par(mfrow = c(1, 1))

# Save future outputs
write.csv(pred_hadgem3_245_df, "inst/extdata/pred_hadgem3_245_df.csv", row.names = FALSE)
writeRaster(pred_hadgem3_245_rast, "inst/extdata/pred_hadgem3_245_rast.tif", overwrite = TRUE)
writeRaster(binary_rast_hadgem3_245, "inst/extdata/binary_rast_hadgem3_245.tif", overwrite = TRUE)

devtools::install()

# --------------------------------------------------------------------------- #
# Generate virtual occurrence data
# --------------------------------------------------------------------------- #

# E-space
occ_virt <- virtual_data(object = ell, n = 100, effect = "direct",
                         truncate = FALSE)

plot_ellipsoid(
  ell,
  prediction = pred_df,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  pal = hcl.colors(100, palette = "Viridis"),
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "E-space (baseline)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)

add_data(occ_virt, x = "bio_1", y = "bio_12", pts_col = "#f0f0f0", pch = 21, cex = 1.5)
add_data(as.data.frame(t(ell$centroid)), x = "bio_1", y = "bio_12", pts_col = "#ff7d00", pch = 18, cex = 2)

# G-space
occ_geo <- sample_data(
  n_occ = 100,
  prediction = pred_rast,
  prediction_layer = "suitability",
  seed = 21
)

png("data-raw/figures/Vs_E-G_spaces_occ.png",
    units = "in", width = 12, height = 8, res = 600)

par(mfrow = c(1, 2), mar = c(4, 4, 3, 2))

plot_ellipsoid(
  ell,
  prediction = pred_df,
  col_layer  = "suitability",
  col_ell    = "#15616d", lty = 6,
  pal = hcl.colors(100, palette = "Viridis"),
  lwd = 3, pch = 16, cex_bg = 1,
  xlab = "Bio1 (Annual Mean Temperature)",
  ylab = "Bio12 (Annual Precipitation)",
  main = "E-space (baseline)",
  fixed_lims = list(xlim = c(14, 25), ylim = c(800, 2300))
)
add_data(occ_geo, x = "bio_1", y = "bio_12", pts_col = "#f0f0f0", pch = 21, cex = 1)
add_data(as.data.frame(t(ell$centroid)), x = "bio_1", y = "bio_12", pts_col = "#ff7d00", pch = 18, cex = 2)

terra::plot(pred_rast[["suitability"]], main = "G-Space (baseline)")
terra::plot(pampa, col = NA, border = "#d4d4d4", add = TRUE)
points(occ_geo[, c("x", "y")], pch = 21, col = "#f0f0f0", cex = 1.2)

dev.off()

# Save geographic occurrence coordinates for the vignette example
occ <- occ_geo[, c("x", "y")]
occ$species <- "Lorem_ipsum"
write.csv(occ, file = "inst/extdata/occ.csv", row.names = FALSE)
