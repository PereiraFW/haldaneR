
# haldaneR: example


# --------------------------------------------------------------------------- #

# Running haldaneR functionalities


library(terra)
library(MASS)
library(ggplot2)

# load required data
bios <- rast("data/bios.tif")
bios_585 <- rast("data/bios_585.tif")
pred_rast <- rast("data/pred_rast.tif")
pred_585_rast <- rast("data/pred_585_rast.tif")
binary_rast <- rast("data/binary_rast.tif")
binary_rast_585 <- rast("data/binary_rast_585.tif")
occ <- read.csv("data/occ.csv")

data_rescue <- data_rescue(occ = occ, x = "x", y = "y",
                             species = unique(occ$species),
                             var_T0 = bios, var_T1 = bios_585,
                             suitability_T0 = pred_rast$suitability_trunc,
                             suitability_T1 = pred_585_rast$suitability_trunc,
                             binary_T0 = binary_rast,
                             binary_T1 = binary_rast_585,
                             write_file = TRUE,
                             out_dir = "Results/")
data_rescue <- readRDS("Results/data_rescue.RDS")

trailing_edge <- trailing_edge(binary_T0 = binary_rast,
                               binary_T1 = binary_rast_585,
                               save_rasters = TRUE,
                               out_dir = "Results/")
plot(trailing_edge$changes_raster, main = "Range Changes")
plot(trailing_edge$trailing_edge_raster, main = "Trailing edge")


fit_landscape <- uni_fit_landscape(data_rescue = data_rescue,
                                   var_name = c("bio_1","bio_12"),
                                   full_width = "quarter-max",
                                   write_file = TRUE, save_plot = TRUE,
                                   out_dir = "Results/",
                                   fig_dir = "Figures/")
fit_landscape

fit_landscape2D <- multi_fit_landscape(data_rescue = data_rescue,
                                       var_name = c("bio_1","bio_12"),
                                       full_width = "quarter-max",
                                       write_file = TRUE, save_plot = TRUE,
                                       out_dir = "Results/",
                                       fig_dir = "Figures/")

fit_landscape2D$omega_matrix

# ==============================================================================
# UNIVARIATE RESCUE: Spatially explicit Haldanes (H) and MSER
# ==============================================================================

mser_univar_res <- run_univar_rescue(
  data_rescue = data_rescue,
  var_name    = c("bio_1", "bio_12"),
  landscape   = fit_landscape,
  lambda      = c(1, 1.5),
  FST         = c(0.1, 0.15),
  k           = c(0.45, 0.55),
  sd_source   = "binary_T0"
)
saveRDS(mser_univar_res, "Results/mser_univar_res.rds")

hist(mser_univar_res$spatial_vars$bio_1$HDC[mser_univar_res$spatial_vars$bio_1$hald > 0])
hist(mser_univar_res$spatial_vars$bio_1$adap[mser_univar_res$spatial_vars$bio_1$hald > 0])

hist(mser_univar_res$spatial_vars$bio_12$HDC[mser_univar_res$spatial_vars$bio_12$hald > 0])
hist(mser_univar_res$spatial_vars$bio_12$adap[mser_univar_res$spatial_vars$bio_12$hald > 0])

post_res <- summ_univar_rescue(
  rescue_res = mser_univar_res,
  data_rescue     = data_rescue,
  template_rast   = bios[[1]],
  var_name        = c("bio_1", "bio_12"),
  boundary_vect   = pampa,
  write_files     = TRUE,
  out_dir         = "Results",
  tag             = "sp1",
  plot            = TRUE
)

plot(post_res$rasters$rTrailTotal_lambda)
plot(post_res$rasters$bio_1$binRescue)
plot(post_res$rasters$bio_12$binRescue)
plot(post_res$rasters$bio_1$rTrailResc)
plot(post_res$rasters$binRescue_all)

plot_univar_rescue(
  post_res    = post_res,
  data_rescue = data_rescue,
  var_name    = c("bio_1", "bio_12"),
  boundaries  = pampa,
  xlab        = "Mean annual temperature (bio 1) - 2081-2100 SSP5-8.5",
  ylab        = "Mean annual precipitation (bio 12)\n2081-2100 SSP5-8.5",
  ylim        = NULL,
  ell         = ell,
  jitter      = TRUE,
  save_plot   = TRUE,
  out_file    = "Figures/Fig_E-space.png"
)

# ==============================================================================
# MULTIDIMENSIONAL RESCUE
# ==============================================================================

mser_multidim_res <- run_multivar_rescue(
  data_rescue = data_rescue,
  var_name    = c("bio_1", "bio_12"),
  landscape   = fit_landscape2D,
  lambda      = c(1, 1.5),
  FST         = c(0.1, 0.15),
  k           = c(0.45, 0.55),
  sd_source   = "binary_T0"
)

# summarize results
post_multi <- summ_multivar_rescue(
  rescue_res = mser_multidim_res,
  data_rescue       = data_rescue,
  template_rast     = bios[[1]],
  boundary_vect     = pampa,
  write_files       = TRUE,
  out_dir           = "Results/",
  tag               = NULL
)

plot(post_multi$rasters$binRescue, main = "Multivariate rescue binary")
plot(pampa, add = TRUE)

plot(post_multi$rasters$rTrailTotal, main = "Multivariate rescue probability")
plot(pampa, add = TRUE)

plot(binary_rast_585, col = "#d9d9d9", legend = FALSE)
plot(post_multi$rasters$rTrailResc_sd, main = "Multivariate rescue SD", add = TRUE)
plot(pampa, add = TRUE)

plot_multivar_rescue(
  post_multi  = post_multi,
  data_rescue = data_rescue,
  var_name    = c("bio_1", "bio_12"),
  boundaries  = pampa,
  xlab        = "Mean annual temperature (bio 1) - 2081-2100 SSP5-8.5",
  ylab        = "Mean annual precipitation (bio 12)\n2081-2100 SSP5-8.5",
  ylim        = NULL,
  ell         = ell,
  jitter      = TRUE,
  save_plot   = TRUE,
  out_file    = "Figures/Fig_EG-space_multidim.png"
)
