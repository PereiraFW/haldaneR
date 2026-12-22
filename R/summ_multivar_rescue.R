#' Summarize and Map Multivariate Evolutionary Rescue Outputs
#'
#' @param rescue_res Output list returned by `run_multivar_rescue()` (single
#'   scenario or named `list` of scenario results).
#' @param data_rescue The `data.frame` or named `list` of `data.frame`s used in
#'   `run_multivar_rescue()`.
#' @param template_rast A single-layer `terra::SpatRaster` matching the spatial
#'   grid of `data_rescue` (e.g., `suitability_T0` or `binary_T0`).
#' @param boundaries Optional `terra::SpatVector` boundary for plotting
#'   overlays (e.g., `M`).
#' @param lambda Numeric scalar or 2-element range matching the `lambda` passed
#'   to `run_multivar_rescue()` (default: `c(1.1, 1.3)`), used to reconstruct
#'   mean realized `lambda` rasters when `sims` are available (`keep_sims = TRUE`).
#' @param use_plasticity Logical; if `TRUE` (default), computes realized
#'   `lambda` using `b` and `k` (handling `k = 0` as zero cost). If `FALSE`,
#'   sets realized `lambda = lambda_max`.
#' @param prob_thr Numeric probability threshold for binary rescue classification
#'   (default: `0.95`).
#' @param diff_thr Numeric `mean - sd` threshold for binary rescue classification
#'   (default: `0.90`).
#' @param write_files Logical; if `TRUE`, saves GeoTIFF rasters and CSV area
#'   summary tables.
#' @param out_dir Directory path where outputs are saved when `write_files = TRUE`.
#'   When summarizing multiple scenarios, per-scenario subdirectories are created
#'   automatically.
#' @param tag Optional character suffix appended to output filenames (e.g., `"sp1"`).
#' @param plot Logical; if `TRUE`, plots output rasters.
#'
#' @returns For a single scenario, returns a list containing `rasters` (named
#'   list of `SpatRaster` objects) and `areas` (`data.frame` of rescued
#'   trailing-edge area in km² and %). For multiple scenarios, returns a named
#'   `list` of such lists—one per scenario.
#'
#' @export
summ_multivar_rescue <- function(rescue_res, data_rescue, template_rast,
                                 boundaries = NULL,
                                 lambda = c(1.1, 1.3),
                                 use_plasticity = TRUE,
                                 prob_thr = 0.95, diff_thr = 0.90,
                                 write_files = FALSE, out_dir = NULL,
                                 tag = NULL, plot = TRUE) {

  # 1. Input Validation
  if (!inherits(template_rast, "SpatRaster")) {
    stop("'template_rast' must be a 'SpatRaster'.")
  }
  if (terra::nlyr(template_rast) > 1L) {
    template_rast <- template_rast[[1L]]
  }
  if (!is.numeric(lambda) || !length(lambda) %in% c(1L, 2L) || any(!is.finite(lambda))) {
    stop("'lambda' must be a finite numeric scalar or a 2-element range vector.")
  }
  lambda_rng <- if (length(lambda) == 1L) c(lambda, lambda) else sort(lambda)

  if (write_files && is.null(out_dir)) {
    stop("'out_dir' must be defined when write_files = TRUE.")
  }

  # 2. Normalize Single vs. Multi-Scenario Inputs
  is_multi <- is.list(data_rescue) && !is.data.frame(data_rescue)
  if (is_multi) {
    scen_names <- names(data_rescue)
    if (is.null(scen_names) || any(!nzchar(scen_names))) {
      scen_names <- paste0("scenario_", seq_along(data_rescue))
      names(data_rescue) <- scen_names
    }
    if (!is.list(rescue_res) || !all(scen_names %in% names(rescue_res))) {
      stop("When 'data_rescue' is a multi-scenario list, 'rescue_res' must be a named list with matching scenario names.")
    }
    dr_list  <- data_rescue
    res_list <- rescue_res
  } else if (is.data.frame(data_rescue)) {
    scen_names <- "T1"
    dr_list    <- list(T1 = data_rescue)
    res_list   <- list(T1 = rescue_res)
  } else {
    stop("'data_rescue' must be a 'data.frame' or a named list of 'data.frame's.")
  }

  sfx <- if (!is.null(tag) && nzchar(tag)) paste0("_", tag) else ""
  title_tag <- function(sc) {
    parts <- c(if (is_multi) sc else NULL, if (!is.null(tag) && nzchar(tag)) tag else NULL)
    if (length(parts) > 0L) paste0(" (", paste(parts, collapse = " - "), ")") else ""
  }

  # Set up graphics device reset once before the loop
  if (plot) {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)
  }

  # 3. Process Each Scenario
  all_out <- vector("list", length(scen_names))
  names(all_out) <- scen_names

  for (sc in scen_names) {
    df_sc  <- dr_list[[sc]]
    res_sc <- res_list[[sc]]

    if (!is.list(res_sc) || is.null(res_sc$cell_stats)) {
      stop(sprintf("'rescue_res$%s' must be a valid output object from `run_multivar_rescue()`.", sc))
    }

    sc_dir <- if (write_files) {
      if (is_multi) file.path(out_dir, sc) else out_dir
    } else NULL
    supp_dir <- if (write_files) file.path(sc_dir, "Supplementary") else NULL
    if (write_files && !dir.exists(supp_dir)) {
      dir.create(supp_dir, recursive = TRUE)
    }

    var_name  <- res_sc$var_name
    cstats    <- res_sc$cell_stats
    idx_trail <- res_sc$idx_trailing
    n_total   <- nrow(df_sc)
    t_lbl     <- title_tag(sc)

    cells <- terra::cellFromXY(template_rast, as.matrix(df_sc[, c("x", "y")]))

    trail_to_rast <- function(trail_vals, layer_name, background = NA_real_) {
      full_vals <- rep(background, n_total)
      full_vals[idx_trail] <- trail_vals
      r <- terra::rast(template_rast)
      r[] <- NA_real_
      r[cells] <- full_vals
      names(r) <- layer_name
      r
    }

    # --- A. Generate Multivariate Spatial Rasters ---
    r_resc      <- trail_to_rast(cstats$adap_mean,      "rTrailResc_multidim", background = 0)
    r_total     <- trail_to_rast(cstats$adap_mean,      "rTrailTotal_multidim")
    r_sd        <- trail_to_rast(cstats$adap_sd,        "rTrailResc_sd_multidim")
    r_hald_magn <- trail_to_rast(cstats$hald_magn_mean, "rTrailResc_hald_magn")
    r_mser_mean <- trail_to_rast(cstats$mser_mean,      "rTrailResc_mser_mean")

    r_bin <- terra::ifel(r_total >= prob_thr | (r_total - r_sd) > diff_thr, 1, 0)
    names(r_bin) <- "binRescue_multidim"

    rast_list <- list(
      rTrailResc           = r_resc,
      rTrailTotal          = r_total,
      rTrailResc_sd        = r_sd,
      rTrailResc_hald_magn = r_hald_magn,
      rTrailResc_mser      = r_mser_mean,
      binRescue            = r_bin
    )

    for (v in var_name) {
      col_h <- paste0("hald_mean_", v)
      if (col_h %in% colnames(cstats)) {
        r_v_hald <- trail_to_rast(cstats[[col_h]], paste0("rTrailResc_hald_", v))
        rast_list[[paste0("rTrailResc_hald_", v)]] <- r_v_hald
        if (write_files) {
          terra::writeRaster(r_v_hald,
                             file.path(sc_dir, sprintf("rTrailResc_%s_hald_multidim%s.tif", v, sfx)),
                             overwrite = TRUE)
        }
      }
    }

    if (plot) {
      graphics::par(mfrow = c(1, 3), mar = c(3, 3, 2.5, 4))

      terra::plot(r_total, main = paste0("Rescue Prob. Mean", t_lbl))
      if (!is.null(boundaries)) terra::plot(boundaries, add = TRUE, lwd = 0.4)

      terra::plot(r_sd, main = paste0("Rescue Prob. SD", t_lbl))
      if (!is.null(boundaries)) terra::plot(boundaries, add = TRUE, lwd = 0.4)

      terra::plot(r_bin, main = paste0("Binary Rescue", t_lbl))
      if (!is.null(boundaries)) terra::plot(boundaries, add = TRUE, lwd = 0.4)
    }

    if (write_files) {
      terra::writeRaster(r_resc,      file.path(sc_dir, sprintf("MSERp_multidim_mean%s.tif", sfx)),    overwrite = TRUE)
      terra::writeRaster(r_total,     file.path(sc_dir, sprintf("rTrailTotal_multidim%s.tif", sfx)),   overwrite = TRUE)
      terra::writeRaster(r_sd,        file.path(sc_dir, sprintf("rTrailResc_sd_multidim%s.tif", sfx)), overwrite = TRUE)
      terra::writeRaster(r_hald_magn, file.path(sc_dir, sprintf("rTrailResc_hald_magn%s.tif", sfx)),  overwrite = TRUE)
      terra::writeRaster(r_mser_mean, file.path(sc_dir, sprintf("rTrailResc_mser_mean%s.tif", sfx)),  overwrite = TRUE)
      terra::writeRaster(r_bin,       file.path(sc_dir, sprintf("binRescue_multidim%s.tif", sfx)),     overwrite = TRUE)
    }

    # --- B. Trailing-Edge Rescued Area Summary (km² and %) ---
    ar <- terra::expanse(r_bin, byValue = TRUE, unit = "km")
    total_km   <- sum(ar$area, na.rm = TRUE)
    rescued_km <- ar$area[ar$value == 1]
    if (length(rescued_km) == 0L) rescued_km <- 0

    areas_rescue_df <- data.frame(
      rescue = paste(var_name, collapse = " + "),
      area   = rescued_km,
      perc   = if (total_km > 0) (rescued_km / total_km) * 100 else 0
    )

    if (write_files) {
      utils::write.csv(areas_rescue_df,
                       file.path(supp_dir, sprintf("areas_rescue_multidim%s.csv", sfx)),
                       row.names = FALSE)
    }

    # --- C. Mean Realized Lambda Raster (if `sims` available or plasticity is off) ---
    if (!is.null(res_sc$sims) || !use_plasticity) {
      rg_T0    <- ifelse(is.na(df_sc$binary_T0), 0L, as.integer(df_sc$binary_T0))
      rg_T1    <- ifelse(is.na(df_sc$binary_T1), 0L, as.integer(df_sc$binary_T1))
      rg_total <- as.integer((rg_T0 + rg_T1) >= 1L)
      suit_rg  <- pmax(rg_total * df_sc$suitability_T1,
                       rg_total * df_sc$suitability_T0, na.rm = TRUE)
      field_idx <- which(rg_total == 1L)
      suit_f    <- suit_rg[field_idx]
      suit_span <- max(suit_f, na.rm = TRUE) - min(suit_f, na.rm = TRUE)

      lmax_f <- if (suit_span == 0) {
        rep(mean(lambda_rng), length(field_idx))
      } else {
        (((lambda_rng[2L] - lambda_rng[1L]) *
          (suit_f - min(suit_f, na.rm = TRUE))) / suit_span) + lambda_rng[1L]
      }
      lmax_trail <- lmax_f[match(idx_trail, field_idx)]

      if (use_plasticity && !is.null(res_sc$sims)) {
        sims      <- res_sc$sims
        cost_term <- ifelse(sims$k == 0, 0, sims$b^(1 / sims$k))
        lambda_trail_mean <- rowMeans(1 + (lmax_trail - 1) * (1 - cost_term), na.rm = TRUE)
      } else {
        lambda_trail_mean <- lmax_trail
      }

      r_lambda <- trail_to_rast(lambda_trail_mean, "rTrailTotal_lambda_multidim")
      rast_list[["rTrailTotal_lambda"]] <- r_lambda

      if (write_files) {
        terra::writeRaster(r_lambda,
                           file.path(sc_dir, sprintf("rTrailTotal_lambda_multidim%s.tif", sfx)),
                           overwrite = TRUE)
      }
    }

    all_out[[sc]] <- list(
      rasters = rast_list,
      areas   = areas_rescue_df
    )
  }

  if (is_multi) return(all_out) else return(all_out[[1L]])
}
