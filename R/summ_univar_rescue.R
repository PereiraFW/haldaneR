#' Summarize and Map Univariate Evolutionary Rescue Outputs
#'
#' @param rescue_res Output list returned by `run_univar_rescue()` (single
#'   scenario or named `list` of scenario results).
#' @param data_rescue The `data.frame` or named `list` of `data.frame`s used in
#'   `run_univar_rescue()`.
#' @param template_rast A single-layer `terra::SpatRaster` matching the spatial
#'   grid of `data_rescue` (e.g., `suitability_T0` or `binary_T0`).
#' @param var_name Character vector of variable names (e.g., `c("bio_1", "bio_12")`).
#' @param boundaries Optional `terra::SpatVector` boundary for plotting
#'   overlays (e.g., `M`).
#' @param lambda Numeric scalar or 2-element range matching the `lambda` passed
#'   to `run_univar_rescue()` (default: `c(1.1, 1.3)`).
#' @param use_plasticity Logical; if `TRUE` (default), computes realized
#'   `lambda` using `b` and `k` when `keep_sims = TRUE` was used in
#'   `run_univar_rescue()` (handling `k = 0` as zero cost). If `FALSE` or if
#'   full simulation matrices are unavailable, sets realized `lambda = lambda_max`.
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
#' @param plot Logical; if `TRUE`, plots output rasters. When multiple replicates
#'   are present (`nsim > 1`), plots Mean, SD, and Binary rescue per variable;
#'   for a single deterministic run (`nsim == 1`), plots only Binary rescue.
#'
#' @returns For a single scenario, returns a list containing `rasters` (named
#'   list of `SpatRaster` objects) and `areas` (`data.frame` of rescued
#'   trailing-edge areas in km² and %). For multiple scenarios, returns a named
#'   `list` of such lists—one per scenario.
#'
#' @export
summ_univar_rescue <- function(rescue_res, data_rescue, template_rast, var_name,
                               boundaries = NULL,
                               lambda = c(1.1, 1.3),
                               use_plasticity = TRUE,
                               prob_thr = 0.95, diff_thr = 0.90,
                               write_files = FALSE, out_dir = NULL,
                               tag = NULL, plot = TRUE) {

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

  # 1. Normalize Single vs. Multi-Scenario Inputs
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

  tag_suffix <- if (!is.null(tag) && nzchar(tag)) paste0("_", tag) else ""
  title_tag  <- function(sc) {
    parts <- c(if (is_multi) sc else NULL, if (!is.null(tag) && nzchar(tag)) tag else NULL)
    if (length(parts) > 0L) paste(parts, collapse = " - ") else ""
  }

  # Helper to populate a clean SpatRaster from a row-level vector
  vec_to_rast <- function(vals, cells, layer_name = "") {
    r <- terra::rast(template_rast)
    r[] <- NA_real_
    r[cells] <- vals
    names(r) <- layer_name
    r
  }

  # Helper to extract rescued area (value == target_val) and % of trailing edge
  calc_area_row <- function(r_bin, label, target_val) {
    ar <- terra::expanse(r_bin, byValue = TRUE, unit = "km")
    total_km   <- sum(ar$area, na.rm = TRUE)
    rescued_km <- ar$area[ar$value == target_val]
    if (length(rescued_km) == 0L) rescued_km <- 0
    data.frame(
      rescue = label,
      area   = rescued_km,
      perc   = if (total_km > 0) (rescued_km / total_km) * 100 else 0
    )
  }

  # 2. Process Each Scenario
  all_out <- vector("list", length(scen_names))
  names(all_out) <- scen_names

  for (sc in scen_names) {
    df_sc  <- dr_list[[sc]]
    res_sc <- res_list[[sc]]
    t_lbl  <- title_tag(sc)
    n_tot  <- nrow(df_sc)

    sc_dir <- if (write_files) {
      if (is_multi) file.path(out_dir, sc) else out_dir
    } else NULL
    supp_dir <- if (write_files) file.path(sc_dir, "Supplementary") else NULL
    if (write_files && !dir.exists(supp_dir)) {
      dir.create(supp_dir, recursive = TRUE)
    }

    cells <- terra::cellFromXY(template_rast, as.matrix(df_sc[, c("x", "y")]))

    rg_T0 <- ifelse(is.na(df_sc$binary_T0), 0L, as.integer(df_sc$binary_T0))
    rg_T1 <- ifelse(is.na(df_sc$binary_T1), 0L, as.integer(df_sc$binary_T1))
    trailing     <- as.integer((rg_T0 - rg_T1) >= 1L)
    conserv      <- as.integer(rg_T0 == 1L & rg_T1 == 1L)
    idx_trailing <- which(trailing == 1L)
    idx_conserv  <- which(conserv == 1L)

    mask_to_trailing <- function(vals, layer_name) {
      out_vals <- ifelse(trailing == 1L, vals, NA_real_)
      vec_to_rast(out_vals, cells, layer_name)
    }

    # Detect whether this scenario has multiple simulation replicates (nsim > 1)
    first_v <- var_name[1L]
    has_reps <- if (!is.null(res_sc$summary[[first_v]]) && is.matrix(res_sc$summary[[first_v]])) {
      nrow(res_sc$summary[[first_v]]) > 1L
    } else if (!is.null(res_sc$sims$spatial_vars[[first_v]]$adap)) {
      ncol(res_sc$sims$spatial_vars[[first_v]]$adap) > 1L
    } else if (!is.null(res_sc$spatial_vars[[first_v]]$adap)) {
      ncol(res_sc$spatial_vars[[first_v]]$adap) > 1L
    } else if (!is.null(res_sc$cell_stats[[first_v]]$adap_sd)) {
      any(!is.na(res_sc$cell_stats[[first_v]]$adap_sd) & res_sc$cell_stats[[first_v]]$adap_sd > 0)
    } else {
      FALSE
    }

    # --- A. Spatial Rasters per Variable ---
    rast_list <- list()
    bin_list  <- vector("list", length(var_name))
    names(bin_list) <- var_name

    if (plot) {
      old_par <- graphics::par(no.readonly = TRUE)
      on.exit(graphics::par(old_par), add = TRUE)
      if (has_reps) {
        graphics::par(mfrow = c(length(var_name), 3), mar = c(1.5, 2, 2.2, 3.5))
      } else {
        graphics::par(mfrow = c(1, length(var_name)), mar = c(1.5, 2, 2.2, 3.5))
      }
    }

    for (v in var_name) {
      # Support new compact `cell_stats` (keep_sims = FALSE),
      # new `sims$spatial_vars` (keep_sims = TRUE),
      # and legacy `spatial_vars`
      if (!is.null(res_sc$cell_stats) && v %in% names(res_sc$cell_stats)) {
        cs <- res_sc$cell_stats[[v]]

        adap_mean <- numeric(n_tot)
        adap_mean[idx_conserv] <- 1
        adap_mean[cs$row_id]   <- cs$adap_mean

        adap_sd <- numeric(n_tot)
        adap_sd[cs$row_id] <- ifelse(is.na(cs$adap_sd), 0, cs$adap_sd)

        hald_mean <- numeric(n_tot)
        hald_mean[cs$row_id] <- cs$hald_mean

      } else if (!is.null(res_sc$sims$spatial_vars[[v]]$adap)) {
        adap_mat <- res_sc$sims$spatial_vars[[v]]$adap
        hald_mat <- res_sc$sims$spatial_vars[[v]]$hald

        adap_mean <- numeric(n_tot)
        adap_mean[idx_conserv]  <- 1
        adap_mean[idx_trailing] <- rowMeans(adap_mat, na.rm = TRUE)

        adap_sd <- numeric(n_tot)
        if (ncol(adap_mat) > 1L) {
          adap_sd[idx_trailing] <- apply(adap_mat, 1, stats::sd, na.rm = TRUE)
        }

        hald_mean <- numeric(n_tot)
        hald_mean[idx_trailing] <- rowMeans(hald_mat, na.rm = TRUE)

      } else if (!is.null(res_sc$spatial_vars[[v]]$adap)) {
        adap_mat <- res_sc$spatial_vars[[v]]$adap
        hald_mat <- res_sc$spatial_vars[[v]]$hald

        adap_mean <- rowMeans(adap_mat, na.rm = TRUE)
        adap_sd   <- if (ncol(adap_mat) > 1L) {
          apply(adap_mat, 1, stats::sd, na.rm = TRUE)
        } else {
          rep(0, nrow(adap_mat))
        }
        hald_mean <- rowMeans(hald_mat, na.rm = TRUE)

      } else {
        stop(sprintf(
          "Could not find simulation results for variable '%s' in scenario '%s'.",
          v, sc
        ))
      }

      r_resc  <- vec_to_rast(adap_mean * trailing, cells, paste0("rTrailResc_", v))
      r_total <- mask_to_trailing(adap_mean, paste0("rTrailTotal_", v))
      r_sd    <- mask_to_trailing(adap_sd,   paste0("rTrailResc_sd_", v))
      r_hald  <- mask_to_trailing(hald_mean, paste0("rTrailResc_hald_", v))

      r_bin <- terra::ifel(r_total >= prob_thr | (r_total - r_sd) > diff_thr, 1, 0)
      names(r_bin) <- paste0("binRescue_", v)
      bin_list[[v]] <- r_bin

      rast_list[[v]] <- list(
        rTrailResc      = r_resc,
        rTrailTotal     = r_total,
        rTrailResc_sd   = r_sd,
        rTrailResc_hald = r_hald,
        binRescue       = r_bin
      )

      if (plot) {
        main_b <- if (nzchar(t_lbl)) sprintf("Binary Rescue (%s - %s)", v, t_lbl) else sprintf("Binary Rescue (%s)", v)

        if (has_reps) {
          main_p  <- if (nzchar(t_lbl)) sprintf("Rescue Prob. Mean (%s - %s)", v, t_lbl) else sprintf("Rescue Prob. Mean (%s)", v)
          main_sd <- if (nzchar(t_lbl)) sprintf("Rescue Prob. SD (%s - %s)",   v, t_lbl) else sprintf("Rescue Prob. SD (%s)",   v)

          terra::plot(r_total, main = main_p,  mar = c(1.5, 2, 2.2, 3.5))
          if (!is.null(boundaries)) terra::plot(boundaries, add = TRUE, lwd = 0.4)

          terra::plot(r_sd,    main = main_sd, mar = c(1.5, 2, 2.2, 3.5))
          if (!is.null(boundaries)) terra::plot(boundaries, add = TRUE, lwd = 0.4)
        }

        terra::plot(r_bin, main = main_b, mar = c(1.5, 2, 2.2, 3.5))
        if (!is.null(boundaries)) terra::plot(boundaries, add = TRUE, lwd = 0.4)
      }

      if (write_files) {
        terra::writeRaster(r_resc,  file.path(sc_dir, sprintf("MSERp%s_%s_mean.tif",      tag_suffix, v)), overwrite = TRUE)
        terra::writeRaster(r_total, file.path(sc_dir, sprintf("rTrailTotal%s_%s.tif",     tag_suffix, v)), overwrite = TRUE)
        terra::writeRaster(r_sd,    file.path(sc_dir, sprintf("rTrailResc_%s_sd%s.tif",   v, tag_suffix)), overwrite = TRUE)
        terra::writeRaster(r_hald,  file.path(sc_dir, sprintf("rTrailResc_%s_hald%s.tif", v, tag_suffix)), overwrite = TRUE)
        terra::writeRaster(r_bin,   file.path(sc_dir, sprintf("binRescue%s_%s.tif",       tag_suffix, v)), overwrite = TRUE)
      }
    }

    # --- B. Joint Binary Rescue & Trailing-Edge Area Summary (km²) ---
    r_bin_all <- Reduce(`+`, bin_list)
    names(r_bin_all) <- "binRescue_all"
    rast_list[["binRescue_all"]] <- r_bin_all

    if (plot) {
      graphics::par(mfrow = c(1, 1), mar = c(3, 3, 2.5, 4))
      main_all <- if (nzchar(t_lbl)) sprintf("Combined Rescue Across All Variables (%s)", t_lbl) else "Combined Rescue Across All Variables"
      terra::plot(r_bin_all, main = main_all)
      if (!is.null(boundaries)) terra::plot(boundaries, add = TRUE)
    }
    if (write_files) {
      terra::writeRaster(r_bin_all, file.path(sc_dir, sprintf("binRescue_all%s.tif", tag_suffix)), overwrite = TRUE)
    }

    area_rows <- lapply(var_name, function(v) calc_area_row(bin_list[[v]], v, target_val = 1))
    if (length(var_name) > 1L) {
      area_rows[[length(area_rows) + 1L]] <- calc_area_row(
        r_bin_all, "all_variables", target_val = length(var_name)
      )
    }
    areas_rescue_df <- do.call(rbind, area_rows)

    if (write_files) {
      utils::write.csv(areas_rescue_df,
                       file.path(supp_dir, sprintf("areas_rescue_df%s.csv", tag_suffix)),
                       row.names = FALSE)
    }

    # --- C. Mean Realized Lambda Raster on Trailing Edge ---
    suit_T0   <- df_sc$suitability_T0
    suit_T1   <- df_sc$suitability_T1
    rg_total  <- as.integer((rg_T0 + rg_T1) >= 1L)
    suit_rg   <- pmax(rg_total * suit_T1, rg_total * suit_T0, na.rm = TRUE)
    field_idx <- which(rg_total == 1L)
    suit_f    <- suit_rg[field_idx]
    suit_span <- max(suit_f, na.rm = TRUE) - min(suit_f, na.rm = TRUE)

    lmax_f <- if (suit_span == 0) {
      rep(mean(lambda_rng), length(suit_f))
    } else {
      (((lambda_rng[2L] - lambda_rng[1L]) * (suit_f - min(suit_f, na.rm = TRUE))) / suit_span) + lambda_rng[1L]
    }
    lmax_trail <- lmax_f[match(idx_trailing, field_idx)]

    shared_sims <- if (!is.null(res_sc$sims$spatial_shared)) {
      res_sc$sims$spatial_shared
    } else {
      res_sc$spatial_shared
    }

    if (use_plasticity && !is.null(shared_sims$b) && !is.null(shared_sims$k)) {
      if (nrow(shared_sims$b) == length(idx_trailing)) {
        b_trail <- shared_sims$b
        k_trail <- shared_sims$k
      } else {
        b_trail <- shared_sims$b[idx_trailing, , drop = FALSE]
        k_trail <- shared_sims$k[idx_trailing, , drop = FALSE]
      }
      cost_term <- ifelse(k_trail == 0, 0, b_trail^(1 / k_trail))
      lambda_trail_mean <- rowMeans(1 + (lmax_trail - 1) * (1 - cost_term), na.rm = TRUE)
    } else {
      if (use_plasticity) {
        message("Full 'b' and 'k' matrices not stored (keep_sims = FALSE); using lambda_max for 'rTrailTotal_lambda'.")
      }
      lambda_trail_mean <- lmax_trail
    }

    lambda_full <- rep(NA_real_, n_tot)
    lambda_full[idx_trailing] <- lambda_trail_mean
    r_lambda <- vec_to_rast(lambda_full, cells, "rTrailTotal_lambda")
    rast_list[["rTrailTotal_lambda"]] <- r_lambda

    if (write_files) {
      terra::writeRaster(r_lambda, file.path(sc_dir, sprintf("rTrailTotal_lambda%s.tif", tag_suffix)), overwrite = TRUE)
    }

    all_out[[sc]] <- list(
      rasters = rast_list,
      areas   = areas_rescue_df
    )
  }

  if (is_multi) return(all_out) else return(all_out[[1L]])
}
