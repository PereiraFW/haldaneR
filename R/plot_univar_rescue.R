#' Plot Univariate Evolutionary Rescue Overlap in Environmental and Geographic Space
#'
#' @param post_res Output list returned by `summ_univar_rescue()` (single
#'   scenario or named `list` of scenario results).
#' @param data_rescue The `data.frame` or named `list` of `data.frame`s used in
#'   `run_univar_rescue()`.
#' @param var_name Character vector of length 1 or 2 specifying the environmental
#'   variable(s) to plot (e.g., `"bio_1"` or `c("bio_1", "bio_12")`).
#'   When 3 or more traits are modeled, call `plot_univar_rescue()` separately
#'   for each trait pair of interest.
#' @param boundaries Optional `terra::SpatVector` polygon boundary for geographic
#'   context.
#' @param xlab Character label for the x-axis (variable 1 in `T1`).
#' @param ylab Character label for the y-axis (variable 2 in `T1` for 2D plots,
#'   or `"Density"` for 1D plots).
#' @param ylim Optional numeric vector of length 2 specifying y-axis limits.
#' @param jitter Logical; if `TRUE` (default), adds uniform jitter equal to half
#'   the minimum non-zero step size of each variable to remove rounding banding.
#' @param seed Optional integer seed for reproducible jittering.
#' @param save_plot Logical; if `TRUE`, saves the two-panel figure(s) as 600 DPI
#'   PNG(s).
#' @param out_file File path used when `save_plot = TRUE`.
#' @param ell Optional ellipsoid object (or named list of ellipsoid objects
#'   matching `names(data_rescue)`) containing `$cov_matrix`, `$centroid`, and
#'   `$cl` to overlay on the 2D environmental space panel. Just make sense when
#'   working with virtual species, as we really know how the ellipsoid is
#'
#' @returns Invisibly returns the cleaned environmental plotting `data.frame`
#'   (single scenario) or a named `list` of `data.frame`s (multiple scenarios).
#'
#' @export
plot_univar_rescue <- function(post_res, data_rescue, var_name = c("bio_1", "bio_12"),
                               boundaries = NULL,
                               xlab = NULL,
                               ylab = NULL,
                               ylim = NULL,
                               jitter = TRUE,
                               seed = NULL,
                               save_plot = FALSE,
                               out_file = "Figures/Fig_univar_rescue.png",
                               ell = NULL) {

  if (!length(var_name) %in% c(1L, 2L)) {
    stop("'var_name' must have length 1 (1D density plot) or 2 (2D scatter plot).")
  }
  if (!is.null(seed)) set.seed(seed)

  is_1d <- length(var_name) == 1L
  v1    <- var_name[1L]
  v2    <- if (!is_1d) var_name[2L] else NULL

  if (is.null(xlab)) xlab <- sprintf("%s (T1)", v1)
  if (is.null(ylab)) ylab <- if (is_1d) "Density" else sprintf("%s (T1)", v2)

  # 1. Normalize Single vs. Multi-Scenario Inputs (via R/utils.R)
  norm_dr    <- normalize_dr(data_rescue)
  is_multi   <- norm_dr$is_multi
  scen_names <- norm_dr$scen_names
  dr_list    <- norm_dr$dr_list

  if (is_multi) {
    if (!is.list(post_res) || !all(scen_names %in% names(post_res))) {
      stop("When 'data_rescue' is a multi-scenario list, 'post_res' must be a named list with matching scenario names.")
    }
    post_list <- post_res
  } else {
    post_list <- list(T1 = post_res)
  }

  all_df   <- vector("list", length(scen_names))
  names(all_df) <- scen_names
  req_cols <- c("x", "y", "binary_T1", paste0(var_name, "_T1"))

  for (sc in scen_names) {
    df_sc   <- dr_list[[sc]]
    post_sc <- post_list[[sc]]

    missing_cols <- setdiff(req_cols, colnames(df_sc))
    if (length(missing_cols) > 0L) {
      stop(sprintf("Missing required columns in scenario '%s': %s",
                   sc, paste(missing_cols, collapse = ", ")))
    }

    xy        <- as.matrix(df_sc[, c("x", "y")])
    r_v1      <- post_sc$rasters[[v1]]$binRescue
    resc_v1   <- terra::extract(r_v1, xy)[, 1]
    var1_vals <- df_sc[[paste0(v1, "_T1")]]
    if (jitter) var1_vals <- jitter_precision(var1_vals)

    r_T1 <- terra::rast(r_v1)
    r_T1[] <- NA_real_
    bin_T1_vec <- ifelse(is.na(df_sc$binary_T1), 0L, as.integer(df_sc$binary_T1))
    cells_T1   <- terra::cellFromXY(r_T1, xy[bin_T1_vec == 1L, , drop = FALSE])
    r_T1[cells_T1] <- 1

    sc_title_sfx <- if (is_multi) sprintf(" (%s)", sc) else ""

    if (save_plot) {
      f_out   <- make_out_file(out_file, sc, is_multi)
      out_dir <- dirname(f_out)
      if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
      grDevices::png(file = f_out, units = "in", width = 9, height = 12, res = 600)
    } else {
      old_par <- graphics::par(no.readonly = TRUE)
    }

    graphics::par(
      mfrow     = c(2, 1),
      mar       = c(4.5, 4.5, 2.5, 1.5),
      font.lab  = 1,
      font.axis = 1,
      font.main = 2,
      cex.axis  = 0.8,
      cex.lab   = 0.9,
      cex.main  = 1.2
    )

    if (is_1d) {
      df_env <- data.frame(var1_T1 = var1_vals, bin_T1 = bin_T1_vec, resc_v1 = resc_v1)
      keep   <- !is.na(df_env$var1_T1) & (df_env$bin_T1 == 1L | !is.na(df_env$resc_v1))
      df2    <- df_env[keep, , drop = FALSE]

      x_stable <- df2$var1_T1[df2$bin_T1 == 1L]
      x_loss   <- df2$var1_T1[df2$bin_T1 == 0L & !is.na(df2$resc_v1) & df2$resc_v1 == 0]
      x_resc   <- df2$var1_T1[df2$bin_T1 == 0L & !is.na(df2$resc_v1) & df2$resc_v1 == 1]

      d_stable <- if (length(x_stable) > 1L) stats::density(x_stable) else NULL
      d_loss   <- if (length(x_loss)   > 1L) stats::density(x_loss)   else NULL
      d_resc   <- if (length(x_resc)   > 1L) stats::density(x_resc)   else NULL

      all_d   <- Filter(Negate(is.null), list(d_stable, d_loss, d_resc))
      xlim_1d <- range(unlist(lapply(all_d, `[[`, "x")), na.rm = TRUE)
      ylim_1d <- if (!is.null(ylim)) ylim else c(0, max(unlist(lapply(all_d, `[[`, "y")), na.rm = TRUE) * 1.15)

      graphics::plot(NA, xlim = xlim_1d, ylim = ylim_1d,
                     main = paste0("a) Overlap in environmental space", sc_title_sfx),
                     adj = 0, xlab = "", ylab = "")
      if (!is.null(d_stable)) graphics::polygon(d_stable, col = grDevices::adjustcolor("#d9d9d9", alpha.f = 0.50), border = "#8c8c8c", lwd = 1.5)
      if (!is.null(d_loss))   graphics::polygon(d_loss,   col = grDevices::adjustcolor("#ff7d00", alpha.f = 0.35), border = "#ff7d00", lwd = 1.5)
      if (!is.null(d_resc))   graphics::polygon(d_resc,   col = grDevices::adjustcolor("#15616d", alpha.f = 0.45), border = "#001524", lwd = 1.5)
      graphics::box()
      graphics::mtext(xlab, cex = 0.95, side = 1, font = 2, line = 2.5)
      graphics::mtext(ylab, cex = 0.95, side = 2, font = 2, line = 2.3)

      graphics::legend(
        "topleft",
        legend = c("suitable (ENM)", "no adaptation", sprintf("potential for rescue (%s)", v1)),
        fill   = c(grDevices::adjustcolor("#d9d9d9", alpha.f = 0.70),
                   grDevices::adjustcolor("#ff7d00", alpha.f = 0.55),
                   grDevices::adjustcolor("#15616d", alpha.f = 0.65)),
        border = c("#8c8c8c", "#ff7d00", "#001524"),
        bty = "n", cex = 1.0
      )

      r_bin_fac <- terra::as.factor(r_v1)
      levels(r_bin_fac) <- data.frame(value = c(0, 1), label = c("loss", sprintf("potential for rescue (%s)", v1)))
      geo_cols <- c(grDevices::adjustcolor("#ff7d00", alpha.f = 0.5), grDevices::adjustcolor("#15616d", alpha.f = 0.7))

    } else {
      ell_sc <- if (is.null(ell)) NULL else if (is.list(ell) && !is.null(ell$cov_matrix)) ell else if (is.list(ell) && sc %in% names(ell)) ell[[sc]] else NULL

      r_v2      <- post_sc$rasters[[v2]]$binRescue
      r_both    <- post_sc$rasters$binRescue_all
      resc_v2   <- terra::extract(r_v2,   xy)[, 1]
      resc_both <- terra::extract(r_both, xy)[, 1]
      var2_vals <- df_sc[[paste0(v2, "_T1")]]
      if (jitter) var2_vals <- jitter_precision(var2_vals)

      df_env <- data.frame(
        var1_T1   = var1_vals,
        var2_T1   = var2_vals,
        bin_T1    = bin_T1_vec,
        resc_v1   = resc_v1,
        resc_v2   = resc_v2,
        resc_both = ifelse(resc_both == 2, 1L, 0L)
      )

      keep <- !is.na(df_env$var1_T1) & !is.na(df_env$var2_T1) &
        (df_env$bin_T1 == 1L | !is.na(df_env$resc_v1))
      df2 <- df_env[keep, , drop = FALSE]

      is_stable <- df2$bin_T1 == 1L
      is_both   <- !is_stable & !is.na(df2$resc_both) & df2$resc_both == 1L
      is_only1  <- !is_stable & !is.na(df2$resc_v1) & df2$resc_v1 == 1 & df2$resc_v2 == 0
      is_only2  <- !is_stable & !is.na(df2$resc_v1) & df2$resc_v1 == 0 & df2$resc_v2 == 1
      is_loss   <- !is_stable & !is.na(df2$resc_v1) & df2$resc_v1 == 0 & df2$resc_v2 == 0

      cols <- rep(NA_character_, nrow(df2))
      cols[is_stable] <- grDevices::adjustcolor("#d9d9d9", alpha.f = 0.50)
      cols[is_loss]   <- grDevices::adjustcolor("#ff7d00", alpha.f = 0.25)
      cols[is_only1]  <- grDevices::adjustcolor("#15616d", alpha.f = 0.35)
      cols[is_only2]  <- grDevices::adjustcolor("#15616d", alpha.f = 0.35)
      cols[is_both]   <- grDevices::adjustcolor("#001524", alpha.f = 0.95)

      pchs <- rep(20, nrow(df2))
      pchs[is_only2] <- 18
      pchs[is_both]  <- 17

      ord  <- order(is_stable, decreasing = TRUE)
      df2  <- df2[ord, , drop = FALSE]
      cols <- cols[ord]
      pchs <- pchs[ord]

      graphics::plot(df2$var1_T1, df2$var2_T1, col = cols, pch = pchs, cex = 1.3,
                     main = paste0("a) Overlap in environmental space", sc_title_sfx),
                     adj = 0, xlab = "", ylab = "", ylim = ylim)
      graphics::box()
      graphics::mtext(xlab, cex = 0.95, side = 1, font = 2, line = 2.5)
      graphics::mtext(ylab, cex = 0.95, side = 2, font = 2, line = 2.3)

      if (!is.null(ell_sc)) {
        ell_pts <- ellipse::ellipse(ell_sc$cov_matrix, centre = ell_sc$centroid, level = ell_sc$cl)
        graphics::lines(ell_pts, col = "black", lwd = 3)
      }

      graphics::legend(
        "topleft",
        legend = c("suitable (ENM)", "no adaptation",
                   sprintf("potential for rescue (%s)", v1),
                   sprintf("potential for rescue (%s)", v2),
                   sprintf("potential for rescue (%s AND %s)", v1, v2)),
        col = c(grDevices::adjustcolor("#d9d9d9", alpha.f = 0.80),
                grDevices::adjustcolor("#ff7d00", alpha.f = 0.60),
                grDevices::adjustcolor("#15616d", alpha.f = 0.70),
                grDevices::adjustcolor("#15616d", alpha.f = 0.70),
                grDevices::adjustcolor("#001524", alpha.f = 0.95)),
        pch = c(20, 20, 20, 18, 17),
        bty = "n", cex = 1.0
      )

      r_bin_fac <- terra::as.factor(r_both)
      levels(r_bin_fac) <- data.frame(
        value = c(0, 1, 2),
        label = c("loss", "potential for rescue (1 variable)", "potential for rescue (both variables)")
      )
      geo_cols <- c(grDevices::adjustcolor("#ff7d00", alpha.f = 0.5),
                    grDevices::adjustcolor("#15616d", alpha.f = 0.5),
                    "#001524")
    }

    if (!is.null(boundaries)) {
      terra::plot(boundaries, col = "#ffffff", border = NA,
                  main = paste0("b) Overlap in geographic space", sc_title_sfx))
      terra::plot(r_T1, col = "#d9d9d9", legend = FALSE, add = TRUE)
      terra::plot(r_bin_fac, col = geo_cols, type = "classes",
                  plg = list(x = "bottomleft", title = "", cex = 1.1), add = TRUE)
      terra::lines(boundaries, col = "black", lwd = 0.3)
    } else {
      terra::plot(r_T1, col = "#d9d9d9", legend = FALSE,
                  main = paste0("b) Overlap in geographic space", sc_title_sfx))
      terra::plot(r_bin_fac, col = geo_cols, type = "classes",
                  plg = list(x = "bottomleft", title = "", cex = 1.1), add = TRUE)
    }

    if (save_plot) {
      grDevices::dev.off()
    } else {
      graphics::par(old_par)
    }

    all_df[[sc]] <- df2
  }

  if (is_multi) invisible(all_df) else invisible(all_df[[1L]])
}
