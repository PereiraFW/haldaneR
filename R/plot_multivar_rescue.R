#' Plot Multivariate Evolutionary Rescue in Environmental and Geographic Space
#'
#' Visualizes where multivariate evolutionary rescue occurs in 2D environmental
#' space (Panel A) and geographic space (Panel B), optionally overlaying a niche
#' ellipsoid. Supports single scenarios (`data.frame`) or multiple scenarios
#' (named `list` of `data.frame`s from `data_rescue()`).
#'
#' When 3 or more traits are modeled, call `plot_multivar_rescue()` separately
#' for each trait pair of interest.
#'
#' @param post_multi Output list returned by `summ_multivar_rescue()` (single
#'   scenario or named `list` of scenario results).
#' @param data_rescue The `data.frame` or named `list` of `data.frame`s used in
#'   `run_multivar_rescue()`.
#' @param var_name Character vector of length 2 specifying the two environmental
#'   variables to plot on the x- and y-axes (e.g., `c("bio_1", "bio_12")`).
#' @param boundaries Optional `terra::SpatVector` polygon boundary for geographic
#'   context.
#' @param xlab Character label for the x-axis (variable 1 in `T1`).
#' @param ylab Character label for the y-axis (variable 2 in `T1`).
#' @param ylim Optional numeric vector of length 2 specifying y-axis limits for
#'   Panel A.
#' @param ell Optional ellipsoid object (or named list of ellipsoid objects
#'   matching `names(data_rescue)`) containing `$cov_matrix`, `$centroid`, and
#'   `$cl` (confidence level) to overlay an environmental niche ellipse in Panel A.
#'   Just make sense when working with virtual species, as we really know how
#'   the ellipsoid is
#' @param jitter Logical; if `TRUE` (default), adds uniform jitter equal to half
#'   the minimum non-zero step size of each variable to remove rounding banding.
#' @param seed Optional integer seed for reproducible jittering.
#' @param save_plot Logical; if `TRUE`, saves the two-panel figure(s) as 600 DPI
#'   PNG(s).
#' @param out_file File path used when `save_plot = TRUE`.
#'
#' @returns Invisibly returns the cleaned environmental plotting `data.frame`
#'   (single scenario) or a named `list` of `data.frame`s (multiple scenarios).
#'
#' @export
plot_multivar_rescue <- function(post_multi, data_rescue,
                                 var_name = c("bio_1", "bio_12"),
                                 boundaries = NULL,
                                 xlab = NULL,
                                 ylab = NULL,
                                 ylim = NULL,
                                 ell = NULL,
                                 jitter = TRUE,
                                 seed = NULL,
                                 save_plot = FALSE,
                                 out_file = "Figures/Fig_EG-space_multidim.png") {

  if (length(var_name) != 2L) {
    stop("Environmental space 2D plot requires exactly 2 variables in 'var_name'.")
  }
  if (!is.null(seed)) set.seed(seed)

  v1 <- var_name[1L]
  v2 <- var_name[2L]
  if (is.null(xlab)) xlab <- sprintf("%s (T1)", v1)
  if (is.null(ylab)) ylab <- sprintf("%s (T1)", v2)

  # 1. Normalize Single vs. Multi-Scenario Inputs (via R/utils.R)
  norm_dr    <- normalize_dr(data_rescue)
  is_multi   <- norm_dr$is_multi
  scen_names <- norm_dr$scen_names
  dr_list    <- norm_dr$dr_list

  if (is_multi) {
    if (!is.list(post_multi) || !all(scen_names %in% names(post_multi))) {
      stop("When 'data_rescue' is a multi-scenario list, 'post_multi' must be a named list with matching scenario names.")
    }
    post_list <- post_multi
  } else {
    post_list <- list(T1 = post_multi)
  }

  all_df   <- vector("list", length(scen_names))
  names(all_df) <- scen_names
  req_cols <- c("x", "y", "binary_T1", paste0(v1, "_T1"), paste0(v2, "_T1"))

  for (sc in scen_names) {
    df_sc   <- dr_list[[sc]]
    post_sc <- post_list[[sc]]

    if (!is.list(post_sc) || is.null(post_sc$rasters$binRescue)) {
      stop(sprintf("'post_multi$%s' must be a valid output object from `summ_multivar_rescue()`.", sc))
    }

    missing_cols <- setdiff(req_cols, colnames(df_sc))
    if (length(missing_cols) > 0L) {
      stop(sprintf("Missing required columns in scenario '%s': %s",
                   sc, paste(missing_cols, collapse = ", ")))
    }

    ell_sc <- if (is.null(ell)) NULL else if (is.list(ell) && !is.null(ell$cov_matrix)) ell else if (is.list(ell) && sc %in% names(ell)) ell[[sc]] else NULL

    r_bin      <- post_sc$rasters$binRescue
    xy         <- as.matrix(df_sc[, c("x", "y")])
    resc_multi <- terra::extract(r_bin, xy)[, 1]

    var1_vals <- df_sc[[paste0(v1, "_T1")]]
    var2_vals <- df_sc[[paste0(v2, "_T1")]]

    if (jitter) {
      var1_vals <- jitter_precision(var1_vals)
      var2_vals <- jitter_precision(var2_vals)
    }

    df_env <- data.frame(
      var1_T1    = var1_vals,
      var2_T1    = var2_vals,
      bin_T1     = ifelse(is.na(df_sc$binary_T1), 0L, as.integer(df_sc$binary_T1)),
      resc_multi = resc_multi
    )

    keep <- !is.na(df_env$var1_T1) & !is.na(df_env$var2_T1) &
      (df_env$bin_T1 == 1L | !is.na(df_env$resc_multi))
    df2 <- df_env[keep, , drop = FALSE]

    is_stable <- df2$bin_T1 == 1L
    is_resc   <- !is_stable & !is.na(df2$resc_multi) & df2$resc_multi == 1
    is_loss   <- !is_stable & !is.na(df2$resc_multi) & df2$resc_multi == 0

    cols <- rep(NA_character_, nrow(df2))
    cols[is_stable] <- grDevices::adjustcolor("#d9d9d9", alpha.f = 0.50)
    cols[is_loss]   <- grDevices::adjustcolor("#ff7d00", alpha.f = 0.25)
    cols[is_resc]   <- grDevices::adjustcolor("#15616d", alpha.f = 0.95)

    pchs <- rep(20, nrow(df2))
    pchs[is_resc] <- 17

    draw_rank <- ifelse(is_stable, 1L, ifelse(is_loss, 2L, 3L))
    ord  <- order(draw_rank)
    df2  <- df2[ord, , drop = FALSE]
    cols <- cols[ord]
    pchs <- pchs[ord]

    r_T1 <- terra::rast(r_bin)
    r_T1[] <- NA_real_
    cells_T1 <- terra::cellFromXY(r_T1, xy[df_env$bin_T1 == 1L, , drop = FALSE])
    r_T1[cells_T1] <- 1

    r_bin_fac <- terra::as.factor(r_bin)
    levels(r_bin_fac) <- data.frame(
      value = c(0, 1),
      label = c("no adaptation (loss)", "potential for rescue")
    )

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

    graphics::plot(
      df2$var1_T1, df2$var2_T1,
      col  = cols,
      pch  = pchs,
      cex  = 1.3,
      main = paste0("a) Multivariate rescue in environmental space", sc_title_sfx),
      adj  = 0,
      xlab = "",
      ylab = "",
      ylim = ylim
    )
    graphics::box()
    graphics::mtext(xlab, cex = 0.95, side = 1, font = 2, line = 2.5)
    graphics::mtext(ylab, cex = 0.95, side = 2, font = 2, line = 2.3)

    if (!is.null(ell_sc)) {
      ell_coords <- ellipse::ellipse(
        ell_sc$cov_matrix,
        centre = ell_sc$centroid,
        level  = ell_sc$cl
      )
      graphics::lines(ell_coords, col = "black", lwd = 3)
    }

    graphics::legend(
      "topleft",
      legend = c(
        "suitable (ENM)",
        "no adaptation (loss)",
        sprintf("potential for rescue (%s + %s)", v1, v2)
      ),
      col = c(
        grDevices::adjustcolor("#d9d9d9", alpha.f = 0.80),
        grDevices::adjustcolor("#ff7d00", alpha.f = 0.25),
        grDevices::adjustcolor("#15616d", alpha.f = 0.95)
      ),
      pch = c(20, 20, 17),
      bty = "n",
      cex = 1.0
    )

    if (!is.null(boundaries)) {
      terra::plot(boundaries, col = "#ffffff", border = NA,
                  main = paste0("b) Multivariate rescue in geographic space", sc_title_sfx))
      terra::plot(r_T1, col = "#d9d9d9", legend = FALSE, add = TRUE)
      terra::plot(
        r_bin_fac,
        col  = c(grDevices::adjustcolor("#ff7d00", alpha.f = 0.5),
                 grDevices::adjustcolor("#15616d", alpha.f = 0.95)),
        type = "classes",
        plg  = list(x = "bottomleft", title = "", cex = 1.1),
        add  = TRUE
      )
      terra::lines(boundaries, col = "black", lwd = 0.3)
    } else {
      terra::plot(r_T1, col = "#d9d9d9", legend = FALSE,
                  main = paste0("b) Multivariate rescue in geographic space", sc_title_sfx))
      terra::plot(
        r_bin_fac,
        col  = c(grDevices::adjustcolor("#ff7d00", alpha.f = 0.5),
                 grDevices::adjustcolor("#15616d", alpha.f = 0.95)),
        type = "classes",
        plg  = list(x = "bottomleft", title = "", cex = 1.1),
        add  = TRUE
      )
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
