#' Identify Trailing Edge and Range Changes Between Two Time Periods
#'
#' Compares present (`T0`) and future (`T1`) binary species geographic range rasters to
#' classify cells into range **loss** (trailing edge), **gain** (leading edge),
#' and **stable** areas, and computes the area (km²) and percentage of each
#' class relative to the baseline (`T0`) range.
#'
#' Supports either a single `T1` scenario (`SpatRaster`) or multiple `T1`
#' scenarios (a named `list` of `SpatRaster` objects, such as different GCMs
#' or SSPs).
#'
#' @param binary_T0 A single-layer `terra::SpatRaster` representing the baseline
#'   binary range (`1` = suitable, `0` = unsuitable) for `T0`.
#' @param binary_T1 Either a single `terra::SpatRaster` or a named `list` of
#'   `terra::SpatRaster` objects representing future binary range(s) for `T1`.
#' @param boundaries Optional `terra::SpatVector` polygon boundary for geographic
#'   context.
#' @param plot_rasters Logical; if `TRUE`, plots the range change and trailing
#'   edge rasters side by side. Default is `TRUE`.
#' @param save_rasters Logical; if `TRUE`, writes `changes` and `trailing_edge`
#'   GeoTIFF rasters to `out_dir`. Default is `FALSE`.
#' @param out_dir Character path to the output directory. Required when
#'   `save_rasters = TRUE`.
#'
#' @return If a single `binary_T1` is provided, returns a list containing:
#'   - `summary`: a `data.frame` with columns `value` (`1`, `2`, `3`), `layer`
#'     (`"loss"`, `"gain"`, `"stable"`), `area` (km²), and `perc` (% relative to
#'     the `T0` baseline range `loss + stable`).
#'   - `changes_raster`: `SpatRaster` coded `0` (unsuitable), `1` (loss),
#'     `2` (gain), and `3` (stable).
#'   - `trailing_edge_raster`: binary `SpatRaster` (`1` = trailing edge / loss,
#'     `0` = otherwise).
#'   If a named `list` is provided for `binary_T1`, returns a named `list` of
#'   such results—one per scenario.
#'
#' @export
trailing_edge <- function(binary_T0,
                          binary_T1,
                          boundaries = NULL,
                          plot_rasters = TRUE,
                          save_rasters = FALSE,
                          out_dir = NULL) {

  # 1. Input Validation
  if (missing(binary_T0)) {
    stop("Argument 'binary_T0' must be defined.")
  }
  if (missing(binary_T1)) {
    stop("Argument 'binary_T1' must be defined.")
  }
  if (!inherits(binary_T0, "SpatRaster")) {
    stop("Argument 'binary_T0' must be a 'SpatRaster'.")
  }

  is_multi_scenario <- is.list(binary_T1) && !inherits(binary_T1, "SpatRaster")

  if (is_multi_scenario) {
    if (length(binary_T1) == 0L || !all(vapply(binary_T1, inherits, logical(1), "SpatRaster"))) {
      stop("When 'binary_T1' is a list, all elements must be 'SpatRaster' objects.")
    }
    if (is.null(names(binary_T1)) || any(!nzchar(names(binary_T1)))) {
      names(binary_T1) <- paste0("scenario_", seq_along(binary_T1))
    }
    bin_T1_list <- binary_T1
  } else if (inherits(binary_T1, "SpatRaster")) {
    bin_T1_list <- list(T1 = binary_T1)
  } else {
    stop("Argument 'binary_T1' must be a 'SpatRaster' or a named list of 'SpatRaster' objects.")
  }

  if (save_rasters) {
    if (is.null(out_dir)) {
      stop("Argument 'out_dir' must be defined when save_rasters = TRUE.")
    }
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE)
    }
  }

  scen_names <- names(bin_T1_list)
  out_list <- vector("list", length(scen_names))
  names(out_list) <- scen_names

  # Set up graphics device reset once if plotting
  if (plot_rasters) {
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(oldpar), add = TRUE)
  }

  # 2. Compute Trailing Edge & Range Changes per Scenario
  for (sc in scen_names) {
    b_t1 <- bin_T1_list[[sc]]

    # trailing edge in T1 (predicted losses in binary suitable range)
    trailingEdge <- terra::ifel(binary_T0 == 1 & b_t1 == 0, 1, 0)
    names(trailingEdge) <- "trailing_edge"

    # changes: 0 = unsuitable, 1 = loss, 2 = gain, 3 = stable
    changes <- binary_T0 + (b_t1 * 2)
    names(changes) <- "changes"

    # Safe area calculation (handles missing classes cleanly)
    ar <- terra::expanse(changes, byValue = TRUE, unit = "km")
    get_area <- function(val) {
      idx <- which(ar$value == val)
      if (length(idx) == 0L) 0 else ar$area[idx[1L]]
    }

    area_loss   <- get_area(1)
    area_gain   <- get_area(2)
    area_stable <- get_area(3)
    area_T0     <- area_loss + area_stable

    areas_T1 <- data.frame(
      value = c(1L, 2L, 3L),
      layer = c("loss", "gain", "stable"),
      area  = c(area_loss, area_gain, area_stable),
      perc  = if (area_T0 > 0) (c(area_loss, area_gain, area_stable) / area_T0) * 100 else c(0, 0, 0)
    )

    if (is_multi_scenario) {
      areas_T1$scenario <- sc
    }

    # Save rasters if TRUE
    if (save_rasters) {
      sfx <- if (is_multi_scenario) paste0("_", sc) else ""
      terra::writeRaster(
        changes,
        filename  = file.path(out_dir, sprintf("changes%s.tif", sfx)),
        overwrite = TRUE
      )
      terra::writeRaster(
        trailingEdge,
        filename  = file.path(out_dir, sprintf("trailing_edge%s.tif", sfx)),
        overwrite = TRUE
      )
    }

    # Plot rasters if TRUE
    if (plot_rasters) {
      title_sfx <- if (is_multi_scenario) sprintf(" (%s)", sc) else ""

      changes_map <- data.frame(
        value = c(0, 1, 2, 3),
        label = c("unsuitable", "loss", "gain", "stable"),
        col   = c(
          "#ffffff",
          grDevices::adjustcolor("#ff7d00", alpha.f = 0.5),
          grDevices::adjustcolor("#009E73", alpha.f = 0.5),
          grDevices::adjustcolor("#d9d9d9", alpha.f = 0.5)
        ),
        stringsAsFactors = FALSE
      )
      present_ch <- sort(unique(terra::values(changes, na.rm = TRUE)[, 1]))
      changes_sub <- changes_map[changes_map$value %in% present_ch, , drop = FALSE]

      changes_fac <- terra::as.factor(changes)
      levels(changes_fac) <- changes_sub[, c("value", "label")]

      te_map <- data.frame(
        value = c(0, 1),
        label = c("other", "trailing edge"),
        col   = c("#ffffff", grDevices::adjustcolor("#ff7d00", alpha.f = 0.5)),
        stringsAsFactors = FALSE
      )
      present_te <- sort(unique(terra::values(trailingEdge, na.rm = TRUE)[, 1]))
      te_sub <- te_map[te_map$value %in% present_te, , drop = FALSE]

      te_fac <- terra::as.factor(trailingEdge)
      levels(te_fac) <- te_sub[, c("value", "label")]

      graphics::par(mfrow = c(1, 2))
      terra::plot(
        changes_fac,
        col  = changes_sub$col,
        type = "classes",
        plg  = list(x = "topleft", title = "", cex = 0.9),
        main = paste0("Range Changes", title_sfx)
      )
      if (!is.null(boundaries)) terra::lines(boundaries, col = "black", lwd = 0.3)

      terra::plot(
        te_fac,
        col  = te_sub$col,
        type = "classes",
        plg  = list(x = "topleft", title = "", cex = 0.9),
        main = paste0("Trailing Edge", title_sfx)
      )
      if (!is.null(boundaries)) terra::lines(boundaries, col = "black", lwd = 0.3)
    }


    out_list[[sc]] <- list(
      summary              = areas_T1,
      changes_raster       = changes,
      trailing_edge_raster = trailingEdge
    )
  }

  if (is_multi_scenario) {
    return(out_list)
  } else {
    return(out_list[[1L]])
  }
}
