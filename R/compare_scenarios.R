#' Compare Evolutionary Rescue Results Across Multiple Scenarios
#'
#' Aggregates rescued trailing-edge area tables and builds spatial consensus
#' rasters (number and proportion of scenarios predicting rescue) across a
#' named multi-scenario output list returned by \code{summ_univar_rescue()} or
#' \code{summ_multivar_rescue()}.
#'
#' @param post_res Named \code{list} of scenario results returned by
#'   \code{summ_univar_rescue()} or \code{summ_multivar_rescue()} (must contain
#'   at least 2 scenarios).
#' @param var Optional character string specifying which binary rescue layer to
#'   aggregate for consensus mapping when \code{post_res} comes from
#'   \code{summ_univar_rescue()} (e.g., \code{"bio_1"}). If \code{NULL}
#'   (default), uses \code{binRescue} for multivariate outputs or
#'   \code{binRescue_all} (cells rescued in all modeled traits) for univariate
#'   outputs.
#' @param boundary_vect Optional \code{terra::SpatVector} boundary for plotting
#'   overlays.
#' @param plot Logical; if \code{TRUE} (default), plots the consensus map and a
#'   grouped bar chart of rescued trailing-edge area (\%) by scenario.
#' @param write_files Logical; if \code{TRUE}, saves the combined area CSV and
#'   consensus GeoTIFF rasters to \code{out_dir}.
#' @param out_dir Directory path where outputs are saved when
#'   \code{write_files = TRUE}.
#' @param tag Optional character suffix appended to output filenames.
#'
#' @returns A named \code{list} containing:
#' \itemize{
#'   \item \code{areas_all}: Combined \code{data.frame} of rescued area (km2 and
#'     \%) across all scenarios.
#'   \item \code{consensus_count}: \code{terra::SpatRaster} giving the number of
#'     scenarios predicting rescue in each trailing-edge cell.
#'   \item \code{consensus_prop}: \code{terra::SpatRaster} giving the proportion
#'     (0 to 1) of scenarios predicting rescue across the scenarios where that
#'     cell is on the trailing edge.
#' }
#'
#' @export
compare_scenarios <- function(post_res,
                              var = NULL,
                              boundary_vect = NULL,
                              plot = TRUE,
                              write_files = FALSE,
                              out_dir = NULL,
                              tag = NULL) {

  if (!is.list(post_res) || length(post_res) < 2L) {
    stop("'post_res' must be a named list with at least 2 scenarios.")
  }
  scen_names <- names(post_res)
  if (is.null(scen_names) || any(!nzchar(scen_names))) {
    stop("'post_res' must be a named list matching scenario names.")
  }
  if (write_files && is.null(out_dir)) {
    stop("'out_dir' must be defined when write_files = TRUE.")
  }
  if (write_files && !dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }

  sfx <- if (!is.null(tag) && nzchar(tag)) paste0("_", tag) else ""

  # 1. Stack Area Summary Tables
  area_list <- lapply(scen_names, function(sc) {
    df <- post_res[[sc]]$areas
    if (is.null(df) || !is.data.frame(df)) {
      stop(sprintf("Scenario '%s' is missing a valid '$areas' data.frame.", sc))
    }
    df$scenario <- sc
    df[, c("scenario", setdiff(colnames(df), "scenario")), drop = FALSE]
  })
  areas_all <- do.call(rbind, area_list)
  rownames(areas_all) <- NULL

  # 2. Extract Binary Rescue Rasters & Build Consensus Maps
  is_multivar <- !is.null(post_res[[1L]]$rasters$binRescue)

  bin_rasters <- lapply(scen_names, function(sc) {
    rl <- post_res[[sc]]$rasters
    if (is_multivar) {
      r <- rl$binRescue
      if (is.null(r)) stop(sprintf("Scenario '%s' missing 'rasters$binRescue'.", sc))
      r
    } else if (!is.null(var)) {
      if (!var %in% names(rl)) {
        stop(sprintf("Variable '%s' not found in 'post_res$%s$rasters'.", var, sc))
      }
      rl[[var]]$binRescue
    } else {
      r_all <- rl$binRescue_all
      if (is.null(r_all)) stop(sprintf("Scenario '%s' missing 'rasters$binRescue_all'.", sc))
      n_vars <- length(setdiff(names(rl), c("binRescue_all", "rTrailTotal_lambda")))
      terra::ifel(r_all == n_vars, 1, 0)
    }
  })

  r_stack         <- terra::rast(bin_rasters)
  n_trailing_scen <- terra::app(r_stack, fun = function(x) sum(!is.na(x)))
  consensus_count <- terra::app(r_stack, fun = sum, na.rm = TRUE)
  consensus_count <- terra::mask(consensus_count, terra::ifel(n_trailing_scen > 0, 1, NA))
  consensus_prop  <- consensus_count / n_trailing_scen

  names(consensus_count) <- "consensus_rescue_count"
  names(consensus_prop)  <- "consensus_rescue_prop"

  # 3. Optional Plotting
  if (plot) {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)

    lbl_mode <- if (is_multivar) "Multivariate" else if (!is.null(var)) var else "All traits"
    terra::plot(
      consensus_prop,
      main = sprintf("Scenario Consensus: Rescue Proportion (%s)", lbl_mode),
      col  = grDevices::colorRampPalette(c("#ff7d00", "#e0e0e0", "#15616d", "#001524"))(100),
      range = c(0, 1)
    )
    if (!is.null(boundary_vect)) terra::plot(boundary_vect, add = TRUE)

    plot_df <- if (is_multivar) {
      areas_all
    } else if (!is.null(var)) {
      areas_all[areas_all$rescue == var, , drop = FALSE]
    } else if ("all_variables" %in% areas_all$rescue) {
      areas_all[areas_all$rescue == "all_variables", , drop = FALSE]
    } else {
      areas_all
    }

    graphics::barplot(
      height    = plot_df$perc,
      names.arg = plot_df$scenario,
      las       = 1,
      col       = "#15616d",
      ylab      = "Rescued trailing-edge area (%)",
      main      = sprintf("Rescued Area by Scenario (%s)", lbl_mode)
    )

  }

  # 4. Optional File Export
  if (write_files) {
    utils::write.csv(
      areas_all,
      file.path(out_dir, sprintf("areas_all_scenarios%s.csv", sfx)),
      row.names = FALSE
    )
    terra::writeRaster(
      consensus_count,
      file.path(out_dir, sprintf("consensus_rescue_count%s.tif", sfx)),
      overwrite = TRUE
    )
    terra::writeRaster(
      consensus_prop,
      file.path(out_dir, sprintf("consensus_rescue_prop%s.tif", sfx)),
      overwrite = TRUE
    )
  }

  list(
    areas_all       = areas_all,
    consensus_count = consensus_count,
    consensus_prop  = consensus_prop
  )
}
