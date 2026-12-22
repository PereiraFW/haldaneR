#' Prepare Spatial Data for Evolutionary Rescue Simulations
#'
#' Validates, aggregates, and converts present (`T0`) and
#' future (`T1`) environmental variables, continuous suitability, and binary
#' suitable rasters, and optional species occurrence records, into standardized
#' `data.frame` objects ready for `uni_fit_landscape()`, `multi_fit_landscape()`,
#' `run_univar_rescue()`, and `run_multivar_rescue()`.
#'
#' Supports either a single future scenario (`SpatRaster` inputs) or multiple
#' future scenarios (named `list`s of `SpatRaster` objects, such as different
#' GCMs or SSPs).
#'
#' @param occ Optional `data.frame` containing species occurrence coordinates.
#'   If provided, occurrences are rasterized into a binary `presence` column
#'   (`1` = presence, `0` = absence). Default is `NULL`.
#' @param x Character string naming the longitude/x-coordinate column in `occ`.
#'   Default is `"x"`.
#' @param y Character string naming the latitude/y-coordinate column in `occ`.
#'   Default is `"y"`.
#' @param species Optional character string specifying the species name, added
#'   as a `species` column in the output `data.frame`(s). Default is `NULL`.
#' @param var_T0 A `terra::SpatRaster` with one or more environmental variable
#'   layers for the baseline/present period (`T0`).
#' @param var_T1 Either a single `terra::SpatRaster` (one scenario) or a named
#'   `list` of `terra::SpatRaster` objects (multiple GCM/SSP scenarios) for the
#'   future period (`T1`). Layer names should match `var_T0`.
#' @param suitability_T0 A single-layer `terra::SpatRaster` of habitat suitability
#'   for `T0`.
#' @param suitability_T1 Either a single `terra::SpatRaster` or a named `list` of
#'   `terra::SpatRaster` objects matching the names of `var_T1`.
#' @param binary_T0 A single-layer `terra::SpatRaster` of the binary suitable range
#'   (`1` = suitable, `0` = unsuitable) for `T0`.
#' @param binary_T1 Either a single `terra::SpatRaster` or a named `list` of
#'   `terra::SpatRaster` objects matching the names of `var_T1`.
#' @param res Optional numeric scalar (square cells) or 2-element vector
#'   `c(xres, yres)` specifying a coarser target spatial resolution for
#'   aggregation, expressed in the **same units (CRS) as the input rasters**
#'   (e.g., decimal degrees for lon/lat rasters, or meters for projected
#'   rasters).Continuous layers (`var`, `suitability`) are aggregated with
#'   `fun = "mean"`, and binary range maps (`binary`) with `fun = "max"`.
#'   Throws an error if finer than the original raster resolution.
#' @param write_file Logical; if `TRUE`, saves the output as an `.RDS` file
#'   (`data_rescue.RDS`) inside `out_dir`. Default is `FALSE`.
#' @param out_dir Character path to the output directory. Required when
#'   `write_file = TRUE`.
#' @param seed Optional integer seed reserved for reproducibility. Default is `21`.
#'
#' @return If a single `T1` scenario is provided, returns a `data.frame` with
#'   columns `x`, `y`, `<var>_T0`, `<var>_T1`, `suitability_T0`,
#'   `suitability_T1`, `binary_T0`, `binary_T1`, and (when supplied) `presence`,
#'   `species`, and `scenario`. If multiple `T1` scenarios are provided as named
#'   lists, returns a named `list` of such `data.frame`s—one per scenario.
#'
#' @export
data_rescue <- function(occ = NULL, x = "x", y = "y", species = NULL,
                        var_T0, var_T1, suitability_T0,
                        suitability_T1, binary_T0, binary_T1,
                        res = NULL,
                        write_file = FALSE, out_dir = NULL, seed = 21) {

  # 1. Input Class & Argument Validation
  if (!is.null(occ)) {
    if (!inherits(occ, "data.frame")) {
      stop("Argument 'occ' must be a 'data.frame'.")
    }
    if (!x %in% colnames(occ) || !y %in% colnames(occ)) {
      stop("'x' and/or 'y' are not column names in 'occ'.")
    }
  }
  if (!is.null(species) && !inherits(species, "character")) {
    stop("Argument 'species' must be a 'character'.")
  }
  if (!inherits(var_T0, "SpatRaster")) {
    stop("Argument 'var_T0' must be a 'SpatRaster'.")
  }
  if (!inherits(suitability_T0, "SpatRaster")) {
    stop("Argument 'suitability_T0' must be a 'SpatRaster'.")
  }
  if (!inherits(binary_T0, "SpatRaster")) {
    stop("Argument 'binary_T0' must be a 'SpatRaster'.")
  }

  # Normalize T1 inputs into named lists (handles both single SpatRaster and lists)
  is_multi_scenario <- is.list(var_T1) && !inherits(var_T1, "SpatRaster")

  to_scenario_list <- function(obj, arg_name) {
    if (inherits(obj, "SpatRaster")) {
      return(list(T1 = obj))
    }
    if (is.list(obj) && length(obj) > 0L) {
      all_rast <- all(vapply(obj, inherits, logical(1), "SpatRaster"))
      if (!all_rast) {
        stop(sprintf("All elements in '%s' must be 'SpatRaster' objects.", arg_name))
      }
      if (is.null(names(obj)) || any(!nzchar(names(obj)))) {
        names(obj) <- paste0("scenario_", seq_along(obj))
      }
      return(obj)
    }
    stop(sprintf("Argument '%s' must be a 'SpatRaster' or a non-empty list of 'SpatRaster' objects.", arg_name))
  }

  var_T1_list  <- to_scenario_list(var_T1, "var_T1")
  suit_T1_list <- to_scenario_list(suitability_T1, "suitability_T1")
  bin_T1_list  <- to_scenario_list(binary_T1, "binary_T1")

  scen_names <- names(var_T1_list)
  if (!identical(names(suit_T1_list), scen_names) || !identical(names(bin_T1_list), scen_names)) {
    stop("'var_T1', 'suitability_T1', and 'binary_T1' must have the same number of scenarios and identical names.")
  }

  # 2. Check That All Input Rasters Have Matching Spatial Resolution
  ref_res <- terra::res(var_T0)

  check_res <- function(r, r_name) {
    curr_res <- terra::res(r)
    if (!isTRUE(all.equal(ref_res, curr_res, tolerance = 1e-6))) {
      stop(sprintf(
        "Spatial resolution mismatch: '%s' (%g x %g) does not match 'var_T0' (%g x %g).",
        r_name, curr_res[1], curr_res[2], ref_res[1], ref_res[2]
      ))
    }
  }

  check_res(suitability_T0, "suitability_T0")
  check_res(binary_T0, "binary_T0")

  for (sc in scen_names) {
    check_res(var_T1_list[[sc]],  sprintf("var_T1$%s", sc))
    check_res(suit_T1_list[[sc]], sprintf("suitability_T1$%s", sc))
    check_res(bin_T1_list[[sc]],  sprintf("binary_T1$%s", sc))
  }

  # 3. Optional Spatial Aggregation via `res` Argument
  if (!is.null(res)) {
    if (!is.numeric(res) || !length(res) %in% c(1L, 2L) || any(res <= 0) || any(!is.finite(res))) {
      stop("Argument 'res' must be a positive numeric scalar or a 2-element vector c(xres, yres).")
    }
    target_res <- if (length(res) == 1L) rep(res, 2L) else res

    if (any(target_res < ref_res - 1e-8)) {
      stop(sprintf(
        "Requested resolution (%g x %g) is finer than the original raster resolution (%g x %g). Cannot disaggregate.",
        target_res[1], target_res[2], ref_res[1], ref_res[2]
      ))
    }

    if (!isTRUE(all.equal(target_res, ref_res, tolerance = 1e-6))) {
      agg_fact <- round(target_res / ref_res)
      if (!isTRUE(all.equal(ref_res * agg_fact, target_res, tolerance = 1e-5))) {
        warning(sprintf(
          "Requested 'res' is not an exact integer multiple of original resolution; aggregating by factor %d x %d (resulting res: %g x %g).",
          agg_fact[1], agg_fact[2], ref_res[1] * agg_fact[1], ref_res[2] * agg_fact[2]
        ), call. = FALSE)
      }

      var_T0         <- terra::aggregate(var_T0,         fact = agg_fact, fun = "mean", na.rm = TRUE)
      suitability_T0 <- terra::aggregate(suitability_T0, fact = agg_fact, fun = "mean", na.rm = TRUE)
      binary_T0      <- terra::aggregate(binary_T0,      fact = agg_fact, fun = "max",  na.rm = TRUE)

      for (sc in scen_names) {
        var_T1_list[[sc]]  <- terra::aggregate(var_T1_list[[sc]],  fact = agg_fact, fun = "mean", na.rm = TRUE)
        suit_T1_list[[sc]] <- terra::aggregate(suit_T1_list[[sc]], fact = agg_fact, fun = "mean", na.rm = TRUE)
        bin_T1_list[[sc]]  <- terra::aggregate(bin_T1_list[[sc]],  fact = agg_fact, fun = "max",  na.rm = TRUE)
      }
    }
  }

  # 4. Alert if Working Resolution Is Finer Than 5 Arc-Minutes (~8.3 x 8.3 km)
  final_res <- terra::res(var_T0)
  is_fine <- if (terra::is.lonlat(var_T0)) {
    any(final_res < (5 / 60) - 1e-6)
  } else {
    any(final_res < 8333)
  }

  if (is_fine) {
    message(
      "Note: The raster spatial resolution is finer than 5 arc-minutes (~8.3 x 8.3 km). ",
      "Running simulations at this grain size can be computationally intensive and may not ",
      "represent an ecologically realistic population grain size. Consider setting 'res' to aggregate."
    )
  }

  # 5. Output Directory Check
  if (write_file) {
    if (is.null(out_dir)) {
      stop("Argument 'out_dir' must be defined when write_file = TRUE.")
    }
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE)
    }
  }

  # 6. Prepare T0 Stack (Shared Across All Scenarios)
  names(var_T0)         <- paste0(names(var_T0), "_T0")
  names(suitability_T0) <- "suitability_T0"
  names(binary_T0)      <- "binary_T0"

  if (!is.null(occ)) {
    occ_vec   <- terra::vect(occ, geom = c(x, y), crs = terra::crs(var_T0))
    pres_rast <- terra::rasterize(occ_vec, var_T0[[1]], field = 1, background = 0)
    names(pres_rast) <- "presence"
    stack_T0 <- c(var_T0, suitability_T0, binary_T0, pres_rast)
  } else {
    stack_T0 <- c(var_T0, suitability_T0, binary_T0)
  }

  # 7. Build One Standardized data.frame per T1 Scenario
  out_list <- vector("list", length(scen_names))
  names(out_list) <- scen_names

  for (sc in scen_names) {
    v_t1 <- var_T1_list[[sc]]
    s_t1 <- suit_T1_list[[sc]]
    b_t1 <- bin_T1_list[[sc]]

    names(v_t1) <- paste0(names(v_t1), "_T1")
    names(s_t1) <- "suitability_T1"
    names(b_t1) <- "binary_T1"

    sc_stack <- c(stack_T0, v_t1, s_t1, b_t1)
    sc_df    <- terra::as.data.frame(sc_stack, xy = TRUE, na.rm = TRUE)

    if (!is.null(species)) {
      sc_df$species <- species
    }
    if (is_multi_scenario) {
      sc_df$scenario <- sc
    }

    out_list[[sc]] <- sc_df
  }

  # Return a single data.frame when one scenario is passed, or a named list otherwise
  out <- if (is_multi_scenario) out_list else out_list[[1L]]

  if (write_file) {
    saveRDS(out, file.path(out_dir, "data_rescue.RDS"))
  }

  return(out)
}
