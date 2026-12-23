#' Estimate adaptive landscape width (omega2) for one or more independent
#' environmentally associated traits (or, ignoring correlation between/among them)
#'
#' Computes the width of the adaptive landscape (\eqn{\omega^2}) for one or more
#' environmental variables from kernel density estimates pooled across suitable
#' areas in `T0` and `T1` (`binary_T0 == 1 | binary_T1 == 1`), using either
#' Full Width at Half Maximum (`"half-max"`) or Quarter Maximum (`"quarter-max"`).
#'
#' Supports either a single `data.frame` (one scenario) or a named `list` of
#' `data.frame`s returned by `data_rescue()` (multiple GCM/SSP/time-horizon
#' scenarios), computing a separate adaptive landscape per scenario.
#'
#' @param data_rescue A `data.frame` or named `list` of `data.frame`s returned
#'   by `data_rescue()`, containing `binary_T0`, `binary_T1`, and `<var>_T0` /
#'   `<var>_T1` columns.
#' @param var_name Character vector of environmental variable base names
#'   (e.g., `c("bio_1", "bio_12")`).
#' @param group_label Character label appended to plot titles and warning
#'   messages (default: `"range"`). When multiple scenarios are supplied, each
#'   scenario name is appended automatically.
#' @param full_width Character string specifying the density threshold:
#'   `"half-max"` (default; \eqn{0.5 \times \max(f)}) or `"quarter-max"`
#'   (\eqn{0.25 \times \max(f)}). `half-max` represent a stronger stabilizing
#'   selection, while `quarter-max` returns a wider width, moderate stabilizing
#'   selecetion.
#' @param plot Logical; if `TRUE` (default), plots histograms with kernel
#'   density curves and threshold crossings in the active graphics device.
#' @param save_plot Logical; if `TRUE`, saves the multi-panel figure as a
#'   600 DPI PNG inside `fig_dir`. Default is `FALSE`.
#' @param write_file Logical; if `TRUE`, saves the returned list as an `.RDS`
#'   file inside `out_dir`. Default is `FALSE`.
#' @param fig_dir Character path to the figure output directory. Required when
#'   `save_plot = TRUE`.
#' @param out_dir Character path to the data output directory. Required when
#'   `write_file = TRUE`.
#'
#' @return For a single scenario, returns a named `list` with one element per
#'   variable in `var_name` (`fw`, `x_max`, `x_opt`, `sd_weighted`, `x_left`,
#'   `x_right`, `w2`). For multiple scenarios, returns a named `list` of such
#'   lists—one per scenario.
#'
#' @export
uni_fit_landscape <- function(data_rescue,
                              var_name = "Environmental Variable",
                              group_label = "range",
                              full_width = c("half-max", "quarter-max"),
                              plot = TRUE,
                              save_plot = FALSE,
                              write_file = FALSE,
                              fig_dir = NULL,
                              out_dir = NULL) {

  full_width <- match.arg(full_width)

  # 1. Validate Output Directories
  if (write_file) {
    if (is.null(out_dir)) {
      stop("Argument 'out_dir' must be defined when write_file = TRUE.")
    }
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE)
    }
  }

  if (save_plot) {
    if (is.null(fig_dir)) {
      stop("Argument 'fig_dir' must be defined when save_plot = TRUE.")
    }
    if (!dir.exists(fig_dir)) {
      dir.create(fig_dir, recursive = TRUE)
    }
  }

  # 2. Normalize Single data.frame vs. Named List of Scenarios
  is_multi_scenario <- is.list(data_rescue) && !is.data.frame(data_rescue)

  if (is_multi_scenario) {
    if (length(data_rescue) == 0L || !all(vapply(data_rescue, is.data.frame, logical(1)))) {
      stop("When 'data_rescue' is a list, all elements must be 'data.frame' objects.")
    }
    if (is.null(names(data_rescue)) || any(!nzchar(names(data_rescue)))) {
      names(data_rescue) <- paste0("scenario_", seq_along(data_rescue))
    }
    dr_list <- data_rescue
  } else if (is.data.frame(data_rescue)) {
    dr_list <- list(T1 = data_rescue)
  } else {
    stop("Argument 'data_rescue' must be a 'data.frame' or a named list of 'data.frame's.")
  }

  cols_T0  <- paste0(var_name, "_T0")
  cols_T1  <- paste0(var_name, "_T1")
  req_cols <- c("binary_T0", "binary_T1", cols_T0, cols_T1)

  n_vars <- length(var_name)
  n_cols <- if (n_vars <= 3L) n_vars else ceiling(sqrt(n_vars))
  n_rows <- ceiling(n_vars / n_cols)

  if (plot) {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)
  }

  # Helper to draw a single histogram + density threshold overlay
  draw_hist <- function(p_dat, sc_label) {
    graphics::hist(
      p_dat$env_vals, probability = TRUE,
      main = sprintf("Full width at %s\n(Density ~ %s [%s])",
                     full_width, p_dat$curr_var, sc_label),
      xlab = p_dat$curr_var, ylab = "Density",
      col = "#d9d9d9", border = "white", breaks = 20
    )
    graphics::lines(p_dat$x_grid, p_dat$y_pred, col = "#001524", lwd = 2)
    graphics::abline(h = p_dat$y_thr, col = "#15616d", lty = 2)
    graphics::points(c(p_dat$x_l, p_dat$x_r), c(p_dat$y_thr, p_dat$y_thr),
                     col = "#15616d", pch = 19, cex = 1.5)
  }

  # 3. Loop Over Scenarios
  scen_names <- names(dr_list)
  all_results <- vector("list", length(scen_names))
  names(all_results) <- scen_names

  for (sc in scen_names) {
    df_sc    <- dr_list[[sc]]
    sfx      <- if (is_multi_scenario) paste0("_", sc) else ""
    sc_label <- if (is_multi_scenario) sprintf("%s - %s", group_label, sc) else group_label

    missing_cols <- setdiff(req_cols, colnames(df_sc))
    if (length(missing_cols) > 0L) {
      stop(sprintf("Missing columns in scenario '%s': %s", sc, paste(missing_cols, collapse = ", ")))
    }

    id_rg <- which(df_sc$binary_T0 == 1 | df_sc$binary_T1 == 1)
    if (length(id_rg) == 0L) {
      stop(sprintf("No suitable cells found (binary_T0 == 1 | binary_T1 == 1) in scenario '%s'.", sc))
    }

    if (plot) {
      graphics::par(mfrow = c(n_rows, n_cols))
    }

    results   <- vector("list", n_vars)
    names(results) <- var_name
    plot_data <- vector("list", n_vars)

    for (i in seq_along(var_name)) {
      curr_var <- var_name[i]

      env_vals <- c(df_sc[[cols_T0[i]]][id_rg], df_sc[[cols_T1[i]]][id_rg])
      env_vals <- as.numeric(stats::na.omit(env_vals))

      if (length(env_vals) < 2L) {
        stop(sprintf("Insufficient non-NA values for '%s' in scenario '%s'.", curr_var, sc))
      }

      dens   <- stats::density(env_vals, n = 1000)
      x_grid <- dens$x
      y_pred <- dens$y

      max_idx <- which.max(y_pred)
      y_max   <- y_pred[max_idx]
      x_max   <- x_grid[max_idx]

      y_thr <- if (full_width == "quarter-max") y_max / 4 else y_max / 2

      lside <- which(x_grid < x_max)
      rside <- which(x_grid > x_max)

      min_y_left <- if (length(lside) > 0L) min(y_pred[lside]) else y_max
      if (length(lside) == 0L || min_y_left > y_thr) {
        x_l <- min(x_grid)
        warning(sprintf("Left-truncated curve for %s (%s). Left limit defined as grid minimum.",
                        curr_var, sc_label), call. = FALSE)
      } else {
        idx_l <- which.min(abs(y_pred[lside] - y_thr))
        x_l   <- x_grid[lside][idx_l]
      }

      min_y_right <- if (length(rside) > 0L) min(y_pred[rside]) else y_max
      if (length(rside) == 0L || min_y_right > y_thr) {
        x_r <- max(x_grid)
        warning(sprintf("Right-truncated curve for %s (%s). Right limit defined as grid maximum.",
                        curr_var, sc_label), call. = FALSE)
      } else {
        idx_r <- which.min(abs(y_pred[rside] - y_thr))
        x_r   <- x_grid[rside][idx_r]
      }

      fw_val <- x_r - x_l

      plot_data[[i]] <- list(
        env_vals = env_vals,
        curr_var = curr_var,
        x_grid   = x_grid,
        y_pred   = y_pred,
        y_thr    = y_thr,
        x_l      = x_l,
        x_r      = x_r
      )

      if (plot) {
        draw_hist(plot_data[[i]], sc_label)
      }

      x_opt       <- sum(x_grid * y_pred) / sum(y_pred)
      sd_weighted <- sqrt(sum(y_pred * (x_grid - x_opt)^2) / sum(y_pred))

      d_left_sd  <- abs(x_max - x_l) / sd_weighted
      d_right_sd <- abs(x_r - x_max) / sd_weighted

      left_crosses  <- length(lside) > 0L && !is.na(min_y_left)  && min_y_left <= y_thr
      right_crosses <- length(rside) > 0L && !is.na(min_y_right) && min_y_right <= y_thr

      if (left_crosses && right_crosses) {
        d_sd  <- (d_left_sd + d_right_sd) / 2
        w_val <- (sd_weighted * d_sd)^2
      } else if (left_crosses && !right_crosses) {
        d_sd  <- d_left_sd / 2
        w_val <- ((sd_weighted * d_sd)^2) / 2
      } else if (!left_crosses && right_crosses) {
        d_sd  <- d_right_sd / 2
        w_val <- ((sd_weighted * d_sd)^2) / 2
      } else {
        d_sd  <- NA_real_
        w_val <- NA_real_
        warning(sprintf("Both sides truncated or curve too flat for %s (%s).",
                        curr_var, sc_label), call. = FALSE)
      }

      results[[i]] <- list(
        fw          = fw_val,
        x_max       = x_max,
        x_opt       = x_opt,
        sd_weighted = sd_weighted,
        x_left      = x_l,
        x_right     = x_r,
        w2          = w_val
      )
    }

    if (save_plot) {
      grDevices::png(
        filename = file.path(fig_dir, sprintf("uni_adaptive_landscape%s.png", sfx)),
        units = "in", width = 4.5 * n_cols, height = 4.2 * n_rows, res = 600
      )
      tryCatch({
        graphics::par(mfrow = c(n_rows, n_cols))
        for (i in seq_along(plot_data)) {
          draw_hist(plot_data[[i]], sc_label)
        }
      }, finally = grDevices::dev.off())
    }

    all_results[[sc]] <- results
  }

  out <- if (is_multi_scenario) all_results else all_results[[1L]]

  if (write_file) {
    saveRDS(out, file.path(out_dir, "uni_fit_landscape.RDS"))
  }

  return(out)
}
