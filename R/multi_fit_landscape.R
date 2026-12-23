#' Estimate multivariate adaptive landscape covariance matrix (Omega),
#' considering correlations between/among environmentally associated traits
#'
#' Computes 1D adaptive landscape widths (\eqn{\omega^2}) for each variable in
#' `var_name` and pairwise 2D kernel density surfaces (`MASS::kde2d`) for every
#' unique pair of variables pooled across suitable areas in `T0` and `T1`
#' (`binary_T0 == 1 | binary_T1 == 1`), assembling the full \eqn{n \times n}
#' adaptive landscape covariance matrices (`omega_matrix` and `omega_raw`).
#'
#' Supports either a single `data.frame` (one scenario) or a named `list` of
#' `data.frame`s returned by `data_rescue()` (multiple GCM/SSP/time-horizon
#' scenarios), computing a separate adaptive landscape per scenario.
#'
#' @param data_rescue A `data.frame` or named `list` of `data.frame`s returned
#'   by `data_rescue()`, containing `binary_T0`, `binary_T1`, and `<var>_T0` /
#'   `<var>_T1` columns.
#' @param var_name Character vector of at least 2 environmental variable base
#'   names (e.g., `c("bio_1", "bio_12")` or `c("bio_1", "bio_12", "bio_4")`).
#' @param group_label Character label appended to plot subtitles (default: `"range"`).
#'   When multiple scenarios are supplied, each scenario name is appended automatically.
#' @param full_width Character string specifying the density threshold:
#'   `"half-max"` (default; \eqn{0.5 \times \max(f)}) or `"quarter-max"`
#'   (\eqn{0.25 \times \max(f)}). `half-max` represent a stronger stabilizing
#'   selection, while `quarter-max` returns a wider width, moderate stabilizing
#'   selecetion.
#' @param h_fact Numeric multiplier applied to `MASS::bandwidth.nrd()` smoothing
#'   bandwidths (default: `2`).
#' @param grid_n Integer grid resolution per axis for `MASS::kde2d()` (default: `200`).
#' @param plot Logical; if `TRUE` (default), draws a 2D density plot for each
#'   variable pair.
#' @param save_plot Logical; if `TRUE`, saves each pairwise 2D density plot as a
#'   600 DPI PNG inside `fig_dir`. Default is `FALSE`.
#' @param write_file Logical; if `TRUE`, saves the returned list as
#'   `multi_fit_landscape.RDS` inside `out_dir`. Default is `FALSE`.
#' @param out_dir Character path to the data output directory. Required when
#'   `write_file = TRUE`.
#' @param fig_dir Character path to the figure output directory. Required when
#'   `save_plot = TRUE`.
#'
#' @return For a single scenario, returns a list containing `omega_matrix`,
#'   `omega_raw`, `cor_matrix`, `w2`, `optima`, `peaks`, `var_details`, and
#'   `pairs`. For multiple scenarios, returns a named `list` of such lists—one
#'   per scenario.
#'
#' @export
multi_fit_landscape <- function(data_rescue,
                                var_name,
                                group_label = "range",
                                full_width = c("half-max", "quarter-max"),
                                h_fact = 2,
                                grid_n = 200,
                                plot = TRUE,
                                save_plot = FALSE,
                                write_file = FALSE,
                                out_dir = NULL,
                                fig_dir = NULL) {

  full_width <- match.arg(full_width)

  # 1. Input Validation
  if (!is.character(var_name) || length(var_name) < 2L) {
    stop("'var_name' must contain at least 2 variable names (e.g., c(\"bio_1\", \"bio_12\")).")
  }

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

  # Normalize Single data.frame vs. Named List of Scenarios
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

  cols_T0    <- paste0(var_name, "_T0")
  cols_T1    <- paste0(var_name, "_T1")
  req_cols   <- c("binary_T0", "binary_T1", cols_T0, cols_T1)
  n_vars     <- length(var_name)
  pair_combs <- utils::combn(var_name, 2L, simplify = FALSE)

  # 2. Loop Over Scenarios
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

    env_pool <- data.frame(
      lapply(seq_along(var_name), function(i) {
        c(df_sc[[cols_T0[i]]][id_rg], df_sc[[cols_T1[i]]][id_rg])
      })
    )
    colnames(env_pool) <- var_name
    env_pool <- stats::na.omit(env_pool)

    if (nrow(env_pool) < 2L) {
      stop(sprintf("Insufficient complete observations in scenario '%s' to estimate densities.", sc))
    }

    # Estimate independent 1D w2 details for every variable
    var_details <- stats::setNames(
      lapply(var_name, function(v) {
        calc_1d_w2(env_pool[[v]], full_width = full_width, grid_n = 1000)
      }),
      var_name
    )

    w2_vec     <- vapply(var_details, `[[`, numeric(1), "w2")
    optima_vec <- vapply(var_details, `[[`, numeric(1), "x_opt")
    peaks_vec  <- vapply(var_details, `[[`, numeric(1), "x_max")

    omega_scaled <- matrix(0, nrow = n_vars, ncol = n_vars,
                           dimnames = list(var_name, var_name))
    omega_raw    <- omega_scaled
    cor_mat      <- diag(1, nrow = n_vars, ncol = n_vars)
    dimnames(cor_mat) <- list(var_name, var_name)

    diag(omega_scaled) <- w2_vec
    diag(omega_raw)    <- w2_vec

    pair_results <- list()

    # Pairwise 2D Kernel Density Estimation
    for (pr in pair_combs) {
      v1 <- pr[1L]
      v2 <- pr[2L]
      pair_key <- paste0(v1, "__", v2)

      x_vals <- env_pool[[v1]]
      y_vals <- env_pool[[v2]]

      h_smooth <- c(MASS::bandwidth.nrd(x_vals),
                    MASS::bandwidth.nrd(y_vals)) * h_fact

      dens2d <- MASS::kde2d(x_vals, y_vals, h = h_smooth, n = grid_n)

      dens_df <- expand.grid(var1 = dens2d$x, var2 = dens2d$y)
      dens_df$density <- as.vector(dens2d$z)

      max_density <- max(dens_df$density)
      z_thr <- if (full_width == "quarter-max") max_density / 4 else max_density / 2

      peak_row <- dens_df[which.max(dens_df$density), ]
      x_peak   <- peak_row$var1
      y_peak   <- peak_row$var2

      W_sum <- sum(dens_df$density)
      mu_1  <- sum(dens_df$var1 * dens_df$density) / W_sum
      mu_2  <- sum(dens_df$var2 * dens_df$density) / W_sum

      var_1  <- sum(dens_df$density * (dens_df$var1 - mu_1)^2) / W_sum
      var_2  <- sum(dens_df$density * (dens_df$var2 - mu_2)^2) / W_sum
      cov_12 <- sum(dens_df$density * (dens_df$var1 - mu_1) * (dens_df$var2 - mu_2)) / W_sum
      cor_12 <- cov_12 / sqrt(var_1 * var_2)

      cov_scaled <- cor_12 * sqrt(w2_vec[v1] * w2_vec[v2])

      cor_mat[v1, v2]      <- cor_mat[v2, v1]      <- cor_12
      omega_raw[v1, v2]    <- omega_raw[v2, v1]    <- cov_12
      omega_scaled[v1, v2] <- omega_scaled[v2, v1] <- cov_scaled

      pair_results[[pair_key]] <- list(
        cor        = cor_12,
        cov_raw    = cov_12,
        cov_scaled = cov_scaled,
        peak       = stats::setNames(c(x_peak, y_peak), c(v1, v2)),
        optima     = stats::setNames(c(mu_1, mu_2), c(v1, v2))
      )

      if (plot || save_plot) {
        draw_2d_landscape <- function() {
          old_par <- graphics::par(no.readonly = TRUE)
          on.exit(graphics::par(old_par), add = TRUE)

          pal <- grDevices::hcl.colors(100, palette = "Mako")
          z_rng <- range(dens2d$z, na.rm = TRUE)

          # Layout: main heatmap on left, slim color legend bar on right
          graphics::layout(matrix(c(1, 2), nrow = 1), widths = c(4.5, 0.6))

          # Panel 1: 2D density surface + contour + peak cross
          graphics::par(mar = c(4.5, 4.5, 3.8, 0.8))
          graphics::image(
            x    = dens2d$x,
            y    = dens2d$y,
            z    = dens2d$z,
            col  = pal,
            zlim = z_rng,
            xlab = v1,
            ylab = v2,
            las  = 1
          )
          graphics::contour(
            x      = dens2d$x,
            y      = dens2d$y,
            z      = dens2d$z,
            levels = z_thr,
            col    = "#f0f0f0",
            lwd    = 2,
            drawlabels = FALSE,
            add    = TRUE
          )
          graphics::points(x_peak, y_peak, pch = 3, col = "#f0f0f0", cex = 1.6, lwd = 2)
          graphics::box()
          graphics::mtext(
            sprintf("2D Adaptive Landscape (%s and %s)", v1, v2),
            side = 3, line = 1.8, adj = 0, font = 2, cex = 1.1
          )
          graphics::mtext(
            sprintf("Contour highlights the 2D %s boundary", full_width),
            side = 3, line = 0.5, adj = 0, cex = 0.85, col = "grey30"
          )

          # Panel 2: Color bar legend
          graphics::par(mar = c(9, 0.3, 7.6, 3))
          z_seq <- seq(z_rng[1L], z_rng[2L], length.out = length(pal))
          graphics::image(
            x    = 1,
            y    = z_seq,
            z    = matrix(z_seq, nrow = 1),
            col  = pal,
            axes = FALSE,
            xlab = "",
            ylab = ""
          )
          graphics::axis(4, las = 1, cex.axis = 0.8)
          graphics::box()
          graphics::mtext("Density", side = 3, line = 0.5, font = 2, cex = 0.8)
        }

        if (save_plot) {
          grDevices::png(
            filename = file.path(fig_dir, sprintf("multi_adaptive_landscape_%s_%s%s.png", v1, v2, sfx)),
            units = "in", width = 10, height = 7, res = 600
          )
          tryCatch(draw_2d_landscape(), finally = grDevices::dev.off())
        }

        if (plot) {
          draw_2d_landscape()
        }
      }
    }

    all_results[[sc]] <- list(
      omega_matrix = omega_scaled,
      omega_raw    = omega_raw,
      cor_matrix   = cor_mat,
      w2           = w2_vec,
      optima       = optima_vec,
      peaks        = peaks_vec,
      var_details  = var_details,
      pairs        = pair_results
    )
  }

  out <- if (is_multi_scenario) all_results else all_results[[1L]]

  if (write_file) {
    saveRDS(out, file.path(out_dir, "multi_fit_landscape.RDS"))
  }

  return(out)
}
