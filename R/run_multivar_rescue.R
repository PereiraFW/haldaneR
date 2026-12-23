#' Run spatially explicit multivariate evolutionary rescue simulations
#'
#' Computes multivariate critical rates of environmental change across two or
#' more environmental dimensions. If ranges are specified for any active
#' evolutionary/demographic parameter, the equations run following a Monte Carlo
#' approach by randomly sampling values within those ranges across `nsim`
#' iterations (spatially autocorrelated when `spatial_autocorr = TRUE`, or
#' independently when `spatial_autocorr = FALSE`). If all active parameters are
#' defined as fixed scalars, the equations run deterministically just once
#' (`nsim = 1`), skipping spatial field generation.
#'
#' When multiple scenarios are provided with at least one ranged parameter and
#' `spatial_autocorr = TRUE`, the sparse spatial autocorrelation operator
#' (`A = I - rho * W`) and the shared spatially correlated parameter fields
#' (`h2`, `FST`, `b`, `k`, `g`) are solved **once** across the union of all
#' suitable cells and reused across every scenario.
#'
#' Supports either a single scenario (`data.frame`) or multiple
#' GCM/SSP/time-horizon scenarios (named `list` of `data.frame`s from
#' `data_rescue()`).
#'
#' @param data_rescue A `data.frame` or named `list` of `data.frame`s returned
#'   by `data_rescue()`.
#' @param var_name Character vector of variable base names (e.g., `c("bio_1", "bio_12")`).
#' @param landscape Output list from `multi_fit_landscape()` (single scenario or
#'   named list matching `data_rescue`), containing `$omega_matrix` (or `$omega_raw`).
#' @param use_scaled_omega Logical; if `TRUE` (default), uses `landscape$omega_matrix`.
#' @param sd_source Character string specifying how phenotypic SD (`sdT0`) is
#'   parameterized: currently supports `"binary_T0"`.
#' @param occ_col Optional character string naming the occurrence column in `data_rescue`.
#' @param nsim Integer number of Monte Carlo simulations (default: `1000`).
#' @param spatial_autocorr Logical; if `TRUE` (default), generates spatially
#'   autocorrelated parameter fields by solving `A = I - rho * W` across the
#'   union of suitable cells. If `FALSE`, skips the spatial operator and samples
#'   parameter values independently across cells (`stats::runif()`), which is
#'   much faster for large rasters or quick tests.
#' @param rho Spatial autoregressive coefficient (default: `0.9`).
#' @param neigh Neighborhood search radius in coordinate units (default: `10`).
#' @param h2 Heritability: scalar, 2-element range, or list per trait.
#' @param FST Fixation index: numeric scalar or 2-element range (default: `c(0.1, 0.25)`).
#' @param use_plasticity Logical; if `TRUE` (default), incorporates `b` and `k`.
#' @param b Reaction norm slope (plasticity): scalar or 2-element range (default: `c(0.1, 0.4)`).
#' @param k Plasticity cost curvature: scalar or 2-element range (default: `c(0.4, 0.6)`).
#' @param g Generation count elapsed between `T0` and `T1`: scalar, 2-element
#'   range, or list per scenario (default: `c(60, 75)`).
#' @param lambda Intrinsic growth rate: scalar or 2-element range (default: `c(1.1, 1.3)`).
#' @param keep_sims Logical; if `TRUE`, attaches full trailing-edge simulation matrices.
#' @param verbose Logical; if `TRUE` (default), prints progress messages.
#' @param seed Optional integer seed for reproducibility (default: `21`).
#'
#' @returns For a single scenario, returns a list with `summary`, `cell_stats`,
#'   `idx_trailing`, `idx_conserv`, `n_total`, `var_name`, and (when
#'   `keep_sims = TRUE`) `sims`. For multiple scenarios, returns a named `list`
#'   of such lists—one per scenario.
#'
#' @export
run_multivar_rescue <- function(data_rescue, var_name, landscape,
                                use_scaled_omega = TRUE,
                                sd_source = c("binary_T0", "both"),
                                occ_col = NULL,
                                nsim = 1000,
                                spatial_autocorr = TRUE,
                                rho = 0.9, neigh = 10,
                                h2 = c(0.2, 0.4),
                                FST = c(0.1, 0.25),
                                use_plasticity = TRUE,
                                b = c(0.1, 0.4),
                                k = c(0.4, 0.6),
                                g = c(60, 75),
                                lambda = c(1.1, 1.3),
                                keep_sims = FALSE,
                                verbose = TRUE,
                                seed = 21) {

  sd_source <- match.arg(sd_source)
  if (sd_source != "binary_T0") {
    stop("Multivariate version is currently available only for `sd_source = \"binary_T0\"`.")
  }
  if (!is.null(seed)) set.seed(seed)

  # 1. Normalize Single vs. Multi-Scenario Inputs (via R/utils.R)
  norm_dr    <- normalize_dr(data_rescue)
  is_multi   <- norm_dr$is_multi
  scen_names <- norm_dr$scen_names
  dr_list    <- norm_dr$dr_list

  if (is_multi) {
    if (!is.list(landscape) || !all(scen_names %in% names(landscape))) {
      stop("When 'data_rescue' is a multi-scenario list, 'landscape' must be a named list with matching scenario names.")
    }
    land_list <- landscape
  } else {
    land_list <- list(T1 = landscape)
  }

  # Parse parameters (via R/utils.R)
  FST_rng    <- parse_range(FST, "FST")
  lambda_rng <- parse_range(lambda, "lambda")
  h2_spec    <- parse_h2(h2, var_name)
  g_spec     <- parse_g(g, scen_names)

  if (use_plasticity) {
    b_rng <- parse_range(b, "b")
    k_rng <- parse_range(k, "k")
    if (any(b_rng <= 0 | b_rng > 1)) {
      stop("When `use_plasticity = TRUE`, 'b' must be strictly > 0 and <= 1.")
    }
    if (any(k_rng < 0)) {
      stop("When `use_plasticity = TRUE`, 'k' must be >= 0 (use k = 0 for zero cost).")
    }
  } else {
    b_rng <- c(0, 0)
    k_rng <- c(0, 0)
  }

  h2_all_fixed <- if (h2_spec$shared) {
    is_fixed_rng(h2_spec$ranges)
  } else {
    all(vapply(h2_spec$ranges, is_fixed_rng, logical(1)))
  }

  g_all_fixed <- if (g_spec$shared) {
    is_fixed_rng(g_spec$ranges)
  } else {
    all(vapply(g_spec$ranges, is_fixed_rng, logical(1)))
  }

  all_params_fixed <- is_fixed_rng(FST_rng) &&
    is_fixed_rng(b_rng) &&
    is_fixed_rng(k_rng) &&
    g_all_fixed &&
    h2_all_fixed

  if (all_params_fixed && nsim != 1L) {
    if (verbose) message("All active parameters are fixed scalars; setting nsim = 1.")
    nsim <- 1L
  }

  req_base_cols <- c("x", "y", "suitability_T0", "suitability_T1", "binary_T0", "binary_T1")
  req_var_cols  <- c(paste0(var_name, "_T0"), paste0(var_name, "_T1"))
  n_vars        <- length(var_name)

  for (sc in scen_names) {
    df_sc <- dr_list[[sc]]
    missing_cols <- setdiff(c(req_base_cols, req_var_cols), colnames(df_sc))
    if (length(missing_cols) > 0L) {
      stop(sprintf("Missing columns in scenario '%s': %s", sc, paste(missing_cols, collapse = ", ")))
    }
    om <- if (use_scaled_omega) land_list[[sc]]$omega_matrix else land_list[[sc]]$omega_raw
    if (is.null(om) || !is.matrix(om) || !all(var_name %in% colnames(om))) {
      stop(sprintf("'landscape$%s' must contain a valid omega matrix matching 'var_name'.", sc))
    }
  }

  make_key <- function(df) paste(df$x, df$y, sep = "_")

  # 2. Build Union `field` of All Suitable Cells Across Scenarios
  field_rows <- lapply(dr_list, function(df_sc) {
    rg0 <- ifelse(is.na(df_sc$binary_T0), 0L, as.integer(df_sc$binary_T0))
    rg1 <- ifelse(is.na(df_sc$binary_T1), 0L, as.integer(df_sc$binary_T1))
    df_sc[(rg0 + rg1) >= 1L, c("x", "y"), drop = FALSE]
  })
  field_df   <- unique(do.call(rbind, field_rows))
  field_size <- nrow(field_df)
  if (field_size == 0L) {
    stop("No suitable cells found across T0 and T1 in any scenario.")
  }
  field_keys <- make_key(field_df)
  coordsF    <- as.matrix(field_df[, c("x", "y")])

  # 3. Build & Solve Parameter Fields ONLY if Any Parameter Varies
  solved_fields <- list()

  if (!all_params_fixed) {
    solve_blocks <- list()
    block_ranges <- list()

    add_block <- function(key, rng) {
      if (!is_fixed_rng(rng)) {
        solve_blocks[[key]] <<- matrix(stats::runif(field_size * nsim, rng[1L], rng[2L]),
                                       field_size, nsim)
        block_ranges[[key]] <<- rng
      }
    }

    add_block("FST", FST_rng)
    add_block("b",   b_rng)
    add_block("k",   k_rng)

    if (g_spec$shared) {
      add_block("g_shared", g_spec$ranges)
    } else {
      for (sc in scen_names) {
        add_block(paste0("g_", sc), g_spec$ranges[[sc]])
      }
    }

    if (h2_spec$shared) {
      add_block("h2_shared", h2_spec$ranges)
    } else {
      for (v in var_name) {
        add_block(paste0("h2_", v), h2_spec$ranges[[v]])
      }
    }

    if (length(solve_blocks) > 0L) {
      if (spatial_autocorr) {
        if (verbose) {
          message(
            "Creating geographic structure among parameters...\n",
            "*NOTE*: this step can take a while depending on the resolution of the rasters (population grain size) and the number of cells."
          )
        }

        nn    <- dbscan::frNN(coordsF, eps = neigh, sort = FALSE)
        i_idx <- rep(seq_len(field_size), lengths(nn$id))
        j_idx <- unlist(nn$id, use.names = FALSE)
        w_raw <- 1 / unlist(nn$dist, use.names = FALSE)

        if (length(i_idx) > 0L) {
          row_sums <- rowsum(w_raw, i_idx)[, 1]
          w_std    <- w_raw / row_sums[as.character(i_idx)]
          W <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = w_std,
                                    dims = c(field_size, field_size))
        } else {
          warning("No neighbor pairs found within 'neigh' radius; proceeding without spatial autocorrelation.",
                  call. = FALSE)
          W <- Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                    dims = c(field_size, field_size))
        }
        A <- Matrix::Diagonal(field_size) - rho * W

        B_all <- do.call(cbind, solve_blocks)
        Z_all <- as.matrix(Matrix::solve(A, B_all))
        rm(B_all, W, A)

        keys <- names(solve_blocks)
        for (idx in seq_along(keys)) {
          ky      <- keys[idx]
          c_start <- (idx - 1L) * nsim + 1L
          c_end   <- idx * nsim
          rng     <- block_ranges[[ky]]
          solved_fields[[ky]] <- rescale_cols(Z_all[, c_start:c_end, drop = FALSE],
                                              rng[1L], rng[2L])
        }
        rm(Z_all)
      } else {
        if (verbose) {
          message("Skipping spatial autocorrelation; sampling parameter values independently across cells.")
        }
        solved_fields <- solve_blocks
      }
    }
  }

  get_field_mat <- function(key, rng) {
    if (key %in% names(solved_fields)) {
      solved_fields[[key]]
    } else {
      matrix(rng[1L], nrow = field_size, ncol = nsim)
    }
  }

  FST_field <- get_field_mat("FST", FST_rng)
  b_field   <- get_field_mat("b",   b_rng)
  k_field   <- get_field_mat("k",   k_rng)

  g_fields <- if (g_spec$shared) {
    m <- matrix(as.integer(round(get_field_mat("g_shared", g_spec$ranges))),
                nrow = field_size, ncol = nsim)
    stats::setNames(replicate(length(scen_names), m, simplify = FALSE), scen_names)
  } else {
    stats::setNames(
      lapply(scen_names, function(sc) {
        matrix(as.integer(round(get_field_mat(paste0("g_", sc), g_spec$ranges[[sc]]))),
               nrow = field_size, ncol = nsim)
      }),
      scen_names
    )
  }

  h2_fields <- if (h2_spec$shared) {
    m <- get_field_mat("h2_shared", h2_spec$ranges)
    stats::setNames(replicate(n_vars, m, simplify = FALSE), var_name)
  } else {
    stats::setNames(
      lapply(var_name, function(v) get_field_mat(paste0("h2_", v), h2_spec$ranges[[v]])),
      var_name
    )
  }

  # 4. Run Scenario-Specific Simulations Reusing the Pre-Solved Fields
  all_results <- vector("list", length(scen_names))
  names(all_results) <- scen_names

  for (sc in scen_names) {
    if (is_multi && verbose) message(sprintf("Running scenario: %s", sc))

    df_sc   <- dr_list[[sc]]
    land_sc <- land_list[[sc]]
    n_total <- nrow(df_sc)

    omega_mat <- if (use_scaled_omega) land_sc$omega_matrix else land_sc$omega_raw
    omega_mat <- omega_mat[var_name, var_name, drop = FALSE]

    suit_T0 <- df_sc[["suitability_T0"]]
    suit_T1 <- df_sc[["suitability_T1"]]
    rg_T0   <- ifelse(is.na(df_sc[["binary_T0"]]), 0L, as.integer(df_sc[["binary_T0"]]))
    rg_T1   <- ifelse(is.na(df_sc[["binary_T1"]]), 0L, as.integer(df_sc[["binary_T1"]]))

    trailing <- as.integer((rg_T0 - rg_T1) >= 1L)
    conserv  <- as.integer(rg_T0 == 1L & rg_T1 == 1L)
    rg_total <- as.integer((rg_T0 + rg_T1) >= 1L)

    idx_trailing <- which(trailing == 1L)
    idx_conserv  <- which(conserv == 1L)
    trail_size   <- length(idx_trailing)
    if (trail_size == 0L) {
      stop(sprintf("No trailing-edge cells found in scenario '%s'.", sc))
    }

    sc_keys        <- make_key(df_sc)
    trail_in_field <- match(sc_keys[idx_trailing], field_keys)
    sc_in_field    <- which(rg_total == 1L)

    suit_rg    <- pmax(rg_total * suit_T1, rg_total * suit_T0, na.rm = TRUE)
    suit_field <- suit_rg[sc_in_field]
    suit_span  <- max(suit_field, na.rm = TRUE) - min(suit_field, na.rm = TRUE)
    lambda_max <- if (suit_span == 0) {
      rep(mean(lambda_rng), trail_size)
    } else {
      (((lambda_rng[2L] - lambda_rng[1L]) *
        (suit_rg[idx_trailing] - min(suit_field, na.rm = TRUE))) / suit_span) + lambda_rng[1L]
    }

    FST_trail <- FST_field[trail_in_field, , drop = FALSE]
    b_trail   <- b_field[trail_in_field, , drop = FALSE]
    k_trail   <- k_field[trail_in_field, , drop = FALSE]
    g_trail   <- g_fields[[sc]][trail_in_field, , drop = FALSE]
    h2_trail  <- stats::setNames(
      lapply(var_name, function(v) h2_fields[[v]][trail_in_field, , drop = FALSE]),
      var_name
    )

    env_T0_bin <- as.matrix(df_sc[rg_T0 == 1L, paste0(var_name, "_T0"), drop = FALSE])
    P0_mat     <- stats::cov(env_T0_bin, use = "complete.obs")
    sdT0_vec   <- sqrt(diag(P0_mat))
    det_omega  <- det(omega_mat)

    R_mat              <- stats::cov2cor(P0_mat)
    R_inv              <- solve(R_mat)
    det_omega_std_base <- det_omega / prod(sdT0_vec^2)
    Omega_std_0        <- sweep(sweep(omega_mat, 1, sdT0_vec, "/"), 2, sdT0_vec, "/")

    # Keep signed delta_mat so the direction vector c preserves true shift angles
    # relative to the covariance matrices (R_mat and Omega_std_0)
    delta_mat <- sapply(var_name, function(v) {
      df_sc[[paste0(v, "_T1")]][idx_trailing] - df_sc[[paste0(v, "_T0")]][idx_trailing]
    })
    if (!is.matrix(delta_mat)) delta_mat <- matrix(delta_mat, nrow = trail_size, ncol = n_vars)

    adap_trail      <- matrix(0L, nrow = trail_size, ncol = nsim)
    hald_magn_trail <- matrix(0, nrow = trail_size, ncol = nsim)
    k_crit_trail    <- matrix(0, nrow = trail_size, ncol = nsim)
    hald_var_sum    <- matrix(0, nrow = trail_size, ncol = n_vars,
                              dimnames = list(NULL, var_name))

    summary_mat <- matrix(0, nsim, 6)
    colnames(summary_mat) <- c(
      "n_trailing", "n_conserv", "mean_hald_magn_trail",
      "prop_total_rescued", "prop_trail_rescued", "prop_T1_rescued"
    )

    sum_trailing <- length(idx_trailing)
    sum_conserv  <- length(idx_conserv)
    sum_rg_total <- sum(rg_total)
    sum_rg_T1    <- sum(rg_T1)

    if (nsim > 1L) {
      pb <- utils::txtProgressBar(min = 0, max = nsim, style = 3)
    }

    for (i in seq_len(nsim)) {
      if (nsim > 1L) utils::setTxtProgressBar(pb, i)

      FST_i <- FST_trail[, i]
      b_i   <- b_trail[, i]
      k_i   <- k_trail[, i]
      g_i   <- g_trail[, i]

      one_minus_FST <- 1 - FST_i
      sqrt_1_FST    <- sqrt(one_minus_FST)

      if (use_plasticity) {
        cost_term <- ifelse(k_i == 0, 0, b_i^(1 / k_i))
        lambda_i  <- 1 + (lambda_max - 1) * (1 - cost_term)
      } else {
        lambda_i <- lambda_max
      }

      sdT_mat      <- outer(sqrt_1_FST, sdT0_vec)
      hald_comp    <- (delta_mat / g_i) / sdT_mat
      hald_var_sum <- hald_var_sum + abs(hald_comp)

      hald_magn <- sqrt(rowSums(hald_comp^2))
      unit_vec  <- hald_comp / ifelse(hald_magn == 0, 1, hald_magn)

      h2_mat <- vapply(var_name, function(v) h2_trail[[v]][, i], numeric(trail_size))
      if (!is.matrix(h2_mat)) h2_mat <- matrix(h2_mat, nrow = trail_size, ncol = n_vars)

      log_det_term <- numeric(trail_size)
      quad_term    <- numeric(trail_size)

      for (cell in seq_len(trail_size)) {
        Om_s <- Omega_std_0 / one_minus_FST[cell]
        M_s  <- Om_s + R_mat
        det_Om_s <- det_omega_std_base / (one_minus_FST[cell]^n_vars)
        log_det_term[cell] <- log(det_Om_s / det(M_s))

        c_vec <- unit_vec[cell, ]
        Rc    <- (R_inv %*% c_vec) / h2_mat[cell, ]
        quad_term[cell] <- as.numeric(t(Rc) %*% M_s %*% Rc)
      }

      numer  <- pmax(0, 2 * log(lambda_i) + log_det_term)
      k_crit <- (1 / (1 - b_i)) * sqrt(numer / quad_term)
      k_crit[!is.finite(k_crit)] <- 0

      adap <- as.integer(hald_magn < k_crit)
      n_rescued_trail <- sum(adap, na.rm = TRUE)

      summary_mat[i, ] <- c(
        sum_trailing,
        sum_conserv,
        mean(hald_magn, na.rm = TRUE),
        (sum_conserv + n_rescued_trail) / sum_rg_total,
        n_rescued_trail / sum_trailing,
        sum_conserv / sum_rg_T1
      )

      adap_trail[, i]      <- adap
      hald_magn_trail[, i] <- hald_magn
      k_crit_trail[, i]    <- k_crit
    }

    if (nsim > 1L) close(pb)

    cell_stats <- data.frame(
      row_id         = idx_trailing,
      adap_mean      = rowMeans(adap_trail, na.rm = TRUE),
      adap_sd        = apply(adap_trail, 1, stats::sd, na.rm = TRUE),
      hald_magn_mean = rowMeans(hald_magn_trail, na.rm = TRUE),
      hald_magn_sd   = apply(hald_magn_trail, 1, stats::sd, na.rm = TRUE),
      mser_mean      = rowMeans(k_crit_trail, na.rm = TRUE),
      mser_sd        = apply(k_crit_trail, 1, stats::sd, na.rm = TRUE)
    )
    for (v_idx in seq_len(n_vars)) {
      cell_stats[[paste0("hald_mean_", var_name[v_idx])]] <- hald_var_sum[, v_idx] / nsim
    }

    out <- list(
      summary      = summary_mat,
      cell_stats   = cell_stats,
      idx_trailing = idx_trailing,
      idx_conserv  = idx_conserv,
      n_total      = n_total,
      var_name     = var_name
    )

    if (keep_sims) {
      out$sims <- list(
        adap          = adap_trail,
        hald_magn     = hald_magn_trail,
        mser_multidim = k_crit_trail,
        h2            = if (h2_spec$shared) h2_trail[[1L]] else h2_trail,
        FST           = FST_trail,
        b             = b_trail,
        k             = k_trail,
        g             = g_trail
      )
    }

    all_results[[sc]] <- out
  }

  if (is_multi) return(all_results) else return(all_results[[1L]])
}
