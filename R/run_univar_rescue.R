#' Run spatially explicit univariate evolutionary rescue simulations
#'
#' Runs evolutionary rescue simulations independently for each environmentally
#' associated trait across the trailing edge. If ranges are specified for any
#' active evolutionary/demographic parameter (or when `sd_source = "both"`), the
#' equations run following a Monte Carlo approach by randomly sampling values
#' within those ranges across `nsim` iterations (spatially autocorrelated when
#' `spatial_autocorr = TRUE`, or independently when `spatial_autocorr = FALSE`).
#' If all active parameters are defined as fixed scalars (and
#' `sd_source = "binary_T0"`), the equations run deterministically just once
#' (`nsim = 1`), skipping spatial field generation. Supports either a single
#' scenario (`data.frame`) or multiple GCM/SSP/time-horizon scenarios (named
#' `list` of `data.frame`s from `data_rescue()`).
#'
#' When multiple scenarios are provided with at least one ranged parameter and
#' `spatial_autocorr = TRUE`, the sparse spatial autocorrelation operator
#' (`A = I - rho * W`) and the shared spatially correlated parameter fields
#' (`h2`, `FST`, `b`, `k`, `g`) are solved **once** across the union of all
#' suitable cells and reused across every scenario.
#'
#' @param data_rescue A `data.frame` or named `list` of `data.frame`s returned
#'   by `data_rescue()`.
#' @param var_name Character vector of variable base names (e.g., `c("bio_1", "bio_12")`).
#' @param landscape Output list from `uni_fit_landscape()` (single scenario or
#'   named list matching `data_rescue`).
#' @param sd_source Character string: `"binary_T0"` (default; fixed phenotypic SD
#'   per variable from `binary_T0 == 1`) or `"both"` (varies spatially between
#'   `binary_T0` SD and occurrence SD from `occ_col`).
#' @param occ_col Character string naming the occurrence column in `data_rescue`.
#'   Required when `sd_source = "both"`.
#' @param nsim Integer number of Monte Carlo simulations (default: `1000`).
#'   Automatically overridden to `1` if all active parameters are fixed scalars
#'   and `sd_source = "binary_T0"`.
#' @param spatial_autocorr Logical; if `TRUE` (default), generates spatially
#'   autocorrelated parameter fields by solving `A = I - rho * W` across the
#'   union of suitable cells. If `FALSE`, skips the spatial operator and samples
#'   parameter values independently across cells (`stats::runif()`), which is
#'   much faster for large rasters or quick tests.
#' @param rho Spatial autoregressive coefficient (default: `0.9`).
#' @param neigh Neighborhood search radius in coordinate units (default: `10`).
#' @param h2 Heritability: either a single numeric value (e.g., `0.3`), a 2-element
#'   range vector (e.g., `c(0.2, 0.4)`), or a list (named by `var_name` or
#'   positional of length `length(var_name)`) giving a scalar or 2-element range
#'   per trait (e.g., `list(bio_1 = 0.25, bio_12 = c(0.3, 0.4))`).
#' @param FST Fixation index: numeric scalar or 2-element range (default: `c(0.1, 0.25)`).
#' @param use_plasticity Logical; if `TRUE` (default), incorporates phenotypic
#'   plasticity (`b`) and its cost curvature (`k`). If `FALSE`, both `b` and `k`
#'   are ignored and the equations run without plasticity (`b = 0`,
#'   `lambda = lambda_max`).
#' @param b Reaction norm slope (plasticity): numeric scalar or 2-element range
#'   (default: `c(0.1, 0.4)`). Required when `use_plasticity = TRUE` and must
#'   satisfy \eqn{0 < b \le 1}.
#' @param k Plasticity cost curvature: numeric scalar or 2-element range
#'   (default: `c(0.4, 0.6)`). Must satisfy \eqn{k \ge 0}.
#' @param g Generation count elapsed between `T0` and `T1`: either a single
#'   numeric scalar (e.g., `60`), a 2-element range vector (default: `c(60, 75)`),
#'   or—when running multiple time horizons—a list (named by scenario names in
#'   `data_rescue` or positional of equal length) giving a scalar or 2-element
#'   range per scenario (e.g.,
#'   `list(MPI_2061_2080 = c(40, 50), MPI_2081_2100 = c(60, 75))`).
#' @param lambda Intrinsic growth rate: numeric scalar or 2-element range
#'   (default: `c(1.1, 1.3)`). Scaled spatially by habitat suitability (`suit_rg`).
#' @param keep_sims Logical; if `TRUE`, attaches full trailing-edge simulation
#'   matrices under `sims`. Default is `FALSE` to keep output objects compact.
#' @param verbose Logical; if `TRUE` (default), prints progress messages.
#' @param seed Optional integer seed for reproducibility (default: `21`).
#'
#' @returns For a single scenario, returns a list with `summary`, `cell_stats`
#'   (a named list of `data.frame`s, one per variable in `var_name`),
#'   `idx_trailing`, `idx_conserv`, `n_total`, `var_name`, and (when
#'   `keep_sims = TRUE`) `sims` containing `spatial_shared` and `spatial_vars`.
#'   For multiple scenarios, returns a named `list` of such lists—one per
#'   scenario.
#'
#' @export
run_univar_rescue <- function(data_rescue, var_name, landscape,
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
    h2_all_fixed &&
    (sd_source == "binary_T0")

  if (all_params_fixed && nsim != 1L) {
    if (verbose) message("All active parameters are fixed scalars (and sd_source = 'binary_T0'); setting nsim = 1.")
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
    if (sd_source == "both" && (is.null(occ_col) || !occ_col %in% colnames(df_sc))) {
      stop(sprintf("When `sd_source = \"both\"`, 'occ_col' must exist in scenario '%s'.", sc))
    }
    missing_w2 <- setdiff(var_name, names(land_list[[sc]]))
    if (length(missing_w2) > 0L) {
      stop(sprintf("Variables missing from 'landscape$%s': %s", sc, paste(missing_w2, collapse = ", ")))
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

    if (sd_source == "both") {
      for (v in var_name) {
        add_block(paste0("sd_unit_", v), c(0, 1))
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
    if (suit_span == 0) {
      lambda_max <- rep(mean(lambda_rng), trail_size)
    } else {
      lambda_max <- (((lambda_rng[2L] - lambda_rng[1L]) *
                      (suit_rg[idx_trailing] - min(suit_field, na.rm = TRUE))) /
                     suit_span) + lambda_rng[1L]
    }

    FST_trail <- FST_field[trail_in_field, , drop = FALSE]
    b_trail   <- b_field[trail_in_field, , drop = FALSE]
    k_trail   <- k_field[trail_in_field, , drop = FALSE]
    g_trail   <- g_fields[[sc]][trail_in_field, , drop = FALSE]
    h2_trail  <- stats::setNames(
      lapply(var_name, function(v) h2_fields[[v]][trail_in_field, , drop = FALSE]),
      var_name
    )

    sdT0_trail <- vector("list", n_vars)
    names(sdT0_trail) <- var_name

    if (sd_source == "binary_T0") {
      for (v_idx in seq_along(var_name)) {
        v <- var_name[v_idx]
        sd_bin <- stats::sd(df_sc[[paste0(v, "_T0")]][rg_T0 == 1L], na.rm = TRUE)
        sdT0_trail[[v_idx]] <- matrix(sd_bin, nrow = trail_size, ncol = nsim)
      }
    } else {
      occ_idx <- which(df_sc[[occ_col]] == 1)
      for (v_idx in seq_along(var_name)) {
        v <- var_name[v_idx]
        vals_T0 <- df_sc[[paste0(v, "_T0")]]
        sd_bin  <- stats::sd(vals_T0[rg_T0 == 1L], na.rm = TRUE)
        sd_occ  <- stats::sd(vals_T0[occ_idx], na.rm = TRUE)

        if (is.na(sd_occ) || sd_occ == sd_bin) {
          warning(sprintf("Occurrence SD for '%s' (%s) is NA or identical to binary_T0 SD; falling back to binary_T0 SD.",
                          v, sc), call. = FALSE)
          sdT0_trail[[v_idx]] <- matrix(sd_bin, nrow = trail_size, ncol = nsim)
        } else {
          rng <- sort(c(sd_occ, sd_bin))
          sdT0_trail[[v_idx]] <- rescale_cols(
            solved_fields[[paste0("sd_unit_", v)]],
            rng[1L], rng[2L]
          )[trail_in_field, , drop = FALSE]
        }
      }
    }

    delta_trail <- lapply(var_name, function(v) {
      df_sc[[paste0(v, "_T1")]][idx_trailing] - df_sc[[paste0(v, "_T0")]][idx_trailing]
    })
    names(delta_trail) <- var_name
    omega2_vec <- vapply(var_name, function(v) land_sc[[v]]$w2, numeric(1))

    # Allocate trailing-edge simulation matrices (compact vs. full)
    geo_vars_trail <- stats::setNames(
      lapply(var_name, function(v) {
        list(
          adap = matrix(0L, nrow = trail_size, ncol = nsim),
          hald = matrix(0,  nrow = trail_size, ncol = nsim),
          HDC  = matrix(0,  nrow = trail_size, ncol = nsim),
          h2   = if (keep_sims) matrix(0, nrow = trail_size, ncol = nsim) else NULL,
          sdT  = if (keep_sims) matrix(0, nrow = trail_size, ncol = nsim) else NULL
        )
      }),
      var_name
    )

    summary_vars <- stats::setNames(
      lapply(var_name, function(v) {
        m <- matrix(0, nsim, 6)
        colnames(m) <- c("n_trailing", "n_conserv", "mean_hald_trail",
                         "prop_total_rescued", "prop_trail_rescued", "prop_T1_rescued")
        m
      }),
      var_name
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

      if (use_plasticity) {
        cost_term <- ifelse(k_i == 0, 0, b_i^(1 / k_i))
        lambda_i  <- 1 + (lambda_max - 1) * (1 - cost_term)
      } else {
        lambda_i <- lambda_max
      }

      for (v in var_name) {
        h2_i <- h2_trail[[v]][, i]
        sdT0 <- sdT0_trail[[v]][, i]
        w2   <- omega2_vec[[v]]

        sdT <- sqrt(one_minus_FST) * sdT0
        vT  <- sdT^2
        vA  <- vT * h2_i
        Vs  <- w2 + (sdT0^2 - vA)

        hald  <- abs((delta_trail[[v]] / g_i) / sdT)
        denom <- vA + Vs

        HDC <- sqrt(pmax(0, 2 * log(lambda_i * sqrt(w2 / denom))) / denom) * (vA / (1 - b_i)) / sdT
        HDC[!is.finite(HDC)] <- 0

        adap <- as.integer(hald < HDC)
        n_rescued_trail <- sum(adap, na.rm = TRUE)

        summary_vars[[v]][i, ] <- c(
          sum_trailing,
          sum_conserv,
          mean(hald, na.rm = TRUE),
          (sum_conserv + n_rescued_trail) / sum_rg_total,
          n_rescued_trail / sum_trailing,
          sum_conserv / sum_rg_T1
        )

        geo_vars_trail[[v]]$adap[, i] <- adap
        geo_vars_trail[[v]]$hald[, i] <- hald
        geo_vars_trail[[v]]$HDC[, i]  <- HDC
        if (keep_sims) {
          geo_vars_trail[[v]]$h2[, i]  <- h2_i
          geo_vars_trail[[v]]$sdT[, i] <- sdT
        }
      }
    }

    if (nsim > 1L) close(pb)

    cell_stats <- stats::setNames(
      lapply(var_name, function(v) {
        gv <- geo_vars_trail[[v]]
        data.frame(
          row_id    = idx_trailing,
          adap_mean = rowMeans(gv$adap, na.rm = TRUE),
          adap_sd   = apply(gv$adap, 1, stats::sd, na.rm = TRUE),
          hald_mean = rowMeans(gv$hald, na.rm = TRUE),
          hald_sd   = apply(gv$hald, 1, stats::sd, na.rm = TRUE),
          HDC_mean  = rowMeans(gv$HDC, na.rm = TRUE),
          HDC_sd    = apply(gv$HDC, 1, stats::sd, na.rm = TRUE)
        )
      }),
      var_name
    )

    out <- list(
      summary      = summary_vars,
      cell_stats   = cell_stats,
      idx_trailing = idx_trailing,
      idx_conserv  = idx_conserv,
      n_total      = n_total,
      var_name     = var_name
    )

    if (keep_sims) {
      out$sims <- list(
        spatial_shared = list(
          h2  = if (h2_spec$shared) h2_trail[[1L]] else NULL,
          FST = FST_trail,
          b   = b_trail,
          k   = k_trail,
          g   = g_trail
        ),
        spatial_vars = stats::setNames(
          lapply(var_name, function(v) {
            gv <- geo_vars_trail[[v]]
            list(
              adap   = gv$adap,
              hald   = gv$hald,
              h2     = gv$h2,
              sdT    = gv$sdT,
              HDC    = gv$HDC,
              omega2 = omega2_vec[[v]]
            )
          }),
          var_name
        )
      )
    }

    all_results[[sc]] <- out
  }

  if (is_multi) return(all_results) else return(all_results[[1L]])
}
