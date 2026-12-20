utils::globalVariables(".data")

# Internal utility helpers for the evolutionary rescue package
# (Not exported)

#' Parse a finite numeric scalar or 2-element range vector
#' @noRd
parse_range <- function(val, name) {
  if (!is.numeric(val) || !length(val) %in% c(1L, 2L) || any(!is.finite(val))) {
    stop(sprintf("'%s' must be a finite numeric scalar or a 2-element range vector.", name),
         call. = FALSE)
  }
  if (length(val) == 1L) c(val, val) else sort(val)
}

#' Check whether a 2-element range represents a fixed scalar
#' @noRd
is_fixed_rng <- function(rng) {
  isTRUE(all.equal(rng[1L], rng[2L]))
}

#' Parse heritability parameter (shared or per-variable list)
#' @noRd
parse_h2 <- function(val, vars) {
  if (is.list(val)) {
    if (!is.null(names(val)) && all(nzchar(names(val)))) {
      missing_v <- setdiff(vars, names(val))
      if (length(missing_v) > 0L) {
        stop("Variables missing from 'h2' list: ", paste(missing_v, collapse = ", "),
             call. = FALSE)
      }
      out <- lapply(vars, function(v) parse_range(val[[v]], sprintf("h2$%s", v)))
    } else if (length(val) == length(vars)) {
      out <- lapply(seq_along(vars), function(i) parse_range(val[[i]], sprintf("h2[[%d]]", i)))
    } else {
      stop("When 'h2' is a list, it must either be named by 'var_name' or have length equal to `length(var_name)`.",
           call. = FALSE)
    }
    names(out) <- vars
    return(list(shared = FALSE, ranges = out))
  } else {
    rng <- parse_range(val, "h2")
    return(list(shared = TRUE, ranges = rng))
  }
}

#' Parse generation count parameter (shared or per-scenario list)
#' @noRd
parse_g <- function(val, scenarios) {
  if (is.list(val)) {
    if (!is.null(names(val)) && all(nzchar(names(val)))) {
      missing_sc <- setdiff(scenarios, names(val))
      if (length(missing_sc) > 0L) {
        stop("Scenarios missing from 'g' list: ", paste(missing_sc, collapse = ", "),
             call. = FALSE)
      }
      out <- lapply(scenarios, function(sc) parse_range(val[[sc]], sprintf("g$%s", sc)))
    } else if (length(val) == length(scenarios)) {
      out <- lapply(seq_along(scenarios), function(i) parse_range(val[[i]], sprintf("g[[%d]]", i)))
    } else {
      stop("When 'g' is a list, it must either be named by scenario names or have length equal to the number of scenarios.",
           call. = FALSE)
    }
    names(out) <- scenarios
    return(list(shared = FALSE, ranges = out))
  } else {
    rng <- parse_range(val, "g")
    return(list(shared = TRUE, ranges = rng))
  }
}

#' Normalize single data.frame vs. multi-scenario list of data.frames
#' @noRd
normalize_dr <- function(data_rescue) {
  is_multi <- is.list(data_rescue) && !is.data.frame(data_rescue)
  if (is_multi) {
    if (length(data_rescue) == 0L || !all(vapply(data_rescue, is.data.frame, logical(1)))) {
      stop("When 'data_rescue' is a list, all elements must be 'data.frame' objects.",
           call. = FALSE)
    }
    scen_names <- names(data_rescue)
    if (is.null(scen_names) || any(!nzchar(scen_names))) {
      scen_names <- paste0("scenario_", seq_along(data_rescue))
      names(data_rescue) <- scen_names
    }
    return(list(is_multi = TRUE, scen_names = scen_names, dr_list = data_rescue))
  } else if (is.data.frame(data_rescue)) {
    return(list(is_multi = FALSE, scen_names = "T1", dr_list = list(T1 = data_rescue)))
  } else {
    stop("'data_rescue' must be a 'data.frame' or a named list of 'data.frame's.",
         call. = FALSE)
  }
}

#' Add uniform jitter equal to half the minimum non-zero step size
#' @noRd
jitter_precision <- function(x) {
  u_vals <- sort(unique(stats::na.omit(x)))
  if (length(u_vals) < 2L) return(x)
  step <- min(diff(u_vals))
  x + stats::runif(length(x), -step / 2, step / 2)
}

#' Build scenario-specific output filename when running multiple scenarios
#' @noRd
make_out_file <- function(base_file, sc, is_multi) {
  if (!is_multi) return(base_file)
  ext  <- tools::file_ext(base_file)
  stem <- tools::file_path_sans_ext(base_file)
  if (nzchar(ext)) sprintf("%s_%s.%s", stem, sc, ext) else sprintf("%s_%s.png", stem, sc)
}

#' Rescale columns of a numeric matrix to [low, high]
#' @noRd
rescale_cols <- function(mat, low, high) {
  if (isTRUE(all.equal(low, high))) {
    return(matrix(low, nrow = nrow(mat), ncol = ncol(mat)))
  }
  c_min <- apply(mat, 2, min)
  c_max <- apply(mat, 2, max)
  span  <- c_max - c_min
  span[span == 0] <- 1
  sweep(sweep(mat, 2, c_min, "-"), 2, (high - low) / span, "*") + low
}
