---
output: github_document
---

<!-- README.md is generated from README.Rmd. Please edit that file -->

```{r, include = FALSE}
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.path = "man/figures/README-",
  out.width = "100%"
)
```

# haldaneR

<!-- badges: start -->
<!-- badges: end -->

## Overview

`haldaneR` is named in honor of J. B. S. Haldane (1892–1964), a remarkable British geneticist with a lasting legacy in evolutionary biology who is credited as a co-founder of population genetics. **Haldanes (*H*)** is also the unit used to express the rates of evolutionary change required for a population to persist under new, unfavorable environmental conditions.

`haldaneR` offers a toolkit for developing spatially explicit, population-level models of rapid evolutionary adaptation under moving-optima scenarios. Starting from ecological niche modeling (ENM) outputs—continuous and binary suitability layers for each species and climate scenario—the workflow focuses on the **trailing edge** of species’ distributions (regions predicted to become unsuitable in the future) to evaluate evolutionary rescue potential.

Specifically, the package provides functions to:

- Organize occurrence, environmental, and suitability data (`data_rescue()`, `trailing_edge()`);
- Estimate univariate and multivariate stabilizing selection fitness landscapes (`uni_fit_landscape()`, `multi_fit_landscape()`);
- Run spatially explicit evolutionary rescue simulations calculating required rates (*H*), maximum sustainable evolutionary rates (MSER), and rescue potential (`MSER > H`) under both independent-trait (univariate) and correlated-trait (multivariate) frameworks (`run_univar_rescue()`, `run_multivar_rescue()`);
- Summarize, map, and compare results across multiple climate scenarios (`summ_univar_rescue()`, `summ_multivar_rescue()`, `plot_univar_rescue()`, `plot_multivar_rescue()`, `compare_scenarios()`).

Key evolutionary and demographic parameters—including heritability ($h^2$), the adaptive landscape ($\omega^2$ / $\mathbf{\Omega}$), $F_{ST}$, population growth rate ($\lambda$), and phenotypic plasticity—are user-defined and should be chosen cautiously based on available knowledge for the focal taxon and system.

## Installation

You can install the development version of `haldaneR` from GitHub with:

```r
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}
devtools::install_github("PereiraFW/haldaneR")
```

To build the worked example vignette during installation:

```r
devtools::install_github("PereiraFW/haldaneR", build_vignettes = TRUE)
```

## Vignette and documentation

For a complete, detailed step-by-step walkthrough of all functionalities please check the package vignette:

```r
library(haldaneR)
browseVignettes("haldaneR")
```

*(A dedicated `haldaneR` webpage is currently in development.)*

## Authors

Felipe Walter Pereira, Marlon E. Cobos, A. Townsend Peterson, and José Alexandre F. Diniz-Filho
