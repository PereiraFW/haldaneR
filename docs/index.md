# haldaneR An R Package for Detailed Spatially Explicit Models of Evolutionary Rescue Potential Across Geographic Extents

[![haldaneR
website](reference/figures/logo.png)](https://pereirafw.github.io/haldaneR/)

Felipe Walter Pereira, Marlon E. Cobos, A. Townsend Peterson, José
Alexandre F. Diniz-Filho

- [Overview](#overview)
- [Installation](#installation)
- [Vignette and documentation](#vignette-and-documentation)
- [Note on AI use](#note-on-ai-use)

## Overview

`haldaneR` is named in honor of J. B. S. Haldane (1892–1964), a
remarkable British geneticist with a lasting legacy in evolutionary
biology who is credited as a co-founder of population genetics.
**Haldanes (*H*)** is also the unit used to express the rates of
evolutionary change required for a population to persist under new,
unfavorable environmental conditions.

`haldaneR` offers a toolkit for developing spatially explicit,
population-level models of rapid evolutionary adaptation under
moving-optima scenarios. Starting from ecological niche modeling (ENM)
outputs (i.e., continuous and binary suitability layers for each species
and climate scenario) the workflow focuses on the **trailing edge** of
species’ distributions (regions predicted to become unsuitable in the
future) to evaluate evolutionary rescue potential.

Specifically, the package provides functions to:

- Validate, aggregate, and convert present (`T0`) and future (`T1`)
  environmental variables, continuous suitability and binary suitability
  rasters, and optional species occurrence records into standardized
  `data.frame` object(s)
  ([`data_rescue()`](https://pereirafw.github.io/haldaneR/reference/data_rescue.md));
- Compare present (`T0`) and future (`T1`) binary species geographic
  range predictions, classify cells into range **loss** (i.e., trailing
  edge), **gain** (i.e., leading edge), and **stable** areas, and
  compute the area (km²) and percentage of each class relative to the
  baseline (`T0`) range
  ([`trailing_edge()`](https://pereirafw.github.io/haldaneR/reference/trailing_edge.md));
- Estimate univariate and multivariate stabilizing selection fitness
  landscapes
  ([`uni_fit_landscape()`](https://pereirafw.github.io/haldaneR/reference/uni_fit_landscape.md),
  [`multi_fit_landscape()`](https://pereirafw.github.io/haldaneR/reference/multi_fit_landscape.md));
- Run spatially explicit evolutionary rescue simulations calculating
  required rates (*H*), maximum sustainable evolutionary rates (MSER),
  and rescue potential (`MSER > H`) under both independent-trait
  (univariate) and correlated-trait (multivariate) frameworks
  ([`run_univar_rescue()`](https://pereirafw.github.io/haldaneR/reference/run_univar_rescue.md),
  [`run_multivar_rescue()`](https://pereirafw.github.io/haldaneR/reference/run_multivar_rescue.md));
- Summarize, map, and compare results across multiple climate scenarios
  ([`summ_univar_rescue()`](https://pereirafw.github.io/haldaneR/reference/summ_univar_rescue.md),
  [`summ_multivar_rescue()`](https://pereirafw.github.io/haldaneR/reference/summ_multivar_rescue.md),
  [`plot_univar_rescue()`](https://pereirafw.github.io/haldaneR/reference/plot_univar_rescue.md),
  [`plot_multivar_rescue()`](https://pereirafw.github.io/haldaneR/reference/plot_multivar_rescue.md),
  [`compare_scenarios()`](https://pereirafw.github.io/haldaneR/reference/compare_scenarios.md)).

Key evolutionary and demographic parameters (e.g., heritability
($`h^2`$), the adaptive landscape ($`\omega^2`$ / $`\mathbf{\Omega}`$),
$`F_{ST}`$, population growth rate ($`\lambda`$), and phenotypic
plasticity) are user-defined and should be chosen cautiously based on
available knowledge for the focal taxon and system.

## Installation

You can install the development version of `haldaneR` from GitHub with:

``` r
if(!require(remotes)) {
install.packages("remotes")
}

remotes::install_github("PereiraFW/haldaneR")
```

To build the vignettes during installation:

``` r
remotes::install_github("PereiraFW/haldaneR", build_vignettes = TRUE)
```

## Vignette and documentation

For a complete, step-by-step walkthrough of all functionalities, please
check the [haldaneR website](https://pereirafw.github.io/haldaneR/)
under the *Articles* menu. If installing from GitHub, set
build_vignettes = TRUE to include the vignettes.

To open each vignette in your own R session, use:

``` r
# Data preparation and first steps
vignette("data_prep", package = "haldaneR")

# Run univariate (independent) evolutionary rescue
vignette("univariate_rescue", package = "haldaneR")

# Run multivariate evolutionary rescue (considering trait correlation)
vignette("multivariate_rescue", package = "haldaneR")

# Run evolutionary rescue models at coarser resolutions
vignette("coarser_resolutions", package = "haldaneR")

# Compare different scenarios of climate change
vignette("compare_scenarios", package = "haldaneR")
```

## Note on AI use

Functions were first developed by the first author, after which we used
AI LLM tools (Gemini Pro) to improve code quality, efficiency, and
documentation. Specifically, Gemini Pro was used for grammatical
corrections and to refine coding and implementation strategies. All code
and documentation were carefully checked and tested by the authors.
