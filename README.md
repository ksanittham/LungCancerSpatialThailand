# Bayesian Spatial Modelling of Lung Cancer Mortality Risk in Thailand

Supplementary R scripts for the analysis of lung cancer mortality across 77 provinces of Thailand in 2021.

## Overview and reproducibility scope

The study investigates geographical variation in mortality risk and associations with alcohol consumption, smoking prevalence, poverty and long-term PM2.5 concentrations using a Bayesian Leroux conditional autoregressive (CAR) model.

The supplementary R scripts reproduce the statistical analyses and disease risk maps reported in the manuscript using the prepared provincial-level dataset. Expected deaths and long-term mean PM2.5 concentrations are provided as pre-calculated variables. The procedures used to derive these variables are described in the Methods section of the manuscript.

## Data

Place `LungData.csv` in `data/` and the provincial boundary files in `shapefile/` (Thailand.shp, Thailand.shx, Thailand.dbf, Thailand.prj and any accompanying encoding file). The dataset contains 77 provincial observations. See `data/Data_dictionary.csv` for variable definitions and units. Expected deaths are based on internal indirect age-sex standardisation. Smoking and alcohol indicators refer to 2017, poverty to 2021, and PM2.5 to 2012–2021. Consult the manuscript for source definitions and preprocessing details.

## Repository structure and workflow

| Script | Purpose |
|---|---|
| `R/00_setup.R` | Software environment and directories |
| `R/01_data_preparation.R` | Data cleaning and validation |
| `R/02_spatial_weights.R` | Spatial alignment and symmetric four-nearest-neighbour graph |
| `R/03_exploratory_analysis.R` | Descriptive statistics, correlations, VIF and Moran's I |
| `R/04_preliminary_models.R` | Poisson and quasi-Poisson regression |
| `R/05_bayesian_car_model.R` | Bayesian Leroux CAR model |
| `R/06_model_diagnostics.R` | MCMC diagnostics, residual Moran's I and posterior predictive checks |
| `R/07_spatial_confounding.R` | Descriptive assessment of spatial confounding |
| `R/08_risk_estimation.R` | Posterior relative risks and exceedance probabilities |
| `R/09_disease_mapping.R` | Interactive Leaflet maps and PNG exports |

Generated tables and model objects are stored in `output/`; figures are stored in `figures/`. The `Supplementary_Material/` directory may contain selected supplementary materials.

## Software requirements

R and the packages used by the scripts, including sp, sf, spdep, CARBayes, coda, car, dplyr, tidyr, leaflet, htmlwidgets, htmltools and webshot2. The reference CARBayes version is 6.1.1. Consult `sessionInfo.txt` for the recorded R and package versions. Chrome or Chromium is required for PNG export; internet access is required for package installation and OpenStreetMap tiles. The HTML maps require their accompanying JavaScript/CSS dependencies.

## Reproducing the analysis

Clone or download the repository, open R or RStudio, and set the working directory to the repository root. Run:

```r
source("run_all.R")
```

Alternatively, source the ten scripts individually in numerical order, using the same R session. The MCMC step may take considerable time. Generated files may overwrite earlier outputs. Check the console for errors before proceeding. Do not change the seed or province ordering when reproducing the reference fit.

## Statistical model

For province i, observed deaths follow a conditional Poisson distribution with mean E_i * theta_i, where E_i denotes expected deaths. The log relative risk is modelled using an intercept, four covariates and a Leroux CAR random effect. The binary adjacency matrix is constructed by symmetrising a four-nearest-neighbour graph; row-standardised weights are used for the main exploratory Moran's I analyses.

Reference MCMC settings:

| Setting | Value |
|---|---|
| CARBayes | 6.1.1 |
| Random seed | 1 |
| Total iterations | 300,000 |
| Burn-in | 100,000 |
| Thinning interval | 20 |
| Retained draws | 10,000 |
| Chains | 1 |
| Spatial variance prior | Inverse-gamma (1, 0.01) |

The diagnostics include effective sample sizes, Geweke statistics, trace plots, residual spatial autocorrelation and conditional posterior predictive checks. Spatial confounding is explored descriptively through correlations with spatial random effects and coefficient comparisons.

## Reference results

- Total observed deaths: 14,669; total expected deaths: approximately 14,669.
- Global Moran's I for SMR: 0.498154.
- Quasi-Poisson dispersion: approximately 4.2292.
- Residual Moran's I for the Leroux CAR model: approximately -0.1442.
- Posterior mean relative risk above one: 33 provinces.

| Covariate | Increment | Posterior mean RR | 95% credible interval |
|---|---|---:|---|
| Alcohol | 10 percentage points | 1.0443 | (0.9922, 1.0992) |
| Smoke | 10 percentage points | 1.0912 | (0.9579, 1.2412) |
| Poverty | 10 percentage points | 0.9620 | (0.9140, 1.0123) |
| PM2.5 | 10 micrograms per cubic metre | 1.1123 | (0.9442, 1.2908) |

Risk classification uses EP = Pr(theta_i > 1 | data).

| Category | Criterion | Provinces |
|---|---|---:|
| Low risk | EP < 0.05 | 15 |
| Uncertain | 0.05 <= EP <= 0.95 | 51 |
| High risk | EP > 0.95 | 11 |

Nan has the highest posterior mean RR (1.4872), and Yala the lowest (0.6419). All four covariate-specific 95% credible intervals include one.

## Expected outputs

Descriptive statistics, spatial weights, preliminary model estimates, posterior summaries, diagnostic tables, spatial confounding summaries, province-specific risk estimates and ten maps in HTML and PNG formats. Figure 1 contains observed and expected deaths and four covariate maps. Figure 3 contains SMR, posterior mean RR, exceedance probability and risk classification maps. SMR and RR use a common colour scale from 0.50 to 1.75 with a neutral colour at one.

## Limitations

The analysis is ecological and does not establish individual-level causal associations. The original fit uses a single MCMC chain; between-chain convergence diagnostics are not available. Posterior predictive checks assess selected discrepancies rather than proving model adequacy. Exact Monte Carlo results may depend on software versions and the computational environment. Map tiles may change over time. Raw mortality and population preprocessing and PM2.5 aggregation are outside the scope of this repository.

## Citation and attribution

Please cite the associated manuscript, *Bayesian Spatial Modelling of Lung Cancer Mortality Risk in Thailand*, Kamol Sanittham et al. Full publication details and DOI should be added when available.

Map background: © OpenStreetMap contributors. Provincial boundary and dataset source attribution should follow the manuscript and original providers' terms. Redistribution is subject to the applicable permissions; no blanket licence is asserted for third-party data.
