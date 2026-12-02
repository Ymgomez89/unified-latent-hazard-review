# Frailty, cure rate and compound models: a unified review through a latent multiplicative hazard

Code and data to reproduce the simulation study and the two applications of the paper
*"Frailty, cure rate and compound models: a unified review through a latent multiplicative hazard"*
(D. I. Gallardo, Y. M. Gómez and M. Bourguignon).

All models share the representation h(t | Z, x) = Z h0(t; x) with a Weibull baseline, so that
S(t | x) = L_Z(H0(t; x)), where L_Z is the Laplace transform of the latent variable Z.

## Repository structure

| Path | Content |
|---|---|
| `R/unified_models.R` | `fit_unified()`: maximum likelihood fit of the seven models (Z = 1, zero-truncated Poisson, gamma, Bernoulli, Poisson, negative binomial, zero-inflated gamma), with covariates in the latency and in the logistic cure probability; AIC, BIC, boundary likelihood ratio tests and empirical Bayes predictions of Z. |
| `R/sufficient_followup.R` | `mz_test()`: Maller–Zhou test for sufficient follow-up. |
| `simulation/01_run_simulation.R` | Simulation study (Section 5): 102 scenarios, 1000 replicates each. |
| `simulation/02_summarise_results.R` | Selection matrices (AIC/BIC), figures and tables of the simulation study. |
| `applications/app1_melanoma_Andersen.R` | Application 1 (Section 6.1): melanoma data of Andersen et al. (1993). |
| `applications/app2_melanoma_RHC.R` | Application 2 (Section 6.2): cutaneous melanoma, Hospital Cancer Registry of São Paulo. |
| `data-raw/01_extract_cohort_RHC.R` | Builds the analysis file of Application 2 from the public RHC/FOSP database. |
| `data/melanoma_RHC_SP_2000_2010_stageII_IV.csv` | Analysis file of Application 2 (2615 patients, no personal identifiers). |

## Requirements

R (>= 4.0) with the packages `survival` and `boot` (applications), `parallel` (simulation) and
`dplyr`, `tidyr`, `ggplot2`, `scales` (summary of the simulation).

## How to reproduce

Run every script from the repository root:

```r
# Applications (a few minutes)
source("applications/app1_melanoma_Andersen.R")
source("applications/app2_melanoma_RHC.R")

# Simulation study (about 8 hours on one core; runs in parallel on Linux/macOS)
source("simulation/01_run_simulation.R")
source("simulation/02_summarise_results.R")
```

Figures are written to `figures/` and simulation results to `simulation/results/`.

## Data

* **Application 1.** `data(melanoma)` in the R package `boot` (also `MASS::Melanoma`).
* **Application 2.** Public database of the Hospital Cancer Registry of the State of São Paulo
  (Registro Hospitalar de Câncer, Fundação Oncocentro de São Paulo, http://www.fosp.saude.sp.gov.br),
  file `RHC_2000_2025_GERAL.zip` (data dictionary revised on 20/07/2026). The file
  `data/melanoma_RHC_SP_2000_2010_stageII_IV.csv` was obtained with `data-raw/01_extract_cohort_RHC.R`:
  invasive cutaneous melanoma (topography C44, ICD-O-3 morphology 8720–8790, behaviour /3),
  microscopic confirmation, age >= 18 years, clinical stage II–IV, diagnosed 2000–2010.
  Event: death from cancer (`ULTINFO = 3`); patients alive and deaths from other causes are censored.

## License

The code is released under the MIT License (see `LICENSE`). The RHC/FOSP data are public and subject to the terms of the Fundação Oncocentro de São Paulo.
