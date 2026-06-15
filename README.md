# Pertussis Transmission Modelling — Shanghai

This repository contains the data and MATLAB codes used in a study of pertussis (whooping cough) transmission dynamics in Shanghai, China, including model fitting and vaccine impact assessment. The analysis is described in full in the accompanying manuscript ('Waning immunity and the emergence of MRBP-MT28 drive pertussis resurgence in Shanghai: a modelling impact assessment of booster and maternal vaccination').

---

## Repository structure

```
0. Data/                              Input data for model fitting
1. Pertussis Shanghai model/          Model fitting code (MCMC calibration)
2. Pertussis Shanghai estimation results/   Code to visualise model fit
3. Pertussis Shanghai impact assessment/    Code to assess vaccine scenarios
```

---

## Model overview

An age-structured, two-strain compartmental transmission model of pertussis in Shanghai is implemented in MATLAB. The model tracks the following epidemiological states for each age group and strain:

| State | Description |
|-------|-------------|
| **M** | Maternally protected (passive immunity) |
| **S** | Susceptible |
| **E** | Exposed (latent infection) |
| **I** | Symptomatic infectious |
| **A** | Asymptomatic infectious |
| **R** | Recovered (post-infection immunity) |
| **V** | Vaccinated (DTwP, DTaP, or maternal vaccine) |

**Age structure**: 25 age groups — monthly resolution for the first year of life (<1 month, 1, 2, …, 11 months), then 1–1.5, 1.5–2, 2–4, 4–5, 5–10, 10–15, 15–20, 20–30, 30–40, 40–50, 50–60, 60–70, 70–100 years.

**Two strains**:
- Strain 1: Macrolide-susceptible *B. pertussis* (MSBP) — reference transmissibility
- Strain 2: Macrolide-resistant *B. pertussis* (MRBP) — estimated relative transmissibility allowed to change over the study period

**Key model features**:
- Seasonal transmission (sinusoidal forcing)
- COVID-19 period: separate transmission reduction parameters for distinct phases of non-pharmaceutical interventions (January 2020 – mid-2024)
- Routine childhood vaccination schedule: DTwP (3, 4, 5 months, 18 months; before 2025) switching to DTaP (2, 4, 6 months, 18 months, 6 years; from 2025 onwards)
- Age-specific reporting probability

**Contact matrix**: Physical and conversational contact rates are derived from the [POLYMOD-style social contact survey for Shanghai](https://github.com/mobs-lab/mixing-patterns), scaled using Hong Kong contact matrices from the [HK Social Contact Survey](https://github.com/timktsang/HKsocialcontact).

---

## Data (`0. Data/`)

| Subfolder / file | Description |
|-----------------|-------------|
| `Shanghai/shanghai_pertussis.xlsx` | Monthly reported pertussis case counts from Shanghai CDC, 2001–2025 |
| `Shanghai/shanghai_and_other_prov_age_distr_jan_sep_2024.xlsx` | Age distribution of reported pertussis cases (2024) |
| `Shanghai/2025_03_28_age_distr_Shanghai.csv` | Shanghai population age distribution (census) |
| `Shanghai/Shanghai_social_contact_matrix/` | Age-specific contact matrices (overall, physical, conversational) from POLYMOD data for Shanghai |
| `Shanghai_fitness/shanghai_ageshift_preprint-monthly_incidence_rev_kleung.xlsx` | Monthly pertussis incidence and laboratory data (MSBP, ptxp1-MRBP, ptxp3-MRBP counts) used to estimate strain fitness |
| `China/` | Seroprevalence literature sources (PDFs) used to inform the likelihood |
| `HK_social_contact_survey/` | Hong Kong social contact data used to derive proportions of physical vs. conversational contacts |

**Seroprevalence data** (hard-coded in the main scripts from published studies):
- 2011 cross-sectional study (PMID: [24018405](https://pubmed.ncbi.nlm.nih.gov/24018405/))
- 2017–2018 nationwide survey ([PMC11572084](https://pmc.ncbi.nlm.nih.gov/articles/PMC11572084/))
- 2018–2020 annual samples ([PMC9227865](https://pmc.ncbi.nlm.nih.gov/articles/PMC9227865/))

---

## Folder 1 — Model fitting (`1. Pertussis Shanghai model/`)

This folder contains all code required to fit the transmission model to data using a two-step procedure: maximum likelihood estimation (MLE) followed by Markov chain Monte Carlo (MCMC) sampling.

### Main script

**`main_Shanghai_vax.m`** — The entry point. Run this script to:
1. Load and pre-process all input data (case counts, seroprevalence, genomic fitness data, contact matrices, demographics)
2. Define fixed model parameters and state variable arrays
3. Find MLE parameter estimates using `fmincon`
4. Run parallel MCMC chains to characterise the posterior distribution
5. Save MCMC output to `mcmc_result/`

### Parameters estimated by MCMC

| Parameter | Symbol | Description |
|-----------|--------|-------------|
| Transmission probability (physical contact) | `qTransmissPhysical` | Per-contact transmission probability |
| Seasonal amplitude | `b1AmpTransmissPeak` | Relative amplitude of peak-to-trough transmission |
| Seasonal phase shift | `phiSeasonalShift` | Timing of seasonal peak (fraction of year) |
| Seasonal wavelength | `psiSeasonalWavelength` | Wavelength of seasonal forcing |
| Initial infectious proportion | `iniInfectiousProp` | Seed at model start (2001) |
| Initial recovered proportion | `iniRecoveredProp` | Pre-existing immunity at model start |
| Reporting rate parameters | `expReport`, `epsilonReport` | Age-specific case detection probability (log-linear scale) |
| Seropositive probability | `probSeropos` | Background seropositivity not due to recent infection |
| Vaccine-derived immunity duration | `oVaxDuration` | Mean duration of vaccine protection (childhood DTwP/DTaP) |
| COVID-19 transmission reductions | `covidReduction` | Multipliers applied during each NPI phase |
| COVID-19 end dates | `covidEnd` | End dates of four NPI phases |
| MRBP relative transmissibility | `relTransmiss` | Fitness advantage of MRBP (two time periods) |
| Initial MRBP proportion | `rho_1` | Seed proportion of MRBP at introduction dates |

### Supporting functions

| File | Description |
|------|-------------|
| `age_SEIR_pertussis_intervention_change.m` | ODE system — advances model states by one time step (`dt = 0.1` days) |
| `age_SEIR_pertussis_intervention_change_mex.*` | Compiled MEX version for faster simulation (macOS and Windows) |
| `age_SEIR_initial_conditions_intervention.m` | Sets initial conditions for all compartments |
| `calcMCMCTotalLogLikelihood.m` | Combines log-likelihood and log-prior |
| `logLikelihood_pertussis.m` | Computes log-likelihood from case counts, age distribution, and seroprevalence data |
| `logPriorDistribution.m` | Log-prior distribution for MCMC parameters |
| `negTotalLogLikelihood.m` | Negative log-likelihood wrapper for `fmincon` |
| `mcmcParallel.m` | Single-parameter-at-a-time Metropolis–Hastings MCMC sampler |
| `mcmcParallelBlock.m` | Block-update variant of the MCMC sampler |
| `mcmcProposal.m` | Generates MCMC proposals with adaptive step sizes |
| `parameterConstraint.m` | Enforces ordering constraints on COVID end-date parameters |
| `calcAgingRate.m` | Calculates age-group aging and mortality rates |
| `calcTotalPopulationArrOneYear.m` | Projects total population size over time |
| `findAgeGroupSmallInterv.m` | Maps vaccination schedule age groups to model age groups |
| `hypoExpCDF.m` | Hypo-exponential CDF used for vaccine waning |
| `loadAgeDistrCensus.m` | Loads census age distribution |
| `loadPolymodMatrix.m` | Loads POLYMOD contact matrix |
| `loadTotalPopulation.m` | Loads population size data |
| `polymodContactMatrix.m` | Rescales POLYMOD matrix to model age groups (Shanghai) |
| `polymodHKcontactMatrix.m` | Rescales POLYMOD matrix to model age groups (Hong Kong reference) |
| `saveIntermediateStateVariables.m` | Saves model state at a given time point |
| `write_matrix_new.m` | Utility: writes a matrix to a CSV file |

### Output

MCMC results are saved to `mcmc_result/` as CSV files:
- `China_subnational_Shanghai_mle.csv` — MLE parameter estimates
- `China_subnational_Shanghai_mcmc_res.csv` — MCMC posterior samples (one row per iteration)

---

## Folder 2 — Estimation results (`2. Pertussis Shanghai estimation results/`)

This folder contains code to reproduce figures showing model fit to the observed data.

### Main script

**`main_Shanghai_result.m`** — Loads MCMC posterior samples from Folder 1, runs the model for each posterior sample, and generates figures.

### Figure scripts

| File | Description |
|------|-------------|
| `fig_monthly_count.m` / `fig_monthly_count_rev.m` | Monthly reported case counts vs. model fit |
| `fig_period_by_age_groups_rates.m` / `*_combined.m` / `*_combined_data.m` | Age-specific incidence rates by period |
| `fig_period_rsv_by_age_groups.m` / `*_rev_2024.m` | Incidence by age group (RSV-linked figures) |
| `fig_MRBP.m` / `fig_MRBP_quarterly.m` | Proportion of MRBP cases over time |
| `fig_serology_meta.m` | Seroprevalence model fit vs. observed data |
| `AddLetters2Plots.m` | Utility: adds panel labels to multi-panel figures |

### Supporting functions

Shared utility functions (identical to those in Folder 1):
`calcAgeGroupIAR.m`, `calcAgingRate.m`, `calcTotalPopulationArrOneYear.m`, `findAgeGroupSmallInterv.m`, `hypoExpCDF.m`, `loadAgeDistrCensus.m`, `loadPolymodMatrix.m`, `loadTotalPopulation.m`, `polymodContactMatrix.m`, `polymodHKcontactMatrix.m`, `saveIntermediateStateVariables.m`, `write_matrix_new.m`

### Pre-computed results

`pertussis_simulation_raw_results.mat` — Pre-computed simulation outputs (model trajectories across posterior samples) used to generate figures without re-running the full MCMC.

---

## Folder 3 — Impact assessment (`3. Pertussis Shanghai impact assessment/`)

This folder contains code to project pertussis burden under four vaccine intervention scenarios through 2035.

### Main script

**`main_Shanghai_result_intervention_scenarios.m`** — Loads MCMC posterior samples, runs prospective simulations under each scenario, and saves results.

### Intervention scenarios

| Scenario | Maternal vaccination | Booster at 6 years |
|----------|---------------------|--------------------|
| 1 (baseline) | None | None |
| 2 | 95% coverage | None |
| 3 | None | 95% coverage |
| 4 | 95% coverage | 95% coverage |

**Maternal vaccine parameters**: Vaccine effectiveness sampled from a distribution based on published estimates (~90%, 82–95% CI; [JAMA Network Open](https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2843534)); immunity waning modelled as a gamma distribution.

**Childhood schedule change**: From June 2025, the schedule switches from DTwP (3, 4, 5 months + 18 months) to DTaP (2, 4, 6 months + 18 months + 6-year booster).

### Supporting functions

| File | Description |
|------|-------------|
| `age_SEIR_pertussis_intervention_impact.m` | ODE system extended to simulate future intervention scenarios |
| `age_SEIR_pertussis_intervention_impact_mex.*` | Compiled MEX version (macOS and Windows) |
| `mcmcRes_pertussis_intervention.m` | Wrapper that runs the model for a single posterior sample under a given scenario |
| `calcAgeGroupIAR.m` | Calculates age-group infection attack rates from simulation output |
| `plotDailyEpidemicCurve.m` | Plots projected daily incidence curves |
| `plotFigure1Combined.m` | Combined summary figure |
| `plotRelativeIARChange.m` | Plots relative change in infection attack rate compared to baseline |

### Output

Results for each scenario are saved as:
- `pertussis_simulation_raw_results_1.mat` — Scenario 1 (baseline)
- `pertussis_simulation_raw_results_2.mat` — Scenario 2 (maternal vaccination)
- `pertussis_simulation_raw_results_3.mat` — Scenario 3 (booster at 6 years)
- `pertussis_simulation_raw_results_4.mat` — Scenario 4 (both)

Each `.mat` file contains:
- `mcRecMonthly`: monthly projected reported cases (time × posterior samples)
- `mcRecMonthlyByAge`: monthly reported cases by age group
- `yearlyAgeSpecificIAR`: annual infection attack rates by age group
- `yearlyAgeSpecificIARRev`: annual infections by age group (absolute)
- `dailyIncIntervention`: daily projected total incidence
- `mcEpsilonByAge`, `periodCaseModelByAge`, `monthlyAvgRho`, `populationAgeGroup`: additional outputs for figures

---

## Requirements

- **MATLAB** R2022b or later (earlier versions may work but are untested)
- **Statistics and Machine Learning Toolbox** (for `prctile`, `normrnd`, `gaminv`)
- **Optimization Toolbox** (for `fmincon`)
- **Parallel Computing Toolbox** *(optional)* — enables `parfor` loops in `main_Shanghai_result_intervention_scenarios.m`; the code falls back to serial execution if unavailable
- **MATLAB Coder** *(optional)* — required only if recompiling the MEX files; pre-compiled binaries (`.mexmaca64` for Apple Silicon, `.mexw64` for Windows) are included

---

## How to run

### 1. Fit the model (Folder 1)

```matlab
cd '1. Pertussis Shanghai model'
main_Shanghai_vax
```

This will:
- Find MLE estimates (saved to `mcmc_result/China_subnational_Shanghai_mle.csv`)
- Run MCMC chains (appended to `mcmc_result/China_subnational_Shanghai_mcmc_res.csv`)

MCMC is computationally intensive. The script automatically resumes from previously saved results if the CSV files exist.

### 2. Visualise model fit (Folder 2)

```matlab
cd '2. Pertussis Shanghai estimation results'
main_Shanghai_result
```

This reads the MCMC output from `../1. Pertussis Shanghai model/mcmc_result/` and generates all estimation figures. Pre-computed results in `pertussis_simulation_raw_results.mat` allow figures to be reproduced without re-running the MCMC.

### 3. Run intervention scenarios (Folder 3)

```matlab
cd '3. Pertussis Shanghai impact assessment'
main_Shanghai_result_intervention_scenarios
```

This runs prospective simulations through 2035 for all four scenarios and saves results as `.mat` files. Up to 2 parallel workers are used by default; adjust `numWorkers` at the top of the script based on available memory (~1 GB per worker).

---

## Citation

If you use this code, please cite the accompanying manuscript:

> [Authors]. [Title]. [Journal]. [Year]. DOI: [to be added upon publication]

---

## License

[To be added]
