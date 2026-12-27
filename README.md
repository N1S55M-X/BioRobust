# BioRobust
### Stochastic Bioprocess Modelling & Robust Optimization

BioRobust is a computational bioprocess engineering project that uses real experimental data to model biological variability, anticipate undesirable production outcomes and identify more reliable operating conditions.

Instead of predicting a single production outcome, BioRobust simulates distributions of possible outcomes and optimizes operating conditions to minimize the consequences of biological uncertainty.

## Key Results

| Metric | Result |
|---|---:|
| Real experimental cultivations | 48 |
| Experimental conditions | 12 |
| Monte Carlo draws | 120,000 |
| Median growth model R² | 0.9892 |
| Held-out validation runs | 48 |
| Prediction error reduction against baseline | 21.78% |
| Estimated failure risk reduction | 33.05 percentage points |
| Expected production improvement | 3.47× |
| Expected production shortfall reduction | 91.46% |

## Motivation

Biological systems exhibit natural variability. Even under similar experimental conditions, differences in growth rates, initial cell populations and biological capacity can produce substantially different outcomes.

Conventional point predictions may overlook low-probability failures and undesirable production outcomes.

BioRobust addresses this problem by combining experimentally derived probability distributions with mechanistic biological equations and risk-aware optimization.

The objective is to identify operating conditions that perform more reliably despite biological uncertainty.

## Dataset

The project uses real experimental yeast cultivation data obtained from controlled bioreactor experiments.

- 48 small-scale cultivations
- 12 experimental conditions
- Four replicate cultivations per condition
- Two yeast strains: W-68 and W-3470
- Time-series biological and environmental measurements

Available experimental measurements include:

- Viable cell density
- Cell viability
- Temperature
- Agitation rate
- Dissolved oxygen
- Dissolved carbon dioxide
- pH
- Alcohol concentration
- Permittivity
- Fermentation-related measurements

**Dataset source:** https://zenodo.org/records/19690248

## Computational Methodology

### 1. Mechanistic Growth Modelling

A logistic growth equation is fitted to individual experimental cultivations to estimate three biological parameters:

- Initial viable cell population
- Growth rate
- Carrying capacity

These parameters describe the population growth behaviour of each cultivation.

### 2. Probabilistic Modelling

Experimental variability is captured through empirical residual bootstrapping.

Correlated biological parameter combinations are sampled from experimentally derived distributions while maintaining parameter bounds supported by the data.

This enables the simulation of biological variability without assuming that every cultivation behaves identically.

### 3. Monte Carlo Simulation

The sampled biological parameters are propagated through the mechanistic growth model.

- 10,000 Monte Carlo draws per experimental condition
- 12 experimental conditions
- 120,000 total Monte Carlo draws

The resulting production distributions are used to evaluate possible outcomes, including undesirable low-production scenarios.

### 4. Production Risk Analysis

Each experimental condition is evaluated against a selected production target of 200 million viable cells/mL within 24 hours.

Calculated metrics include:

- Expected production
- Failure probability
- Production variability
- Expected production shortfall
- Lower and upper production quantiles

### 5. Sensitivity Analysis

Spearman correlation analysis is used to identify biological parameters associated with production outcomes.

Growth rate and carrying capacity were strongly associated with production performance in the selected conditions.

This information can help prioritize biological parameters for further experimental investigation.

### 6. Multi-Objective Optimization

Experimental conditions are ranked according to production performance and reliability.

Pareto analysis evaluates trade-offs between four objectives:

- Maximizing expected production
- Minimizing failure probability
- Minimizing expected production shortfall
- Minimizing production variability

## Optimization Results

The optimization algorithm selected EXP002 as the preferred condition according to its risk-aware selection criteria.

| Metric | EXP007 | EXP002 |
|---|---:|---:|
| Yeast strain | W-68 | W-68 |
| Temperature (°C) | 29.63 | 22.10 |
| Agitation (rpm) | 400 | 400 |
| Expected production (million cells/mL) | 54.49 | 188.95 |
| Estimated failure probability | 100% | 66.95% |
| Expected production shortfall | 145.51 | 12.43 |
| Experimental mean production | 59.74 | 198.25 |
| Observed failure rate | 100% | 50% |

### Optimization Improvements

- **3.47× higher expected production**
- **91.46% lower expected production shortfall**
- **33.05 percentage-point reduction in estimated failure probability**

The existing experimental measurements also support the substantially better production performance of EXP002 compared with EXP007, showing approximately 3.32× higher experimental mean production.

These results demonstrate how stochastic simulation can support the selection of more reliable biological operating conditions.

## Model Validation

Leave-one-replicate-out validation was performed across all 48 experimental cultivations.

Each cultivation was individually excluded from model construction and subsequently used to evaluate predictive performance.

| Validation metric | Result |
|---|---:|
| Median growth model R² | 0.9892 |
| Mean absolute error | 15.768 |
| Empirical baseline MAE | 20.158 |
| Prediction error reduction | 21.78% |
| Root mean squared error | 26.435 |
| Failure prediction Brier score | 0.0693 |
| Prediction interval coverage | 77.08% |

The model demonstrated improved held-out predictive performance compared with the empirical baseline.

Numerical sanity checks were also implemented to verify biological parameter bounds, finite simulation outputs and carrying-capacity constraints.

## Industrial and Research Applications

The methodology can be adapted to several scientific and engineering domains.

### Pharmaceutical Manufacturing

- Anticipating biological production variability
- Identifying potential batch failures
- Selecting more reliable manufacturing conditions
- Supporting Quality-by-Design workflows

### Industrial Biotechnology

- Fermentation optimization
- Biomass production
- Recombinant protein manufacturing
- Bioreactor process development

### Synthetic Biology

- Evaluating biological circuit performance under uncertainty
- Identifying parameters associated with undesirable outcomes
- Selecting more reliable biological production configurations

### Research and Development

- Computational experimental prioritization
- Identifying promising operating conditions
- Investigating extreme biological outcomes
- Reducing unnecessary future experimental trials
- Prioritizing targeted wet-lab validation

Rather than repeatedly testing conditions through physical experiments alone, researchers can use computational simulations to investigate possible outcomes and prioritize subsequent experimental resources.

## Technology Stack

- Python
- NumPy
- Pandas
- SciPy
- Matplotlib
- Mechanistic mathematical modelling
- Nonlinear parameter estimation
- Empirical bootstrapping
- Monte Carlo simulation
- Statistical sensitivity analysis
- Multi-objective Pareto optimization

No GPU or neural network training is required.

## Installation and Execution

### Install dependencies

```bash
pip install numpy pandas scipy matplotlib
```

### Download the experimental dataset

Download `Dataset.zip` from:

https://zenodo.org/records/19690248

Place the downloaded ZIP file alongside `main.py`.

### Run the project

```bash
python main.py
```

## Automatically Generated Outputs

The program generates the following analytical outputs:

| File | Description |
|---|---|
| fitted_parameters.csv | Estimated biological growth parameters |
| optimization_results.csv | Production distributions and condition rankings |
| sensitivity_results.csv | Parameter sensitivity analysis |
| pareto_results.csv | Multi-objective optimization results |
| validation.csv | Held-out experimental validation |
| biorobust_results.png | Scientific visualization of modelling and optimization results |

## Scientific Scope

BioRobust performs optimization across experimentally tested operating conditions using measured biological variability.

Reported failure probabilities represent model-based estimates. Experimental comparisons provide retrospective support for the optimization results rather than independent prospective validation.

The production target of 200 million viable cells/mL within 24 hours was selected as a computational optimization objective.

## Conclusion

BioRobust demonstrates how real experimental measurements, mechanistic mathematical models, probabilistic simulation and multi-objective optimization can be integrated to support reliable biological engineering.

By modelling distributions of possible outcomes rather than relying exclusively on average predictions, the system identifies production risks and selects operating conditions that reduce the negative consequences of biological uncertainty.

The methodology provides a computational foundation for risk-aware bioprocess engineering, experimental prioritization and reliable biological manufacturing.
