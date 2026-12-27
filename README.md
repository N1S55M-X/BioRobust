# BioRobust
### Stochastic Bioprocess Modelling & Robust Optimization

![Python](https://img.shields.io/badge/Python-3.12-blue)
![Method](https://img.shields.io/badge/Method-Monte%20Carlo-orange)
![Optimization](https://img.shields.io/badge/Optimization-Multi--Objective-purple)
![Data](https://img.shields.io/badge/Data-48%20Real%20Cultivations-teal)
![Simulations](https://img.shields.io/badge/Simulations-120%2C000-blue)
![Validation](https://img.shields.io/badge/MAE%20Improvement-21.78%25-brightgreen)
![Risk](https://img.shields.io/badge/Estimated%20Risk%20Reduction-33.05%20pp-green)
![Field](https://img.shields.io/badge/Field-Bioprocess%20Engineering-purple)
![License](https://img.shields.io/badge/License-MIT-yellow)

BioRobust is a computational bioprocess engineering project that uses real experimental data to model biological variability, anticipate undesirable production outcomes and identify more reliable operating conditions.

Instead of predicting a single production outcome, BioRobust simulates distributions of possible outcomes and optimizes operating conditions to minimize the consequences of biological uncertainty.

The system integrates mechanistic biological modelling, probabilistic simulation, statistical sensitivity analysis and multi-objective optimization without requiring artificial intelligence or GPU computing.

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
| Experimental production difference | 3.32× |
| Numerical sanity checks | Passed |

## Motivation

Biological systems exhibit natural variability. Even under similar experimental conditions, differences in growth rates, initial cell populations and biological capacity can produce substantially different outcomes.

Conventional point predictions may overlook undesirable outcomes, production failures and biological uncertainty.

BioRobust addresses this problem by combining experimentally derived probability distributions with mechanistic biological equations and risk-aware optimization.

The objective is not simply to predict biological performance, but to identify operating conditions that perform more reliably despite stochastic variability.

## Experimental Dataset

The project uses real yeast cultivation measurements obtained from controlled bioreactor experiments.

| Dataset characteristic | Description |
|---|---|
| Total available cultivations | 52 |
| Small-scale cultivations used | 48 |
| Experimental conditions evaluated | 12 |
| Replicates per condition | 4 |
| Yeast strains | W-68 and W-3470 |
| Data type | Experimental time-series measurements |
| Experimental system | Yeast bioreactor cultivation |

Available experimental measurements include:

- Viable cell density
- Total cell density
- Cell viability
- Temperature
- Agitation rate
- Dissolved oxygen
- Dissolved carbon dioxide
- pH
- Alcohol concentration
- Permittivity
- Conductivity
- Osmolality
- Fermentation-related measurements

The growth model primarily uses viable cell density measurements over time. Temperature and agitation measurements provide operating-condition information.

**Dataset source:** https://zenodo.org/records/19690248

## Computational Workflow

```text
Real Experimental Measurements
              |
              v
Biological Parameter Estimation
              |
              v
Probabilistic Parameter Modelling
              +
Mechanistic Biological Growth Model
              |
              v
Monte Carlo Simulation
              |
              v
Production Distribution Analysis
              |
              v
Failure Risk & Sensitivity Analysis
              |
              v
Multi-Objective Optimization
              |
              v
Experimental Validation
```

## Methodology

### 1. Mechanistic Growth Modelling

A logistic growth equation is fitted to individual experimental cultivations:

```text
dX/dt = μX(1 - X/K)
```

Where:

| Parameter | Biological meaning |
|---|---|
| X | Viable cell density |
| X₀ | Initial viable cell population |
| μ | Biological growth rate |
| K | Carrying capacity |
| t | Cultivation time |

These parameters describe the biological growth behaviour of individual cultivations.

The fitted parameters exhibited the following experimental variability:

| Parameter | Mean | Standard deviation |
|---|---:|---:|
| Initial population (million cells/mL) | 21.5499 | 5.8926 |
| Growth rate (h⁻¹) | 0.1344 | 0.0618 |
| Carrying capacity (million cells/mL) | 155.2547 | 59.0157 |

The median growth model R² was 0.9892.

### 2. Probabilistic Modelling

Experimental variability is captured through empirical residual bootstrapping.

Correlated biological parameter combinations are sampled from experimentally derived distributions while maintaining parameter bounds supported by the available data.

This enables the simulation of biological variability without assuming that every cultivation behaves identically.

### 3. Stochastic Simulation

The sampled biological parameters are propagated through the mechanistic growth equation using Monte Carlo simulation.

- 10,000 Monte Carlo draws per experimental condition
- 12 experimental conditions
- 120,000 total Monte Carlo draws

Instead of generating a single predicted production value, the system generates distributions of possible production outcomes.

These distributions allow undesirable outcomes and production risks to be investigated computationally.

### 4. Production Risk Analysis

Each experimental condition is evaluated against a selected production target:

- Target: 200 million viable cells/mL
- Production deadline: 24 hours

Calculated metrics include:

- Expected production
- Median production
- Production variability
- Failure probability
- Expected production shortfall
- Minimum and maximum simulated outcomes
- Lower and upper production quantiles

Expected production shortfall measures how far production is expected to fall below the selected target.

### 5. Sensitivity Analysis

Spearman correlation analysis identifies biological parameters associated with production outcomes.

For the preferred experimental condition, the following associations were obtained:

| Parameter | Spearman correlation |
|---|---:|
| Initial cell population | 0.0760 |
| Growth rate | 0.7450 |
| Carrying capacity | 0.8561 |

Growth rate and carrying capacity showed stronger associations with production outcomes than initial cell population.

These findings can help prioritize biological parameters for further experimental investigation.

### 6. Multi-Objective Optimization

Experimental conditions are ranked according to production performance and reliability.

Pareto analysis evaluates trade-offs between four objectives:

- Maximizing expected production
- Minimizing failure probability
- Minimizing expected production shortfall
- Minimizing production variability

The system identifies operating conditions that perform more favourably across uncertain biological outcomes rather than optimizing exclusively for average production.

## Optimization Results

The optimization algorithm selected EXP002 as the preferred condition according to its risk-aware selection criteria.

| Metric | EXP007 | EXP002 |
|---|---:|---:|
| Yeast strain | W-68 | W-68 |
| Temperature (°C) | 29.63 | 22.10 |
| Agitation (rpm) | 400 | 400 |
| Expected production (million cells/mL) | 54.49 | 188.95 |
| Production standard deviation | 17.42 | 24.34 |
| Fifth percentile production | 30.38 | 125.17 |
| Estimated failure probability | 100% | 66.95% |
| Expected production shortfall | 145.51 | 12.43 |
| Experimental mean production | 59.74 | 198.25 |
| Observed failure rate | 100% | 50% |

### Optimization Improvements

Comparing the model-selected condition EXP002 against EXP007:

- **3.47× higher expected production**
- **91.46% lower expected production shortfall**
- **33.05 percentage-point reduction in estimated failure probability**
- **3.32× higher experimental mean production**

The existing experimental measurements support the substantially better production performance of the model-selected condition.

These results demonstrate how stochastic simulation can support the selection of more reliable biological operating conditions.

## Experimental Validation

Leave-one-replicate-out validation was performed across all 48 experimental cultivations.

Each cultivation was individually excluded from model construction and subsequently used to evaluate predictive performance.

| Validation metric | Result |
|---|---:|
| Held-out cultivations | 48 |
| Mean absolute error | 15.768 |
| Empirical baseline MAE | 20.158 |
| Prediction error reduction | 21.78% |
| Root mean squared error | 26.435 |
| Failure prediction Brier score | 0.0693 |
| Nominal prediction interval | 90% |
| Observed prediction interval coverage | 77.08% |

The model demonstrated improved held-out predictive performance compared with the empirical baseline.

### Numerical Verification

The system includes numerical sanity checks to verify:

- Positive biological parameters
- Experimentally supported parameter bounds
- Finite simulation outputs
- Carrying-capacity constraints
- Valid probability calculations

All implemented numerical sanity checks passed.

## Why Stochastic Optimization?

Biological manufacturing involves uncertainty arising from differences in biological behaviour and operating conditions.

A conventional point prediction provides an expected outcome, whereas stochastic modelling evaluates a distribution of possible outcomes.

Combining stochastic modelling with optimization allows researchers to:

- Anticipate undesirable production outcomes.
- Quantify the probability and severity of production failures.
- Identify biological parameters associated with failure.
- Compare operating conditions under uncertainty.
- Select conditions that reduce expected production losses.
- Prioritize promising conditions for physical experimentation.

This approach converts experimental measurements into a reusable computational decision-support system.

## Industrial and Research Applications

### Pharmaceutical Manufacturing

- Biological production risk assessment
- Manufacturing process optimization
- Batch failure prediction
- Quality-by-Design workflows
- Experimental prioritization

### Industrial Biotechnology

- Fermentation optimization
- Biomass production
- Recombinant protein manufacturing
- Bioreactor process development
- Production reliability assessment

### Synthetic Biology

- Biological circuit performance evaluation
- Robust biological production systems
- Parameter sensitivity analysis
- Biological variability assessment
- Risk-aware engineering decisions

### Research and Development

Physical experiments require laboratory equipment, chemicals, biological samples, personnel and time.

Computational stochastic simulation can help researchers investigate possible outcomes before committing additional experimental resources.

Potential applications include:

- Prioritizing promising experimental conditions
- Investigating extreme biological outcomes
- Reducing unnecessary future experimental trials
- Identifying important biological parameters
- Supporting targeted wet-lab validation
- Improving experimental resource allocation

The methodology can also be adapted to other engineering systems where measurable parameter variability influences system performance.

## Technology Stack

| Technology | Application |
|---|---|
| Python | Scientific computing |
| NumPy | Numerical computation and random sampling |
| Pandas | Experimental data processing |
| SciPy | Nonlinear parameter estimation and statistics |
| Matplotlib | Scientific visualization |
| Logistic growth modelling | Biological system representation |
| Empirical bootstrapping | Probabilistic parameter modelling |
| Monte Carlo simulation | Stochastic outcome generation |
| Spearman correlation | Sensitivity analysis |
| Pareto optimization | Multi-objective decision-making |

No GPU or neural network training is required.

## Installation and Execution

### 1. Install dependencies

```bash
pip install numpy pandas scipy matplotlib
```

### 2. Download the experimental dataset

Download `Dataset.zip` from:

https://zenodo.org/records/19690248

Place the ZIP file alongside `main.py`.

The dataset does not need to be manually extracted.

### 3. Run the project

```bash
python main.py
```

## Repository Structure

```text
BioRobust/
├── main.py
├── README.md
└── LICENSE
```

The complete computational workflow is implemented in a single Python script.

## Automatically Generated Outputs

| File | Description |
|---|---|
| fitted_parameters.csv | Estimated biological growth parameters |
| optimization_results.csv | Production distributions and condition rankings |
| sensitivity_results.csv | Biological parameter sensitivity analysis |
| pareto_results.csv | Multi-objective optimization results |
| validation.csv | Held-out experimental validation |
| biorobust_results.png | Scientific visualization of modelling and optimization results |

These files are automatically generated when the program is executed.

## Scientific Scope

BioRobust demonstrates stochastic simulation and risk-aware optimization using experimentally measured biological variability.

Optimization is performed across experimentally tested operating conditions. Reported failure probabilities are model-based estimates, and experimental comparisons provide retrospective support rather than independent prospective validation.

The production target was selected as a computational optimization objective. The Monte Carlo draws resample experimentally derived parameter combinations rather than representing independent physical experiments.

## Conclusion

BioRobust demonstrates how real experimental measurements, mechanistic mathematical modelling, probabilistic simulation and multi-objective optimization can be integrated to support reliable biological engineering.

By evaluating distributions of possible outcomes rather than relying exclusively on average predictions, the system identifies production risks and selects operating conditions that reduce the negative consequences of biological uncertainty.

The methodology provides a computational foundation for risk-aware bioprocess engineering, experimental prioritization and reliable biological manufacturing.

## License

This project is released under the MIT License.

The original experimental dataset remains subject to its respective license and attribution requirements.
