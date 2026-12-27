
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.optimize import curve_fit
from scipy.special import expit
from scipy.stats import spearmanr

# =========================================================
# CONFIGURATION
# =========================================================

ROOT = Path(__file__).resolve().parent
ZIP = ROOT / "Dataset.zip"

N_SIM = 10000
TARGET = 200.0       # Million viable cells/mL
HORIZON = 24.0       # Hours
SEED = 42

rng = np.random.default_rng(SEED)

TIME = "Time (h)"
VCD = "VCD Mean (cells/mL)"
TEMP = "Temperature (°C)"
RPM = "Agitation rate (rpm)"

PARAMS = ["X0", "mu", "K"]

print("=" * 65)
print("BIOROBUST")
print("Stochastic Bioprocess Optimization")
print("=" * 65)


# =========================================================
# 1. SYSTEM RULES
# =========================================================
#
# Logistic growth:
#
# dX/dt = mu * X * (1 - X/K)
#
# X0 = Initial viable cell density
# mu = Growth rate
# K  = Carrying capacity
#
# Analytical solution avoids repeated ODE integration.


def growth(t, X0, mu, K):

    ratio = np.maximum(K / X0 - 1, 1e-12)

    return K * expit(
        mu * t - np.log(ratio)
    )


def fit_growth(t, x):

    # Fix initial population to measured value.
    # Prevent unstable near-zero fitted X0.

    X0 = float(x[0])

    def model(t, mu, K):
        return growth(t, X0, mu, K)

    lower_K = X0 * 1.0001
    upper_K = max(x.max() * 3, X0 * 2)

    params, _ = curve_fit(
        model,
        t,
        x,
        p0=[
            0.15,
            max(x.max() * 1.05, X0 * 1.1)
        ],
        bounds=(
            [1e-6, lower_K],
            [5.0, upper_K]
        ),
        maxfev=20000
    )

    mu, K = params

    predicted = growth(t, X0, mu, K)

    rmse = np.sqrt(
        np.mean((x - predicted) ** 2)
    )

    ss_res = np.sum((x - predicted) ** 2)
    ss_tot = np.sum((x - x.mean()) ** 2)

    r2 = (
        1 - ss_res / ss_tot
        if ss_tot > 0 else np.nan
    )

    return X0, mu, K, rmse, r2


# =========================================================
# 2. LOAD REAL EXPERIMENTAL DATA
# =========================================================

if not ZIP.exists():
    raise FileNotFoundError(
        "Dataset.zip not found beside main.py"
    )

records = []

with ZipFile(ZIP) as z:

    files = sorted([
        f for f in z.namelist()
        if f.endswith("_offline.csv")
        and "small-scale" in f
    ])

    print("\nSmall-scale cultivation files:", len(files))

    for file in files:

        name = Path(file).stem
        parts = name.split("_")

        experiment = parts[0]
        strain = parts[1]

        offline = pd.read_csv(z.open(file))

        inline_file = file.replace(
            "_offline.csv",
            "_inline.csv"
        )

        inline = pd.read_csv(
            z.open(inline_file),
            usecols=[TIME, TEMP, RPM]
        )

        data = offline[[TIME, VCD]].copy()

        for col in [TIME, VCD]:
            data[col] = pd.to_numeric(
                data[col],
                errors="coerce"
            )

        data = (
            data.replace(
                [np.inf, -np.inf], np.nan
            )
            .dropna()
            .groupby(TIME, as_index=False)
            .mean()
            .sort_values(TIME)
        )

        t = data[TIME].to_numpy(dtype=float)

        # Convert cells/mL into million cells/mL.

        x = data[VCD].to_numpy(dtype=float) / 1e6

        if (
            len(t) < 5
            or np.any(x <= 0)
            or not np.isclose(t[0], 0)
            or t[-1] < HORIZON
        ):
            print("Skipped invalid run:", name)
            continue

        try:

            X0, mu, K, rmse, r2 = fit_growth(t, x)

        except (RuntimeError, ValueError) as e:

            print("Fit failed:", name, e)
            continue

        early = inline[
            inline[TIME].between(0, HORIZON)
        ]

        records.append({

            "experiment": experiment,
            "strain": strain,
            "run": name,

            "temperature": early[TEMP].median(),
            "agitation": early[RPM].median(),

            "X0": X0,
            "mu": mu,
            "K": K,

            "fit_rmse": rmse,
            "fit_r2": r2,

            "observed_yield": np.interp(
                HORIZON, t, x
            ),

            "time": t,
            "cells": x
        })


df = pd.DataFrame(records)

if df.empty:
    raise RuntimeError("No valid cultivations found")

print("\n1. EXPERIMENTAL DATA")

print("Cultivations fitted:", len(df))

print(
    "Experimental groups:",
    df.experiment.nunique()
)

print("\nFitted parameter statistics:")

print(
    df[
        PARAMS + ["fit_rmse", "fit_r2"]
    ].describe().round(4)
)

print(
    "\nMean fitting RMSE:",
    round(df.fit_rmse.mean(), 3)
)

print(
    "Median fitting R2:",
    round(df.fit_r2.median(), 4)
)


# =========================================================
# 3. PROBABILISTIC RULES
# =========================================================
#
# Empirical residual bootstrapping.
#
# Learn variation from real replicate experiments.
# Preserve joint variation between X0, mu and K.
# Restrict sampling to training-supported ranges.
#
# No unbounded log-normal distributions.


def sample_parameters(group, training, n=N_SIM):

    strain = group.strain.iloc[0]

    subset = training[
        training.strain == strain
    ]

    values = subset[PARAMS].to_numpy(dtype=float)

    lower = values.min(axis=0)
    upper = values.max(axis=0)

    center = group[PARAMS].mean().to_numpy(
        dtype=float
    )

    residuals = []

    for _, g in subset.groupby("experiment"):

        if len(g) < 2:
            continue

        v = g[PARAMS].to_numpy(dtype=float)

        residuals.extend(
            v - v.mean(axis=0)
        )

    residuals = np.asarray(residuals)

    if len(residuals) < 3:

        raise ValueError(
            "Insufficient replicate variation"
        )

    # Generate candidate parameter combinations.

    candidates = center + residuals

    valid = (
        (candidates >= lower - 1e-10).all(axis=1)
        & (candidates <= upper + 1e-10).all(axis=1)
        & (candidates[:, 0] > 0)
        & (candidates[:, 1] > 0)
        & (candidates[:, 2] > candidates[:, 0])
    )

    supported = candidates[valid]

    if len(supported) == 0:

        raise ValueError(
            "No supported parameter combinations"
        )

    indices = rng.integers(
        0,
        len(supported),
        size=n
    )

    return supported[indices]


# =========================================================
# 4. STOCHASTIC MODELLING
# =========================================================
#
# Probabilistic rules + System rules
#
# Sample parameters and propagate them through
# the biological growth equation.


def simulate(group, training, n=N_SIM):

    samples = sample_parameters(
        group, training, n
    )

    final = growth(
        HORIZON,
        samples[:, 0],
        samples[:, 1],
        samples[:, 2]
    )

    if not np.isfinite(final).all():
        raise ValueError("Non-finite simulations")

    if np.any(final > samples[:, 2] + 1e-8):
        raise ValueError("Carrying capacity exceeded")

    return samples, final


# =========================================================
# 5. HELD-OUT EXPERIMENTAL VALIDATION
# =========================================================
#
# Leave one replicate out.
# Estimate probability rules without that replicate.
# Predict its outcome and compare with measurement.


validation = []

for index, row in df.iterrows():

    training = df.drop(index)

    group = training[
        training.experiment == row.experiment
    ]

    if len(group) < 2:
        continue

    try:

        _, predicted = simulate(
            group, training
        )

    except ValueError as e:

        print("Validation skipped:", row.run, e)
        continue

    low, median, high = np.percentile(
        predicted,
        [5, 50, 95]
    )

    actual = row.observed_yield

    failure_probability = np.mean(
        predicted < TARGET
    )

    actual_failure = int(actual < TARGET)

    # Simple empirical baseline.

    baseline = group.observed_yield.median()

    validation.append({

        "run": row.run,
        "experiment": row.experiment,

        "actual": actual,
        "predicted": median,
        "baseline": baseline,

        "lower": low,
        "upper": high,

        "covered": low <= actual <= high,

        "failure_probability": failure_probability,
        "actual_failure": actual_failure
    })


val = pd.DataFrame(validation)

print("\n2. HELD-OUT VALIDATION")

if not val.empty:

    mae = np.mean(
        np.abs(val.actual - val.predicted)
    )

    rmse = np.sqrt(
        np.mean(
            (val.actual - val.predicted) ** 2
        )
    )

    baseline_mae = np.mean(
        np.abs(val.actual - val.baseline)
    )

    coverage = val.covered.mean() * 100

    interval_width = np.mean(
        val.upper - val.lower
    )

    brier = np.mean(
        (
            val.failure_probability
            - val.actual_failure
        ) ** 2
    )

    print("Held-out runs:", len(val))

    print("MAE:", round(mae, 3))

    print("RMSE:", round(rmse, 3))

    print(
        "Empirical baseline MAE:",
        round(baseline_mae, 3)
    )

    print(
        "90% interval coverage:",
        round(coverage, 2), "%"
    )

    print(
        "Mean prediction interval width:",
        round(interval_width, 3)
    )

    print(
        "Failure prediction Brier score:",
        round(brier, 4)
    )

    val.to_csv(
        ROOT / "validation.csv",
        index=False
    )

else:

    print("Insufficient validation data")


# =========================================================
# 6. EDGE OUTCOME ANALYSIS
# =========================================================

results = []
simulations = {}

for experiment, group in df.groupby("experiment"):

    if len(group) < 2:
        continue

    try:

        samples, final = simulate(group, df)

    except ValueError as e:

        print(experiment, e)
        continue

    failure = final < TARGET

    results.append({

        "experiment": experiment,
        "strain": group.strain.iloc[0],

        "replicates": len(group),

        "temperature": group.temperature.median(),
        "agitation": group.agitation.median(),

        "mean_yield": final.mean(),
        "median_yield": np.median(final),
        "std_yield": final.std(),

        "min_yield": final.min(),
        "max_yield": final.max(),

        "p05_yield": np.percentile(final, 5),
        "p95_yield": np.percentile(final, 95),

        "failure_pct": failure.mean() * 100,

        "expected_shortfall": np.maximum(
            TARGET - final, 0
        ).mean(),

        "observed_mean": group.observed_yield.mean(),

        "observed_failure_pct": (
            group.observed_yield < TARGET
        ).mean() * 100,

        "unique_parameter_sets": len(
            np.unique(samples, axis=0)
        )
    })

    simulations[experiment] = (
        samples,
        final
    )


results = pd.DataFrame(results)

if results.empty:

    raise RuntimeError(
        "No eligible experimental conditions"
    )


# =========================================================
# 7. MULTI-OBJECTIVE OPTIMIZATION
# =========================================================
#
# Objectives:
#
# 1. Minimize probability of failure.
# 2. Minimize expected production shortfall.
# 3. Maximize lower-tail production.
# 4. Maximize average production.
#
# Discrete optimization over tested conditions.


results = results.sort_values(

    [
        "failure_pct",
        "expected_shortfall",
        "p05_yield",
        "mean_yield"
    ],

    ascending=[
        True,
        True,
        False,
        False
    ]

).reset_index(drop=True)

best = results.iloc[0]
worst = results.iloc[-1]

print("\n3. STOCHASTIC OPTIMIZATION")

print("Simulations per condition:", N_SIM)

print(
    "Total simulations:",
    len(results) * N_SIM
)

print(
    "Target:",
    TARGET,
    "million viable cells/mL"
)

print("Production deadline:", HORIZON, "hours")

display_cols = [

    "experiment",
    "strain",
    "temperature",
    "agitation",
    "mean_yield",
    "std_yield",
    "p05_yield",
    "failure_pct",
    "observed_failure_pct",
    "unique_parameter_sets"
]

print("\nRanked experimental conditions:")

print(
    results[display_cols]
    .round(3)
    .to_string(index=False)
)

print("\nBEST TESTED CONDITION")

print(best.to_string())

print("\nWORST TESTED CONDITION")

print(worst.to_string())

risk_difference = (
    worst.failure_pct - best.failure_pct
)

print(
    "\nModel-estimated risk difference:",
    round(risk_difference, 2),
    "percentage points"
)

if worst.failure_pct > 0:

    relative_difference = (
        risk_difference
        / worst.failure_pct
        * 100
    )

    print(
        "Relative risk difference:",
        round(relative_difference, 2),
        "%"
    )


# =========================================================
# 8. PARETO OPTIMIZATION
# =========================================================
#
# Find conditions that are not dominated
# across multiple competing objectives.


def pareto_front(frame):

    objectives = np.column_stack([

        frame.failure_pct,

        frame.expected_shortfall,

        frame.std_yield,

        -frame.mean_yield
    ])

    efficient = np.ones(
        len(frame),
        dtype=bool
    )

    for i in range(len(frame)):

        dominated = (

            np.all(
                objectives <= objectives[i],
                axis=1
            )

            & np.any(
                objectives < objectives[i],
                axis=1
            )
        )

        if dominated.any():
            efficient[i] = False

    return efficient


results["pareto_optimal"] = pareto_front(
    results
)

pareto = results[
    results.pareto_optimal
]

print("\n4. PARETO-OPTIMAL CONDITIONS")

print(
    pareto[
        [
            "experiment",
            "strain",
            "failure_pct",
            "mean_yield",
            "std_yield",
            "expected_shortfall"
        ]
    ].round(3).to_string(index=False)
)


# =========================================================
# 9. SENSITIVITY AND FAILURE DRIVER ANALYSIS
# =========================================================

sensitivity = []

for experiment, (samples, final) in simulations.items():

    failure = final < TARGET

    for i, parameter in enumerate(PARAMS):

        values = samples[:, i]

        if (
            np.std(values) > 0
            and np.std(final) > 0
        ):

            correlation, _ = spearmanr(
                values,
                final
            )

        else:

            correlation = np.nan

        failed_mean = (
            values[failure].mean()
            if failure.any()
            else np.nan
        )

        success_mean = (
            values[~failure].mean()
            if (~failure).any()
            else np.nan
        )

        sensitivity.append({

            "experiment": experiment,

            "parameter": parameter,

            "spearman_correlation": correlation,

            "failed_mean": failed_mean,

            "successful_mean": success_mean
        })


sens = pd.DataFrame(sensitivity)

print("\n5. FAILURE DRIVER ANALYSIS")

print(
    "\nWorst condition:",
    worst.experiment
)

print(
    sens[
        sens.experiment == worst.experiment
    ].round(4).to_string(index=False)
)

print(
    "\nBest condition:",
    best.experiment
)

print(
    sens[
        sens.experiment == best.experiment
    ].round(4).to_string(index=False)
)


# =========================================================
# 10. SIMULATION SANITY CHECKS
# =========================================================

print("\n6. SIMULATION SANITY CHECKS")

all_samples = np.vstack([
    s[0] for s in simulations.values()
])

all_outcomes = np.concatenate([
    s[1] for s in simulations.values()
])

print(
    "Maximum fitted carrying capacity:",
    round(df.K.max(), 3)
)

print(
    "Maximum simulated carrying capacity:",
    round(all_samples[:, 2].max(), 3)
)

print(
    "Maximum simulated outcome:",
    round(all_outcomes.max(), 3)
)

assert np.isfinite(all_samples).all()
assert np.isfinite(all_outcomes).all()

assert (all_samples[:, 0] > 0).all()
assert (all_samples[:, 1] > 0).all()

assert (
    all_samples[:, 2] > all_samples[:, 0]
).all()

assert (
    all_samples[:, 2] <= df.K.max() + 1e-8
).all()

assert (
    all_outcomes <= all_samples[:, 2] + 1e-8
).all()

assert results.failure_pct.between(
    0, 100
).all()

print("All simulation sanity checks passed.")


# =========================================================
# 11. EXPORT RESULTS
# =========================================================

results.to_csv(

    ROOT / "optimization_results.csv",

    index=False
)

df.drop(

    columns=["time", "cells"]

).to_csv(

    ROOT / "fitted_parameters.csv",

    index=False
)

sens.to_csv(

    ROOT / "sensitivity_results.csv",

    index=False
)

pareto.to_csv(

    ROOT / "pareto_results.csv",

    index=False
)


# =========================================================
# 12. VISUALIZATION
# =========================================================

fig, axes = plt.subplots(
    2, 3,
    figsize=(18, 10)
)

# ---------------------------------------------------------
# Plot 1: Real measurements vs system rules
# ---------------------------------------------------------

ax = axes[0, 0]

group = df[
    df.experiment == best.experiment
]

for _, row in group.iterrows():

    t = np.linspace(
        0,
        row["time"][-1],
        200
    )

    points = ax.scatter(

        row["time"],
        row["cells"],

        s=20
    )

    ax.plot(

        t,

        growth(
            t,
            row.X0,
            row.mu,
            row.K
        ),

        color=points.get_facecolor()[0],

        alpha=0.8
    )

ax.set_title(
    f"Measured vs fitted: {best.experiment}"
)

ax.set_xlabel("Time (hours)")

ax.set_ylabel("Million viable cells/mL")


# ---------------------------------------------------------
# Plot 2: Stochastic trajectories
# ---------------------------------------------------------

ax = axes[0, 1]

samples, final = simulations[
    best.experiment
]

t = np.linspace(
    0,
    HORIZON,
    150
)

curves = growth(

    t[None, :],

    samples[:, 0, None],

    samples[:, 1, None],

    samples[:, 2, None]
)

low, median, high = np.percentile(

    curves,

    [5, 50, 95],

    axis=0
)

ax.fill_between(

    t,
    low,
    high,

    alpha=0.25,

    label="90% simulated interval"
)

ax.plot(

    t,
    median,

    label="Median trajectory"
)

ax.axhline(

    TARGET,

    linestyle="--",

    label="Production target"
)

ax.set_title("Stochastic growth trajectories")

ax.set_xlabel("Time (hours)")

ax.set_ylabel("Million viable cells/mL")

ax.legend()


# ---------------------------------------------------------
# Plot 3: Outcome distributions
# ---------------------------------------------------------

ax = axes[0, 2]

for condition in dict.fromkeys([

    worst.experiment,

    best.experiment
]):

    values = np.sort(
        simulations[condition][1]
    )

    cumulative = (
        np.arange(1, len(values) + 1)
        / len(values)
    )

    ax.step(

        values,

        cumulative,

        where="post",

        label=condition
    )

ax.axvline(

    TARGET,

    linestyle="--",

    label="Failure threshold"
)

ax.set_title("Outcome probability distributions")

ax.set_xlabel("Million viable cells/mL")

ax.set_ylabel("Cumulative probability")

ax.legend()


# ---------------------------------------------------------
# Plot 4: Failure probability
# ---------------------------------------------------------

ax = axes[1, 0]

ax.barh(

    results.experiment,

    results.failure_pct,

    alpha=0.8,

    label="Simulated"
)

ax.scatter(

    results.observed_failure_pct,

    results.experiment,

    marker="x",

    label="Observed"
)

ax.invert_yaxis()

ax.set_xlim(0, 105)

ax.set_title("Failure risk by condition")

ax.set_xlabel("Failure probability (%)")

ax.legend()


# ---------------------------------------------------------
# Plot 5: Held-out validation
# ---------------------------------------------------------

ax = axes[1, 1]

if not val.empty:

    ax.scatter(

        val.actual,

        val.predicted,

        alpha=0.8
    )

    low = min(

        val.actual.min(),

        val.predicted.min()
    )

    high = max(

        val.actual.max(),

        val.predicted.max()
    )

    ax.plot(

        [low, high],

        [low, high],

        linestyle="--"
    )

    ax.set_title(
        f"Held-out validation | MAE={mae:.2f}"
    )

    ax.set_xlabel("Measured yield")

    ax.set_ylabel("Predicted yield")

else:

    ax.text(

        0.5, 0.5,

        "No validation data",

        ha="center"
    )


# ---------------------------------------------------------
# Plot 6: Multi-objective optimization
# ---------------------------------------------------------

ax = axes[1, 2]

ax.scatter(

    results.failure_pct,

    results.mean_yield,

    label="Tested conditions"
)

ax.scatter(

    pareto.failure_pct,

    pareto.mean_yield,

    s=100,

    marker="*",

    label="Pareto optimal"
)

for _, row in results.iterrows():

    ax.annotate(

        row.experiment,

        (
            row.failure_pct,
            row.mean_yield
        ),

        fontsize=8,

        xytext=(4, 4),

        textcoords="offset points"
    )

ax.set_title("Risk vs production optimization")

ax.set_xlabel("Failure probability (%)")

ax.set_ylabel("Expected viable cell density")

ax.legend()

plt.tight_layout()

plt.savefig(

    ROOT / "biorobust_results.png",

    dpi=200
)

print("\n" + "=" * 65)

print("BIOROBUST ANALYSIS COMPLETE")

print("=" * 65)

print("\nGenerated files:")

for file in [

    "fitted_parameters.csv",

    "validation.csv",

    "optimization_results.csv",

    "sensitivity_results.csv",

    "pareto_results.csv",

    "biorobust_results.png"
]:

    if (ROOT / file).exists():
        print(file)

plt.show()
