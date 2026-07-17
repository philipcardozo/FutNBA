#!/usr/bin/env python3
"""Probabilistic forecast for a July 2026 NOAA global-temperature threshold.

This is a scientific forecasting model. It reconstructs the unavailable 51-member
ensemble from the published percentile anchors using two transparent methods,
propagates finite-sample regression errors with Student-t tails, and treats the
HRES/GFS disagreement as correlated noisy evidence about ensemble-center bias.

Run:
    python3 july_2026_probability_model.py
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass

import numpy as np
from scipy.stats import norm, t


@dataclass(frozen=True)
class Inputs:
    # Supplied observations through July 11.
    observed_days: int = 11
    observed_sum_era5: float = 7.132
    month_days: int = 31

    # Supplied ERA5 -> NOAA July regression, 1990-2025.
    noaa_intercept: float = 0.566
    noaa_slope: float = 0.892
    translation_sigma_noaa: float = 0.036

    # Supplied first-26-days -> full-month ERA5 regression error.
    completion_sigma_era5: float = 0.024
    regression_df: int = 34

    # Supplied ordered-member anchors: (rank, full-July ERA5 central forecast).
    coolest_era5: float = 0.510
    median_era5: float = 0.586
    p95_era5: float = 0.633
    hottest_era5: float = 0.691
    ensemble_members: int = 51

    # Supplied difference between ENS center and both deterministic forecasts.
    deterministic_gap_era5: float = -0.090

    # Default hierarchical evidence model. These are sensitivity assumptions,
    # not measured hindcast parameters.
    ensemble_center_prior_sigma_era5: float = 0.025
    deterministic_path_sigma_era5: float = 0.060
    deterministic_correlation: float = 0.50

    simulations: int = 2_000_000
    seed: int = 20260714


def threshold_from_printed(printed: float) -> float:
    """Lower latent value that rounds to `printed` at two decimals."""
    return printed - 0.005


def required_era5(inp: Inputs, printed_threshold: float) -> float:
    latent_noaa = threshold_from_printed(printed_threshold)
    return (latent_noaa - inp.noaa_intercept) / inp.noaa_slope


def required_remaining_mean(inp: Inputs, printed_threshold: float) -> float:
    needed = required_era5(inp, printed_threshold)
    remaining = inp.month_days - inp.observed_days
    return (needed * inp.month_days - inp.observed_sum_era5) / remaining


def piecewise_members(inp: Inputs) -> np.ndarray:
    ranks = np.arange(1, inp.ensemble_members + 1)
    anchor_ranks = np.array([1, 26, 49, 51])
    anchor_values = np.array(
        [inp.coolest_era5, inp.median_era5, inp.p95_era5, inp.hottest_era5]
    )
    return np.interp(ranks, anchor_ranks, anchor_values)


def normal_bulk_members(inp: Inputs) -> np.ndarray:
    """Normal 50-member bulk matched to median/p95 plus hottest outlier."""
    bulk_n = inp.ensemble_members - 1
    bulk_sigma = (inp.p95_era5 - inp.median_era5) / norm.ppf(0.95)
    quantiles = (np.arange(bulk_n) + 0.5) / bulk_n
    bulk = inp.median_era5 + bulk_sigma * norm.ppf(quantiles)
    bulk = np.clip(bulk, inp.coolest_era5, inp.p95_era5)
    return np.sort(np.append(bulk, inp.hottest_era5))


def posterior_center_shift(
    gap: float, prior_sigma: float, path_sigma: float, correlation: float
) -> tuple[float, float]:
    """Posterior ERA5 shift after two equally low correlated deterministic paths."""
    mean_path_variance = path_sigma**2 * (1.0 + correlation) / 2.0
    prior_variance = prior_sigma**2
    posterior_mean = gap * prior_variance / (prior_variance + mean_path_variance)
    posterior_variance = 1.0 / (
        1.0 / prior_variance + 1.0 / mean_path_variance
    )
    return posterior_mean, math.sqrt(posterior_variance)


def simulate(
    inp: Inputs,
    printed_threshold: float,
    *,
    prior_sigma: float | None = None,
    path_sigma: float | None = None,
    correlation: float | None = None,
    apply_deterministic_evidence: bool = True,
    seed_offset: int = 0,
) -> dict[str, float | list[float]]:
    rng = np.random.default_rng(inp.seed + seed_offset)
    n = inp.simulations

    # Missing raw members are a source of uncertainty. Give equal probability
    # to two reconstructions that exactly use the reported distribution anchors.
    piecewise = piecewise_members(inp)
    normal_bulk = normal_bulk_members(inp)
    family = rng.integers(0, 2, n)
    member_index = rng.integers(0, inp.ensemble_members, n)
    era5_member = np.where(
        family == 0, piecewise[member_index], normal_bulk[member_index]
    )
    noaa_center = inp.noaa_intercept + inp.noaa_slope * era5_member

    # Standardize Student-t draws so the supplied sigma values remain SDs.
    t_sd = math.sqrt(inp.regression_df / (inp.regression_df - 2))
    completion_error = (
        t.rvs(inp.regression_df, size=n, random_state=rng)
        / t_sd
        * inp.completion_sigma_era5
        * inp.noaa_slope
    )
    translation_error = (
        t.rvs(inp.regression_df, size=n, random_state=rng)
        / t_sd
        * inp.translation_sigma_noaa
    )

    posterior_mean = 0.0
    posterior_sigma = 0.0
    center_shift = 0.0
    if apply_deterministic_evidence:
        prior_sigma = prior_sigma or inp.ensemble_center_prior_sigma_era5
        path_sigma = path_sigma or inp.deterministic_path_sigma_era5
        correlation = (
            inp.deterministic_correlation if correlation is None else correlation
        )
        posterior_mean, posterior_sigma = posterior_center_shift(
            inp.deterministic_gap_era5, prior_sigma, path_sigma, correlation
        )
        center_shift = (
            rng.normal(posterior_mean, posterior_sigma, n) * inp.noaa_slope
        )

    simulated_noaa = (
        noaa_center + completion_error + translation_error + center_shift
    )
    latent_threshold = threshold_from_printed(printed_threshold)
    quantiles = np.quantile(simulated_noaa, [0.01, 0.05, 0.50, 0.95, 0.99])
    return {
        "printed_threshold": printed_threshold,
        "latent_threshold": latent_threshold,
        "probability": float(np.mean(simulated_noaa >= latent_threshold)),
        "predictive_quantiles_noaa": [float(x) for x in quantiles],
        "posterior_center_shift_era5": posterior_mean,
        "posterior_center_sigma_era5": posterior_sigma,
    }


def sensitivity_grid(inp: Inputs, printed_threshold: float) -> list[dict[str, float]]:
    rows: list[dict[str, float]] = []
    counter = 1
    for prior_sigma in (0.015, 0.025, 0.040):
        for path_sigma, correlation in ((0.040, 0.30), (0.060, 0.50), (0.080, 0.80)):
            result = simulate(
                inp,
                printed_threshold,
                prior_sigma=prior_sigma,
                path_sigma=path_sigma,
                correlation=correlation,
                seed_offset=counter,
            )
            counter += 1
            rows.append(
                {
                    "prior_sigma_era5": prior_sigma,
                    "path_sigma_era5": path_sigma,
                    "correlation": correlation,
                    "probability": float(result["probability"]),
                }
            )
    return rows


def main() -> None:
    inp = Inputs()
    primary_threshold = 1.19
    legacy_threshold = 1.21
    primary_grid = sensitivity_grid(inp, primary_threshold)
    output = {
        "inputs": asdict(inp),
        "observed_mean_era5": inp.observed_sum_era5 / inp.observed_days,
        "required_era5_for_1_19": required_era5(inp, primary_threshold),
        "required_remaining_mean_for_1_19": required_remaining_mean(
            inp, primary_threshold
        ),
        "ensemble_only_1_19": simulate(
            inp, primary_threshold, apply_deterministic_evidence=False
        ),
        "hierarchical_default_1_19": simulate(inp, primary_threshold),
        "hierarchical_default_1_21": simulate(inp, legacy_threshold),
        "sensitivity_1_19": primary_grid,
        "sensitivity_probability_min": min(row["probability"] for row in primary_grid),
        "sensitivity_probability_max": max(row["probability"] for row in primary_grid),
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

