#!/usr/bin/env python3
"""Compare the primary monthly position-phase result with noise and calendar controls."""

import itertools
import json
from pathlib import Path

import numpy as np
from scipy.signal import lfilter
from scipy.stats import f


def fit(design, values):
    coefficients = np.linalg.lstsq(design, values, rcond=None)[0]
    residuals = values - design @ coefficients
    return coefficients, residuals


def main():
    output = Path(__file__).resolve().parents[2] / "results" / "outputs"
    source = "step_2_5_orbital_coupling_all_stations_multi_gnss.json"
    data = json.loads((output / source).read_text())
    series = data["results"]["pos_jitter"]["phase_alignment"]["monthly_anisotropy"]
    rows = [series[key] for key in sorted(series)]
    values = np.array([row["ratio"] for row in rows])
    velocity = np.array([row["velocity"] for row in rows])
    n = len(rows)
    if [(row["year"], row["month"]) for row in rows] != list(
        itertools.product(range(2022, 2025), range(1, 13))
    ) or not np.isfinite([values, velocity]).all():
        raise ValueError("Expected 36 complete monthly observations for 2022–2024")

    standardized_velocity = (velocity - velocity.mean()) / np.linalg.norm(
        velocity - velocity.mean()
    )

    def correlations(samples):
        centered = samples - samples.mean(axis=-1, keepdims=True)
        return np.sum(centered * standardized_velocity, axis=-1) / np.linalg.norm(centered, axis=-1)

    observed = float(correlations(values))
    orbital = np.column_stack((np.ones(n), velocity))
    _, orbital_residual = fit(orbital, values)
    phi = float(np.corrcoef(orbital_residual[:-1], orbital_residual[1:])[0, 1])
    count = 100_000
    seed = 20261214
    innovations = np.random.default_rng(seed).standard_normal((count, n + 100))
    ar1_samples = lfilter([1], [1, -phi], innovations, axis=1)[:, 100:]

    def exceedances(samples):
        sample_r = correlations(samples)
        if not np.isfinite(sample_r).all():
            raise ValueError("Control produced a non-finite correlation")
        return int(np.sum(np.abs(sample_r) >= abs(observed) - 1e-12))

    ar1_exceed = exceedances(ar1_samples)
    whole_exceed = exceedances(np.array([np.roll(values, shift) for shift in range(n)]))
    annual = values.reshape(3, 12)
    yearwise = np.array([
        np.concatenate([np.roll(row, shift) for row, shift in zip(annual, shifts)])
        for shifts in itertools.product(range(12), repeat=3)
    ])
    year_exceed = exceedances(yearwise)

    phase = 2 * np.pi * np.arange(n) / 12
    calendar = np.column_stack((np.ones(n), np.sin(phase), np.cos(phase)))
    _, calendar_residual = fit(calendar, values)
    _, combined_residual = fit(np.column_stack((calendar, velocity)), values)
    rss_orbital = float(orbital_residual @ orbital_residual)
    rss_calendar = float(calendar_residual @ calendar_residual)
    rss_combined = float(combined_residual @ combined_residual)
    result = {
        "source": source,
        "channel": "ALL_STATIONS Multi-GNSS position jitter / phase alignment",
        "pearson_r": observed,
        "tail": "absolute correlation (two-sided)",
        "fixed_predictor_residual_ar1": {
            "residual_lag_one_r": phi, "seed": seed, "draws": count,
            "burn_in_months": 100, "exceedances": ar1_exceed,
            "p_plus_one": (ar1_exceed + 1) / (count + 1),
        },
        "whole_record_circular_shifts": {"exceedances": whole_exceed, "p": whole_exceed / n},
        "independent_year_rotations": {
            "exceedances": year_exceed, "p": year_exceed / len(yearwise),
        },
        "annual_harmonic_comparison": {
            "delta_aic_orbital_minus_annual": n * np.log(rss_orbital / rss_calendar) - 2,
            "nominal_nested_f_p_for_orbital_after_annual": f.sf(
                (rss_calendar - rss_combined) / (rss_combined / (n - 4)), 1, n - 4
            ),
        },

    }
    path = output / "step_2_15_orbital_calendar_controls.json"
    path.write_text(json.dumps(result, indent=2) + "\n")
    print(path)


if __name__ == "__main__":
    main()
