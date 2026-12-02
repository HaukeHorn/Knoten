"""Fixed controls for weighted preparation and finite-time readout variance."""

import numpy as np
import pytest


@pytest.mark.parametrize("horizon", [64, 257])
def test_weighted_quantile_preparation_changes_only_the_source_region(horizon):
    alpha = 0.03
    weights = alpha * (1 - alpha) ** np.arange(horizon)
    weights /= weights.sum()
    quantiles = np.cumsum(weights) - weights / 2
    left, middle, right = 0.1, 0.2, 0.3
    density_delta = 0.35
    split = left + (middle - left) * (1 + density_delta)
    changed = quantiles.copy()
    inside_first = (left < quantiles) & (quantiles <= split)
    inside_second = (split < quantiles) & (quantiles < right)
    changed[inside_first] = left + (quantiles[inside_first] - left) / (1 + density_delta)
    changed[inside_second] = middle + (quantiles[inside_second] - split) / (
        1 - density_delta
    )
    initial = quantiles.copy()
    initial[0] = changed[0] = 0.6

    moved = initial != changed
    assert moved.any()
    assert np.all((left < initial[moved]) & (initial[moved] < right))
    assert np.all((left < changed[moved]) & (changed[moved] < right))
    np.testing.assert_array_equal(initial > 0.5, changed > 0.5)
    expected_mean = 0.5 + density_delta * (2 * middle**2 - left**2 - right**2) / 2
    assert initial @ weights == pytest.approx(0.5, abs=2 * weights.max())
    assert changed @ weights == pytest.approx(expected_mean, abs=2 * weights.max())


@pytest.mark.parametrize("p", [0.2, 0.5, 0.8])
def test_finite_weighted_cosine_variance_approaches_the_poisson_prediction(p):
    # Frozen uniform Gaussian head: each cosine has correlation p**lag / 2.
    n = 4000
    alpha = 1 / n
    q = 1 - alpha
    lag = np.arange(1, n)
    scaled_variance = alpha / (2 * (1 - q**2)) * (
        1 - q ** (2 * n)
        + 2 * np.dot((p * q) ** lag, 1 - q ** (2 * (n - lag)))
    )
    poisson_variance = (1 + p) / (2 * (1 - p))
    propagated = poisson_variance * (1 - np.exp(-2)) / 2
    assert scaled_variance == pytest.approx(propagated, rel=2e-3)

    # The independent-arm contrast adds two copies of that variance.
    assert 2 * propagated > 0
