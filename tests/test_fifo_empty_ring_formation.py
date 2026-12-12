"""Algebraic controls for formation from an initially empty ring trace."""

import numpy as np
import pytest

from emergenz_knoten.rotating_wave_stability import finite_memory_weights


def test_uniform_mass_can_be_removed_at_each_empty_start_write():
    alpha = 0.1
    q = 1 - alpha
    points = np.array([0.3, 0.1, 0.5, 1.2, 0.8, 2.0])
    modes = np.arange(4)
    m = np.array([1.0, 0, 0, 0])
    centered = np.zeros(modes.size, dtype=complex)
    for n, x in enumerate(points, start=1):
        centered = q * centered + alpha * (np.exp(-1j * modes * x) - m)
        weights = finite_memory_weights(alpha=alpha, horizon=n, memory_mass=1.0)
        raw = np.exp(-1j * modes[:, None] * points[:n][None, ::-1]) @ weights
        assert raw[0] == pytest.approx(1 - q**n)
        np.testing.assert_allclose(centered, raw - (1 - q**n) * m, atol=1e-15)


@pytest.mark.parametrize("p2", [0.0625, 0.5])
def test_weighted_seed_has_isotropic_covariance_with_the_stated_scale(p2):
    p4 = p2**4
    x = 2 * np.pi * np.arange(64) / 64
    c, s = np.cos(2 * x), np.sin(2 * x)
    variance = np.array(
        [
            (0.5 + 0.5 * p4 * np.cos(4 * x) - p2**2 * c**2).mean(),
            (0.5 - 0.5 * p4 * np.cos(4 * x) - p2**2 * s**2).mean(),
        ]
    ) / (1 - p2) ** 2
    covariance = (0.5 * p4 * np.sin(4 * x) - p2**2 * c * s).mean() / (1 - p2) ** 2
    one_step = (1 + p2) / (2 * (1 - p2))
    np.testing.assert_allclose(variance, one_step, atol=1e-14)
    assert covariance == pytest.approx(0, abs=1e-14)

    alpha, delta = 0.001, 0.2
    ell = 1 + alpha * delta
    n = 100_000
    weights_squared = ell ** (-2 * np.arange(1, n + 1, dtype=float))
    seed_variance = variance * alpha * weights_squared.sum()
    predicted = (1 + p2) / (4 * delta * (1 - p2))
    np.testing.assert_allclose(seed_variance, predicted, rtol=2e-4)


@pytest.mark.parametrize("alpha", [1e-4, 1e-6])
def test_linear_amplitude_crossing_has_the_predicted_logarithmic_center(alpha):
    delta, gamma, seed = 0.2, 0.25, 2.3
    threshold = alpha**gamma
    log_ell = np.log1p(alpha * delta)
    n = int(np.ceil(np.log(threshold / (np.sqrt(alpha) * seed)) / log_ell))
    assert np.sqrt(alpha) * seed * np.exp((n - 1) * log_ell) < threshold
    assert np.sqrt(alpha) * seed * np.exp(n * log_ell) >= threshold
    center = (0.5 - gamma) * np.log(1 / alpha) / delta
    assert alpha * n - center == pytest.approx(-np.log(seed) / delta, abs=2e-3)
