"""Algebraic controls for the saddle exit and the empty-to-filled handoff."""

import numpy as np
import pytest

from emergenz_knoten.rotating_wave_stability import finite_memory_weights


@pytest.mark.parametrize("alpha", [2e-3, 1e-4])
def test_log_exit_observable_grows_even_at_zero_unstable_amplitude(alpha):
    kappa, drift, noise = 8.0, 0.7, 0.7
    scale = np.sqrt(kappa * alpha)
    position = np.r_[np.linspace(-0.2, 0.2, 181), scale * np.array([-1, -0.5, 0, 0.5, 1])]
    old = kappa * alpha + position**2
    for remainder in (-alpha**2, alpha**2):
        mean = (1 + alpha * drift) * position + remainder
        new = kappa * alpha + (mean[:, None] + alpha * noise * np.array([-1, 1])) ** 2
        expected = np.log(new / old[:, None]).mean(axis=1)
        assert expected.min() >= 0.02 * alpha


def test_gaussian_minorization_preserves_nonzero_variance_in_odd_mode():
    n = 64
    x = 2 * np.pi * np.arange(n) / n
    shifted = x + 0.2 * np.sin(2 * x)
    distance = x[None, :] - shifted[:, None]
    periodic = distance[..., None] + 2 * np.pi * np.arange(-3, 4)
    transition = np.exp(-0.5 * (periodic / 1.17) ** 2).sum(axis=-1)
    transition /= transition.sum(axis=1, keepdims=True)
    beta = n * transition.min()
    test = np.sin(x) + 0.3 * np.sin(3 * x)
    poisson = np.linalg.solve(np.eye(n) - transition + np.ones((n, n)) / n, test)
    variance = transition @ (poisson**2) - (transition @ poisson) ** 2
    assert 0 < beta < 1
    assert (variance >= beta * np.var(poisson)).all()
    assert variance.min() > 0


def test_normalized_raw_fifo_has_only_the_stated_mass_corrections_at_fill():
    alpha, horizon = 0.07, 41
    q = 1 - alpha
    writes = np.exp(1j * np.arange(horizon + 2) * 0.17)

    def normalized(n):
        used = min(n, horizon)
        weights = finite_memory_weights(alpha=alpha, horizon=used, memory_mass=1.0)
        return weights @ writes[n - used : n][::-1] / weights.sum()

    for n in (horizon - 1, horizon, horizon + 1):
        result = normalized(n + 1)
        baseline = q * normalized(n) + alpha * writes[n]
        if n < horizon:
            correction = (
                alpha * q ** (n + 1) / (1 - q ** (n + 1)) * (writes[n] - normalized(n))
            )
        else:
            correction = alpha * q**horizon / (1 - q**horizon) * (
                writes[n] - writes[n - horizon]
            )
        assert result - baseline == pytest.approx(correction, abs=1e-15)
