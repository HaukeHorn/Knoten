"""Deterministic controls for the fixed-box slow-memory limit."""

import numpy as np
import pytest


@pytest.mark.parametrize(("wave", "amplitude"), [(1, -1.0), (2, 0.6)])
def test_frozen_discrete_head_has_the_predicted_stationary_fourier_response(wave, amplitude):
    # On a circle, K = amplitude * cos(wave * x) isolates one Fourier mode.
    n = 48
    eta, epsilon = 0.4, 0.35
    grid = 2 * np.pi * np.arange(n) / n
    mode = np.cos(wave * grid)
    background = np.full((n, n), 1 / n)
    perturbation = 1e-4

    def stationary_mode(perturbation):
        mean = grid + (eta * amplitude * wave * perturbation / 2) * np.sin(wave * grid)
        delta = grid[None, :] - mean[:, None]
        wrapped = delta[..., None] + 2 * np.pi * np.arange(-2, 3)
        transition = np.exp(-0.5 * (wrapped / epsilon) ** 2).sum(axis=-1)
        transition /= transition.sum(axis=1, keepdims=True)
        stationary = np.linalg.solve(np.eye(n) - transition.T + background, background[0])
        return 2 * (stationary @ mode)

    observed = (stationary_mode(perturbation) - stationary_mode(-perturbation)) / (
        2 * perturbation
    )
    exponent = epsilon**2 * wave**2 / 2
    expected = -eta * wave**2 * (amplitude / 2) / np.expm1(exponent)
    instantaneous_diffusion = -eta * wave**2 * (amplitude / 2) / exponent
    assert observed == pytest.approx(expected, rel=1e-6)
    assert abs(observed) < abs(instantaneous_diffusion)


@pytest.mark.parametrize("b", [0.2, 0.7, 1.0, 2.0])
def test_growing_box_retains_a_finite_mode_even_without_force(b):
    # Exact expected mode of the deposition sum when epsilon^2 k^2 / 2 = b * alpha.
    n = 2000
    alpha = 1 / n
    t = n * alpha
    q = 1 - alpha
    j = np.arange(1, n + 1)
    observed = q**n + alpha * np.dot(q ** (n - j), np.exp(-b * alpha * j))
    correction = t * np.exp(-t) if b == 1 else (np.exp(-b * t) - np.exp(-t)) / (1 - b)
    fast_mixing = np.exp(-t)
    assert observed == pytest.approx(fast_mixing + correction, abs=3e-4)
    assert observed > fast_mixing + 0.2


def test_critical_integrated_impulse_uses_the_physical_volume_and_discrete_noise():
    b = 0.8**2 / 2
    widths = np.array([1.0, 3.0])
    amplitudes = np.array([1.0, -3.5])
    masses = (2 * np.pi) ** 1.5 * amplitudes * widths**3
    kappa = -masses.sum()
    diffusion = -np.dot(masses, widths**2 / 2) / kappa + b / 2
    subcritical = []
    for box in (240.0, 480.0):
        x = np.arange(2048) * (box / 2048) - box / 2
        image_distances = x[:, None, None] + box * np.array([-1, 0, 1])[None, :, None]
        # The two transverse periodized Gaussian integrals are exact.
        axial_kernel = np.exp(-0.5 * (image_distances / widths) ** 2).sum(axis=1)
        axial_kernel = axial_kernel @ (2 * np.pi * amplitudes * widths**2)
        k = 2 * np.pi / box
        coefficient = np.mean(axial_kernel * np.cos(k * x)) / box**2
        initial_potential = (b * box**3 / kappa) * coefficient
        response = -k**2 * initial_potential / np.expm1(b * k**2)
        decay = 1 - response
        assert decay / k**2 == pytest.approx(diffusion, rel=2e-3)
        assert k**2 * initial_potential / decay == pytest.approx(-b / diffusion, rel=2e-3)
        subcritical.append(k**2 * (initial_potential / 2) / (1 - response / 2))
    assert subcritical[1] / subcritical[0] == pytest.approx(0.25, rel=5e-3)
