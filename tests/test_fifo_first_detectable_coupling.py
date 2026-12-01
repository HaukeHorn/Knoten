"""Algebraic controls for the detectable FIFO path scale."""

import numpy as np
import pytest

from emergenz_knoten.rotating_wave_stability import native_fifo_step


@pytest.mark.parametrize("horizon", [2, 5])
def test_native_conditional_gaussian_likelihood_has_the_stated_score(horizon):
    alpha, beta, mass, epsilon = 0.12, 0.3, 1.4, 0.45
    eta = beta / np.sqrt(alpha)
    theta = beta * mass / epsilon
    width = 0.8
    path = np.array([[0, 0], [0.2, 0.1], [0.5, 0.1], [0.3, -0.5], [0.8, 0.2]])
    exact, score, bracket = 0.0, 0.0, 0.0
    for n, (head, next_point) in enumerate(zip(path[:-1], path[1:], strict=True)):
        history = path[max(1, n - horizon + 1) : n + 1][::-1]
        mean = (
            native_fifo_step(
                history,
                alpha=alpha,
                memory_mass=mass,
                eta=eta,
                sigma_rep=1.0,
                sigma_att=width,
                amplitude_rep=0.0,
                amplitude_att=1.0,
            )[0]
            if history.size
            else head
        )
        free_residual = (next_point - head) / epsilon
        native_residual = (next_point - mean) / epsilon
        exact += (free_residual @ free_residual - native_residual @ native_residual) / 2
        gaps = head - history[1:]
        squared = np.sum(gaps**2, axis=1)
        age = np.arange(1, len(history))
        factor = (1 - alpha) ** age * np.exp(-squared / (2 * width**2)) / width**2
        force = factor @ gaps
        score += np.sqrt(alpha) * (force @ free_residual)
        bracket += alpha * (force @ force)

    assert bracket > 0
    assert exact == pytest.approx(-theta * score - theta**2 * bracket / 2, abs=1e-14)


@pytest.mark.parametrize(("i", "j", "dim"), [(1, 1, 3), (2, 5, 3), (1, 4, 4)])
def test_mixed_gaussian_force_moment_matches_the_covariance_determinant(i, j, dim):
    epsilon, a, b = 0.35, 0.8, 1.3
    amplitude = -0.77
    nodes, weights = np.polynomial.hermite.hermgauss(30)
    x = epsilon * np.sqrt(2 * i) * nodes[:, None]
    y = x + epsilon * np.sqrt(2 * (j - i)) * nodes[None, :]
    tilted = np.outer(weights, weights) / np.pi * np.exp(-(x**2 / a**2 + y**2 / b**2) / 2)
    numeric = amplitude * dim * np.sum(tilted * x * y) * tilted.sum() ** (dim - 1)

    cov = epsilon**2 * np.array([[i, i], [i, j]])
    determinant = np.linalg.det(np.eye(2) + cov @ np.diag([a**-2, b**-2]))
    predicted = amplitude * dim * epsilon**2 * i / determinant ** (dim / 2 + 1)
    assert numeric / (a**2 * b**2) == pytest.approx(predicted / (a**2 * b**2), rel=1e-10)
