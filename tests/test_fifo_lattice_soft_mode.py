"""Fixed Brillouin-mode checks, not a trajectory of a lattice of writers."""

import numpy as np
import pytest
from scipy.linalg import expm


def _multipliers(weights, total, stiffness):
    coefficients = np.r_[1.0, -(total - stiffness) * weights]
    coefficients[1] += total - 1
    return np.roots(coefficients)


def test_stable_signed_cross_reads_have_a_real_soft_mode_at_finite_horizon():
    q, horizon = 0.6, 5
    ages = np.arange(horizon)
    weights = q**ages / (q**ages).sum()
    self_curvature, first, second = -0.1, 0.4, -0.08
    total = self_curvature + 2 * (first + second)
    mean_age = weights @ ages

    def stiffness(k):
        return 2 * first * (1 - np.cos(k)) + 2 * second * (1 - np.cos(2 * k))

    for k in (0.0, 0.02, np.pi):
        roots = _multipliers(weights, total, stiffness(k))
        assert np.all(np.abs(roots) < 1 + 1e-12)
    ell = stiffness(0.02)
    roots = _multipliers(weights, total, ell)
    soft = roots[np.argmin(np.abs(roots - 1))]
    assert soft.imag == pytest.approx(0, abs=1e-12)
    assert (1 - soft.real) / ell == pytest.approx(1 / (1 + total * mean_age), rel=5e-4)


def test_negative_spatial_stiffness_forces_an_unstable_real_multiplier():
    weights = np.array([4.0, 2.0, 1.0]) / 7
    first, second = 0.2, -0.4
    k = np.pi / 2
    ell = 2 * first * (1 - np.cos(k)) + 2 * second * (1 - np.cos(2 * k))
    roots = _multipliers(weights, 2 * (first + second), ell)
    assert np.any((roots.real > 1) & (np.abs(roots.imag) < 1e-12))


def test_critical_two_slot_fifo_amplifies_the_formal_wave():
    weights = np.array([0.6, 0.4])
    total, ell, cross = -1 / weights[1], 0.001, 0.4
    roots = _multipliers(weights, total, ell)
    assert np.prod(roots) == pytest.approx(1 + weights[1] * ell)
    assert np.all(np.abs(roots) > 1)
    isolated = _multipliers(weights, total - cross, 0)
    assert np.any(isolated > 1)


def test_joint_scaling_recovers_the_damped_wave_mode_on_a_fixed_time_window():
    q, d0, link, spacing = 0.6, 0.8, 0.7, 0.04
    alpha, h = 1 - q, spacing**2
    k = np.array([1.0, 0.5, -0.4])
    damping = d0 + 2 * len(k) * q * link
    retained = 1 - damping * h
    stiffness = 4 * link * spacing**2 * np.sum(np.sin(spacing * k / 2) ** 2)
    step = np.array([[1 - alpha * stiffness, h * retained],
                     [-alpha * stiffness / h, retained]])
    generator = np.array([[0, 1], [-alpha * link * (k @ k), -damping]])
    updates = round(1 / h)
    np.testing.assert_allclose(
        np.linalg.matrix_power(step, updates), expm(updates * h * generator), atol=0.002
    )
