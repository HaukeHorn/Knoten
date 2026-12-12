"""Fixed controls for the Gaussian trace discrepancy."""

import numpy as np
import pytest

from emergenz_knoten.kernels import double_gaussian_gradient


_KERNELS = ((1.2, 0.9), (0.85, 1.4))


def _discrepancy(x, marks, weights, amplitude, width, variance=0.0):
    pairwise = marks[:, None, :] - marks[None, :, :]
    matrix = amplitude * np.exp(-np.sum(pairwise**2, axis=-1) / (2 * width**2))
    smoothed_width = width**2 + variance
    cross = amplitude * (width**2 / smoothed_width) ** (marks.shape[1] / 2)
    cross *= np.exp(-np.sum((x - marks) ** 2, axis=-1) / (2 * smoothed_width))
    return (amplitude - 2 * (cross @ weights) + weights @ matrix @ weights) / 2


def _trace_discrepancy(x, marks, weights, variance=0.0):
    return sum(_discrepancy(x, marks, weights, *k, variance) for k in _KERNELS)


def _fixture():
    return (
        np.array([0.3, -0.5]),
        np.array([[0.7, 0.4], [-0.5, 0.6], [0.2, -0.2]]),
        np.array([0.25, 0.3, 0.45]),
    )


def _native_gradient(x, marks, weights):
    (a, s), (b, t) = _KERNELS
    return double_gaussian_gradient(
        x,
        marks,
        weights,
        amplitude_rep=a,
        sigma_rep=s,
        amplitude_att=b,
        sigma_att=t,
    )


def test_head_and_write_balance_has_the_predicted_attraction_sign():
    x, marks, weights = _fixture()
    relative = x - marks
    p, r = (
        (a * np.exp(-np.sum(relative**2, axis=1) / (2 * s**2)) * weights / s**2)
        @ relative
        for a, s in _KERNELS
    )
    gain, dt = 0.2, 1e-6
    moved = x - dt * gain * _native_gradient(x, marks, weights)
    old = _trace_discrepancy(x, marks, weights)
    new = _trace_discrepancy(
        moved, np.vstack((marks, moved)), np.r_[(1 - dt) * weights, dt]
    )
    expected = -2 * old + gain * ((p @ p) - (r @ r))
    assert (new - old) / dt == pytest.approx(expected, rel=2e-6)


@pytest.mark.parametrize("epsilon", [0.0, 0.2])
def test_exact_discrete_write_and_noise_floor_bound(epsilon):
    x, marks, weights = _fixture()
    alpha, eta = 0.07, 0.015
    q = 1 - alpha
    rep, att = (amplitude / width**2 for amplitude, width in _KERNELS)
    factor = q**2 * (1 + 2 * eta * rep + 2 * eta**2 * (rep + att) * max(rep, att))
    mean = x - eta * _native_gradient(x, marks, weights)
    old = _trace_discrepancy(x, marks, weights)
    exact_mean = q**2 * _trace_discrepancy(mean, marks, weights, epsilon**2)
    assert factor < 1
    assert exact_mean <= factor * old + q**2 * epsilon**2 * marks.shape[1] * (rep + att) / 2
    if epsilon == 0:
        direct = _trace_discrepancy(
            mean, np.vstack((marks, mean)), np.r_[q * weights, alpha]
        )
        assert direct == pytest.approx(exact_mean, abs=1e-15)


@pytest.mark.parametrize("head", [[0, 0], [1, 0], [0, 5]])
def test_two_separated_masses_force_nonzero_discrepancy(head):
    marks, weights = np.array([[0, 0], [2, 0]]), np.array([0.4, 0.6])
    total = sum(amplitude for amplitude, _ in _KERNELS)
    half = sum(a * np.exp(-0.5 / s**2) for a, s in _KERNELS)
    lower_bound = 0.4**2 * (total - half) ** 2 / (2 * total)
    assert _trace_discrepancy(np.array(head), marks, weights) >= lower_bound > 0
