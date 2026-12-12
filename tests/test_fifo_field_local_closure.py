"""Controls for the spatial field readout of the scalar FIFO rule."""

import numpy as np
import pytest

from emergenz_knoten.core import update_history
from emergenz_knoten.rotating_wave_stability import (
    finite_memory_weights,
    native_fifo_step,
)


def _potential_jet_at_origin(history, weights):
    """Value, gradient and Hessian for the negative unit-width Gaussian."""
    relative = -history
    scaled = weights * np.exp(-0.5 * np.sum(relative**2, axis=1))
    return (
        -scaled.sum(),
        scaled @ relative,
        scaled.sum() * np.eye(relative.shape[1])
        - np.einsum("i,ij,ik->jk", scaled, relative, relative),
    )


@pytest.mark.parametrize("epsilon", [0.0, 0.2])
def test_identical_local_field_jets_can_have_different_next_means(epsilon):
    # This ratio cancels the odd derivative of the ages 1 and 2 at the probe.
    q = 2 * np.exp(-1.5)
    weights = finite_memory_weights(alpha=1 - q, horizon=4, memory_mass=1.0)
    first = np.array([[2.5, 0], [2, 0], [-1, 0], [0, 0]])
    second = first.copy()
    second[1:3] *= -1
    histories = (first, second)
    local = [h[np.linalg.norm(h, axis=1) < 0.5] for h in histories]
    np.testing.assert_array_equal(local[0], local[1])
    np.testing.assert_array_equal(first[[0, -1]], second[[0, -1]])
    first_jet, second_jet = (_potential_jet_at_origin(h, weights) for h in histories)
    for lhs, rhs in zip(first_jet, second_jet, strict=True):
        np.testing.assert_allclose(lhs, rhs, rtol=0, atol=2e-16)

    next_histories = [
        native_fifo_step(
            h,
            alpha=1 - q,
            memory_mass=1.0,
            eta=0.25,
            sigma_rep=1.0,
            sigma_att=1.0,
            amplitude_rep=0.0,
            amplitude_att=1.0,
        )
        for h in histories
    ]
    variance = 1 + epsilon**2
    next_values = []
    for old_jet, new in zip((first_jet, second_jet), next_histories, strict=True):
        new_mean = new[0]
        gaussian_mean = -np.exp(-np.dot(new_mean, new_mean) / (2 * variance)) / variance
        # Both arms have the same age-out mark at the origin.
        predicted = q * old_jet[0] + q * weights[-1] + weights[0] * gaussian_mean
        next_values.append(predicted)
        if epsilon == 0:
            actual = _potential_jet_at_origin(new, weights)[0]
            assert actual == pytest.approx(predicted, rel=0, abs=1e-16)

    assert abs(next_values[0] - next_values[1]) > 1e-4


def test_buffered_field_protocol_separates_passive_marks_and_gaussian_tails():
    q, radius, horizon = 0.6, 2.0, 5
    weights = finite_memory_weights(alpha=1 - q, horizon=horizon, memory_mass=1.0)
    original = np.array([[3.0, 0.0], [1.0, 0.0], [3.0, 0.0], [4.0, 0.0], [0.0, 0.0]])
    probes = np.array([[-0.5, 0.0], [0.0, 0.0], [0.5, 0.0]])

    def distances(points):
        return np.linalg.norm(probes[:, None, :] - points[None, :, :], axis=2)

    def field(points, masses):
        return -np.exp(-0.5 * distances(points) ** 2) @ masses

    original_inside = distances(original).min(axis=0) < radius
    first = original.copy()
    second = original.copy()
    second[~original_inside] *= -2

    for step in range(horizon + 1):
        keep = original_inside & (np.arange(horizon) + step < horizon)
        passive = field(original[keep], q**step * weights[keep])
        values = []
        for history in (first, second):
            inside = distances(history).min(axis=0) < radius
            np.testing.assert_array_equal(history[inside], original[keep])
            np.testing.assert_allclose(field(history[inside], weights[inside]), passive)
            full = field(history, weights)
            assert np.max(np.abs(full - passive)) <= np.exp(-0.5 * radius**2)
            values.append(full)
        assert np.any(values[0] != values[1])
        assert np.max(np.abs(values[0] - values[1])) <= 2 * np.exp(-0.5 * radius**2)
        update_history(first, np.array([3.5, 0.0]), horizon)
        update_history(second, np.array([-4.0, 0.0]), horizon)

    np.testing.assert_array_equal(passive, np.zeros(len(probes)))
