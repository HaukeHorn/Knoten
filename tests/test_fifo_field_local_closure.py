"""Controls for the spatial field readout of the scalar FIFO rule."""

import numpy as np
import pytest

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
