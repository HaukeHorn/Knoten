"""Fixed controls for a two-port Gaussian influence reference."""

import numpy as np
import pytest

from experiments.current.reference.fifo_gaussian_influence import (
    influence_matrix,
    vacuum_displacement_matrix,
)


_BRANCHES = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])


def _density(theta, exponent):
    a, b = _BRANCHES.T
    phase = theta * np.subtract.outer(a * b, a * b)
    decay = exponent * (np.subtract.outer(a, a) ** 2 + np.subtract.outer(b, b) ** 2)
    return np.exp(1j * phase - decay) / 4


def test_synchronous_branches_reduce_the_full_influence_to_one_joint_phase():
    q, gain = 0.5, 0.8
    envelope = np.array([0.3, 0.5, -0.15, 0.4, 0.2])
    n = envelope.size
    lags = np.arange(1, n)
    weights = gain * (1 - q) * q ** (lags - 1)
    causal = sum(w * np.eye(n, k=-j) for j, w in zip(lags, weights, strict=True))
    response = np.kron(causal, [[0, 1], [1, 0]])
    noise = gain / (1 + q) * np.eye(2 * n)
    histories = (envelope[None, :, None] * _BRANCHES[:, None, :]).reshape(4, -1)
    expected = _density(
        envelope @ causal @ envelope,
        gain / (2 * (1 + q)) * np.dot(envelope, envelope),
    )
    np.testing.assert_allclose(influence_matrix(histories, response, noise) / 4, expected)
    np.testing.assert_allclose(
        vacuum_displacement_matrix(histories, response, noise) / 4, expected
    )


@pytest.mark.parametrize(
    ("q", "duration", "theta", "entangled"),
    [(0.0, 32, 0.2, False), (0.5, 32, 0.2, True),
     (0.5, 32, np.pi, False), (0.9, 256, np.pi, True)],
)
def test_fixed_plateaus_check_both_sides_of_the_entanglement_criterion(
    q, duration, theta, entangled,
):
    accumulated = duration - (1 - q**duration) / (1 - q)
    exponent = theta * duration / (2 * (1 + q) * accumulated)
    rho = _density(theta, exponent)
    partial = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    visibility = np.exp(-exponent)
    odd_minimum = (1 - visibility**2 - 2 * visibility * abs(np.sin(theta / 2))) / 4
    assert np.linalg.eigvalsh(partial).min() == pytest.approx(odd_minimum, abs=1e-14)
    assert (odd_minimum < 0) == entangled
