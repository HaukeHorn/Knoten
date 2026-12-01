"""Kinematic controls for interpreting one FIFO as two spatial memories."""

import numpy as np
import pytest

from emergenz_knoten.state import FiniteMemoryState


def _local_weights(state):
    a = state.memory[:, 0] == 0
    b = state.memory[:, 0] == 2
    return state.weights @ np.stack((a, b)).T


def _after_write(state, position):
    head = np.array([position])
    return FiniteMemoryState(head, np.vstack((head, state.memory[:-1])), state.weights)


def test_fresh_local_deposition_is_anticorrelated_without_a_cross_force():
    state = FiniteMemoryState([0], [[0], [1], [2], [0]], [0.4, 0.3, 0.2, 0.1])
    # Value 1 lies outside both regions, so its update is pure local aging.
    aged = _local_weights(_after_write(state, 1))
    fresh = np.array(
        [_local_weights(_after_write(state, head)) - aged for head in (0, 1, 2)]
    )
    probabilities = np.array([0.3, 0.5, 0.2])
    np.testing.assert_allclose(fresh, [[0.4, 0], [0, 0], [0, 0.4]], atol=2e-16)
    a, b = fresh.T
    mean_a, mean_b = probabilities @ a, probabilities @ b
    covariance = probabilities @ (a * b) - mean_a * mean_b
    assert covariance == pytest.approx(-0.0096)
    # The covariance is even full rank, despite the impossible joint write.
    centered = fresh - [mean_a, mean_b]
    assert np.linalg.det(centered.T @ (probabilities[:, None] * centered)) > 0


@pytest.mark.parametrize("horizon,kept", [(3, False), (4, True)])
def test_unit_speed_writes_sharply_separate_erasure_from_time_sharing(horizon, kept):
    path = np.tile([0, 1, 2, 1], 4)
    assert np.max(np.abs(np.diff(path))) == 1
    windows = np.lib.stride_tricks.sliding_window_view(path, horizon)
    fractions = np.array([np.any(windows == site, axis=1) for site in (0, 2)])
    assert bool(np.all(fractions)) is kept
    if not kept:
        np.testing.assert_array_equal(windows[1], [1, 2, 1])


@pytest.mark.parametrize("horizon", [3, 4, 7])
def test_geometric_tail_and_exact_flush_follow_from_the_native_age_shift(horizon):
    q = 0.7
    weights = (1 - q) * q ** np.arange(horizon)
    # Start with all slots in A; a trip to B and back has a gap of three writes.
    state = FiniteMemoryState([0], np.zeros((horizon, 1)), weights)
    for head in (1, 2, 1):
        state = _after_write(state, head)
    a, b = _local_weights(state)
    assert a == pytest.approx(weights[3:].sum(), abs=1e-16)
    assert b == pytest.approx(weights[1], abs=1e-16)
    assert a < q**3
    assert (a == 0) == (horizon == 3)
