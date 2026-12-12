"""Kinematic controls for interpreting one FIFO as two spatial memories."""

from math import erf, sqrt

import numpy as np
import pytest

from emergenz_knoten.kernels import double_gaussian_gradient
from emergenz_knoten.rotating_wave_stability import (
    finite_memory_weights,
    native_fifo_step,
)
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


@pytest.mark.parametrize("head_in_a", [False, True])
def test_frozen_l3_gain_cannot_carry_an_independent_rigid_shift_at_a_crossing(
    head_in_a,
):
    params = dict(
        alpha=0.005,
        memory_mass=1.0,
        eta=0.075,
        sigma_rep=1.0,
        sigma_att=3.0,
        amplitude_rep=1.0,
        amplitude_att=3.5,
    )
    horizon = 2400
    in_a = (np.arange(horizon) % 2 == 0) == head_in_a
    history = in_a[:, None] * np.array([0.24, 0.11])
    shift = np.array([0.013, -0.009])
    baseline = native_fifo_step(history, **params)[0]
    moved = native_fifo_step(history + in_a[:, None] * shift, **params)[0]
    change = moved - baseline
    wanted = shift if not head_in_a else np.zeros(2)
    inherited = shift if head_in_a else np.zeros(2)
    changed_lags = in_a != head_in_a
    weights = finite_memory_weights(
        alpha=params["alpha"], horizon=horizon, memory_mass=params["memory_mass"]
    )
    max_gain = params["eta"] * (1 + 3.5 / 9)
    assert max_gain == pytest.approx(5 / 48)
    permitted = max_gain * np.linalg.norm(shift)
    assert np.linalg.norm(change - inherited) <= permitted * weights[changed_lags].sum()
    assert np.linalg.norm(change - wanted) >= (1 - 5 / 48) * np.linalg.norm(shift)


def test_native_two_site_cycle_is_not_an_independently_shiftable_family():
    # This strong-gain comparison is not the L3 candidate or a fitted orbit.
    params = dict(
        alpha=0.5,
        memory_mass=1.0,
        eta=6.0,
        sigma_rep=1.0,
        sigma_att=1.0,
        amplitude_rep=0.0,
        amplitude_att=1.0,
    )
    separation = np.sqrt(2 * np.log(1.5))
    history = np.array([[0, 0], [separation, 0]])
    np.testing.assert_allclose(
        native_fifo_step(history, **params), history[::-1], atol=2e-15, rtol=0
    )
    np.testing.assert_allclose(
        native_fifo_step(history[::-1], **params), history, atol=2e-15, rtol=0
    )
    relocated = history + [0.3, -0.4]
    np.testing.assert_allclose(
        native_fifo_step(relocated, **params), relocated[::-1], atol=2e-15, rtol=0
    )
    moved = history + [[0, 0], [0.03, 0]]
    assert not np.allclose(native_fifo_step(moved, **params), moved[::-1])


def test_local_marks_wait_for_arrival_but_the_global_gradient_does_not():
    weights = finite_memory_weights(alpha=0.1, horizon=5, memory_mass=1.0)
    old = FiniteMemoryState([0], [[0], [2], [0], [2], [0]], weights)
    left, right = _after_write(old, -0.1), _after_write(old, 0.1)

    def local_records(state):
        return [
            (age, position)
            for age, (position,) in enumerate(state.memory)
            if 1.9 < position < 2.1
        ]

    assert local_records(left) == local_records(right) == [(2, 2), (4, 2)]

    def field(state, source_weights=weights):
        return double_gaussian_gradient(
            np.array([2.0]),
            state.memory,
            source_weights,
            sigma_rep=1.0,
            sigma_att=1.0,
            amplitude_rep=0.0,
            amplitude_att=1.0,
        )

    just_fresh = weights * (np.arange(weights.size) == 0)
    difference = field(left) - field(right)
    assert abs(difference.item()) > 1e-3
    np.testing.assert_allclose(difference, field(left, just_fresh) - field(right, just_fresh))

    left, right = _after_write(left, 0.5), _after_write(right, 0.6)
    assert local_records(left) == local_records(right) == [(3, 2)]
    left, right = _after_write(left, 2.0), _after_write(right, 1.8)
    assert local_records(left) == [(0, 2), (4, 2)]
    assert local_records(right) == [(4, 2)]


@pytest.mark.parametrize("eta", [0.0, 0.075])
def test_arrival_transmits_an_initial_choice_even_without_memory_force(eta):
    a_left = np.array([[-0.1, 0], [0.6, 0], [0, 0], [0.6, 0]])
    a_right = a_left.copy()
    a_right[0, 0] = 0.1
    states = (a_left, a_right)
    if eta:
        means = [
            native_fifo_step(
                history,
                alpha=0.005,
                memory_mass=1.0,
                eta=eta,
                sigma_rep=1.0,
                sigma_att=3.0,
                amplitude_rep=1.0,
                amplitude_att=3.5,
            )[0]
            for history in states
        ]
    else:
        means = [history[0] for history in states]
    np.testing.assert_array_equal(np.array(means)[:, 1], 0)
    lo, hi, epsilon = 0.55, 0.65, 0.16
    assert means[1][0] < lo
    assert means[1][0] - means[0][0] >= (1 - 5 / 48) * 0.2

    def arrival_probability(mean):
        scale = sqrt(2) * epsilon
        return (erf((hi - mean) / scale) - erf((lo - mean) / scale)) / 2

    p_left, p_right = (arrival_probability(mean[0]) for mean in means)
    assert 0 < p_left < p_right
