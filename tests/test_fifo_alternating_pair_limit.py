"""Fixed native two-write controls of the calibrated near-swap limit."""

import numpy as np
import pytest

from emergenz_knoten.rotating_wave_stability import finite_memory_weights, native_fifo_step


def _two_writes(a_position, b_position, h):
    history = np.sqrt(h) * np.array([a_position, b_position])
    for _ in range(2):
        history = native_fifo_step(
            history,
            alpha=0.5,
            memory_mass=1.0,
            eta=4 * (1 + h),
            sigma_rep=1.0,
            sigma_att=1.0,
            amplitude_rep=0.0,
            amplitude_att=1.0,
        )
    return history / np.sqrt(h)


def test_native_calibration_keeps_both_separate_slots_at_the_exact_distance():
    h = 1 / 64
    r = np.sqrt(2 * np.log1p(h) / h)
    initial = np.array([[0.5 + r, -0.5], [0.5, -0.5]])
    np.testing.assert_allclose(_two_writes(*initial, h), initial, rtol=0, atol=1e-14)


@pytest.mark.parametrize("h", [1 / 128, 1 / 256])
def test_separate_radial_preparation_changes_the_other_slot_not_just_the_schedule(h):
    base = np.array([np.sqrt(2), 0.0])
    receiver = np.array([0.0, 0.0])
    prepared = base + np.array([0.12, 0.0])
    control = _two_writes(base, receiver, h)
    both = _two_writes(prepared, receiver, h)
    calculated_drift = (both - np.array([prepared, receiver])) / h
    force = (1 - np.dot(prepared, prepared) / 2) * prepared
    np.testing.assert_allclose(calculated_drift, [force, -force], rtol=0.04, atol=1e-14)
    # A pure swap revisits B at receiver in both arms. The native returns differ.
    assert (both[1, 0] - control[1, 0]) / h > 0.25


@pytest.mark.parametrize("horizon", [3, 8])
def test_finite_separation_pair_keeps_its_neutral_modes_and_cross_response(horizon):
    alpha = 0.8
    eta = np.exp(0.5) / (alpha * (1 - alpha))
    weights = finite_memory_weights(alpha=alpha, horizon=horizon, memory_mass=1.0)
    radius = np.sqrt(2 * np.log(eta * weights[1::2].sum()))
    history = np.zeros((horizon, 2))
    history[::2, 0] = radius

    def step(state):
        return native_fifo_step(
            state,
            alpha=alpha,
            memory_mass=1.0,
            eta=eta,
            sigma_rep=1.0,
            sigma_att=1.0,
            amplitude_rep=0.0,
            amplitude_att=1.0,
        )

    np.testing.assert_allclose(step(step(history)), history, rtol=0, atol=1e-14)
    eps = 1e-6
    for axis, neutral in [(0, [1]), (1, [-1, 1])]:
        jacobian = np.empty((horizon, horizon))
        for column in range(horizon):
            perturbation = np.zeros_like(history)
            perturbation[column, axis] = eps
            jacobian[:, column] = (
                step(history + perturbation) - step(history - perturbation)
            )[:, axis] / (2 * eps)
        roots = np.linalg.eigvals(jacobian)
        for mode in neutral:
            assert np.count_nonzero(np.abs(roots - mode) < 1e-7) == 1
            roots = roots[np.abs(roots - mode) >= 1e-7]
        assert np.all(np.abs(roots) < 0.99)
        if axis == 0:
            only_a = np.arange(horizon) % 2 == 0
            assert jacobian[0, only_a].sum() == pytest.approx(radius**2, abs=1e-8)
            invariant = np.r_[1, np.cumsum(jacobian[0, :0:-1])[::-1]]
            np.testing.assert_allclose(invariant @ jacobian, invariant, rtol=0, atol=1e-8)
            assert invariant[only_a].sum() / invariant.sum() > 0.5
