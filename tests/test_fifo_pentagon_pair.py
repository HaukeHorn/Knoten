"""Energy partition and actual past heads in one fixed reference window."""

from dataclasses import replace

import numpy as np
import pytest

from experiments.current.reference.fifo_pentagon_pair import (
    PairHistory,
    measure_pentagon_pair,
    prepared_pentagon_pair,
    run_pentagon_pair,
)


@pytest.fixture(scope="module")
def coupled_window():
    return run_pentagon_pair()


def test_pair_flight_force_is_the_gradient_of_the_active_register_energy():
    model, initial, _ = prepared_pentagon_pair()
    q = initial.position.copy()
    q[0, 1] += [0.02, -0.01, 0.01]
    body = model.bodies[0]
    direction = np.cos(np.arange(q[0].size)).reshape(q[0].shape)
    zero = np.zeros_like(q[0])
    h = 1e-6
    derivative = (
        body.internal_energy(q[0] + h * direction, zero)
        - body.internal_energy(q[0] - h * direction, zero)
    ) / (2 * h)
    assert -np.sum(body.potential_force(q[0]) * direction) == pytest.approx(
        derivative, abs=3e-10
    )
    force = body.potential_force(q[0])
    np.testing.assert_allclose(force.sum(axis=0), 0, rtol=0, atol=2e-15)
    np.testing.assert_allclose(np.cross(q[0], force).sum(axis=0), 0, rtol=0, atol=2e-15)


def test_pair_registers_survive_the_window_with_separate_work_ledgers(coupled_window):
    result, stop = coupled_window
    control, control_stop = run_pentagon_pair(coupled=False)
    assert stop == control_stop == "write-cap"
    assert [w.writer for w in result] == [1, 0] * 6
    assert max(w.copy_error for w in result) < 0.0007
    assert max(w.history_error for w in result) < 0.0006
    assert result[-1].raw_history_error > 0.04
    assert result[-1].impulse_a_z > 0.04
    assert max(max(w.copy_error, w.history_error) for w in control) < 1e-11
    np.testing.assert_allclose(
        control[-1].relative_energy_change, 0, rtol=0, atol=1e-11
    )
    np.testing.assert_allclose(control[-1].flight_relative_work, 0, rtol=0, atol=1e-11)
    assert control[-1].impulse_a_z == pytest.approx(0, abs=1e-12)

    jumps = np.zeros(2)
    for w in result:
        assert w.momentum_error < 1e-11
        assert w.angular_error < 1e-11
        assert abs(w.energy_error) < 1e-11
        assert w.rotor_work + w.local_write_work + w.cross_write_work == pytest.approx(
            0, abs=2e-14
        )
        jumps[w.writer] -= w.cross_write_work
        np.testing.assert_allclose(
            w.relative_energy_change, w.flight_relative_work + jumps, rtol=0, atol=2e-14
        )
        assert (
            sum(w.relative_energy_change)
            + w.center_energy_change
            + w.cross_potential_change
        ) == pytest.approx(w.energy_error, abs=2e-14)

    end = result[-1]
    assert end.center_energy_change > 7e-4
    assert end.flight_relative_work[0] > 5e-5
    assert end.flight_relative_work[1] < -5e-5
    assert end.relative_energy_change[0] > 4e-5
    assert end.relative_energy_change[1] < -4e-5


def test_internal_modulation_is_not_necessary_for_the_pair_exchange(coupled_window):
    active, _ = coupled_window
    fixed, stop = run_pentagon_pair(internal_modulation=False)
    assert stop == "write-cap"
    assert 0.000671 < max(w.copy_error for w in fixed) < 0.000673
    assert max(w.history_error for w in fixed) < 0.0006
    assert fixed[-1].relative_energy_change[0] > 4e-5
    assert fixed[-1].relative_energy_change[1] < -3.5e-5
    np.testing.assert_allclose(
        active[-1].relative_energy_change,
        fixed[-1].relative_energy_change,
        rtol=5e-4,
        atol=0,
    )


def test_reconstructed_history_and_energy_partition_are_invariant_under_boost(
    coupled_window,
):
    model, initial, history = prepared_pentagon_pair()
    v = np.array([0.021, 0.035, -0.047])
    origin = np.array([-0.18, 0.22, 0.21])
    boost_p = np.array([b.masses for b in model.bodies])[:, :, None] * v
    shifted = replace(
        initial, position=initial.position + origin, momentum=initial.momentum + boost_p
    )
    ages = (initial.rotor_position[:, None] + np.arange(3)) * model.bodies[0].period
    shift = origin - ages[:, :, None] * v
    boosted_history = PairHistory(history.heads + shift, history.centers + shift)
    boosted, stop = measure_pentagon_pair(model, shifted, boosted_history)
    baseline, baseline_stop = coupled_window
    assert stop == baseline_stop == "write-cap"
    for a, b in zip(boosted, baseline, strict=True):
        assert a.writer == b.writer
        fields = (
            "time",
            "copy_error",
            "history_error",
            "rotor_work",
            "center_energy_change",
            "relative_energy_change",
            "flight_relative_work",
        )
        for name in fields:
            np.testing.assert_allclose(
                getattr(a, name), getattr(b, name), rtol=0, atol=1e-10
            )
    assert abs(boosted[-1].raw_history_error - baseline[-1].raw_history_error) > 0.03
