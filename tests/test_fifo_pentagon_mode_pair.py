"""Distinguish direct attraction from the response of the two FIFO modes."""

from dataclasses import replace

import numpy as np
import pytest

from experiments.current.reference.fifo_pentagon_mode_pair import (
    prepared_mode_pair,
    run_mode_pair,
)


def test_only_a_mode_is_prepared_and_b_starts_without_center_force():
    model, initial, _ = prepared_mode_pair()
    _, cold, _ = prepared_mode_pair(excited=False)
    potential, force = model.interaction(initial.position)
    a, b = model.bodies
    n_a, omega = a._mode()
    n_b, _ = b._mode()
    q_a = n_a @ initial.position[0]
    q_b = n_b @ initial.position[1]
    assert np.linalg.norm(q_a) == pytest.approx(0.001, abs=2e-16)
    np.testing.assert_allclose(q_b, 0, atol=2e-16, rtol=0)
    assert abs(potential) < 1e-18
    np.testing.assert_allclose(force.sum(axis=1), 0, atol=2e-18, rtol=0)
    expected = -model.strength * np.exp(-0.5) * q_a
    np.testing.assert_allclose(
        (n_b / b.masses) @ force[1], expected, atol=2e-17, rtol=0
    )
    assert np.linalg.norm(expected) > 0.001
    assert model.energy(initial) == pytest.approx(model.energy(cold), abs=3e-14)
    np.testing.assert_allclose(initial.momentum, cold.momentum, atol=0, rtol=0)
    np.testing.assert_allclose(
        np.cross(initial.position, initial.momentum).sum(axis=(0, 1)),
        np.cross(cold.position, cold.momentum).sum(axis=(0, 1)),
        atol=3e-17,
        rtol=0,
    )
    with pytest.raises(ValueError, match="positive definite"):
        replace(model, strength=2 * omega**2)


def test_cross_force_is_the_exact_gradient_away_from_the_dark_mode():
    model, state, _ = prepared_mode_pair()
    q = state.position.copy()
    n_b, _ = model.bodies[1]._mode()
    q[1] += np.outer(n_b / model.bodies[1].masses, [0.012, 0.024, 0.01])
    direction = np.cos(np.arange(q.size)).reshape(q.shape)

    def central(h):
        return (
            model.interaction(q + h * direction)[0]
            - model.interaction(q - h * direction)[0]
        ) / (2 * h)

    derivative = (4 * central(4e-5) - central(8e-5)) / 3
    _, force = model.interaction(q)
    assert -np.sum(force * direction) == pytest.approx(derivative, abs=2e-13)
    np.testing.assert_allclose(force.sum(axis=(0, 1)), 0, atol=1e-16, rtol=0)
    np.testing.assert_allclose(
        np.cross(q, force).sum(axis=(0, 1)), 0, atol=1e-16, rtol=0
    )


def test_early_flight_has_quadratic_mode_response_and_cubic_attractive_impulse():
    model, initial, _ = prepared_mode_pair()
    a, b = model.bodies
    direction = model.centers(initial.position)[1] - model.centers(initial.position)[0]
    q_a = a._mode()[0] @ initial.position[0]
    q_b = b._mode()[0]
    weight = model.strength * np.exp(-0.5)
    coefficient = -(weight**2) * (q_a @ q_a) * direction / 6
    nu_a, nu_b = [
        body._mode()[1] ** 2 * (1 + body.coupling * body._gaussian(q[0] - q[-1]))
        for body, q in zip(model.bodies, initial.position, strict=True)
    ]
    assert min(model.next_delays(initial)) > 0.04
    for time in (0.02, 0.04):
        q, p = model._fly(initial, time)
        np.testing.assert_allclose(
            q_b @ q[1] / time**2, -weight * q_a / 2, rtol=0.008, atol=1e-9
        )
        impulse = (p[1] - initial.momentum[1]).sum(axis=0)
        np.testing.assert_allclose(
            impulse / time**3, coefficient, rtol=0.008, atol=3e-10
        )
        assert impulse @ direction < 0
        # The first receiver energy is balanced by the newly negative coupling term.
        mode_gain = b.mode_energy(q[1], p[1]) - b.mode_energy(
            initial.position[1], initial.momentum[1]
        )
        leading_gain = 0.5 * weight**2 * (q_a @ q_a) * time**2
        corrected_gain = leading_gain * (1 - (nu_a / 3 + nu_b / 12) * time**2)
        assert mode_gain == pytest.approx(corrected_gain, rel=3e-4, abs=0)
        assert model.interaction(q)[0] == pytest.approx(-leading_gain, rel=0.02, abs=0)


def test_b_is_excited_only_in_the_coupled_illuminated_window():
    excited, stop = run_mode_pair()
    absent, absent_stop = run_mode_pair(coupled=False)
    dark, dark_stop = run_mode_pair(excited=False)
    assert stop == absent_stop == dark_stop == "write-cap"
    for case in (excited, absent, dark):
        assert [write.writer for write in case] == [1, 0] * 6
        assert max(write.history_error for write in case) < 0.0014
        assert max(write.copy_error for write in case) < 0.0014
        for write in case:
            assert abs(write.energy_error) < 1e-11
            assert write.momentum_error < 1e-11
            assert write.angular_error < 1e-11
            assert (
                write.rotor_work + write.local_write_work + write.cross_write_work
                == pytest.approx(0, abs=2e-14)
            )

    for control in (absent, dark):
        assert max(write.mode_energy[1] for write in control) < 2e-23
        assert max(abs(write.impulse_a_z) for write in control) < 1e-12
    first, last = excited[0], excited[-1]
    assert 4.4e-8 < max(w.mode_energy[1] for w in excited) < 4.5e-8
    assert first.mode_energy[1] > 2.7e-8 and first.relative_energy_change[1] < 0
    assert last.mode_energy[1] > 3e-8
    assert 6e-8 < last.impulse_a_z < 8e-8
    assert (
        last.flight_relative_work[0] < -4e-8 < 0 < 2e-8 < last.flight_relative_work[1]
    )
    assert (
        last.relative_energy_change[0]
        < -1e-7
        < 0
        < 1e-7
        < last.relative_energy_change[1]
    )
    assert last.center_energy_change < 3e-15
    assert (
        sum(last.relative_energy_change)
        + last.cross_potential_change
        + last.center_energy_change
    ) == pytest.approx(last.energy_error, abs=2e-14)
