"""Checks of reciprocal flight and distinct or formally ordered writes."""

from dataclasses import replace

import numpy as np
import pytest

from experiments.current.reference.fifo_center_free_hexagon import (
    prepared_center_free_hexagon,
)
from experiments.current.reference.fifo_hexagon_pair import (
    PairState,
    prepared_staggered_pair,
)


def _angular(state):
    return np.cross(state.position, state.momentum).sum(axis=1)


def test_interaction_force_is_the_gradient_of_the_shared_potential():
    model, state = prepared_staggered_pair()
    value, force = model.interaction(state.position)
    assert value < 0
    np.testing.assert_allclose(force.sum(axis=(0, 1)), 0, atol=2e-17)
    np.testing.assert_allclose(
        np.cross(state.position, force).sum(axis=(0, 1)), 0, atol=2e-17
    )
    delta = np.zeros_like(state.position)
    delta[0, 1, 2] = 1e-6
    observed = (
        model.interaction(state.position + delta)[0]
        - model.interaction(state.position - delta)[0]
    ) / (2e-6)
    assert observed == pytest.approx(-force[0, 1, 2], abs=2e-12)


def test_two_staggered_writes_preserve_the_shared_invariants():
    model, initial = prepared_staggered_pair()
    energy = model.energy(initial)
    momentum = initial.momentum.sum(axis=(0, 1))
    angular = _angular(initial).sum(axis=0)
    state = initial
    deviations = []
    for expected in (1, 0):
        event = model.advance(state)
        assert event.writer == expected
        now = event.state
        assert model.energy(event.before) == pytest.approx(energy, abs=5e-12, rel=0)
        assert model.energy(now) == pytest.approx(energy, abs=5e-12, rel=0)
        for check in (event.before, now):
            np.testing.assert_allclose(
                check.momentum.sum(axis=(0, 1)), momentum, atol=5e-14
            )
            np.testing.assert_allclose(_angular(check).sum(axis=0), angular, atol=5e-14)
        np.testing.assert_allclose(
            now.momentum.sum(axis=1), event.before.momentum.sum(axis=1), atol=5e-14
        )
        np.testing.assert_allclose(_angular(now), _angular(event.before), atol=5e-14)
        reaction = event.before.momentum.sum(axis=1) - state.momentum.sum(axis=1)
        assert reaction[0, 2] > 1e-4 and reaction[1, 2] < -1e-4
        delta_clock_energy = (now.rotor_momentum**2 - state.rotor_momentum**2) / 2
        assert delta_clock_energy[1 - expected] == 0
        assert delta_clock_energy[expected] == pytest.approx(
            -event.local_work - event.interaction_work, abs=5e-15, rel=0
        )
        assert abs(event.interaction_work) < abs(model.strength) / 3
        assert abs(delta_clock_energy[expected]) > 1e-6
        q = event.before.position[expected]
        deviations.append(np.linalg.norm(q[-1] - q[-2]))
        state = now
    assert min(deviations) > 1e-5


def test_zero_interaction_keeps_the_prepared_history_as_control():
    model, state = prepared_staggered_pair()
    model = replace(model, strength=0)
    clock_period = np.pi / 3
    for writer, factor in [(1, 0.25), (0, 0.75)]:
        event = model.advance(state)
        assert event.writer == writer
        assert event.state.time == pytest.approx(factor * clock_period, abs=3e-12)
        assert event.local_work == pytest.approx(0, abs=2e-12)
        assert event.interaction_work == 0
        q = event.before.position[writer]
        np.testing.assert_allclose(q[-1], q[-2], atol=2e-12, rtol=0)
        state = event.state


def test_two_coincident_seams_have_distinct_ordered_clock_energy_limits():
    model, _ = prepared_staggered_pair()
    _, seed = prepared_center_free_hexagon()
    q = np.c_[seed.position, np.zeros(5)]
    before = PairState(
        np.array([q + [0, 0, -0.5], q + [0, 0, 0.5]]),
        np.repeat(np.c_[seed.momentum, np.zeros(5)][None], 2, axis=0),
        np.full(2, seed.clock_momentum),
        np.ones(2),
    )
    ab = model._write_at_cut(model._write_at_cut(before, 0).state, 1).state
    ba = model._write_at_cut(model._write_at_cut(before, 1).state, 0).state
    np.testing.assert_array_equal(ab.position, ba.position)
    np.testing.assert_array_equal(ab.momentum, ba.momentum)
    assert model.energy(ab) == pytest.approx(model.energy(before), abs=2e-15)
    assert model.energy(ba) == pytest.approx(model.energy(before), abs=2e-15)
    transfer = (ab.rotor_momentum**2 - ba.rotor_momentum**2) / 2
    mixed = 2 * model.strength * np.exp(-0.5) * (-np.expm1(-2 * 0.04**2)) / 9
    assert mixed < -4e-6
    np.testing.assert_allclose(transfer, [mixed, -mixed], atol=5e-16, rtol=0)
    with pytest.raises(ValueError, match="no simultaneous write law"):
        model.advance(replace(before, rotor_position=np.array([0.25, 0.25])))
