"""Equal-energy phase probes and a control with the kernel channel disabled."""

from dataclasses import replace
from math import pi

import numpy as np
import pytest

from experiments.current.reference.fifo_carrier_clock_cycle import clock_return
from experiments.current.reference.fifo_galilean_pentagon import (
    prepared_restored_pentagon,
)
from experiments.current.reference.fifo_internal_kernel_pentagon import (
    InternalKernelPentagon,
)


def _energy(model, state):
    return model.internal_energy(state.position, state.momentum) + (
        state.clock_momentum**2 / (2 * model.clock_mass)
    )


def test_coupling_leaves_the_five_unexcited_writes_unchanged():
    base, seed = prepared_restored_pentagon()
    model = InternalKernelPentagon(coupling=1 / 8)
    reference, state = seed, seed
    for _ in range(5):
        reference, _, _ = clock_return(reference, base, write_map=base.write_map)
        state, event, duration = clock_return(state, model, write_map=model.write_map)
        assert event.crossed
        assert duration == pytest.approx(base.period, abs=3e-13)
        np.testing.assert_allclose(
            state.position, reference.position, rtol=0, atol=2e-12
        )
        np.testing.assert_allclose(
            state.momentum, reference.momentum, rtol=0, atol=2e-12
        )


@pytest.mark.parametrize("coupling", [0, 1 / 8])
def test_equal_energy_mode_phases_change_relative_motion_only_with_coupling(coupling):
    base, seed = prepared_restored_pentagon()
    model = InternalKernelPentagon(coupling=coupling)
    q, p = base.write_map(seed.position, seed.momentum)
    q, p = np.pad(q, ((0, 0), (0, 1))), np.pad(p, ((0, 0), (0, 1)))
    e0 = model.internal_energy(q, p)
    energy = 0.001
    d0 = q[0] - q[-1]
    v = p / model.masses[:, None]
    angle_momentum = np.cross(q, p).sum(axis=0)
    normal, omega = model._mode()
    arrivals = []
    time = model.period / 3
    for phase in (pi / 4, pi / 4 + 0.01):
        probe = model.prepare_mode_phase(
            q, p, energy=energy, phase=phase, direction=[0, 0, 1]
        )
        probe_q, probe_p = probe
        probe_v = probe_p / model.masses[:, None]
        np.testing.assert_allclose(probe_q[0] - probe_q[-1], d0, atol=2e-16)
        np.testing.assert_allclose(probe_v[0] - probe_v[-1], v[0] - v[-1], atol=2e-16)
        np.testing.assert_allclose(
            probe_p.sum(axis=0), p.sum(axis=0), rtol=0, atol=2e-16
        )
        np.testing.assert_allclose(
            np.cross(*probe).sum(axis=0), angle_momentum, atol=2e-16, rtol=0
        )
        assert model.internal_energy(*probe) == pytest.approx(e0 + energy, abs=2e-15)
        moved, impulse = model.flight(*probe, time)
        assert model.internal_energy(moved, impulse) == pytest.approx(
            e0 + energy, abs=2e-13
        )
        np.testing.assert_allclose(
            np.cross(moved, impulse).sum(axis=0), angle_momentum, atol=2e-13, rtol=0
        )
        np.testing.assert_allclose(
            model.flight(moved, impulse, -time), probe, atol=2e-13
        )
        distance = moved[0] - moved[-1]
        coord, mode_p = normal @ moved, normal @ (impulse / model.masses[:, None])
        weight = np.exp(-(distance @ distance) / (2 * model.width**2))
        mode_energy = (
            mode_p @ mode_p + omega**2 * (1 + coupling * weight) * (coord @ coord)
        ) / 2
        if coupling:
            assert abs(mode_energy - energy) > 1e-8
        else:
            assert mode_energy == pytest.approx(energy, abs=2e-15)
        arrivals.append(distance)
    difference = np.linalg.norm(arrivals[1] - arrivals[0])
    if coupling:
        assert difference > 1e-8
    else:
        assert difference < 2e-15


def test_active_write_and_flight_keep_the_boost_and_energy_ledgers():
    _, seed = prepared_restored_pentagon()
    model = InternalKernelPentagon(coupling=1 / 8)
    q, p = model.prepare_mode_phase(
        seed.position, seed.momentum, energy=0.001, phase=pi / 4, direction=[0, 1]
    )
    state = replace(seed, position=q, momentum=p)
    shift, drift = np.array([-0.3, 0.2]), np.array([0.07, -0.05])
    mass_drift = model.masses[:, None] * drift
    boosted = replace(state, position=q + shift, momentum=p + mass_drift)
    arrival, event, duration = clock_return(state, model, write_map=model.write_map)
    moving, boosted_event, moving_time = clock_return(
        boosted, model, write_map=model.write_map
    )
    assert event.crossed and boosted_event.crossed
    assert not np.isclose(duration, model.period, rtol=0, atol=1e-7)
    assert moving_time == pytest.approx(duration, abs=3e-13)
    for before, after in ((state, arrival), (boosted, moving)):
        assert _energy(model, after) - _energy(model, before) == pytest.approx(
            0, abs=3e-13
        )
    np.testing.assert_allclose(
        moving.position, arrival.position + shift + duration * drift, atol=2e-13
    )
    np.testing.assert_allclose(
        moving.momentum, arrival.momentum + mass_drift, atol=2e-13
    )
