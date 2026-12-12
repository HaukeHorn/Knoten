"""Boost, faithful copy, and normal instability for the balanced carrier."""

from dataclasses import replace

import numpy as np
import pytest
from mpmath import iv

from experiments.current.reference.fifo_carrier_clock_cycle import clock_return
from experiments.current.reference.fifo_galilean_pentagon import (
    balanced_carrier_map,
    decode_history,
    prepared_galilean_pentagon,
)


def test_balanced_gate_preserves_the_mass_moment_and_reverses_for_nonmatching_input():
    q = np.arange(10, dtype=float).reshape(5, 2) / 7
    p = np.flip(q, axis=0)
    masses = np.array([2, 0.75, 0.75, 0.75, 1.5])
    arguments = {"record_mass": 0.75, "carrier_mass": 1.5}
    qq, pp = balanced_carrier_map(q, p, **arguments)
    np.testing.assert_allclose(qq[0], q[0])
    np.testing.assert_allclose(qq[1], q[0] + q[-1] - q[-2])
    np.testing.assert_allclose(masses @ qq, masses @ q, atol=1e-15)
    np.testing.assert_allclose(pp.sum(axis=0), p.sum(axis=0), atol=1e-15)
    restored = balanced_carrier_map(qq, pp, reverse=True, **arguments)
    np.testing.assert_allclose(restored, (q, p), atol=7e-16, rtol=0)
    velocity = np.array([0.125, -0.25])
    _, boosted = balanced_carrier_map(
        q + [0.2, -0.1], p + masses[:, None] * velocity, **arguments
    )
    np.testing.assert_allclose(boosted - pp, masses[:, None] * velocity, atol=5e-16)


def test_five_writes_under_a_boost_and_reconstruction_of_past_sites():
    model, seed = prepared_galilean_pentagon()
    phase = np.exp(2j * np.pi / 5)
    radius = seed.position[0, 0]
    shift = np.array([0.2, -0.4])
    velocity = np.array([0.03, -0.07])
    state = replace(
        seed,
        position=seed.position + shift,
        momentum=seed.momentum + model.masses[:, None] * velocity,
    )
    initial_momentum = state.momentum.copy()
    total_time = 0.0
    for n in range(5):
        ages = np.arange(1, 4)
        stored = radius * phase ** (n - ages)
        old_centers = shift + (total_time - ages * model.period)[:, None] * velocity
        past = np.c_[stored.real, stored.imag] + old_centers
        center = model.masses @ state.position / model.masses.sum()
        np.testing.assert_allclose(center, shift + total_time * velocity, atol=2e-12)
        np.testing.assert_allclose(
            decode_history(state.position[1:-1], center, old_centers),
            past,
            atol=2e-12,
            rtol=0,
        )
        assert np.linalg.norm(state.position[1:-1] - past) > 0.1
        np.testing.assert_allclose(state.position[-1], state.position[-2], atol=2e-12)
        pre = state
        state, event, duration = clock_return(pre, model, write_map=model.write_map)
        assert event.crossed
        assert event.energy_gap == pytest.approx(0, abs=2e-13)
        assert duration == pytest.approx(model.period, abs=2e-13)
        np.testing.assert_allclose(event.state.position[1], pre.position[0], atol=2e-12)
        assert np.linalg.norm(event.state.position[-1] - pre.position[-1]) > 0.01
        total_time += duration
    np.testing.assert_allclose(
        state.position, seed.position + shift + total_time * velocity, atol=2e-12
    )
    np.testing.assert_allclose(state.momentum, initial_momentum, atol=2e-12, rtol=0)
    assert state.clock_momentum == pytest.approx(seed.clock_momentum, abs=2e-13)


def test_normal_instability_has_a_certified_negative_real_multiplier():
    saved_precision = iv.dps
    iv.dps = 60
    try:
        beta = (iv.sqrt(5) - 1) / 2
        semi = 1 / (1 + 1 / beta**2)
        sine = iv.sqrt(1 - semi**2)
        c = iv.matrix(
            [
                [1, 0, 0, 0, 0],
                [1, 0, 0, -1, 1],
                [0, 1, 0, 0, 0],
                [0, 0, 1, 0, 0],
                [-beta, 0, 0, 2 * beta, 1 - beta],
            ]
        )
        g = (c**-1).T
        mass_inverse = iv.diag([1, *([1 / (1 - beta)] * 3), 1 / beta])
        direction = iv.matrix([1, 0, 0, 0, -1])
        projector = direction * direction.T / (1 + 1 / beta)
        spatial = iv.eye(5) + (semi - 1) * mass_inverse * projector
        qq, pp = spatial * c, spatial.T * g
        qp = sine * mass_inverse * projector * mass_inverse * g
        pq = -sine * projector * c
        matrix = iv.matrix(
            [
                [*[qq[i, j] for j in range(5)], *[qp[i, j] for j in range(5)]]
                for i in range(5)
            ]
            + [
                [*[pq[i, j] for j in range(5)], *[pp[i, j] for j in range(5)]]
                for i in range(5)
            ]
        )
        assert iv.det(-iv.mpf("1.25") * iv.eye(10) - matrix).a > 0
        assert iv.det(-iv.mpf("1.15") * iv.eye(10) - matrix).b < 0
    finally:
        iv.dps = saved_precision
