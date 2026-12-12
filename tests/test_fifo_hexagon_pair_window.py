"""Fixed stopping verdicts and a separate boost control for the write."""

from dataclasses import replace

import numpy as np
import pytest

from experiments.current.reference.fifo_center_free_hexagon import (
    prepared_center_free_hexagon,
)
from experiments.current.reference.fifo_hexagon_pair import _staggered_preparation
from experiments.current.reference.fifo_hexagon_pair_window import (
    _advance_window,
    run_staggered_window,
)
from experiments.current.reference.fifo_reversible_carrier import carrier_map


def test_history_is_the_first_limit_exceeded_in_the_fixed_coupled_window():
    result = run_staggered_window()
    assert result.stop == "history"
    assert [row.writer for row in result.writes] == [1, 0, 1, 0, 1]
    assert all(not row.violations for row in result.writes[:-1])
    last = result.writes[-1]
    assert last.violations == ("history",)
    assert 0.00410 < last.history_error < 0.00413
    assert max(row.copy_error for row in result.writes) < 0.0008
    assert min(row.rotor_energy_min for row in result.writes) > 0.4559
    assert min(row.next_cut_gap for row in result.writes) > 0.52
    assert 0.0142 < last.pair_momentum_a_z < 0.0144
    assert max(row.energy_error for row in result.writes) < 1e-12


def test_uncoupled_control_completes_six_writes_per_node():
    result = run_staggered_window(coupled=False)
    assert result.stop == "write-cap"
    assert [row.writer for row in result.writes] == [1, 0] * 6
    assert max(row.history_error for row in result.writes) < 2e-11
    assert max(row.copy_error for row in result.writes) < 2e-11


def test_clock_gap_guard_stops_before_evaluating_the_flight(monkeypatch):
    model, state, history = _staggered_preparation()
    state = replace(state, rotor_position=np.array([0.5, 0.51]))

    def unexpected_flight(*_args):
        raise AssertionError("the near-tie guard must precede flight")

    monkeypatch.setattr(type(model), "advance", unexpected_flight)
    result = _advance_window(model, state, history)
    assert result.stop == "clock-gap"
    assert not result.writes


def test_common_boost_creates_a_relative_kick_and_clock_work_at_the_write():
    model, seed = prepared_center_free_hexagon()
    q = np.c_[seed.position, np.zeros(5)]
    p = np.c_[seed.momentum, np.zeros(5)]
    boost = np.array([0, 0, 0.03])
    post_q, post_p = carrier_map(q, p)
    _, boosted = carrier_map(q, p + boost)
    actual = boosted - post_p
    expected = np.outer([0, 1, 1, 1, 2], boost)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-16)
    np.testing.assert_allclose(actual.sum(axis=0), 5 * boost, atol=1e-16)
    np.testing.assert_allclose(actual[0] - actual[-1], -2 * boost, atol=1e-16)
    work = model.internal_energy(post_q, boosted) - model.internal_energy(q, p + boost)
    rest_work = model.internal_energy(post_q, post_p) - model.internal_energy(q, p)
    assert work - rest_work == pytest.approx(boost @ boost, rel=0, abs=2e-16)
