"""Fixed checks of the local-mass and raw-write estimates."""

import numpy as np
import pytest

from emergenz_knoten.rotating_wave_stability import finite_memory_weights


@pytest.mark.parametrize(("horizon", "updates"), [(9, 13), (37, 150), (200, 61)])
def test_weighted_close_pairs_obey_block_occupation_bound(horizon, updates):
    alpha, block = 0.025, 8
    q = 1 - alpha
    length = min(updates, horizon)
    weights = finite_memory_weights(alpha=alpha, horizon=length, memory_mass=1.0)
    # Eight distinct widely separated sites, each visited once in every full block.
    sites = np.arange(updates - 1, updates - length - 1, -1) % block
    near = sites[:, None] == sites[None, :]
    weighted_pairs = weights @ near @ weights
    masses = np.bincount(sites, weights, minlength=block)
    assert masses.max() ** 2 <= weighted_pairs
    assert weighted_pairs <= alpha + 2 * q ** (1 - block) / block + 2 * block * alpha


def test_adaptively_centered_ball_does_not_need_a_saved_mark_at_its_center():
    sites = np.array([0.0, 1.4, 4.0])
    weights = np.array([0.3, 0.45, 0.2])
    radius = 0.75
    centered_at_saved_marks = np.abs(sites[:, None] - sites[None, :]) < radius
    center_between_marks = weights[np.abs(sites - 0.7) < radius].sum()
    assert center_between_marks > (centered_at_saved_marks @ weights).max()
    near_pairs = np.abs(sites[:, None] - sites[None, :]) <= 2 * radius
    assert center_between_marks**2 <= weights @ near_pairs @ weights


@pytest.mark.parametrize("horizon", [3, 9])
def test_raw_fifo_change_has_only_decay_fresh_mark_and_optional_deletion(horizon):
    alpha = 0.12
    q = 1 - alpha
    writes = np.array([0, 1, 0, 2, 1, 2, 0, 3, 3, 2, 4])
    old = np.zeros(5)
    for n, mark in enumerate(writes):
        used = min(n + 1, horizon)
        weights = finite_memory_weights(alpha=alpha, horizon=used, memory_mass=1.0)
        raw = np.bincount(writes[n - used + 1 : n + 1][::-1], weights, minlength=5)
        expected = q * old
        expected[mark] += alpha
        if n >= horizon:
            expected[writes[n - horizon]] -= alpha * q**horizon
        np.testing.assert_allclose(raw, expected, atol=1e-15)
        assert np.linalg.norm(raw - old, ord=1) <= 3 * alpha
        old = raw
