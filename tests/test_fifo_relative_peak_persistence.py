"""Algebraic checks for the rotation-free readout and rare-write exit."""

import numpy as np
import pytest

from emergenz_knoten.rotating_wave_stability import finite_memory_weights


@pytest.mark.parametrize("phase", [0.0, 0.3, 1.7])
def test_relative_shape_readout_does_not_depend_on_common_rotation(phase):
    a, b = 0.12, 0.02
    x = 2 * np.pi * np.arange(64) / 64
    y = x - phase
    symmetric = 1 + 2 * a * np.cos(2 * y)
    shifted = symmetric - 2 * b * np.sin(y)

    def relative(density):
        u1 = density @ np.exp(-1j * x) / x.size
        u2 = density @ np.exp(-2j * x) / x.size
        return (u1**2 * np.conj(u2)).real

    assert shifted.min() > 0
    assert relative(symmetric) == pytest.approx(0, abs=1e-14)
    assert relative(shifted) == pytest.approx(-a * b**2, abs=1e-14)
    shift = np.arcsin(b / (4 * a))
    peaks = np.array([phase - shift, phase + np.pi + shift])
    offsets = peaks - phase
    slope = -4 * a * np.sin(2 * offsets) - 2 * b * np.cos(offsets)
    curvature = -8 * a * np.cos(2 * offsets) + 2 * b * np.sin(offsets)
    np.testing.assert_allclose(slope, 0, atol=1e-15)
    assert np.all(curvature < 0)
    assert 0 < 2 * np.pi - np.diff(peaks).item() < np.pi


@pytest.mark.parametrize("horizon_offset", [-5, 80])
def test_forced_arc_writes_erase_relative_shape_even_with_oldest_marks_retained(
    horizon_offset,
):
    alpha = 0.05
    q = 1 - alpha
    writes = int(np.ceil(np.log(32) / alpha))
    horizon = writes + horizon_offset
    weights = finite_memory_weights(alpha=alpha, horizon=horizon, memory_mass=1.0)
    old = np.full(horizon, np.pi)
    recent = 0.1 * (1 - 2 * (np.arange(writes) % 2))
    history = np.r_[recent, old][:horizon]

    old_fraction = weights[writes:].sum() / weights.sum()
    assert old_fraction <= q**writes / (1 - q**horizon) < 1 / 16
    assert (old_fraction == 0) == (writes >= horizon)
    first_mode = weights @ np.exp(-1j * history) / weights.sum()
    assert abs(first_mode) >= 3 / 4
