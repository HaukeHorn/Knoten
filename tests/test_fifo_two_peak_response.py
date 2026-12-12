"""Fixed quadrature checks of the two-peak averaged FIFO comparison."""

import numpy as np
import pytest


def _kernel_mode(j):
    return np.exp(1.5 - 2 * j**2) - np.exp(-0.5 * j**2)


_ETA_C = -1 / (4 * _kernel_mode(2))


@pytest.mark.parametrize("a", [0.002, 0.004])
def test_frozen_pushforward_has_a_supercritical_two_peak_residual(a):
    d4 = 16 * _ETA_C * _kernel_mode(4)
    b4 = 4 / (15 + d4)
    b = b4 * a**2
    y = 2 * np.pi * np.arange(2048) / 2048
    density = 1 + 2 * a * np.cos(y) + 2 * b * np.cos(2 * y)
    moved = y - 2 * a * np.sin(y) + d4 * b * np.sin(2 * y)
    # These are residues of the stationary equation, not ODE eigenvalues.
    f2 = (density @ np.cos(moved)) / (2 * y.size) - a
    f4 = (density @ np.cos(2 * moved)) / (16 * y.size) - b
    assert f2 / a**3 == pytest.approx(-(1 + b4) / 2, rel=5e-5)
    assert abs(f4) < 2 * a**4


def test_local_source_at_a_changes_the_initial_slope_at_b():
    modes = np.arange(1, 21)
    frozen_response = -_ETA_C * modes**2 * _kernel_mode(modes) / np.expm1(
        np.log(2) * modes**2 / 4
    )
    assert frozen_response[0] == pytest.approx(0, abs=1e-14)
    assert frozen_response[1] == pytest.approx(1)
    tail = 2 * (modes[2:] ** 2 @ np.abs(frozen_response[2:]))
    assert tail < 2

    y = np.linspace(-np.pi, np.pi, 2048, endpoint=False)
    radius = np.pi / 6
    inside = np.abs(y) < radius
    bump = np.zeros_like(y)
    bump[inside] = np.exp(-1 / (1 - (y[inside] / radius) ** 2))
    local_readout = np.cos(modes[:, None] * (np.pi - y)) * bump
    shift_derivative = 2 * ((modes**2 * frozen_response) @ local_readout.mean(axis=1))
    assert shift_derivative > 2 * bump.mean() > 0
