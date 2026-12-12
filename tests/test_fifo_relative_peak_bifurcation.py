"""Fixed Fourier checks of the two ring-mode bifurcations."""

import numpy as np
import pytest


_GRID = np.arange(2048) * (2 * np.pi / 2048)
_PHASE = np.exp(1j * _GRID)


def _double_threshold(p1):
    p2 = p1**4
    c1, c2 = p1 / (1 - p1), 4 * p2 / (1 - p2)
    repulsion = (c1 * np.exp(-0.5) - c2 * np.exp(-2)) / (
        c1 * np.exp(-2) - c2 * np.exp(-8)
    )

    def kernel(j):
        return repulsion * np.exp(-2 * j**2) - np.exp(-0.5 * j**2)

    eta = -1 / (c2 * kernel(2))
    return repulsion, kernel, eta


@pytest.mark.parametrize("p1", [2 ** (-0.25), 0.5])
def test_closed_threshold_leaves_only_modes_one_and_two_critical(p1):
    repulsion, kernel, eta = _double_threshold(p1)
    assert 0 < repulsion < np.exp(1.5)
    j = np.arange(1, 21)
    pj = p1 ** (j**2)
    multiplier = -eta * j**2 * pj * kernel(j) / (1 - pj)
    np.testing.assert_allclose(multiplier[:2], 1, atol=1e-14)
    assert multiplier[2:].max() < 0.1


@pytest.mark.parametrize("p1", [2 ** (-0.25), 0.5])
def test_symmetric_two_peak_mode_has_saturating_cubic_at_both_thresholds(p1):
    _, kernel, eta = _double_threshold(p1)
    p2, p4 = p1**4, p1**16
    c, d4 = 8 * eta * kernel(2), 16 * eta * kernel(4)
    fourth = p4 * (-c + c**2 / 2) / (1 - p4 * (1 - d4))
    expected = p2 * ((c / 2 - d4 / 2 - c * d4 / 4) * fourth - c**2 / 8 + c**3 / 16)
    a = 0.0006
    b = fourth * a**2
    y = _GRID
    density = 1 + 2 * a * np.cos(y) + 2 * b * np.cos(2 * y)
    moved = y + c * a * np.sin(y) + d4 * b * np.sin(2 * y)
    residual = p2 * np.mean(density * np.cos(moved)) - a
    assert residual / a**3 == pytest.approx(expected, rel=5e-4)
    assert expected < 0


@pytest.mark.parametrize("p1", [2 ** (-0.25), 0.5])
def test_shifted_pushforward_distinguishes_height_and_position_modes(p1):
    _, kernel, eta = _double_threshold(p1)
    r, big_r = 1 / p1 - 1, p1**-4 - 1
    c = big_r * (1 - r) / (2 * r) - 1
    d = 2 * r * (1 + r) / big_r
    step = 2e-5

    def residual(j, z, w):
        first, second = z * _PHASE, w * _PHASE**2
        rho = 1 + 2 * (first + second).real
        moved = _GRID + 2 * eta * (kernel(1) * first + 2 * kernel(2) * second).imag
        input_mode = z if j == 1 else w
        return p1 ** (j**2) * np.mean(rho * np.exp(-1j * j * moved)) - input_mode

    for direction in (1, 1j):
        z = step * direction
        mixed = (
            residual(1, z, step)
            - residual(1, -z, step)
            - residual(1, z, -step)
            + residual(1, -z, -step)
        ) / (4 * step**2)
        assert mixed == pytest.approx((1 - p1) * c * np.conj(direction), abs=5e-7)
        source = (
            residual(2, z, 0) + residual(2, -z, 0) - 2 * residual(2, 0, 0)
        ) / (2 * step**2)
        assert source == pytest.approx((1 - p1**4) * d * direction**2, abs=5e-7)

    assert (c < 0) == (p1 == 0.5)
    assert d > 0
