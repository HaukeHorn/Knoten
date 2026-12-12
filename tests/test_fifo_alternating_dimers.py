"""Fixed write and stability certificates for two separated dimers."""

import numpy as np
from mpmath import iv

from emergenz_knoten.rotating_wave_stability import native_fifo_step


def test_native_double_gaussian_writes_four_exact_sites():
    u = np.log(2) / 4
    half_gap = np.sqrt(np.log(120 / 17) / u - 5) / 2
    q = 289 / 525
    eta = 300 / (17 * (1 - q) * (q + q**3))
    sites = np.array([[half_gap, 1], [-half_gap, 2], [half_gap, -1], [-half_gap, -2]])
    for phase in range(4):
        state = sites[(phase - np.arange(4)) % 4]
        result = native_fifo_step(
            state,
            alpha=1 - q,
            memory_mass=1.0,
            eta=eta,
            sigma_rep=1 / np.sqrt(4 * u),
            sigma_att=1 / np.sqrt(2 * u),
            amplitude_rep=(48 / 17) / (4 * u),
            amplitude_att=1 / (2 * u),
        )
        expected = sites[(phase + 1 - np.arange(4)) % 4]
        np.testing.assert_allclose(result, expected, rtol=0, atol=1e-13)


def test_interval_trace_detects_an_in_plane_shape_instability():
    previous_precision = iv.dps
    iv.dps = 35
    try:
        _check_interval_trace()
    finally:
        iv.dps = previous_precision


def _check_interval_trace():
    u = iv.log(2) / 4
    gap = iv.sqrt(iv.log(iv.mpf(120) / 17) / u - 5)
    q = iv.mpf(289) / 525
    norm = iv.mpf(300) / (17 * (q + q**3))
    sites = [(gap / 2, 1), (-gap / 2, 2), (gap / 2, -1), (-gap / 2, -2)]

    def derivative(phase):
        matrix = iv.zeros(8)
        matrix[0, 0] = matrix[1, 1] = 1
        for i in range(2, 8):
            matrix[i, i - 2] = 1
        for age in range(1, 4):
            diff = [x - y for x, y in zip(sites[phase], sites[(phase - age) % 4])]
            z = sum(x**2 for x in diff)
            exp = iv.exp(-u * z)
            repulsive = (iv.mpf(48) / 17) * exp**2
            phi, slope = exp - repulsive, u * (2 * repulsive - exp)
            for i in range(2):
                for j in range(2):
                    entry = norm * q**age * (phi * (i == j) + 2 * slope * diff[i] * diff[j])
                    matrix[i, j] -= entry
                    matrix[i, 2 * age + j] = entry
        return matrix

    reflection = iv.diag([1, -1] * 4)
    matrix = reflection * derivative(1) * derivative(0)
    square_trace = sum(matrix[i, j] * matrix[j, i] for i in range(8) for j in range(8))
    assert 182 < square_trace.a < square_trace.b < 184
