"""Fixed response and equilibrium noise controls of the local Drude reference."""

import numpy as np
import pytest
from scipy.integrate import quad_vec


def _complex_wave_number(omega, damping, memory_time):
    return np.sqrt(omega**2 + 1j * damping * omega / (1 - 1j * omega * memory_time))


def test_damping_is_in_the_local_wave_operator_not_a_post_filter():
    k, omega, damping, memory_time = 0.4, 0.8, 0.7, 1.3
    generator = np.array([[0, 1, 0], [-k**2, 0, -1],
                          [0, damping / memory_time, -1 / memory_time]])
    response = np.linalg.solve(-1j * omega * np.eye(3) - generator, [0, 1, 0])[0]
    wave_number = _complex_wave_number(omega, damping, memory_time)
    assert response == pytest.approx(1 / (k**2 - wave_number**2))
    assert response.imag > 0
    post_filtered = 1 / ((k**2 - omega**2) * (1 - 1j * omega * memory_time))
    assert post_filtered.imag < 0
    static = np.linalg.solve(-generator, [0, 1, 0])[0]
    assert static == pytest.approx(1 / k**2)


def _ball_green(separation, radius, wave_number):
    volume = 4 * np.pi * radius**3 / 3

    def integrand(offset):
        if offset == 0:
            return 0
        overlap = np.pi * (4 * radius + offset) * (2 * radius - offset) ** 2 / 12
        density = 4 * np.pi * offset**2 * overlap / volume**2
        low, high = sorted((offset, separation))
        angular = np.exp(1j * wave_number * high) * np.sinc(wave_number * low / np.pi)
        return density * angular / (4 * np.pi * high)

    return quad_vec(integrand, 0, 2 * radius, epsabs=1e-13)[0]


def test_neutral_probe_cancels_the_sqrt_frequency_term_in_the_noise():
    damping, memory_time, radius = 0.8, 1.3, 0.2
    omega, beta = 1e-6, 8.0
    wave_number = _complex_wave_number(omega, damping, memory_time)
    # Equal transverse shifts at the two stations.
    cross = 2 * (_ball_green(3, radius, wave_number)
                 - _ball_green(np.sqrt(10), radius, wave_number))
    own = 2 * (_ball_green(0, radius, wave_number) - _ball_green(1, radius, wave_number))

    def distance_mean(d):
        return d + 2 * radius**2 / (5 * d)

    expected_cross = (distance_mean(np.sqrt(10)) - distance_mean(3)) / (4 * np.pi)
    expected_own = (distance_mean(1) - 36 * radius / 35) / (4 * np.pi)
    np.testing.assert_allclose(
        np.array([own.imag, cross.imag]) / (omega * damping),
        [expected_own, expected_cross],
        rtol=0.015,
    )
    thermal = np.array([own.imag, cross.imag]) / np.tanh(beta * omega / 2)
    np.testing.assert_allclose(thermal, 2 * damping / beta * np.array([expected_own, expected_cross]),
                               rtol=0.015)
