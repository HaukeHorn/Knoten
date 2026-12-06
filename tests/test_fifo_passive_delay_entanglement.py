"""Fixed passive-spectrum controls, not a native FIFO trajectory."""

import numpy as np
import pytest
from scipy.integrate import quad_vec


def _sine_response(theta, q, first_lag):
    return (1 - q) * (np.sin(first_lag * theta) - q * np.sin((first_lag - 1) * theta)) / (
        (1 - q) ** 2 + 4 * q * np.sin(theta / 2) ** 2
    )


def test_passive_self_response_reaches_the_delay_bound_at_the_band_edge():
    q, first_lag = 0.5, 4
    angles = np.linspace(1e-5, np.pi - 1e-5, 127)
    ratio = _sine_response(angles, q, first_lag) / _sine_response(angles, q, 1)
    spectral_bound = first_lag + q * (first_lag - 1)
    assert np.max(np.abs(ratio)) <= spectral_bound
    assert abs(ratio[-1]) == pytest.approx(spectral_bound, abs=1e-8)
    assert abs(ratio[0]) == pytest.approx(first_lag - q * (first_lag - 1), abs=1e-8)

    lags = np.arange(1, first_lag + 2)
    recovered = (2 / np.pi) * quad_vec(
        lambda angle: _sine_response(angle, q, first_lag) * np.sin(lags * angle),
        0, np.pi, epsabs=1e-13,
    )[0]
    np.testing.assert_allclose(recovered, [0, 0, 0, 0.5, 0.25], rtol=0, atol=1e-13)


@pytest.mark.parametrize(("inverse_temperature", "entangled"), [(128.0, True), (12.0, False)])
def test_fixed_thermal_holds_separate_the_entanglement_and_warm_noise_regimes(
    inverse_temperature, entangled,
):
    q, first_lag, duration = 0.5, 4, 128
    cross = 1.0
    own = cross * (first_lag + q * (first_lag - 1))
    available = duration - first_lag + 1
    strength = np.pi / (cross * (available - (1 - q**available) / (1 - q)))

    def integrand(angle):
        response = np.array([own * _sine_response(angle, q, 1),
                             cross * _sine_response(angle, q, first_lag)])
        pulse_power = (np.sin(duration * angle / 2) / np.sin(angle / 2)) ** 2
        return pulse_power * response / np.tanh(inverse_temperature * angle / 2)

    local_cov, cross_cov = strength / np.pi * quad_vec(
        integrand, 0, np.pi, epsabs=1e-11,
    )[0]
    labels = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
    diff = labels[:, None] - labels[None, :]
    decay = local_cov * np.sum(diff**2, axis=2) / 2 + cross_cov * diff[:, :, 0] * diff[:, :, 1]
    sign = np.array([1, 1, 1, -1])
    rho = np.exp(-decay) * np.outer(sign, sign) / 4
    assert np.linalg.eigvalsh(rho).min() >= -1e-13
    partial = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    negative = np.linalg.eigvalsh(partial).min() < 0
    exact = np.sinh((local_cov + cross_cov) / 2) * np.sinh((local_cov - cross_cov) / 2) < 1
    assert bool(negative) == bool(exact) == entangled
