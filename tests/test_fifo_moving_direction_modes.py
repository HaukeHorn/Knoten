"""Fixed single-write and characteristic-root checks of translating memory."""

import numpy as np
import pytest

from emergenz_knoten.core import SimulationConfig, finite_memory_step


def test_native_straight_write_has_a_neutral_direction_and_stable_speed():
    ages = np.arange(6)
    weights = 0.7**ages
    weights /= weights.sum()
    speed = 0.05
    damped_weights = weights * np.exp(-0.5 * (speed * ages) ** 2)
    gain = 1 / (ages @ damped_weights)
    history = np.column_stack((-speed * ages, np.zeros((ages.size, 2))))
    config = SimulationConfig(
        epsilon=0.0, eta=gain, sigma_rep=1.0, amplitude_rep=1.0, amplitude_att=0.0,
    )
    new = finite_memory_step(history[0], history, weights, config, rng=np.random.default_rng(0))
    np.testing.assert_allclose(new, [speed, 0, 0], rtol=0, atol=1e-14)

    def increment_roots(coefficients):
        tails = np.cumsum(coefficients[:0:-1])[::-1]
        return np.roots(np.r_[1.0, -tails])

    transverse = increment_roots(gain * damped_weights)
    neutral = np.abs(transverse - 1) < 1e-10
    assert neutral.sum() == 1
    assert np.all(np.abs(transverse[~neutral]) < 1)
    longitudinal = increment_roots(gain * damped_weights * (1 - (speed * ages) ** 2))
    assert np.all(np.abs(longitudinal) < 1)


def test_slow_transverse_oscillations_grow_in_the_moving_geometric_reference():
    ages = np.arange(56)
    weights = 0.5**ages
    weights /= weights.sum()
    mean_age = ages @ weights
    speed_square_half, cross, stiffness = 0.05, 0.3, 1e-4
    tilt = np.exp(-speed_square_half * ages**2)
    gain = (1 + cross * mean_age) / (ages @ (weights * tilt))
    d = weights * (gain * tilt - cross)
    assert ages @ d == pytest.approx(1)
    a = (1 + ages**2 @ d) / 2
    positive = (1 + 6 * mean_age * a - ages**3 @ d) / (12 * a**2)
    assert positive > 0

    polynomial = np.r_[1.0, -1.0 - d[1:].sum() + stiffness * weights[0],
                       d[1:] + stiffness * weights[1:]]
    roots = np.roots(polynomial)
    expected = 1j * np.sqrt(stiffness / a) + positive * stiffness
    pole = roots[np.argmin(np.abs(roots - np.exp(expected)))]
    measured = np.log(pole)
    assert measured.imag == pytest.approx(expected.imag, rel=0.03)
    assert measured.real == pytest.approx(expected.real, rel=0.03)
    assert abs(pole) > 1
