"""Fixed parity-moment and geometric-spectrum checks for native FIFO."""

from fractions import Fraction

import numpy as np
import pytest

from emergenz_knoten.core import SimulationConfig, finite_memory_step


def test_native_write_matches_the_two_rotation_residuals_at_axial_balance():
    radius, gap, delta, q = 0.5, 1.0, 0.03, 0.4
    j = np.arange(6)
    parity = (-1.0) ** j
    history = np.column_stack(
        [radius * parity * np.cos(j * delta), -radius * parity * np.sin(j * delta),
         gap * parity / 2]
    )
    weights = (1 - q) * q**j
    forces = weights * np.exp(-0.5 * np.sum((history[0] - history) ** 2, axis=1))
    eta = 1 / forces[1::2].sum()
    config = SimulationConfig(
        alpha=1 - q,
        memory_mass=1.0,
        epsilon=0.0,
        eta=eta,
        sigma_rep=1.0,
        sigma_att=1.0,
        amplitude_rep=0.0,
        amplitude_att=1.0,
    )
    result = finite_memory_step(history[0], history, weights, config, rng=np.random.default_rng(0))
    cross = -eta * forces * parity
    target = np.array([-radius * np.cos(delta), -radius * np.sin(delta), -gap / 2])
    residual = np.array([
        cross @ (1 - np.cos(j * delta)) - (1 - np.cos(delta)),
        cross @ np.sin(j * delta) + np.sin(delta),
        0,
    ])
    np.testing.assert_allclose((result - target) / radius, residual, rtol=0, atol=1e-14)


@pytest.mark.parametrize("horizon", [5, 6])
def test_native_age_parities_cannot_satisfy_both_rotation_moments(horizon):
    q = Fraction(2, 5)
    odd = {j: q**j for j in range(1, horizon, 2)}
    even = {j: q**j for j in range(2, horizon, 2)}
    odd_mass = sum(odd.values())
    mean = sum(j * w for j, w in odd.items()) / odd_mass
    second = sum(j**2 * w for j, w in odd.items()) / odd_mass
    # Enforce the axial and tangential limits, then check the remaining radial limit.
    even_gain = (1 + mean) / sum(j * w for j, w in even.items())
    radial = second - even_gain * sum(j**2 * w for j, w in even.items())
    if horizon % 2:
        assert radial == -1 - 2 * mean
    else:
        assert radial == 1 - 2 * (second - mean**2) / (mean - 1)
    assert radial < 1


@pytest.mark.parametrize("q", [0.5, 0.7])
def test_geometric_sum_resolves_the_mode_that_meets_the_rigid_tilt(q):
    even_mass = q * np.exp(0.5)
    ages = np.arange(1, 180)
    for odd_mass in (0.0, 1.0):
        coeff = np.where(
            ages % 2,
            odd_mass * (1 - q**2) * q ** (ages - 1),
            even_mass * (1 - q**2) * q ** (ages - 2),
        )
        z = 0.31 + 0.53j
        by_slots = 1 + np.dot(coeff, z * (1 - z**ages) / (1 - z))
        geometric = (
            1 + (odd_mass + even_mass) * z + (even_mass + (odd_mass - 1) * q**2) * z**2
        ) / (1 - q**2 * z**2)
        assert by_slots == pytest.approx(geometric, abs=1e-14)
    transverse = np.sort(np.roots([1, 1 + even_mass, even_mass]))
    np.testing.assert_allclose(transverse, np.sort([-1.0, -even_mass]), atol=1e-13)
    assert (even_mass < 1) == (q < np.exp(-0.5))
