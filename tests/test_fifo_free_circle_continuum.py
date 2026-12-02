"""Fixed quadrature checks of the free-circle balance and small-frequency rates."""

import numpy as np
import pytest
from scipy.integrate import quad, quad_vec


_J = np.array([[0.0, -1.0], [1.0, 0.0]])


def _circle(omega, radius=1.0):
    repulsion, attraction = 1.0, 0.25

    def radial(curvature):
        return quad(
            lambda t: 2 * np.exp(-t) * np.sin(omega * t / 2) ** 2
            * np.exp(-2 * curvature * radius**2 * np.sin(omega * t / 2) ** 2),
            0, np.inf, epsabs=1e-14,
        )[0]

    balance = radial(repulsion) / radial(attraction)

    def force(t):
        gap = 2 * radius**2 * np.sin(omega * t / 2) ** 2
        return -np.exp(-repulsion * gap) + balance * np.exp(-attraction * gap)

    tangential = quad(
        lambda t: np.exp(-t) * force(t) * np.sin(omega * t),
        0, np.inf, epsabs=1e-14,
    )[0]
    gain = -omega / tangential

    def hessian(t):
        angle = omega * t
        gap = 2 * np.sin(angle / 2) ** 2
        displacement = radius * np.array([gap, np.sin(angle)])
        radial_derivative = np.exp(-repulsion * radius**2 * gap) - (
            balance * attraction * np.exp(-attraction * radius**2 * gap)
        )
        return gain * (force(t) * np.eye(2) + radial_derivative * np.outer(
            displacement, displacement
        ))

    def rotate(t):
        a = omega * t
        return np.cos(a) * np.eye(2) - np.sin(a) * _J

    return force, gain, hessian, rotate


@pytest.mark.parametrize("omega", [0.020, 0.010])
def test_circle_balances_and_radius_mode_has_negative_small_frequency_rate(omega):
    force, gain, hessian, rotate = _circle(omega)
    assert gain > 0
    residual = quad_vec(
        lambda t: np.exp(-t) * gain * force(t) * np.array([
            2 * np.sin(omega * t / 2) ** 2, np.sin(omega * t)
        ]),
        0, np.inf, epsabs=1e-13,
    )[0] + [0, omega]
    np.testing.assert_allclose(residual, 0, atol=1e-11)

    d0 = omega * _J + quad_vec(
        lambda t: np.exp(-t) * (hessian(t) @ (np.eye(2) - rotate(t))),
        0, np.inf, epsabs=1e-13,
    )[0]
    derivative = np.eye(2) + quad_vec(
        lambda t: t * np.exp(-t) * (hessian(t) @ rotate(t)),
        0, np.inf, epsabs=1e-13,
    )[0]
    np.testing.assert_allclose(d0[:, 1], 0, atol=1e-11)
    determinant_slope = np.linalg.det(np.column_stack((d0[:, 0], derivative[:, 1])))
    assert determinant_slope / omega**4 == pytest.approx(8.0, rel=0.07)

    normal_slope = 1 + gain * quad(
        lambda t: t * np.exp(-t) * force(t),
        0, np.inf, epsabs=1e-14,
    )[0]
    assert normal_slope / omega**2 == pytest.approx(4 / 3, rel=0.07)

    def planar(lam):
        memory = quad_vec(
            lambda t: np.exp(-t) * (hessian(t) @ (np.eye(2) - rotate(t) * np.exp(-lam * t))),
            0, np.inf, epsabs=1e-13,
        )[0]
        return lam * np.eye(2) + omega * _J + memory

    for sign in (-1, 1):
        neutral = 1j * sign * omega
        translation = np.array([1.0, 1j * sign])
        np.testing.assert_allclose(planar(neutral) @ translation, 0, atol=1e-11)
    assert np.linalg.det(planar(-4 * omega**2)) > 0
    assert np.linalg.det(planar(-2 * omega**2)) < 0
