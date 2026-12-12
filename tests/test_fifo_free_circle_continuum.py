"""Fixed quadrature checks of the free-circle balance and small-frequency rates."""

import numpy as np
import pytest
from scipy.integrate import quad, quad_vec


_J = np.array([[0.0, -1.0], [1.0, 0.0]])
_REPULSION, _ATTRACTION = 1.0, 0.25


def _circle(omega, radius=1.0):
    repulsion, attraction = _REPULSION, _ATTRACTION

    def radial(curvature):
        return quad(
            lambda t: 2 * np.exp(-t) * np.sin(omega * t / 2) ** 2
            * np.exp(-2 * curvature * radius**2 * np.sin(omega * t / 2) ** 2),
            0, np.inf, epsabs=1e-14,
        )[0]

    balance = radial(repulsion) / radial(attraction)

    def force(t, separation=0.0):
        gap = 2 * radius**2 * np.sin(omega * t / 2) ** 2 + separation**2 / 2
        return -np.exp(-repulsion * gap) + balance * np.exp(-attraction * gap)

    tangential = quad(
        lambda t: np.exp(-t) * force(t) * np.sin(omega * t),
        0, np.inf, epsabs=1e-14,
    )[0]
    gain = -omega / tangential

    def hessian(t, separation=0.0):
        angle = omega * t
        gap = 2 * np.sin(angle / 2) ** 2
        displacement = radius * np.array([gap, np.sin(angle)])
        half_square = radius**2 * gap + separation**2 / 2
        radial_derivative = np.exp(-repulsion * half_square) - (
            balance * attraction * np.exp(-attraction * half_square)
        )
        return gain * (force(t, separation) * np.eye(2) + radial_derivative * np.outer(
            displacement, displacement
        ))

    def rotate(t):
        a = omega * t
        return np.cos(a) * np.eye(2) - np.sin(a) * _J

    return force, gain, hessian, rotate


def _zero_planar_data(omega, hessian, rotate):
    d0 = omega * _J + quad_vec(
        lambda t: np.exp(-t) * (hessian(t) @ (np.eye(2) - rotate(t))),
        0, np.inf, epsabs=1e-13,
    )[0]
    derivative = np.eye(2) + quad_vec(
        lambda t: t * np.exp(-t) * (hessian(t) @ rotate(t)),
        0, np.inf, epsabs=1e-13,
    )[0]
    return d0, derivative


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

    d0, derivative = _zero_planar_data(omega, hessian, rotate)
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


@pytest.mark.parametrize("omega", [0.020, 0.010])
def test_shared_read_axial_restoration_does_not_stabilize_relative_phase(omega):
    force, gain, hessian, rotate = _circle(omega)

    def u(curvature, phase=0.0):
        return quad(
            lambda t: np.exp(-t - 2 * curvature * np.sin((omega * t + phase) / 2) ** 2),
            0, np.inf, epsabs=1e-14,
        )[0]

    balance = 1 + force(0)
    assert u(_REPULSION, np.pi) < balance * u(_ATTRACTION, np.pi)
    separation = np.sqrt(
        2 * np.log(u(_REPULSION) / (balance * u(_ATTRACTION))) / (_REPULSION - _ATTRACTION)
    )
    assert separation**2 / omega**2 == pytest.approx(10, rel=0.04)

    def axial(d):
        return quad(lambda t: np.exp(-t) * force(t, d), 0, np.inf, epsabs=1e-14)[0]

    assert axial(separation) == pytest.approx(0, abs=1e-13)
    delta = 1e-6
    axial_derivative = (axial(separation + delta) - axial(separation - delta)) / (2 * delta)
    normal_slope = 1 + gain * quad(
        lambda t: t * np.exp(-t) * force(t), 0, np.inf, epsabs=1e-14,
    )[0]
    axial_split = -2 * gain * separation * axial_derivative / normal_slope
    assert omega**2 * axial_split == pytest.approx(-5, rel=0.08)

    d0, derivative = _zero_planar_data(omega, hessian, rotate)
    left = np.array([1.0, -d0[0, 0] / d0[1, 0]])
    response = quad_vec(
        lambda t: np.exp(-t) * (hessian(t, separation) @ rotate(t))[:, 1],
        0, np.inf, epsabs=1e-13,
    )[0]
    phase_split = -2 * (left @ response) / (left @ derivative[:, 1])
    assert omega**2 * phase_split == pytest.approx(1 / 6, rel=0.12)


def _coaxial_read_coefficients(omega, separation, tau):
    force, gain, hessian, rotate = _circle(omega)
    d0, derivative = _zero_planar_data(omega, hessian, rotate)
    left = np.array([1.0, -d0[0, 0] / d0[1, 0]])
    normal_slope = 1 + gain * quad(
        lambda t: t * np.exp(-t) * force(t),
        0, np.inf, epsabs=1e-14,
    )[0]

    def cross(shift):
        def weighted_read(s):
            angle = omega * (s + shift)
            return np.exp(-s) * gain * force(s + shift, separation) * np.array([
                1.0, 2 * np.sin(angle / 2) ** 2, np.sin(angle)
            ])

        return quad_vec(weighted_read, 0, np.inf, epsabs=1e-13)[0]

    positive, negative = cross(tau), cross(-tau)
    axial = (positive[0] + negative[0]) / 2
    projected = left @ (positive[1:] - negative[1:]) / (2 * omega**2 * tau)
    return axial, projected, normal_slope, left @ derivative[:, 1]


@pytest.mark.parametrize("tau", [0.2, 1.4, 2.4])
def test_common_drift_leaves_a_relative_phase_residual(tau):
    omega = 0.010
    separation = omega * np.sqrt(10 - tau**2)
    axial, projected, _, _ = _coaxial_read_coefficients(omega, separation, tau)
    assert axial == pytest.approx(0, abs=0.006)
    assert projected == pytest.approx((2 + tau**2) / 6, rel=0.02)


@pytest.mark.parametrize(("distance", "tau"), [(1.3, 0.7), (3.7, 0.4), (2.1, 2.3)])
def test_slow_phase_gap_ratio_increases_off_axial_balance(distance, tau):
    omega = 0.010
    axial, projected, normal_slope, phase_slope = _coaxial_read_coefficients(
        omega, omega * distance, tau
    )
    log_gap_rate = -2 * omega**2 * axial / normal_slope
    log_phase_rate = -2 * omega**3 * projected / phase_slope
    assert log_phase_rate - log_gap_rate / 3 == pytest.approx(
        (2 + tau**2) / 12, rel=0.05
    )
