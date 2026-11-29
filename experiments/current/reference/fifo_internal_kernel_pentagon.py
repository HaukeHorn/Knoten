"""Autonomous kernel amplitude from one existing FIFO register mode."""

from dataclasses import dataclass
from math import cos, exp, sin, sqrt

import numpy as np
from scipy.integrate import solve_ivp

from .fifo_galilean_pentagon import RestoredPentagonClock


@dataclass(frozen=True)
class InternalKernelPentagon(RestoredPentagonClock):
    """Add a reciprocal Gaussian channel without adding a coordinate or a kick."""

    coupling: float = 0.0
    width: float = 0.04

    def __post_init__(self):
        super().__post_init__()
        if (
            not np.isfinite([self.coupling, self.width]).all()
            or self.coupling <= -1
            or self.width <= 0
        ):
            raise ValueError("positive width and coupling greater than -1 required")

    def _mode(self):
        normal, omega = self._restoring_direction()
        return normal / sqrt(normal @ (normal / self.masses)), omega

    def _gaussian(self, d):
        return exp(-(d @ d) / (2 * self.width**2))

    def internal_energy(self, q, p):
        normal, omega = self._mode()
        coord = normal @ q
        amplitude = self.coupling * omega**2 * (coord @ coord) / 2
        return super().internal_energy(q, p) + amplitude * self._gaussian(q[0] - q[-1])

    def mode_energy(self, q, p):
        """Energy of the restoring mode, including its self modulation only."""
        normal, omega = self._mode()
        coord = normal @ q
        impulse = (normal / self.masses) @ p
        weight = self.coupling * self._gaussian(q[0] - q[-1])
        return ((impulse @ impulse) + omega**2 * (1 + weight) * (coord @ coord)) / 2

    def potential_force(self, q):
        """Full register forces for a flight with external reciprocal forces."""
        normal, omega = self._mode()
        masses = self.masses
        center = masses @ q / masses.sum()
        relative = np.array([1.0, 0, 0, 0, -1.0])
        pair = np.outer(relative, q[0] - q[-1])
        pair /= 1 / masses[0] + 1 / masses[-1]
        coord = normal @ q
        d = q[0] - q[-1]
        weight = self.coupling * self._gaussian(d)
        balance_stiffness = self._balance_frequency**2
        centered = masses[:, None] * (q - center)
        force = -pair - balance_stiffness * (centered - pair)
        force -= (omega**2 * (1 + weight) - balance_stiffness) * np.outer(normal, coord)
        force += (omega**2 * (coord @ coord) * weight / (2 * self.width**2)) * np.outer(
            relative, d
        )
        return force

    def flight(self, q, p, time):
        moved, impulse = super().flight(q, p, time)
        if self.coupling == 0 or time == 0:
            return moved, impulse

        normal, omega = self._mode()
        masses = self.masses
        inv_normal = normal / masses
        relative = np.array([1.0, 0, 0, 0, -1.0])
        inv_relative = relative / masses
        inv_reduced_mass = relative @ inv_relative
        shape = (4, q.shape[1])
        initial = np.stack((normal @ q, inv_normal @ p, relative @ q, inv_relative @ p))

        def field(_, state):
            coord, mode_p, d, velocity = state.reshape(shape)
            weight = self.coupling * self._gaussian(d)
            gradient = omega**2 * (coord @ coord) * weight / (2 * self.width**2)
            return np.stack(
                (
                    mode_p,
                    -(omega**2) * (1 + weight) * coord,
                    velocity,
                    (-1 + inv_reduced_mass * gradient) * d,
                )
            ).ravel()

        # Only two orthogonal modes change; the other modes retain their exact flight.
        flight = solve_ivp(
            field,
            (0, time),
            initial.ravel(),
            method="DOP853",
            rtol=2e-13,
            atol=2e-15,
            t_eval=[time],
        )
        if not flight.success:
            raise RuntimeError(flight.message)
        coord, mode_p, d, velocity = flight.y[:, -1].reshape(shape)
        moved += np.outer(inv_normal, coord - normal @ moved)
        impulse += np.outer(normal, mode_p - inv_normal @ impulse)
        moved += np.outer(inv_relative / inv_reduced_mass, d - relative @ moved)
        impulse += np.outer(
            relative / inv_reduced_mass, velocity - inv_relative @ impulse
        )
        return moved, impulse

    def prepare_mode_phase(self, q, p, *, energy, phase, direction):
        """Replace only the mode; different phases on the same line have equal energy."""
        axis = np.asarray(direction, dtype=float)
        if (
            axis.shape != (q.shape[1],)
            or not np.isfinite(axis).all()
            or not np.isclose(axis @ axis, 1, rtol=0, atol=2e-15)
            or not np.isfinite([energy, phase]).all()
            or energy < 0
        ):
            raise ValueError(
                "finite mode energy and phase and a unit direction required"
            )
        normal, omega = self._mode()
        inv_normal = normal / self.masses
        frequency = omega * sqrt(1 + self.coupling * self._gaussian(q[0] - q[-1]))
        radius = sqrt(2 * energy)
        coord = radius * cos(phase) / frequency * axis
        mode_p = -radius * sin(phase) * axis
        return (
            q + np.outer(inv_normal, coord - normal @ q),
            p + np.outer(normal, mode_p - inv_normal @ p),
        )
