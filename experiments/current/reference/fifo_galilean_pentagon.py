"""A center-preserving reversible write and one exact unequal-mass reference."""

from dataclasses import dataclass, replace
from math import acos, cos, pi, sin, sqrt

import numpy as np

from .fifo_reversible_carrier import BoundaryState, carrier_map


def balanced_carrier_map(
    position, momentum, *, record_mass, carrier_mass, reverse=False
):
    """Keep the absolute head and writes, with the carrier balancing their mass moment."""
    q, p = np.asarray(position, dtype=float), np.asarray(momentum, dtype=float)
    if q.ndim != 2 or q.shape != p.shape or q.shape[0] < 3 or not q.shape[1]:
        raise ValueError("head, nonempty memory and carrier need matching q and p")
    if not np.isfinite(q).all() or not np.isfinite(p).all():
        raise ValueError("register coordinates must be finite")
    if (
        not np.isfinite([record_mass, carrier_mass]).all()
        or record_mass <= 0
        or carrier_mass <= 0
    ):
        raise ValueError("positive finite memory and carrier masses required")
    ratio = record_mass / carrier_mass
    identity = np.eye(len(q))
    write, _ = carrier_map(identity, identity)
    write[-1] = 0
    write[-1, [0, -2, -1]] = -ratio, 2 * ratio, 1 - ratio
    if reverse:
        return np.linalg.solve(write, q), write.T @ p
    return write @ q, np.linalg.solve(write.T, p)


def decode_history(current_registers, current_center, sample_centers):
    """Interpret material offsets using the center at each recorded time."""
    return (
        np.asarray(current_registers)
        - np.asarray(current_center)
        + np.asarray(sample_centers)
    )


@dataclass(frozen=True)
class PentagonClock:
    """Fixed positive quadratic Hamiltonian, with a freely advected mass center."""

    clock_mass: float = 1.0
    circumference: float = 1.0
    head_mass: float = 1.0
    carrier_mass: float = (sqrt(5) - 1) / 2

    def __post_init__(self):
        if (
            not np.isfinite(
                [self.clock_mass, self.circumference, self.head_mass, self.carrier_mass]
            ).all()
            or min(self.clock_mass, self.circumference, self.carrier_mass) <= 0
            or self.head_mass <= self.carrier_mass
        ):
            raise ValueError("positive finite masses and clock circumference required")

    @property
    def record_mass(self):
        return self.head_mass - self.carrier_mass

    @property
    def masses(self):
        return np.array([self.head_mass, *([self.record_mass] * 3), self.carrier_mass])

    @property
    def period(self):
        stretch = self.head_mass / self.carrier_mass
        return acos(1 / (1 + stretch**2))

    @property
    def _balance_frequency(self):
        return 2 * pi / self.period

    def write_map(self, q, p, *, reverse=False):
        return balanced_carrier_map(
            q,
            p,
            record_mass=self.record_mass,
            carrier_mass=self.carrier_mass,
            reverse=reverse,
        )

    def internal_energy(self, q, p):
        masses = self.masses
        center = masses @ q / masses.sum()
        pair_mass = self.head_mass + self.carrier_mass
        pair_center = (self.head_mass * q[0] + self.carrier_mass * q[-1]) / pair_mass
        distance = q[0] - q[-1]
        reduced_mass = self.head_mass * self.carrier_mass / pair_mass
        inertia = pair_mass * np.square(pair_center - center).sum()
        inertia += self.record_mass * np.square(q[1:-1] - center).sum()
        return (
            np.sum(np.square(p).sum(axis=1) / (2 * masses))
            + (reduced_mass / 2) * (distance @ distance)
            + (self._balance_frequency**2 / 2) * inertia
        )

    def flight(self, q, p, time):
        masses = self.masses
        velocity = p / masses[:, None]
        center = masses @ q / masses.sum()
        drift = p.sum(axis=0) / masses.sum()
        ratio = self.carrier_mass / (self.head_mass + self.carrier_mass)
        direction = np.array([ratio, 0, 0, 0, ratio - 1])[:, None]
        distance = q[0] - q[-1]
        speed = velocity[0] - velocity[-1]
        balance = q - center - direction * distance
        balance_speed = velocity - drift - direction * speed
        frequency = self._balance_frequency
        c, s = cos(frequency * time), sin(frequency * time)
        cc, ss = cos(time), sin(time)
        positions = (
            center
            + time * drift
            + c * balance
            + s * balance_speed / frequency
            + direction * (cc * distance + ss * speed)
        )
        velocities = (
            drift
            + c * balance_speed
            - frequency * s * balance
            + direction * (cc * speed - ss * distance)
        )
        return positions, masses[:, None] * velocities


@dataclass(frozen=True)
class RestoredPentagonClock(PentagonClock):
    """Give the unexcited balance direction its own positive frequency."""

    clock_mass: float = 16.0

    def _restoring_direction(self):
        bare = np.array([0, 1, -self.carrier_mass / self.head_mass, 1, 0])
        masses = self.masses
        normal = bare - (bare.sum() / masses.sum()) * masses
        return normal, 3 * pi / (2 * self.period)

    def internal_energy(self, q, p):
        normal, frequency = self._restoring_direction()
        coord = normal @ q
        inv_weight = normal @ (normal / self.masses)
        correction = (frequency**2 - self._balance_frequency**2) / (2 * inv_weight)
        return super().internal_energy(q, p) + correction * (coord @ coord)

    def flight(self, q, p, time):
        moved, impulse = super().flight(q, p, time)
        normal, frequency = self._restoring_direction()
        previous = self._balance_frequency
        inv_normal = normal / self.masses
        inv_weight = normal @ inv_normal
        coord, speed = normal @ q, inv_normal @ p
        c_diff = cos(frequency * time) - cos(previous * time)
        sine, sine_old = sin(frequency * time), sin(previous * time)
        moved += (inv_normal / inv_weight)[:, None] * (
            c_diff * coord + (sine / frequency - sine_old / previous) * speed
        )
        impulse += (normal / inv_weight)[:, None] * (
            c_diff * speed - (frequency * sine - previous * sine_old) * coord
        )
        return moved, impulse


def prepared_galilean_pentagon(radius=0.04):
    """Five spatially distinct faithful writes in the center rest frame."""
    if not np.isfinite(radius) or radius <= 0:
        raise ValueError("pentagon radius must be finite and positive")
    model = PentagonClock()
    beta = model.carrier_mass
    phase = complex(beta / 2, sqrt(1 - beta**2 / 4))
    history = phase ** -np.arange(1, 4)
    positions = np.r_[radius, radius * history, radius * history[-1]]
    distance = positions[0] - positions[-1]
    stretch = 1 / beta
    k = beta / (1 + beta)
    outgoing_relative = k * (phase + phase**2) - phase / 2
    newest = k * (phase - stretch * cos(model.period)) * distance
    newest /= sin(model.period) * outgoing_relative
    pair = (1 + phase) * newest
    carrier = newest + (1 - beta) * phase * newest / 2
    momenta = np.r_[pair - carrier, newest * history, carrier]
    q = np.c_[positions.real, positions.imag]
    p = np.c_[momenta.real, momenta.imag]
    return model, BoundaryState(
        q, p, model.circumference * model.clock_mass / model.period
    )


def prepared_restored_pentagon(radius=0.04, *, clock_mass=16):
    """Same rotating states and write; only the free phase and clock inertia change."""
    _, seed = prepared_galilean_pentagon(radius)
    model = RestoredPentagonClock(clock_mass=clock_mass)
    return model, replace(
        seed, clock_momentum=model.circumference * model.clock_mass / model.period
    )
