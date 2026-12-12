"""Exact-flight source diagnostics for the isolated prepared pentagon."""

from dataclasses import dataclass
from math import cos, pi, sin

import numpy as np

from .fifo_galilean_pentagon import prepared_restored_pentagon


@dataclass(frozen=True)
class SourceMoments:
    inertial_mass: float
    mean_second_moment: float
    mechanical_rest_energy: float
    rotor_energy: float


def age_transfer(weights, harmonic):
    """Factor multiplying a spatial probe of slot zero at an integer harmonic."""
    weights = np.asarray(weights, dtype=float)
    if weights.shape != (3,) or not np.isfinite(weights).all():
        raise ValueError("three finite age weights required")
    return weights @ np.exp(-2j * pi * (harmonic % 5) * np.arange(3) / 5)


def circular_source_moments(radius=0.04, *, clock_mass=16.0):
    """Mean the continuous flight, not just the polygon at write times."""
    model, cut = prepared_restored_pentagon(radius, clock_mass=clock_mass)
    q, p = model.write_map(cut.position, cut.momentum)
    masses = model.masses
    mass = masses.sum()
    velocity = p / masses[:, None]
    d, d_dot = q[0] - q[-1], velocity[0] - velocity[-1]
    pair_mass = masses[0] + masses[-1]
    reduced_mass = masses[0] * masses[-1] / pair_mass
    direction = np.array([masses[-1], 0, 0, 0, -masses[0]]) / pair_mass
    balance = q - masses @ q / mass - np.outer(direction, d)
    balance_dot = velocity - p.sum(axis=0) / mass - np.outer(direction, d_dot)
    time = model.period
    frequency = 2 * pi / time
    squared = np.square(balance) + np.square(balance_dot / frequency)
    mean_balance = (masses @ squared).sum() / 2
    diff = sin(2 * time) / (4 * time)
    cross = (1 - cos(2 * time)) / (4 * time)
    mean_relative = reduced_mass * (
        (0.5 + diff) * (d @ d)
        + (0.5 - diff) * (d_dot @ d_dot)
        + 2 * cross * (d @ d_dot)
    )
    return SourceMoments(
        float(mass),
        float(mean_balance + mean_relative),
        float(model.internal_energy(q, p)),
        cut.clock_momentum**2 / (2 * clock_mass),
    )


def cut_transport_mode(before, after, masses, wavevector):
    """Fourier transform of the instantaneous mass flux along straight segments."""
    displacement = after - before
    midpoint = (before + after) / 2
    phase = np.exp(-1j * (midpoint @ wavevector))
    weight = masses * phase * np.sinc((displacement @ wavevector) / (2 * pi))
    return weight @ displacement
