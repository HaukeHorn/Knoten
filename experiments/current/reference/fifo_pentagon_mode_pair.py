"""A paired reference with no potential except the coupling of the FIFO modes."""

from dataclasses import dataclass, replace

import numpy as np

from .fifo_pentagon_pair import (
    PentagonPair,
    measure_pentagon_pair,
    prepared_pentagon_pair,
)


@dataclass(frozen=True)
class ModePentagonPair(PentagonPair):
    def __post_init__(self):
        super().__post_init__()
        minimum_frequencies = [
            body._mode()[1] * np.sqrt(1 + min(body.coupling, 0)) for body in self.bodies
        ]
        if abs(self.strength) >= np.prod(minimum_frequencies):
            raise ValueError("coupling must keep the mode potential positive definite")

    def interaction(self, position):
        """Gaussian spatial weight times the dot product of two internal modes."""
        modes = [body._mode()[0] for body in self.bodies]
        coord_a, coord_b = [n @ q for n, q in zip(modes, position, strict=True)]
        a, b = self.centers(position)
        displacement = b - a
        width_squared = self.width**2
        weight = self.strength * np.exp(
            -(displacement @ displacement) / (2 * width_squared)
        )
        potential = weight * (coord_a @ coord_b)
        center_force = potential * displacement / width_squared
        mass_weights = [body.masses / body.masses.sum() for body in self.bodies]
        force_a = -weight * np.outer(modes[0], coord_b) - np.outer(
            mass_weights[0], center_force
        )
        force_b = -weight * np.outer(modes[1], coord_a) + np.outer(
            mass_weights[1], center_force
        )
        return float(potential), np.stack((force_a, force_b))


def prepared_mode_pair(*, excited=True, coupled=True):
    """A starts at its mode turning point; the extra energy comes from its own rotor."""
    reference, state, history = prepared_pentagon_pair()
    body = reference.bodies[0]
    normal, omega = body._mode()
    gamma = omega**2 / 8 if coupled else 0.0
    model = ModePentagonPair(reference.bodies, strength=gamma, width=reference.width)
    if not excited:
        return model, state, history
    q = state.position.copy()
    q[0] += np.outer(normal / body.masses, [0.0, 0.0, 0.001])
    local_gap = body.internal_energy(q[0], state.momentum[0]) - body.internal_energy(
        state.position[0], state.momentum[0]
    )
    gap = local_gap + model.interaction(q)[0] - model.interaction(state.position)[0]
    rotors = state.rotor_momentum.copy()
    rotors[0] = np.sqrt(rotors[0] ** 2 - 2 * body.clock_mass * gap)
    return model, replace(state, position=q, rotor_momentum=rotors), history


def run_mode_pair(*, excited=True, coupled=True):
    return measure_pentagon_pair(*prepared_mode_pair(excited=excited, coupled=coupled))
