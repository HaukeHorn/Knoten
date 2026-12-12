"""Asynchronous, forward-write Hamiltonian reference for two mobile FIFO knots."""

from dataclasses import dataclass, replace

import numpy as np
from scipy.integrate import solve_ivp

from .fifo_center_free_hexagon import CenterFreeClock, prepared_center_free_hexagon
from .fifo_reversible_carrier import carrier_map


@dataclass(frozen=True)
class PairState:
    position: np.ndarray
    momentum: np.ndarray
    rotor_momentum: np.ndarray
    rotor_position: np.ndarray
    time: float = 0.0


@dataclass(frozen=True)
class PairEvent:
    before: PairState
    state: PairState
    writer: int
    local_work: float
    interaction_work: float


class PairReflection(ValueError):
    """The outgoing clock has no positive kinetic reserve."""


@dataclass(frozen=True)
class GaussianPair:
    bodies: tuple[CenterFreeClock, CenterFreeClock]
    strength: float = -0.01
    width: float = 1.0

    def __post_init__(self):
        if not np.isfinite([self.strength, self.width]).all() or self.width <= 0:
            raise ValueError("finite coupling and positive Gaussian width required")

    def interaction(self, position):
        """Return the shared potential and the two reciprocal register forces."""
        separation = position[0, 1:-1, None, :] - position[1, None, 1:-1, :]
        square = np.square(separation).sum(axis=-1) / self.width**2
        entry = (self.strength / square.size) * np.exp(-square / 2)
        links = entry[:, :, None] * separation / self.width**2
        force = np.zeros_like(position, dtype=float)
        force[0, 1:-1] = links.sum(axis=1)
        force[1, 1:-1] = -links.sum(axis=0)
        return entry.sum(), force

    def energy(self, state):
        internal = sum(
            model.internal_energy(q, p) + clock**2 / (2 * model.clock_mass)
            for model, q, p, clock in zip(
                self.bodies,
                state.position,
                state.momentum,
                state.rotor_momentum,
                strict=True,
            )
        )
        return internal + self.interaction(state.position)[0]

    def _write_registers(self, model, q, p):
        return carrier_map(q, p)

    def _write_at_cut(self, before, writer):
        """Apply one specified seam, with only its clock paying the full jump."""
        model = self.bodies[writer]
        q, p = before.position.copy(), before.momentum.copy()
        written_q, written_p = self._write_registers(model, q[writer], p[writer])
        local = model.internal_energy(written_q, written_p) - model.internal_energy(
            q[writer], p[writer]
        )
        q[writer], p[writer] = written_q, written_p
        interaction = self.interaction(q)[0] - self.interaction(before.position)[0]
        clock, phase = before.rotor_momentum.copy(), before.rotor_position.copy()
        remaining = clock[writer] ** 2 - 2 * model.clock_mass * (local + interaction)
        if remaining <= 0 or not np.isfinite(remaining):
            raise PairReflection(
                "the pair reference does not resolve reflection or grazing"
            )
        clock[writer], phase[writer] = np.sqrt(remaining), 0
        result = replace(
            before, position=q, momentum=p, rotor_momentum=clock, rotor_position=phase
        )
        return PairEvent(before, result, writer, local, interaction)

    def next_delays(self, state):
        masses = np.array([body.clock_mass for body in self.bodies])
        lengths = np.array([body.circumference for body in self.bodies])
        speed = state.rotor_momentum / masses
        phase = state.rotor_position
        if (
            not np.isfinite([speed, phase]).all()
            or np.any(speed <= 0)
            or np.any(phase < 0)
            or np.any(phase >= lengths)
        ):
            raise ValueError(
                "forward clock momenta and phases inside the cut are required"
            )
        return (lengths - phase) / speed

    def _internal_dynamics(self, state):
        inverses, stiffnesses = [], []
        for body in self.bodies:
            inverse, modes = body._modal_data(state.position.shape[1])
            stiffness = sum(
                frequency**2 * np.outer(g, g) / (g @ (inverse * g))
                for g, frequency in modes
            )
            inverses.append(inverse)
            stiffnesses.append(stiffness)
        inverse, stiffness = np.array(inverses), np.array(stiffnesses)
        return inverse, lambda q: -(stiffness @ q)

    def advance(self, state):
        """Fly to the next distinct autonomous write; do not impose a tie order."""
        delays = self.next_delays(state)
        if np.isclose(delays[0], delays[1], rtol=1e-12, atol=1e-14):
            raise ValueError("no simultaneous write law is specified")
        writer = int(np.argmin(delays))
        duration = delays[writer]
        q, p = self._fly(state, duration)
        speed = state.rotor_momentum / np.array(
            [body.clock_mass for body in self.bodies]
        )
        arrival = state.rotor_position + duration * speed
        arrival[writer] = self.bodies[writer].circumference
        before = replace(
            state,
            position=q,
            momentum=p,
            rotor_position=arrival,
            time=state.time + duration,
        )
        return self._write_at_cut(before, writer)

    def _fly(self, state, duration):
        inverse, internal_force = self._internal_dynamics(state)

        def rhs(_time, vector):
            q, p = vector.reshape((2, *state.position.shape))
            force = internal_force(q) + self.interaction(q)[1]
            return np.array([inverse[:, :, None] * p, force]).ravel()

        solution = solve_ivp(
            rhs,
            (0, duration),
            np.array([state.position, state.momentum]).ravel(),
            method="DOP853",
            t_eval=[duration],
            rtol=2e-12,
            atol=2e-14,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        return solution.y[:, -1].reshape((2, *state.position.shape))


def prepared_staggered_pair():
    """One fixed comparison: radius 0.04, axial distance 1, half-turn clock offset."""
    model, state, _ = _staggered_preparation()
    return model, state


def _staggered_preparation():
    body, seed = prepared_center_free_hexagon()
    model = GaussianPair((body, body))
    q0, p0 = carrier_map(
        np.c_[seed.position, np.zeros(5)], np.c_[seed.momentum, np.zeros(5)]
    )
    phases = np.array([0.25, 0.75])
    positions, momenta, histories = [], [], []
    for offset, phase in zip((-0.5, 0.5), phases, strict=True):
        q, p = body.flight(q0, p0, phase / seed.clock_momentum)
        q[:, 2] += offset
        positions.append(q)
        momenta.append(p)
        histories.append(q0[1:-1] + [0, 0, offset])
    state = PairState(
        np.array(positions), np.array(momenta), np.full(2, seed.clock_momentum), phases
    )
    return model, state, np.array(histories)
