"""Fixed asynchronous pentagon pair with an independently recorded past."""

from dataclasses import dataclass, replace

import numpy as np

from .fifo_galilean_pentagon import decode_history, prepared_restored_pentagon
from .fifo_hexagon_pair import GaussianPair, PairReflection, PairState
from .fifo_hexagon_pair_window import (
    COPY_LIMIT,
    HISTORY_LIMIT,
    MAX_WRITES,
    MIN_CLOCK_FRACTION,
    MIN_GAP_FRACTION,
    _rotor_energies,
)
from .fifo_internal_kernel_pentagon import InternalKernelPentagon


@dataclass(frozen=True)
class PentagonPair(GaussianPair):
    bodies: tuple[InternalKernelPentagon, InternalKernelPentagon]

    def _write_registers(self, model, q, p):
        return model.write_map(q, p)

    def _internal_dynamics(self, state):
        inverse = 1 / np.array([body.masses for body in self.bodies])

        def force(q):
            return np.array(
                [
                    body.potential_force(x)
                    for body, x in zip(self.bodies, q, strict=True)
                ]
            )

        return inverse, force

    def centers(self, position):
        return np.array(
            [
                body.masses @ q / body.masses.sum()
                for body, q in zip(self.bodies, position, strict=True)
            ]
        )

    def relative_energies(self, state):
        """Remove each body's center kinetic energy but keep its rotor."""
        relative = []
        for body, q, p in zip(self.bodies, state.position, state.momentum, strict=True):
            masses = body.masses
            velocity = p.sum(axis=0) / masses.sum()
            relative.append(body.internal_energy(q, p - masses[:, None] * velocity))
        return np.array(relative) + _rotor_energies(self, state)

    def mode_energies(self, state):
        return np.array(
            [
                body.mode_energy(q, p)
                for body, q, p in zip(
                    self.bodies, state.position, state.momentum, strict=True
                )
            ]
        )


@dataclass(frozen=True)
class PairHistory:
    heads: np.ndarray
    centers: np.ndarray


@dataclass(frozen=True)
class PentagonWrite:
    writer: int
    time: float
    gap: float
    copy_error: float
    history_error: float
    raw_history_error: float
    rotor_reserve: float
    impulse_a_z: float
    energy_error: float
    rotor_work: float
    local_write_work: float
    cross_write_work: float
    cross_potential_change: float
    center_energy_change: float
    momentum_error: float
    angular_error: float
    flight_relative_work: tuple[float, float]
    relative_energy_change: tuple[float, float]
    mode_energy: tuple[float, float]


def prepared_pentagon_pair():
    """Same width, separation, clock phases and strength as the hexagon control."""
    _, seed = prepared_restored_pentagon()
    body = InternalKernelPentagon(coupling=1 / 8)
    model = PentagonPair((body, body))
    q0 = np.pad(seed.position, ((0, 0), (0, 1)))
    p0 = np.pad(seed.momentum, ((0, 0), (0, 1)))
    q0, p0 = body.write_map(q0, p0)
    phases = np.array([0.25, 0.75])
    shift = np.array([[0.0, 0.0, -0.5], [0.0, 0.0, 0.5]])
    flights = [body.flight(q0, p0, phase * body.period) for phase in phases]
    state = PairState(
        np.array([q for q, _ in flights]) + shift[:, None, :],
        np.array([p for _, p in flights]),
        np.full(2, seed.clock_momentum),
        phases,
    )
    # Generate the past heads from the exact isolated orbit, not from its registers.
    angles = -(2 * np.pi / 5) * np.arange(3)
    heads = q0[0, 0] * np.column_stack((np.cos(angles), np.sin(angles), np.zeros(3)))
    history = PairHistory(
        heads + shift[:, None, :], np.broadcast_to(shift[:, None, :], (2, 3, 3))
    )
    return model, state, history


def measure_pentagon_pair(model, initial, prehistory):
    """Record the fixed capped window with separate flight and cut work."""
    state = initial
    energy = model.energy(state)
    cross = model.interaction(state.position)[0]
    rel = model.relative_energies(state)
    masses = np.array([body.masses.sum() for body in model.bodies])
    momenta = state.momentum.sum(axis=1)
    angular = np.cross(state.position, state.momentum).sum(axis=(0, 1))
    reserve_limit = MIN_CLOCK_FRACTION * min(_rotor_energies(model, state))
    clock_body = model.bodies[0]
    period = clock_body.clock_mass * clock_body.circumference / state.rotor_momentum[0]
    momentum_a_z = state.momentum[0, :, 2].sum()
    heads, past_centers = prehistory.heads.copy(), prehistory.centers.copy()
    flight_work = np.zeros(2)
    writes = []
    for _ in range(MAX_WRITES):
        gap = abs(np.diff(model.next_delays(state)).item())
        if gap < MIN_GAP_FRACTION * period:
            return tuple(writes), "clock-gap"
        try:
            event = model.advance(state)
        except PairReflection:
            return tuple(writes), "reflection-or-grazing"
        writer = event.writer
        q = event.before.position[writer]
        center = model.centers(event.before.position)[writer]
        decoded = decode_history(q[1:-1], center, past_centers[writer])
        flight_work += model.relative_energies(event.before) - model.relative_energies(
            state
        )
        rotor_before = _rotor_energies(model, event.before)
        state = event.state
        rotor = _rotor_energies(model, state)
        now_momenta = state.momentum.sum(axis=1)
        delta_momenta = now_momenta - momenta
        record = PentagonWrite(
            writer=writer,
            time=state.time,
            gap=gap,
            copy_error=float(np.linalg.norm(q[-1] - q[-2])),
            history_error=float(np.linalg.norm(decoded - heads[writer], axis=1).max()),
            raw_history_error=float(
                np.linalg.norm(q[1:-1] - heads[writer], axis=1).max()
            ),
            rotor_reserve=float(min(rotor)),
            impulse_a_z=float(state.momentum[0, :, 2].sum() - momentum_a_z),
            energy_error=float(model.energy(state) - energy),
            rotor_work=float(rotor[writer] - rotor_before[writer]),
            local_write_work=event.local_work,
            cross_write_work=event.interaction_work,
            cross_potential_change=float(model.interaction(state.position)[0] - cross),
            center_energy_change=float(
                np.sum(delta_momenta * (now_momenta + momenta) / (2 * masses[:, None]))
            ),
            momentum_error=float(np.linalg.norm(delta_momenta.sum(axis=0))),
            angular_error=float(
                np.linalg.norm(
                    np.cross(state.position, state.momentum).sum(axis=(0, 1)) - angular
                )
            ),
            flight_relative_work=tuple(map(float, flight_work)),
            relative_energy_change=tuple(
                map(float, model.relative_energies(state) - rel)
            ),
            mode_energy=tuple(map(float, model.mode_energies(state))),
        )
        writes.append(record)
        violations = tuple(
            reason
            for reason, fails in (
                ("copy", record.copy_error > COPY_LIMIT),
                ("history", record.history_error > HISTORY_LIMIT),
                ("rotor-reserve", record.rotor_reserve < reserve_limit),
            )
            if fails
        )
        if violations:
            return tuple(writes), "+".join(violations)
        heads[writer] = np.vstack((q[0], heads[writer, :-1]))
        past_centers[writer] = np.vstack((center, past_centers[writer, :-1]))
    return tuple(writes), "write-cap"


def run_pentagon_pair(*, coupled=True, internal_modulation=True):
    model, state, history = prepared_pentagon_pair()
    if not coupled:
        model = replace(model, strength=0)
    if not internal_modulation:
        body = replace(model.bodies[0], coupling=0)
        model = replace(model, bodies=(body, body))
    return measure_pentagon_pair(model, state, history)
