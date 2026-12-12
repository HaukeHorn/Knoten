"""Single capped reference and zero-interaction control; not a search runner."""

from dataclasses import dataclass, replace

import numpy as np

from .fifo_hexagon_pair import PairReflection, _staggered_preparation

MAX_WRITES = 12
COPY_LIMIT = 0.004
HISTORY_LIMIT = 0.004
MIN_CLOCK_FRACTION = 0.5
MIN_GAP_FRACTION = 0.1


@dataclass(frozen=True)
class WindowWrite:
    writer: int
    time: float
    next_cut_gap: float
    copy_error: float
    history_error: float
    rotor_energy_min: float
    pair_momentum_a_z: float
    energy_error: float
    violations: tuple[str, ...]


@dataclass(frozen=True)
class WindowResult:
    writes: tuple[WindowWrite, ...]
    stop: str


def _rotor_energies(model, state):
    masses = np.array([body.clock_mass for body in model.bodies])
    return state.rotor_momentum**2 / (2 * masses)


def _advance_window(model, state, histories):
    initial_energy = model.energy(state)
    reserve_limit = MIN_CLOCK_FRACTION * min(_rotor_energies(model, state))
    period = (
        model.bodies[0].clock_mass
        * model.bodies[0].circumference
        / state.rotor_momentum[0]
    )
    separation_limit = MIN_GAP_FRACTION * period
    history = histories.copy()
    observations = []
    for _ in range(MAX_WRITES):
        gap = abs(np.diff(model.next_delays(state)).item())
        if gap < separation_limit:
            return WindowResult(tuple(observations), "clock-gap")
        try:
            event = model.advance(state)
        except PairReflection:
            return WindowResult(tuple(observations), "reflection-or-grazing")

        writer = event.writer
        q = event.before.position[writer]
        error = np.linalg.norm(q[-1] - q[-2])
        fidelity = np.linalg.norm(q[1:-1] - history[writer], axis=1).max()
        reserve = min(_rotor_energies(model, event.state))
        state = event.state
        history[writer] = np.vstack([q[0], history[writer, :-1]])
        violations = tuple(
            name
            for name, crossed in (
                ("copy", error > COPY_LIMIT),
                ("history", fidelity > HISTORY_LIMIT),
                ("rotor-reserve", reserve < reserve_limit),
            )
            if crossed
        )
        observations.append(
            WindowWrite(
                writer,
                state.time,
                gap,
                error,
                fidelity,
                reserve,
                state.momentum[0, :, 2].sum(),
                abs(model.energy(state) - initial_energy),
                violations,
            )
        )
        if violations:
            return WindowResult(tuple(observations), "+".join(violations))
    return WindowResult(tuple(observations), "write-cap")


def run_staggered_window(*, coupled=True):
    """Use the original staggered seed with or without its original coupling."""
    model, state, histories = _staggered_preparation()
    if not coupled:
        model = replace(model, strength=0)
    return _advance_window(model, state, histories)
