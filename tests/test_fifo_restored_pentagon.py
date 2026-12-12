"""An exact orbit and an interval-certified range of rotor inertias."""

from dataclasses import replace
from fractions import Fraction
from itertools import combinations_with_replacement, groupby, product

import numpy as np
import pytest
from mpmath import iv

from experiments.current.reference.fifo_carrier_clock_cycle import clock_return
from experiments.current.reference.fifo_galilean_pentagon import (
    prepared_restored_pentagon,
)
from experiments.current.reference.fifo_internal_kernel_pentagon import (
    InternalKernelPentagon,
)
from experiments.current.reference.fifo_reversible_carrier import write_boundary


def test_five_boosted_writes_keep_the_unexcited_mode_and_true_relative_history():
    model, seed = prepared_restored_pentagon()
    normal, _ = model._restoring_direction()
    masses = model.masses
    shift, velocity = np.array([0.2, -0.4]), np.array([0.03, -0.07])
    initial_p = seed.momentum + masses[:, None] * velocity
    state = replace(seed, position=seed.position + shift, momentum=initial_p)
    phase = np.exp(2j * np.pi / 5)
    for n in range(5):
        positions = (seed.position[:, 0] + 1j * seed.position[:, 1]) * phase**n
        center = shift + n * model.period * velocity
        np.testing.assert_allclose(
            state.position - center,
            np.c_[positions.real, positions.imag],
            atol=3e-12,
            rtol=0,
        )
        np.testing.assert_allclose(state.position[-1], state.position[-2], atol=3e-12)
        prior = state
        state, event, duration = clock_return(prior, model, write_map=model.write_map)
        assert event.crossed
        assert event.energy_gap == pytest.approx(0, abs=3e-13)
        assert duration == pytest.approx(model.period, abs=3e-13)
        np.testing.assert_allclose(
            event.state.position[1], prior.position[0], atol=3e-12
        )
        np.testing.assert_allclose(normal @ event.state.position, 0, atol=1e-13)
        np.testing.assert_allclose(
            normal @ (event.state.momentum / masses[:, None]), 0, atol=1e-13
        )
    np.testing.assert_allclose(state.momentum, initial_p, atol=3e-12, rtol=0)
    np.testing.assert_allclose(
        state.position, seed.position + shift + 5 * model.period * velocity, atol=3e-12
    )


def test_changed_balance_mode_is_conservative_and_reversible_off_the_orbit():
    model, seed = prepared_restored_pentagon()
    q, p = seed.position.copy(), seed.momentum.copy()
    q[2] += [0.01, -0.02]
    p[1] += [0.1, 0.03]
    arrived = model.flight(q, p, 0.37)
    restored = model.flight(*arrived, -0.37)
    np.testing.assert_allclose(restored, (q, p), atol=2e-15, rtol=0)
    assert model.internal_energy(*arrived) == pytest.approx(
        model.internal_energy(q, p), rel=2e-14
    )


def _block(a, b, c, d):
    n = a.rows
    return iv.matrix(
        [[*[a[i, j] for j in range(n)], *[b[i, j] for j in range(n)]] for i in range(n)]
        + [
            [*[c[i, j] for j in range(n)], *[d[i, j] for j in range(n)]]
            for i in range(n)
        ]
    )


def _kernel_mode_flight(position, velocity, period, width, coupling):
    # Local variable z runs from 0 to 1 on each substep; use the disk |z| <= 4.
    pieces, order, disk = 16, 60, 4
    step = period / pieces
    weight = 3 * iv.pi / (2 * pieces)
    size = sum(x**2 + v**2 for x, v in zip(position, velocity))
    extent = disk * step
    sinh = (iv.exp(extent) - iv.exp(-extent)) / 2
    gaussian_bound = iv.exp(size * sinh**2 / (2 * width**2))
    norm_bound = iv.exp(disk * weight * (1 + abs(coupling) * gaussian_bound))
    tail = norm_bound / (disk ** (order + 1) * (1 - iv.mpf(1) / disk))
    error = iv.mpf([-tail.b, tail.b])

    flight = iv.eye(2)
    for index in range(pieces):
        cosine, sine = iv.cos(index * step), iv.sin(index * step)
        q = [cosine * x + sine * v for x, v in zip(position, velocity)]
        p = [-sine * x + cosine * v for x, v in zip(position, velocity)]
        log_gaussian = [
            -sum(x**2 for x in q) / (2 * width**2),
            -step * sum(x * v for x, v in zip(q, p)) / width**2,
            step**2 * sum(x**2 - v**2 for x, v in zip(q, p)) / (2 * width**2),
        ]
        for n in range(3, order):
            log_gaussian.append(
                -((2 * step) ** 2) * log_gaussian[n - 2] / (n * (n - 1))
            )
        gaussian = [iv.exp(log_gaussian[0])]
        for n in range(1, order):
            gaussian.append(
                sum(j * log_gaussian[j] * gaussian[n - j] for j in range(1, n + 1)) / n
            )
        local = iv.zeros(2)
        for col in range(2):
            coord, momentum = [iv.mpf(1 - col)], [iv.mpf(col)]
            for n in range(order):
                coord.append(weight * momentum[n] / (n + 1))
                force = sum(gaussian[j] * coord[n - j] for j in range(n + 1))
                momentum.append(-weight * (coord[n] + coupling * force) / (n + 1))
            local[0, col] = sum(coord) + error
            local[1, col] = sum(momentum) + error
        flight = local * flight
    return flight


def _interval_matrices(coupling=0):
    beta = (iv.sqrt(5) - 1) / 2
    mu = 1 - beta
    masses = iv.matrix([1, mu, mu, mu, beta])
    inverse = iv.diag([1, 1 / mu, 1 / mu, 1 / mu, 1 / beta])
    mass = sum(masses)
    e = iv.matrix([1, 0, 0, 0, -1])
    mode = iv.matrix([0, 1, -beta, 1, 0]) - ((2 - beta) / mass) * masses
    relative = e * e.T / ((e.T * inverse * e)[0])
    extra = mode * mode.T / ((mode.T * inverse * mode)[0])
    balance = iv.diag(list(masses)) - masses * masses.T / mass - relative

    stretch = 1 / beta
    cosine = 1 / (1 + stretch**2)
    sine = iv.sqrt(1 - cosine**2)
    period = iv.atan2(sine, cosine)
    omega = 3 * iv.pi / (2 * period)
    stiffness = (
        relative + (2 * iv.pi / period) ** 2 * (balance - extra) + omega**2 * extra
    )
    c = iv.matrix(
        [
            [1, 0, 0, 0, 0],
            [1, 0, 0, -1, 1],
            [0, 1, 0, 0, 0],
            [0, 0, 1, 0, 0],
            [-beta, 0, 0, 2 * beta, 1 - beta],
        ]
    )
    g = (c**-1).T

    # Prepare the exact regular orbit independently of floating-point seeds.
    rotate_cos = beta / 2
    rotate_sin = iv.sqrt(1 - rotate_cos**2)
    turn = iv.mpc(rotate_cos, rotate_sin)
    radius = iv.mpf(1) / 25
    q = [radius, radius / turn, radius / turn**2, radius / turn**3, radius / turn**3]
    k = beta / (1 + beta)
    outgoing_relative = k * (turn + turn**2) - turn / 2
    written_p = (
        k * (turn - stretch * cosine) * (q[0] - q[-1]) / (sine * outgoing_relative)
    )
    pair = (1 + turn) * written_p
    carrier = written_p + mu * turn * written_p / 2
    p = [
        pair - carrier,
        written_p / turn,
        written_p / turn**2,
        written_p / turn**3,
        carrier,
    ]
    angular_momentum = sum(x.real * y.imag - x.imag * y.real for x, y in zip(q, p))
    assert angular_momentum < iv.mpf("-0.0079")
    assert angular_momentum > iv.mpf("-0.0080")
    state = iv.matrix([[z.real, z.imag] for z in q + p])
    mode_flight = iv.matrix([[0, -1], [1, 0]])
    if coupling:
        mode_flight = _kernel_mode_flight(
            (e.T * c * state[:5, :]).tolist()[0],
            (e.T * inverse * g * state[5:, :]).tolist()[0],
            period,
            radius,
            coupling,
        )
    core = iv.eye(5) + (cosine - 1) * inverse * relative
    qq = core + (mode_flight[0, 0] - 1) * inverse * extra
    qp = (
        sine * inverse * relative * inverse
        + mode_flight[0, 1] * inverse * extra * inverse / omega
    )
    pq = -sine * relative + mode_flight[1, 0] * omega * extra
    pp = core.T + (mode_flight[1, 1] - 1) * extra * inverse
    normal = _block(qq * c, qp * g, pq * c, pp * g)
    zero = iv.zeros(5)
    differential = _block(zero, inverse, -stiffness, zero) * state
    gate = _block(c, zero, zero, g)
    gradient = gate.T * _block(stiffness, zero, zero, inverse) * gate * state
    spin = iv.matrix([[rotate_cos, rotate_sin], [-rotate_sin, rotate_cos]])
    no_feedback = iv.matrix(
        [
            [normal[i // 2, j // 2] * spin[i % 2, j % 2] for j in range(20)]
            for i in range(20)
        ]
    )
    feedback = iv.matrix(
        [
            [
                period**3 * differential[i // 2, i % 2] * gradient[j // 2, j % 2]
                for j in range(20)
            ]
            for i in range(20)
        ]
    )
    return beta, normal, no_feedback, feedback


def _reduced(matrix, factors):
    size = matrix.rows
    degree = size // 2
    power = iv.eye(size)
    coefficients, traces = [iv.mpf(1)], [iv.mpf(0)]
    for k in range(1, degree + 1):
        power = power * matrix
        traces.append(sum(power[i, i] for i in range(size)))
        coefficients.append(
            -sum(c * traces[k - j] for j, c in enumerate(coefficients)) / k
        )
    # z**k + z**-k = u*(z**(k-1) + z**(1-k)) - (z**(k-2) + z**(2-k)).
    previous, current = [2], [0, 1]
    poly = [coefficients[degree]] + [iv.mpf(0)] * degree
    for k in range(1, degree + 1):
        for j, number in enumerate(current):
            poly[j] += coefficients[degree - k] * number
        following = [0, *current]
        for j, number in enumerate(previous):
            following[j] -= number
        previous, current = current, following
    poly.reverse()
    for root in factors:
        quotient = [poly[0]]
        for value in poly[1:-1]:
            quotient.append(value + root * quotient[-1])
        error = poly[-1] + root * quotient[-1]
        assert error.a <= 0 <= error.b
        poly = quotient
    return poly


def _evaluate(poly, x):
    result = iv.mpf(0)
    for coefficient in poly:
        result = result * x + coefficient
    return result


def _signs(poly, boxes):
    assert len(boxes) == len(poly) - 1
    signs = []
    for box in boxes:
        endpoints = [_evaluate(poly, iv.mpf(x)) for x in box]
        assert (
            endpoints[0].b < 0 < endpoints[1].a or endpoints[1].b < 0 < endpoints[0].a
        )
        signs.append(endpoints[0].a > 0)
    return signs


def test_interval_polynomials_certify_both_directions_for_the_entire_clock_range():
    previous = iv.dps
    iv.dps = 65
    try:
        beta, normal, no_feedback, feedback = _interval_matrices()
        _signs(
            _reduced(normal, [2, beta]),
            [("-.37", "-.34"), (".37", ".40"), ("1.06", "1.10")],
        )
        boxes = [
            ("-1.989", "-1.975"),
            ("-1.76", "-1.74"),
            ("-1.63", "-1.60"),
            ("-1.28", "-1.25"),
            ("1.74", "1.78"),
            ("1.92", "1.95"),
            ("1.975", "1.994"),
        ]
        factors = [beta, beta, 2]
        assert _signs(_reduced(no_feedback, factors), boxes) == _signs(
            _reduced(no_feedback + feedback / 16, factors), boxes
        )
        assert _evaluate(_reduced(no_feedback + feedback, factors), 2).b < 0
    finally:
        iv.dps = previous


def _isolate_angles(matrix, factors, boxes):
    poly = _reduced(matrix, factors)
    signs = _signs(poly, boxes)

    def interval(x):
        return iv.mpf(x.numerator) / x.denominator

    angles = []
    for (left, right), sign_left in zip(boxes, signs):
        lo, hi = Fraction(left), Fraction(right)
        for _ in range(32):
            mid = (lo + hi) / 2
            y = _evaluate(poly, interval(mid))
            assert y.a > 0 or y.b < 0
            if (y.a > 0) == sign_left:
                lo = mid
            else:
                hi = mid
        half = iv.mpf([interval(lo).a, interval(hi).b]) / 2
        angles.append(iv.atan2(iv.sqrt(1 - half**2), half))
    return angles


def _phase_probe(beta):
    return [1, -1 - beta, 1 + beta, 1, -2]


def test_coupled_kernel_return_is_elliptic_and_nonresonant_through_degree_five():
    previous = iv.dps
    iv.dps = 65
    try:
        beta, normal, no_feedback, feedback = _interval_matrices(iv.mpf(1) / 8)
        angles = _isolate_angles(
            normal, [2, beta], [("-.39", "-.37"), (".36", ".39"), ("1.07", "1.09")]
        ) + _isolate_angles(
            no_feedback + feedback / 16,
            [beta, beta, 2],
            [
                ("-1.990", "-1.980"),
                ("-1.760", "-1.745"),
                ("-1.625", "-1.610"),
                ("-1.280", "-1.260"),
                ("1.735", "1.755"),
                ("1.935", "1.955"),
                ("1.975", "1.995"),
            ],
        )
        turns = [2 * j * iv.pi for j in range(-2, 3)]
        margin = iv.mpf("0.000002")
        count = 0
        for degree in range(1, 6):
            for support in combinations_with_replacement(range(len(angles)), degree):
                terms = [
                    len(list(copies)) * angles[j] for j, copies in groupby(support)
                ]
                for signs in product((-1, 1), repeat=len(terms) - 1):
                    total = terms[0] + sum(
                        s * term for s, term in zip(signs, terms[1:])
                    )
                    count += 1
                    for turn in turns:
                        excess = total - turn
                        assert excess.a > margin or excess.b < -margin
        assert count == 18182

        tangent = normal * iv.matrix([0] * 5 + _phase_probe(beta))
        copy_error, history_error = tangent[4] - tangent[3], tangent[1]
        assert iv.mpf("-1.73") < copy_error.a <= copy_error.b < iv.mpf("-1.71")
        assert iv.mpf("-.24") < history_error.a <= history_error.b < iv.mpf("-.22")
        next_mode = (
            tangent[0] + tangent[4] - tangent[3] - beta * tangent[1] + tangent[2]
        )
        c = 1 / (1 + 1 / beta**2)
        omega = 3 * iv.pi / (2 * iv.atan2(iv.sqrt(1 - c**2), c))
        initial_momentum = ((1 - beta) / (1 + beta) + (1 + beta) ** 2 - 2) / (1 - beta)
        peak_ratio = (omega * next_mode / initial_momentum) ** 2
        assert iv.mpf(".0062") < peak_ratio.a <= peak_ratio.b < iv.mpf(".0064")
    finally:
        iv.dps = previous


def test_coupled_kernel_pulse_disrupts_the_free_phase_exchange_and_exact_history():
    _, seed = prepared_restored_pentagon()
    model = InternalKernelPentagon(coupling=1 / 8)
    q = np.pad(seed.position, ((0, 0), (0, 1)))
    p = np.pad(seed.momentum, ((0, 0), (0, 1)))
    epsilon = 1e-5
    pulse = np.asarray(_phase_probe(model.carrier_mass))
    forced = p.copy()
    forced[:, 2] += epsilon * pulse
    extra = epsilon**2 * np.sum(pulse**2 / model.masses)
    clock = np.sqrt(seed.clock_momentum**2 - model.clock_mass * extra)
    initial = replace(seed, position=q, momentum=forced, clock_momentum=clock)
    np.testing.assert_allclose(forced.sum(axis=0), p.sum(axis=0), atol=2e-17, rtol=0)
    np.testing.assert_allclose(
        np.cross(q, forced).sum(axis=0), np.cross(q, p).sum(axis=0), atol=2e-17, rtol=0
    )

    arrival, first, _ = clock_return(initial, model, write_map=model.write_map)
    second = write_boundary(
        arrival,
        model.internal_energy,
        clock_mass=model.clock_mass,
        write_map=model.write_map,
    )
    assert first.crossed and second.crossed
    normal, omega = model._mode()
    initial_mode = normal @ first.state.position
    initial_mode_p = normal @ (first.state.momentum / model.masses[:, None])
    assert np.linalg.norm(initial_mode) < 2e-16
    free_peak = np.linalg.norm(initial_mode_p / omega) ** 2
    ratio = np.linalg.norm(normal @ second.state.position) ** 2 / free_peak
    assert 0.0062 < ratio < 0.0064
    assert -1.73 < (arrival.position[4, 2] - arrival.position[3, 2]) / epsilon < -1.71
    assert -0.24 < (arrival.position[1, 2] - q[0, 2]) / epsilon < -0.22


@pytest.mark.parametrize("coupling", [0, 1 / 8])
def test_planar_clock_term_matches_a_finite_difference_on_the_energy_section(coupling):
    model, seed = prepared_restored_pentagon()
    if coupling:
        model = InternalKernelPentagon(coupling=coupling)
    z0 = np.vstack((seed.position, seed.momentum))
    energy = model.internal_energy(
        seed.position, seed.momentum
    ) + seed.clock_momentum**2 / (2 * model.clock_mass)
    angle = 2 * np.pi / 5
    rotation = np.array(
        [[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]]
    )
    perturbations = np.eye(20).reshape((20, 10, 2))[:18].copy()
    for change in perturbations[10:]:
        change[-1] = -change[5:-1].sum(axis=0)

    def observed(change):
        q, p = np.split(z0 + change, 2)
        rotor = np.sqrt(2 * model.clock_mass * (energy - model.internal_energy(q, p)))
        state, _, _ = clock_return(
            replace(seed, position=q, momentum=p, clock_momentum=rotor),
            model,
            write_map=model.write_map,
        )
        return (np.vstack((state.position, state.momentum)) @ rotation).ravel()

    def central(step):
        return np.column_stack(
            [
                (observed(step * v) - observed(-step * v)) / (2 * step)
                for v in perturbations
            ]
        )

    # The coupled solver integrates a finite-amplitude relative orbit as well.
    # Use a larger difference and cancel its leading truncation error.
    difference = (4 * central(1e-4) - central(2e-4)) / 3 if coupling else central(1e-7)
    _, _, no_feedback, feedback = _interval_matrices(iv.mpf(coupling))
    matrix = np.array(
        [
            [float(entry.mid) for entry in row]
            for row in (no_feedback + feedback / 16).tolist()
        ]
    )
    np.testing.assert_allclose(
        difference,
        matrix @ perturbations.reshape((-1, 20)).T,
        atol=1e-7 if coupling else 4e-9,
        rtol=0,
    )
