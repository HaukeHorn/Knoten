"""Separate temporal age contrast, geometry, and the inertial monopole."""

from math import cos, pi

import numpy as np
import pytest

from experiments.current.reference.fifo_galilean_pentagon import (
    prepared_restored_pentagon,
)
from experiments.current.reference.fifo_pentagon_source import (
    age_transfer,
    circular_source_moments,
    cut_transport_mode,
)


@pytest.fixture(scope="module")
def orbit_samples():
    model, cut = prepared_restored_pentagon()
    q, p = model.write_map(cut.position, cut.momentum)
    nodes, weights = np.polynomial.legendre.leggauss(48)
    phase = (nodes + 1) / 2
    flight = np.array([model.flight(q, p, t * model.period)[0] for t in phase])
    rows = flight[..., 0] + 1j * flight[..., 1]
    turns = np.exp(2j * pi * np.arange(5) / 5)
    orbit = turns[:, None, None] * rows[None, :, :]
    positions = np.stack((orbit.real, orbit.imag), axis=-1)
    return model, positions, (np.arange(5)[:, None] + phase) / 5, weights / 10


def test_age_contrast_cancels_the_entire_static_source_not_the_time_dependence(
    orbit_samples,
):
    _, positions, phase, weights = orbit_samples
    records = positions[:, :, 1:-1]
    probe = records - [0.013, -0.020]
    response = np.exp(-np.square(probe / 0.025).sum(axis=-1) / 2)
    age_weights = np.array([1.0, 0.0, -1.0])
    signals = {}
    for harmonic in (0, 1, 2, 5):
        Fourier = np.einsum(
            "t,nt,nta->a", weights, np.exp(-2j * pi * harmonic * phase), response
        )
        expected = Fourier[0] * np.array(
            [age_transfer(np.eye(3)[i], harmonic) for i in range(3)]
        )
        np.testing.assert_allclose(Fourier, expected, atol=2e-14, rtol=0)
        signals[harmonic] = Fourier @ age_weights
        assert signals[harmonic] == pytest.approx(
            Fourier[0] * age_transfer(age_weights, harmonic), abs=2e-14
        )
    assert abs(signals[0]) < 2e-14
    assert abs(signals[5]) < 2e-14
    assert abs(signals[1]) > 1e-3


def test_analytic_second_moment_is_the_continuous_mean_and_has_no_out_of_plane_part(
    orbit_samples,
):
    model, positions, _, weights = orbit_samples
    centers = np.einsum("i,ntid->ntd", model.masses, positions) / model.masses.sum()
    relative = positions - centers[:, :, None, :]
    tensor = np.einsum("t,i,ntia,ntib->ab", weights, model.masses, relative, relative)
    moments = circular_source_moments()
    assert moments.mean_second_moment > 0.001
    np.testing.assert_allclose(
        tensor, np.eye(2) * moments.mean_second_moment / 2, rtol=0, atol=3e-16
    )


def test_size_and_rotor_energy_vary_independently_of_inertial_mass():
    model, seed = prepared_restored_pentagon()
    nominal = circular_source_moments()
    twice_radius = circular_source_moments(radius=0.08)
    heavier_clock = circular_source_moments(clock_mass=32)
    assert (
        twice_radius.inertial_mass
        == nominal.inertial_mass
        == heavier_clock.inertial_mass
    )
    assert twice_radius.mean_second_moment == pytest.approx(
        4 * nominal.mean_second_moment, abs=1e-15
    )
    assert twice_radius.mechanical_rest_energy == pytest.approx(
        4 * nominal.mechanical_rest_energy, abs=1e-15
    )
    assert twice_radius.rotor_energy == nominal.rotor_energy
    assert heavier_clock.rotor_energy == 2 * nominal.rotor_energy
    assert heavier_clock.mechanical_rest_energy == nominal.mechanical_rest_energy
    assert heavier_clock.mean_second_moment == nominal.mean_second_moment
    large_clock, other = prepared_restored_pentagon(clock_mass=32)
    np.testing.assert_array_equal(other.position, seed.position)
    np.testing.assert_array_equal(other.momentum, seed.momentum)
    assert (
        large_clock.clock_mass / other.clock_momentum
        == model.clock_mass / seed.clock_momentum
    )

    boost = np.array([0.07, -0.17])
    for _, cut in (prepared_restored_pentagon(), prepared_restored_pentagon(0.08)):
        boosted_energy = model.internal_energy(
            cut.position, cut.momentum + model.masses[:, None] * boost
        )
        change = boosted_energy - model.internal_energy(cut.position, cut.momentum)
        assert change == pytest.approx(
            nominal.inertial_mass * (boost @ boost) / 2, abs=2e-15
        )


def test_shape_source_jumps_at_an_energy_neutral_write():
    model, seed = prepared_restored_pentagon()
    q, p = model.write_map(seed.position, seed.momentum)
    masses = model.masses

    def moment(positions):
        center = masses @ positions / masses.sum()
        return masses @ np.square(positions - center).sum(axis=1)

    expected_jump = 2 * model.carrier_mass * 0.04**2 * (1 - cos(6 * pi / 5))
    assert expected_jump > 0.0035
    assert moment(q) - moment(seed.position) == pytest.approx(expected_jump, abs=2e-16)
    assert model.internal_energy(q, p) == pytest.approx(
        model.internal_energy(seed.position, seed.momentum), abs=2e-15
    )


def test_local_continuity_needs_a_cut_flux_despite_unmoved_mass_center():
    model, seed = prepared_restored_pentagon()
    before = seed.position
    after, _ = model.write_map(before, seed.momentum)
    masses = model.masses
    k = np.array([7.0, -3.0])
    delta = masses @ (np.exp(-1j * (after @ k)) - np.exp(-1j * (before @ k)))
    flux = cut_transport_mode(before, after, masses, k)
    assert abs(delta) > 1e-3
    assert -1j * (k @ flux) == pytest.approx(delta, abs=2e-16)
    np.testing.assert_allclose(
        cut_transport_mode(before, after, masses, np.zeros(2)), 0, atol=2e-16
    )
