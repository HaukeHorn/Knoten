"""Use fixed directed histories to verify the averaged alignment response."""

import numpy as np

from emergenz_knoten.core import SimulationConfig
from emergenz_knoten.kernels import exponential_memory_weights, gaussian_gradient
from emergenz_knoten.vector_memory import (
    VectorMemoryConfig,
    alignment_history_head_jacobian,
    vector_memory_force,
)
from experiments.current.reference.fifo_4d_spin_projection import GENERATORS


_CYCLE = (0, 6, 0, 2, 4, 2, 0, 5, 3, 5, 7, 1, 7, 5, 4, 6, 4, 1, 3, 6, 7, 2, 3, 1, 0)
_DECAY = np.exp(-0.5)
_ETA_SCALAR, _ETA_VECTOR = 16 / (3 * _DECAY), 12 * np.sqrt(2) / _DECAY


def _readout_jacobian(path):
    positions = path[1:]
    directions = np.diff(path, axis=0) / np.sqrt(2)
    weights = np.full(len(positions), 1.0 / len(positions))

    def update(x):
        return (
            x
            - _ETA_SCALAR
            * gaussian_gradient(x, positions, weights, sigma=1.0, amplitude=-1.0)
            + _ETA_VECTOR
            * vector_memory_force(x, positions, directions, weights, sigma=1.0)
        )

    np.testing.assert_allclose(update(np.zeros(4)), 0.0, rtol=0, atol=1e-14)
    step = 1e-5
    return np.column_stack(
        [(update(step * e) - update(-step * e)) / (2 * step) for e in np.eye(4)]
    )


def test_same_positions_different_oriented_axes_and_closed_tangent_loop():
    e1, e2, e3, e4 = np.eye(4)
    sites = np.vstack((np.eye(4), -np.eye(4)))
    path_z = sites[list(_CYCLE)]
    transform = np.column_stack((e1, e4, e3, -e2))
    path_x = path_z @ transform.T
    axes = []
    for path, generator in (
        (path_x, GENERATORS[0]),
        (path_z, GENERATORS[2]),
        (path_x[::-1], -GENERATORS[0]),
        (path_z[::-1], -GENERATORS[2]),
    ):
        for site in sites:
            assert np.count_nonzero(np.all(path[1:] == site, axis=1)) == 3
        np.testing.assert_array_equal(np.sum(np.diff(path, axis=0) ** 2, axis=1), 2)
        jacobian = _readout_jacobian(path)
        np.testing.assert_allclose(jacobian, generator, rtol=0, atol=2e-9)
        axes.append(jacobian)

    ax, az, minus_ax, minus_az = axes
    np.testing.assert_allclose(
        ax @ az @ minus_ax @ minus_az, -np.eye(4), rtol=0, atol=8e-9
    )


def test_finite_geometric_history_matches_head_block_with_self_orientation():
    alpha = 1 / 512
    old_count = 24 * 128
    horizon = old_count + 1
    sites = np.vstack((np.eye(4), -np.eye(4)))
    newest_first = sites[list(_CYCLE[1:])][::-1]
    older_points = newest_first[np.arange(horizon) % len(newest_first)]
    history = np.vstack((np.zeros(4), older_points))
    config = VectorMemoryConfig(
        scalar=SimulationConfig(
            dim=4,
            epsilon=0,
            eta=_ETA_SCALAR,
            alpha=alpha,
            max_memory=horizon,
            memory_factor=8,
            amplitude_rep=0,
            sigma_att=1,
            amplitude_att=1,
        ),
        eta_vector=_ETA_VECTOR,
    )
    actual = alignment_history_head_jacobian(history, config)[0]
    positions = older_points[:-1]
    directions = (positions - older_points[1:]) / np.sqrt(2)
    weights = exponential_memory_weights(alpha, horizon)[1:]
    identity = np.eye(4)
    hessian = _DECAY * (
        weights.sum() * identity - positions.T @ (weights[:, None] * positions)
    )
    field_derivative = _DECAY * (directions.T @ (weights[:, None] * positions))
    field_derivative += alpha * (identity - np.outer(positions[0], positions[0]))
    expected = identity - _ETA_SCALAR * hessian + _ETA_VECTOR * field_derivative
    np.testing.assert_allclose(actual, expected, rtol=0, atol=3e-13)

    phase_weights = weights.reshape(-1, 24).sum(axis=0)
    bound = _DECAY * (_ETA_SCALAR + _ETA_VECTOR) * np.abs(phase_weights - 1 / 24).sum()
    bound += _ETA_VECTOR * alpha
    assert np.linalg.norm(actual - GENERATORS[2], ord=2) <= bound
