"""Fixed frozen-history checks for rotation contrasts and loop deformation."""

import numpy as np
from scipy.optimize import brentq

from emergenz_knoten.kernels import (
    exponential_memory_weights,
    gaussian_gradient,
    gaussian_hessian,
)
from experiments.current.reference.fifo_4d_spin_projection import GENERATORS


def _balanced_offsets(weights, strength):
    def radii(force):
        return np.array(
            [
                brentq(lambda r: weight * r * np.exp(-r**2 / 2) - force, 0, 0.5)
                for weight in weights
            ]
        )

    force = brentq(lambda t: t * radii(t).sum() - strength, 0, 0.4 * min(weights))
    return radii(force) * np.array([1.0, -1.0])


def test_frozen_gaussian_reads_give_two_axes_but_no_orthogonal_loop():
    weights = exponential_memory_weights(0.25, 5)[1:]
    strength = 0.01
    eta = 0.4
    offsets = np.concatenate(
        [_balanced_offsets(pair, strength) for pair in weights.reshape(2, 2)]
    )
    e1, e2, e3, e4 = np.eye(4)
    planes = (
        np.array([e1, e3]),
        np.array([e1 + e2, e3 - e4]) / np.sqrt(2),
        np.array([e1 + e4, e3 + e2]) / np.sqrt(2),
    )
    responses = []
    for plane in planes:
        memory = offsets[:, None] * np.repeat(plane, 2, axis=0)
        kernel = dict(sigma=1.0, amplitude=-1.0)
        np.testing.assert_allclose(
            gaussian_gradient(np.zeros(4), memory, weights, **kernel), 0.0, atol=1e-12
        )
        hessian = gaussian_hessian(np.zeros(4), memory, weights, **kernel)
        response = np.eye(4) - eta * hessian
        assert np.min(np.linalg.eigvalsh(response)) > 0
        responses.append(response)

    base, z_response, x_response = responses
    for readout, generator in (
        (z_response, GENERATORS[2]),
        (x_response, GENERATORS[0]),
    ):
        forward, reverse = base @ readout, readout @ base
        np.testing.assert_allclose(
            forward - reverse, 0.5 * (eta * strength) ** 2 * generator, atol=1e-13
        )
        loop = np.linalg.solve(reverse.T, forward.T).T
        assert np.linalg.norm(loop.T @ loop - np.eye(4)) > 1e-10
