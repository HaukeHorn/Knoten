"""Fixed Gaussian controls for the open-space path comparison."""

import numpy as np
import pytest


@pytest.mark.parametrize("dim", [2, 3])
def test_entropy_of_first_nonzero_fifo_drift_matches_gaussian_moment(dim):
    # From an empty start the first force is at age one, after two writes.
    alpha, eta, epsilon, width = 0.05, 0.7, 0.32, 0.9
    weighted_gain = eta * alpha * (1 - alpha)
    nodes, weights = np.polynomial.hermite.hermgauss(16)
    square_radius = 2 * epsilon**2 * np.add.reduce(
        np.meshgrid(*([nodes**2] * dim), indexing="ij")
    )
    probabilities = np.multiply.reduce(
        np.meshgrid(*([weights / np.sqrt(np.pi)] * dim), indexing="ij")
    )
    squared_drift = (
        weighted_gain**2 * square_radius * np.exp(-square_radius / width**2) / width**4
    )
    # The next centered Gaussian innovation kills the linear likelihood term.
    entropy = np.sum(probabilities * squared_drift) / (2 * epsilon**2)
    expected = (
        weighted_gain**2
        * dim
        / (2 * width**4)
        * (1 + 2 * epsilon**2 / width**2) ** (-dim / 2 - 1)
    )
    assert entropy == pytest.approx(expected, rel=1e-10)


@pytest.mark.parametrize("dim", [2, 3])
def test_gaussian_occupation_square_respects_the_markov_return_bound(dim):
    # Use exp(-|x|^2/2) as a fixed nonnegative local probe.
    variance = 0.6
    j = np.arange(1, 97)
    one_time = (1 + variance * j) ** (-dim / 2)
    covariance = variance * np.minimum(j[:, None], j[None, :])
    determinant = (1 + variance * j[:, None]) * (1 + variance * j) - covariance**2
    two_time = determinant ** (-dim / 2)
    upper = np.triu_indices(j.size, k=1)
    gap = upper[1] - upper[0]
    np.testing.assert_array_less(
        two_time[upper], one_time[upper[0]] * one_time[gap - 1]
    )
    visits = one_time.sum()
    assert two_time.sum() <= visits + 2 * visits**2

    alpha = 1 / 64
    age_weights = alpha * (1 - alpha) ** j
    assert age_weights @ two_time @ age_weights <= alpha**2 * two_time.sum()
