"""Algebraic checks of the local rank-two response and the rank-one foil."""

import numpy as np
import pytest


def _bump(distance, radius):
    profile = np.zeros_like(distance)
    inside = np.abs(distance) < radius
    profile[inside] = np.exp(-1 / (1 - (distance[inside] / radius) ** 2))
    return profile


@pytest.mark.parametrize("relative_survival", [1.0, 0.5])
def test_local_source_and_detector_projections_retain_two_modes(relative_survival):
    x = 2 * np.pi * np.arange(1024) / 1024
    a = (x + np.pi) % (2 * np.pi) - np.pi
    b = (np.pi - x + np.pi) % (2 * np.pi) - np.pi
    slopes = np.stack((2 * np.cos(2 * x), np.cos(x)))
    prep = np.stack((_bump(a, 0.35), _bump(b, 0.35)))
    probe = np.stack((_bump(a, 0.21), _bump(b, 0.21)))
    inputs = slopes @ prep.T / x.size
    outputs = probe @ slopes.T / x.size

    np.testing.assert_allclose(inputs[:, 1], inputs[:, 0] * [1, -1], atol=1e-14)
    np.testing.assert_allclose(outputs[1], outputs[0] * [1, -1], atol=1e-14)
    assert (inputs[:, 0] > 0).all() and (outputs[0] > 0).all()

    diagonal = np.diag([1, relative_survival])
    response = outputs @ diagonal @ inputs
    common = outputs[0, 0] * inputs[0, 0]
    relative = outputs[0, 1] * inputs[1, 0] * relative_survival
    assert np.linalg.det(response) == pytest.approx(4 * common * relative)
    contrast = np.linalg.solve(response, response @ [0.2, -0.3])
    np.testing.assert_allclose(contrast, [0.2, -0.3], atol=1e-14)

    phase_only = outputs @ np.diag([1, 0]) @ inputs
    assert abs(np.linalg.det(phase_only)) < 1e-18
    assert phase_only[1, 0] > 0


def test_projected_model_retains_the_mean_and_damps_the_difference():
    rate, t = 0.07, 3.0
    unit_modes = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    generator = unit_modes @ np.diag([0, -rate]) @ unit_modes.T
    expected = rate / 2 * np.array([[-1, 1], [1, -1]])
    np.testing.assert_allclose(generator, expected)

    response = unit_modes @ np.diag([1, np.exp(-rate * t)]) @ unit_modes.T
    first = np.array([0.6, -0.2])
    projected = response @ first
    assert projected.mean() == pytest.approx(first.mean())
    assert np.diff(projected).item() == pytest.approx(
        np.diff(first).item() * np.exp(-rate * t)
    )
