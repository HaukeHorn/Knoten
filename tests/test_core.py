from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from emergenz_knoten import (
    SimulationConfig,  # noqa: E402
    ball_residence_statistics,
    covariance_dimension,
    double_gaussian_gradient,
    double_gaussian_potential,
    effective_double_gaussian_parameters,
    exponential_memory_weights,
    exponential_weights,
    fit_occupancy_scaling_window,
    gaussian_gradient,
    gaussian_potential,
    heat_trace_spectral_dimension,
    matched_local_stiffness_renormalization,
    occupancy_dimension,
    occupancy_local_slopes,
    residence_statistics,
    shape_statistics,
    spectral_dimension,
    repulsive_gaussian_gradient,
    simulate_finite_memory,
    simulate_finite_memory_numba,
    zero_mean_attractive_amplitude,
)
from emergenz_knoten.core import finite_memory_step, update_history  # noqa: E402


def test_covariance_dimension_synthetic_clouds() -> None:
    rng = np.random.default_rng(123)

    line = np.column_stack([np.linspace(-1, 1, 500), np.zeros(500), np.zeros(500)])
    assert 0.99 <= covariance_dimension(line) <= 1.01

    plane = np.column_stack([rng.normal(size=(1000, 2)), np.zeros(1000)])
    assert 1.8 <= covariance_dimension(plane) <= 2.2

    cloud = rng.normal(size=(2000, 3))
    assert 2.7 <= covariance_dimension(cloud) <= 3.1


def test_occupancy_dimension_line_is_finite() -> None:
    line = np.column_stack([np.linspace(0, 10, 1000), np.zeros(1000)])
    value = occupancy_dimension(line)
    assert np.isfinite(value)
    assert 0.7 <= value <= 1.3


def test_heat_trace_spectral_dimension_calibrates_circle() -> None:
    theta = np.linspace(0.0, 2.0 * np.pi, 240, endpoint=False)
    circle = np.column_stack((np.cos(theta), np.sin(theta)))

    result = heat_trace_spectral_dimension(circle)
    wide = heat_trace_spectral_dimension(circle, bandwidth_factor=4.0)

    assert result.valid_scaling
    assert 0.85 <= result.dimension <= 1.15
    assert result.log_width >= np.log(2.0)
    assert np.isclose(wide.bandwidth, 4.0 * result.bandwidth)
    assert np.isclose(spectral_dimension(circle), result.dimension)


def test_heat_trace_spectral_dimension_calibrates_flat_two_torus() -> None:
    axis = np.linspace(0.0, 2.0 * np.pi, 20, endpoint=False)
    angles = np.stack(np.meshgrid(axis, axis, indexing="ij"), axis=-1).reshape(-1, 2)
    torus = np.concatenate((np.cos(angles), np.sin(angles)), axis=1)

    result = heat_trace_spectral_dimension(torus)

    assert result.valid_scaling
    assert 1.8 <= result.dimension <= 2.5


def test_legacy_spectral_dimension_remains_available_for_reproduction() -> None:
    points = np.random.default_rng(321).normal(size=(300, 3))

    legacy = spectral_dimension(points, normalization="legacy_row")

    assert np.isfinite(legacy)


def test_spectral_dimension_rejects_invalid_parameters() -> None:
    points = np.random.default_rng(654).normal(size=(120, 2))

    for kwargs, expected in [
        ({"bandwidth_factor": 0.0}, "bandwidth_factor"),
        ({"eigen_count": 1}, "eigen_count"),
        ({"normalization": "row"}, "normalization"),
    ]:
        try:
            spectral_dimension(points, **kwargs)
        except ValueError as exc:
            assert expected in str(exc)
        else:
            raise AssertionError(f"expected ValueError for {expected}")


def test_shape_statistics_detects_weighted_center_and_roundness() -> None:
    points = np.array(
        [
            [-1.0, 0.0],
            [1.0, 0.0],
            [0.0, -1.0],
            [0.0, 1.0],
        ]
    )
    stats = shape_statistics(points, weights=[1.0, 1.0, 1.0, 3.0])

    assert np.allclose(stats["center"], [0.0, 1.0 / 3.0])
    assert stats["effective_dimension"] is not None
    assert 1.5 <= float(stats["effective_dimension"]) <= 2.0
    assert stats["axis_ratio_min_max"] is not None
    assert 0.5 <= float(stats["axis_ratio_min_max"]) <= 1.0


def test_shape_statistics_applies_weights_to_mean_radius() -> None:
    points = np.array([[0.0], [10.0]])
    weights = np.array([0.999, 0.001])
    stats = shape_statistics(points, weights=weights)

    assert np.isclose(stats["mean_radius"], 0.01998)
    assert np.isclose(stats["unweighted_mean_radius"], 5.0)


def test_shape_statistics_reports_ambient_and_intrinsic_axis_ratios() -> None:
    line = np.array([[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    plane = np.array(
        [[-1.0, -1.0, 0.0], [-1.0, 1.0, 0.0], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0]]
    )
    line_stats = shape_statistics(line)
    plane_stats = shape_statistics(plane)

    assert line_stats["axis_ratio_min_max"] == 0.0
    assert line_stats["axis_ratio_intrinsic_min_max"] == 1.0
    assert line_stats["axis_ratio_second_first"] == 0.0
    assert plane_stats["axis_ratio_min_max"] == 0.0
    assert plane_stats["axis_ratio_intrinsic_min_max"] == 1.0


def test_occupancy_scaling_window_skips_sample_saturation() -> None:
    scales = np.geomspace(0.001, 1.0, 10)
    counts = np.array([1000, 990, 920, 600, 129, 28, 6, 3, 2, 1], dtype=float)

    slopes = occupancy_local_slopes(scales, counts)
    assert slopes.shape == (9,)

    window = fit_occupancy_scaling_window(
        scales,
        counts,
        n_samples=1000,
        min_points=4,
        min_boxes=5,
        max_count_fraction=0.8,
    )

    assert window.start_index >= 3
    assert window.n_points >= 4
    assert window.valid_scaling
    assert 1.7 <= window.dimension <= 2.3
    assert window.r_squared >= 0.98


def test_residence_statistics_counts_repeated_voxels() -> None:
    points = np.array(
        [
            [0.1, 0.1],
            [0.2, 0.1],
            [0.3, 0.2],
            [3.0, 3.0],
            [3.1, 3.1],
            [3.2, 3.2],
        ]
    )
    stats = residence_statistics(points, voxel_size=1.0, min_visits=2)
    assert stats["knot_count"] == 2.0
    assert stats["max_residence"] >= 2.0


def test_ball_residence_statistics_counts_consecutive_inside_runs() -> None:
    points = np.array(
        [
            [0.0, 0.0],
            [0.2, 0.0],
            [0.4, 0.0],
            [2.0, 0.0],
            [0.3, 0.0],
            [0.1, 0.0],
        ],
        dtype=float,
    )

    stats = ball_residence_statistics(points, center=[0.0, 0.0], radius=0.5)

    assert stats["inside_count"] == 5
    assert stats["run_count"] == 2
    assert stats["mean_run_length"] == 2.5
    assert stats["max_run_length"] == 3
    assert np.isclose(stats["inside_fraction"], 5.0 / 6.0)


def test_exponential_weights_are_finite_memory() -> None:
    weights = exponential_weights(alpha=0.1, horizon=5)
    expected_sum = 1.0 - (1.0 - 0.1) ** 5
    assert np.all(weights > 0)
    assert abs(weights.sum() - expected_sum) < 1e-12


def test_exponential_memory_weights_allow_zero_memory_mass() -> None:
    weights = exponential_memory_weights(0.1, 5, memory_mass=0.0)
    assert np.all(weights == 0.0)


def test_exponential_memory_weights_scale_with_memory_mass() -> None:
    weights = exponential_memory_weights(0.1, 5, memory_mass=2.0)
    expected_sum = 2.0 * (1.0 - (1.0 - 0.1) ** 5)
    assert np.all(weights > 0)
    assert abs(weights.sum() - expected_sum) < 1e-12
    assert np.allclose(weights, 2.0 * exponential_weights(0.1, 5))


def test_gaussian_potential_finite_difference_matches_gradient() -> None:
    x = np.array([0.7, -0.2])
    memory = np.array([[0.0, 0.0], [0.4, -0.5]])
    weights = np.array([0.6, 0.3])
    step = 1e-6
    finite_difference = np.empty_like(x)
    for coordinate in range(x.size):
        offset = np.zeros_like(x)
        offset[coordinate] = step
        finite_difference[coordinate] = (
            gaussian_potential(
                x + offset,
                memory,
                weights,
                sigma=1.3,
                amplitude=2.0,
            )
            - gaussian_potential(
                x - offset,
                memory,
                weights,
                sigma=1.3,
                amplitude=2.0,
            )
        ) / (2.0 * step)

    gradient = gaussian_gradient(
        x,
        memory,
        weights,
        sigma=1.3,
        amplitude=2.0,
    )
    np.testing.assert_allclose(finite_difference, gradient, rtol=1e-9, atol=1e-10)


def test_double_gaussian_potential_and_gradient_share_attractive_sign() -> None:
    x = np.array([1.0, 0.0, 0.0])
    memory = np.zeros((1, 3))
    weights = np.ones(1)
    potential = double_gaussian_potential(
        x,
        memory,
        weights,
        sigma_rep=1.0,
        sigma_att=3.0,
        amplitude_rep=1.0,
        amplitude_att=35.0,
    )
    gradient = double_gaussian_gradient(
        x,
        memory,
        weights,
        sigma_rep=1.0,
        sigma_att=3.0,
        amplitude_rep=1.0,
        amplitude_att=35.0,
    )

    assert potential < 0.0
    assert -gradient[0] < 0.0
    assert gradient[1] == 0.0
    assert gradient[2] == 0.0


def test_gaussian_gradient_is_potential_gradient_toward_memory() -> None:
    x = np.array([1.0, 0.0])
    memory = np.array([[0.0, 0.0]])
    weights = np.array([1.0])
    grad = gaussian_gradient(x, memory, weights, sigma=1.0, amplitude=1.0)
    assert grad[0] < 0.0
    assert grad[1] == 0.0


def test_repulsive_gaussian_gradient_points_away_from_memory() -> None:
    x = np.array([1.0, 0.0])
    memory = np.array([[0.0, 0.0]])
    weights = np.array([1.0])
    grad = repulsive_gaussian_gradient(x, memory, weights, sigma=1.0, amplitude=1.0)
    assert grad[0] > 0.0
    assert grad[1] == 0.0


def test_zero_mean_attractive_amplitude_cancels_unnormalized_gaussian_integrals() -> (
    None
):
    amplitude = zero_mean_attractive_amplitude(
        dim=3,
        sigma_rep=1.0,
        sigma_att=1.5,
        amplitude_rep=1.0,
    )

    assert np.isclose(amplitude, 1.0 / (1.5**3))
    assert np.isclose(1.0 * 1.0**3, amplitude * 1.5**3)


def test_matched_local_stiffness_renormalization_preserves_curvature_scale() -> None:
    factor = matched_local_stiffness_renormalization(3)
    raw_stiffness = 1.0 / (1.0**2)
    effective_sigma = np.sqrt(2.0)
    effective_amplitude = factor * (1.0 / effective_sigma) ** 3
    effective_stiffness = effective_amplitude / (effective_sigma**2)

    assert np.isclose(factor, 2.0**2.5)
    assert np.isclose(effective_stiffness, raw_stiffness)


def test_effective_matched_deposition_convolves_each_gaussian_component() -> None:
    params = effective_double_gaussian_parameters(
        dim=3,
        sigma_rep=1.0,
        sigma_att=3.0,
        amplitude_rep=1.0,
        amplitude_att=0.35,
        deposition_kernel="matched_gaussian",
    )

    assert np.isclose(params["sigma_rep"], np.sqrt(2.0))
    assert np.isclose(params["sigma_att"], 3.0 * np.sqrt(2.0))
    assert np.isclose(params["amplitude_rep"], 2.0**-1.5)
    assert np.isclose(params["amplitude_att"], 0.35 * 2.0**-1.5)


def test_delta_deposition_preserves_default_double_gradient() -> None:
    x = np.array([1.0, 0.0, 0.0])
    memory = np.array([[0.0, 0.0, 0.0]])
    weights = np.array([1.0])

    default = double_gaussian_gradient(
        x,
        memory,
        weights,
        sigma_rep=1.0,
        sigma_att=3.0,
        amplitude_rep=1.0,
        amplitude_att=0.35,
    )
    explicit_delta = double_gaussian_gradient(
        x,
        memory,
        weights,
        sigma_rep=1.0,
        sigma_att=3.0,
        amplitude_rep=1.0,
        amplitude_att=0.35,
        deposition_kernel="delta",
    )

    assert np.allclose(default, explicit_delta)


def test_gaussian_deposition_modes_run_in_reference_simulation() -> None:
    matched = SimulationConfig(
        steps=40,
        dim=3,
        alpha=0.1,
        sample_every=10,
        max_memory=20,
        deposition_kernel="matched_gaussian",
    )
    finite = SimulationConfig(
        steps=40,
        dim=3,
        alpha=0.1,
        sample_every=10,
        max_memory=20,
        deposition_kernel="gaussian",
        deposition_sigma=0.5,
    )

    assert simulate_finite_memory(matched, seed=11)["samples"].shape == (4, 3)
    assert simulate_finite_memory(finite, seed=11)["samples"].shape == (4, 3)


def test_reference_simulation_runs() -> None:
    cfg = SimulationConfig(steps=200, dim=3, alpha=0.05, sample_every=10, max_memory=50)
    result = simulate_finite_memory(cfg, seed=42)
    samples = result["samples"]
    assert samples.shape == (20, 3)
    assert np.isfinite(samples).all()


def test_radial_euler_mapping_matches_native_post_write_start() -> None:
    horizon = 3
    cfg = SimulationConfig(
        steps=7,
        dim=2,
        alpha=0.32,
        eta=0.45,
        epsilon=0.3,
        memory_mass=1.3,
        sigma_rep=0.7,
        sigma_att=1.4,
        amplitude_rep=0.9,
        amplitude_att=0.6,
        sample_every=1,
        max_memory=horizon,
    )
    h = 0.37
    decay = -np.log(1 - cfg.alpha) / h
    weight_scale = cfg.eta * cfg.memory_mass * cfg.alpha / h**2
    sigma = cfg.epsilon / np.sqrt(h)
    innovations = np.random.default_rng(42).standard_normal((cfg.steps, cfg.dim))

    # The source starts with the native first recorded mark, not native x_0.
    positions = [cfg.epsilon * innovations[0]]
    for xi in innovations[1:]:
        x = positions[-1]
        drift = np.zeros(cfg.dim)
        for age, past in enumerate(reversed(positions[-horizon:])):
            delta = past - x
            r = np.linalg.norm(delta)
            if r == 0.0:
                continue
            radial_force = r * (
                cfg.amplitude_att / cfg.sigma_att**2 * np.exp(-0.5 * (r / cfg.sigma_att) ** 2)
                - cfg.amplitude_rep / cfg.sigma_rep**2 * np.exp(-0.5 * (r / cfg.sigma_rep) ** 2)
            )
            drift += weight_scale * np.exp(-decay * age * h) * radial_force * (delta / r)
        positions.append(x + h**2 * drift + sigma * np.sqrt(h) * xi)

    actual = simulate_finite_memory(cfg, seed=42)["samples"]
    np.testing.assert_allclose(actual, positions, rtol=0.0, atol=2e-15)
    np.testing.assert_allclose(
        actual[:2], np.cumsum(cfg.epsilon * innovations[:2], axis=0)
    )
    assert np.linalg.norm(actual[2] - actual[1] - cfg.epsilon * innovations[2]) > 1e-4


def test_native_transverse_drift_needs_a_noncollinear_older_point() -> None:
    position = np.array([0.0, 0.0])
    config = SimulationConfig(
        dim=2, eta=4.0, epsilon=0.0, alpha=0.5,
        amplitude_rep=1.0, sigma_rep=1.0, amplitude_att=0.0,
    )
    straight = np.exp(-0.5)
    older = 0.5 * np.exp(-1.0)
    for sign in (-1, 1):
        history = np.array([[0.0, 0.0], [-1.0, 0.0], [-1.0, sign]])
        for horizon, expected in (
            (2, [straight, 0.0]),
            (3, [straight + older, -sign * older]),
        ):
            weights = exponential_memory_weights(config.alpha, horizon)
            actual = finite_memory_step(
                position, history[:horizon], weights, config,
                rng=np.random.default_rng(42),
            )
            np.testing.assert_allclose(actual, expected, rtol=0.0, atol=2e-15)
            if horizon == 3:
                shifted, _ = update_history(history.copy(), actual, horizon)
                next_position = finite_memory_step(
                    actual, shifted, weights, config, rng=np.random.default_rng(42),
                )
                newest_step = actual - position
                next_step = next_position - actual
                first_turn = newest_step[1]  # The incoming step was (1, 0).
                second_turn = np.linalg.det([newest_step, next_step])
                older_lag = actual - history[1]
                factor = config.eta * weights[2] * np.exp(-0.5 * (older_lag @ older_lag))
                assert first_turn * second_turn < 0.0
                np.testing.assert_allclose(second_turn, -factor * first_turn, atol=2e-15)


def test_zero_memory_mass_matches_eta_zero_for_same_seed() -> None:
    base = SimulationConfig(
        steps=100,
        dim=2,
        alpha=0.1,
        memory_mass=0.0,
        eta=0.15,
        sample_every=10,
        max_memory=20,
    )
    eta_zero = SimulationConfig(
        steps=100,
        dim=2,
        alpha=0.1,
        memory_mass=1.0,
        eta=0.0,
        sample_every=10,
        max_memory=20,
    )

    zero_mass_result = simulate_finite_memory(base, seed=123)
    eta_zero_result = simulate_finite_memory(eta_zero, seed=123)

    assert np.allclose(zero_mass_result["samples"], eta_zero_result["samples"])
    assert np.all(zero_mass_result["weights"] == 0.0)


def test_alpha_one_matches_zero_memory_mass_for_same_seed() -> None:
    alpha_one = SimulationConfig(
        steps=100,
        dim=3,
        alpha=1.0,
        memory_mass=1.0,
        eta=0.15,
        sample_every=10,
        max_memory=20,
    )
    zero_mass = SimulationConfig(
        steps=100,
        dim=3,
        alpha=0.1,
        memory_mass=0.0,
        eta=0.15,
        sample_every=10,
        max_memory=20,
    )

    alpha_one_result = simulate_finite_memory(alpha_one, seed=456)
    zero_mass_result = simulate_finite_memory(zero_mass, seed=456)

    assert np.allclose(alpha_one_result["samples"], zero_mass_result["samples"])


def test_finite_memory_step_accepts_seeded_rng() -> None:

    cfg = SimulationConfig(dim=2, epsilon=0.1)
    x = np.zeros(2)
    history = np.zeros((0, 2))
    weights = np.zeros(0)
    rng1 = np.random.default_rng(7)
    rng2 = np.random.default_rng(7)

    assert np.allclose(
        finite_memory_step(x, history, weights, cfg, rng=rng1),
        finite_memory_step(x, history, weights, cfg, rng=rng2),
    )


def test_simulation_config_rejects_invalid_scales_and_horizon() -> None:
    invalid_cases = [
        ({"sigma_rep": 0.0}, "sigma_rep"),
        ({"sigma_att": 0.0}, "sigma_att"),
        ({"memory_factor": 0.0}, "memory_factor"),
        ({"memory_mass": -1.0}, "memory_mass"),
        ({"deposition_kernel": "gaussian"}, "deposition_sigma"),
        ({"deposition_kernel": "delta", "deposition_sigma": 1.0}, "deposition_sigma"),
        (
            {"deposition_kernel": "matched_gaussian", "deposition_sigma": 1.0},
            "deposition_sigma",
        ),
        ({"burn_in": -1}, "burn_in"),
        ({"burn_in": 10}, "burn_in"),
        ({"epsilon": float("nan")}, "epsilon"),
        ({"eta": float("inf")}, "eta"),
        ({"amplitude_rep": float("nan")}, "amplitudes"),
        ({"amplitude_att": float("inf")}, "amplitudes"),
        ({"steps": 10.5}, "steps"),
    ]
    for kwargs, expected in invalid_cases:
        cfg = SimulationConfig(**{"steps": 10, **kwargs})
        try:
            simulate_finite_memory(cfg, seed=1)
        except ValueError as exc:
            assert expected in str(exc)
        else:
            raise AssertionError(f"expected ValueError for {expected}")


def test_numba_reference_simulation_runs() -> None:
    try:
        import numba  # noqa: F401
    except ImportError:
        return

    cfg = SimulationConfig(steps=100, dim=2, alpha=0.05, sample_every=10, max_memory=50)
    result = simulate_finite_memory_numba(cfg, seed=42)
    assert result["samples"].shape == (10, 2)
    assert np.isfinite(result["samples"]).all()
    assert result["memory"].shape[1] == 2
    assert result["weights"].shape[0] == result["memory"].shape[0]


def test_numba_wrapper_reuses_config_validation() -> None:
    try:
        import numba  # noqa: F401
    except ImportError:
        return

    cfg = SimulationConfig(steps=10, sigma_rep=0.0)
    try:
        simulate_finite_memory_numba(cfg, seed=42)
    except ValueError as exc:
        assert "sigma_rep" in str(exc)
    else:
        raise AssertionError("expected numba wrapper to validate sigma_rep")


if __name__ == "__main__":
    test_covariance_dimension_synthetic_clouds()
    test_occupancy_dimension_line_is_finite()
    test_shape_statistics_detects_weighted_center_and_roundness()
    test_residence_statistics_counts_repeated_voxels()
    test_exponential_weights_are_finite_memory()
    test_exponential_memory_weights_allow_zero_memory_mass()
    test_exponential_memory_weights_scale_with_memory_mass()
    test_zero_memory_mass_matches_eta_zero_for_same_seed()
    test_reference_simulation_runs()
    test_finite_memory_step_accepts_seeded_rng()
    test_simulation_config_rejects_invalid_scales_and_horizon()
    test_numba_reference_simulation_runs()
    test_numba_wrapper_reuses_config_validation()
    print("core tests ok")
