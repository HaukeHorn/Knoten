"""Exercise the fixed gate's result flow with fixtures, never native trajectories."""

import json

import numpy as np
import pytest

import critical_native_gate as gate


REFERENCE = [[0.2377001678, 1.0718272959]]


def positions(variances):
    endpoints = np.sqrt(np.asarray(gate.STEPS) * np.asarray(variances))
    return np.broadcast_to(endpoints, (2, gate.COUNT, 2))


@pytest.mark.parametrize("free_factor,critical_factor,expected", [
    (1.0, 1.0, "pass"),
    (1.0, 1.5, "fail"),
    (1.5, None, "technical-inconclusive-free-control"),
])
def test_native_arm_order_and_summary(tmp_path, monkeypatch, free_factor, critical_factor, expected):
    calls = []

    def endpoint_fixture(eta):
        calls.append(eta)
        if eta == 0:
            return positions([free_factor * gate.H**2] * 2)
        assert critical_factor is not None
        return positions(np.array(REFERENCE[-1]) * critical_factor)

    monkeypatch.setattr(gate, "native_positions", endpoint_fixture)
    output = tmp_path / "gate"
    gate.run_native(output, REFERENCE)
    result = json.loads((output / "summary.json").read_text(encoding="utf-8"))
    assert result["outcome"] == expected
    assert calls == ([0.0] if critical_factor is None else [0.0, 4.0])
    assert (output / "free_positions.npy").is_file()
    assert (output / "critical_positions.npy").exists() == (critical_factor is not None)
    assert not (output / "summary.json.pending").exists()


def test_interrupted_critical_arm_has_no_summary(tmp_path, monkeypatch):
    def endpoint_fixture(eta):
        if eta == 0:
            return positions([gate.H**2] * 2)
        raise RuntimeError("synthetic interruption")

    monkeypatch.setattr(gate, "native_positions", endpoint_fixture)
    output = tmp_path / "gate"
    with pytest.raises(RuntimeError, match="synthetic interruption"):
        gate.run_native(output, REFERENCE)
    assert (output / "free_positions.npy").is_file()
    assert not (output / "summary.json").exists()


def test_launch_has_one_worker_and_fixed_deadline(tmp_path, monkeypatch):
    calls = []

    def capture(command, **kwargs):
        calls.append((command, kwargs))

    monkeypatch.setattr(gate, "run", capture)
    output = tmp_path / "not-launched"
    gate.run_bounded(output)
    [(command, options)] = calls
    assert command[-2:] == ["--native-worker", str(output.resolve())]
    assert options["timeout"] == 300 and options["check"]
    assert all(options["env"][name] == "1" for name in (
        "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"
    ))
    assert not output.exists()
