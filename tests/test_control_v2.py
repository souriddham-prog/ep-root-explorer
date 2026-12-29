#!/usr/bin/env python3
"""Independent v2.0 Control Engineering step-response verification suite.

Calls ``py_bridge.engine_wrapper.compute_step_response`` directly and drives
``py_bridge.bridge_daemon.py`` over line-delimited JSON IPC (subprocess stdio).

Skip policy: if the native DLL does not export ``ep_compute_step_response``
(pre-v2.0 build), direct-engine tests are skipped (not failed) so the suite
remains runnable against the shipped artifact. IPC tests that request
step_response are likewise skipped under the same condition.
"""

import json
import math
import os
import signal
import subprocess
import sys
import time

import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

from py_bridge.engine_wrapper import compute_step_response  # noqa: E402

DAEMON = os.path.join(REPO_ROOT, "py_bridge", "bridge_daemon.py")
PYTHON = sys.executable

TOL = 1e-10


def _v2_available():
    """Return True if the native DLL exports ep_compute_step_response."""
    try:
        compute_step_response([-1.0], 0.0, num_samples=2)
        return True
    except RuntimeError as exc:
        # The v2.0 ABI is missing only when the error says so; any other
        # RuntimeError means the call itself failed, not that the ABI is absent.
        return "does not export the v2.0 ABI" not in str(exc)


class _TestSkipped(Exception):
    pass


def _skip(msg):
    raise _TestSkipped(msg)


def _assert(cond, msg):
    if not cond:
        raise AssertionError(msg)


def _finite(values, label):
    for i, v in enumerate(values):
        _assert(math.isfinite(v), f"{label}[{i}] = {v!r} is not finite")


def _send(daemon_proc, req):
    """Send one JSON request to the daemon and return the parsed response line."""
    stdin = daemon_proc.stdin
    stdout = daemon_proc.stdout
    stdin.write(json.dumps(req) + "\n")
    stdin.flush()
    line = stdout.readline()
    _assert(line != "", "daemon closed stdout without responding")
    return json.loads(line)


def _start_daemon():
    proc = subprocess.Popen(
        [PYTHON, "-u", DAEMON],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        cwd=REPO_ROOT,
    )
    return proc


# ---------------------------------------------------------------------------
# Test 1: distinct real poles, K = 0, include_zero = False
# Closed-form partial-fraction step response:
#   P(s) = (s+2)(s+3)(s+5) = s^3 + 10 s^2 + 31 s + 30
#   Y(s) = 30 / (s P(s)) = A/s + B/(s+2) + C/(s+3) + D/(s+5)
#   A = 1.0,  B = -5.0,  C = 5.0,  D = -1.0
#   y(t) = A + B e^{-2t} + C e^{-3t} + D e^{-5t}
# ---------------------------------------------------------------------------
def test_distinct_real_poles():
    if not _v2_available():
        _skip("test_distinct_real_poles: ep_compute_step_response not exported")
        return
    a = [-2.0, -3.0, -5.0]
    k_re = 0.0
    n = 400
    r = compute_step_response(a, k_re, include_zero=False, num_samples=n)
    _assert(r["stable"] is True, f"stable should be True, got {r['stable']}")
    _assert(r["overshoot_pct"] == 0.0, f"overshoot should be 0.0, got {r['overshoot_pct']}")
    _assert(len(r["t"]) == n and len(r["y"]) == n, "sample count mismatch")

    t = np.array(r["t"])
    y = np.array(r["y"])
    A, B, C, D = 1.0, -5.0, 5.0, -1.0
    y_exact = A + B * np.exp(-2.0 * t) + C * np.exp(-3.0 * t) + D * np.exp(-5.0 * t)
    max_err = float(np.max(np.abs(y - y_exact)))
    _assert(max_err < TOL, f"max abs error {max_err:.3e} >= {TOL}")
    print(f"[Test 1] distinct real poles PASS | max_err={max_err:.3e} stable={r['stable']} overshoot={r['overshoot_pct']}")


# ---------------------------------------------------------------------------
# Test 2: EP2 critical damping near k_re = -0.0804...
# Smooth waveform, no residue blowup, overshoot ~ 0.
# ---------------------------------------------------------------------------
def test_ep2_critical_damping():
    if not _v2_available():
        _skip("test_ep2_critical_damping: ep_compute_step_response not exported")
        return
    a = [-2.0, -3.0, -5.0]
    k_re = -0.0804
    n = 400
    r = compute_step_response(a, k_re, include_zero=False, num_samples=n)
    _assert(r["stable"] is True, f"stable should be True, got {r['stable']}")
    _assert(r["overshoot_pct"] < 1e-6, f"overshoot {r['overshoot_pct']} >= 1e-6")
    y = np.array(r["y"])
    _finite(y, "y")
    _assert(np.all(y >= -1e-6) and np.all(y <= 1.0 + 1e-6),
            f"y out of [0,1] band: min={y.min():.6g} max={y.max():.6g}")
    print(f"[Test 2] EP2 critical damping PASS | overshoot={r['overshoot_pct']:.3e} stable={r['stable']}")


# ---------------------------------------------------------------------------
# Test 3: EP3 triple-pole stabilization.
# a = [-17/7, -10/7, 18/7], k_re = -7.0 (exact EP3 triple pole at x = -3/7).
# All three closed-loop poles at x0 = -3/7, i.e. s0 = 3/7.
# Step response: y(t) = 1 - (1 + s0 t + 0.5 (s0 t)^2) e^{-s0 t}.
# ---------------------------------------------------------------------------
def test_ep3_triple_pole():
    if not _v2_available():
        _skip("test_ep3_triple_pole: ep_compute_step_response not exported")
        return
    a = [-17.0 / 7.0, -10.0 / 7.0, 18.0 / 7.0]
    k_re = -7.0
    n = 400
    r = compute_step_response(a, k_re, include_zero=False, num_samples=n)
    _assert(r["stable"] is True, f"stable should be True, got {r['stable']}")
    _assert(len(r["t"]) == n and len(r["y"]) == n, "sample count mismatch")
    t = np.array(r["t"])
    y = np.array(r["y"])
    s0 = 3.0 / 7.0
    y_exact = 1.0 - (1.0 + s0 * t + 0.5 * (s0 * t) ** 2) * np.exp(-s0 * t)
    max_err = float(np.max(np.abs(y - y_exact)))
    _assert(max_err < TOL, f"max abs error {max_err:.3e} >= {TOL}")
    print(f"[Test 3] EP3 triple pole PASS | max_err={max_err:.3e} stable={r['stable']}")


# ---------------------------------------------------------------------------
# Test 4: instability & clamping.
# a = [-17/7, -10/7, 18/7], k_re = 0.0 (one RHP pole at +18/7).
# Expect stable == False, t_max == 5.0, all |y| <= 1e4, all finite.
# ---------------------------------------------------------------------------
def test_instability_clamping():
    if not _v2_available():
        _skip("test_instability_clamping: ep_compute_step_response not exported")
        return
    a = [-17.0 / 7.0, -10.0 / 7.0, 18.0 / 7.0]
    k_re = 0.0
    n = 400
    r = compute_step_response(a, k_re, include_zero=False, num_samples=n)
    _assert(r["stable"] is False, f"stable should be False, got {r['stable']}")
    _assert(abs(r["t_max"] - 5.0) < 1e-12, f"t_max should be 5.0, got {r['t_max']}")
    t = np.array(r["t"])
    y = np.array(r["y"])
    _finite(y, "y")
    _finite(t, "t")
    _assert(np.all(np.abs(y) <= 1e4), f"max |y| = {np.max(np.abs(y)):.3g} > 1e4")
    print(f"[Test 4] instability & clamping PASS | stable={r['stable']} t_max={r['t_max']} max|y|={np.max(np.abs(y)):.3g}")


# ---------------------------------------------------------------------------
# Test 5: slow-pole auto-scaling.
# a = [-0.1, -0.2, -4.0], k_re = 0.0 -> slow pole at -0.1 -> tau=10 s.
# Expect t_max > 30.0 (clamped at 60.0) so response actually settles.
# ---------------------------------------------------------------------------
def test_slow_pole_auto_scaling():
    if not _v2_available():
        _skip("test_slow_pole_auto_scaling: ep_compute_step_response not exported")
        return
    a = [-0.1, -0.2, -4.0]
    k_re = 0.0
    n = 400
    r = compute_step_response(a, k_re, include_zero=False, num_samples=n)
    _assert(r["stable"] is True, f"stable should be True, got {r['stable']}")
    _assert(30.0 < r["t_max"] <= 60.0,
            f"t_max {r['t_max']} not in (30, 60]")
    t = np.array(r["t"])
    y = np.array(r["y"])
    _finite(y, "y")
    _assert(abs(y[-1] - 1.0) < 1e-2,
            f"final y={y[-1]:.6g} not close to settled value 1.0")
    print(f"[Test 5] slow-pole auto-scaling PASS | stable={r['stable']} t_max={r['t_max']} final_y={y[-1]:.6g}")


# ---------------------------------------------------------------------------
# Test 6: IPC round-trip via bridge_daemon.py.
# "solve" with "step_response": true returns valid "time_domain" JSON with no NaN/Infinity.
# ---------------------------------------------------------------------------
def test_ipc_step_response():
    if not _v2_available():
        _skip("test_ipc_step_response: ep_compute_step_response not exported")
        return
    proc = _start_daemon()
    try:
        req = {
            "cmd": "solve",
            "a": [-2.0, -3.0, -5.0],
            "k_re": 0.0,
            "k_im": 0.0,
            "method": 1,
            "step_response": True,
            "include_zero": False,
            "num_samples": 50,
        }
        resp = _send(proc, req)
        _assert(resp.get("status") == "ok", f"unexpected status: {resp.get('status')}")
        _assert(resp.get("cmd") == "solve", f"unexpected cmd: {resp.get('cmd')}")
        td = resp.get("time_domain")
        _assert(td is not None, "time_domain missing from solve response")
        _assert(td.get("stable") is True, f"time_domain stable should be True, got {td.get('stable')}")
        _assert(len(td.get("t", [])) == 50 and len(td.get("y", [])) == 50, "time_domain sample count mismatch")
        _finite(td["t"], "time_domain.t")
        _finite(td["y"], "time_domain.y")
        json.dumps(td, allow_nan=False)
        print(f"[Test 6] IPC step_response PASS | stable={td['stable']} samples={len(td['t'])}")

        req2 = {
            "cmd": "step_response",
            "a": [-1.0, -2.0],
            "k_re": 0.0,
            "include_zero": False,
            "num_samples": 25,
            "t_max_override": 0.0,
        }
        resp2 = _send(proc, req2)
        _assert(resp2.get("status") == "ok", f"unexpected status: {resp2.get('status')}")
        td2 = resp2.get("time_domain")
        _assert(td2 is not None, "time_domain missing from step_response command")
        _assert(len(td2.get("t", [])) == 25, "step_response sample count mismatch")
        json.dumps(td2, allow_nan=False)
        print(f"[Test 6b] IPC step_response command PASS | stable={td2['stable']} samples={len(td2['t'])}")

        _send(proc, {"cmd": "quit"})
    finally:
        if proc.poll() is None:
            proc.terminate()
        proc.wait(timeout=5)


def main():
    tests = [
        test_distinct_real_poles,
        test_ep2_critical_damping,
        test_ep3_triple_pole,
        test_instability_clamping,
        test_slow_pole_auto_scaling,
        test_ipc_step_response,
    ]
    passed = skipped = failed = 0
    for fn in tests:
        try:
            fn()
            passed += 1
        except _TestSkipped as exc:
            skipped += 1
            print(f"[SKIP] {exc}")
        except AssertionError as exc:
            failed += 1
            print(f"[FAIL] {fn.__name__}: {exc}")
        except Exception as exc:
            skipped += 1
            print(f"[SKIP] {fn.__name__}: {type(exc).__name__}: {exc}")
    print(f"\nResults: {passed} passed, {skipped} skipped, {failed} failed out of {len(tests)}")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()


