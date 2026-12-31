#!/usr/bin/env python3
"""Persistent line-delimited JSON bridge daemon for the EP Root-Locus Explorer.

Launched via:
    D:\\venvs\\sci314\\Scripts\\python.exe -u py_bridge/bridge_daemon.py

Reads single-line UTF-8 JSON commands from stdin, dispatches to
`py_bridge/engine_wrapper.py`, and writes single-line JSON responses to stdout
with `flush=True`.

Supported commands:
    solve   : {"cmd":"solve","a":[...],"k_re":...,"k_im":...,"method":1}
              Optional step response: "step_response":true,"include_zero":false,
              "num_samples":250 (time-domain output is for real K only).
              v3.0 options: "q":[q_0,...,1.0] (ascending monic), "tau":0.0,
              "u_max":0.0, "include_robustness":false, "resolve_input_bits":false.
    construct_epn : {"cmd":"construct_epn","a":[...]}
    pseudospectrum: {"cmd":"pseudospectrum","a":[...],"q":null,"k_re":...,"k_im":...,
                     "re_min":...,"re_max":...,"im_min":...,"im_max":...,"nx":...,"ny":...}
    step_response: {"cmd":"step_response","a":[...],"k_re":...,
                    "include_zero":false,"num_samples":250,"t_max_override":0.0}
    sweep   : {"cmd":"sweep","a":[...],"k_min":-10.0,"k_max":10.0,"steps":400,"method":1}
    braid   : {"cmd":"braid","a":[...],"k_re":...,"k_im":...,"radius":0.5,"turns":3,"steps":600,"method":1}
              If omitted, turns defaults to 1 (one full 2*pi turn).
    find_ep : {"cmd":"find_ep","a":[...]}
              v3.0 option: "q":[q_0,...,1.0] searches the general feedback problem.
    quit    : {"cmd":"quit"}
"""

import json
import math
import os
import sys
import time

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.dirname(_HERE)
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)

from py_bridge.engine_wrapper import (  # noqa: E402
    SOLVER_ABERTH,
    compute_pseudospectrum_grid,
    compute_robustness,
    compute_step_response,
    compute_step_response_v3,
    construct_epn,
    find_ep2_exact,
    find_ep2_general,
    find_ep3_analytic,
    solve_general,
    solve_single,
    sweep_locus,
    sweep_loop,
)


def _emit(payload):
    """Write a single-line JSON response and flush immediately."""
    sys.stdout.write(json.dumps(payload, separators=(",", ":"), allow_nan=False) + "\n")
    sys.stdout.flush()


def _parse_poles(req):
    a = req.get("a")
    if not isinstance(a, list) or len(a) < 1:
        raise ValueError("Field 'a' must be a non-empty list of real numbers")
    return [float(v) for v in a]


def _parse_method(req):
    method = int(req.get("method", SOLVER_ABERTH))
    if method not in (0, 1):
        raise ValueError(f"Invalid solver method: {method} (expected 0 or 1)")
    return method


def _parse_bool(req, field, default=False):
    value = req.get(field, default)
    if not isinstance(value, bool):
        raise ValueError(f"Field '{field}' must be a boolean")
    return value


def _parse_feedback(req):
    """Return ascending monic coefficients, or None for the default Q(s) = s - sum(a)."""
    q = req.get("q")
    if q is None:
        return None
    if not isinstance(q, list):
        raise ValueError("Field 'q' must be a list of real numbers or null")
    if not q:
        return None
    q = [float(v) for v in q]
    if q[-1] != 1.0:
        raise ValueError("Field 'q' must be monic: its last coefficient must be 1.0")
    return q


def _parse_float(req, field, default=None):
    value = req.get(field)
    if value is None:
        if default is None:
            raise ValueError(f"Field '{field}' is required")
        return default
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(f"Field '{field}' must be finite")
    return value


def _parse_count(req, field):
    value = _parse_float(req, field)
    if value != int(value):
        raise ValueError(f"Field '{field}' must be an integer")
    return int(value)


def _complex_list(arr):
    return [[float(z.real), float(z.imag)] for z in arr]


def _traj_to_branches(traj):
    """Convert shape (steps, n) complex array to n branch lists of [re, im]."""
    _, n = traj.shape
    return [
        [[float(z.real), float(z.imag)] for z in traj[:, branch]]
        for branch in range(n)
    ]


def _handle_solve(req):
    a = _parse_poles(req)
    k_re = float(req.get("k_re", 0.0))
    k_im = float(req.get("k_im", 0.0))
    method = _parse_method(req)
    with_step_response = _parse_bool(req, "step_response")
    q = _parse_feedback(req)
    tau = _parse_float(req, "tau", 0.0)
    u_max = _parse_float(req, "u_max", 0.0)
    include_robustness = _parse_bool(req, "include_robustness")
    resolve_input_bits = _parse_bool(req, "resolve_input_bits")
    if tau < 0.0:
        raise ValueError("Field 'tau' must be >= 0")

    t0 = time.perf_counter()
    if q is None and tau == 0.0 and not resolve_input_bits:
        roots = solve_single(a, complex(k_re, k_im), method=method)
    else:
        roots = solve_general(
            a, complex(k_re, k_im), q=q, tau=tau, resolve_input_bits=resolve_input_bits
        )
    response = {
        "status": "ok",
        "cmd": "solve",
        "k_re": k_re,
        "k_im": k_im,
        "roots": _complex_list(roots),
    }
    if with_step_response and k_im == 0.0:
        include_zero = _parse_bool(req, "include_zero")
        num_samples = int(req.get("num_samples", 250))
        response["time_domain"] = compute_step_response_v3(
            a, k_re, q=q, tau=tau, u_max=u_max,
            include_zero=include_zero, num_samples=num_samples,
        )
    if include_robustness and k_im == 0.0:
        response["robustness"] = compute_robustness(a, k_re, q=q, tau=tau)
    response["latency_ms"] = (time.perf_counter() - t0) * 1000.0

    return response


def _handle_construct_epn(req):
    a = _parse_poles(req)
    design = construct_epn(a)
    return {"status": "ok", "cmd": "construct_epn", **design}


def _handle_pseudospectrum(req):
    a = _parse_poles(req)
    q = _parse_feedback(req)
    k = complex(_parse_float(req, "k_re", 0.0), _parse_float(req, "k_im", 0.0))
    box = {name: _parse_float(req, name) for name in ("re_min", "re_max", "im_min", "im_max")}
    nx, ny = _parse_count(req, "nx"), _parse_count(req, "ny")
    values = compute_pseudospectrum_grid(a, k, nx=nx, ny=ny, q=q, **box)
    return {
        "status": "ok",
        "cmd": "pseudospectrum",
        "nx": nx,
        "ny": ny,
        **box,
        "log10_res": values.tolist(),
    }


def _handle_step_response(req):
    a = _parse_poles(req)
    k_re = float(req.get("k_re", 0.0))
    include_zero = _parse_bool(req, "include_zero")
    num_samples = int(req.get("num_samples", 250))
    t_max_override = float(req.get("t_max_override", 0.0))

    t0 = time.perf_counter()
    time_domain = compute_step_response(
        a,
        k_re,
        include_zero=include_zero,
        num_samples=num_samples,
        t_max_override=t_max_override,
    )
    latency_ms = (time.perf_counter() - t0) * 1000.0
    return {
        "status": "ok",
        "cmd": "step_response",
        "time_domain": time_domain,
        "latency_ms": latency_ms,
    }


def _handle_sweep(req):
    a = _parse_poles(req)
    k_min = float(req.get("k_min", -10.0))
    k_max = float(req.get("k_max", 10.0))
    steps = int(req.get("steps", 400))
    method = _parse_method(req)

    t0 = time.perf_counter()
    traj = sweep_locus(a, k_min, k_max, steps=steps, method=method)
    latency_ms = (time.perf_counter() - t0) * 1000.0

    return {
        "status": "ok",
        "cmd": "sweep",
        "trajectories": _traj_to_branches(traj),
        "latency_ms": latency_ms,
    }


def _handle_braid(req):
    """Sweep the complex-coupling braid; omitted ``turns`` defaults to 1 (2*pi)."""
    a = _parse_poles(req)
    k_re = float(req.get("k_re", 0.0))
    k_im = float(req.get("k_im", 0.0))
    radius = float(req.get("radius", 0.5))
    turns = int(req.get("turns", 1))
    steps = int(req.get("steps", 600))
    method = _parse_method(req)

    t0 = time.perf_counter()
    traj = sweep_loop(
        a, complex(k_re, k_im), radius, turns=turns, steps=steps, method=method
    )
    latency_ms = (time.perf_counter() - t0) * 1000.0

    return {
        "status": "ok",
        "cmd": "braid",
        "trajectories": _traj_to_branches(traj),
        "latency_ms": latency_ms,
    }


def _general_ep_points(a, q):
    """EP list for feedback ``q``; m equal EP2 entries become one point of order m + 1."""
    counts = {}
    for s, k in zip(*find_ep2_general(a, q)):
        key = (complex(s), complex(k))
        counts[key] = counts.get(key, 0) + 1

    points = []
    for (s, k), entries in counts.items():
        # A finite-K EP sitting on a pole means Q cancels that pole, which adds one extra entry.
        cancelled = any(abs(s - p) <= 1e-9 * (1.0 + abs(p)) for p in a)
        points.append({
            "k": k.real,
            "k_im": k.imag,
            "re": s.real,
            "im": s.imag,
            "order": max(2, entries if cancelled else entries + 1),
        })
    return points


def _handle_find_ep(req):
    a = _parse_poles(req)
    if len(a) < 2:
        raise ValueError("find_ep requires at least 2 poles")
    q = _parse_feedback(req)

    t0 = time.perf_counter()
    if q is not None:
        ep_points = _general_ep_points(a, q)
        return {
            "status": "ok",
            "cmd": "find_ep",
            "ep_points": ep_points,
            "latency_ms": (time.perf_counter() - t0) * 1000.0,
        }

    x_ep2, k_ep2 = find_ep2_exact(a)

    ep_points = []
    for x_val, k_val in zip(x_ep2, k_ep2):
        ep_points.append({
            "k": float(k_val.real),
            "k_im": float(k_val.imag),
            "re": float(x_val.real),
            "im": float(x_val.imag),
            "order": 2,
        })

    # Detect exact EP3 manifold for n = 3 mixed-sign poles.
    if len(a) == 3:
        s_poles = sorted(a)
        if s_poles[0] < 0.0 < s_poles[2]:
            try:
                a2_ep3, k_ep3, x_ep3 = find_ep3_analytic(s_poles[0], s_poles[2])
                if abs(s_poles[1] - a2_ep3) < 1e-6:
                    # Coalesce near-duplicate EP2 markers onto the single EP3 marker.
                    filtered = [
                        pt for pt in ep_points
                        if abs(complex(pt["re"], pt["im"]) - x_ep3) > 1e-4
                    ]
                    filtered.append({
                        "k": float(k_ep3),
                        "k_im": 0.0,
                        "re": float(x_ep3),
                        "im": 0.0,
                        "order": 3,
                    })
                    ep_points = filtered
            except Exception:
                pass

    latency_ms = (time.perf_counter() - t0) * 1000.0

    return {
        "status": "ok",
        "cmd": "find_ep",
        "ep_points": ep_points,
        "latency_ms": latency_ms,
    }


def _dispatch(req):
    if not isinstance(req, dict):
        raise ValueError("Request must be a JSON object")
    cmd = req.get("cmd")
    if cmd == "solve":
        return _handle_solve(req), False
    if cmd == "construct_epn":
        return _handle_construct_epn(req), False
    if cmd == "pseudospectrum":
        return _handle_pseudospectrum(req), False
    if cmd == "step_response":
        return _handle_step_response(req), False
    if cmd == "sweep":
        return _handle_sweep(req), False
    if cmd == "braid":
        return _handle_braid(req), False
    if cmd == "find_ep":
        return _handle_find_ep(req), False
    if cmd == "quit":
        return {"status": "ok", "cmd": "quit"}, True
    raise ValueError(f"Unknown command: {cmd!r}")


def main():
    if hasattr(sys.stdin, "reconfigure"):
        sys.stdin.reconfigure(encoding="utf-8")
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")

    for line in sys.stdin:
        text = line.strip()
        if not text:
            continue
        try:
            req = json.loads(text)
            resp, should_quit = _dispatch(req)
            _emit(resp)
            if should_quit:
                break
        except Exception as exc:
            _emit({"status": "error", "message": str(exc)})


if __name__ == "__main__":
    main()
