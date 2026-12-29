"""ctypes bindings for the EP engine shared library (ep_engine.dll / ep_engine.so).

Loads the native C-ABI solver and exposes:

    solve_single(a, k, method=1) -> np.ndarray[complex128]   # shape (n,)
    sweep_locus(a, k_min, k_max, steps=400, method=1) -> np.ndarray[complex128]
    sweep_loop(a, k_center, radius, turns=1, steps=600, method=1) -> np.ndarray[complex128]

Method enum (per docs/CONTRACT.md):
    0 = SOLVER_COMPANION  (Eigen ComplexEigenSolver, recommended n <= 15)
    1 = SOLVER_ABERTH     (factored Aberth-Ehrlich, all n up to 30)
"""

import ctypes
import os
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))

# --- Locate the shared library -----------------------------------------------
_candidates = [
    os.path.join(_HERE, "ep_engine.dll"),  # Windows (MinGW)
    os.path.join(_HERE, "ep_engine.so"),   # Linux (Kaggle)
]
_lib_path = None
for _c in _candidates:
    if os.path.exists(_c):
        _lib_path = _c
        break
if _lib_path is None:
    raise FileNotFoundError(
        "ep_engine.dll / ep_engine.so not found in %s. "
        "Build it first (see docs/CONTRACT.md)." % _HERE
    )

_lib = ctypes.CDLL(_lib_path)

# --- Solver method enum -------------------------------------------------------
SOLVER_COMPANION = 0
SOLVER_ABERTH = 1

# --- ep_solve_single ----------------------------------------------------------
_lib.ep_solve_single.argtypes = [
    ctypes.c_int,            # n
    ctypes.POINTER(ctypes.c_double),  # a
    ctypes.c_double,         # k_re
    ctypes.c_double,         # k_im
    ctypes.c_int,            # method
    ctypes.POINTER(ctypes.c_double),  # out_roots (2*n interleaved)
]
_lib.ep_solve_single.restype = ctypes.c_int

# --- ep_sweep_locus -----------------------------------------------------------
_lib.ep_sweep_locus.argtypes = [
    ctypes.c_int,                     # n
    ctypes.POINTER(ctypes.c_double),  # a
    ctypes.c_double,                  # k_min
    ctypes.c_double,                  # k_max
    ctypes.c_int,                     # steps
    ctypes.c_int,                     # method
    ctypes.POINTER(ctypes.c_double),  # out_traj (2*steps*n interleaved)
]
_lib.ep_sweep_locus.restype = ctypes.c_int

# --- ep_sweep_loop ------------------------------------------------------------
_lib.ep_sweep_loop.argtypes = [
    ctypes.c_int,                     # n
    ctypes.POINTER(ctypes.c_double),  # a
    ctypes.c_double,                  # k_center_re
    ctypes.c_double,                  # k_center_im
    ctypes.c_double,                  # radius
    ctypes.c_int,                     # turns
    ctypes.c_int,                     # steps
    ctypes.c_int,                     # method
    ctypes.POINTER(ctypes.c_double),  # out_traj (2*steps*n interleaved)
]
_lib.ep_sweep_loop.restype = ctypes.c_int

# --- ep_find_ep2_exact -------------------------------------------------------
_lib.ep_find_ep2_exact.argtypes = [
    ctypes.c_int,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_int),
]
_lib.ep_find_ep2_exact.restype = ctypes.c_int

# --- ep_find_ep3_analytic ----------------------------------------------------
_lib.ep_find_ep3_analytic.argtypes = [
    ctypes.c_double,
    ctypes.c_double,
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_double),
]
_lib.ep_find_ep3_analytic.restype = ctypes.c_int

# --- ep_compute_step_response -----------------------------------------------
try:
    _lib.ep_compute_step_response.argtypes = [
        ctypes.c_int,                     # n
        ctypes.POINTER(ctypes.c_double),  # a
        ctypes.c_double,                  # k_re
        ctypes.c_int,                     # include_zero
        ctypes.c_int,                     # num_samples
        ctypes.c_double,                  # t_max_override
        ctypes.POINTER(ctypes.c_double),  # out_t
        ctypes.POINTER(ctypes.c_double),  # out_y
        ctypes.POINTER(ctypes.c_double),  # out_metrics
    ]
    _lib.ep_compute_step_response.restype = ctypes.c_int
except AttributeError:
    # Keep older native libraries usable for all pre-v2.0 bridge commands.
    _lib.ep_compute_step_response = None

_RETURN_CODES = {
    0: "OK",
    -1: "INVALID_ARGS",
    -2: "CONVERGENCE_FAIL",
    -3: "INTERNAL_ERROR",
}


def find_ep2_exact(a):
    """Return all exact EP2 coordinates as ``(x_ep2, k_ep2)`` arrays."""
    a_arr, n = _prepare_poles(a)
    if n < 2:
        raise ValueError("ep_find_ep2_exact: INVALID_ARGS (n must be >= 2)")

    out_x = np.zeros(2 * n, dtype=np.float64)
    out_k = np.zeros(2 * n, dtype=np.float64)
    out_count = ctypes.c_int(0)
    ret = _lib.ep_find_ep2_exact(
        ctypes.c_int(n),
        a_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_x.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_k.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(out_count),
    )
    _check_ret("ep_find_ep2_exact", ret)

    count = int(out_count.value)
    if count < 0 or count > n:
        raise RuntimeError(f"ep_find_ep2_exact: invalid output count {count}")
    return (
        out_x.view(np.complex128)[:count].copy(),
        out_k.view(np.complex128)[:count].copy(),
    )


def find_ep3_analytic(a1, a3):
    """Return the real EP3 slice as ``(a2, k_ep3, x_ep3)``."""
    out_a2 = ctypes.c_double(0.0)
    out_k = ctypes.c_double(0.0)
    out_x = ctypes.c_double(0.0)
    ret = _lib.ep_find_ep3_analytic(
        ctypes.c_double(float(a1)),
        ctypes.c_double(float(a3)),
        ctypes.byref(out_a2),
        ctypes.byref(out_k),
        ctypes.byref(out_x),
    )
    _check_ret("ep_find_ep3_analytic", ret)
    return float(out_a2.value), float(out_k.value), float(out_x.value)


def compute_step_response(
    a, k_re, include_zero=False, num_samples=250, t_max_override=0.0
):
    """Compute the real-coupling step response and its scalar metrics.

    The native output metrics are ordered as stable, zeta, overshoot percent,
    settling time, and t_max. Negative metric sentinels map to ``None`` for
    zeta, overshoot percent, and settling time.
    """
    a_arr, n = _prepare_poles(a)
    n_samples = int(num_samples)
    if n_samples < 1:
        raise ValueError("ep_compute_step_response: num_samples must be >= 1")
    native_fn = _lib.ep_compute_step_response
    if native_fn is None:
        raise RuntimeError(
            "ep_compute_step_response: native library does not export the v2.0 ABI"
        )

    out_t = np.zeros(n_samples, dtype=np.float64)
    out_y = np.zeros(n_samples, dtype=np.float64)
    out_metrics = np.zeros(5, dtype=np.float64)
    ret = native_fn(
        ctypes.c_int(n),
        a_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.c_double(float(k_re)),
        ctypes.c_int(bool(include_zero)),
        ctypes.c_int(n_samples),
        ctypes.c_double(float(t_max_override)),
        out_t.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_y.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out_metrics.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    if ret != 0:
        raise RuntimeError(
            f"ep_compute_step_response: native function returned {ret}"
        )

    def _optional_metric(value):
        value = float(value)
        return None if value < 0.0 else value

    return {
        "stable": bool(out_metrics[0]),
        "zeta": _optional_metric(out_metrics[1]),
        "overshoot_pct": _optional_metric(out_metrics[2]),
        "settling_time": _optional_metric(out_metrics[3]),
        "t_max": float(out_metrics[4]),
        "t": out_t.tolist(),
        "y": out_y.tolist(),
    }

def _check_ret(fn_name, ret):
    if ret == 0:
        return
    if ret == -1:
        raise ValueError(f"{fn_name}: INVALID_ARGS")
    if ret == -2:
        raise RuntimeError(f"{fn_name}: CONVERGENCE_FAIL")
    if ret == -3:
        raise RuntimeError(
            f"{fn_name}: INTERNAL_ERROR "
            "(Milestone 3 function stubbed or internal error)"
        )
    raise RuntimeError(
        f"{fn_name}: unknown return code {ret} ({_RETURN_CODES.get(ret, '?')})"
    )


def _prepare_poles(a):
    arr = np.ascontiguousarray(a, dtype=np.float64)
    if arr.ndim != 1 or arr.shape[0] < 1:
        raise ValueError("poles array `a` must be a non-empty 1D sequence")
    return arr, int(arr.shape[0])


def solve_single(a, k, method=SOLVER_ABERTH):
    """Solve P(x; K) = prod(x - a_i) + (-1)^n * K * (x - sum(a_i)) = 0.

    Parameters
    ----------
    a : array_like of real, shape (n,)
        Baseline poles (real).
    k : real or complex
        Coupling value K.
    method : int
        SOLVER_COMPANION (0) or SOLVER_ABERTH (1).

    Returns
    -------
    roots : np.ndarray[complex128], shape (n,)
        Computed roots.

    Raises
    ------
    ValueError / RuntimeError on non-zero return codes.
    """
    a_arr, n = _prepare_poles(a)
    kc = complex(k)

    out = np.zeros(2 * n, dtype=np.float64)  # caller-allocated buffer

    ret = _lib.ep_solve_single(
        ctypes.c_int(n),
        a_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.c_double(kc.real),
        ctypes.c_double(kc.imag),
        ctypes.c_int(int(method)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    _check_ret("ep_solve_single", ret)

    # Interleaved [re, im] pairs -> complex128 view, then copy out.
    return out.view(np.complex128).copy()


def sweep_locus(a, k_min, k_max, steps=400, method=SOLVER_ABERTH):
    """Sweep real K linearly from k_min to k_max with Hungarian root tracking.

    Parameters
    ----------
    a : array_like of real, shape (n,)
        Baseline poles (real).
    k_min, k_max : float
        Start and end values of the real coupling K.
    steps : int, default 400
        Number of K samples (inclusive of endpoints when steps > 1).
    method : int, default SOLVER_ABERTH
        SOLVER_COMPANION (0) or SOLVER_ABERTH (1).

    Returns
    -------
    traj : np.ndarray[complex128], shape (steps, n)
        Continuous root trajectories across K.
    """
    a_arr, n = _prepare_poles(a)
    n_steps = int(steps)
    if n_steps < 1:
        raise ValueError("ep_sweep_locus: INVALID_ARGS (steps must be >= 1)")

    out = np.zeros(2 * n_steps * n, dtype=np.float64)
    ret = _lib.ep_sweep_locus(
        ctypes.c_int(n),
        a_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.c_double(float(k_min)),
        ctypes.c_double(float(k_max)),
        ctypes.c_int(n_steps),
        ctypes.c_int(int(method)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    _check_ret("ep_sweep_locus", ret)

    return out.view(np.complex128).reshape(n_steps, n).copy()


def sweep_loop(a, k_center, radius, turns=1, steps=600, method=SOLVER_ABERTH):
    """Sweep complex K(theta) = k_center + radius * exp(i * theta) over [0, 2*pi*turns].

    Parameters
    ----------
    a : array_like of real, shape (n,)
        Baseline poles (real).
    k_center : real or complex
        Center of the complex loop in K-space.
    radius : float
        Loop radius (>= 0).
    turns : int, default 1
        Number of full 2*pi windings around k_center.
    steps : int, default 600
        Number of samples along [0, 2*pi*turns] (endpoints included).
    method : int, default SOLVER_ABERTH
        SOLVER_COMPANION (0) or SOLVER_ABERTH (1).

    Returns
    -------
    traj : np.ndarray[complex128], shape (steps, n)
        Continuous root trajectories around the loop.
    """
    a_arr, n = _prepare_poles(a)
    kc = complex(k_center)
    n_steps = int(steps)
    n_turns = int(turns)
    if n_steps < 1:
        raise ValueError("ep_sweep_loop: INVALID_ARGS (steps must be >= 1)")

    out = np.zeros(2 * n_steps * n, dtype=np.float64)
    ret = _lib.ep_sweep_loop(
        ctypes.c_int(n),
        a_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.c_double(kc.real),
        ctypes.c_double(kc.imag),
        ctypes.c_double(float(radius)),
        ctypes.c_int(n_turns),
        ctypes.c_int(n_steps),
        ctypes.c_int(int(method)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    _check_ret("ep_sweep_loop", ret)

    return out.view(np.complex128).reshape(n_steps, n).copy()

