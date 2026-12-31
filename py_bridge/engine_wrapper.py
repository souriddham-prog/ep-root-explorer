"""ctypes bindings for the EP engine shared library (ep_engine.dll / ep_engine.so).

Loads the native C-ABI solver and exposes:

    solve_single(a, k, method=1) -> np.ndarray[complex128]   # shape (n,)
    sweep_locus(a, k_min, k_max, steps=400, method=1) -> np.ndarray[complex128]
    sweep_loop(a, k_center, radius, turns=1, steps=600, method=1) -> np.ndarray[complex128]

v3.0 additions (general feedback Q(s), loop delay, saturation, non-normality):

    solve_general(a, k, q=None, tau=0.0, max_roots=None, resolve_input_bits=False)
    construct_epn(a) -> dict(n, c, k_ep, q)
    find_ep2_general(a, q=None) -> (s_ep2, k_ep2)
    compute_step_response_v3(a, k_re, q=None, tau=0.0, u_max=0.0, ...) -> dict
    compute_pseudospectrum_grid(a, k, re_min, re_max, im_min, im_max, nx, ny, q=None)
    compute_robustness(a, k_re, q=None, tau=0.0) -> dict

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

# --- v3.0 exports ---------------------------------------------------------------
_DOUBLE_P = ctypes.POINTER(ctypes.c_double)
_INT_P = ctypes.POINTER(ctypes.c_int)
_POLY_ARGS = [ctypes.c_int, _DOUBLE_P, ctypes.c_int, _DOUBLE_P]  # n, a, q_len, q
_V3_SIGNATURES = {
    # k_re, k_im, tau, flags, max_roots, out_roots, out_count
    "ep_solve_general": _POLY_ARGS + [ctypes.c_double] * 3 + [ctypes.c_int] * 2 + [_DOUBLE_P, _INT_P],
    # n, a, out_c, out_k, out_q
    "ep_construct_epn": [ctypes.c_int] + [_DOUBLE_P] * 4,
    # out_s, out_k, out_count
    "ep_find_ep2_general": _POLY_ARGS + [_DOUBLE_P, _DOUBLE_P, _INT_P],
    # k_re, tau, u_max, include_zero, num_samples, t_max_override, out_t, out_y, out_metrics
    "ep_compute_step_response_v3": _POLY_ARGS + [ctypes.c_double] * 3 + [ctypes.c_int] * 2
    + [ctypes.c_double] + [_DOUBLE_P] * 3,
    # k_re, k_im, re_min, re_max, im_min, im_max, nx, ny, out_log10
    "ep_compute_pseudospectrum_grid": _POLY_ARGS + [ctypes.c_double] * 6 + [ctypes.c_int] * 2 + [_DOUBLE_P],
    # k_re, tau, out_robustness
    "ep_compute_robustness": _POLY_ARGS + [ctypes.c_double] * 2 + [_DOUBLE_P],
}
for _name, _argtypes in _V3_SIGNATURES.items():
    try:
        _fn = getattr(_lib, _name)
        _fn.argtypes = _argtypes
        _fn.restype = ctypes.c_int
    except AttributeError:
        # Older native libraries keep serving every pre-v3.0 command.
        setattr(_lib, _name, None)

MAX_PSEUDOSPECTRUM_CELLS = 40000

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


# --- v3.0 wrappers --------------------------------------------------------------
def _native_v3(name):
    fn = getattr(_lib, name)
    if fn is None:
        raise RuntimeError(f"{name}: native library does not export the v3.0 ABI")
    return fn


def _ptr(arr):
    return arr.ctypes.data_as(_DOUBLE_P)


def _prepare_feedback(q):
    """Return ``(q_len, array, pointer)``; an omitted or empty q selects Q(s) = s - sum(a)."""
    if q is None or len(q) == 0:
        return 0, None, None
    arr = np.ascontiguousarray(q, dtype=np.float64)
    if arr.ndim != 1:
        raise ValueError("feedback polynomial `q` must be a 1D sequence")
    return int(arr.shape[0]), arr, _ptr(arr)


def _none_if_negative(value):
    value = float(value)
    return None if value < 0.0 else value


def solve_general(a, k, q=None, tau=0.0, max_roots=None, resolve_input_bits=False):
    """Roots of prod(s - a_i) + (-1)^n K Q(s) exp(-tau s), sorted by descending real part.

    ``q`` holds ascending monic coefficients. For ``tau == 0`` all n roots are
    returned; otherwise the ``max_roots`` rightmost ones (default ``max(n, 8)``).
    A cluster that is an exact EP to within input rounding is returned as one
    repeated root unless ``resolve_input_bits`` asks for the literal doubles.
    """
    a_arr, n = _prepare_poles(a)
    q_len, _q_arr, q_ptr = _prepare_feedback(q)
    kc = complex(k)
    limit = max(n, 8) if max_roots is None else int(max_roots)
    if limit < 1:
        raise ValueError("ep_solve_general: max_roots must be >= 1")
    out = np.zeros(2 * limit, dtype=np.float64)
    count = ctypes.c_int(0)
    ret = _native_v3("ep_solve_general")(
        n, _ptr(a_arr), q_len, q_ptr, kc.real, kc.imag, float(tau),
        int(bool(resolve_input_bits)), limit, _ptr(out), ctypes.byref(count),
    )
    _check_ret("ep_solve_general", ret)
    return out.view(np.complex128)[:count.value].copy()


def construct_epn(a):
    """Exact EP_n design: center ``c``, gain ``k_ep`` and ascending monic ``q`` of degree n - 2."""
    a_arr, n = _prepare_poles(a)
    c, k_ep = ctypes.c_double(0.0), ctypes.c_double(0.0)
    q = np.zeros(max(n - 1, 1), dtype=np.float64)
    ret = _native_v3("ep_construct_epn")(n, _ptr(a_arr), ctypes.byref(c), ctypes.byref(k_ep), _ptr(q))
    if ret == -1:
        raise ValueError("ep_construct_epn: INVALID_ARGS (need 3 to 64 distinct finite real poles)")
    _check_ret("ep_construct_epn", ret)
    return {"n": n, "c": float(c.value), "k_ep": float(k_ep.value), "q": q.tolist()}


def find_ep2_general(a, q=None):
    """All EP2 candidates ``(s, K)`` for general Q(s), from g'(s) = 0 and K = -1/g(s)."""
    a_arr, n = _prepare_poles(a)
    q_len, _q_arr, q_ptr = _prepare_feedback(q)
    size = 2 * (n + max(q_len, 2))
    s, k = np.zeros(size, dtype=np.float64), np.zeros(size, dtype=np.float64)
    count = ctypes.c_int(0)
    ret = _native_v3("ep_find_ep2_general")(
        n, _ptr(a_arr), q_len, q_ptr, _ptr(s), _ptr(k), ctypes.byref(count)
    )
    _check_ret("ep_find_ep2_general", ret)
    return s.view(np.complex128)[:count.value].copy(), k.view(np.complex128)[:count.value].copy()


def compute_step_response_v3(
    a, k_re, q=None, tau=0.0, u_max=0.0, include_zero=False, num_samples=250, t_max_override=0.0
):
    """Step response with optional feedback polynomial, loop delay and actuator limit.

    Returns the v2.0 fields plus ``peak_u`` and ``saturated_pct``.
    """
    a_arr, n = _prepare_poles(a)
    q_len, _q_arr, q_ptr = _prepare_feedback(q)
    n_samples = int(num_samples)
    if n_samples < 2:
        raise ValueError("ep_compute_step_response_v3: num_samples must be >= 2")
    out_t = np.zeros(n_samples, dtype=np.float64)
    out_y = np.zeros(n_samples, dtype=np.float64)
    m = np.zeros(7, dtype=np.float64)
    ret = _native_v3("ep_compute_step_response_v3")(
        n, _ptr(a_arr), q_len, q_ptr, float(k_re), float(tau), float(u_max), int(bool(include_zero)),
        n_samples, float(t_max_override), _ptr(out_t), _ptr(out_y), _ptr(m),
    )
    _check_ret("ep_compute_step_response_v3", ret)
    return {
        "stable": bool(m[0]),
        "zeta": _none_if_negative(m[1]),
        "overshoot_pct": _none_if_negative(m[2]),
        "settling_time": _none_if_negative(m[3]),
        "t_max": float(m[4]),
        "peak_u": _none_if_negative(m[5]),
        "saturated_pct": _none_if_negative(m[6]),
        "t": out_t.tolist(),
        "y": out_y.tolist(),
    }


def compute_pseudospectrum_grid(a, k, re_min, re_max, im_min, im_max, nx, ny, q=None):
    """log10 of the resolvent 2-norm of M(K), as a flat row-major array (iy * nx + ix)."""
    a_arr, n = _prepare_poles(a)
    q_len, _q_arr, q_ptr = _prepare_feedback(q)
    kc = complex(k)
    nx, ny = int(nx), int(ny)
    if nx < 2 or ny < 2 or nx * ny > MAX_PSEUDOSPECTRUM_CELLS:
        raise ValueError(
            f"pseudospectrum grid needs nx, ny >= 2 and nx * ny <= {MAX_PSEUDOSPECTRUM_CELLS}"
        )
    out = np.zeros(nx * ny, dtype=np.float64)
    ret = _native_v3("ep_compute_pseudospectrum_grid")(
        n, _ptr(a_arr), q_len, q_ptr, kc.real, kc.imag,
        float(re_min), float(re_max), float(im_min), float(im_max), nx, ny, _ptr(out),
    )
    _check_ret("ep_compute_pseudospectrum_grid", ret)
    return out


def compute_robustness(a, k_re, q=None, tau=0.0):
    """Sensitivity peak, critical delay, gain margin and largest Petermann factor for real K."""
    a_arr, n = _prepare_poles(a)
    q_len, _q_arr, q_ptr = _prepare_feedback(q)
    m = np.zeros(6, dtype=np.float64)
    ret = _native_v3("ep_compute_robustness")(
        n, _ptr(a_arr), q_len, q_ptr, float(k_re), float(tau), _ptr(m)
    )
    _check_ret("ep_compute_robustness", ret)
    return {
        "m_s": _none_if_negative(m[0]),
        "tau_crit": _none_if_negative(m[1]),
        "delay_independent": bool(m[1] == -1.0),
        "omega_pc": _none_if_negative(m[2]),
        "gain_margin": _none_if_negative(m[3]),
        "infinite_gain_margin": bool(m[3] == -1.0),
        "max_petermann": _none_if_negative(m[4]),
    }
