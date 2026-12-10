"""ctypes bindings for the EP engine shared library (ep_engine.dll / ep_engine.so).

Loads the native C-ABI solver and exposes:

    solve_single(a, k, method=1) -> np.ndarray[complex128]   # shape (n,)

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

# Milestone 2/3 exports exist in the DLL but are stubbed to return -3.
for _fn, _nargs in (
    ("ep_sweep_locus", 8),
    ("ep_sweep_loop", 9),
    ("ep_find_ep2_exact", 6),
    ("ep_find_ep3_analytic", 6),
):
    if hasattr(_lib, _fn):
        _f = getattr(_lib, _fn)
        _f.argtypes = [ctypes.c_int] * _nargs
        _f.restype = ctypes.c_int

_RETURN_CODES = {
    0: "OK",
    -1: "INVALID_ARGS",
    -2: "CONVERGENCE_FAIL",
    -3: "INTERNAL_ERROR (Milestone 2/3 stubbed)",
}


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
    a = np.ascontiguousarray(a, dtype=np.float64)
    n = int(a.shape[0])
    kc = complex(k)

    out = np.zeros(2 * n, dtype=np.float64)  # caller-allocated buffer

    ret = _lib.ep_solve_single(
        ctypes.c_int(n),
        a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.c_double(kc.real),
        ctypes.c_double(kc.imag),
        ctypes.c_int(int(method)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )

    if ret == -1:
        raise ValueError("ep_solve_single: INVALID_ARGS")
    if ret == -2:
        raise RuntimeError("ep_solve_single: CONVERGENCE_FAIL")
    if ret == -3:
        raise RuntimeError("ep_solve_single: INTERNAL_ERROR "
                           "(Milestone 2/3 function stubbed or bad method)")
    if ret != 0:
        raise RuntimeError("ep_solve_single: unknown return code %d (%s)"
                           % (ret, _RETURN_CODES.get(ret, "?")))

    # Interleaved [re, im] pairs -> complex128 view, then copy out.
    roots = out.view(np.complex128).copy()
    return roots
