#!/usr/bin/env python3
"""v1.0.1 hardening verification: degree-1 edge cases and non-finite rejection."""

import math
import os
import sys

import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

from py_bridge.engine_wrapper import (  # noqa: E402
    SOLVER_ABERTH,
    SOLVER_COMPANION,
    find_ep2_exact,
    find_ep3_analytic,
    solve_single,
    sweep_locus,
    sweep_loop,
)


def _expect_invalid(label, fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError(f"Expected ValueError for {label}")


def test_degree_one():
    for name, method in (("COMPANION", SOLVER_COMPANION), ("ABERTH", SOLVER_ABERTH)):
        for k in (0.0, 2.0, -3.5 + 1.25j):
            roots = solve_single([7.25], k, method=method)
            assert roots.shape == (1,), f"{name} bad shape {roots.shape}"
            assert np.all(np.isfinite(roots)), f"{name} non-finite root"
            err = abs(roots[0] - 7.25)
            assert err < 1e-14, f"{name} K={k} err={err}"

        _expect_invalid(
            f"n=1 K=1 ({name})",
            lambda m=method: solve_single([7.25], 1.0, method=m),
        )
    print("[Hardening] Degree-1 (K=0, K=2, complex K, K=1 reject) PASS")


def test_non_finite_rejection():
    for bad in (math.nan, math.inf, -math.inf):
        for name, method in (("COMPANION", SOLVER_COMPANION), ("ABERTH", SOLVER_ABERTH)):
            _expect_invalid(f"a contains {bad} ({name})", lambda b=bad, m=method: solve_single([1.0, b, 3.0], 0.5, method=m))
            _expect_invalid(f"k_re={bad} ({name})", lambda b=bad, m=method: solve_single([1.0, 3.0], complex(b, 0.0), method=m))
            _expect_invalid(f"k_im={bad} ({name})", lambda b=bad, m=method: solve_single([1.0, 3.0], complex(0.0, b), method=m))
        _expect_invalid(f"sweep k_min={bad}", lambda b=bad: sweep_locus([1.0, 3.0], b, 1.0, steps=10))
        _expect_invalid(f"sweep k_max={bad}", lambda b=bad: sweep_locus([1.0, 3.0], 0.0, b, steps=10))
        _expect_invalid(f"loop radius={bad}", lambda b=bad: sweep_loop([1.0, 3.0], 0.0, b, turns=1, steps=10))
        _expect_invalid(f"find_ep2 a={bad}", lambda b=bad: find_ep2_exact([1.0, b]))
        _expect_invalid(f"find_ep3 a1={bad}", lambda b=bad: find_ep3_analytic(b, 3.0))
        _expect_invalid(f"find_ep3 a3={bad}", lambda b=bad: find_ep3_analytic(-1.0, b))

    print("[Hardening] Non-finite input rejection (NaN, +Inf, -Inf) PASS")


def main():
    test_degree_one()
    test_non_finite_rejection()
    print("\nALL HARDENING TESTS PASSED")


if __name__ == "__main__":
    main()
