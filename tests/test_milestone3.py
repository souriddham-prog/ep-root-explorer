#!/usr/bin/env python3
"""Milestone 3 verification suite: exact EP2 and analytic EP3 hunters."""

import math
import os
import sys

import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

from py_bridge.engine_wrapper import (  # noqa: E402
    find_ep2_exact,
    find_ep3_analytic,
    solve_single,
)


def _poly_value(a, k, x):
    n = len(a)
    value = np.prod(x - np.asarray(a, dtype=np.complex128))
    value += ((-1) ** n) * k * (x - sum(a))
    return value


def _poly_derivative(a, k, x):
    n = len(a)
    poles = np.asarray(a, dtype=np.complex128)
    fp = sum(np.prod(np.delete(x - poles, i)) for i in range(n))
    return fp + ((-1) ** n) * k


def _poly_second_derivative(a, x):
    poles = np.asarray(a, dtype=np.complex128)
    total = 0.0j
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            rest = np.delete(x - poles, [i, j])
            total += 2.0 * np.prod(rest)
    return total


def test_n2_exact_ep2():
    a = [1.0, 3.0]
    x_ep2, k_ep2 = find_ep2_exact(a)
    expected = np.sort(np.array([-4.0 + 2.0 * math.sqrt(3.0),
                                 -4.0 - 2.0 * math.sqrt(3.0)]))
    got = np.sort(k_ep2.real)
    assert len(x_ep2) == 2
    assert np.max(np.abs(got - expected)) < 1e-13

    for x, k in zip(x_ep2, k_ep2):
        roots = solve_single(a, k)
        assert abs(_poly_value(a, k, x)) < 1e-12
        assert abs(_poly_derivative(a, k, x)) < 1e-12
        assert np.min(np.abs(roots - x)) < 1e-7

    print(f"[Test 1] n=2 Exact EP2 PASS | K={got}")


def test_n3_general_ep2():
    a = [12.0, 13.0, 15.0]
    x_ep2, k_ep2 = find_ep2_exact(a)
    assert len(x_ep2) == 3
    for x, k in zip(x_ep2, k_ep2):
        assert abs(_poly_value(a, k, x)) < 1e-10
        assert abs(_poly_derivative(a, k, x)) < 1e-10
    print(f"[Test 2] n=3 General EP2 PASS | count={len(x_ep2)}")


def test_n3_analytic_ep3():
    a1, a3 = -17.0 / 7.0, 18.0 / 7.0
    a2, k_ep3, x_ep3 = find_ep3_analytic(a1, a3)
    assert abs(a2 - (-10.0 / 7.0)) < 1e-14
    assert abs(k_ep3 - (-7.0)) < 1e-14
    assert abs(x_ep3 - (-3.0 / 7.0)) < 1e-14

    a = [a1, a2, a3]
    assert abs(_poly_value(a, k_ep3, x_ep3)) < 1e-13
    assert abs(_poly_derivative(a, k_ep3, x_ep3)) < 1e-13
    assert abs(_poly_second_derivative(a, x_ep3)) < 1e-13
    print(f"[Test 3] n=3 Analytic EP3 PASS | a2={a2:.17g}, K={k_ep3:.17g}, x={x_ep3:.17g}")


def test_edge_cases():
    for bad in ([1.0], [], [1.0, float("nan")]):
        try:
            find_ep2_exact(bad)
        except (ValueError, RuntimeError):
            pass
        else:
            raise AssertionError(f"Expected error for invalid poles {bad}")

    try:
        find_ep3_analytic(2.0, 2.0)
    except (ValueError, RuntimeError):
        pass
    else:
        raise AssertionError("Expected error when a1 == a3")
    print("[Test 4] Edge Cases PASS | invalid EP2/EP3 arguments rejected")


def main():
    test_n2_exact_ep2()
    test_n3_general_ep2()
    test_n3_analytic_ep3()
    test_edge_cases()
    print("\nALL MILESTONE 3 TESTS PASSED")


if __name__ == "__main__":
    main()
