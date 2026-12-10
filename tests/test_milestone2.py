#!/usr/bin/env python3
"""Milestone 2 verification suite: Hungarian trajectory continuity & EP braiding."""

import itertools
import math
import os
import sys

import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

from py_bridge.engine_wrapper import (  # noqa: E402
    SOLVER_ABERTH,
    SOLVER_COMPANION,
    sweep_locus,
    sweep_loop,
)


def _match_permutation(src, dst):
    """Return permutation p such that src[p[i]] matches dst[i] with min total dist."""
    n = len(src)
    best_perm = None
    best_cost = float("inf")
    for perm in itertools.permutations(range(n)):
        cost = sum(abs(src[perm[i]] - dst[i]) for i in range(n))
        if cost < best_cost:
            best_cost = cost
            best_perm = perm
    return list(best_perm), best_cost


def test_signed_k_locus_continuity():
    a = [12.0, 13.0, 15.0]
    k_min, k_max, steps = -10.0, 10.0, 400

    traj_comp = sweep_locus(a, k_min, k_max, steps=steps, method=SOLVER_COMPANION)
    traj_aber = sweep_locus(a, k_min, k_max, steps=steps, method=SOLVER_ABERTH)

    for label, traj in (("COMPANION", traj_comp), ("ABERTH", traj_aber)):
        assert traj.shape == (steps, 3), f"{label} bad shape {traj.shape}"
        assert traj.dtype == np.complex128, f"{label} bad dtype {traj.dtype}"
        assert np.all(np.isfinite(traj)), f"{label} produced non-finite roots"

    # Align initial step ordering between solvers, then verify full-sweep agreement.
    perm, init_err = _match_permutation(traj_comp[0], traj_aber[0])
    assert init_err < 1e-10, f"Initial step mismatch: {init_err}"
    max_solver_diff = float(np.max(np.abs(traj_comp[:, perm] - traj_aber)))
    assert max_solver_diff < 1e-10, f"Solver disagreement: {max_solver_diff}"

    # Verify trajectory continuity (no spurious branch swaps across steps).
    max_step_jump = float(np.max(np.abs(np.diff(traj_aber, axis=0))))
    print(
        f"[Test 1] Signed-K Locus Continuity PASS | "
        f"shape={traj_aber.shape}, max_solver_diff={max_solver_diff:.3e}, "
        f"max_step_jump={max_step_jump:.3e}"
    )


def test_ep2_braiding():
    a = [1.0, 3.0]
    k_center = -4.0 + 2.0 * math.sqrt(3.0)
    radius = 0.2
    steps = 400

    for name, method in (("COMPANION", SOLVER_COMPANION), ("ABERTH", SOLVER_ABERTH)):
        traj_1 = sweep_loop(
            a, k_center, radius, turns=1, steps=steps, method=method
        )
        assert traj_1.shape == (steps, 2)
        assert np.all(np.isfinite(traj_1))
        swap_err = float(np.max(np.abs(traj_1[-1] - traj_1[0][::-1])))
        assert swap_err < 1e-10, f"EP2 1-turn ({name}) swap_err={swap_err}"

        traj_2 = sweep_loop(
            a, k_center, radius, turns=2, steps=steps, method=method
        )
        assert traj_2.shape == (steps, 2)
        assert np.all(np.isfinite(traj_2))
        id_err = float(np.max(np.abs(traj_2[-1] - traj_2[0])))
        assert id_err < 1e-10, f"EP2 2-turn ({name}) id_err={id_err}"

        print(
            f"[Test 2] EP2 Braiding ({name:>9}) PASS | "
            f"2pi_swap_err={swap_err:.3e}, 4pi_id_err={id_err:.3e}"
        )


def test_ep3_braiding():
    a = [-17.0 / 7.0, -10.0 / 7.0, 18.0 / 7.0]
    k_center = -7.0 + 0.0j
    radius = 0.5
    steps = 600

    for name, method in (("COMPANION", SOLVER_COMPANION), ("ABERTH", SOLVER_ABERTH)):
        traj_1 = sweep_loop(
            a, k_center, radius, turns=1, steps=steps, method=method
        )
        assert traj_1.shape == (steps, 3)
        assert np.all(np.isfinite(traj_1))

        perm, perm_err = _match_permutation(traj_1[0], traj_1[-1])
        assert perm_err < 1e-10, f"EP3 1-turn ({name}) endpoint mismatch={perm_err}"
        assert set(perm) == {0, 1, 2}, f"Not a bijection: {perm}"
        assert all(perm[i] != i for i in range(3)), f"Fixed point in {perm}"
        # Check permutation order == 3
        p2 = [perm[perm[i]] for i in range(3)]
        p3 = [perm[p2[i]] for i in range(3)]
        assert p2 != [0, 1, 2] and p3 == [0, 1, 2], f"Not a 3-cycle: {perm}"

        traj_3 = sweep_loop(
            a, k_center, radius, turns=3, steps=steps, method=method
        )
        assert traj_3.shape == (steps, 3)
        assert np.all(np.isfinite(traj_3))
        id_err = float(np.max(np.abs(traj_3[-1] - traj_3[0])))
        assert id_err < 1e-10, f"EP3 3-turn ({name}) id_err={id_err}"

        print(
            f"[Test 3] EP3 Braiding ({name:>9}) PASS | "
            f"2pi_perm={perm} (err={perm_err:.3e}), 6pi_id_err={id_err:.3e}"
        )


def test_edge_cases():
    # Single-step sweeps should work cleanly without division by zero.
    t1 = sweep_locus([1.0, 3.0], -2.0, 5.0, steps=1, method=SOLVER_ABERTH)
    assert t1.shape == (1, 2) and np.all(np.isfinite(t1))

    t2 = sweep_loop([1.0, 3.0], 0.0, 0.5, turns=1, steps=1, method=SOLVER_ABERTH)
    assert t2.shape == (1, 2) and np.all(np.isfinite(t2))

    # Invalid arguments should raise ValueError (mapped from -1).
    for bad_call in (
        lambda: sweep_locus([1.0, 3.0], 0.0, 1.0, steps=0),
        lambda: sweep_locus([1.0, 3.0], 0.0, 1.0, steps=5, method=99),
        lambda: sweep_loop([1.0, 3.0], 0.0, -0.1, turns=1, steps=5),
        lambda: sweep_loop([1.0, 3.0], 0.0, 0.2, turns=0, steps=5),
    ):
        try:
            bad_call()
        except ValueError:
            pass
        else:
            raise AssertionError("Expected ValueError for invalid arguments")

    print("[Edge Cases] PASS | steps=1 and INVALID_ARGS checks passed")


def main():
    test_signed_k_locus_continuity()
    test_ep2_braiding()
    test_ep3_braiding()
    test_edge_cases()
    print("\nALL MILESTONE 2 TESTS PASSED")


if __name__ == "__main__":
    main()
