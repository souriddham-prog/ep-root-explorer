#!/usr/bin/env python3
"""Exact integer root generator for the EP feedback polynomial at K = 1.

    P(x; 1) = prod(x - a_i) + (-1)^n * (x - S) = 0,   S = sum(a_i)

Setting u_i = a_i - x gives:

    prod(u_i) = sum(u_i) + (n - 1) * x
    =>  x = (prod(u_i) - sum(u_i)) / (n - 1),   a_i = x + u_i

Choosing integer tuples u with (n - 1) | (prod(u_i) - sum(u_i)) yields exact
integer parameters a_i and an exact integer root x.

Usage:
    python tests/ground_truth_gen.py
        # generate cases and save tests/ground_truth.json
    python tests/ground_truth_gen.py --verify
        # load the JSON, run both solvers via py_bridge.engine_wrapper,
        # assert min_k |root_k - x_exact| < 1e-12 and print a pass/fail table
"""

import argparse
import json
import os
import random
import sys

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JSON_PATH = os.path.join(REPO_ROOT, "tests", "ground_truth.json")
NS = (2, 3, 4, 5, 8, 15, 25, 30)
CASES_PER_N = 4          # 8 n-values x 4 = 32 cases (>= 25)
SEED = 20241210


def prod(vals):
    p = 1
    for v in vals:
        p *= v
    return p


def p_prime_exact(n, a, x):
    """Exact P'(x) for P(x;1) = prod(x-a_i) + (-1)^n (x - S).

    P'(x) = f'(x) + (-1)^n,  f'(x) = sum_k prod_{j != k} (x - a_j).
    Computed in exact integer arithmetic.
    """
    fprime = 0
    for k in range(n):
        p = 1
        for j in range(n):
            if j != k:
                p *= (x - a[j])
        fprime += p
    return fprime + ((-1) ** n)  # K = 1


def exact_check(n, u, x, a):
    """Verify (n-1) | (prod(u)-sum(u)), a_i = x + u_i, and P(x;1) == 0 exactly."""
    if (prod(u) - sum(u)) % (n - 1) != 0:
        return False
    if [x + v for v in u] != a:
        return False
    S = sum(a)
    P = prod([x - v for v in a])  # prod(x - a_i), exact integer arithmetic
    P += ((-1) ** n) * (x - S)
    return P == 0


def is_simple_root(n, a, x):
    """True iff x is a simple root of P(x;1) (P(x)==0 and P'(x) != 0).

    Multiple roots are excluded: Aberth/Ehrlich converges only linearly to
    them and cannot reach the 1e-12 verification tolerance.
    """
    if not exact_check(n, [a[i] - x for i in range(n)], x, a):
        return False
    return p_prime_exact(n, a, x) != 0


def family_case(n, m):
    """Guaranteed exact solution:
       u = [1]*(n-2) + [2] + [1 + m*(n-1)],  x = m - 1.
       Derivation: prod(u)-sum(u) = (m-1)*(n-1), always divisible."""
    u = [1] * (n - 2) + [2] + [1 + m * (n - 1)]
    x = m - 1
    a = [x + v for v in u]
    return u, x, a


def generate_cases(cases_per_n=CASES_PER_N, seed=SEED):
    """Collect exact integer solutions.

    For every n we build a candidate pool, validate each with exact integer
    arithmetic, then keep the best-conditioned ones (smallest max|a_i| and
    |x| first). This guarantees the companion solver (required for n <= 15)
    can verify every case to < 1e-12, while Aberth covers all n up to 30.

    Candidate sources:
      * parametric family  u = [1]*(n-2) + [2] + [1 + m*(n-1)],  x = m - 1
                         (prod(u)-sum(u) = (m-1)*(n-1), always divisible)
      * two small +/-1 constructions that are exactly divisible for all n
      * random search (small n, where the search space is tractable)
    """
    rng = random.Random(seed)
    cases = []

    for n in NS:
        pool = []  # (max_abs_a, abs_x, u, x, a)

        def consider(u, x, a):
            if not is_simple_root(n, a, x):
                return
            if len(set(u)) == 1 and n > 2:
                return  # skip fully-degenerate poles
            if abs(x) > 80 or max(abs(v) for v in a) > 120:
                return
            pool.append((max(abs(v) for v in a), abs(x), tuple(u), x, a))

        # --- guaranteed parametric family (x = -1, 0, 1, 2) ---------------
        for m in range(4):
            if n == 2 and m == 1:
                continue  # u=[2,2] all-equal degenerate
            u, x, a = family_case(n, m)
            consider(u, x, a)

        # --- small +/-1 constructions (exactly divisible) -----------------
        # u = [1]*(n-1) + [-1]  ->  prod=-1, sum=n-2, num=-(n-1), x=-1  (all n)
        u = [1] * (n - 1) + [-1]
        consider(u, -1, [-1 + v for v in u])

        # u = [1] + [-1]*(n-1)  ->  valid (x = 1) for odd n and n in {2,3}
        u = [1] + [-1] * (n - 1)
        prod_u = (-1) ** (n - 1)
        s = 2 - n
        num = prod_u - s
        if num % (n - 1) == 0:
            x = num // (n - 1)
            a = [x + v for v in u]
            consider(u, x, a)

        # --- random-search diversity for small n --------------------------
        if n <= 8:
            attempts = 0
            while attempts < 20000:
                attempts += 1
                u = [rng.randint(-4, 4) for _ in range(n)]
                if any(v == 0 for v in u):
                    continue
                num = prod(u) - sum(u)
                d = n - 1
                if num % d != 0:
                    continue
                x = num // d
                a = [x + v for v in u]
                consider(u, x, a)

        # --- pick the best-conditioned cases_per_n ------------------------
        # dedup by u, sort by (max|a|, |x|)
        seen_u = set()
        unique = []
        for maxa, absx, u, x, a in sorted(pool, key=lambda t: (t[0], t[1], t[2])):
            if u in seen_u:
                continue
            seen_u.add(u)
            unique.append((n, u, x, a))
        chosen = unique[:cases_per_n]
        if len(chosen) < cases_per_n:
            print(f"[warn] n={n}: only {len(chosen)}/{cases_per_n} cases",
                  file=sys.stderr)
        for (nn, u, x, a) in chosen:
            cases.append({
                "n": nn,
                "u": [int(v) for v in u],
                "x": int(x),
                "a": [int(v) for v in a],
                "K": 1,
            })

    return cases


def save_cases(cases, path=JSON_PATH):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    payload = {
        "K": 1,
        "formula": "x = (prod(u_i) - sum(u_i)) / (n - 1),  a_i = x + u_i,  (n - 1) | (prod(u_i) - sum(u_i))",
        "n_values": list(NS),
        "num_cases": len(cases),
        "cases": cases,
    }
    with open(path, "w") as fh:
        json.dump(payload, fh, indent=1)
    print(f"[ground_truth_gen] wrote {len(cases)} cases -> {path}")
    return path


def load_cases(path=JSON_PATH):
    with open(path) as fh:
        payload = json.load(fh)
    return payload["cases"]


def verify():
    """Load ground truth, run both solvers, assert min|root - x_exact| < 1e-12."""
    sys.path.insert(0, REPO_ROOT)
    import numpy as np
    from py_bridge.engine_wrapper import (
        solve_single, SOLVER_COMPANION, SOLVER_ABERTH,
    )

    cases = load_cases()
    rows = []
    all_pass = True

    for case in cases:
        n = case["n"]
        a = case["a"]
        x_exact = float(case["x"])

        methods = []
        if n <= 15:
            methods.append(("COMPANION", SOLVER_COMPANION))
        methods.append(("ABERTH", SOLVER_ABERTH))

        for name, method in methods:
            roots = solve_single(a, k=1.0, method=method)
            roots = np.asarray(roots, dtype=np.complex128)
            dists = np.abs(roots - x_exact)
            min_dist = float(np.min(dists))
            ok = bool(min_dist < 1e-12)
            all_pass = all_pass and ok
            rows.append((n, name, x_exact, min_dist, ok))

    # ---- Print full pass/fail table ----
    hdr = f"{'n':>3} | {'method':>10} | {'x_exact':>8} | {'min|root-x|':>14} | status"
    print("\n" + hdr)
    print("-" * len(hdr))
    for n, name, x_exact, min_dist, ok in rows:
        flag = "PASS" if ok else "FAIL"
        print(f"{n:>3} | {name:>10} | {x_exact:>8.0f} | {min_dist:>14.3e} | {flag}")
    print("-" * len(hdr))
    print(f"TOTAL: {len(rows)} checks, "
          f"{sum(1 for r in rows if r[4])} passed, "
          f"{sum(1 for r in rows if not r[4])} failed")

    assert all_pass, "One or more solver checks exceeded the 1e-12 tolerance!"
    print("\n[ground_truth_gen] ALL CHECKS PASSED (min|root - x_exact| < 1e-12)\n")
    return True


def main():
    ap = argparse.ArgumentParser(description="Exact integer root generator (K=1) with --verify")
    ap.add_argument("--verify", action="store_true",
                    help="load ground_truth.json and verify both solvers to < 1e-12")
    args = ap.parse_args()

    cases = generate_cases()
    save_cases(cases)

    if args.verify:
        verify()


if __name__ == "__main__":
    main()
