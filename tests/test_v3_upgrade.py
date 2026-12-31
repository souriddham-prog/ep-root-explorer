#!/usr/bin/env python3
"""Independent v3.0 verification: general Q(s), cluster solver, delay, saturation, robustness, IPC.

References are recomputed here with 50-digit mpmath, exact rational arithmetic or
scipy/numpy dense linear algebra; no engine output is used as its own reference.
"""

import json
import math
import os
import subprocess
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO_ROOT)

from py_bridge import engine_wrapper as ew  # noqa: E402

mp.mp.dps = 50
DAEMON = os.path.join(REPO_ROOT, "py_bridge", "bridge_daemon.py")
A2 = [-2.0, -3.0, -5.0]
K_EP2 = -0.08369732300711425
EPN = {
    "EP3": ([Fraction(x, 13) for x in (-45, -19, 46)], -13, Fraction(-6, 13)),
    "EP4": ([Fraction(x, 5) for x in (-24, -19, 11, 16)], 25, Fraction(-4, 5)),
    "EP5": ([Fraction(x, 2) for x in (-21, -19, 1, 3, 21)], -151, Fraction(-3, 2)),
    "EP6": ([Fraction(x, 49) for x in (-304, -192, -129, 81, 144, 256)], 49, Fraction(-24, 49)),
}


def _check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def _close(value, ref, tol, label):
    err = abs(value - ref) / max(1e-300, abs(ref))
    _check(err <= tol, f"{label}: {value!r} vs {ref!r}, relative error {err:.3e} > {tol}")
    return err


def _poly(roots):
    """Ascending coefficients of prod(s - r), generic over Fraction / mpf."""
    p = [1]
    for r in roots:
        p = [(p[i - 1] if i else 0) - (r * p[i] if i < len(p) else 0) for i in range(len(p) + 1)]
    return p


def _default_q(a):
    return [-mp.fsum(mp.mpf(v) for v in a), mp.mpf(1)]


def _mp_roots(a, k, q):
    p = [mp.mpmathify(c) for c in _poly([mp.mpf(v) for v in a])]
    for i, c in enumerate(q):
        p[i] += (-1) ** len(a) * mp.mpmathify(k) * mp.mpf(c)
    return mp.polyroots(p[::-1], maxsteps=500, extraprec=600)


def _match(roots, refs):
    refs, worst = list(refs), 0.0
    _check(len(roots) == len(refs), "root count mismatch")
    for z in roots:
        d = [abs(mp.mpc(z) - w) for w in refs]
        i = min(range(len(d)), key=d.__getitem__)
        worst = max(worst, float(d[i]))
        refs.pop(i)
    return worst


def _loop(a, k, q, tau, w):
    s = mp.mpc(0, w)
    num = mp.fsum(mp.mpf(c) * s ** i for i, c in enumerate(q))
    return (-1) ** len(a) * mp.mpf(k) * num * mp.exp(-tau * s) / mp.fprod(s - mp.mpf(v) for v in a)


def _matrix(a, k, q):
    a = np.asarray(a, float)
    u = []
    for i, ai in enumerate(a):
        num = mp.fsum(mp.mpf(c) * mp.mpf(ai) ** j for j, c in enumerate(q))
        den = mp.fprod(mp.mpf(ai) - mp.mpf(aj) for j, aj in enumerate(a) if j != i)
        u.append(float((-1) ** (len(a) + 1) * num / den))
    return np.diag(a).astype(complex) + k * np.outer(u, np.ones(len(a)))


# --- 1. general solver and EP_n constructor -------------------------------------
def test_exact_epn_clusters():
    out = []
    for name, (a, k, s) in EPN.items():
        n = len(a)
        c = sum(a) / n
        half = sum((x - c) ** 2 for x in a) / 2
        _check(c == s and (-1) ** n * half == k, f"{name}: reference data inconsistent")
        lhs, rhs = _poly([c] * n), _poly(a)
        q_exact = [(x - y) / half for x, y in zip(lhs, rhs)][: n - 1]
        af = [float(x) for x in a]
        d = ew.construct_epn(af)
        _check(d["n"] == n and len(d["q"]) == n - 1 and d["q"][-1] == 1.0, f"{name}: bad design shape")
        _close(d["k_ep"], float(k), 1e-14, f"{name} K_EP")
        _close(d["c"], float(s), 1e-14, f"{name} c")
        for x, y in zip(d["q"], q_exact):
            _check(abs(x - float(y)) <= 1e-13 * max(1.0, abs(float(y))), f"{name}: q {x} vs {float(y)}")
        roots = ew.solve_general(af, float(k), q=d["q"])
        err = float(np.max(np.abs(roots - float(s))))
        _check(len(roots) == n and err < 1e-12, f"{name}: max root error {err:.3e}")
        literal = ew.solve_general(af, float(k), q=d["q"], resolve_input_bits=True)
        refs = _mp_roots(af, float(k), d["q"])
        lit = _match(literal, refs)
        split = float(max(abs(z - mp.mpf(s.numerator) / s.denominator) for z in refs))
        _check(lit < 1e-12, f"{name}: literal-double roots off by {lit:.3e}")
        out.append(f"{name} {err:.1e}/{lit:.1e} (true split of stored doubles {split:.1e})")
    return "; ".join(out)


def test_integer_ep_needs_no_input_tolerance():
    worst = 0.0
    for a, k, q, s in (
        ([-24.0, -19.0, 11.0, 16.0], 625.0, [-128.0, 8.0, 1.0], -4.0),
        ([-304.0, -192.0, -129.0, 81.0, 144.0, 256.0], 49.0 ** 3, [191102976.0, -1327104.0, -25344.0, 96.0, 1.0], -24.0),
    ):
        r = ew.solve_general(a, k, q=q, resolve_input_bits=True)
        worst = max(worst, float(np.max(np.abs(r - s))))
    _check(worst < 1e-12, f"error {worst:.3e}")
    return f"exactly stored EP4 and EP6: max error {worst:.1e}"


def test_general_roots_against_mpmath():
    rng = np.random.default_rng(3)
    worst = 0.0
    for t in range(60):
        n = int(rng.integers(2, 13))
        a = rng.uniform(-6, 6, n)
        q = None if t % 5 == 0 else [*rng.uniform(-3, 3, int(rng.integers(1, n))), 1.0]
        k = complex(rng.normal() * 10 ** rng.uniform(-2, 2), 0.0 if t % 2 else rng.normal())
        r = ew.solve_general(a, k, q=q)
        worst = max(worst, _match(r, _mp_roots(a, k, _default_q(a) if q is None else q)) / max(1.0, np.max(np.abs(r))))
        _check(np.all(np.diff(r.real) <= 0), "roots are not sorted by descending real part")
    _check(worst < 1e-12, f"worst relative error {worst:.3e}")
    near = [K_EP2 * (1 + d) for d in (1e-14, 1e-11, 1e-8, 1e-5)]
    for k in near:
        err = _match(ew.solve_general(A2, k), _mp_roots(A2, k, _default_q(A2)))
        _check(err < 1e-12, f"near EP2, K={k!r}: error {err:.3e}")
    return f"60 random systems {worst:.1e}; near-EP2 gains < 1e-12"


def test_ep2_general():
    s, k = ew.find_ep2_general(A2)
    s_old, k_old = ew.find_ep2_exact(A2)
    _check(len(s) == 3, "expected three EP2 candidates")
    for z, g in zip(s, k):
        i = int(np.argmin(np.abs(s_old - z)))
        _close(z, s_old[i], 1e-11, "s_EP2")
        _close(g, k_old[i], 1e-11, "K_EP2")
    rng = np.random.default_rng(8)
    worst, complex_seen = 0.0, 0
    for _ in range(25):
        n = int(rng.integers(3, 7))
        a = np.sort(rng.uniform(-5, 5, n))
        if np.min(np.diff(a)) < 0.2:
            continue
        q = [*rng.uniform(-3, 3, int(rng.integers(1, n - 1))), 1.0]
        s, k = ew.find_ep2_general(a, q=q)
        _check(len(s) == n + len(q) - 2, f"{len(s)} EP2 candidates for n={n}, deg Q={len(q) - 1}")
        p = [mp.mpf(0) + c for c in _poly([mp.mpf(v) for v in a])][::-1]
        qq = [mp.mpf(c) for c in q][::-1]
        for z, g in zip(s, k):
            complex_seen += abs(z.imag) > 1e-9
            z, g = mp.mpc(z), (-1) ** n * mp.mpc(g)
            (f0, f1), (q0, q1) = mp.polyval(p, z, derivative=1), mp.polyval(qq, z, derivative=1)
            for v, m in ((f0 + g * q0, abs(f0)), (f1 + g * q1, abs(f1))):
                worst = max(worst, float(abs(v) / (m + 1)))
    _check(worst < 1e-10 and complex_seen > 0, f"double-root residual {worst:.3e}")
    s, k = ew.find_ep2_general([float(x) for x in EPN["EP4"][0]], q=ew.construct_epn([float(x) for x in EPN["EP4"][0]])["q"])
    _check(sum(abs(z + 0.8) < 1e-12 and abs(g - 25) < 1e-10 for z, g in zip(s, k)) == 3, "EP4 should be a triple EP2 root")
    return f"legacy agreement, P=P'=0 residual {worst:.1e}, {complex_seen} complex EPs"


def test_symmetric_roots_beside_ep3():
    """A simple pair c - d, c + d must not merge into a false double root on top of a triple root c.

    Systems whose q is stored exactly are held to 1e-12. Rounding q moves the true roots
    themselves by up to 1.6e-8 here, so the other systems are held to 1e-7.
    """
    worst, cases = {True: 0.0, False: 0.0}, {True: 0, False: 0}
    for a in ([-1, -2, -3, -4, -6], [-1, -2, -4, -5, -7], [0, -2, -5, -6, -8], [-1, -3, -4, -7, -9]):
        for c in (Fraction(-3), Fraction(-7, 2), Fraction(-4)):
            for d in (Fraction(1, 16), Fraction(1, 4), Fraction(1, 2)):
                target = [c, c, c, c - d, c + d]
                diff = [y - x for x, y in zip(_poly(a), _poly(target))][:-1]
                if diff[-1] == 0:
                    continue
                k, q = float(-diff[-1]), [float(x / diff[-1]) for x in diff]
                exact = all(Fraction(v) == x / diff[-1] for v, x in zip(q, diff))
                r = ew.solve_general([float(v) for v in a], k, q=q)
                err = float(np.max(np.abs(np.sort_complex(r) - np.sort([float(x) for x in target]))))
                worst[exact], cases[exact] = max(worst[exact], err), cases[exact] + 1
    _check(min(cases.values()) >= 10, f"too few cases: {cases}")
    _check(worst[True] < 1e-12 and worst[False] < 1e-7, f"worst root error (exact/rounded q) {worst[True]:.3e}/{worst[False]:.3e}")
    return f"{cases[True]} exact systems {worst[True]:.1e}, {cases[False]} rounded systems {worst[False]:.1e}"


def _epn_ep2_reference(a):
    """Exact EP_n design: (c, K, entries at c, [(s, K) of every other finite EP2])."""
    n, c = len(a), sum(a) / Fraction(len(a))
    half = sum((x - c) ** 2 for x in a) / 2
    p = _poly(a)
    q = [(x - y) / half for x, y in zip(_poly([c] * n), p)][: n - 1]
    num = [Fraction(0)] * (len(p) + len(q) - 2)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            if i + j:
                num[i + j - 1] += (i - j) * x * y
    entries = 0
    while True:
        quotient, rem = [Fraction(0)] * (len(num) - 1), Fraction(0)
        for i in range(len(num) - 1, -1, -1):
            rem = rem * c + num[i]
            if i:
                quotient[i - 1] = rem
        if rem != 0:
            break
        num, entries = quotient, entries + 1
    to_mp = lambda v: [mp.mpf(x.numerator) / x.denominator for x in v][::-1]
    others = []
    for s in mp.polyroots(to_mp(num), maxsteps=500, extraprec=600):
        qs = mp.polyval(to_mp(q), s)
        if abs(qs) > 1e-20:
            others.append((complex(s), complex(-(-1) ** n * mp.polyval(to_mp(p), s) / qs)))
    return float(c), float((-1) ** n * half), entries, others


EP2_DESIGNS = [EPN["EP4"][0], EPN["EP5"][0], EPN["EP6"][0]] + [
    [Fraction(v) for v in a] for a in ([-1, -2, -3, -4, -5], [-1, -2, -3, -4, -5, -6, -7], [-9, -8, -6, -5, -4, -1])
]


def test_ep2_beside_epn():
    worst = 0.0
    for a in EP2_DESIGNS:
        af = [float(x) for x in a]
        c, k_ep, entries, others = _epn_ep2_reference(a)
        s, k = ew.find_ep2_general(af, q=ew.construct_epn(af)["q"])
        refs = [(c, k_ep)] * entries + others
        _check(len(s) == len(refs), f"{af}: {len(s)} entries, expected {len(refs)}")
        for z, g in zip(s, k):
            i = min(range(len(refs)), key=lambda j: abs(refs[j][0] - z))
            zr, gr = refs.pop(i)
            worst = max(worst, abs(z - zr) / (1 + abs(zr)), abs(g - gr) / abs(gr))
    _check(worst < 1e-9, f"worst relative error {worst:.3e}")
    return f"{len(EP2_DESIGNS)} EP4 to EP7 designs, worst relative error {worst:.1e}"


# --- 2. delay spectrum -----------------------------------------------------------
def _tau_crit(k):
    x = max(z.real for z in mp.polyroots([1, 38, 361 - mp.mpf(k) ** 2, 900 - 100 * mp.mpf(k) ** 2], maxsteps=200, extraprec=200) if abs(z.imag) < 1e-30)
    w = mp.sqrt(x)
    return mp.atan2(280 * w, w ** 4 + 69 * w ** 2 - 300) / w


def _delay_residual(a, k, q, tau, s):
    s = mp.mpc(s)
    f = lambda z: mp.fprod(z - mp.mpf(v) for v in a) + (-1) ** len(a) * mp.mpmathify(k) * mp.fsum(
        mp.mpf(c) * z ** i for i, c in enumerate(q)) * mp.exp(-tau * z)
    return float(abs(f(s) / mp.diff(f, s)) / (1 + abs(s)))


def test_delay_roots():
    tc = _tau_crit(-10)
    _close(float(tc), 0.2994879206562783, 1e-14, "reference tau_crit")
    r = ew.compute_robustness(A2, -10.0)
    _close(r["tau_crit"], float(tc), 1e-12, "tau_crit")
    _check(abs(r["tau_crit"] - 0.2994879) < 5e-8 and not r["delay_independent"], "tau_crit vs published value")
    lo = ew.solve_general(A2, -10.0, tau=0.98 * float(tc))
    hi = ew.solve_general(A2, -10.0, tau=1.02 * float(tc))
    _check(lo[0].real < 0 < hi[0].real, f"no crossing: {lo[0]}, {hi[0]}")
    slow = ew.solve_general(A2, -2.09, tau=30.0)
    _check(slow[0].real < 0, f"K=-2.09, tau=30 unstable: {slow[0]}")
    _close(slow[0].real, -0.01174966262422355, 1e-9, "rightmost root at tau=30")
    worst = max(_delay_residual(A2, k, _default_q(A2), t, z) for k, t, rs in
                ((-10.0, 0.98 * float(tc), lo), (-10.0, 1.02 * float(tc), hi), (-2.09, 30.0, slow)) for z in rs)
    _check(worst < 1e-12, f"Newton residual {worst:.3e}")
    k0 = ew.solve_general(A2, -10.0, tau=1e-13)
    _check(np.allclose(k0, ew.solve_general(A2, -10.0), rtol=0, atol=1e-14), "tau <= 1e-12 must use the delay-free solver")
    return f"tau_crit error {abs(r['tau_crit'] - float(tc)):.1e}, Newton residual {worst:.1e}"


def _count_right_of(a, k, q, tau, sigma, height, right):
    """Zeros of F in a rectangle by the argument principle."""
    n = len(a)

    def f(s):
        v = np.ones_like(s)
        for x in a:
            v = v * (s - x)
        return v + (-1) ** n * k * np.polyval(q[::-1], s) * np.exp(-tau * s)

    m = 60000
    corners = [complex(sigma, -height), complex(right, -height), complex(right, height), complex(sigma, height)]
    turn = 0.0
    for p0, p1 in zip(corners, corners[1:] + corners[:1]):
        v = f(p0 + (p1 - p0) * np.linspace(0, 1, m))
        turn += float(np.sum(np.angle(v[1:] / v[:-1])))
    return round(turn / (2 * np.pi))


def test_delay_spectrum_complete():
    rng = np.random.default_rng(11)
    done = 0
    for t in range(60):
        n = int(rng.integers(2, 7))
        a = rng.uniform(-5, 2, n)
        q = [*rng.uniform(-2, 2, int(rng.integers(1, n))), 1.0]
        k = complex(rng.normal() * 6, rng.normal() * 3 if t % 3 == 0 else 0.0)
        tau = float(10 ** rng.uniform(-1.5, 1.3))
        r = ew.solve_general(a, k if k.imag else k.real, q=q, tau=tau, max_roots=12)
        gaps = r.real[:-1] - r.real[1:]
        i = int(np.argmax(gaps[3:])) + 3
        if gaps[i] < 1e-3:
            continue
        sigma = 0.5 * (r[i].real + r[i + 1].real)
        bound = 1 + 2 * max(np.max(np.abs(a)), (2 * abs(k) * sum(abs(c) for c in q) * math.exp(max(0, -sigma * tau))) ** (1 / (n - len(q) + 1)), 3)
        if bound > 300:
            continue
        count = _count_right_of(a, k, q, tau, sigma, bound, bound)
        _check(count == i + 1, f"case {t}: contour finds {count} roots right of {sigma:.4f}, engine {i + 1}")
        done += 1
    pinned = ew.solve_general([1.5, -2.0, -3.0], 4.0, tau=30.0)
    _check(abs(pinned[0] - 1.5) < 1e-12, f"root hidden next to an unstable pole: {pinned[0]}")
    _check(done >= 10, f"only {done} usable cases")
    return f"root counts confirmed by contour integral in {done} random delay systems"


# --- 3. time domain ---------------------------------------------------------------
def test_v3_reproduces_v2():
    for a, k, z in ((A2, 0.0, False), (A2, -2.09, True), ([-17 / 7, -10 / 7, 18 / 7], -7.0, False), ([-17 / 7, -10 / 7, 18 / 7], 0.0, False)):
        old = ew.compute_step_response(a, k, include_zero=z, num_samples=200)
        new = ew.compute_step_response_v3(a, k, include_zero=z, num_samples=200)
        _check(all(new[key] == old[key] for key in old), f"v2 fields changed for a={a}, K={k}")
        _check(new["saturated_pct"] == 0.0 and new["peak_u"] > 0, "new metrics missing")
        rk = ew.compute_step_response_v3(a, k, include_zero=z, num_samples=200, u_max=1e9, t_max_override=old["t_max"])
        err = np.max(np.abs(np.array(rk["y"]) - old["y"])) / max(1.0, np.max(np.abs(old["y"])))
        _check(err < 1e-6, f"RK4 path differs from the matrix exponential by {err:.2e}")
    return "bit-identical on the linear path; RK4 path within 1e-6"


def _growth(k, tau, t_end=40.0):
    r = ew.compute_step_response_v3(A2, k, tau=tau, num_samples=4001, t_max_override=t_end)
    t, y = np.array(r["t"]), np.array(r["y"]) - 1.0
    i = np.where((np.abs(y[1:-1]) >= np.abs(y[:-2])) & (np.abs(y[1:-1]) > np.abs(y[2:])) & (t[1:-1] > t_end / 4))[0] + 1
    c = 0.125 * (y[i + 1] - y[i - 1]) ** 2 / (2 * y[i] - y[i - 1] - y[i + 1])
    return float(np.polyfit(t[i], np.log(np.abs(y[i] + c)), 1)[0]), r


def test_delay_growth_rates():
    tc = float(_tau_crit(-10))
    out = []
    for f in (0.95, 1.05):
        rate, r = _growth(-10.0, f * tc)
        s = mp.findroot(lambda z: mp.fprod(z - v for v in A2) + 10 * (z + 10) * mp.exp(-f * tc * z), mp.mpc(0, 3.35))
        _check(abs(rate - float(s.real)) < 2e-4, f"{f} tau_crit: rate {rate:.6f} vs root {float(s.real):.6f}")
        _check(r["stable"] is (f < 1), f"stable flag wrong at {f} tau_crit")
        _check(r["saturated_pct"] == 0.0, "unlimited actuator cannot saturate")
        out.append(f"{f}: {rate:+.5f} vs {float(s.real):+.5f}")
    return ", ".join(out)


def _dde_reference(a, k, tau, u_max, t_end):
    """Method of steps with scipy DOP853 on the plant x^(n) + sum p_i x^(i) = clip(u)."""
    n = len(a)
    p = np.array([float(c) for c in _poly(a)])[:-1]
    q = np.array([-sum(a), 1.0] + [0.0] * (n - 2))
    g = (-1) ** n * k
    dc = p[0] + g * q[0]
    pieces = []

    def fb(t):
        if t <= 0:
            return 0.0
        i = min(int(t / tau), len(pieces) - 1)
        return float(q @ pieces[i](t))

    def rhs(t, x):
        u = np.clip(dc - g * fb(t - tau), -u_max, u_max)
        return np.append(x[1:], u - p @ x)

    x, t0 = np.zeros(n), 0.0
    while t0 < t_end:
        sol = solve_ivp(rhs, (t0, t0 + tau), x, method="DOP853", rtol=1e-9, atol=1e-11, dense_output=True, max_step=tau / 8)
        pieces.append(sol.sol)
        x, t0 = sol.y[:, -1], t0 + tau
    return lambda t: pieces[min(int(t / tau), len(pieces) - 1)](t)[0]


def test_saturation():
    r = ew.compute_step_response_v3(A2, -10.0, tau=0.25, u_max=60.0, num_samples=161, t_max_override=8.0)
    _check(r["saturated_pct"] > 0 and r["peak_u"] <= 60.0, f"no clipping: {r['saturated_pct']}, {r['peak_u']}")
    ref = _dde_reference(A2, -10.0, 0.25, 60.0, 8.0)
    err = max(abs(y - ref(t)) for t, y in zip(r["t"], r["y"]))
    _check(err < 1e-4, f"saturated DDE differs from scipy by {err:.2e}")
    free = ew.compute_step_response_v3(A2, -10.0, tau=0.25, num_samples=161, t_max_override=8.0)
    _check(abs(free["peak_u"] - 130.0) < 1e-9 and free["saturated_pct"] == 0.0, f"reference kick {free['peak_u']}")
    limit = ew.compute_step_response_v3(A2, -10.0, u_max=15.0, num_samples=200)
    _check(abs(limit["y"][-1] - 0.5) < 1e-3 and limit["settling_time"] is None, "u_max=15 can hold only y = 15/30")

    a = [float(x) for x in EPN["EP3"][0]]
    free = ew.compute_step_response_v3(a, -13.0, num_samples=300)
    _check(free["stable"] and free["saturated_pct"] == 0.0 and abs(free["y"][-1] - 1) < 0.05, "EP3 loop should settle")
    held = ew.compute_step_response_v3(a, -13.0, u_max=1e3, num_samples=300)
    _check(held["stable"] and held["saturated_pct"] == 0.0, "loose limit must not change the EP3 loop")
    tight = ew.compute_step_response_v3(a, -13.0, u_max=0.2 * free["peak_u"], num_samples=300)
    _check(not tight["stable"] and max(map(abs, tight["y"])) == 1e4, "tight u_max must let the unstable pole escape")
    _check(tight["saturated_pct"] > 0 and tight["peak_u"] <= 0.2 * free["peak_u"], "clipping metrics")
    _check(all(math.isfinite(v) for v in tight["y"]), "non-finite output")
    return f"scipy agreement {err:.1e}, EP3 escape at {tight['saturated_pct']:.0f}% saturation"


def test_response_paths():
    a = [float(x) for x in EPN["EP4"][0]]
    q = ew.construct_epn(a)["q"]
    r = ew.compute_step_response_v3(a, 25.0, q=q, num_samples=200)
    t = np.array(r["t"])
    x = 0.8 * t
    exact = 1 - np.exp(-x) * (1 + x + x ** 2 / 2 + x ** 3 / 6)
    err = float(np.max(np.abs(np.array(r["y"]) - exact)))
    _check(r["stable"] and err < 1e-8, f"EP4 step response error {err:.2e}")
    base = ew.compute_step_response_v3(A2, -10.0, num_samples=100, t_max_override=6.0)
    for tau in (1e-9, 1e-6, 1e-4, 2.9e-4, 1e-3):
        y = ew.compute_step_response_v3(A2, -10.0, tau=tau, num_samples=100, t_max_override=6.0)["y"]
        d = float(np.max(np.abs(np.array(y) - base["y"])))
        _check(d < 20 * tau + 1e-8, f"tau={tau}: jump {d:.2e} from the delay-free response")
    stiff = ew.compute_step_response_v3([-400.0, -2.0, -1.0], 0.0, u_max=1e6, num_samples=50)
    _check(abs(stiff["y"][-1] - 1) < 0.01, "stiff plant")
    return f"EP4 closed form {err:.1e}; continuous as tau -> 0"


# --- 4. non-normality ---------------------------------------------------------------
def test_resolvent():
    rng = np.random.default_rng(5)
    worst = 0.0
    for n in (3, 6, 15):
        for t in range(3):
            a = np.linspace(-6, 3, n) + rng.uniform(-0.15, 0.15, n)
            q = None if t == 0 else [*rng.uniform(-2, 2, int(rng.integers(1, n))), 1.0]
            k = complex(-rng.uniform(0.5, 8), 0.0 if t < 2 else 2.0)
            g = ew.compute_pseudospectrum_grid(a, k, -7.0, 4.0, -4.0, 4.0, 13, 11, q=q)
            m = _matrix(a, k, _default_q(a) if q is None else q)
            for iy, y in enumerate(np.linspace(-4, 4, 11)):
                for ix, x in enumerate(np.linspace(-7, 4, 13)):
                    ref = 1 / np.linalg.svd(m - complex(x, y) * np.eye(n), compute_uv=False)[-1]
                    worst = max(worst, abs(10 ** g[iy * 13 + ix] / ref - 1))
    _check(worst < 1e-11, f"worst relative error {worst:.3e}")
    d = ew.compute_pseudospectrum_grid(A2, 0.0, -6.0, 0.0, -1.0, 1.0, 7, 3)
    _check(np.all(np.isfinite(d)) and d[7 + 1] == 300.0 and abs(d[0]) < 1e-15 + math.log10(math.sqrt(2)), "diagonal case")
    t0 = time.perf_counter()
    ew.compute_pseudospectrum_grid(A2, -10.0, -8.0, 2.0, -5.0, 5.0, 160, 100)
    return f"n=3,6,15 worst {worst:.1e}; 16000 points in {1e3 * (time.perf_counter() - t0):.0f} ms"


def test_petermann_scaling():
    a3 = [float(x) for x in EPN["EP3"][0]]
    out = []
    for a, k_ep, dks, alpha in ((A2, K_EP2, np.logspace(-9, -6, 7), 1.0), (a3, -13.0, np.logspace(-10, -7, 7), 4 / 3)):
        kp = [ew.compute_robustness(a, k_ep - d)["max_petermann"] for d in dks]
        slope = -np.polyfit(np.log(dks), np.log(kp), 1)[0]
        _check(abs(slope - alpha) < 5e-3, f"exponent {slope:.5f}, expected {alpha:.5f}")
        out.append(f"{slope:.4f}")
    worst = 0.0
    for a, k in ((A2, -10.0), (A2, -50.0), ([-1.0, -2.0, -4.0, 0.5, -7.0], 3.0)):
        w, r = np.linalg.eig(_matrix(a, k, _default_q(a)))
        left = np.linalg.inv(r)
        ref = max(np.linalg.norm(left[i]) ** 2 * np.linalg.norm(r[:, i]) ** 2 for i in range(len(a)))
        worst = max(worst, _close(ew.compute_robustness(a, k)["max_petermann"], ref, 1e-11, "Petermann"))
    _check(ew.compute_robustness(a3, -13.0)["max_petermann"] is None, "EP must be reported as degenerate")
    return f"exponents {out[0]} (EP2), {out[1]} (EP3); dense check {worst:.1e}"


# --- 5. robustness -------------------------------------------------------------------
def _ms_reference(k, tau, a=A2, q=None):
    q = _default_q(a) if q is None else q
    qf, w = [float(c) for c in q], np.linspace(0, 60, 240001)
    s = 1j * w
    den = np.prod([s - v for v in a], axis=0)
    d = np.abs(1 + (-1) ** len(a) * k * np.polyval(qf[::-1], s) * np.exp(-tau * s) / den)
    i = int(np.argmin(d))
    f = lambda x: abs(1 + _loop(a, k, q, mp.mpf(tau), x)) ** 2
    lo, hi = mp.mpf(w[max(i - 1, 0)]), mp.mpf(w[i + 1])
    g = (mp.sqrt(5) - 1) / 2
    for _ in range(110):
        c, e = hi - g * (hi - lo), lo + g * (hi - lo)
        if f(c) < f(e):
            hi = e
        else:
            lo = c
    return float(1 / mp.sqrt(f((lo + hi) / 2)))


def test_sensitivity_peak():
    worst = 0.0
    for k, tau, quoted, digits in ((K_EP2, 0.0, 1.0045, 4), (-2.09, 0.0, 1.1129, 4), (-2.09, 0.2, 1.254, 3), (-50.0, 0.0, 3.896, 3), (-10.0, 0.25, None, 0)):
        v = ew.compute_robustness(A2, k, tau=tau)["m_s"]
        worst = max(worst, _close(v, _ms_reference(k, tau), 1e-11, f"M_s({k}, {tau})"))
        _check(quoted is None or round(v, digits) == quoted, f"M_s({k}, {tau}) = {v}, quoted {quoted}")
    a, q = [-1.0, -2.0, -3.0, -4.0], [2.0, 1.0, 1.0]
    worst = max(worst, _close(ew.compute_robustness(a, 3.0, q=q)["m_s"], _ms_reference(3.0, 0.0, a, q), 1e-11, "M_s quadratic Q"))
    return f"worst relative error {worst:.1e}"


def test_margins_and_sentinels():
    r = ew.compute_robustness(A2, -2.09)
    _check(r["delay_independent"] and r["tau_crit"] is None and r["infinite_gain_margin"] and r["gain_margin"] is None, f"{r}")
    r = ew.compute_robustness(A2, -3.0, tau=30.0)
    _check(r["delay_independent"], "K=-3 is stable for every delay")
    r = ew.compute_robustness(A2, -2.09, tau=0.01)
    w = brentq(lambda x: float(_loop(A2, -2.09, _default_q(A2), 0.01, x).imag), 8, 15, xtol=1e-14)
    _close(r["omega_pc"], w, 1e-11, "omega_pc")
    _close(r["gain_margin"], -1 / float(_loop(A2, -2.09, _default_q(A2), 0.01, w).real), 1e-11, "GM with delay")
    r = ew.compute_robustness([-2.0, -3.0, -5.0, -7.0], 20.0)
    _close(r["gain_margin"] * 20.0, 80.207780994041172795, 1e-11, "n=4 critical gain")
    _close(r["omega_pc"], 4.3871991667875354686, 1e-11, "n=4 crossover")
    r = ew.compute_robustness(A2, 1.0)
    _check(r["gain_margin"] == 3.0 and r["omega_pc"] == 0.0, f"static crossover {r}")
    r = ew.compute_robustness(A2, -10.0, tau=0.31)
    _check(r["m_s"] is None and r["gain_margin"] is None and not r["infinite_gain_margin"] and r["tau_crit"] is not None, f"{r}")
    r = ew.compute_robustness(A2, 5.0)
    _check(all(r[k] is None for k in ("m_s", "tau_crit", "gain_margin", "omega_pc")) and not r["delay_independent"], f"{r}")
    q = [-9.0, 0.0, 1.0]
    r = ew.compute_robustness([-1.0, -2.0, -4.0, -6.0], 1.0, q=q)
    if r["tau_crit"] is not None:
        z = ew.solve_general([-1.0, -2.0, -4.0, -6.0], 1.0, q=q, tau=r["tau_crit"])
        _check(abs(z[0].real) < 1e-9, "tau_crit does not put a root on the axis")
    return "all sentinel combinations and margins"


# --- 6. argument checks and IPC --------------------------------------------------------
def test_invalid_arguments():
    bad = [
        lambda: ew.solve_general(A2, -1.0, q=[1.0, 2.0]),
        lambda: ew.solve_general(A2, -1.0, q=[1.0]),
        lambda: ew.solve_general(A2, -1.0, q=[0.0, 0.0, 0.0, 1.0]),
        lambda: ew.solve_general(A2, -1.0, q=[math.nan, 1.0]),
        lambda: ew.solve_general(A2, math.inf),
        lambda: ew.solve_general(A2, -1.0, tau=-0.1),
        lambda: ew.solve_general(A2, -1.0, tau=math.nan),
        lambda: ew.solve_general(A2, -1.0, max_roots=2),
        lambda: ew.construct_epn([1.0, 1.0, 2.0]),
        lambda: ew.construct_epn([1.0, 2.0]),
        lambda: ew.compute_step_response_v3(A2, -1.0, u_max=math.nan),
        lambda: ew.compute_step_response_v3(A2, -1.0, tau=math.inf),
        lambda: ew.compute_pseudospectrum_grid(A2, 0.0, 0, 1, 0, 1, 201, 200),
        lambda: ew.compute_pseudospectrum_grid(A2, 0.0, 1, 0, 0, 1, 5, 5),
        lambda: ew.compute_pseudospectrum_grid([1.0, 1.0], 1.0, 0, 1, 0, 1, 5, 5),
        lambda: ew.compute_robustness(A2, math.nan),
    ]
    for i, fn in enumerate(bad):
        try:
            fn()
        except ValueError:
            continue
        raise AssertionError(f"invalid call {i} was accepted")
    lib = ew._lib
    _check(lib.ep_solve_general(3, None, 0, None, 0.0, 0.0, 0.0, 0, 3, None, None) == -1, "null pointers")
    _check(lib.ep_construct_epn(3, None, None, None, None) == -1, "null pointers")
    _check(lib.ep_compute_robustness(3, None, 0, None, 0.0, 0.0, None) == -1, "null pointers")
    return f"{len(bad)} invalid calls and 3 null-pointer calls rejected"


def test_ipc():
    proc = subprocess.Popen([sys.executable, "-u", DAEMON], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, cwd=REPO_ROOT)

    def send(req):
        proc.stdin.write(json.dumps(req) + "\n")
        proc.stdin.flush()
        line = proc.stdout.readline()
        _check(line, "daemon closed stdout")
        _check("NaN" not in line and "Infinity" not in line, "non-finite JSON token")
        resp = json.loads(line)
        json.dumps(resp, allow_nan=False)
        return resp

    try:
        old = send({"cmd": "solve", "a": A2, "k_re": -10.0, "k_im": 0.0, "method": 1, "step_response": True, "num_samples": 40})
        _check(set(old) == {"status", "cmd", "k_re", "k_im", "roots", "time_domain", "latency_ms"}, f"v2 reply keys {set(old)}")
        legacy = ew.solve_single(A2, -10.0)
        _check(old["roots"] == [[z.real, z.imag] for z in legacy], "v2 roots changed")

        a = [float(x) for x in EPN["EP4"][0]]
        d = send({"cmd": "construct_epn", "a": a})
        _check(set(d) == {"status", "cmd", "n", "c", "k_ep", "q"} and d["status"] == "ok" and d["n"] == 4, f"{d}")
        r = send({"cmd": "solve", "a": a, "k_re": d["k_ep"], "k_im": 0.0, "q": d["q"], "include_robustness": True})
        _check(max(abs(complex(*z) + 0.8) for z in r["roots"]) < 1e-12, "EP4 through IPC")
        _check(r["robustness"]["max_petermann"] is None, "degenerate Petermann must be null")

        for design in EP2_DESIGNS[:4]:
            af = [float(x) for x in design]
            c, k_ep, _, others = _epn_ep2_reference(design)
            r = send({"cmd": "find_ep", "a": af, "q": send({"cmd": "construct_epn", "a": af})["q"]})
            _check(set(r) == {"status", "cmd", "ep_points", "latency_ms"}, f"find_ep reply {r}")
            refs = [(c, k_ep, len(af))] + [(s, k, 2) for s, k in others]
            _check(len(r["ep_points"]) == len(refs), f"find_ep {af}: {r['ep_points']}")
            for s, k, order in refs:
                hits = [e for e in r["ep_points"] if abs(complex(e["re"], e["im"]) - s) < 1e-8
                        and abs(complex(e["k"], e["k_im"]) - k) < 1e-8 * abs(k) and e["order"] == order]
                _check(len(hits) == 1, f"find_ep {af}: no order-{order} EP at {s}, K={k}: {r['ep_points']}")

        r = send({"cmd": "solve", "a": A2, "k_re": -10.0, "k_im": 0.0, "q": [10.0, 1.0], "tau": 0.2, "u_max": 60.0,
                  "include_robustness": True, "step_response": True, "num_samples": 80})
        _check(r["status"] == "ok" and 3 <= len(r["roots"]) <= 8 and r["roots"][0][0] < 0, f"{r.get('message')}")
        _check(all([z[0], -z[1]] in r["roots"] for z in r["roots"] if z[1] != 0), "a conjugate pair was split")
        rob = r["robustness"]
        _check(set(rob) == {"m_s", "tau_crit", "delay_independent", "omega_pc", "gain_margin", "infinite_gain_margin", "max_petermann"}, f"{set(rob)}")
        _close(rob["tau_crit"], 0.2994879206562783, 1e-12, "IPC tau_crit")
        td = r["time_domain"]
        _check(set(td) == {"stable", "zeta", "overshoot_pct", "settling_time", "t_max", "t", "y", "peak_u", "saturated_pct"}, f"{set(td)}")
        _check(td["peak_u"] <= 60.0 and td["saturated_pct"] > 0 and len(td["y"]) == 80, "saturation through IPC")

        r = send({"cmd": "solve", "a": A2, "k_re": -1.0, "k_im": 0.5, "q": None, "include_robustness": True, "step_response": True})
        _check("robustness" not in r and "time_domain" not in r, "complex K must omit real-K blocks")

        g = {"cmd": "pseudospectrum", "a": A2, "q": None, "k_re": -10.0, "k_im": 0.0, "re_min": -8.0, "re_max": 2.0,
             "im_min": -5.0, "im_max": 5.0, "nx": 20, "ny": 15}
        r = send(g)
        _check(set(r) == {"status", "cmd", "nx", "ny", "re_min", "re_max", "im_min", "im_max", "log10_res"}, f"{set(r)}")
        _check(len(r["log10_res"]) == 300, "grid length")
        z = complex(-8.0 + 10.0 * 7 / 19, -5.0 + 10.0 * 4 / 14)
        ref = -math.log10(np.linalg.svd(_matrix(A2, -10.0, _default_q(A2)) - z * np.eye(3), compute_uv=False)[-1])
        _check(abs(r["log10_res"][4 * 20 + 7] - ref) < 1e-11, "row-major layout")
        for req in ({**g, "nx": 201, "ny": 200}, {**g, "nx": 2.5}, {**g, "re_min": None}, {"cmd": "construct_epn", "a": [1.0, 1.0, 2.0]},
                    {"cmd": "solve", "a": A2, "k_re": 1.0, "q": [1.0, 2.0]}, {"cmd": "solve", "a": A2, "k_re": 1.0, "tau": -1.0},
                    {"cmd": "solve", "a": A2, "k_re": float("nan"), "q": [10.0, 1.0]}):
            _check(send(req)["status"] == "error", f"accepted invalid request {req}")
        _check(send({"cmd": "quit"}) == {"status": "ok", "cmd": "quit"}, "quit")
    finally:
        if proc.poll() is None:
            proc.terminate()
        proc.wait(timeout=5)
        for pipe in (proc.stdin, proc.stdout, proc.stderr):
            pipe.close()
    return "solve, construct_epn, find_ep with q (EP4 to EP6), pseudospectrum, 7 error cases"


def _peak_mb():
    if sys.platform != "win32":
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    import ctypes
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD)] + [(f"m{i}", ctypes.c_size_t) for i in range(8)]

    c = Counters()
    c.cb = ctypes.sizeof(c)
    kernel = ctypes.WinDLL("kernel32")
    kernel.GetCurrentProcess.restype = wintypes.HANDLE
    kernel.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.c_void_p, wintypes.DWORD]
    kernel.K32GetProcessMemoryInfo(kernel.GetCurrentProcess(), ctypes.byref(c), c.cb)
    return c.m0 / 2 ** 20


def main():
    tests = [v for k, v in globals().items() if k.startswith("test_") and callable(v)]
    failed, start = 0, time.perf_counter()
    for fn in tests:
        t0 = time.perf_counter()
        try:
            note = fn()
            print(f"[PASS] {fn.__name__} ({time.perf_counter() - t0:.2f}s) {note}")
        except Exception as exc:
            failed += 1
            print(f"[FAIL] {fn.__name__}: {type(exc).__name__}: {exc}")
    print(f"\nResults: {len(tests) - failed} passed, {failed} failed out of {len(tests)}")
    peak = _peak_mb()
    print(f"Runtime {time.perf_counter() - start:.2f}s, peak working set {peak:.0f} MB")
    if failed or peak > 1500:
        sys.exit(1)


if __name__ == "__main__":
    main()
