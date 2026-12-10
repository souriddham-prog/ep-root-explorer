#pragma once

// EP Root-Locus Explorer — Milestone 2 trajectory continuity tracker.
//
// Provides:
//   - O(n^3) Hungarian (Kuhn-Munkres) linear assignment solver
//   - sweep_locus : signed real-K sweep with continuous root tracking
//   - sweep_loop  : complex braiding loop K(theta) = k_center + r * exp(i*theta)

#ifndef EP_TRACKER_HPP
#define EP_TRACKER_HPP

#include "solver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace ep {

//------------------------------------------------------------------------------
// O(n^3) Hungarian (Kuhn-Munkres) linear assignment solver
//
// Given an n x n row-major cost matrix `cost` (size n*n), returns `assign`
// of length n where `assign[i]` is the column assigned to row i, minimizing
// sum_{i=0}^{n-1} cost[i * n + assign[i]].
//------------------------------------------------------------------------------
inline std::vector<int> hungarian_assign(int n, const std::vector<double>& cost) {
    if (n <= 0) return {};

    const double INF = std::numeric_limits<double>::infinity();
    std::vector<double> u(n + 1, 0.0), v(n + 1, 0.0);
    std::vector<int> p(n + 1, 0), way(n + 1, 0);

    for (int i = 1; i <= n; ++i) {
        p[0] = i;
        int j0 = 0;
        std::vector<double> minv(n + 1, INF);
        std::vector<bool> used(n + 1, false);

        do {
            used[j0] = true;
            int i0 = p[j0];
            double delta = INF;
            int j1 = 0;

            for (int j = 1; j <= n; ++j) {
                if (!used[j]) {
                    double c = cost[(i0 - 1) * n + (j - 1)];
                    if (!std::isfinite(c)) {
                        c = 1.0e300;
                    }
                    double cur = c - u[i0] - v[j];
                    if (cur < minv[j]) {
                        minv[j] = cur;
                        way[j] = j0;
                    }
                    if (minv[j] < delta) {
                        delta = minv[j];
                        j1 = j;
                    }
                }
            }

            if (j1 == 0) {
                for (int j = 1; j <= n; ++j) {
                    if (!used[j]) {
                        j1 = j;
                        way[j] = j0;
                        break;
                    }
                }
                delta = 0.0;
            }

            for (int j = 0; j <= n; ++j) {
                if (used[j]) {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }
            j0 = j1;
        } while (p[j0] != 0);

        do {
            int j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }

    std::vector<int> assign(n, 0);
    for (int j = 1; j <= n; ++j) {
        if (p[j] >= 1 && p[j] <= n) {
            assign[p[j] - 1] = j - 1;
        }
    }
    return assign;
}

//------------------------------------------------------------------------------
// Warm-started or Cauchy-bound circular Aberth-Ehrlich solver.
//
// `try_aberth_from_init` runs synchronous Aberth-Ehrlich from `init_roots` and
// returns true iff all roots converge to `tol` without spurious collapse.
// `solve_aberth_cauchy` computes a Cauchy-bound circular initialization with an
// irrational-like phase offset (k + 0.37)/n so real polynomials never get
// trapped in exact complex-conjugate symmetry cycles, then falls back to
// `solve_aberth` only if needed.
//------------------------------------------------------------------------------
inline bool try_aberth_from_init(int n, const Complex* a, const Complex& K,
                                 const std::vector<Complex>& init_roots,
                                 std::vector<Complex>& roots,
                                 double tol = 1e-14, int max_iter = 200) {
    if (static_cast<int>(init_roots.size()) != n) return false;

    Complex S(0.0, 0.0);
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(init_roots[i].real()) ||
            !std::isfinite(init_roots[i].imag())) {
            return false;
        }
        S += a[i];
    }

    // Avoid warm-starting when initial guesses are effectively coalesced, as
    // synchronous Aberth can preserve exact equality across the pair.
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (std::abs(init_roots[i] - init_roots[j]) < 1e-11) {
                return false;
            }
        }
    }

    const Complex sgn = (n % 2 == 0) ? Complex(1.0, 0.0) : Complex(-1.0, 0.0);
    roots = init_roots;

    for (int it = 0; it < max_iter; ++it) {
        std::vector<Complex> newroots(n);
        double maxcorr = 0.0;

        for (int i = 0; i < n; ++i) {
            Complex z = roots[i];
            Complex f, fp;
            factored_f_and_fp(n, a, z, f, fp);
            Complex Pz = f + sgn * K * (z - S);
            Complex Ppz = fp + sgn * K;

            Complex w = (std::abs(Ppz) < 1e-290) ? Complex(0.0, 0.0) : (Pz / Ppz);

            Complex sum_inv(0.0, 0.0);
            for (int j = 0; j < n; ++j) {
                if (j == i) continue;
                Complex diff = z - roots[j];
                if (std::abs(diff) < 1e-14) {
                    sum_inv += Complex(1.0e12, 0.0);
                } else {
                    sum_inv += Complex(1.0, 0.0) / diff;
                }
            }

            Complex denom = Complex(1.0, 0.0) - w * sum_inv;
            Complex corr = (std::abs(denom) < 1e-290) ? w : (w / denom);
            Complex zn = z - corr;
            if (!std::isfinite(zn.real()) || !std::isfinite(zn.imag())) {
                return false;
            }
            newroots[i] = zn;
            maxcorr = std::max(maxcorr, std::abs(corr));
        }

        roots = std::move(newroots);
        if (maxcorr < tol) {
            // Guard against spurious collapse onto a simple root.
            for (int i = 0; i < n; ++i) {
                for (int j = i + 1; j < n; ++j) {
                    if (std::abs(roots[i] - roots[j]) < 1e-11) {
                        Complex f, fp;
                        factored_f_and_fp(n, a, roots[i], f, fp);
                        Complex Ppz = fp + sgn * K;
                        if (std::abs(Ppz) > 1e-6) {
                            return false;
                        }
                    }
                }
            }
            return true;
        }
    }
    return false;
}

inline void solve_aberth_cauchy(int n, const Complex* a, const Complex& K,
                                std::vector<Complex>& roots) {
    Complex S(0.0, 0.0);
    double M = 0.0;
    for (int i = 0; i < n; ++i) {
        S += a[i];
        M = std::max(M, std::abs(a[i]));
    }
    double term1 = 2.0 * M;
    double term2 = 2.0 * std::abs(S);
    double term3 = 0.0;
    if (n > 1) {
        double val = 1.5 * std::abs(K) * std::pow(2.0, static_cast<double>(n));
        term3 = std::pow(val, 1.0 / static_cast<double>(n - 1));
    }
    double R = std::max({term1, term2, term3}) + 1.0;
    if (!(R > 0.0) || R < 1.0) R = 1.0;

    const double pi = std::acos(-1.0);
    std::vector<Complex> init_roots(n);
    for (int k = 0; k < n; ++k) {
        double ang = 2.0 * pi * (static_cast<double>(k) + 0.37) / static_cast<double>(n);
        init_roots[k] = R * Complex(std::cos(ang), std::sin(ang));
    }

    if (!try_aberth_from_init(n, a, K, init_roots, roots)) {
        solve_aberth(n, a, K, roots);
    }
}

namespace detail {

inline bool validate_sweep_common(int n, const double* a, int steps,
                                  int method, const double* out_traj) {
    if (n < 1 || n > 4096 || a == nullptr || out_traj == nullptr) return false;
    if (steps < 1) return false;
    if (method != 0 && method != 1) return false;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(a[i])) return false;
    }
    return true;
}

inline void solve_and_match_step(int n, const std::vector<Complex>& a_c,
                                 const Complex& K, int method,
                                 bool has_prev,
                                 const std::vector<Complex>& prev_roots,
                                 std::vector<Complex>& curr_roots) {
    std::vector<Complex> raw_roots;
    if (method == 0) {
        solve_companion(n, a_c.data(), K, raw_roots);
    } else {
        if (!has_prev || !try_aberth_from_init(n, a_c.data(), K, prev_roots, raw_roots)) {
            solve_aberth_cauchy(n, a_c.data(), K, raw_roots);
        }
    }

    if (!has_prev) {
        curr_roots = std::move(raw_roots);
        return;
    }

    std::vector<double> cost(static_cast<size_t>(n) * static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            cost[static_cast<size_t>(i) * static_cast<size_t>(n) + static_cast<size_t>(j)] =
                std::abs(prev_roots[i] - raw_roots[j]);
        }
    }

    std::vector<int> assign = hungarian_assign(n, cost);
    curr_roots.resize(n);
    for (int i = 0; i < n; ++i) {
        curr_roots[i] = raw_roots[assign[i]];
    }
}

inline void write_step(int n, int step, const std::vector<Complex>& roots,
                       double* out_traj) {
    double* dst = out_traj + 2 * static_cast<size_t>(step) * static_cast<size_t>(n);
    for (int i = 0; i < n; ++i) {
        dst[2 * i]     = roots[i].real();
        dst[2 * i + 1] = roots[i].imag();
    }
}

} // namespace detail

//------------------------------------------------------------------------------
// Signed real-K sweep with Hungarian root continuity tracking.
//------------------------------------------------------------------------------
inline int sweep_locus(int n, const double* a,
                       double k_min, double k_max, int steps,
                       int method, double* out_traj) {
    if (!detail::validate_sweep_common(n, a, steps, method, out_traj)) return -1;
    if (!std::isfinite(k_min) || !std::isfinite(k_max)) return -1;

    std::vector<Complex> a_c(n);
    for (int i = 0; i < n; ++i) a_c[i] = Complex(a[i], 0.0);

    std::vector<Complex> prev_roots, curr_roots;
    for (int t = 0; t < steps; ++t) {
        double k_val;
        if (steps == 1) {
            k_val = k_min;
        } else if (t == steps - 1) {
            k_val = k_max;
        } else {
            k_val = k_min + (k_max - k_min) *
                (static_cast<double>(t) / static_cast<double>(steps - 1));
        }

        detail::solve_and_match_step(
            n, a_c, Complex(k_val, 0.0), method, t > 0, prev_roots, curr_roots);
        detail::write_step(n, t, curr_roots, out_traj);
        prev_roots = std::move(curr_roots);
    }
    return 0;
}

//------------------------------------------------------------------------------
// Complex braiding loop: K(theta) = k_center + radius * exp(i * theta)
// for theta in [0, 2 * pi * turns] across `steps` points (endpoints included).
//------------------------------------------------------------------------------
inline int sweep_loop(int n, const double* a,
                      double k_center_re, double k_center_im,
                      double radius, int turns, int steps,
                      int method, double* out_traj) {
    if (!detail::validate_sweep_common(n, a, steps, method, out_traj)) return -1;
    if (!std::isfinite(k_center_re) || !std::isfinite(k_center_im) ||
        !std::isfinite(radius) || radius < 0.0 || turns < 1) {
        return -1;
    }

    std::vector<Complex> a_c(n);
    for (int i = 0; i < n; ++i) a_c[i] = Complex(a[i], 0.0);

    const double two_pi_turns = 2.0 * std::acos(-1.0) * static_cast<double>(turns);
    std::vector<Complex> prev_roots, curr_roots;

    for (int t = 0; t < steps; ++t) {
        double theta;
        if (steps == 1) {
            theta = 0.0;
        } else if (t == steps - 1) {
            theta = two_pi_turns;
        } else {
            theta = two_pi_turns *
                (static_cast<double>(t) / static_cast<double>(steps - 1));
        }

        Complex K(k_center_re + radius * std::cos(theta),
                  k_center_im + radius * std::sin(theta));

        detail::solve_and_match_step(
            n, a_c, K, method, t > 0, prev_roots, curr_roots);
        detail::write_step(n, t, curr_roots, out_traj);
        prev_roots = std::move(curr_roots);
    }
    return 0;
}

} // namespace ep

#endif // EP_TRACKER_HPP
