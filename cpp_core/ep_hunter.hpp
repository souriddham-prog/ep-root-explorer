#pragma once

#ifndef EP_HUNTER_HPP
#define EP_HUNTER_HPP

#include "cluster_solver.hpp"
#include "solver.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <utility>
#include <vector>

namespace ep {

namespace hunter_detail {

inline bool finite_complex(const Complex& z) {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

inline bool valid_real_poles(int n, const double* a) {
    if (n < 2 || n > 4096 || a == nullptr) return false;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(a[i])) return false;
    }
    return true;
}

}

inline int find_ep2_exact(int n, const double* a,
                          double* out_x, double* out_k, int* out_count) {
    if (!hunter_detail::valid_real_poles(n, a) ||
        out_x == nullptr || out_k == nullptr || out_count == nullptr) {
        return -1;
    }
    *out_count = 0;

    std::vector<Complex> f_coeff(static_cast<size_t>(n) + 1,
                                 Complex(0.0, 0.0));
    f_coeff[0] = Complex(1.0, 0.0);
    for (int i = 0; i < n; ++i) {
        const Complex ai(a[i], 0.0);
        for (int j = i + 1; j >= 1; --j) {
            f_coeff[static_cast<size_t>(j)] =
                f_coeff[static_cast<size_t>(j - 1)] -
                ai * f_coeff[static_cast<size_t>(j)];
        }
        f_coeff[0] *= -ai;
    }

    Complex sum(0.0, 0.0);
    for (int i = 0; i < n; ++i) sum += Complex(a[i], 0.0);

    std::vector<Complex> b_coeff(static_cast<size_t>(n) + 1,
                                 Complex(0.0, 0.0));
    for (int j = 0; j <= n; ++j) {
        Complex fprime_times_x_minus_s(0.0, 0.0);
        if (j >= 1) fprime_times_x_minus_s +=
            static_cast<double>(j) * f_coeff[static_cast<size_t>(j)];
        if (j < n) fprime_times_x_minus_s -=
            sum * static_cast<double>(j + 1) * f_coeff[static_cast<size_t>(j + 1)];
        b_coeff[static_cast<size_t>(j)] =
            fprime_times_x_minus_s - f_coeff[static_cast<size_t>(j)];
    }

    const Complex leading = b_coeff[static_cast<size_t>(n)];
    if (!hunter_detail::finite_complex(leading) ||
        std::abs(leading) <= std::numeric_limits<double>::min()) {
        return -3;
    }

    CMat companion = CMat::Zero(n, n);
    for (int i = 0; i < n; ++i) {
        companion(i, n - 1) = -b_coeff[static_cast<size_t>(i)] / leading;
    }
    for (int i = 1; i < n; ++i) {
        companion(i, i - 1) = Complex(1.0, 0.0);
    }

    Eigen::ComplexEigenSolver<CMat> solver(companion, false);
    if (solver.info() != Eigen::Success) return -2;

    std::vector<Complex> poles(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) poles[static_cast<size_t>(i)] = Complex(a[i], 0.0);
    const Complex sign = ((n + 1) % 2 == 0)
        ? Complex(1.0, 0.0) : Complex(-1.0, 0.0);

    const CVec roots = solver.eigenvalues();
    for (int i = 0; i < n; ++i) {
        const Complex x = roots(i);
        if (!hunter_detail::finite_complex(x)) continue;

        Complex f_value(0.0, 0.0);
        Complex f_prime(0.0, 0.0);
        factored_f_and_fp(n, poles.data(), x, f_value, f_prime);
        (void)f_value;
        const Complex k = sign * f_prime;
        if (!hunter_detail::finite_complex(k)) continue;

        const int count = *out_count;
        out_x[2 * count] = x.real();
        out_x[2 * count + 1] = x.imag();
        out_k[2 * count] = k.real();
        out_k[2 * count + 1] = k.imag();
        *out_count = count + 1;
    }

    return 0;
}

inline int find_ep3_analytic(double a1, double a3,
                             double* out_a2, double* out_k_ep3,
                             double* out_x_ep3) {
    if (out_a2 == nullptr || out_k_ep3 == nullptr || out_x_ep3 == nullptr ||
        !std::isfinite(a1) || !std::isfinite(a3) || a1 == a3) {
        return -1;
    }

    const long double m = (static_cast<long double>(a1) +
                           static_cast<long double>(a3)) / 2.0L;
    const long double h = (static_cast<long double>(a3) -
                           static_cast<long double>(a1)) / 2.0L;

    long double u = 0.0L;
    if (m != 0.0L) {
        const long double p = -27.0L * m * m / 16.0L;
        const long double q = 27.0L * m * (m * m + 8.0L * h * h) / 32.0L;
        long double delta = (q / 2.0L) * (q / 2.0L) +
                            (p / 3.0L) * (p / 3.0L) * (p / 3.0L);
        if (delta < 0.0L) {
            const long double scale = std::max(1.0L,
                std::abs((q / 2.0L) * (q / 2.0L)) +
                std::abs((p / 3.0L) * (p / 3.0L) * (p / 3.0L)));
            if (delta < -128.0L * std::numeric_limits<long double>::epsilon() * scale) {
                return -1;
            }
            delta = 0.0L;
        }
        const long double root_delta = std::sqrt(delta);
        const long double v = std::cbrt(-q / 2.0L + root_delta) +
                              std::cbrt(-q / 2.0L - root_delta);
        u = v - 3.0L * m / 4.0L;

        for (int iter = 0; iter < 8; ++iter) {
            const long double value = 4.0L * u * u * u +
                                      9.0L * m * u * u + 27.0L * m * h * h;
            const long double deriv = 12.0L * u * u + 18.0L * m * u;
            if (deriv == 0.0L) break;
            const long double next = u - value / deriv;
            if (!std::isfinite(next)) return -1;
            u = next;
        }
    }

    const long double a2 = m + u;
    const long double x0 = (static_cast<long double>(a1) + a2 +
                            static_cast<long double>(a3)) / 3.0L;
    const long double b1 = static_cast<long double>(a1) - x0;
    const long double b2 = a2 - x0;
    const long double b3 = static_cast<long double>(a3) - x0;
    const long double k = -0.5L * (b1 * b1 + b2 * b2 + b3 * b3);

    const double a2_d = static_cast<double>(a2);
    const double k_d = static_cast<double>(k);
    const double x0_d = static_cast<double>(x0);
    if (!std::isfinite(a2_d) || !std::isfinite(k_d) || !std::isfinite(x0_d)) {
        return -1;
    }

    *out_a2 = a2_d;
    *out_k_ep3 = k_d;
    *out_x_ep3 = x0_d;
    return 0;
}

inline int construct_epn(int n, const double* a, double* out_c, double* out_k, double* out_q) {
    if (n < 3 || n > kMaxGeneralOrder || a == nullptr) return -1;
    if (out_c == nullptr || out_k == nullptr || out_q == nullptr) return -1;
    dd_real sum(0.0);
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(a[i])) return -1;
        for (int j = 0; j < i; ++j)
            if (a[i] == a[j]) return -1;
        sum += dd_real(a[i]);
    }
    const dd_real c = sum / dd_real(static_cast<double>(n));
    std::vector<dd_real> b(n);
    dd_real half(0.0);
    for (int i = 0; i < n; ++i) {
        b[i] = dd_real(a[i]) - c;
        half += b[i] * b[i];
    }
    half = half * dd_real(0.5);
    if (!half.finite() || !(half.hi > 0.0)) return -1;

    const std::vector<dd_real> p = poly_from_roots(b);
    std::vector<dd_real> centered(static_cast<std::size_t>(n) - 1);
    for (int k = 0; k <= n - 3; ++k) centered[k] = -(p[k] / half);
    centered[n - 2] = dd_real(1.0);
    const std::vector<dd_real> q = taylor_shift(centered, -c);

    for (int k = 0; k <= n - 2; ++k) {
        out_q[k] = q[k].value();
        if (!std::isfinite(out_q[k])) return -2;
    }
    out_q[n - 2] = 1.0;
    *out_c = c.value();
    *out_k = (n % 2 == 0) ? half.value() : -half.value();
    return (std::isfinite(*out_c) && std::isfinite(*out_k)) ? 0 : -2;
}

inline int find_ep2_general(const FeedbackSystem& sys, double* out_s, double* out_k, int* out_count) {
    if (out_s == nullptr || out_k == nullptr || out_count == nullptr) return -1;
    *out_count = 0;
    const int n = sys.n;
    const int d = sys.q_degree();
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j)
            if (sys.a[i] == sys.a[j]) return -1;

    const dd_real c = sys.a_sum / dd_real(static_cast<double>(n));
    std::vector<dd_real> b(n), b_abs(n), q_abs(sys.q.size());
    for (int i = 0; i < n; ++i) {
        b[i] = dd_real(sys.a[i]) - c;
        b_abs[i] = -abs(b[i]);
    }
    for (std::size_t i = 0; i < sys.q.size(); ++i) q_abs[i] = abs(sys.q[i]);
    const std::vector<dd_real> p = poly_from_roots(b);
    const std::vector<dd_real> p_abs = poly_from_roots(b_abs);
    const std::vector<dd_real> q = taylor_shift(sys.q, c);
    const std::vector<dd_real> q_maj = taylor_shift(q_abs, abs(c));

    const int degree = n + d - 1;
    MonicPolynomial poly;
    poly.c.assign(static_cast<std::size_t>(degree) + 1, dd_real(0.0));
    std::vector<dd_real> maj(static_cast<std::size_t>(degree) + 1, dd_real(0.0));
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= d; ++j) {
            if (i + j == 0) continue;
            poly.c[i + j - 1] += dd_real(static_cast<double>(i - j)) * p[i] * q[j];
            maj[i + j - 1] += dd_real(static_cast<double>(i + j)) * p_abs[i] * q_maj[j];
        }
    const dd_real lead(static_cast<double>(n - d));
    poly.maj.resize(maj.size());
    for (int i = 0; i <= degree; ++i) {
        poly.c[i] = poly.c[i] / lead;
        poly.maj[i] = maj[i].value() / lead.hi;
        if (!poly.c[i].finite() || !std::isfinite(poly.maj[i])) return -2;
    }
    poly.c[degree] = dd_real(1.0);

    std::vector<ClusterRoot> roots;
    if (!solve_clustered(poly, false, roots)) return -2;
    std::vector<dd_complex> a_jet;
    const dd_real sign(-sys.sgn);
    std::vector<std::pair<Complex, Complex>> found;
    for (const ClusterRoot& r : roots) {
        const dd_complex s = r.z + dd_complex(c);
        sys.pole_taylor(s, 1, a_jet);
        dd_complex q0(0.0), q1(0.0);
        for (int i = d; i >= 0; --i) {
            q1 = q1 * s + q0;
            q0 = q0 * s + dd_complex(sys.q[i]);
        }
        const double maj_q = sys.q_majorant(abs_d(s));
        const bool ratio_of_slopes = abs_d(q0) <= 1e-13 * maj_q;
        const dd_complex den = ratio_of_slopes ? q1 : q0;
        if (den.is_zero()) continue;
        if (ratio_of_slopes && abs_d(a_jet[0]) > 1e-10 * std::pow(1.0 + sys.scale(), n)) continue;
        const Complex k = (a_jet[ratio_of_slopes ? 1 : 0] / den * sign).value();
        Complex x = s.value();
        if (!is_finite_complex(x) || !is_finite_complex(k)) continue;
        Complex kk = k;
        if (std::fabs(x.imag()) <= 1e-18 * (1.0 + std::abs(x))) {
            x = Complex(x.real(), 0.0);
            kk = Complex(k.real(), 0.0);
        }
        for (int m = 0; m < r.multiplicity; ++m) found.emplace_back(x, kk);
    }
    std::sort(found.begin(), found.end(), [](const auto& u, const auto& v) {
        return u.first.real() > v.first.real() ||
               (u.first.real() == v.first.real() && u.first.imag() > v.first.imag());
    });
    for (std::size_t i = 0; i < found.size(); ++i) {
        out_s[2 * i] = found[i].first.real();
        out_s[2 * i + 1] = found[i].first.imag();
        out_k[2 * i] = found[i].second.real();
        out_k[2 * i + 1] = found[i].second.imag();
    }
    *out_count = static_cast<int>(found.size());
    return 0;
}

}

#endif
