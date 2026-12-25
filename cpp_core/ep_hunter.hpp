#pragma once

// Milestone 3: exact EP2 breakaway roots and the analytic n=3 EP3 slice.

#ifndef EP_HUNTER_HPP
#define EP_HUNTER_HPP

#include "solver.hpp"

#include <cmath>
#include <complex>
#include <limits>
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

} // namespace hunter_detail

// Find all roots of B(x) = f'(x)(x - S) - f(x), where f(x) = prod(x-a_i).
// The output buffers contain interleaved real/imaginary pairs and are owned by
// the caller.  Every finite root receives K = (-1)^(n+1) f'(x).
inline int find_ep2_exact(int n, const double* a,
                          double* out_x, double* out_k, int* out_count) {
    if (!hunter_detail::valid_real_poles(n, a) ||
        out_x == nullptr || out_k == nullptr || out_count == nullptr) {
        return -1;
    }
    *out_count = 0;

    // Build f in ascending powers without dividing by (x-a_i).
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

    // B has degree n and leading coefficient n-1.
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

// Solve the real n=3 EP3 slice with fixed distinct real a1 and a3.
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

    // For u = a2-m, the EP3 condition is
    // 4u^3 + 9m u^2 + 27m h^2 = 0.  Its discriminant is non-negative,
    // so there is exactly one real root for h != 0.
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

        // A few long-double Newton steps remove Cardano cancellation error.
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

} // namespace ep

#endif // EP_HUNTER_HPP
