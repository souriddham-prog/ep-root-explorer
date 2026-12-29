#pragma once

#ifndef EP_CONTROL_SIM_HPP
#define EP_CONTROL_SIM_HPP

#include "solver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include <Eigen/Dense>

namespace ep {

inline int compute_step_response(
    int n,
    const double* a,
    double k_re,
    int include_zero,
    int num_samples,
    double t_max_override,
    double* out_t,
    double* out_y,
    double* out_metrics
) {
    if (n < 2 || n > 15 || num_samples < 2) return -1;
    if (a == nullptr || out_t == nullptr || out_y == nullptr || out_metrics == nullptr) return -1;
    if (!std::isfinite(k_re) || !std::isfinite(t_max_override)) return -1;

    double z0 = 0.0;
    std::vector<Complex> a_c(n);
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(a[i])) return -1;
        z0 += a[i];
        a_c[i] = Complex(a[i], 0.0);
    }
    if (!std::isfinite(z0)) return -1;

    std::vector<double> poly(n + 1, 0.0);
    poly[0] = 1.0;
    for (int i = 0; i < n; ++i) {
        double ai = a[i];
        for (int k = i + 1; k >= 1; --k) {
            poly[k] = poly[k - 1] - ai * poly[k];
        }
        poly[0] = -ai * poly[0];
    }

    std::vector<double> c(n);
    for (int k = 0; k < n; ++k) {
        c[k] = poly[k];
    }
    double sgn = (n % 2 == 0) ? 1.0 : -1.0;
    c[1] += sgn * k_re;
    c[0] -= sgn * k_re * z0;

    for (int k = 0; k < n; ++k) {
        if (!std::isfinite(c[k])) return -1;
    }
    if (std::abs(c[0]) < 1e-12) return -1;

    std::vector<Complex> roots;
    Complex K(k_re, 0.0);
    bool ok = solve_companion(n, a_c.data(), K, roots);
    if (!ok) {
        ok = solve_aberth(n, a_c.data(), K, roots);
    }
    if (!ok || static_cast<int>(roots.size()) != n) return -2;

    double stable = 1.0;
    double sigma_dom = std::numeric_limits<double>::infinity();
    bool has_complex = false;
    double best_re = -std::numeric_limits<double>::infinity();
    double best_zeta = -1.0;

    for (int i = 0; i < n; ++i) {
        if (!is_finite_complex(roots[i])) return -2;
        double re = roots[i].real();
        double im = roots[i].imag();
        if (re >= -1e-9) {
            stable = 0.0;
        }
        sigma_dom = std::min(sigma_dom, std::abs(re));
        if (std::abs(im) > 1e-9) {
            double mag = std::hypot(re, im);
            if (mag > 0.0 && re > best_re) {
                has_complex = true;
                best_re = re;
                best_zeta = -re / mag;
            }
        }
    }

    double zeta = -1.0;
    if (stable > 0.5) {
        zeta = has_complex ? best_zeta : 1.0;
    }

    double t_max = (t_max_override > 0.0)
        ? t_max_override
        : (stable > 0.5 ? std::clamp(7.0 / sigma_dom, 2.0, 60.0) : 5.0);
    if (!std::isfinite(t_max) || t_max <= 0.0) return -1;

    double dt = t_max / static_cast<double>(num_samples - 1);
    if (!std::isfinite(dt) || dt <= 0.0) return -1;

    int dim = n + 1;
    Eigen::MatrixXd A_aug = Eigen::MatrixXd::Zero(dim, dim);
    for (int i = 0; i < n - 1; ++i) {
        A_aug(i, i + 1) = 1.0;
    }
    for (int j = 0; j < n; ++j) {
        A_aug(n - 1, j) = -c[j];
    }
    A_aug(n - 1, n) = 1.0;

    Eigen::MatrixXd B = A_aug * dt;
    double norm = B.cwiseAbs().rowwise().sum().maxCoeff();
    if (!std::isfinite(norm)) return -2;

    int scale_pow = 0;
    if (norm > 0.125) {
        scale_pow = static_cast<int>(std::ceil(std::log2(norm / 0.125)));
        if (scale_pow < 0) scale_pow = 0;
        if (scale_pow > 60) return -2;
    }

    Eigen::MatrixXd S = B * std::ldexp(1.0, -scale_pow);
    Eigen::MatrixXd M = Eigen::MatrixXd::Identity(dim, dim);
    Eigen::MatrixXd term = M;
    for (int p = 1; p <= 12; ++p) {
        term = (term * S) / static_cast<double>(p);
        M += term;
    }
    for (int s = 0; s < scale_pow; ++s) {
        M = M * M;
        if (!M.allFinite()) return -2;
    }
    if (!M.allFinite()) return -2;

    bool use_zero = (include_zero != 0) && (std::abs(z0) >= 1e-12);
    double c0 = c[0];
    double c1_zero = use_zero ? -(c0 / z0) : 0.0;

    Eigen::VectorXd z = Eigen::VectorXd::Zero(dim);
    z(n) = 1.0;

    double max_y = 0.0;
    double settling_time = 0.0;

    for (int k = 0; k < num_samples; ++k) {
        double t = (k == num_samples - 1) ? t_max : (static_cast<double>(k) * dt);
        double y_raw = c0 * z(0) + c1_zero * z(1);
        if (!std::isfinite(t) || !std::isfinite(y_raw)) return -2;

        double y = std::clamp(y_raw, -1e4, 1e4);
        out_t[k] = t;
        out_y[k] = y;

        if (stable > 0.5) {
            if (k == 0 || y > max_y) max_y = y;
            if (std::abs(y - 1.0) > 0.02) settling_time = t;
        }

        if (k + 1 < num_samples) {
            z = M * z;
        }
    }

    double overshoot_pct = (stable > 0.5) ? std::max(0.0, (max_y - 1.0) * 100.0) : -1.0;
    double settling_out = (stable > 0.5) ? settling_time : -1.0;

    if (!std::isfinite(zeta) || !std::isfinite(overshoot_pct) ||
        !std::isfinite(settling_out) || !std::isfinite(t_max)) {
        return -2;
    }

    out_metrics[0] = stable;
    out_metrics[1] = zeta;
    out_metrics[2] = overshoot_pct;
    out_metrics[3] = settling_out;
    out_metrics[4] = t_max;

    return 0;
}

}

#endif
