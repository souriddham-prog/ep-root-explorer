#pragma once

#ifndef EP_SOLVER_HPP
#define EP_SOLVER_HPP

#include <algorithm>
#include <cmath>
#include <complex>
#include <utility>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

namespace ep {

using Complex = std::complex<double>;
using CVec = Eigen::VectorXcd;
using CMat = Eigen::MatrixXcd;

inline bool is_finite_complex(const Complex& z) {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

inline void factored_f_and_fp(int n, const Complex* a, const Complex& x,
                              Complex& f, Complex& fp) {
    std::vector<Complex> pref(n + 1), suff(n + 1);
    pref[0] = Complex(1.0, 0.0);
    for (int i = 0; i < n; ++i) pref[i + 1] = pref[i] * (x - a[i]);
    suff[n] = Complex(1.0, 0.0);
    for (int i = n - 1; i >= 0; --i) suff[i] = suff[i + 1] * (x - a[i]);
    f = pref[n];
    fp = Complex(0.0, 0.0);
    for (int k = 0; k < n; ++k) fp += pref[k] * suff[k + 1];
}

inline bool solve_companion(int n, const Complex* a, const Complex& K,
                            std::vector<Complex>& roots) {
    roots.clear();
    if (n < 1 || a == nullptr || !is_finite_complex(K)) return false;
    for (int i = 0; i < n; ++i) {
        if (!is_finite_complex(a[i])) return false;
    }

    if (n == 1) {
        if (std::abs(Complex(1.0, 0.0) - K) <= 1e-15) return false;
        roots.assign(1, a[0]);
        return true;
    }

    Complex S(0.0, 0.0);
    for (int i = 0; i < n; ++i) S += a[i];

    CVec poly = CVec::Zero(n + 1);
    poly(0) = Complex(1.0, 0.0);
    for (int i = 0; i < n; ++i) {
        CVec np = CVec::Zero(n + 1);
        Complex ai = a[i];
        for (int k = 0; k <= i + 1; ++k) {
            Complex prev = (k - 1 >= 0) ? poly(k - 1) : Complex(0.0, 0.0);
            np(k) = prev - ai * poly(k);
        }
        poly = np;
    }

    CVec c = poly;
    Complex sgn = (n % 2 == 0) ? Complex(1.0, 0.0) : Complex(-1.0, 0.0);
    c(1) += sgn * K;
    c(0) -= sgn * K * S;

    for (int i = 0; i <= n; ++i) {
        if (!is_finite_complex(c(i))) return false;
    }

    CMat C = CMat::Zero(n, n);
    for (int i = 0; i < n; ++i) C(i, n - 1) = -c(i);
    for (int i = 1; i < n; ++i) C(i, i - 1) = Complex(1.0, 0.0);

    Eigen::ComplexEigenSolver<CMat> ces(C, false);
    if (ces.info() != Eigen::Success) return false;

    CVec eig = ces.eigenvalues();
    if (eig.size() != n) return false;

    roots.resize(n);
    for (int i = 0; i < n; ++i) {
        if (!is_finite_complex(eig(i))) return false;
        roots[i] = eig(i);
    }
    return true;
}

inline bool solve_aberth(int n, const Complex* a, const Complex& K,
                         std::vector<Complex>& roots) {
    roots.clear();
    if (n < 1 || a == nullptr || !is_finite_complex(K)) return false;
    for (int i = 0; i < n; ++i) {
        if (!is_finite_complex(a[i])) return false;
    }

    if (n == 1) {
        if (std::abs(Complex(1.0, 0.0) - K) <= 1e-15) return false;
        roots.assign(1, a[0]);
        return true;
    }

    Complex S(0.0, 0.0);
    double M = 0.0;
    for (int i = 0; i < n; ++i) {
        S += a[i];
        M = std::max(M, std::abs(a[i]));
    }
    if (!is_finite_complex(S) || !std::isfinite(M)) return false;

    Complex sgn = (n % 2 == 0) ? Complex(1.0, 0.0) : Complex(-1.0, 0.0);

    double term1 = 2.0 * M;
    double term2 = 2.0 * std::abs(S);
    double term3 = 0.0;
    double k_abs = std::abs(K);
    if (n > 1 && k_abs > 0.0) {
        double dn = static_cast<double>(n);
        double log_term = (std::log(1.5) + std::log(k_abs) + dn * std::log(2.0)) / (dn - 1.0);
        if (log_term < 700.0) {
            term3 = std::exp(log_term);
        } else {
            return false;
        }
    }
    double R = std::max({term1, term2, term3}) + 1.0;
    if (!std::isfinite(R) || R < 1.0) R = 1.0;

    roots.resize(n);
    const double pi = std::acos(-1.0);
    for (int k = 0; k < n; ++k) {
        double ang = 2.0 * pi * (static_cast<double>(k) + 0.37) / static_cast<double>(n);
        roots[k] = R * Complex(std::cos(ang), std::sin(ang));
        if (!is_finite_complex(roots[k])) return false;
    }

    const double tol = 1e-14;
    const int max_iter = 200;
    for (int it = 0; it < max_iter; ++it) {
        std::vector<Complex> newroots(n);
        double maxcorr = 0.0;
        for (int i = 0; i < n; ++i) {
            Complex z = roots[i];
            Complex f, fp;
            factored_f_and_fp(n, a, z, f, fp);
            Complex Pz = f + sgn * K * (z - S);
            Complex Ppz = fp + sgn * K;
            if (!is_finite_complex(Pz) || !is_finite_complex(Ppz)) return false;

            Complex w;
            if (std::abs(Ppz) < 1e-290) {
                if (std::abs(Pz) > 1e-12) return false;
                w = Complex(0.0, 0.0);
            } else {
                w = Pz / Ppz;
            }
            if (!is_finite_complex(w)) return false;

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
            if (!is_finite_complex(corr)) return false;

            Complex zn = z - corr;
            if (!is_finite_complex(zn)) return false;

            newroots[i] = zn;
            double c_abs = std::abs(corr);
            if (!std::isfinite(c_abs)) return false;
            maxcorr = std::max(maxcorr, c_abs);
        }
        roots = std::move(newroots);
        if (maxcorr < tol) {
            for (int i = 0; i < n; ++i) {
                if (!is_finite_complex(roots[i])) return false;
            }
            return true;
        }
    }
    return false;
}

}

#endif
