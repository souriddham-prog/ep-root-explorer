#pragma once

// EP Root-Locus Explorer — Milestone 1 complex-native solver core.
//
// solve_companion : monic companion matrix via Eigen::ComplexEigenSolver<Eigen::MatrixXcd>
// solve_aberth   : factored-form Aberth-Ehrlich (prefix/suffix products, no monomial expansion)
//
// Both solve P(x; K) = prod(x - a_i) + (-1)^n * K * (x - S) = 0,  S = sum(a_i),
// accepting complex K = K_re + i*K_im.

#ifndef EP_SOLVER_HPP
#define EP_SOLVER_HPP

#include <complex>
#include <vector>
#include <cmath>
#include <algorithm>
#include <utility>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

namespace ep {

using Complex = std::complex<double>;
using CVec = Eigen::VectorXcd;
using CMat = Eigen::MatrixXcd;

// Evaluate f(x) = prod(x - a_i) and f'(x) = sum_k prod_{j != k} (x - a_j)
// directly in factored form using prefix/suffix products (no monomial expansion,
// no division by (x - a_i), so it stays safe when x is close to a pole).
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

//------------------------------------------------------------------------------
// Companion-matrix solver (monic form, Eigen ComplexEigenSolver)
//------------------------------------------------------------------------------
inline void solve_companion(int n, const Complex* a, const Complex& K,
                            std::vector<Complex>& roots) {
    roots.assign(n, Complex(0.0, 0.0));
    if (n < 1) return;

    Complex S(0.0, 0.0);
    for (int i = 0; i < n; ++i) S += a[i];

    // f(x) = prod(x - a_i) = sum_{j=0}^{n} poly[j] x^j,  poly[n] = 1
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

    // P(x) = f(x) + (-1)^n K (x - S)
    //      = x^n + ... + c_1 x + c_0
    // c_j = poly[j] for j >= 2 ; c_1 = poly[1] + (-1)^n K ; c_0 = poly[0] - (-1)^n K S
    CVec c = poly;
    Complex sgn = (n % 2 == 0) ? Complex(1.0, 0.0) : Complex(-1.0, 0.0);
    c(1) += sgn * K;
    c(0) -= sgn * K * S;

    // Frobenius companion matrix (last-column form):
    // det(lambda I - C) = lambda^n + c[n-1] lambda^{n-1} + ... + c[1] lambda + c[0]
    CMat C = CMat::Zero(n, n);
    for (int i = 0; i < n; ++i) C(i, n - 1) = -c(i); // last column = -c_0 ... -c_{n-1}
    for (int i = 1; i < n; ++i) C(i, i - 1) = Complex(1.0, 0.0); // subdiagonal ones

    Eigen::ComplexEigenSolver<CMat> ces(C);
    CVec eig = ces.eigenvalues();
    for (int i = 0; i < n; ++i) roots[i] = eig(i);
}

//------------------------------------------------------------------------------
// Factored-form Aberth-Ehrlich solver
//------------------------------------------------------------------------------
inline void solve_aberth(int n, const Complex* a, const Complex& K,
                         std::vector<Complex>& roots) {
    roots.assign(n, Complex(0.0, 0.0));
    if (n < 1) return;

    Complex S(0.0, 0.0);
    double M = 0.0;
    for (int i = 0; i < n; ++i) {
        S += a[i];
        M = std::max(M, std::abs(a[i]));
    }
    Complex sgn = (n % 2 == 0) ? Complex(1.0, 0.0) : Complex(-1.0, 0.0);

    // Cauchy-type bound enclosing all roots:
    // |x| <= max( 2*max|a_i|, 2|S|, (1.5 |K| 2^n)^(1/(n-1)) ) + 1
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
    for (int k = 0; k < n; ++k) {
        double ang = 2.0 * pi * static_cast<double>(k) / static_cast<double>(n);
        roots[k] = R * Complex(std::cos(ang), std::sin(ang));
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

            Complex w = (std::abs(Ppz) < 1e-290) ? Complex(0.0, 0.0) : (Pz / Ppz);

            Complex sum_inv(0.0, 0.0);
            for (int j = 0; j < n; ++j) {
                if (j == i) continue;
                Complex diff = z - roots[j];
                if (std::abs(diff) < 1e-14) {
                    sum_inv += Complex(1.0e12, 0.0); // guard coalesced pair
                } else {
                    sum_inv += Complex(1.0, 0.0) / diff;
                }
            }

            Complex denom = Complex(1.0, 0.0) - w * sum_inv;
            Complex corr = (std::abs(denom) < 1e-290) ? w : (w / denom);
            newroots[i] = z - corr;
            maxcorr = std::max(maxcorr, std::abs(corr));
        }
        roots = std::move(newroots);
        if (maxcorr < tol) return; // converged to machine precision
    }
    // Best-effort roots returned even if the iteration limit was reached.
}

} // namespace ep

#endif // EP_SOLVER_HPP
