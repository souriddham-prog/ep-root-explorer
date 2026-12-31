#pragma once

#ifndef EP_CLUSTER_SOLVER_HPP
#define EP_CLUSTER_SOLVER_HPP

#include "dd_real.hpp"
#include "solver.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numeric>
#include <vector>

namespace ep {

constexpr int kMaxGeneralOrder = 64;
constexpr double kInputRoundoff = 4.0 * 1.1102230246251565e-16;
constexpr double kDoubleDoubleRoundoff = 8.0779356694631609e-28;

struct ClusterRoot {
    dd_complex z;
    int multiplicity = 1;
};

class RootSystem {
public:
    virtual ~RootSystem() = default;
    virtual int degree() const = 0;
    virtual void eval64(const Complex& s, Complex& p, Complex& dp, double& bound) const = 0;
    virtual void taylor(const dd_complex& s, int kmax, std::vector<dd_complex>& out) const = 0;
    virtual double input_bound(const Complex& s, int j) const = 0;
    virtual Complex center() const = 0;
    virtual double radius() const = 0;
    virtual double scale() const = 0;
};

inline double binomial(int n, int k) {
    double r = 1.0;
    for (int i = 1; i <= k; ++i) r = r * static_cast<double>(n - k + i) / static_cast<double>(i);
    return r;
}

inline std::vector<dd_real> taylor_shift(const std::vector<dd_real>& c, const dd_real& x0) {
    std::vector<dd_real> r = c;
    const int d = static_cast<int>(r.size()) - 1;
    for (int i = 0; i < d; ++i)
        for (int k = d - 1; k >= i; --k) r[k] += x0 * r[k + 1];
    return r;
}

inline std::vector<dd_real> poly_from_roots(const std::vector<dd_real>& b) {
    std::vector<dd_real> p(b.size() + 1, dd_real(0.0));
    p[0] = dd_real(1.0);
    for (std::size_t i = 0; i < b.size(); ++i) {
        for (std::size_t k = i + 1; k >= 1; --k) p[k] = p[k - 1] - b[i] * p[k];
        p[0] = -(b[i] * p[0]);
    }
    return p;
}

inline double root_radius(const std::vector<double>& mag) {
    const int n = static_cast<int>(mag.size()) - 1;
    double r = 0.0;
    for (int k = 0; k < n; ++k)
        if (mag[k] > 0.0) r = std::max(r, std::exp(std::log(mag[k] / mag[n]) / static_cast<double>(n - k)));
    return 2.0 * r;
}

struct FeedbackSystem final : public RootSystem {
    int n = 0;
    std::vector<double> a;
    std::vector<dd_real> q;
    Complex k = Complex(0.0, 0.0);
    double sgn = 1.0;
    dd_real a_sum;

    int degree() const override { return n; }
    int q_degree() const { return static_cast<int>(q.size()) - 1; }
    bool real_gain() const { return k.imag() == 0.0; }

    void q_jet64(const Complex& s, Complex& q0, Complex& q1, Complex& q2) const {
        q0 = q1 = q2 = Complex(0.0, 0.0);
        for (int i = q_degree(); i >= 0; --i) {
            q2 = q2 * s + 2.0 * q1;
            q1 = q1 * s + q0;
            q0 = q0 * s + q[i].hi;
        }
    }

    void a_jet64(const Complex& s, Complex& a0, Complex& a1, Complex& a2) const {
        a0 = Complex(1.0, 0.0);
        a1 = a2 = Complex(0.0, 0.0);
        for (int i = 0; i < n; ++i) {
            const Complex y = s - a[i];
            a2 = a2 * y + 2.0 * a1;
            a1 = a1 * y + a0;
            a0 = a0 * y;
        }
    }

    double q_majorant(double r) const {
        double v = 0.0;
        for (int i = q_degree(); i >= 0; --i) v = v * r + std::fabs(q[i].hi);
        return v;
    }

    void eval64(const Complex& s, Complex& p, Complex& dp, double& bound) const override {
        Complex a0, a1, a2, q0, q1, q2;
        a_jet64(s, a0, a1, a2);
        q_jet64(s, q0, q1, q2);
        const Complex g = sgn * k;
        p = a0 + g * q0;
        dp = a1 + g * q1;
        bound = static_cast<double>(n) * std::abs(a0) + std::abs(k) * q_majorant(std::abs(s)) * (q_degree() + 2.0);
    }

    dd_complex q_eval(const dd_complex& s) const {
        dd_complex v(0.0);
        for (int i = q_degree(); i >= 0; --i) v = v * s + dd_complex(q[i]);
        return v;
    }

    void pole_taylor(const dd_complex& s, int kmax, std::vector<dd_complex>& out) const {
        std::vector<dd_complex> y(n);
        double lo = std::numeric_limits<double>::infinity(), hi = 0.0;
        for (int i = 0; i < n; ++i) {
            y[i] = s - dd_complex(a[i]);
            const double m = abs_d(y[i]);
            lo = std::min(lo, m);
            hi = std::max(hi, m);
        }
        out.assign(static_cast<std::size_t>(kmax) + 1, dd_complex(0.0));
        out[0] = dd_complex(1.0);
        if (kmax > 0 && lo <= 0.1 * hi) {
            for (int i = 0; i < n; ++i) {
                for (int j = std::min(kmax, i + 1); j >= 1; --j) out[j] = out[j] * y[i] + out[j - 1];
                out[0] = out[0] * y[i];
            }
            return;
        }
        for (int i = 0; i < n; ++i) out[0] = out[0] * y[i];
        if (kmax == 0) return;
        std::vector<dd_complex> inv(n), pw(n, dd_complex(1.0)), sum(static_cast<std::size_t>(kmax) + 1);
        for (int i = 0; i < n; ++i) inv[i] = dd_complex(1.0) / y[i];
        for (int j = 1; j <= kmax; ++j) {
            sum[j] = dd_complex(0.0);
            for (int i = 0; i < n; ++i) {
                pw[i] = pw[i] * inv[i];
                sum[j] += pw[i];
            }
            dd_complex acc(0.0);
            for (int l = 1; l <= j; ++l) {
                const dd_complex term = sum[l] * out[j - l];
                acc = (l % 2 == 1) ? acc + term : acc - term;
            }
            out[j] = acc / dd_real(static_cast<double>(j));
        }
    }

    void taylor(const dd_complex& s, int kmax, std::vector<dd_complex>& out) const override {
        pole_taylor(s, kmax, out);
        const int d = q_degree();
        const dd_complex g(dd_real(sgn * k.real()), dd_real(sgn * k.imag()));
        std::vector<dd_complex> w(q.begin(), q.end());
        for (int j = 0; j <= std::min(kmax, d); ++j) {
            for (int i = d - 1; i >= j; --i) w[i] += s * w[i + 1];
            out[j] += g * w[j];
        }
    }

    double input_bound(const Complex& s, int j) const override {
        double total = 0.0;
        std::vector<double> c(static_cast<std::size_t>(j) + 1);
        for (int skip = 0; skip < n; ++skip) {
            std::fill(c.begin(), c.end(), 0.0);
            c[0] = 1.0;
            for (int i = 0; i < n; ++i) {
                if (i == skip) continue;
                const double y = std::abs(s - a[i]);
                for (int l = j; l >= 1; --l) c[l] = c[l] * y + c[l - 1];
                c[0] *= y;
            }
            total += std::fabs(a[skip]) * c[j];
        }
        const double r = std::abs(s);
        double qs = 0.0;
        for (int i = q_degree(); i >= j; --i) qs = qs * r + std::fabs(q[i].hi) * binomial(i, j);
        return total + 2.0 * std::abs(k) * qs;
    }

    Complex center() const override { return Complex(a_sum.value() / n, 0.0); }

    double scale() const override {
        double v = 0.0;
        for (int i = 0; i < n; ++i) v = std::max(v, std::fabs(a[i] - center().real()));
        return v;
    }

    double radius() const override {
        const dd_real c(center().real());
        std::vector<dd_real> b(n);
        for (int i = 0; i < n; ++i) b[i] = dd_real(a[i]) - c;
        const std::vector<dd_real> p = poly_from_roots(b);
        const std::vector<dd_real> qc = taylor_shift(q, c);
        std::vector<double> mag(static_cast<std::size_t>(n) + 1);
        for (int i = 0; i <= n; ++i) {
            mag[i] = std::fabs(p[i].hi);
            if (i <= q_degree()) mag[i] += std::abs(k) * std::fabs(qc[i].hi);
        }
        return root_radius(mag);
    }
};

struct MonicPolynomial final : public RootSystem {
    std::vector<dd_real> c;
    std::vector<double> maj;

    int degree() const override { return static_cast<int>(c.size()) - 1; }

    void eval64(const Complex& s, Complex& p, Complex& dp, double& bound) const override {
        p = dp = Complex(0.0, 0.0);
        bound = 0.0;
        const double r = std::abs(s);
        for (int i = degree(); i >= 0; --i) {
            dp = dp * s + p;
            p = p * s + c[i].hi;
            bound = bound * r + std::fabs(c[i].hi);
        }
        bound *= degree() + 1.0;
    }

    void taylor(const dd_complex& s, int kmax, std::vector<dd_complex>& out) const override {
        const int d = degree();
        std::vector<dd_complex> w(c.begin(), c.end());
        out.assign(static_cast<std::size_t>(kmax) + 1, dd_complex(0.0));
        for (int j = 0; j <= std::min(kmax, d); ++j) {
            for (int i = d - 1; i >= j; --i) w[i] += s * w[i + 1];
            out[j] = w[j];
        }
    }

    double input_bound(const Complex& s, int j) const override {
        const double r = std::abs(s);
        double v = 0.0;
        for (int i = degree(); i >= j; --i) v = v * r + maj[i] * binomial(i, j);
        return v * (degree() + 1.0);
    }

    Complex center() const override { return Complex(-c[degree() - 1].hi / degree(), 0.0); }

    double scale() const override { return root_radius(maj); }

    double radius() const override {
        std::vector<double> mag(c.size());
        for (std::size_t i = 0; i < c.size(); ++i) mag[i] = std::fabs(c[i].hi);
        return root_radius(mag);
    }
};

inline int build_feedback_system(int n, const double* a, int q_len, const double* q,
                                 double k_re, double k_im, FeedbackSystem& sys) {
    if (n < 2 || n > kMaxGeneralOrder || a == nullptr) return -1;
    if (!std::isfinite(k_re) || !std::isfinite(k_im)) return -1;
    sys.n = n;
    sys.a.assign(a, a + n);
    sys.a_sum = dd_real(0.0);
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(a[i])) return -1;
        sys.a_sum += dd_real(a[i]);
    }
    if (!sys.a_sum.finite()) return -1;
    sys.k = Complex(k_re, k_im);
    sys.sgn = (n % 2 == 0) ? 1.0 : -1.0;
    sys.q.clear();
    if (q == nullptr || q_len == 0) {
        if (q_len != 0) return -1;
        sys.q.push_back(-sys.a_sum);
        sys.q.push_back(dd_real(1.0));
        return 0;
    }
    if (q_len < 2 || q_len > n) return -1;
    for (int i = 0; i < q_len; ++i) {
        if (!std::isfinite(q[i])) return -1;
        sys.q.push_back(dd_real(q[i]));
    }
    return q[q_len - 1] == 1.0 ? 0 : -1;
}

inline bool default_linear_feedback(const FeedbackSystem& sys) {
    return sys.q_degree() == 1 && sys.q[0].value() == -sys.a_sum.value();
}

inline bool aberth64(const RootSystem& sys, std::vector<Complex>& z) {
    const int n = sys.degree();
    const Complex c = sys.center();
    double r = sys.radius();
    if (!std::isfinite(r)) return false;
    if (!(r > 0.0)) r = 1e-3 * std::max(1.0, std::abs(c));
    z.resize(n);
    const double pi = std::acos(-1.0);
    for (int i = 0; i < n; ++i) z[i] = c + std::polar(r, 2.0 * pi * (i + 0.37) / n);
    std::vector<char> done(n, 0);
    for (int it = 0; it < 600; ++it) {
        bool active = false;
        for (int i = 0; i < n; ++i) {
            if (done[i]) continue;
            Complex p, dp;
            double bound = 0.0;
            sys.eval64(z[i], p, dp, bound);
            if (!is_finite_complex(p) || !is_finite_complex(dp)) return false;
            if (std::abs(p) <= 2.3e-16 * bound) {
                done[i] = 1;
                continue;
            }
            Complex rep(0.0, 0.0);
            for (int j = 0; j < n; ++j) {
                if (j == i) continue;
                Complex d = z[i] - z[j];
                if (std::abs(d) == 0.0) d = Complex(1e-14 * (1.0 + std::abs(z[i])), 0.0);
                rep += 1.0 / d;
            }
            const Complex den = dp / p - rep;
            if (std::abs(den) == 0.0) return false;
            const Complex step = 1.0 / den;
            if (!is_finite_complex(step)) return false;
            z[i] -= step;
            if (std::abs(step) <= 2.3e-16 * std::abs(z[i])) done[i] = 1;
            else active = true;
        }
        if (!active) return true;
    }
    return true;
}

inline bool lock_centroid(const RootSystem& sys, int m, dd_complex& s, double reach, std::vector<dd_complex>& jet) {
    const Complex start = s.value();
    for (int it = 0; it < 20; ++it) {
        sys.taylor(s, m, jet);
        if (jet[m].is_zero()) return false;
        const dd_complex step = jet[m - 1] / (jet[m] * dd_real(static_cast<double>(m)));
        if (!step.finite()) return false;
        s -= step;
        if (std::abs(s.value() - start) > reach) return false;
        if (abs_d(step) <= 1e-29 * (1e-3 + abs_d(s))) break;
    }
    sys.taylor(s, m, jet);
    return true;
}

inline bool try_coalesce(const RootSystem& sys, int m, double eps, double diameter, dd_complex& s) {
    std::vector<dd_complex> jet;
    const double reach = 2.0 * diameter + 1e-12 * (1.0 + abs_d(s));
    if (!lock_centroid(sys, m, s, reach, jet)) return false;
    const Complex c = s.value();
    for (int j = 0; j + 1 < m; ++j)
        if (!(abs_d(jet[j]) <= eps * sys.input_bound(c, j))) return false;
    return true;
}

inline double uncertainty_radius(const RootSystem& sys, const dd_complex& s, int m) {
    std::vector<dd_complex> jet;
    sys.taylor(s, m, jet);
    const double lead = abs_d(jet[m]);
    if (!(lead > 0.0)) return std::numeric_limits<double>::infinity();
    return std::pow(16.0 * kInputRoundoff * sys.input_bound(s.value(), 0) / lead, 1.0 / m);
}

inline bool polish_dd(const RootSystem& sys, std::vector<ClusterRoot>& roots, int min_iter) {
    const std::size_t n = roots.size();
    std::vector<dd_complex> jet;
    double worst = 0.0;
    for (int it = 0; it < 60; ++it) {
        worst = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            if (roots[i].multiplicity != 1) continue;
            sys.taylor(roots[i].z, 1, jet);
            Complex p64, dp64;
            double bound = 0.0;
            sys.eval64(roots[i].z.value(), p64, dp64, bound);
            if (abs_d(jet[0]) <= 1e-31 * bound) continue;
            dd_complex rep(0.0);
            for (std::size_t j = 0; j < n; ++j) {
                if (j == i) continue;
                dd_complex d = roots[i].z - roots[j].z;
                if (d.is_zero()) d = dd_complex(1e-20 * (1.0 + abs_d(roots[i].z)));
                rep += dd_complex(static_cast<double>(roots[j].multiplicity)) / d;
            }
            const dd_complex den = jet[1] / jet[0] - rep;
            if (den.is_zero()) return false;
            const dd_complex step = dd_complex(1.0) / den;
            if (!step.finite()) return false;
            roots[i].z -= step;
            worst = std::max(worst, abs_d(step) / (1.0 + abs_d(roots[i].z)));
        }
        if (it + 1 >= min_iter && worst <= 1e-20) return true;
    }
    return worst <= 1e-13;
}

inline bool solve_clustered(const RootSystem& sys, bool resolve_input_bits, std::vector<ClusterRoot>& roots) {
    const int n = sys.degree();
    std::vector<Complex> z;
    roots.clear();
    if (!aberth64(sys, z)) return false;

    const double scale = sys.scale();
    const double eps = resolve_input_bits ? kDoubleDoubleRoundoff : kInputRoundoff;
    std::vector<char> used(n, 0);

    for (int i = 0; i < n; ++i) {
        if (used[i]) continue;
        std::vector<int> near;
        for (int j = 0; j < n; ++j)
            if (!used[j] && std::abs(z[j] - z[i]) <= 0.25 * scale + 1e-4) near.push_back(j);
        std::sort(near.begin(), near.end(), [&](int x, int y) {
            const double dx = std::abs(z[x] - z[i]), dy = std::abs(z[y] - z[i]);
            return dx < dy || (dx == dy && x < y);
        });
        for (int m = static_cast<int>(near.size()); m >= 2; --m) {
            Complex mean(0.0, 0.0);
            for (int l = 0; l < m; ++l) mean += z[near[l]];
            mean /= static_cast<double>(m);
            double spread = 0.0;
            for (int l = 0; l < m; ++l) spread = std::max(spread, std::abs(z[near[l]] - mean));
            std::vector<char> member(n, 0);
            for (int l = 0; l < m; ++l) member[near[l]] = 1;
            bool isolated = true;
            for (int j = 0; j < n; ++j)
                if (!member[j] && std::abs(z[j] - mean) <= spread) isolated = false;
            if (!isolated) continue;
            dd_complex s(mean);
            if (spread > 1e-4 && spread > 4.0 * uncertainty_radius(sys, s, m)) continue;
            if (!try_coalesce(sys, m, eps, spread, s)) continue;
            for (int l = 0; l < m; ++l) used[near[l]] = 1;
            ClusterRoot r;
            r.z = s;
            r.multiplicity = m;
            roots.push_back(r);
            break;
        }
    }

    for (int i = 0; i < n; ++i) {
        if (used[i]) continue;
        std::vector<int> group(1, i);
        used[i] = 1;
        for (std::size_t h = 0; h < group.size(); ++h)
            for (int j = 0; j < n; ++j)
                if (!used[j] && std::abs(z[j] - z[group[h]]) < 1e-4) {
                    used[j] = 1;
                    group.push_back(j);
                }
        const int m = static_cast<int>(group.size());
        bool seeded = false;
        if (m >= 2) {
            Complex mean(0.0, 0.0);
            for (int g : group) mean += z[g];
            mean /= static_cast<double>(m);
            dd_complex s(mean);
            std::vector<dd_complex> jet;
            if (lock_centroid(sys, m, s, 1e-3 * m, jet)) {
                const Complex ratio = (-(jet[0] / jet[m])).value();
                const double ring = std::pow(std::abs(ratio), 1.0 / m);
                if (ring > 0.0 && std::isfinite(ring)) {
                    const double pi = std::acos(-1.0);
                    for (int l = 0; l < m; ++l) {
                        ClusterRoot r;
                        r.z = s + dd_complex(std::polar(ring, (std::arg(ratio) + 2.0 * pi * l) / m + 1e-3));
                        roots.push_back(r);
                    }
                    seeded = true;
                }
            }
        }
        if (!seeded)
            for (int g : group) {
                ClusterRoot r;
                r.z = dd_complex(z[g]);
                roots.push_back(r);
            }
    }
    return polish_dd(sys, roots, 4);
}

inline void sort_dominant(std::vector<Complex>& roots) {
    std::sort(roots.begin(), roots.end(), [](const Complex& x, const Complex& y) {
        return x.real() > y.real() || (x.real() == y.real() && x.imag() > y.imag());
    });
}

inline void flatten_roots(const std::vector<ClusterRoot>& roots, bool conjugate_symmetric, std::vector<Complex>& out) {
    out.clear();
    std::vector<Complex> v;
    for (const ClusterRoot& r : roots) {
        Complex z = r.z.value();
        if (conjugate_symmetric && std::fabs(z.imag()) <= 1e-18 * (1.0 + std::abs(z))) z = Complex(z.real(), 0.0);
        for (int m = 0; m < r.multiplicity; ++m) v.push_back(z);
    }
    if (conjugate_symmetric) {
        for (std::size_t i = 0; i < v.size(); ++i) {
            if (!(v[i].imag() > 0.0)) continue;
            for (std::size_t j = 0; j < v.size(); ++j)
                if (v[j].imag() < 0.0 && std::abs(v[j] - std::conj(v[i])) <= 1e-14 * (1.0 + std::abs(v[i]))) {
                    v[j] = std::conj(v[i]);
                    break;
                }
        }
    }
    out = v;
    sort_dominant(out);
}

inline int solve_aberth_general(const FeedbackSystem& sys, bool resolve_input_bits, std::vector<Complex>& out,
                                std::vector<ClusterRoot>* clusters = nullptr) {
    std::vector<ClusterRoot> roots;
    if (!solve_clustered(sys, resolve_input_bits, roots)) return -2;
    flatten_roots(roots, sys.real_gain(), out);
    if (static_cast<int>(out.size()) != sys.n) return -2;
    for (const Complex& z : out)
        if (!is_finite_complex(z)) return -2;
    if (clusters != nullptr) *clusters = roots;
    return 0;
}

}

#endif
