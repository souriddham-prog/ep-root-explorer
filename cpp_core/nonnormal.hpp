#pragma once

#ifndef EP_NONNORMAL_HPP
#define EP_NONNORMAL_HPP

#include "cluster_solver.hpp"
#include "delay_engine.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

namespace ep {

constexpr double kLogResolventCap = 300.0;
constexpr double kInfiniteMargin = 1e12;
constexpr int kMaxGridCells = 1000000;
constexpr int kMaxRobustnessOrder = 30;

class ExtendedPrecision {
public:
#if defined(__x86_64__) || defined(__i386__)
    ExtendedPrecision() {
        __asm__ __volatile__("fnstcw %0" : "=m"(old_));
        const unsigned short cw = static_cast<unsigned short>(old_ | 0x0300);
        __asm__ __volatile__("fldcw %0" : : "m"(cw));
    }
    ~ExtendedPrecision() { __asm__ __volatile__("fldcw %0" : : "m"(old_)); }
#else
    ExtendedPrecision() {}
    ~ExtendedPrecision() {}
#endif
    ExtendedPrecision(const ExtendedPrecision&) = delete;
    ExtendedPrecision& operator=(const ExtendedPrecision&) = delete;

private:
    unsigned short old_ = 0;
};

inline bool rank_one_vector(const FeedbackSystem& sys, std::vector<dd_real>& u) {
    u.resize(sys.n);
    for (int i = 0; i < sys.n; ++i) {
        const dd_real ai(sys.a[i]);
        dd_real v(0.0);
        for (int k = sys.q_degree(); k >= 0; --k) v = v * ai + sys.q[k];
        for (int j = 0; j < sys.n; ++j) {
            if (j == i) continue;
            const dd_real gap = ai - dd_real(sys.a[j]);
            if (gap.hi == 0.0) return false;
            v = v / gap;
        }
        u[i] = v * dd_real(-sys.sgn);
        if (!u[i].finite()) return false;
    }
    return true;
}

class ResolventNorm {
public:
    ResolventNorm(const FeedbackSystem& sys, const std::vector<dd_real>& u)
        : n_(sys.n), gain_(std::abs(sys.k) > 0.0), a_(sys.a), wr_(sys.n), wi_(sys.n), w_(sys.n),
          d_(sys.n), p_(sys.n), q_(sys.n), r_(sys.n), v_(sys.n), D_(sys.n) {
        for (int i = 0; i < n_; ++i) {
            const long double ui = static_cast<long double>(u[i].hi) + static_cast<long double>(u[i].lo);
            wr_[i] = static_cast<long double>(sys.k.real()) * ui;
            wi_[i] = static_cast<long double>(sys.k.imag()) * ui;
            w_[i] = Complex(static_cast<double>(wr_[i]), static_cast<double>(wi_[i]));
        }
    }

    double operator()(const Complex& z) {
        const long double zr = z.real(), zi = z.imag();
        int o = 0;
        double dist = std::numeric_limits<double>::infinity();
        for (int i = 0; i < n_; ++i) {
            const double t = std::fabs(a_[i] - z.real());
            if (t < dist) {
                dist = t;
                o = i;
            }
        }
        if (!gain_) return 1.0 / std::hypot(dist, z.imag());

        long double gr = 1.0L, gi = 0.0L;
        for (int i = 0; i < n_; ++i) {
            if (i == o) continue;
            const long double x = static_cast<long double>(a_[i]) - zr, m2 = x * x + zi * zi;
            const long double dr = x / m2, di = zi / m2;
            gr += wr_[i] * dr - wi_[i] * di;
            gi += wr_[i] * di + wi_[i] * dr;
            d_[i] = Complex(static_cast<double>(dr), static_cast<double>(di));
        }
        const long double x0 = static_cast<long double>(a_[o]) - zr;
        const long double hr = x0 * gr + zi * gi + wr_[o], hi = x0 * gi - zi * gr + wi_[o];
        const long double h2 = hr * hr + hi * hi;
        if (h2 == 0.0L) return std::numeric_limits<double>::infinity();
        const Complex hinv(static_cast<double>(hr / h2), static_cast<double>(-hi / h2));
        const Complex y0(static_cast<double>(x0), -z.imag());

        double P = 0.0, Q = 0.0, F = 0.0;
        const Complex rw = -w_[o] * hinv;
        d_[o] = 0.0;
        p_[o] = 0.0;
        q_[o] = 1.0;
        D_[o] = 0.0;
        r_[o] = Complex(static_cast<double>(gr), static_cast<double>(gi)) * hinv;
        for (int i = 0; i < n_; ++i) {
            if (i != o) {
                p_[i] = -w_[i] * d_[i] * hinv;
                q_[i] = y0 * d_[i];
                r_[i] = rw * d_[i];
                D_[i] = std::norm(d_[i]);
            }
            P += std::norm(p_[i]);
            Q += std::norm(q_[i]);
            F += D_[i] + 2.0 * (std::conj(d_[i]) * p_[i] * q_[i]).real() + std::norm(r_[i]);
        }

        double lam = (F + P * Q) * (1.0 + 1e-9);
        for (int it = 0; it < 80; ++it) {
            const double step = laguerre_step(lam, P);
            if (!(step > 0.0) || !(step < lam)) break;
            lam -= step;
            if (step <= 1e-12 * lam) break;
        }
        double best = 0.0;
        for (int pass = 0; pass < 2; ++pass) {
            const double rho = rayleigh(lam, P);
            if (!(rho > 0.0) || !std::isfinite(rho)) break;
            best = std::max(best, rho);
            lam = rho;
        }
        return std::sqrt(best > 0.0 ? best : lam);
    }

private:
    struct Herm {
        double a = 0, b = 0, c = 0;
        Complex ab = 0, ac = 0, bc = 0;

        void add(double g, double na, double nb, double nc, const Complex& xab, const Complex& xac, const Complex& xbc) {
            a += g * na;
            b += g * nb;
            c += g * nc;
            ab += g * xab;
            ac += g * xac;
            bc += g * xbc;
        }

        Herm adj() const {
            Herm m;
            m.a = b * c - std::norm(bc);
            m.b = a * c - std::norm(ac);
            m.c = a * b - std::norm(ab);
            m.ab = ac * std::conj(bc) - ab * c;
            m.ac = ab * bc - ac * b;
            m.bc = std::conj(ab) * ac - a * bc;
            return m;
        }

        double det(const Herm& m) const {
            return a * m.a + (ab * std::conj(m.ab)).real() + (ac * std::conj(m.ac)).real();
        }

        double dot(const Herm& m) const {
            return a * m.a + b * m.b + c * m.c +
                   2.0 * (std::conj(ab) * m.ab + std::conj(ac) * m.ac + std::conj(bc) * m.bc).real();
        }
    };

    double gap(int i, double lam) const {
        const double e = D_[i] - lam;
        return e == 0.0 ? -1e-16 * lam : e;
    }

    double laguerre_step(double lam, double P) const {
        Herm T, T1, T2;
        double S1 = 0, S2 = 0;
        T.a = -P;
        T.ab = 1.0;
        T.c = 1.0;
        for (int i = 0; i < n_; ++i) {
            const double g = 1.0 / gap(i, lam), g2 = g * g;
            const Complex y = std::conj(d_[i]) * p_[i];
            const double ny = std::norm(y), nq = std::norm(q_[i]), nr = std::norm(r_[i]);
            const Complex yq = std::conj(y) * std::conj(q_[i]), yr = std::conj(y) * std::conj(r_[i]);
            const Complex qr = q_[i] * std::conj(r_[i]);
            T.add(g, ny, nq, nr, yq, yr, qr);
            T1.add(g2, ny, nq, nr, yq, yr, qr);
            T2.add(2.0 * g2 * g, ny, nq, nr, yq, yr, qr);
            S1 -= g;
            S2 += g2;
        }
        const Herm A = T.adj();
        const double det = T.det(A);
        if (det == 0.0) return 0.0;
        const double r1 = A.dot(T1) / det;
        const double r2 = A.dot(T2) / det - r1 * r1 + 2.0 * T.dot(T1.adj()) / det;
        const double G = S1 + r1, H = S2 - r2;
        const double den = G + std::sqrt(std::max(0.0, (n_ - 1) * (n_ * H - G * G)));
        return den > 0.0 ? n_ / den : 0.0;
    }

    double rayleigh(double lam, double P) {
        Herm T;
        T.a = -P;
        T.ab = 1.0;
        T.c = 1.0;
        for (int i = 0; i < n_; ++i) {
            const Complex y = std::conj(d_[i]) * p_[i];
            T.add(1.0 / gap(i, lam), std::norm(y), std::norm(q_[i]), std::norm(r_[i]),
                  std::conj(y) * std::conj(q_[i]), std::conj(y) * std::conj(r_[i]), q_[i] * std::conj(r_[i]));
        }
        const Herm A = T.adj();
        const double na = A.a * A.a + std::norm(A.ab) + std::norm(A.ac);
        const double nb = A.b * A.b + std::norm(A.ab) + std::norm(A.bc);
        const double nc = A.c * A.c + std::norm(A.ac) + std::norm(A.bc);
        Complex c1 = A.a, c2 = std::conj(A.ab), c3 = std::conj(A.ac);
        if (nb >= na && nb >= nc) {
            c1 = A.ab;
            c2 = A.b;
            c3 = std::conj(A.bc);
        } else if (nc >= na) {
            c1 = A.ac;
            c2 = A.bc;
            c3 = A.c;
        }
        Complex qv = 0, rv = 0;
        double nv = 0, nr = 0;
        for (int i = 0; i < n_; ++i) {
            v_[i] = (std::conj(d_[i]) * p_[i] * c1 + std::conj(q_[i]) * c2 + std::conj(r_[i]) * c3) / gap(i, lam);
            nv += std::norm(v_[i]);
            qv += q_[i] * v_[i];
            rv += r_[i] * v_[i];
        }
        for (int i = 0; i < n_; ++i) nr += std::norm(d_[i] * v_[i] + p_[i] * qv);
        return (nr + std::norm(rv)) / nv;
    }

    int n_;
    bool gain_;
    std::vector<double> a_;
    std::vector<long double> wr_, wi_;
    std::vector<Complex> w_, d_, p_, q_, r_, v_;
    std::vector<double> D_;
};

inline int pseudospectrum_grid(const FeedbackSystem& sys, double re_min, double re_max, double im_min, double im_max,
                               int nx, int ny, double* out) {
    if (out == nullptr || nx < 2 || ny < 2) return -1;
    if (static_cast<long long>(nx) * ny > kMaxGridCells) return -1;
    if (!std::isfinite(re_min) || !std::isfinite(re_max) || !std::isfinite(im_min) || !std::isfinite(im_max)) return -1;
    if (!(re_max > re_min) || !(im_max > im_min)) return -1;
    if (!std::isfinite(re_max - re_min) || !std::isfinite(im_max - im_min)) return -1;
    std::vector<dd_real> u;
    if (!rank_one_vector(sys, u)) return -1;
    const ExtendedPrecision guard;
    ResolventNorm norm_at(sys, u);
    for (int iy = 0; iy < ny; ++iy) {
        const double y = iy == ny - 1 ? im_max : im_min + (im_max - im_min) * iy / (ny - 1.0);
        for (int ix = 0; ix < nx; ++ix) {
            const double x = ix == nx - 1 ? re_max : re_min + (re_max - re_min) * ix / (nx - 1.0);
            const double v = norm_at(Complex(x, y));
            if (std::isnan(v)) return -2;
            out[static_cast<std::size_t>(iy) * nx + ix] =
                v > 0.0 ? std::clamp(std::log10(v), -kLogResolventCap, kLogResolventCap) : -kLogResolventCap;
        }
    }
    return 0;
}

inline double petermann_factor(const FeedbackSystem& sys, const std::vector<dd_real>& u, const dd_complex& lam) {
    int o = 0;
    double dist = std::numeric_limits<double>::infinity();
    for (int i = 0; i < sys.n; ++i) {
        const double t = abs_d(lam - dd_complex(sys.a[i]));
        if (t < dist) {
            dist = t;
            o = i;
        }
    }
    const dd_complex k(dd_real(sys.k.real()), dd_real(sys.k.imag()));
    const dd_complex y0 = lam - dd_complex(sys.a[o]);
    dd_complex head(1.0), overlap(0.0);
    dd_real left(1.0), right(0.0);
    for (int i = 0; i < sys.n; ++i) {
        if (i == o) continue;
        const dd_complex inv = dd_complex(1.0) / (lam - dd_complex(sys.a[i]));
        const dd_complex r = k * u[i] * inv;
        const dd_complex l = y0 * inv;
        head -= r;
        overlap += l * r;
        left += norm(l);
        right += norm(r);
    }
    overlap += head;
    right += norm(head);
    const double ratio = (norm(overlap) / (left * right)).value();
    return ratio > 1e-26 ? 1.0 / ratio : -1.0;
}

inline double max_petermann(const FeedbackSystem& sys) {
    if (sys.k == Complex(0.0, 0.0)) return 1.0;
    std::vector<dd_real> u;
    std::vector<ClusterRoot> roots;
    if (!rank_one_vector(sys, u) || !solve_clustered(sys, false, roots)) return -1.0;
    double best = -1.0;
    for (const ClusterRoot& r : roots) {
        if (r.multiplicity > 1) return -1.0;
        const double v = petermann_factor(sys, u, r.z);
        if (!(v > 0.0) || !std::isfinite(v)) return -1.0;
        best = std::max(best, v);
    }
    return best;
}

struct Robustness {
    double m_s = -1.0;
    double tau_crit = -2.0;
    double omega_c = -1.0;
    double omega_pc = -1.0;
    double gain_margin = -2.0;
    double max_petermann = -1.0;
};

class LoopTransfer {
public:
    LoopTransfer(const FeedbackSystem& sys, double tau) : sys_(sys), tau_(tau) {}

    Complex loop(double w) const {
        Complex a0, b0;
        split(w, a0, b0);
        return b0 / a0;
    }

    double distance(double w) const {
        Complex a0, b0;
        split(w, a0, b0);
        const double m = std::abs(a0);
        return m > 0.0 ? std::abs(a0 + b0) / m : std::numeric_limits<double>::infinity();
    }

private:
    void split(double w, Complex& a0, Complex& b0) const {
        const Complex s(0.0, w);
        a0 = Complex(1.0, 0.0);
        for (int i = 0; i < sys_.n; ++i) a0 *= s - sys_.a[i];
        Complex q0(0.0, 0.0);
        for (int i = sys_.q_degree(); i >= 0; --i) q0 = q0 * s + sys_.q[i].hi;
        b0 = sys_.sgn * sys_.k.real() * q0 * std::polar(1.0, -w * tau_);
    }

    const FeedbackSystem& sys_;
    double tau_;
};

template <class F>
double golden_minimum(const F& f, double lo, double hi) {
    const double g = 0.6180339887498949;
    double c = hi - g * (hi - lo), d = lo + g * (hi - lo), fc = f(c), fd = f(d);
    double best = std::min({f(lo), f(hi), fc, fd});
    for (int i = 0; i < 90 && (hi - lo) > 1e-13 * (std::fabs(lo) + std::fabs(hi)); ++i) {
        if (fc <= fd) {
            hi = d;
            d = c;
            fd = fc;
            c = hi - g * (hi - lo);
            fc = f(c);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + g * (hi - lo);
            fd = f(d);
        }
        best = std::min({best, fc, fd});
    }
    return best;
}

inline dd_real horner(const std::vector<dd_real>& c, double x) {
    dd_real v(0.0);
    for (std::size_t i = c.size(); i-- > 0;) v = v * dd_real(x) + c[i];
    return v;
}

inline std::vector<double> positive_real_roots(std::vector<dd_real> c) {
    while (c.size() > 1 && c.back().hi == 0.0) c.pop_back();
    std::vector<double> roots;
    const int d = static_cast<int>(c.size()) - 1;
    if (d < 1) return roots;
    double top = 0.0;
    for (int i = 0; i < d; ++i) top = std::max(top, std::fabs(c[i].hi / c[d].hi));
    top += 1.0;
    std::vector<std::vector<dd_real>> chain(1, c);
    for (int l = 1; l < d; ++l) {
        const std::vector<dd_real>& prev = chain.back();
        std::vector<dd_real> next(prev.size() - 1);
        for (std::size_t i = 1; i < prev.size(); ++i) next[i - 1] = prev[i] * dd_real(static_cast<double>(i));
        chain.push_back(next);
    }
    for (int l = d - 1; l >= 0; --l) {
        std::vector<double> marks(1, 0.0);
        marks.insert(marks.end(), roots.begin(), roots.end());
        marks.push_back(top);
        roots.clear();
        for (std::size_t i = 0; i + 1 < marks.size(); ++i) {
            double lo = marks[i], hi = marks[i + 1];
            const bool neg = horner(chain[l], lo).hi < 0.0;
            if ((horner(chain[l], hi).hi < 0.0) == neg) continue;
            for (int it = 0; it < 200; ++it) {
                const double mid = 0.5 * (lo + hi);
                if (!(mid > lo && mid < hi)) break;
                if ((horner(chain[l], mid).hi < 0.0) == neg) lo = mid;
                else hi = mid;
            }
            roots.push_back(0.5 * (lo + hi));
        }
    }
    return roots;
}

inline void split_even_odd(const std::vector<dd_real>& p, double scale, std::vector<dd_real>& even,
                           std::vector<dd_real>& odd) {
    even.assign((p.size() + 1) / 2, dd_real(0.0));
    odd.assign(std::max<std::size_t>(1, p.size() / 2), dd_real(0.0));
    for (std::size_t i = 0; i < p.size(); ++i) {
        const dd_real v = p[i] * dd_real(std::pow(scale, static_cast<double>(i)) * ((i / 2) % 2 == 0 ? 1.0 : -1.0));
        (i % 2 == 0 ? even : odd)[i / 2] = v;
    }
}

inline void crossover_margin(const FeedbackSystem& sys, Robustness& out) {
    double scale = 0.0;
    for (double v : sys.a) scale = std::max(scale, std::fabs(v));
    const int e = scale > 0.0 ? std::ilogb(scale) : 0;
    const double unit = std::ldexp(1.0, e);
    std::vector<dd_real> poles(sys.a.begin(), sys.a.end());
    std::vector<dd_real> ae, ao, qe, qo;
    split_even_odd(poly_from_roots(poles), unit, ae, ao);
    split_even_odd(sys.q, unit, qe, qo);
    std::vector<dd_real> h(std::max(qo.size() + ae.size(), qe.size() + ao.size()) - 1, dd_real(0.0));
    std::vector<double> size(h.size(), 0.0);
    const auto add = [&](const std::vector<dd_real>& u, const std::vector<dd_real>& v, double sign) {
        for (std::size_t i = 0; i < u.size(); ++i)
            for (std::size_t j = 0; j < v.size(); ++j) {
                const dd_real t = u[i] * v[j];
                h[i + j] += t * dd_real(sign);
                size[i + j] += std::fabs(t.hi);
            }
    };
    add(qo, ae, 1.0);
    add(qe, ao, -1.0);
    for (std::size_t i = 0; i < h.size(); ++i)
        if (std::fabs(h[i].hi) <= 1e-13 * size[i]) h[i] = dd_real(0.0);

    std::vector<double> w(1, 0.0);
    for (double x : positive_real_roots(h)) w.push_back(unit * std::sqrt(x));
    const LoopTransfer L(sys, 0.0);
    double best = kInfiniteMargin;
    for (double v : w) {
        const Complex l = L.loop(v);
        if (!is_finite_complex(l) || !(l.real() < 0.0)) continue;
        const double factor = 1.0 / std::fabs(l.real());
        if (factor > 1.0 && factor < best) {
            best = factor;
            out.omega_pc = v;
        }
    }
    out.gain_margin = best < kInfiniteMargin ? best : -1.0;
}

inline int critical_delay(const FeedbackSystem& sys, Robustness& out) {
    const int n = sys.n;
    const double k = sys.k.real();
    out.omega_c = -1.0;
    out.tau_crit = -1.0;
    if (k == 0.0) return 0;
    std::vector<dd_real> qe, qo;
    split_even_odd(sys.q, 1.0, qe, qo);
    FeedbackSystem mag;
    mag.n = n;
    mag.sgn = sys.sgn;
    mag.k = Complex(-sys.sgn * k * k, 0.0);
    mag.a.resize(n);
    mag.a_sum = dd_real(0.0);
    for (int i = 0; i < n; ++i) {
        mag.a[i] = -sys.a[i] * sys.a[i];
        mag.a_sum += dd_real(mag.a[i]);
    }
    mag.q.assign(static_cast<std::size_t>(sys.q_degree()) + 1, dd_real(0.0));
    for (std::size_t i = 0; i < qe.size(); ++i)
        for (std::size_t j = 0; j < qe.size(); ++j)
            if (i + j < mag.q.size()) mag.q[i + j] += qe[i] * qe[j];
    for (std::size_t i = 0; i < qo.size(); ++i)
        for (std::size_t j = 0; j < qo.size(); ++j)
            if (i + j + 1 < mag.q.size()) mag.q[i + j + 1] += qo[i] * qo[j];
    std::vector<Complex> x;
    if (solve_aberth_general(mag, false, x) != 0) return -2;

    const double pi = std::acos(-1.0);
    const LoopTransfer L(sys, 0.0);
    double best = std::numeric_limits<double>::infinity(), reach = 0.0;
    for (double v : mag.a) reach = std::max(reach, std::fabs(v));
    for (const Complex& v : x) {
        if (v.imag() != 0.0 || !(v.real() > 1e-15 * reach)) continue;
        const double w = std::sqrt(v.real());
        double angle = pi + std::arg(L.loop(w));
        if (angle <= 0.0) angle += 2.0 * pi;
        if (angle / w < best) {
            best = angle / w;
            out.omega_c = w;
        }
    }
    if (std::isfinite(best)) out.tau_crit = best;
    return 0;
}

inline void frequency_sweep(const FeedbackSystem& sys, double tau, const std::vector<Complex>& roots, Robustness& out) {
    const bool delayed = tau > kZeroDelay;
    const LoopTransfer L(sys, tau);
    const auto dist = [&](double w) { return L.distance(w); };
    double reach = 0.0, low = std::numeric_limits<double>::infinity();
    for (double v : sys.a) {
        reach = std::max(reach, std::fabs(v));
        if (v != 0.0) low = std::min(low, std::fabs(v));
    }
    std::vector<double> q_mag(sys.q.size());
    for (std::size_t i = 0; i < sys.q.size(); ++i) q_mag[i] = std::fabs(sys.q[i].hi);
    reach = std::max(reach, root_radius(q_mag));
    for (const Complex& z : roots) {
        if (!delayed) reach = std::max(reach, std::abs(z));
        if (std::abs(z) > 0.0) low = std::min(low, std::abs(z));
    }
    if (!(reach > 0.0)) reach = 1.0;
    if (!std::isfinite(low)) low = reach;
    double end = 4.0 * sys.n * reach;
    if (delayed) end += 8.0 / tau;
    const double linear = delayed ? std::max(0.1 / tau, end / 400000.0) : std::numeric_limits<double>::infinity();

    double best = std::min(1.0, dist(0.0));
    double w0 = 0.0, w1 = 1e-4 * low;
    double f0 = dist(w0), f1 = dist(w1);
    Complex l1 = L.loop(w1);
    double margin = kInfiniteMargin, w_margin = -1.0;
    if (delayed) {
        const Complex l0 = L.loop(0.0);
        if (is_finite_complex(l0) && l0.real() < 0.0 && 1.0 / std::fabs(l0.real()) > 1.0) {
            margin = 1.0 / std::fabs(l0.real());
            w_margin = 0.0;
        }
    }
    while (w1 < end) {
        const double w2 = w1 + std::min(0.01 * w1, linear);
        const double f2 = dist(w2);
        if (f1 <= f0 && f1 <= f2 && f1 <= 1.3 * best) best = std::min(best, golden_minimum(dist, w0, w2));
        if (delayed) {
            const Complex l2 = L.loop(w2);
            if (l1.real() < 0.0 && l2.real() < 0.0 && (l1.imag() < 0.0) != (l2.imag() < 0.0)) {
                double lo = w1, hi = w2;
                const bool neg = l1.imag() < 0.0;
                for (int i = 0; i < 80; ++i) {
                    const double mid = 0.5 * (lo + hi);
                    if (!(mid > lo && mid < hi)) break;
                    if ((L.loop(mid).imag() < 0.0) == neg) lo = mid;
                    else hi = mid;
                }
                const double w = 0.5 * (lo + hi), factor = 1.0 / std::abs(L.loop(w));
                if (factor > 1.0 && factor < margin) {
                    margin = factor;
                    w_margin = w;
                }
            }
            l1 = l2;
        }
        w0 = w1;
        f0 = f1;
        w1 = w2;
        f1 = f2;
    }
    for (const Complex& z : roots) {
        if (z.imag() < 0.0) continue;
        const double half = 2.0 * std::max(std::fabs(z.real()), 1e-9 * (1.0 + std::abs(z)));
        best = std::min(best, golden_minimum(dist, std::max(0.0, z.imag() - half), z.imag() + half));
    }
    out.m_s = 1.0 / best;
    if (delayed) {
        out.gain_margin = margin < kInfiniteMargin ? margin : -1.0;
        out.omega_pc = w_margin;
    }
}

inline int compute_robustness(const FeedbackSystem& sys, double tau, Robustness& out) {
    if (sys.n > kMaxRobustnessOrder || !sys.real_gain() || !std::isfinite(tau) || tau < 0.0) return -1;
    out = Robustness();
    out.max_petermann = max_petermann(sys);
    std::vector<Complex> roots;
    int rc = solve_aberth_general(sys, false, roots);
    if (rc != 0) return rc;
    const auto stable = [](const std::vector<Complex>& r) {
        return std::all_of(r.begin(), r.end(), [](const Complex& z) { return z.real() < -1e-9; });
    };
    const bool nominal = stable(roots);
    if (nominal) {
        rc = critical_delay(sys, out);
        if (rc != 0) return rc;
    }
    bool closed = nominal;
    if (tau > kZeroDelay) {
        rc = solve_delay_roots(sys, tau, 32, false, roots);
        if (rc != 0) return rc;
        closed = nominal && (out.tau_crit < 0.0 || tau < out.tau_crit) ? true : stable(roots);
    }
    if (!closed) return 0;
    if (sys.k.real() == 0.0) {
        out.m_s = 1.0;
        out.gain_margin = -1.0;
        return 0;
    }
    if (tau <= kZeroDelay) crossover_margin(sys, out);
    frequency_sweep(sys, tau, roots, out);
    return std::isfinite(out.m_s) ? 0 : -2;
}

}

#endif
