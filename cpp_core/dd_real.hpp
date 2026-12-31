#pragma once

#ifndef EP_DD_REAL_HPP
#define EP_DD_REAL_HPP

#include <cmath>
#include <complex>

namespace ep {

inline void two_sum(double a, double b, double& s, double& e) {
    s = a + b;
    const double bb = s - a;
    e = (a - (s - bb)) + (b - bb);
}

inline void quick_two_sum(double a, double b, double& s, double& e) {
    s = a + b;
    e = b - (s - a);
}

inline void dekker_split(double a, double& hi, double& lo) {
    const double t = 134217729.0 * a;
    hi = t - (t - a);
    lo = a - hi;
}

inline void two_prod(double a, double b, double& p, double& e) {
    p = a * b;
    double ah, al, bh, bl;
    dekker_split(a, ah, al);
    dekker_split(b, bh, bl);
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
}

struct dd_real {
    double hi = 0.0;
    double lo = 0.0;

    dd_real() = default;
    dd_real(double h) : hi(h), lo(0.0) {}
    dd_real(double h, double l) : hi(h), lo(l) {}

    double value() const { return hi + lo; }
    bool finite() const { return std::isfinite(hi) && std::isfinite(lo); }
};

inline dd_real operator-(const dd_real& a) { return dd_real(-a.hi, -a.lo); }

inline dd_real operator+(const dd_real& a, const dd_real& b) {
    double s1, e1, s2, e2;
    two_sum(a.hi, b.hi, s1, e1);
    two_sum(a.lo, b.lo, s2, e2);
    e1 += s2;
    quick_two_sum(s1, e1, s1, e1);
    e1 += e2;
    quick_two_sum(s1, e1, s1, e1);
    return dd_real(s1, e1);
}

inline dd_real operator-(const dd_real& a, const dd_real& b) { return a + (-b); }

inline dd_real operator*(const dd_real& a, const dd_real& b) {
    double p, e;
    two_prod(a.hi, b.hi, p, e);
    e += a.hi * b.lo + a.lo * b.hi;
    quick_two_sum(p, e, p, e);
    return dd_real(p, e);
}

inline dd_real operator/(const dd_real& a, const dd_real& b) {
    const double q1 = a.hi / b.hi;
    dd_real r = a - b * dd_real(q1);
    const double q2 = r.hi / b.hi;
    r = r - b * dd_real(q2);
    const double q3 = r.hi / b.hi;
    double s, e;
    quick_two_sum(q1, q2, s, e);
    return dd_real(s, e) + dd_real(q3);
}

inline dd_real& operator+=(dd_real& a, const dd_real& b) { a = a + b; return a; }
inline dd_real& operator-=(dd_real& a, const dd_real& b) { a = a - b; return a; }
inline dd_real& operator*=(dd_real& a, const dd_real& b) { a = a * b; return a; }

inline bool operator<(const dd_real& a, const dd_real& b) {
    return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo);
}

inline dd_real abs(const dd_real& a) {
    return (a.hi < 0.0 || (a.hi == 0.0 && a.lo < 0.0)) ? -a : a;
}

inline dd_real sqrt(const dd_real& a) {
    if (a.hi <= 0.0) return dd_real(a.hi == 0.0 ? 0.0 : std::sqrt(a.hi));
    const double x = 1.0 / std::sqrt(a.hi);
    const double ax = a.hi * x;
    const dd_real err = a - dd_real(ax) * dd_real(ax);
    return dd_real(ax) + dd_real(err.hi * (x * 0.5));
}

struct dd_complex {
    dd_real re;
    dd_real im;

    dd_complex() = default;
    dd_complex(const dd_real& r) : re(r), im(0.0) {}
    dd_complex(double r) : re(r), im(0.0) {}
    dd_complex(const dd_real& r, const dd_real& i) : re(r), im(i) {}
    explicit dd_complex(const std::complex<double>& z) : re(z.real()), im(z.imag()) {}

    std::complex<double> value() const { return std::complex<double>(re.value(), im.value()); }
    bool finite() const { return re.finite() && im.finite(); }
    bool is_zero() const { return re.hi == 0.0 && im.hi == 0.0; }
};

inline dd_complex operator-(const dd_complex& a) { return dd_complex(-a.re, -a.im); }
inline dd_complex operator+(const dd_complex& a, const dd_complex& b) { return dd_complex(a.re + b.re, a.im + b.im); }
inline dd_complex operator-(const dd_complex& a, const dd_complex& b) { return dd_complex(a.re - b.re, a.im - b.im); }

inline dd_complex operator*(const dd_complex& a, const dd_complex& b) {
    return dd_complex(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}

inline dd_complex operator*(const dd_complex& a, const dd_real& b) { return dd_complex(a.re * b, a.im * b); }

inline dd_real norm(const dd_complex& a) { return a.re * a.re + a.im * a.im; }

inline dd_complex operator/(const dd_complex& a, const dd_complex& b) {
    const double m = std::fmax(std::fabs(b.re.hi), std::fabs(b.im.hi));
    if (!(m > 0.0) || !std::isfinite(m)) return dd_complex(dd_real(a.re.hi / m), dd_real(a.im.hi / m));
    const double s = std::ldexp(1.0, -std::ilogb(m));
    const dd_complex c(b.re * dd_real(s), b.im * dd_real(s));
    const dd_real d = norm(c);
    const dd_real t(s);
    return dd_complex((a.re * c.re + a.im * c.im) / d * t, (a.im * c.re - a.re * c.im) / d * t);
}

inline dd_complex operator/(const dd_complex& a, const dd_real& b) { return dd_complex(a.re / b, a.im / b); }

inline dd_complex& operator+=(dd_complex& a, const dd_complex& b) { a = a + b; return a; }
inline dd_complex& operator-=(dd_complex& a, const dd_complex& b) { a = a - b; return a; }
inline dd_complex& operator*=(dd_complex& a, const dd_complex& b) { a = a * b; return a; }

inline dd_real abs(const dd_complex& a) { return sqrt(norm(a)); }
inline double abs_d(const dd_complex& a) { return std::hypot(a.re.hi, a.im.hi); }

}

#endif
