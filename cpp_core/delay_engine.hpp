#pragma once

#ifndef EP_DELAY_ENGINE_HPP
#define EP_DELAY_ENGINE_HPP

#include "cluster_solver.hpp"
#include "control_sim.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

namespace ep {

constexpr double kZeroDelay = 1e-12;
constexpr int kDelayNodes = 24;
constexpr int kMaxDelayRoots = 64;
constexpr int kMaxInternalSteps = 20000;
constexpr double kOutputClamp = 1e4;

struct DelayJet {
    Complex f0, f1, f2;
    double magnitude = 0.0;
    bool ok = false;
};

inline DelayJet delay_jet(const FeedbackSystem& sys, double tau, const Complex& s) {
    DelayJet j;
    if (!is_finite_complex(s) || -tau * s.real() > 600.0) return j;
    Complex a0, a1, a2, q0, q1, q2;
    sys.a_jet64(s, a0, a1, a2);
    sys.q_jet64(s, q0, q1, q2);
    const Complex g = sys.sgn * sys.k * std::exp(-tau * s);
    j.f0 = a0 + g * q0;
    j.f1 = a1 + g * (q1 - tau * q0);
    j.f2 = a2 + g * (q2 - 2.0 * tau * q1 + tau * tau * q0);
    j.magnitude = std::abs(a0) + std::abs(g) * sys.q_majorant(std::abs(s));
    j.ok = is_finite_complex(j.f0) && is_finite_complex(j.f1) && is_finite_complex(j.f2);
    return j;
}

inline bool polish_delay_root(const FeedbackSystem& sys, double tau, const std::vector<Complex>& found, Complex& s) {
    const double limit = 0.5 * (1.0 + std::abs(s) + sys.scale()) + 4.0 / tau;
    for (int it = 0; it < 60; ++it) {
        const DelayJet j = delay_jet(sys, tau, s);
        if (!j.ok) return false;
        if (std::abs(j.f0) <= 1e-16 * j.magnitude) break;
        Complex rep(0.0, 0.0);
        for (const Complex& r : found) {
            const Complex d = s - r;
            if (std::abs(d) <= 1e-13 * (1.0 + std::abs(s))) return false;
            rep += 1.0 / d;
        }
        const Complex den = j.f1 / j.f0 - rep;
        if (std::abs(den) == 0.0) return false;
        Complex step = 1.0 / den;
        const double len = std::abs(step);
        if (!std::isfinite(len)) return false;
        if (len > limit) step *= limit / len;
        s -= step;
        if (len <= 1e-10 * (1.0 + std::abs(s))) break;
    }
    double last = std::numeric_limits<double>::infinity();
    for (int it = 0; it < 12; ++it) {
        const DelayJet j = delay_jet(sys, tau, s);
        if (!j.ok) return false;
        if (std::abs(j.f0) <= 4e-17 * j.magnitude) return true;
        if (std::abs(j.f1) == 0.0) return std::abs(j.f0) <= 1e-12 * j.magnitude;
        const Complex newton = j.f0 / j.f1;
        const Complex den = 1.0 - 0.5 * newton * j.f2 / j.f1;
        const Complex step = std::abs(den) > 0.1 ? newton / den : newton;
        const double len = std::abs(step);
        if (!std::isfinite(len)) return false;
        if (len >= last) break;
        s -= step;
        last = len;
        if (len <= 1e-16 * std::abs(s)) break;
    }
    const DelayJet j = delay_jet(sys, tau, s);
    if (!j.ok) return false;
    return std::abs(j.f0) <= 1e-12 * j.magnitude || std::abs(j.f0) <= 1e-14 * (1.0 + std::abs(s)) * std::abs(j.f1);
}

inline int zeros_in_circle(const FeedbackSystem& sys, double tau, const Complex& c, double r) {
    const int points = 64;
    const double pi = std::acos(-1.0);
    double turn = 0.0;
    Complex prev(0.0, 0.0);
    for (int i = 0; i <= points; ++i) {
        const DelayJet j = delay_jet(sys, tau, c + std::polar(r, 2.0 * pi * i / points));
        if (!j.ok || std::abs(j.f0) == 0.0) return 1;
        if (i > 0) turn += std::arg(j.f0 / prev);
        prev = j.f0;
    }
    return static_cast<int>(std::lround(turn / (2.0 * pi)));
}

inline bool spectral_delay_seeds(const FeedbackSystem& sys, double tau, std::vector<Complex>& seeds) {
    const int n = sys.n;
    const int N = kDelayNodes;
    const double pi = std::acos(-1.0);
    std::vector<double> x(N + 1);
    for (int j = 0; j <= N; ++j) x[j] = std::cos(pi * j / N);
    Eigen::MatrixXd D = Eigen::MatrixXd::Zero(N + 1, N + 1);
    for (int i = 0; i <= N; ++i) {
        const double ci = ((i == 0 || i == N) ? 2.0 : 1.0) * (i % 2 == 0 ? 1.0 : -1.0);
        double row = 0.0;
        for (int j = 0; j <= N; ++j) {
            if (j == i) continue;
            const double cj = ((j == 0 || j == N) ? 2.0 : 1.0) * (j % 2 == 0 ? 1.0 : -1.0);
            D(i, j) = (ci / cj) / (x[i] - x[j]) * (2.0 / tau);
            row += D(i, j);
        }
        D(i, i) = -row;
    }

    std::vector<double> gamma(n, 0.0);
    std::vector<dd_real> w = sys.q;
    for (int k = 0; k <= sys.q_degree(); ++k) {
        for (int i = sys.q_degree() - 1; i >= k; --i) w[i] += dd_real(sys.a[k]) * w[i + 1];
        gamma[k] = w[k].value();
    }

    const int dim = n + N;
    Eigen::MatrixXd G = Eigen::MatrixXd::Zero(dim, dim);
    for (int i = 0; i < n; ++i) {
        G(i, i) = sys.a[i];
        if (i + 1 < n) G(i, i + 1) = 1.0;
    }
    for (int j = 1; j <= N; ++j) {
        for (int k = 1; k <= N; ++k) G(n + j - 1, n + k - 1) = D(j, k);
        for (int i = 0; i < n; ++i) G(n + j - 1, i) = D(j, 0) * gamma[i];
    }
    if (!G.allFinite()) return false;

    if (sys.real_gain()) {
        G(n - 1, dim - 1) -= sys.sgn * sys.k.real();
        const Eigen::EigenSolver<Eigen::MatrixXd> es(G, false);
        if (es.info() != Eigen::Success) return false;
        for (int i = 0; i < dim; ++i) seeds.push_back(es.eigenvalues()(i));
    } else {
        Eigen::MatrixXd E = Eigen::MatrixXd::Zero(2 * dim, 2 * dim);
        G(n - 1, dim - 1) -= sys.sgn * sys.k.real();
        E.topLeftCorner(dim, dim) = G;
        E.bottomRightCorner(dim, dim) = G;
        E(n - 1, 2 * dim - 1) = sys.sgn * sys.k.imag();
        E(dim + n - 1, dim - 1) = -sys.sgn * sys.k.imag();
        const Eigen::EigenSolver<Eigen::MatrixXd> es(E, false);
        if (es.info() != Eigen::Success) return false;
        for (int i = 0; i < 2 * dim; ++i) seeds.push_back(es.eigenvalues()(i));
    }
    return true;
}

inline void branch_seeds(const FeedbackSystem& sys, double tau, std::vector<Complex>& seeds) {
    const double pi = std::acos(-1.0);
    const double top = 4.0 * (1.0 + sys.scale() + std::fabs(sys.center().real()));
    double peak = 0.0, w_peak = 0.0;
    for (int i = 0; i <= 400; ++i) {
        const double w = top * i / 400.0;
        Complex a0, a1, a2, q0, q1, q2;
        sys.a_jet64(Complex(0.0, w), a0, a1, a2);
        sys.q_jet64(Complex(0.0, w), q0, q1, q2);
        const double v = std::abs(q0) / std::max(std::abs(a0), 1e-300);
        if (v > peak) {
            peak = v;
            w_peak = w;
        }
    }
    const long long mid = std::llround(std::min(w_peak * tau / (2.0 * pi), 1e9));
    std::vector<long long> index;
    for (long long k = -20; k <= 20; ++k) {
        index.push_back(k);
        index.push_back(mid + k);
        index.push_back(-mid + k);
    }
    std::sort(index.begin(), index.end());
    index.erase(std::unique(index.begin(), index.end()), index.end());
    for (long long k : index) {
        Complex s(0.0, (2.0 * pi * static_cast<double>(k) + 0.5) / tau);
        bool good = true;
        for (int it = 0; it < 12 && good; ++it) {
            Complex a0, a1, a2, q0, q1, q2;
            sys.a_jet64(s, a0, a1, a2);
            sys.q_jet64(s, q0, q1, q2);
            const Complex ratio = -sys.sgn * sys.k * q0 / a0;
            good = is_finite_complex(ratio) && std::abs(ratio) > 0.0;
            if (good) s = (std::log(ratio) + Complex(0.0, 2.0 * pi * static_cast<double>(k))) / tau;
        }
        if (good && is_finite_complex(s)) seeds.push_back(s);
        for (int part = 0; part < 4; ++part) {
            const double w = (2.0 * pi * static_cast<double>(k) + 0.5 * pi * part) / tau;
            if (sys.real_gain() && w < 0.0) continue;
            Complex a0, a1, a2, q0, q1, q2;
            sys.a_jet64(Complex(0.0, w), a0, a1, a2);
            sys.q_jet64(Complex(0.0, w), q0, q1, q2);
            const double level = std::log(std::abs(sys.k) * std::abs(q0) / std::abs(a0)) / tau;
            if (std::isfinite(level)) seeds.push_back(Complex(level, w));
        }
    }
}

inline int solve_delay_roots(const FeedbackSystem& sys, double tau, int max_roots, bool resolve_input_bits,
                             std::vector<Complex>& out) {
    out.clear();
    if (!std::isfinite(tau) || tau < 0.0 || max_roots < 1) return -1;
    if (tau <= kZeroDelay) {
        const int rc = solve_aberth_general(sys, resolve_input_bits, out);
        if (rc == 0 && static_cast<int>(out.size()) > max_roots) return -1;
        return rc;
    }
    if (max_roots > kMaxDelayRoots) return -1;
    if (sys.k == Complex(0.0, 0.0)) {
        for (double v : sys.a) out.push_back(Complex(v, 0.0));
        sort_dominant(out);
        if (static_cast<int>(out.size()) > max_roots) out.resize(max_roots);
        return 0;
    }

    std::vector<Complex> seeds;
    if (!spectral_delay_seeds(sys, tau, seeds)) return -2;
    branch_seeds(sys, tau, seeds);
    std::vector<Complex> nominal;
    if (solve_aberth_general(sys, false, nominal) == 0) seeds.insert(seeds.end(), nominal.begin(), nominal.end());
    for (double v : sys.a) seeds.push_back(Complex(v, 0.0));
    sort_dominant(seeds);

    std::vector<Complex> found;
    const auto known = [&](const Complex& s) {
        for (const Complex& r : found)
            if (std::abs(s - r) <= 1e-8 * (1.0 + std::abs(s))) return true;
        return false;
    };
    const auto accept = [&](Complex s) {
        const double tiny = 1e-9 * (1.0 + std::abs(s));
        if (sys.real_gain() && std::fabs(s.imag()) <= tiny) s = Complex(s.real(), 0.0);
        if (known(s)) return;
        const int count = std::clamp(zeros_in_circle(sys, tau, s, 3e-8 * (1.0 + std::abs(s))), 1, sys.n + 1);
        for (int c = 0; c < count; ++c) found.push_back(s);
        if (sys.real_gain() && s.imag() != 0.0)
            for (int c = 0; c < count; ++c) found.push_back(std::conj(s));
    };
    for (const Complex& seed : seeds) {
        Complex s = seed;
        if (polish_delay_root(sys, tau, std::vector<Complex>(), s)) accept(s);
        s = seed;
        if (polish_delay_root(sys, tau, found, s)) accept(s);
    }
    if (found.empty()) return -2;
    sort_dominant(found);
    if (static_cast<int>(found.size()) > max_roots) {
        const Complex next = found[max_roots];
        found.resize(max_roots);
        if (sys.real_gain() && max_roots > 1 && next.imag() < 0.0 && found.back() == std::conj(next)) found.pop_back();
    }
    out = found;
    return 0;
}

struct ResponseSpec {
    std::vector<double> p;
    std::vector<double> q;
    std::vector<double> c_out;
    double gain = 0.0;
    double dc = 0.0;
};

inline int build_response_spec(const FeedbackSystem& sys, int include_zero, ResponseSpec& r) {
    const int n = sys.n;
    std::vector<dd_real> poles(sys.a.begin(), sys.a.end());
    const std::vector<dd_real> p = poly_from_roots(poles);
    r.p.resize(n);
    r.q.assign(n, 0.0);
    r.c_out.assign(n, 0.0);
    r.gain = sys.sgn * sys.k.real();
    for (int i = 0; i < n; ++i) {
        r.p[i] = p[i].value();
        if (i <= sys.q_degree()) r.q[i] = sys.q[i].value();
        if (!std::isfinite(r.p[i])) return -1;
    }
    r.dc = (p[0] + dd_real(r.gain) * sys.q[0]).value();
    if (!std::isfinite(r.dc) || std::fabs(r.dc) < 1e-12) return -1;
    r.c_out[0] = 1.0;
    if (include_zero != 0 && std::fabs(r.q[0]) >= 1e-12)
        for (int i = 1; i < n; ++i) r.c_out[i] = r.q[i] / r.q[0];
    return 0;
}

inline double hermite(double y0, double d0, double y1, double d1, double h, double u) {
    const double v = 1.0 - u;
    return v * v * (1.0 + 2.0 * u) * y0 + u * u * (3.0 - 2.0 * u) * y1 + h * u * v * (v * d0 - u * d1);
}

inline int expm_response(const FeedbackSystem& sys, const ResponseSpec& r, int num_samples, double t_max,
                         double* out_y, double& peak_u) {
    const int n = sys.n;
    const int dim = n + 1;
    const double dt = t_max / static_cast<double>(num_samples - 1);
    Eigen::MatrixXd B = Eigen::MatrixXd::Zero(dim, dim);
    for (int i = 0; i + 1 < n; ++i) B(i, i + 1) = dt;
    for (int j = 0; j < n; ++j) B(n - 1, j) = -(r.p[j] + r.gain * r.q[j]) * dt;
    B(n - 1, n) = dt;
    const double size = B.cwiseAbs().rowwise().sum().maxCoeff();
    if (!std::isfinite(size)) return -2;
    int squarings = 0;
    if (size > 0.125) squarings = static_cast<int>(std::ceil(std::log2(size / 0.125)));
    if (squarings > 60) return -2;
    B *= std::ldexp(1.0, -squarings);
    Eigen::MatrixXd M = Eigen::MatrixXd::Identity(dim, dim);
    Eigen::MatrixXd term = M;
    for (int k = 1; k <= 12; ++k) {
        term = (term * B) / static_cast<double>(k);
        M += term;
    }
    for (int k = 0; k < squarings; ++k) M = M * M;
    if (!M.allFinite()) return -2;

    Eigen::VectorXd z = Eigen::VectorXd::Zero(dim);
    z(n) = 1.0;
    peak_u = 0.0;
    bool escaped = false;
    for (int k = 0; k < num_samples; ++k) {
        double y = 0.0, fb = 0.0;
        for (int i = 0; i < n; ++i) {
            y += r.c_out[i] * z(i);
            fb += r.q[i] * z(i);
        }
        y *= r.dc;
        if (!std::isfinite(y) || !std::isfinite(fb)) return -2;
        escaped = escaped || std::fabs(y) > kOutputClamp;
        if (!escaped) peak_u = std::max(peak_u, std::fabs(r.dc * (1.0 - r.gain * fb)));
        if (out_y != nullptr) out_y[k] = std::clamp(y, -kOutputClamp, kOutputClamp);
        if (k + 1 < num_samples) z = M * z;
    }
    return 0;
}

inline int rk4_response(const FeedbackSystem& sys, const ResponseSpec& r, double tau, double u_max, double rate,
                        int num_samples, double t_max, double* out_y, double& peak_u, double& saturated_pct,
                        bool& escaped) {
    using State = std::array<double, 16>;
    const int n = sys.n;
    const bool delayed = tau > kZeroDelay;
    const double floor_dt = t_max / static_cast<double>(kMaxInternalSteps - 1);
    double dt = std::min(t_max / 2000.0, 0.05 / rate);
    if (delayed) dt = std::min(dt, tau / 20.0);
    dt = std::max(dt, floor_dt);
    int lag = 0;
    if (delayed && tau >= floor_dt) {
        lag = static_cast<int>(std::ceil(tau / dt - 1e-9));
        while (lag > 1 && tau / lag < floor_dt) --lag;
        dt = tau / lag;
    }
    if (rate * dt > 2.5) return -2;

    const int slots = lag + 2;
    std::vector<double> ring_v(slots, 0.0), ring_d(slots, 0.0);
    const auto dot = [&](const std::vector<double>& c, const State& x) {
        double v = 0.0;
        for (int i = 0; i < n; ++i) v += c[i] * x[i];
        return v;
    };
    double demand = 0.0;
    const auto rhs = [&](const State& x, double fb, State& dx) {
        demand = r.dc - r.gain * fb;
        const double u = u_max > 0.0 ? std::clamp(demand, -u_max, u_max) : demand;
        double top = u;
        for (int i = 0; i < n; ++i) top -= r.p[i] * x[i];
        for (int i = 0; i + 1 < n; ++i) dx[i] = x[i + 1];
        dx[n - 1] = top;
        return u;
    };

    State x{}, k1{}, k2{}, k3{}, k4{}, s{};
    double y0 = 0.0, d0 = 0.0, fb0 = 0.0, fd0 = 0.0;
    long long clipped = 0, counted = 0;
    int next = 0;
    int frozen_sign = 0;
    peak_u = 0.0;
    escaped = false;
    const auto past = [&](long long step, double u, double stage_value) {
        if (!delayed) return stage_value;
        if (lag == 0) {
            const double back = u - tau / dt;
            if (back <= 0.0) return step == 0 && back < 0.0 ? 0.0 : fb0 + back * dt * fd0;
            const double curve = (stage_value - fb0 - fd0 * dt * u) / (u * u);
            return fb0 + back * (fd0 * dt + back * curve);
        }
        const long long j = step - lag;
        if (j < 0) return 0.0;
        const int i0 = static_cast<int>(j % slots), i1 = static_cast<int>((j + 1) % slots);
        if (u <= 0.0) return ring_v[i0];
        if (u >= 1.0) return ring_v[i1];
        return hermite(ring_v[i0], ring_d[i0], ring_v[i1], ring_d[i1], dt, u);
    };

    for (long long step = 0; next < num_samples && step <= kMaxInternalSteps + 1; ++step) {
        const double t = static_cast<double>(step) * dt;
        const double fb_now = dot(r.q, x);
        fb0 = fb_now;
        const double u0 = rhs(x, past(step, 0.0, fb_now), k1);
        const double demand0 = demand;
        fd0 = dot(r.q, k1);
        ring_v[step % slots] = fb_now;
        ring_d[step % slots] = fd0;
        const double y1 = dot(r.c_out, x), d1 = dot(r.c_out, k1);

        while (next < num_samples) {
            const double ts = next == num_samples - 1 ? t_max : t_max * next / (num_samples - 1.0);
            if (ts > t + 1e-9 * dt) break;
            const double w = step == 0 ? 1.0 : std::clamp(1.0 + (ts - t) / dt, 0.0, 1.0);
            const double y = step == 0 ? y1 : hermite(y0, d0, y1, d1, dt, w);
            out_y[next++] = std::clamp(y, -kOutputClamp, kOutputClamp);
        }
        if (next >= num_samples) break;

        escaped = escaped || std::fabs(y1) > kOutputClamp;
        if (!escaped) peak_u = std::max(peak_u, std::fabs(u0));
        ++counted;
        if (u_max > 0.0 && std::fabs(demand0) > u_max) ++clipped;

        for (int i = 0; i < n; ++i) s[i] = x[i] + 0.5 * dt * k1[i];
        rhs(s, past(step, 0.5, dot(r.q, s)), k2);
        for (int i = 0; i < n; ++i) s[i] = x[i] + 0.5 * dt * k2[i];
        rhs(s, past(step, 0.5, dot(r.q, s)), k3);
        for (int i = 0; i < n; ++i) s[i] = x[i] + dt * k3[i];
        rhs(s, past(step, 1.0, dot(r.q, s)), k4);
        double size = 0.0;
        for (int i = 0; i < n; ++i) {
            x[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            size = std::max(size, std::fabs(x[i]));
        }
        y0 = y1;
        d0 = d1;
        if (!(size < 1e120)) {
            if (!escaped) return -2;
            frozen_sign = y1 < 0.0 ? -1 : 1;
            break;
        }
    }
    if (frozen_sign != 0)
        while (next < num_samples) out_y[next++] = frozen_sign * kOutputClamp;
    if (next < num_samples) return -2;
    saturated_pct = counted > 0 ? 100.0 * static_cast<double>(clipped) / static_cast<double>(counted) : 0.0;
    return 0;
}

inline int compute_step_response_v3(int n, const double* a, int q_len, const double* q, double k_re, double tau,
                                    double u_max, int include_zero, int num_samples, double t_max_override,
                                    double* out_t, double* out_y, double* out_metrics) {
    if (n < 2 || n > 15 || num_samples < 2 || num_samples > 1000000) return -1;
    if (out_t == nullptr || out_y == nullptr || out_metrics == nullptr) return -1;
    if (!std::isfinite(tau) || tau < 0.0 || !std::isfinite(u_max) || !std::isfinite(t_max_override)) return -1;
    FeedbackSystem sys;
    int rc = build_feedback_system(n, a, q_len, q, k_re, 0.0, sys);
    if (rc != 0) return rc;
    ResponseSpec spec;
    rc = build_response_spec(sys, include_zero, spec);
    if (rc != 0) return rc;

    const bool linear_path = tau <= kZeroDelay && u_max <= 0.0 && sys.q_degree() == 1;
    double peak_u = 0.0, saturated_pct = 0.0;
    if (linear_path && default_linear_feedback(sys)) {
        rc = compute_step_response(n, a, k_re, include_zero, num_samples, t_max_override, out_t, out_y, out_metrics);
        if (rc != 0) return rc;
        rc = expm_response(sys, spec, num_samples, out_metrics[4], nullptr, peak_u);
        if (rc != 0 || !std::isfinite(peak_u)) return -2;
        out_metrics[5] = peak_u;
        out_metrics[6] = 0.0;
        return 0;
    }

    std::vector<Complex> roots;
    rc = solve_delay_roots(sys, tau, tau <= kZeroDelay ? n : std::max(n, 16), false, roots);
    if (rc != 0) return rc;
    double stable = 1.0, sigma = std::numeric_limits<double>::infinity(), rate = 1e-6;
    double lead = -std::numeric_limits<double>::infinity(), zeta = 1.0;
    for (const Complex& z : roots) {
        if (z.real() >= -1e-9) stable = 0.0;
        sigma = std::min(sigma, std::fabs(z.real()));
        if (std::fabs(z.imag()) > 1e-9 && z.real() > lead) {
            lead = z.real();
            zeta = -z.real() / std::abs(z);
        }
    }
    for (double v : sys.a) rate = std::max(rate, std::fabs(v));
    rate = std::max(rate, std::abs(roots.front()));
    std::vector<Complex> nominal;
    if (solve_aberth_general(sys, false, nominal) == 0)
        for (const Complex& z : nominal) rate = std::max(rate, std::abs(z));
    if (stable < 0.5) zeta = -1.0;

    double t_max = t_max_override;
    if (!(t_max > 0.0)) {
        const double lags = tau > kZeroDelay ? 10.0 * tau : 0.0;
        t_max = stable > 0.5 ? std::clamp(std::max((5.0 + 2.0 * n) / sigma, lags), 2.0, 60.0) : std::clamp(lags, 5.0, 60.0);
    }

    bool escaped = false;
    if (linear_path) rc = expm_response(sys, spec, num_samples, t_max, out_y, peak_u);
    else rc = rk4_response(sys, spec, tau, u_max, rate, num_samples, t_max, out_y, peak_u, saturated_pct, escaped);
    if (rc != 0) return rc;
    if (escaped) {
        stable = 0.0;
        zeta = -1.0;
    }

    double top = 0.0, settling = 0.0;
    for (int k = 0; k < num_samples; ++k) {
        out_t[k] = k == num_samples - 1 ? t_max : t_max * k / (num_samples - 1.0);
        if (!std::isfinite(out_y[k])) return -2;
        if (k == 0 || out_y[k] > top) top = out_y[k];
        if (std::fabs(out_y[k] - 1.0) > 0.02) settling = out_t[k];
    }
    const bool settled = std::fabs(out_y[num_samples - 1] - 1.0) <= 0.02;
    out_metrics[0] = stable;
    out_metrics[1] = zeta;
    out_metrics[2] = stable > 0.5 ? std::max(0.0, (top - 1.0) * 100.0) : -1.0;
    out_metrics[3] = stable > 0.5 && settled ? settling : -1.0;
    out_metrics[4] = t_max;
    out_metrics[5] = peak_u;
    out_metrics[6] = saturated_pct;
    for (int i = 0; i < 7; ++i)
        if (!std::isfinite(out_metrics[i])) return -2;
    return 0;
}

}

#endif
