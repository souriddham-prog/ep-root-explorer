#include "solver.hpp"
#include "tracker.hpp"
#include "ep_hunter.hpp"
#include "control_sim.hpp"
#include "delay_engine.hpp"
#include "nonnormal.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

#ifdef _WIN32
  #define EP_API extern "C" __declspec(dllexport)
#else
  #define EP_API extern "C" __attribute__((visibility("default")))
#endif

#ifndef EP_ENGINE_PART
  #define EP_ENGINE_PART 0
#endif

namespace {

[[maybe_unused]] bool all_finite_buffer(const double* buf, std::size_t count) {
    if (buf == nullptr) return false;
    for (std::size_t i = 0; i < count; ++i) {
        if (!std::isfinite(buf[i])) return false;
    }
    return true;
}

}

#if EP_ENGINE_PART == 0 || EP_ENGINE_PART == 1

EP_API int ep_solve_single(
    int n, const double* a,
    double k_re, double k_im,
    int method, double* out_roots
) {
    try {
        if (n < 1 || n > 4096 || a == nullptr || out_roots == nullptr) return -1;
        if (!std::isfinite(k_re) || !std::isfinite(k_im)) return -1;

        std::vector<ep::Complex> a_c(n);
        for (int i = 0; i < n; ++i) {
            if (!std::isfinite(a[i])) return -1;
            a_c[i] = ep::Complex(a[i], 0.0);
        }
        ep::Complex K(k_re, k_im);

        if (n == 1 && std::abs(ep::Complex(1.0, 0.0) - K) <= 1e-15) return -1;

        std::vector<ep::Complex> roots;
        bool ok = false;
        if (method == 0) {
            ok = ep::solve_companion(n, a_c.data(), K, roots);
        } else if (method == 1) {
            ok = ep::solve_aberth(n, a_c.data(), K, roots);
        } else {
            return -1;
        }

        if (!ok || static_cast<int>(roots.size()) != n) return -2;

        for (int i = 0; i < n; ++i) {
            if (!ep::is_finite_complex(roots[i])) return -2;
            out_roots[2 * i]     = roots[i].real();
            out_roots[2 * i + 1] = roots[i].imag();
        }
        return 0;
    } catch (...) {
        return -1;
    }
}

EP_API int ep_sweep_locus(
    int n, const double* a,
    double k_min, double k_max, int steps,
    int method, double* out_traj
) {
    try {
        if (n < 1 || n > 4096 || a == nullptr || out_traj == nullptr || steps < 1) return -1;
        if (!std::isfinite(k_min) || !std::isfinite(k_max)) return -1;
        if (!all_finite_buffer(a, static_cast<std::size_t>(n))) return -1;

        int ret = ep::sweep_locus(n, a, k_min, k_max, steps, method, out_traj);
        if (ret != 0) return ret;

        std::size_t total = 2 * static_cast<std::size_t>(steps) * static_cast<std::size_t>(n);
        if (!all_finite_buffer(out_traj, total)) return -2;
        return 0;
    } catch (...) {
        return -1;
    }
}

EP_API int ep_sweep_loop(
    int n, const double* a,
    double k_center_re, double k_center_im,
    double radius, int turns, int steps,
    int method, double* out_traj
) {
    try {
        if (n < 1 || n > 4096 || a == nullptr || out_traj == nullptr || steps < 1) return -1;
        if (!std::isfinite(k_center_re) || !std::isfinite(k_center_im) || !std::isfinite(radius)) return -1;
        if (!all_finite_buffer(a, static_cast<std::size_t>(n))) return -1;

        int ret = ep::sweep_loop(
            n, a, k_center_re, k_center_im, radius, turns, steps, method, out_traj
        );
        if (ret != 0) return ret;

        std::size_t total = 2 * static_cast<std::size_t>(steps) * static_cast<std::size_t>(n);
        if (!all_finite_buffer(out_traj, total)) return -2;
        return 0;
    } catch (...) {
        return -1;
    }
}

EP_API int ep_find_ep2_exact(
    int n, const double* a,
    double* out_x, double* out_k, int* out_count
) {
    try {
        if (n < 2 || n > 4096 || a == nullptr || out_x == nullptr || out_k == nullptr || out_count == nullptr) {
            return -1;
        }
        if (!all_finite_buffer(a, static_cast<std::size_t>(n))) return -1;

        int ret = ep::find_ep2_exact(n, a, out_x, out_k, out_count);
        if (ret != 0) return ret;

        int count = *out_count;
        if (count < 0 || count > n) return -2;
        if (!all_finite_buffer(out_x, 2 * static_cast<std::size_t>(count))) return -2;
        if (!all_finite_buffer(out_k, 2 * static_cast<std::size_t>(count))) return -2;
        return 0;
    } catch (...) {
        return -1;
    }
}

EP_API int ep_find_ep3_analytic(
    double a1, double a3,
    double* out_a2, double* out_k_ep3, double* out_x_ep3
) {
    try {
        if (out_a2 == nullptr || out_k_ep3 == nullptr || out_x_ep3 == nullptr) return -1;
        if (!std::isfinite(a1) || !std::isfinite(a3)) return -1;

        int ret = ep::find_ep3_analytic(a1, a3, out_a2, out_k_ep3, out_x_ep3);
        if (ret != 0) return ret;

        if (!std::isfinite(*out_a2) || !std::isfinite(*out_k_ep3) || !std::isfinite(*out_x_ep3)) {
            return -2;
        }
        return 0;
    } catch (...) {
        return -1;
    }
}

EP_API int ep_compute_step_response(
    int n, const double* a, double k_re,
    int include_zero, int num_samples, double t_max_override,
    double* out_t, double* out_y, double* out_metrics
) {
    try {
        return ep::compute_step_response(
            n, a, k_re, include_zero, num_samples, t_max_override,
            out_t, out_y, out_metrics
        );
    } catch (...) {
        return -1;
    }
}

EP_API int ep_construct_epn(
    int n, const double* a,
    double* out_c, double* out_k, double* out_q
) {
    try {
        return ep::construct_epn(n, a, out_c, out_k, out_q);
    } catch (...) {
        return -1;
    }
}

EP_API int ep_find_ep2_general(
    int n, const double* a,
    int q_len, const double* q,
    double* out_s, double* out_k, int* out_count
) {
    try {
        if (out_s == nullptr || out_k == nullptr || out_count == nullptr) return -1;
        *out_count = 0;
        ep::FeedbackSystem sys;
        int ret = ep::build_feedback_system(n, a, q_len, q, 0.0, 0.0, sys);
        if (ret != 0) return ret;
        return ep::find_ep2_general(sys, out_s, out_k, out_count);
    } catch (...) {
        return -1;
    }
}

#endif

#if EP_ENGINE_PART == 0 || EP_ENGINE_PART == 2

EP_API int ep_solve_general(
    int n, const double* a,
    int q_len, const double* q,
    double k_re, double k_im, double tau,
    int flags, int max_roots,
    double* out_roots, int* out_count
) {
    try {
        if (out_roots == nullptr || out_count == nullptr || max_roots < 1) return -1;
        *out_count = 0;
        if (flags != 0 && flags != 1) return -1;
        if (!std::isfinite(tau) || tau < 0.0) return -1;
        ep::FeedbackSystem sys;
        int ret = ep::build_feedback_system(n, a, q_len, q, k_re, k_im, sys);
        if (ret != 0) return ret;

        std::vector<ep::Complex> roots;
        ret = ep::solve_delay_roots(sys, tau, max_roots, flags == 1, roots);
        if (ret != 0) return ret;
        for (std::size_t i = 0; i < roots.size(); ++i) {
            if (!ep::is_finite_complex(roots[i])) return -2;
            out_roots[2 * i]     = roots[i].real();
            out_roots[2 * i + 1] = roots[i].imag();
        }
        *out_count = static_cast<int>(roots.size());
        return 0;
    } catch (...) {
        return -1;
    }
}

EP_API int ep_compute_step_response_v3(
    int n, const double* a,
    int q_len, const double* q,
    double k_re, double tau, double u_max,
    int include_zero, int num_samples, double t_max_override,
    double* out_t, double* out_y, double* out_metrics
) {
    try {
        return ep::compute_step_response_v3(
            n, a, q_len, q, k_re, tau, u_max, include_zero, num_samples,
            t_max_override, out_t, out_y, out_metrics
        );
    } catch (...) {
        return -1;
    }
}

#endif

#if EP_ENGINE_PART == 0 || EP_ENGINE_PART == 3

EP_API int ep_compute_pseudospectrum_grid(
    int n, const double* a,
    int q_len, const double* q,
    double k_re, double k_im,
    double re_min, double re_max, double im_min, double im_max,
    int nx, int ny, double* out_log10
) {
    try {
        ep::FeedbackSystem sys;
        int ret = ep::build_feedback_system(n, a, q_len, q, k_re, k_im, sys);
        if (ret != 0) return ret;
        return ep::pseudospectrum_grid(sys, re_min, re_max, im_min, im_max, nx, ny, out_log10);
    } catch (...) {
        return -1;
    }
}

EP_API int ep_compute_robustness(
    int n, const double* a,
    int q_len, const double* q,
    double k_re, double tau, double* out_robustness
) {
    try {
        if (out_robustness == nullptr) return -1;
        ep::FeedbackSystem sys;
        int ret = ep::build_feedback_system(n, a, q_len, q, k_re, 0.0, sys);
        if (ret != 0) return ret;
        ep::Robustness r;
        ret = ep::compute_robustness(sys, tau, r);
        if (ret != 0) return ret;
        const double values[6] = {
            r.m_s, r.tau_crit, r.omega_pc, r.gain_margin, r.max_petermann, r.omega_c
        };
        if (!all_finite_buffer(values, 6)) return -2;
        for (int i = 0; i < 6; ++i) out_robustness[i] = values[i];
        return 0;
    } catch (...) {
        return -1;
    }
}

#endif
