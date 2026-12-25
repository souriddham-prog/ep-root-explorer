// EP Root-Locus Explorer — Milestone 1, 2 & 3 C-ABI shared library.

#include "solver.hpp"
#include "tracker.hpp"
#include "ep_hunter.hpp"

#ifdef _WIN32
  #define EP_API extern "C" __declspec(dllexport)
#else
  #define EP_API extern "C" __attribute__((visibility("default")))
#endif

// Milestone 1:
//   Solve P(x; K) = prod(x - a_i) + (-1)^n * K * (x - sum(a_i)) = 0
//   out_roots: caller-allocated, length 2*n, interleaved [re_0, im_0, re_1, im_1, ...]
EP_API int ep_solve_single(
    int n, const double* a,
    double k_re, double k_im,
    int method, double* out_roots
) {
    if (n < 1 || n > 4096 || a == nullptr || out_roots == nullptr) return -1;

    std::vector<ep::Complex> a_c(n);
    for (int i = 0; i < n; ++i) a_c[i] = ep::Complex(a[i], 0.0);
    ep::Complex K(k_re, k_im);

    std::vector<ep::Complex> roots;
    if (method == 0) {          // SOLVER_COMPANION
        ep::solve_companion(n, a_c.data(), K, roots);
    } else if (method == 1) {   // SOLVER_ABERTH
        ep::solve_aberth(n, a_c.data(), K, roots);
    } else {
        return -1; // INVALID_ARGS
    }

    for (int i = 0; i < n; ++i) {
        out_roots[2 * i]     = roots[i].real();
        out_roots[2 * i + 1] = roots[i].imag();
    }
    return 0; // OK
}

//------------------------------------------------------------------------------
// Milestone 2: Trajectory continuity tracker
//------------------------------------------------------------------------------
EP_API int ep_sweep_locus(
    int n, const double* a,
    double k_min, double k_max, int steps,
    int method, double* out_traj
) {
    return ep::sweep_locus(n, a, k_min, k_max, steps, method, out_traj);
}

EP_API int ep_sweep_loop(
    int n, const double* a,
    double k_center_re, double k_center_im,
    double radius, int turns, int steps,
    int method, double* out_traj
) {
    return ep::sweep_loop(
        n, a, k_center_re, k_center_im, radius, turns, steps, method, out_traj
    );
}

//------------------------------------------------------------------------------
// Milestone 3: exact EP2 and analytic EP3 hunters
//------------------------------------------------------------------------------
EP_API int ep_find_ep2_exact(
    int n, const double* a,
    double* out_x, double* out_k, int* out_count
) {
    return ep::find_ep2_exact(n, a, out_x, out_k, out_count);
}

EP_API int ep_find_ep3_analytic(
    double a1, double a3,
    double* out_a2, double* out_k_ep3, double* out_x_ep3
) {
    return ep::find_ep3_analytic(a1, a3, out_a2, out_k_ep3, out_x_ep3);
}
