// EP Root-Locus Explorer — Milestone 1 C-ABI shared library.
//
// Build (Windows, per docs/CONTRACT.md):
//   g++ -O3 -Wall -Wextra -shared -std=c++17 -I./cpp_core/eigen ^
//       cpp_core/ep_engine.cpp -static-libgcc -static-libstdc++ ^
//       -o py_bridge/ep_engine.dll
//
// Milestone 2/3 exports are stubbed to return -3 so the ABI compiles cleanly.

#include "solver.hpp"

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
// Milestone 2 stubs (return -3 = INTERNAL_ERROR until implemented)
//------------------------------------------------------------------------------
EP_API int ep_sweep_locus(
    int n, const double* a,
    double k_min, double k_max, int steps,
    int method, double* out_traj
) {
    (void)n; (void)a; (void)k_min; (void)k_max; (void)steps;
    (void)method; (void)out_traj;
    return -3;
}

EP_API int ep_sweep_loop(
    int n, const double* a,
    double k_center_re, double k_center_im,
    double radius, int turns, int steps,
    int method, double* out_traj
) {
    (void)n; (void)a; (void)k_center_re; (void)k_center_im;
    (void)radius; (void)turns; (void)steps; (void)method; (void)out_traj;
    return -3;
}

//------------------------------------------------------------------------------
// Milestone 3 stubs (return -3 = INTERNAL_ERROR until implemented)
//------------------------------------------------------------------------------
EP_API int ep_find_ep2_exact(
    int n, const double* a,
    double* out_x, double* out_k, int* out_count
) {
    (void)n; (void)a; (void)out_x; (void)out_k; (void)out_count;
    return -3;
}

EP_API int ep_find_ep3_analytic(
    double a1, double a3,
    double* out_a2, double* out_k_ep3, double* out_x_ep3
) {
    (void)a1; (void)a3; (void)out_a2; (void)out_k_ep3; (void)out_x_ep3;
    return -3;
}
