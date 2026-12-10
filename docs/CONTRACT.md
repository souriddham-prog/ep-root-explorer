# EP Root-Locus Explorer — Technical Contract (v2.0)

## 1. Environment & Build Rules (Non-Negotiable)
- **Workspace:** `D:\Projects\ep-root-explorer`
- **Python Interpreter:** `D:\venvs\sci314\Scripts\python.exe` (Python 3.14.5 with `numpy`, `scipy`, `matplotlib`, `mpmath`)
- **C++ Compiler:** MinGW-w64 `g++` (GCC 14.2.0, C++17), Eigen headers at `cpp_core/eigen/`
- **DLL Build Command:**
  `g++ -O3 -Wall -Wextra -shared -std=c++17 -I./cpp_core/eigen cpp_core/ep_engine.cpp -static-libgcc -static-libstdc++ -o py_bridge/ep_engine.dll`
- **Java:** Temurin JDK 17 (`javax.swing`), **zero external JARs**.

---

## 2. C-ABI Interface (`cpp_core/ep_engine.cpp`)
- **Memory Rule:** All output buffers are **caller-allocated** (`numpy` arrays via `ctypes`). The DLL never returns heap pointers that Python must free.
- **Complex Layout:** Interleaved `double` pairs `[re_0, im_0, re_1, im_1, ...]`, mapping directly to `np.ndarray(..., dtype=np.complex128)`.
- **Solver Method Enum:** `0 = SOLVER_COMPANION` (Eigen `ComplexEigenSolver`), `1 = SOLVER_ABERTH` (Factored Aberth-Ehrlich).
- **Return Codes:** `0 = OK`, `-1 = INVALID_ARGS`, `-2 = CONVERGENCE_FAIL`, `-3 = INTERNAL_ERROR`.

```cpp
#ifdef _WIN32
  #define EP_API extern "C" __declspec(dllexport)
#else
  #define EP_API extern "C" __attribute__((visibility("default")))
#endif

// Milestone 1: Solve P(x; K) = prod(x - a_i) + (-1)^n * K * (x - sum(a_i)) = 0
// out_roots: length 2 * n (interleaved re, im)
EP_API int ep_solve_single(
    int n, const double* a,
    double k_re, double k_im,
    int method, double* out_roots
);

// Milestone 2: Signed real-K sweep with Hungarian root continuity tracking
// out_traj: length 2 * steps * n (row-major: step t, root i -> [re, im])
EP_API int ep_sweep_locus(
    int n, const double* a,
    double k_min, double k_max, int steps,
    int method, double* out_traj
);

// Milestone 2: Complex braiding loop K(theta) = k_center + r * exp(i * theta), theta in [0, 2*pi*turns]
// out_traj: length 2 * steps * n
EP_API int ep_sweep_loop(
    int n, const double* a,
    double k_center_re, double k_center_im,
    double radius, int turns, int steps,
    int method, double* out_traj
);

// Milestone 3: Exact EP2 breakaway points via B(x) = f'(x)(x - S) - f(x) = 0
// out_x, out_k: length 2 * n each; out_count receives number of valid roots found
EP_API int ep_find_ep2_exact(
    int n, const double* a,
    double* out_x, double* out_k, int* out_count
);

// Milestone 3: Exact analytical EP3 slice for n = 3 given distinct real a1, a3
EP_API int ep_find_ep3_analytic(
    double a1, double a3,
    double* out_a2, double* out_k_ep3, double* out_x_ep3
);
