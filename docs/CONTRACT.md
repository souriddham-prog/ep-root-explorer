# EP Root-Locus Explorer — Technical Contract (v2.0)

## 1. Environment & Build Rules (Non-Negotiable)
- **Workspace:** `D:\Projects\ep-root-explorer`
- **Python Interpreter:** `D:\venvs\sci314\Scripts\python.exe` (Python 3.14.5 with `numpy`, `scipy`, `matplotlib`, `mpmath`)
- **C++ Compiler:** MinGW-w64 `g++` (GCC 14.2.0, C++17), Eigen headers at `cpp_core/eigen/`
- **DLL Build Command:**
  `g++ -O3 -Wall -Wextra -shared -std=c++17 -I./cpp_core/eigen cpp_core/ep_engine.cpp -static-libgcc -static-libstdc++ -o py_bridge/ep_engine.dll`
- **Windows Runtime Co-Location:** On MinGW builds, `py_bridge/libwinpthread-1.dll` must be co-located with `ep_engine.dll` (and reachable from the Python venv `Scripts/` directory) so that `ctypes.CDLL` can resolve the pthread dependency at DLL load time.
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

// v2.0: Real-K closed-loop step response
// out_t, out_y: length num_samples each; out_metrics: length 5
// out_metrics order: stable (0 or 1), zeta, overshoot_pct,
//                    settling_time, t_max; unavailable metrics use a negative value.
EP_API int ep_compute_step_response(
  int n, const double* a,
  double k_re, int include_zero, int num_samples,
  double t_max_override,
  double* out_t, double* out_y, double* out_metrics
);

## 3. Java <-> Python IPC Schema (line-delimited JSON)

**Transport:** Java `ProcessBuilder` launches `python -u py_bridge/bridge_daemon.py` once; single-line UTF-8 JSON requests flow Java→Python via stdin, responses flow Python→Java via stdout (flushed after every line).

### Request Schema (Java → Python)

| Command | Request Keys |
|---------|-------------|
| `solve` | `{"cmd":"solve","a":[...],"k_re":<float>,"k_im":<float>,"method":<0\|1>,"step_response":<bool>,"include_zero":<bool>,"num_samples":<int>}` (step-response options are optional; defaults: `false`, `false`, `250`) |
| `step_response` | `{"cmd":"step_response","a":[...],"k_re":<float>,"include_zero":<bool>,"num_samples":<int>,"t_max_override":<float>}` (`include_zero=false`, `num_samples=250`, and `t_max_override=0.0` by default) |
| `sweep` | `{"cmd":"sweep","a":[...],"k_min":<float>,"k_max":<float>,"steps":<int>,"method":<0\|1>}` |
| `braid` | `{"cmd":"braid","a":[...],"k_re":<float>,"k_im":<float>,"radius":<float>,"turns":<int>,"steps":<int>,"method":<0\|1>}` (`turns` is optional and defaults to `1`, one full `2*pi` turn) |
| `find_ep` | `{"cmd":"find_ep","a":[...]}` |
| `quit` | `{"cmd":"quit"}` |

### Response Schema (Python → Java)

| Command | Response Keys |
|---------|-------------|
| `solve` | `{"status":"ok","cmd":"solve","k_re":<float>,"k_im":<float>,"roots":[[re,im],...],"time_domain":<time-domain object, optional>,"latency_ms":<float>}` (`time_domain` is present only when requested and `k_im` is `0.0`) |
| `step_response` | `{"status":"ok","cmd":"step_response","time_domain":<time-domain object>,"latency_ms":<float>}` |
| `sweep` | `{"status":"ok","cmd":"sweep","trajectories":[[[re,im],...],...],"latency_ms":<float>}` |
| `braid` | `{"status":"ok","cmd":"braid","trajectories":[[[re,im],...],...],"latency_ms":<float>}` |
| `find_ep` | `{"status":"ok","cmd":"find_ep","ep_points":[{"k":<float>,"k_im":<float>,"re":<float>,"im":<float>,"order":<int>}],"latency_ms":<float>}` |
| `quit` | `{"status":"ok","cmd":"quit"}` |
| `error` | `{"status":"error","message":"<string>"}` |

**ep_point fields:** `k` (real coupling), `k_im` (imag coupling), `re` (root real part), `im` (root imag part), `order` (EP multiplicity: 2 or 3).

**Root / trajectory layout:** Complex points are `[re, im]` pairs. `trajectories` is a list of branches, each branch is a list of `[re, im]` points across sweep steps.

**Time-domain object:** `{"stable":<bool>,"zeta":<float|null>,"overshoot_pct":<float|null>,"settling_time":<float|null>,"t_max":<float>,"t":[<float>,...],"y":[<float>,...]}`. Any negative native value for `zeta`, `overshoot_pct`, or `settling_time` is serialized as `null`; `t` and `y` contain `num_samples` samples. The standalone command returns this object under `time_domain`, as does an eligible `solve` response when requested.

**Latency:** `latency_ms` is wall-clock solver time in milliseconds, included on every non-quit response.
