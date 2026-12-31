# EP Root-Locus Explorer — Technical Contract (v3.0)

## 1. Environment & Build Rules (Non-Negotiable)
- **Workspace:** `D:\Projects\ep-root-explorer`
- **Python Interpreter:** `D:\venvs\sci314\Scripts\python.exe` (Python 3.14.5 with `numpy`, `scipy`, `matplotlib`, `mpmath`)
- **C++ Compiler:** MinGW-w64 `g++` (GCC 14.2.0, C++17), Eigen headers at `cpp_core/eigen/`
- **DLL Build (v3.0, single-threaded, <= 1500 MB):** compile `cpp_core/ep_engine.cpp` once per part, then link. `EP_ENGINE_PART` selects the exports in each object (1 = v1/v2 and EP construction, 2 = general roots and step response, 3 = pseudospectrum and robustness).
  ```
  g++ -O2 -Wall -Wextra -std=c++17 --param ggc-min-expand=20 --param ggc-min-heapsize=65536 -I./cpp_core/eigen -DEP_ENGINE_PART=1 -c cpp_core/ep_engine.cpp -o ep_engine.o
  g++ -O2 -Wall -Wextra -std=c++17 --param ggc-min-expand=20 --param ggc-min-heapsize=65536 -I./cpp_core/eigen -DEP_ENGINE_PART=2 -c cpp_core/ep_engine.cpp -o delay_engine.o
  g++ -O2 -Wall -Wextra -std=c++17 --param ggc-min-expand=20 --param ggc-min-heapsize=65536 -I./cpp_core/eigen -DEP_ENGINE_PART=3 -c cpp_core/ep_engine.cpp -o nonnormal.o
  g++ -shared ep_engine.o delay_engine.o nonnormal.o -static-libgcc -static-libstdc++ -o py_bridge/ep_engine.dll
  ```
  Without `EP_ENGINE_PART` a single `g++ -shared` command still builds every export.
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
```

### v3.0 exports

The six functions above are unchanged. All v3.0 functions solve

```
F(s) = prod(s - a_i) + (-1)^n * K * Q(s) * exp(-tau * s) = 0
```

- **Feedback polynomial:** `q` holds `q_len = d + 1` coefficients in ascending order, with `q[d] == 1.0` exactly and `1 <= d <= n - 1`. `q_len == 0` with `q == NULL` selects `Q(s) = s - sum(a)`.
- **Limits:** `2 <= n <= 64` for roots, EP construction and pseudospectra; `n <= 30` for robustness; `n <= 15` for step responses. Every pointer, size and value is checked; a violation returns `-1`.
- **Delay:** `tau >= 0`; `tau <= 1e-12` is treated as zero.

```cpp
// Roots sorted by descending real part (then descending imaginary part).
// tau == 0: all n roots, max_roots >= n required. tau > 0: up to max_roots (<= 64) rightmost
// roots; for real K a conjugate pair is never split, so one fewer may be returned.
// flags: 0 = coalesce clusters that are an exact EP to within input rounding,
//        1 = resolve the literal double inputs.
// out_roots: length 2 * max_roots; out_count: number of roots written
EP_API int ep_solve_general(
    int n, const double* a, int q_len, const double* q,
    double k_re, double k_im, double tau,
    int flags, int max_roots, double* out_roots, int* out_count
);

// Exact EP_n for 3 <= n <= 64 distinct real poles: c = mean(a),
// K = (-1)^n * sum((a_i - c)^2) / 2, Q of degree n - 2. out_q: length n - 1, ascending
EP_API int ep_construct_epn(
    int n, const double* a, double* out_c, double* out_k, double* out_q
);

// All EP2 candidates of the general problem, from g'(s) = 0 and K = -1 / g(s), distinct poles only.
// Roots with multiplicity m appear m times (an EP_n contributes n - 1 equal entries).
// out_s, out_k: length 2 * (n + d - 1) each
EP_API int ep_find_ep2_general(
    int n, const double* a, int q_len, const double* q,
    double* out_s, double* out_k, int* out_count
);

// Step response with delay and actuator limit (u_max <= 0: unlimited).
// out_metrics: length 7: stable, zeta, overshoot_pct, settling_time, t_max, peak_u, saturated_pct
EP_API int ep_compute_step_response_v3(
    int n, const double* a, int q_len, const double* q,
    double k_re, double tau, double u_max,
    int include_zero, int num_samples, double t_max_override,
    double* out_t, double* out_y, double* out_metrics
);

// log10 ||(zI - M)^-1||_2 for M = diag(a) + K u 1^T, distinct poles, nx, ny >= 2, nx * ny <= 1000000.
// out_log10: length nx * ny, row-major iy * nx + ix, values clamped to [-300, 300]
EP_API int ep_compute_pseudospectrum_grid(
    int n, const double* a, int q_len, const double* q,
    double k_re, double k_im,
    double re_min, double re_max, double im_min, double im_max,
    int nx, int ny, double* out_log10
);

// out_robustness: length 6: M_s, tau_crit, omega_pc, gain_margin, max_petermann, omega_c
EP_API int ep_compute_robustness(
    int n, const double* a, int q_len, const double* q,
    double k_re, double tau, double* out_robustness
);
```

**Root accuracy at EPs.** Doubles cannot store most EP designs exactly: the stored EP6 example has true roots about 8e-3 apart. With `flags = 0` a cluster is returned as one repeated root when changing every input by at most 4 units of roundoff (4 * 2^-53, relative) explains it. With `flags = 1` the split roots of the stored numbers are returned.

**Automatic horizon.** With `t_max_override <= 0` a stable response runs to `clamp((5 + 2 n) / sigma, 2, 60)`, where `sigma` is the smallest `|Re s|` of the roots; with a delay it is at least `10 tau` (up to 60). This lets EP3 to EP6 loops settle within 2% unless the 60 limit cuts them off. The default feedback without delay or limit (`Q(s) = s - sum(a)`) uses the v2.0 solver and keeps its `clamp(7 / sigma, 2, 60)` horizon.

**Step-response signals.** The plant is `1 / prod(s - a_i)` with input `u` and output `y`. The controller applies `u = clamp(c0 - (-1)^n K Q(d/dt) y(t - tau), -u_max, u_max)`, where `c0 = prod(-a_i) + (-1)^n K Q(0)` scales the unit reference so that `y -> 1`. `u_max` and `peak_u` are therefore in plant-input units: for `a = [-2, -3, -5]` holding `y = 1` needs `u = 30`, and the initial demand at `K = -10` is 130. `include_zero` outputs `Q(d/dt) y / Q(0)` instead of `y`.
- `|y|` is clamped to `1e4`. If a delayed or saturated response reaches that limit, `stable` is 0 even when the linear loop is stable.
- `settling_time` is `-1` on the delayed or saturated path when the response is not within 2% of 1 at `t_max`.
- `peak_u` covers the time before `|y|` first exceeds `1e4`. `saturated_pct` is the percentage of integration steps with a clipped demand.

**Robustness sentinels.**

| Value | `-1` | `-2` |
|---|---|---|
| `M_s` | loop unstable at this `tau` | |
| `tau_crit` | stable for every delay | unstable at `tau = 0` |
| `gain_margin` | infinite (above 1e12) | loop unstable at this `tau` |
| `omega_pc`, `omega_c` | no such frequency | |
| `max_petermann` | degenerate (EP) or repeated poles | |

`gain_margin` is the smallest factor above 1 by which `K` can grow before the loop loses stability, and `omega_pc` is its crossover (0 for a real root through the origin). `max_petermann` refers to the delay-free matrix `M(K)`.

## 3. Java <-> Python IPC Schema (line-delimited JSON)

**Transport:** Java `ProcessBuilder` launches `python -u py_bridge/bridge_daemon.py` once; single-line UTF-8 JSON requests flow Java→Python via stdin, responses flow Python→Java via stdout (flushed after every line).

### Request Schema (Java → Python)

| Command | Request Keys |
|---------|-------------|
| `solve` | `{"cmd":"solve","a":[...],"k_re":<float>,"k_im":<float>,"method":<0\|1>,"step_response":<bool>,"include_zero":<bool>,"num_samples":<int>}` (step-response options are optional; defaults: `false`, `false`, `250`). v3.0 options: `"q":[q_0,...,1.0]\|null`, `"tau":<float>`, `"u_max":<float>`, `"include_robustness":<bool>`, `"resolve_input_bits":<bool>` (defaults: `null`, `0.0`, `0.0`, `false`, `false`) |
| `construct_epn` | `{"cmd":"construct_epn","a":[...]}` (3 to 64 distinct poles) |
| `pseudospectrum` | `{"cmd":"pseudospectrum","a":[...],"q":[...]\|null,"k_re":<float>,"k_im":<float>,"re_min":<float>,"re_max":<float>,"im_min":<float>,"im_max":<float>,"nx":<int>,"ny":<int>}` (`nx, ny >= 2`, `nx * ny <= 40000`) |
| `step_response` | `{"cmd":"step_response","a":[...],"k_re":<float>,"include_zero":<bool>,"num_samples":<int>,"t_max_override":<float>}` (`include_zero=false`, `num_samples=250`, and `t_max_override=0.0` by default) |
| `sweep` | `{"cmd":"sweep","a":[...],"k_min":<float>,"k_max":<float>,"steps":<int>,"method":<0\|1>}` |
| `braid` | `{"cmd":"braid","a":[...],"k_re":<float>,"k_im":<float>,"radius":<float>,"turns":<int>,"steps":<int>,"method":<0\|1>}` (`turns` is optional and defaults to `1`, one full `2*pi` turn) |
| `find_ep` | `{"cmd":"find_ep","a":[...]}`. v3.0 option: `"q":[q_0,...,1.0]\|null` (ascending monic, default `null`) |
| `quit` | `{"cmd":"quit"}` |

### Response Schema (Python → Java)

| Command | Response Keys |
|---------|-------------|
| `solve` | `{"status":"ok","cmd":"solve","k_re":<float>,"k_im":<float>,"roots":[[re,im],...],"time_domain":<time-domain object, optional>,"latency_ms":<float>}` (`time_domain` is present only when requested and `k_im` is `0.0`; `"robustness":<robustness object>` is added when `include_robustness` is `true` and `k_im` is `0.0`) |
| `construct_epn` | `{"status":"ok","cmd":"construct_epn","n":<int>,"c":<float>,"k_ep":<float>,"q":[q_0,...,q_{n-2}]}` |
| `pseudospectrum` | `{"status":"ok","cmd":"pseudospectrum","nx":<int>,"ny":<int>,"re_min":<float>,"re_max":<float>,"im_min":<float>,"im_max":<float>,"log10_res":[<float>,...]}` (length `nx * ny`, index `iy * nx + ix`) |
| `step_response` | `{"status":"ok","cmd":"step_response","time_domain":<time-domain object>,"latency_ms":<float>}` |
| `sweep` | `{"status":"ok","cmd":"sweep","trajectories":[[[re,im],...],...],"latency_ms":<float>}` |
| `braid` | `{"status":"ok","cmd":"braid","trajectories":[[[re,im],...],...],"latency_ms":<float>}` |
| `find_ep` | `{"status":"ok","cmd":"find_ep","ep_points":[{"k":<float>,"k_im":<float>,"re":<float>,"im":<float>,"order":<int>}],"latency_ms":<float>}` |
| `quit` | `{"status":"ok","cmd":"quit"}` |
| `error` | `{"status":"error","message":"<string>"}` |

**ep_point fields:** `k` (real coupling), `k_im` (imag coupling), `re` (root real part), `im` (root imag part), `order` (EP multiplicity: 2 or 3 without `q`, 2 to n with `q`).

**`find_ep` with `q`:** a non-null `q` searches the general feedback problem through `ep_find_ep2_general` and returns the same `ep_points` list, complex points included. Equal native entries are merged into one point: an EP_n appears once with `order = n`. Without `q` the v1.0 search is unchanged.

**Root / trajectory layout:** Complex points are `[re, im]` pairs. `trajectories` is a list of branches, each branch is a list of `[re, im]` points across sweep steps.

**Time-domain object:** `{"stable":<bool>,"zeta":<float|null>,"overshoot_pct":<float|null>,"settling_time":<float|null>,"t_max":<float>,"t":[<float>,...],"y":[<float>,...]}`. Any negative native value for `zeta`, `overshoot_pct`, or `settling_time` is serialized as `null`; `t` and `y` contain `num_samples` samples. The standalone command returns this object under `time_domain`, as does an eligible `solve` response when requested.

In a `solve` response this object also contains `"peak_u":<float|null>` and `"saturated_pct":<float|null>` (v3.0). The standalone `step_response` command keeps the v2.0 fields.

**Robustness object:** `{"m_s":<float|null>,"tau_crit":<float|null>,"delay_independent":<bool>,"omega_pc":<float|null>,"gain_margin":<float|null>,"infinite_gain_margin":<bool>,"max_petermann":<float|null>}`. Negative native sentinels become `null`; `delay_independent` and `infinite_gain_margin` tell the two `null` cases apart.

**Roots with v3.0 options:** without `q`, with `tau` equal to 0 and with `resolve_input_bits` false, `roots` comes from the v1.0 solver selected by `method`, unchanged. Otherwise `method` is ignored and `roots` is sorted by descending real part: all n roots for `tau = 0`, or up to `max(n, 8)` rightmost roots for `tau > 0`. To get the locked EP3 root for the default feedback, send `q = [-sum(a), 1.0]` explicitly. `resolve_input_bits = true` maps to `flags = 1` of `ep_solve_general`: the split roots of the stored doubles are returned instead of one repeated root. It affects `roots` only, not `time_domain` or `robustness`.

**Numbers:** no response contains `NaN` or `Infinity`.

**Latency:** `latency_ms` is wall-clock solver time in milliseconds, included on `solve`, `step_response`, `sweep`, `braid` and `find_ep` responses.
