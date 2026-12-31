# EP Root-Locus Explorer & Perturbation Analyzer

High-precision C++17, Python 3.14, and Java 17 hybrid simulation suite for studying root trajectories, 2nd- and 3rd-order Exceptional Points ($\text{EP}_2$, $\text{EP}_3$), topological eigenvalue braiding, and Puiseux perturbation scaling of generalized feedback polynomials:

$$P(x; K, \mathbf{a}) = \prod_{i=1}^{n}(x - a_i) + (-1)^n K \left(x - \sum_{i=1}^{n} a_i\right) = 0$$

## Overview / Highlights

- **v2.0 Control Engineering Mode:** singularity-free C++17 augmented state-space matrix-exponential step-response solver in `cpp_core/control_sim.hpp`, exposed through `ep_compute_step_response`.
- **Live control telemetry:** Java 17 Swing `OscilloscopePanel` embedded in a `JSplitPane`, with approximately **0.14–0.26 ms end-to-end round-trip latency**.
- **Exceptional-point analysis:** complex-$K$ root-locus tracking, exact $\text{EP}_2$/$\text{EP}_3$ analysis, topological braiding, and high-precision perturbation scaling.

## Architecture

| Layer | Directory | Role |
| :--- | :--- | :--- |
| **C++17 Core** | `cpp_core/` | Eigen 3.4.0 Complex Companion solver, Factored Aberth-Ehrlich solver (prefix/suffix products, no monomial expansion), $O(n^3)$ Hungarian trajectory tracker, exact $\text{EP}_2$ breakaway solver ($B(x) = 0$), and analytic $n=3$ $\text{EP}_3$ slice solver. Compiled to a C-ABI shared library (`ep_engine.dll` / `.so`). |
| **Python Bridge & Analysis** | `py_bridge/` | `ctypes` wrapper (`engine_wrapper.py`), persistent line-delimited JSON IPC daemon (`bridge_daemon.py`), 100-digit `mpmath` Puiseux scaling verifier (`precision_verifier.py`), and 300 DPI figure generator (`plotter.py`). |
| **Java 17 UI** | `java_ui/` | Zero-dependency Swing desktop frontend (`MainFrame`, `ComplexPlanePanel`, `BridgeClient`) with latest-wins request coalescing, pan/zoom, live complex-$K$ sliders, locus sweeps, braiding loops, and EP overlays. |
| **Batch Offload** | `kaggle_batch/` | Self-contained Linux OpenMP (`-O3 -fopenmp`) notebook (`heavy_grid_sweep.ipynb`) for high-resolution complex-$K$ root-separation phase maps. |
| **Verification** | `tests/` | Exact integer ground-truth generator (56/56 checks across $n \in \{2,\dots,30\}$), topological braiding tests ($\text{EP}_2$ 2-cycle & $\text{EP}_3$ 3-cycle), and exact $\text{EP}_2$/$\text{EP}_3$ validation. |

## Control Engineering Mode (`v2.0`)

### Singularity-Free Time-Domain Solver

The new solver in `cpp_core/control_sim.hpp`, exported through `ep_compute_step_response`, computes the step response using an augmented $(n+1)\times(n+1)$ Controllable Canonical Form matrix exponential. Scaling-and-squaring with an order-12 Taylor series avoids partial-fraction residue blowup and the $\epsilon_{\text{mach}}^{1/3}$ root jitter that can occur at $\text{EP}_2$ and $\text{EP}_3$.

### UI & Telemetry

- Toggleable **Control Mode** locks $\text{Im}(K) = 0$ for real-coupling time-domain analysis.
- Optional finite-zero numerator coupling is controlled by **Include Zero (`z0`)**.
- The s-plane marks right-half-plane (RHP) instability regions and overlays constant-damping rays for $\zeta = 0.707$.
- The live oscilloscope displays the response with a $\pm 2\%$ settling band, a settling-time marker, and HUD badges for `STABLE` / `UNSTABLE`, $\zeta$, `%OS`, and $T_s$.

### Built-in Control Presets

- **`3-Pole Drone [-2, -3, -5]`:** $\text{EP}_2$ critical damping near $K \approx -0.0804$, with $T_s \approx 2.50\text{ s}$.
- **`Unstable Plant -> EP3 [-17/7, -10/7, 18/7]`:** the open-loop pole at $+18/7$ is stabilized at $K = -7$ into a third-order critically damped triple pole at $s = -3/7$, with $T_s \approx 16.33\text{ s}$.
- **`Slow Plant [-0.1, -0.2, -4.0]`:** automatically scales the time horizon up to $60\text{ s}$.

### v2.0 Control Screenshots

![v2.0 Control Mode — EP3 Triple-Pole Stabilization](outputs/v2_control_ep3.png)

![v2.0 Control Mode — EP2 Critical Damping](outputs/v2_control_ep2.png)

### v3.0 Upgrades

- **106-bit cluster-deflated solver (`EP3–EP6`):** resolves exact higher-order exceptional-point clusters using extended precision (`ep_solve_general`), coalescing roundoff-induced splits by default.
- **General degree-$(n-2)$ feedback $Q(s)$:** exact arbitrary-order $\text{EP}_n$ design (`ep_construct_epn`) and closed-loop root finding for monic feedback polynomials $Q(s)$ up to degree $n - 1$.
- **Transcendental loop-delay & actuator-input saturation simulator:** simulates delayed feedback ($\tau > 0$) and plant-input clamping ($u_{\max} > 0$) via `ep_compute_step_response_v3`, reporting `peak_u` and `saturated_pct`.
- **Live Sherman–Morrison pseudospectrum & robustness HUD:** renders a translucent `100×80` resolvent heatmap ($\log_{10}\|(zI - M)^{-1}\|_2$) behind the complex plane alongside wrapped HUD badges for $M_s$, $\tau_{\text{crit}}$, $K_P$, and `SAT`.

## Verification / Tests

Run the v3.0 upgrade suite, the Control Engineering verification suite, and the hardening checks:

```powershell
python tests/test_v3_upgrade.py
python tests/test_control_v2.py
python tests/test_hardening.py
```

The v3.0 suite contains **16/16 checks** covering exact $\text{EP}_n$ construction, general-$Q(s)$ root solving, loop delay, actuator saturation, pseudospectra, and robustness metrics. The v2.0 suite contains **6/6 control checks**: distinct poles, $\text{EP}_2$ critical damping, $\text{EP}_3$ triple-pole stabilization to $< 10^{-10}$, RHP instability clamping, slow-pole auto-scaling, and JSON IPC round-trip.

## Prerequisites
- **C++:** MinGW-w64 `g++` (GCC 14+, C++17) + [Eigen 3.4.0](https://eigen.tuxfamily.org/) headers in `cpp_core/eigen/`
- **Python:** Python 3.14+ with `numpy`, `scipy`, `matplotlib`, `mpmath`
- **Java:** JDK 17+ (`javac`, `java`; zero external JARs)

## Build & Run (Windows PowerShell)

1. **Compile the C++ shared library (3-object build, GCC 14+/16.2.0, ≤ 1.1 GB peak compile RAM):**
   ```powershell
   g++ -O2 -Wall -Wextra -std=c++17 --param ggc-min-expand=20 --param ggc-min-heapsize=65536 -I./cpp_core/eigen -DEP_ENGINE_PART=1 -c cpp_core/ep_engine.cpp -o ep_engine.o
   g++ -O2 -Wall -Wextra -std=c++17 --param ggc-min-expand=20 --param ggc-min-heapsize=65536 -I./cpp_core/eigen -DEP_ENGINE_PART=2 -c cpp_core/ep_engine.cpp -o delay_engine.o
   g++ -O2 -Wall -Wextra -std=c++17 --param ggc-min-expand=20 --param ggc-min-heapsize=65536 -I./cpp_core/eigen -DEP_ENGINE_PART=3 -c cpp_core/ep_engine.cpp -o nonnormal.o
   g++ -shared ep_engine.o delay_engine.o nonnormal.o -static-libgcc -static-libstdc++ -o py_bridge/ep_engine.dll
   ```

2. **Compile the Java 17 Swing UI (zero external JARs):**
   ```powershell
   javac --release 17 -Xlint:all -d java_ui/out java_ui/src/app/*.java
   ```

3. **Launch the desktop application:**
   ```powershell
   java -cp java_ui/out app.MainFrame
   ```


## Interactive UI Screenshots
![Exact EP3 manifold at K = -7](docs/assets/ep3_manifold.png)
![n=3 complex-K locus at K = 0.55 + 0.55i](docs/assets/n3_complex_k.png)

## Key Quantitative Results (`v1.0-release`)

| Result | Configuration | Value |
| :--- | :--- | :--- |
| Kaggle complex-K phase map sweep | `2001×2001` grid (`4,004,001` points in `96.23 s`) | Global min root spacing `2.723e-05` at `K = -7.000000 + 0.000000i` (matching $\epsilon_{\text{mach}}^{1/3}$) |

## Publication Figures

![Complex-K Root Separation Phase Map Around EP3](outputs/ep3_phase_map.png)
