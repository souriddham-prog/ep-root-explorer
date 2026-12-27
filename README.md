# EP Root-Locus Explorer & Perturbation Analyzer

High-precision C++17, Python 3.14, and Java 17 hybrid simulation suite for studying root trajectories, 2nd- and 3rd-order Exceptional Points ($\text{EP}_2$, $\text{EP}_3$), topological eigenvalue braiding, and Puiseux perturbation scaling of generalized feedback polynomials:

$$P(x; K, \mathbf{a}) = \prod_{i=1}^{n}(x - a_i) + (-1)^n K \left(x - \sum_{i=1}^{n} a_i\right) = 0$$

## Architecture

| Layer | Directory | Role |
| :--- | :--- | :--- |
| **C++17 Core** | `cpp_core/` | Eigen 3.4.0 Complex Companion solver, Factored Aberth-Ehrlich solver (prefix/suffix products, no monomial expansion), $O(n^3)$ Hungarian trajectory tracker, exact $\text{EP}_2$ breakaway solver ($B(x) = 0$), and analytic $n=3$ $\text{EP}_3$ slice solver. Compiled to a C-ABI shared library (`ep_engine.dll` / `.so`). |
| **Python Bridge & Analysis** | `py_bridge/` | `ctypes` wrapper (`engine_wrapper.py`), persistent line-delimited JSON IPC daemon (`bridge_daemon.py`), 100-digit `mpmath` Puiseux scaling verifier (`precision_verifier.py`), and 300 DPI figure generator (`plotter.py`). |
| **Java 17 UI** | `java_ui/` | Zero-dependency Swing desktop frontend (`MainFrame`, `ComplexPlanePanel`, `BridgeClient`) with latest-wins request coalescing, pan/zoom, live complex-$K$ sliders, locus sweeps, braiding loops, and EP overlays. |
| **Batch Offload** | `kaggle_batch/` | Self-contained Linux OpenMP (`-O3 -fopenmp`) notebook (`heavy_grid_sweep.ipynb`) for high-resolution complex-$K$ root-separation phase maps. |
| **Verification** | `tests/` | Exact integer ground-truth generator (56/56 checks across $n \in \{2,\dots,30\}$), topological braiding tests ($\text{EP}_2$ 2-cycle & $\text{EP}_3$ 3-cycle), and exact $\text{EP}_2$/$\text{EP}_3$ validation. |

## Prerequisites
- **C++:** MinGW-w64 `g++` (GCC 14+, C++17) + [Eigen 3.4.0](https://eigen.tuxfamily.org/) headers in `cpp_core/eigen/`
- **Python:** Python 3.14+ with `numpy`, `scipy`, `matplotlib`, `mpmath`
- **Java:** JDK 17+ (`javac`, `java`; zero external JARs)

## Build & Run (Windows PowerShell)

1. **Compile the C++ shared library:**
   ```powershell
   g++ -O3 -Wall -Wextra -shared -std=c++17 -I./cpp_core/eigen cpp_core/ep_engine.cpp -static-libgcc -static-libstdc++ -o py_bridge/ep_engine.dll


## Interactive UI Screenshots
![Exact EP3 manifold at K = -7](docs/assets/ep3_manifold.png)
![n=3 complex-K locus at K = 0.55 + 0.55i](docs/assets/n3_complex_k.png)

## Key Quantitative Results (`v1.0-release`)

| Result | Configuration | Value |
| :--- | :--- | :--- |
| Kaggle complex-K phase map sweep | `2001×2001` grid (`4,004,001` points in `96.23 s`) | Global min root spacing `2.723e-05` at `K = -7.000000 + 0.000000i` (matching $\epsilon_{\text{mach}}^{1/3}$) |

## Publication Figures

![Complex-K Root Separation Phase Map Around EP3](outputs/ep3_phase_map.png)
