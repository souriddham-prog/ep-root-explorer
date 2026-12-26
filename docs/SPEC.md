# **Project Specification: Exceptional Point (EP) Root-Locus Explorer & Perturbation Analyzer (v2.0)**

## **1\. Executive Summary & Architectural Decisions**

This project investigates the algebraic, numerical, and physical behavior of generalized feedback polynomials of the form:

$$
\prod_{i=1}^{n}(a_i-x)
= K\left(\sum_{i=1}^{n}a_i-x\right)
\iff
P(x;K)=\prod_{i=1}^{n}(x-a_i)+(-1)^nK(x-S)=0,
\quad S=\sum_{i=1}^{n}a_i
$$

It tracks how real baseline modes (${a}_{i}$) collide at critical coupling thresholds ${K}_{EP}$ (**Exceptional Points**) across both positive, negative, and complex coupling $K\in C$, testing square-root (${\varepsilon }^{1/2}$) and cube-root (${\varepsilon }^{1/3}$) perturbation scaling laws alongside topological eigenvalue braiding.

### **Core Environment & Design Choices (Finalized)**

> 1. **Storage & Workspace Discipline (D: Drive Isolation):**  
   * Initialize the repository, Python virtual environment (.venv), Eigen headers, and build artifacts directly on D: (e.g., D:\\Projects\\ep-root-explorer) to preserve free space on C:.  
   * Set PIP\_CACHE\_DIR=D:\\pip\_cache (or pass \--no-cache-dir) when installing Python packages.  
> 2. **GUI Framework — Zero-Jar Java Swing (JDK 17):**  
   * **Decision:** Use **Java Swing** (javax.swing \+ java.awt.Graphics2D) with zero external JAR dependencies.  
   * **Rationale:** Ships inside Temurin JDK 17, runs in under 250 MB RAM, and renders 60 FPS complex-plane trajectories via double-buffered JPanel.  
   * **IPC & Responsiveness:** Because JDK 17 has no built-in JSON parser, BridgeClient.java includes a lightweight (\~70-line) purpose-built parser for the fixed response schema and uses **single-slot event coalescing** (overwriting any pending slider state while a SwingWorker call is in flight) to prevent cursor lag during rapid slider drags.  
> 3. **Native Core & Build Strategy — C-ABI Shared Library (extern "C") \+ Python ctypes:**  
   * **Decision:** Compile C++17 code directly into a flat C-ABI shared library (ep\_engine.dll on Windows via MinGW-w64 GCC 14.2.0; ep\_engine.so on Kaggle Linux) and load it from Python 3.14.5 via standard-library ctypes.  
   * **Rationale:** Eliminates pybind11 / MSVC python314.dll ABI conflicts, requires zero Python header dependencies, compiles in \~2 seconds with a single g++ command, and keeps the local Windows and Kaggle Linux wrappers identical.  
   * **Complex-Native Engine:** Build the solver with complex scalars (std::complex\<double\>, Eigen::ComplexEigenSolver\<Eigen::MatrixXcd\>) from Milestone 1 so real sweeps ($K\in R$) and complex braiding loops ($K\in C$) use the exact same code path.  
> 4. **Compute Offloading — Hybrid Local \+ Offline Kaggle:**  
   * *Local PC (Real-Time Interactive):* Solving $n\leq 15$ systems takes \~5 microseconds and under 1 KB of working memory in C++.  
   * *Kaggle Free Tier (Heavy Batch Runs):* Push $2000\times 2000$ phase maps and 100-digit mpmath sweeps to a standalone Kaggle CPU notebook (4 cores, 30 GB RAM, OpenMP), export compact .npz/.csv/.png summaries, and load them locally into the Swing viewer.

## ---

**2\. Mathematical Foundations & Ground-Truth Generators**

### **2.1 Exact Integer Solution Generator ($K=1$ Unit Test Suite)**

Setting ${u}_{i}={a}_{i}-x$ yields $\prod\limits_{i=1}^{n}{u}_{i}=\sum\limits_{i=1}^{n}{u}_{i}+(n-1)x$, giving:

$$x=\frac{\prod\limits_{i=1}^{n}{u}_{i}-\sum\limits_{i=1}^{n}{u}_{i}}{n-1},{a}_{i}=x+{u}_{i}$$

Choose integer tuples \$(u\_1, \\dots, u\_n)\$ satisfying \$(n \- 1\) \\mid (\\prod u\_i \- \\sum u\_i)\$ to generate exact integer parameters \$(a\_1, \\dots, a\_n)\$ and an exact integer root $x$ across $n\in [2,30]$.

### **2.2 Dual Solver Architecture (Avoiding Wilkinson Blowup)**

> 1. **Monomial Companion Matrix (Eigen::ComplexEigenSolver\<Eigen::MatrixXcd\>):**  
   * Primary solver for $n\leq 15$ and baseline for RQ4 conditioning benchmarks.  
> 2. **Factored-Form Aberth-Ehrlich Solver:**  
   * Evaluates $P(x;K)=\prod\limits_{i=1}^{n}(x-{a}_{i})+(-1{)}^{n}K(x-S)$ and $P'(x;K)$ directly in factored form via prefix/suffix products—never expanding monomials.  
   * Converges cubically to machine precision for complex $K$ and scales cleanly to $n=30$ without overflow or catastrophic cancellation.

### **2.3 Exact $E{P}_{2}$ Breakaway Equation & $E{P}_{3}$ Manifold**

> * $E{P}_{2}$ **Breakaway Polynomial (Full 15-Digit Precision):**  
>   Isolating $K(x)=(-1{)}^{n+1}\frac{f(x)}{x-S}$ with $f(x)=\prod\limits_{i=1}^{n}(x-{a}_{i})$, collisions occur where $K'(x)=0$:

> $$B(x)=f'(x)(x-S)-f(x)=0$$

> *   
>   Because roots of $B(x)=0$ are **simple** at an $E{P}_{2}$, solving $B(x)=0$ directly recovers ${x}_{EP}$ and ${K}_{EP}=K({x}_{EP})$ to full $\sim 1{0}^{-15}$ precision—bypassing the $\sim 1{0}^{-8}$ precision floor of minimizing eigenvalue spacing $g(K)\propto \sqrt{|K-{K}_{EP}|}$.  
> * $E{P}_{3}$ **Analytical Manifold ($n=3$):**  
>   Let $\bar{a}=S/3$ and ${b}_{i}={a}_{i}-\bar{a}$. All three roots coalesce at ${x}_{E{P}_{3}}=\bar{a}$ if and only if:

> $${K}_{E{P}_{3}}=-\frac{1}{2}({b}_{1}^{2}+{b}_{2}^{2}+{b}_{3}^{2})<0and\bar{a}=-\frac{{b}_{1}{b}_{2}{b}_{3}}{{b}_{1}^{2}+{b}_{2}^{2}+{b}_{3}^{2}}$$

> *   
  * **Sign Requirement:** For any non-trivial real $E{P}_{3}$, ${K}_{E{P}_{3}}$ is **strictly negative** and the poles must have **mixed signs** (${a}_{1}<0<{a}_{3}$).  
  * **1D Closed-Form Slice (fixing ${a}_{1},{a}_{3}$):** With $m=\frac{{a}_{1}+{a}_{3}}{2}$, $h=\frac{{a}_{3}-{a}_{1}}{2}$, and $u={a}_{2}-m$, the unique real root of $4{u}^{3}+9m{u}^{2}+27m{h}^{2}=0$ gives the exact ${a}_{2}=m+u$ on the $E{P}_{3}$ manifold.  
  * **Exact $E{P}_{3}$ Ground-Truth Preset:** $a=\left({-\frac{17}{7},-\frac{10}{7},\frac{18}{7}}\right)$, ${K}_{E{P}_{3}}=-7$, triple root at $x=-\frac{3}{7}$.

## ---

**3\. System Architecture & Directory Structure**

`D:\Projects\ep-root-explorer\`  
`├── .vscode/`  
`│   └── tasks.json               # One-click MinGW g++ DLL build & javac compile tasks`  
`├── cpp_core/                    # C++17 + Eigen (Header-Only) + C-ABI Export`  
`│   ├── eigen/                   # Header-only Eigen 3.4+`  
`│   ├── solver.hpp               # Complex Companion + Factored Aberth-Ehrlich + Hungarian + B(x)=0`  
`│   └── ep_engine.cpp            # extern "C" C-ABI exports (compiled to .dll / .so)`  
`├── py_bridge/                   # Python 3.14.5 Scientific Middleware`  
`│   ├── engine_wrapper.py        # ctypes bindings for ep_engine.dll / ep_engine.so`  
`│   ├── bridge_daemon.py         # Persistent stdin/stdout JSON loop talking to Java`  
`│   ├── precision_verifier.py    # Arbitrary-precision (mpmath) verification near EP2 / EP3`  
`│   ├── ground_truth_gen.py      # Exact integer solution generator (K = 1) & unit tests`  
`│   └── plotter.py               # Matplotlib log-log scaling & phase boundary exporter`  
`├── java_ui/                     # Lightweight JDK 17 Swing Frontend (Zero external JARs)`  
`│   └── src/app/`  
`│       ├── MainFrame.java       # Mixed-sign a_i sliders, signed K slider, presets, tabs`  
`│       ├── ComplexPlanePanel.java # 60 FPS Graphics2D locus, poles, zero S, EP markers`  
`│       └── BridgeClient.java    # Persistent ProcessBuilder + event coalescing + mini JSON parser`  
`└── kaggle_batch/                # Standalone Cloud Offload Scripts (Linux g++ on Kaggle)`  
    `└── heavy_grid_sweep.ipynb   # Compiles cpp_core to .so with -fopenmp, runs 4M-point phase map`

### **Inter-Process Communication (IPC) Protocol**

> * **Mechanism:** Java ProcessBuilder launches python \-u py\_bridge/bridge\_daemon.py once on boot with open stdin/stdout pipes.  
> * **Request Format (Single-line JSON, Java to Python):**  
  * Signed Real Sweep: {"cmd": "sweep", "a": \[-2.42857, \-1.42857, 2.57143\], "k\_min": \-10.0, "k\_max": 10.0, "steps": 400}  
  * Single Complex Solve: {"cmd": "solve", "a": \[12.0, 13.0, 15.0\], "k\_re": 0.077, "k\_im": 0.0}  
  * Exact EP Finder: {"cmd": "find\_ep", "a": \[12.0, 13.0, 15.0\]}  
  * Complex Braiding Loop: {"cmd": "braid", "a": \[-2.42857, \-1.42857, 2.57143\], "k\_re": \-7.0, "k\_im": 0.0, "radius": 0.5, "turns": 3, "steps": 600}  
  * Perturbation Scaling: {"cmd": "perturb", "a": \[-2.42857, \-1.42857, 2.57143\], "k\_ep": \-7.0, "eps\_exp\_min": \-12, "eps\_exp\_max": \-2}  
> * **Response Format (Single-line JSON, Python to Java):**  
  * {"status": "ok", "trajectories": \[\[\[re, im\], ...\]\], "ep\_points": \[{"k": 0.0774, "re": 13.92, "im": 0.0, "order": 2}\]}

## ---

**4\. MinGW g++ Build Setup on Windows (Low-RAM, D: Drive)**

> 1. **Create Virtual Environment & Install Packages on D::**  
>    `python -m venv D:\Projects\ep-root-explorer\.venv`  
>    `D:\Projects\ep-root-explorer\.venv\Scripts\Activate.ps1`  
>    `$env:PIP_CACHE_DIR = "D:\pip_cache"`  
>    `pip install numpy scipy matplotlib mpmath`  
> 2. **Place Header-Only Eigen:**  
   * Extract the Eigen directory to cpp\_core/eigen/Eigen/.  
> 3. **Compile ep\_engine.dll Directly with MinGW-w64 g++:**  
>    `g++ -O3 -Wall -shared -std=c++17 -I./cpp_core/eigen ^`  
>        `cpp_core/ep_engine.cpp ^`  
>        `-static-libgcc -static-libstdc++ ^`  
>        `-o py_bridge/ep_engine.dll`  
>    *(Static linking of libgcc/libstdc++ ensures Python ctypes.CDLL loads ep\_engine.dll cleanly without MinGW runtime DLL path errors. On Kaggle Linux, swap \-o py\_bridge/ep\_engine.so and add \-fPIC \-fopenmp.)*

## ---

**5\. Phased Implementation Roadmap**

### **Milestone 1: Ground-Truth Generator & Complex-Native C++ Core** ✅ COMPLETE

> * **Delivered files:** `py_bridge/ground_truth_gen.py`, `cpp_core/solver.hpp`, `cpp_core/ep_engine.cpp`, `py_bridge/engine_wrapper.py`
> * **Tasks:**  
  1. Implement ground\_truth\_gen.py to generate 25+ exact integer solutions across $n\in \{2,3,4,5,8,15,25,30\}$ at $K=1$.  
  2. Implement cpp\_core/solver.hpp with both **Complex Companion Matrix** (Eigen::ComplexEigenSolver\<Eigen::MatrixXcd\>) and **Factored Aberth-Ehrlich** solvers accepting complex $K={K}_{re}+i{K}_{im}$.  
  3. Expose solve\_single via extern "C" in ep\_engine.cpp, wrap in engine\_wrapper.py (ctypes), and assert error less than $1{0}^{-12}$ against the integer test suite.  
> * **Deliverable:** Compiled ep\_engine.dll passing all unit tests on both solvers.

### **Milestone 2: Trajectory Continuity Tracker (Bipartite Root Matching)** ✅ COMPLETE

> * **Delivered files:** `cpp_core/solver.hpp` (Hungarian O(n^3) matching + Aberth-Ehrlich warm start), `cpp_core/ep_engine.cpp` (`ep_sweep_locus`, `ep_sweep_loop` exports)
> * **Tasks:**  
  1. Implement minimum-cost root assignment between consecutive steps (greedy nearest-neighbor with $O({n}^{3})$ Hungarian algorithm fallback whenever min spacing is less than $1{0}^{-3}$).  
  2. Expose sweep\_locus(a, k\_min, k\_max, steps) (supporting negative-to-positive $K$) and sweep\_loop(a, k\_center\_re, k\_center\_im, radius, turns, steps) (for complex braiding).  
> * **Deliverable:** Smooth, non-flickering root trajectories verified on $a=[12,13,15]$ (capturing both positive\-$K$ $E{P}_{2}$s and the negative\-$K$ $E{P}_{2}$) and the exact $E{P}_{3}$ preset.

### **Milestone 3: Precision $E{P}_{2}$ & $E{P}_{3}$ Hunter** ✅ COMPLETE

> * **Delivered files:** `cpp_core/ep_hunter.hpp` (`find_ep2_exact`, `find_ep3_analytic`), `cpp_core/ep_engine.cpp` (`ep_find_ep2_exact`, `ep_find_ep3_analytic` exports)
> * **Tasks:**  
  1. **$E{P}_{2}$ Exact Solver:** Implement a root-finder for the breakaway polynomial $B(x)=f'(x)(x-S)-f(x)=0$ in solver.hpp to compute all real and complex $E{P}_{2}$ coordinates $({x}_{EP},{K}_{EP})$ to $1{0}^{-14}$ precision.  
  2. **Valley Cross-Validation:** Implement coarse-scan bracketing \+ Golden-Section search on $g(K)=\min\limits_{i\ne j}|{x}_{i}(K)-{x}_{j}(K)|$ to verify each real $E{P}_{2}$ and empirically measure the $g(K)$ precision floor.  
  3. $E{P}_{3}$ **Tuner ($n=3$):** Implement both the exact analytical cubic solver ($4{u}^{3}+9m{u}^{2}+27m{h}^{2}=0$) and a 2D Nelder-Mead simplex tuner over $({a}_{2},K)$ (searching $K<0$ with mixed-sign ${a}_{1}<0<{a}_{3}$) to lock onto $E{P}_{3}$ and compare accuracy.  
> * **Deliverable:** CLI verification report matching analytical $E{P}_{2}$ and $E{P}_{3}$ coordinates to full double precision.

### **Milestone 4: Persistent Pipe & Zero-Jar Java Swing GUI** ✅ COMPLETE

> * **Delivered files:** `py_bridge/bridge_daemon.py` (stdin/stdout JSON loop), `java_ui/src/app/BridgeClient.java` (ProcessBuilder + mini JSON parser + event coalescing), `java_ui/src/app/MainFrame.java`, `java_ui/src/app/ComplexPlanePanel.java`
> * **Tasks:**  
  1. Build py\_bridge/bridge\_daemon.py handling line-delimited JSON commands over stdin/stdout.  
  2. Build BridgeClient.java with persistent ProcessBuilder, SwingWorker background I/O, single-slot slider event coalescing, and a lightweight built-in JSON parser (zero external JARs).  
  3. Build MainFrame.java & ComplexPlanePanel.java featuring:  
     * **Mixed-sign pole sliders** (${a}_{i}\in [-20,20]$) and **symmetric coupling slider** ($K\in [-10,10]$ with optional log/wide range toggle for large break-in $K$).  
     * One-click presets: All-Positive \[12, 13, 15\], Exact EP3 \[-17/7, \-10/7, 18/7\], and Zero-Capture Flip.  
     * Rendering of real/imag axes, baseline poles ($\times$), finite zero $S=\sum\limits_{}^{}{a}_{i}$ ($\circ$), full signed\-$K$ root-locus trails, active root markers, and glowing $E{P}_{2}$/$E{P}_{3}$ indicators.  
     * Loader button for exported plotter.py / Kaggle batch CSVs and PNGs.  
> * **Deliverable:** Smooth 60 FPS desktop app running in under 250 MB RAM.

---

## **Implementation Notes (Verified Choices)**

> **1. Unconditional O(n^3) Hungarian matching per step:** Root-to-root assignment between consecutive sweep steps always uses the full Hungarian (Kuhn-Munkres) algorithm on the pairwise-distance cost matrix — no greedy fast path. This guarantees branch continuity even when roots pass extremely close to each other, at the cost of O(n^3) per step.
>
> **2. Warm-started Aberth-Ehrlich with distinctness guards and `(k + 0.37)/n` Cauchy fallback:** The factored-form Aberth-Ehrlich solver is initialized from the previous step's roots (warm start). Iterates that collide (distinctness guard triggered) or diverge are re-seeded using the Cauchy bound `(k + 0.37)/n` scaled to the current root distribution, ensuring recovery without restarting from scratch.
>
> **3. Simple-root screening (`P'(x) != 0`) in `ground_truth_gen.py`:** The exact integer solution generator screens candidate roots by evaluating `P'(x)`; only roots with `|P'(x)| > 0` (simple roots) are accepted, excluding degenerate multiple roots that would corrupt the EP2/EP3 breakaway analysis.
>
> **4. Cardano + 8-step `long double` Newton refinement in `find_ep3_analytic`:** The EP3 slice cubic `4u^3 + 9m u^2 + 27m h^2 = 0` is solved via Cardano's formula, then polished with exactly 8 Newton iterations in `long double` precision to remove Cardano cancellation error before casting back to `double`.

---

### **Milestone 5: Research Experiments & Kaggle Batch Offload**

> * **Tasks:**  
  1. **Perturbation Scaling:** In precision\_verifier.py, perturb ${a}_{1}\leftarrow {a}_{1}+\varepsilon$ ($\varepsilon \in [1{0}^{-12},1{0}^{-2}]$) at $E{P}_{2}$ and $E{P}_{3}$, comparing 64-bit C++ double vs. 100-digit mpmath to extract log-log regression slopes and pinpoint floating-point breakdown.  
  2. **Topological Braiding:** Sweep $K(\theta )={K}_{EP}+r{e}^{i\theta }$ for $\theta \in [0,2\pi ]$, $[0,4\pi ]$, and $[0,6\pi ]$ around $E{P}_{2}$ and $E{P}_{3}$ (choosing $r$ strictly smaller than the distance to the nearest other branch point), recording permutation cycles.  
  3. **Kaggle Heavy Offload (kaggle\_batch/heavy\_grid\_sweep.ipynb):** Compile ep\_engine.cpp with g++ \-O3 \-fPIC \-shared \-fopenmp, compute a $2000\times 2000$ discriminant/phase-boundary map across $({a}_{2},{a}_{3})$ space for $K=\pm 1$ and $K={K}_{E{P}_{3}}$, and export phase\_map.png \+ summary.csv.  
> * **Deliverable:** Final plots, CSV summaries, and empirical verification of all four research questions.

## ---

**6\. Core Research Questions & Acceptance Criteria**

> 1. **Perturbation Amplification (${\varepsilon }^{1/n}$ Scaling):** Verify log-log slope $=0.50\pm 0.01$ at $E{P}_{2}$ and $=0.33\pm 0.01$ at $E{P}_{3}$, and document the exact $\varepsilon$ threshold where 64-bit IEEE-754 double diverges from 100-digit mpmath.  
> 2. **Real-to-Complex Phase Boundary & Signed Pole Capture:** Map the discriminant boundary $\Delta (K)=0$ in $({a}_{1},{a}_{2},{a}_{3})$ space across all four zero-position regimes ($S>{a}_{3}$, ${a}_{2}<S<{a}_{3}$, ${a}_{1}<S<{a}_{2}$, $S<{a}_{1}$), verifying direct pole capture as $K\rightarrow -\infty$ vs. the double\-$E{P}_{2}$ breakaway/break-in loop around $S$ as $K\rightarrow +\infty$ when $S>{a}_{3}$ or $S<{a}_{1}$.  
> 3. **Non-Hermitian Topological Braiding:** Demonstrate 2-cycle state-swapping (${x}_{1}\leftrightarrow {x}_{2}$) after a $2\pi$ loop (and identity after $4\pi$) around $E{P}_{2}$, and cyclic 3-braiding (${x}_{1}\rightarrow {x}_{2}\rightarrow {x}_{3}\rightarrow {x}_{1}$) after a $2\pi$ loop (identity after $6\pi$) around $E{P}_{3}$.  
> 4. **Numerical Conditioning Limits (\$n \= 3 \\dots 30\$):** Benchmark max root error of **Expanded Monomial Companion** vs. **Factored Aberth-Ehrlich** as degree $n$ scales from $3$ to $30$ using the exact integer generator, identifying the exact $n$ where monomial expansion loses accuracy.