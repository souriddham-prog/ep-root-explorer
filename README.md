# EP Root-Locus Explorer & Perturbation Analyzer

Algebraic, numerical, and topological analysis of generalized feedback polynomials:
`prod(a_i - x) = K * (sum(a_i) - x)`

## Stack
- **C++17 Core (cpp_core/):** Complex Companion (Eigen) + Factored Aberth-Ehrlich, compiled to a C-ABI shared library (ep_engine.dll / .so).
- **Python Bridge (py_bridge/):** ctypes wrapper, persistent JSON daemon, 100-digit mpmath verifier, and Matplotlib exporters.
- **Java 17 Swing UI (java_ui/):** Zero-jar 60 FPS complex-plane root-locus viewer.
- **Kaggle Batch (kaggle_batch/):** OpenMP Linux offload for high-resolution phase maps.
