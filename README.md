# Inverse Ising Recovery Under Quantum Noise (C++17 / Eigen)

[![C++](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)](https://isocpp.org/)
[![Eigen](https://img.shields.io/badge/Linear%20Algebra-Eigen%203.4-informational)](https://eigen.tuxfamily.org/)
[![Python](https://img.shields.io/badge/Plotting-Matplotlib%20%7C%20Pandas-3776AB?logo=python&logoColor=white)](https://matplotlib.org/)

Inverse-problem prototype in C++17 using header-only `Eigen` that recovers coupling parameters $(J, h)$ of a 2-qubit Ising model from noisy observables under dephasing, comparing matched vs. mismatched noise assumptions.

## Key Results

- **Matched vs. mismatched noise:** Assuming the true dephasing rate (`gamma_assumed = 0.15`) lowers observable MSE relative to ignoring decoherence (`gamma_assumed = 0.00`) across `sigma` in `[0.00, 0.20]`.
- **Zero-noise bias from misspecification:** Even at `sigma = 0.00`, an unmodeled channel shifts the fitted parameters (`J_err = 0.05` vs. `0.01` when matched).
- **Identifiability sensitivity:** Intermediate noise (`sigma = 0.10`) produces a sharp error spike (`|J_hat - J_true|` up to `~0.43` under `gamma_assumed = 0.00`), highlighting flat/degenerate regions of the loss landscape.

## Visual Diagnostics

| Parameter Error & Fit Residual vs. Noise |
| :---: |
| ![Inverse Recovery Scan](results/inverse_recovery_scan.png) |

## Repository Layout

```text
inverse-ising-noise-cpp/
├── include/
│   └── inverse_ising.hpp             # ModelParams, Observables & ExactChain2 API
├── src/
│   ├── inverse_ising.cpp             # Exact 2-qubit thermal/dephased solver & grid fit
│   └── main.cpp                      # Noise sweep CLI & CSV exporter
├── scripts/
│   └── plot_inverse.py               # Parameter error & log-MSE plotting script
└── results/
    ├── inverse_scan.csv              # Sweep metrics across sigma & gamma_assumed
    └── inverse_recovery_scan.png     # 2-panel diagnostics figure
```

## Build & Reproduction

Place the header-only `Eigen/` directory under `third_party/Eigen/` (ignored by Git; verify `third_party/Eigen/Dense` exists).

```powershell
g++ -O3 -std=c++17 -Iinclude -Ithird_party src/main.cpp src/inverse_ising.cpp -o inverse_sim.exe
if ($LASTEXITCODE -eq 0) { .\inverse_sim.exe }
python scripts/plot_inverse.py
```

## Scope & Limitations

- **Small-system scope:** Uses an exact 2-qubit density-matrix solver ($\beta = 1$) and uniform 2D grid search over $(J, h)$ rather than multi-qubit tensor-network tomography or gradient/Bayesian inference.
- **Single-seed noise draws:** Each `(gamma_assumed, sigma)` point uses one RNG realization rather than averaged confidence intervals across ensembles.
