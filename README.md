# Relativistic Physics & Numerical Relativity Stack

A rigorous, long-time-verified environment and codebase for **Special & General Relativity**, **Geodesic Integration**, **3+1 ADM Decomposition**, **Relativistic Stellar Structure (TOV)**, and **Numerical Relativity Toolkits** (`EinsteinPy`, `NRPy+`, `Kuibit`, and optional `Einstein Toolkit`).

## Structure

- `install_relativity_env.sh` — One-go installer for Python GR/NR packages (`einsteinpy`, `nrpy`, `kuibit`, `astropy`, `sympy`), C++20 build & Cactus/NR dependencies (`GSL`, `OpenMPI`, `HDF5`, `FFTW3`, `Eigen3`), and optional Einstein Toolkit (`ET_2026_05`).
- `cpp/` — C++20 relativistic structures:
  - `include/relativity/minkowski.hpp`: 4-vectors ($-,+,+,+$), Lorentz boosts $\Lambda(\vec{\beta})$, and invariant interval checks.
  - `include/relativity/metric_geodesics.hpp`: Schwarzschild & Kerr Boyer-Lindquist metrics, numerical Christoffel symbols $\Gamma^\lambda_{\mu\nu}$, and RK4 geodesic solver preserving $g_{\mu\nu} \dot{x}^\mu \dot{x}^\nu$ and Killing invariants $(E, L_z)$.
  - `include/relativity/adm_bssn.hpp`: 3+1 ADM state container ($\alpha, \beta^i, \gamma_{ij}, K_{ij}$) and Hamiltonian constraint evaluator.
- `relativity/` — Python symbolic & numerical GR basis:
  - `tensors.py`: Exact symbolic Christoffel, Riemann, Ricci, and Einstein tensor $G_{\mu\nu}$ calculator via `SymPy`.
  - `geodesics.py`: Long-time Schwarzschild/Kerr geodesic solver with Killing invariant drift diagnostics.
  - `tov_star.py`: Tolman-Oppenheimer-Volkoff (TOV) relativistic neutron star integrator.

## Quickstart

```bash
chmod +x install_relativity_env.sh
./install_relativity_env.sh --system-deps
```
