<p align="center">
  <img src="docs/assets/msspec_fast_SE_gpu_banner.svg" alt="MSSPEC FAST SE GPU" width="100%"/>
</p>

<p align="center">
[![Documentation](https://img.shields.io/badge/Docs-MkDocs_Material-indigo?logo=materialformkdocs)](https://medmo13.github.io/msspec_fast_SE_gpu/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25308817.svg)](https://doi.org/10.5281/zenodo.25308817)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![CUDA](https://img.shields.io/badge/CUDA-GPU_Accelerated-76B900?logo=nvidia)](docs/methods.md)
[![Fortran / C++ / Python](https://img.shields.io/badge/Stack-Python%20%7C%20C%2B%2B%20%7C%20Fortran%20%7C%20CUDA-teal)](docs/installation.md)
</p>

<p align="center"><strong>[Documentation Site](https://medmo13.github.io/msspec_fast_SE_gpu/) · [GitHub Wiki](https://github.com/medmo13/msspec_fast_SE_gpu/wiki) · [Installation](#installation) · [Quickstart](#quickstart) · [Verification](#verification) · [Citation](#citation)</strong></p>

---

## Overview

`msspec_fast_SE_gpu` provides a factorised Rehr--Albers edge-recursion solver (`algorithm='expansion'`) paired with an OpenMP/CUDA C++ scattering-potential and phase-shift engine (`PHAGEN`) inside `MsSpec` for photoelectron diffraction (`PED`), X-ray absorption (`XAS`), and low-energy electron diffraction (`LEED`).

Regrouping scattering paths by their terminal directed bond in the separable Rehr--Albers representation lowers the combinatorial path sum $(N-1)^n$ to an order-by-order edge recursion. Factorising the three-atom scattering vertex $\mathbf{F}(i,j,l) = \mathbf{B}(j\to l)\mathbf{D}(j)\mathbf{A}(i\to j)$ through a fixed reference direction eliminates the $O(N^3 N_\lambda^2)$ triple table and reduces per-order work to $O(N^2 N_K N_\lambda)$, or $O(N Z N_K N_\lambda)$ under sparse spatial bond cutoffs, with bond factors deduplicated across repeating crystalline vectors.

## Key Capabilities

| Component | Physical & Numerical Features |
|---|---|
| **Factorised Edge-DP (`SPEC`)** | Full-cluster $O(n N^2 K)$ and sparse $O(n N Z K)$ CPU/GPU solvers, high-order support ($n \le 99$), rigid and Debye--Waller `averaged_tl` modes, and linear series renormalisation (`G_n`, `Sigma_n`, `Z_n`, `Pi_1`) |
| **Accelerated `PHAGEN`** | OpenMP/AVX2 C++17 and CUDA (`MOLPOT`, `VXC`, `VREL`, log-linear Numerov continuum, `RADIALX`), structural prototype deduplication, and 3D cell-list Mattheiss integration up to `10,000+` atoms |
| **Precision Control (`phagen_precision`)** | Selectable `'double'` (IEEE FP64), `'mixed'` (default `< 1e-5` parity, Pendry $R_P \sim 10^{-11}$), and rescaled end-to-end FP32 `'single'` pipelines |
| **CPU+GPU `'hybrid'` & `'auto'` Dispatch** | Lock-free two-ended dynamic work stealing across OpenMP threads and CUDA streams (`backend='hybrid'`), plus automatic hardware-aware backend selection (`backend='auto'`) |
| **Telemetry & Caching** | SHA-256 input/output manifest cache (`phagen_cache.py`) and detailed timing, prototype, and memory metrics via `calc.resources` |

## Installation

```bash
# OpenMP C++ / Fortran build and Cu(001) verification
./install.sh --test

# Include CUDA GPU kernels for PHAGEN and factorised EDGEDP
./install.sh --cuda --test

# Optional pip installation into the active Python environment
PYTHON=/path/to/python ./install.sh --cuda --pip --test
```

Without `--pip`, export the source tree on `PYTHONPATH`:

```bash
export PYTHONPATH="$(pwd)/code/src:${PYTHONPATH:-}"
```

## Quickstart

```python
from msspec.calculator import MSSPEC

# Factorised series expansion with automatic GPU -> CPU dispatch
calc = MSSPEC(
    spectroscopy="PED",
    algorithm="expansion_factorised",          # or 'expansion_factorised_sparse'
    phagen_backend="auto",                      # 'auto', 'cpu', 'gpu', or 'hybrid'
    phagen_precision="mixed",                   # 'double', 'mixed', or 'single'
    nthreads=8,
    folder="./calc/Cu",
)
```

Inspect the active solver variant, device placement, prototype count, and memory usage in `calc.resources` after running `get_tmatrix()` or `get_theta_scan(...)`.

## Verification

```bash
# Multi-material (1s, 2p, 3d, 4f, NR/SR/SO, XAS, LEED) & stereographic validation
python tests/validate_phagen_materials_and_plots.py

# 3x3 precision x backend timing and accuracy matrix
python tests/bench_phagen_precision_hybrid.py

# Sparse cutoff and GPU parity checks
python tests/test_expansion_api.py
python tests/test_gpu_parity.py
python tests/test_sparse_rcut.py
```

## Documentation

- **[Documentation Site](https://medmo13.github.io/msspec_fast_SE_gpu/)** — Mathematical derivations, precision benchmarks, solver flags, and build guides
- **[GitHub Wiki](https://github.com/medmo13/msspec_fast_SE_gpu/wiki)** — Quick-reference topic pages
- **[Contributing Guide](CONTRIBUTING.md)** — Guidelines for pull requests and regression checks

## Citation

```bibtex
@software{benaissa_msspec_fast_se_gpu,
  author  = {Benaissa, Mohammed},
  title   = {{MsSpec Fast GPU}: Exact Factorised Edge-DP Photoelectron Diffraction and CPU/GPU PHAGEN Potential/T-Matrix Solver},
  doi     = {10.5281/zenodo.25308817},
  url     = {https://github.com/medmo13/msspec_fast_SE_gpu},
  license = {GPL-3.0-or-later}
}
```

## License

Distributed under the **GNU General Public License v3.0 or later** (`GPL-3.0-or-later`). See [LICENSE](LICENSE).
