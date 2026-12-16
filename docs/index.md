<p align="center"><img src="assets/msspec_fast_SE_gpu_banner.svg" alt="MsSpec Fast SE GPU" width="100%"/></p>

# MsSpec Fast SE GPU

`msspec_fast_SE_gpu` integrates exact factorised Rehr--Albers edge recursion (`EDGEDP`) with an OpenMP/CUDA C++ `PHAGEN` potential and continuum engine inside `MsSpec` for Photoelectron Diffraction (`PED`), X-ray Absorption (`XAS`), and `LEED`.

## Repository Architecture

| Path | Description |
|---|---|
| `code/src/msspec/spec/fortran/phd_se_noso_nosp_nosym/` | Factorised (`edgedp.f`) and path-regrouped (`pathfast.f`) multiple-scattering recursion modules |
| `code/src/msspec/phagen/fortran/phagen_fast.cpp` | OpenMP/AVX2 C++17 `PHAGEN` potential, self-energy, and continuum integration |
| `code/src/msspec/phagen/fortran/gpu/phagen_gpu.cu` | CUDA kernels and persistent device arena management for `PHAGEN` |
| `code/src/msspec/spec/fortran/renormalization/` | Linear series renormalisation (`G_n`, `Sigma_n`, `Z_n`, `Pi_1`) |
| `examples/`, `benchmarks/`, `tests/` | Reproducible Cu(001) checks, multi-material benchmarks, and parity tests |
