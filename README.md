# msspec_fast_SE (`factorised`)

Factorised edge recursion with distinct-bond deduplication for the multiple-scattering series expansion in MsSpec (photoelectron diffraction).

Regrouping paths by their last directed bond in the Rehr--Albers separable representation reduces the $(N-1)^n$ path count to an order-by-order recursion, and factorising each three-atom scattering matrix through a safe fixed reference direction $\hat{\mathbf{u}}$ ($\mathbf{F}(i,j,l)=\mathbf{B}(j\to l)\mathbf{D}(j)\mathbf{A}(i\to j)$) eliminates the $O(N^3 N_\lambda^2)$ triple table and lowers the per-order cost to $O(N^2 N_K N_\lambda)$ with $N_K=(\ell_{\max}+1)^2$. In crystalline clusters, distinct bond vectors repeat linearly with $N$, so the bond factors $\mathbf{A}$ and $\mathbf{B}$ are computed and stored once per distinct bond vector.

## Repository layout

| Path | Contents |
|---|---|
| `install.sh` | Self-contained build, optional `--pip` install, and `--test` verification script |
| `code/` | MsSpec (Python 3 + Fortran) with the factorised and triple-table edge-recursion solver in `code/src/msspec/spec/fortran/phd_se_noso_nosp_nosym/edgedp.f` and path regrouping in `pathfast.f` |
| `baselines/` | Baseline path-by-path trees (`vanilla/src` for serial path enumeration, `parallel/` OpenMP overlay, and `make_trees.py` to materialise `work/trees/{vanilla,parallel}/src`) |
| `examples/` | Reproducible Cu(001) 50-atom test run (`run_example.py`, `compare.py`, `reference/` outputs) comparing enumeration, factorised recursion, and full matrix inversion |

## Usage

Build the Fortran extensions first (see `code/BUILD_SE.md`), or use the portable installer script from the repository/package root:

```bash
./install.sh --test          # builds extensions in code/src and verifies against examples/
./install.sh --pip --test    # also pip-installs msspec (--no-build-isolation --no-deps)
```

To specify a non-default Python interpreter/venv, set `PYTHON=/path/to/python ./install.sh --pip --test`.

Then select any solver directly in Python via unambiguous `algorithm=` names — with **no environment variables required**:

```python
from msspec.calculator import MSSPEC

# Matrix inversion (dense LU):
calc = MSSPEC(spectroscopy='PED', algorithm='inversion',     folder='./calc/Cu')  # auto CPU/GPU
calc = MSSPEC(spectroscopy='PED', algorithm='inversion_cpu', folder='./calc/Cu')  # CPU dense LU
calc = MSSPEC(spectroscopy='PED', algorithm='inversion_gpu', folder='./calc/Cu')  # GPU mixed-precision dense LU

# Series expansion (default = full-cluster factorised with auto GPU -> CPU):
calc = MSSPEC(spectroscopy='PED', algorithm='expansion',                       folder='./calc/Cu')
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_enumeration',           folder='./calc/Cu')  # Original O(N^n) enumeration
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_unfactorised_cpu',      folder='./calc/Cu')  # Old O(n*N^3) triple-table DP
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_factorised_cpu',        folder='./calc/Cu')  # Full-cluster O(n*N^2*K) CPU
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_factorised_gpu',        folder='./calc/Cu')  # Full-cluster O(n*N^2*K) GPU
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_factorised_sparse_cpu', folder='./calc/Cu')  # Sparse O(n*N*Z*K) CPU (default bond_cutoff=10.0 A)
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_factorised_sparse_gpu', folder='./calc/Cu')  # Sparse O(n*N*Z*K) GPU (default bond_cutoff=10.0 A)

# Auto GPU -> CPU dispatch & parameter overrides:
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_factorised',            folder='./calc/Cu')
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_factorised_sparse', bond_cutoff=12.0, gpu_memory_limit_mb=4096, folder='./calc/Cu')
calc = MSSPEC(spectroscopy='PED', algorithm='expansion_factorised_cpu', nthreads=8, folder='./calc/Cu')
```

You can also change `expansion_mode` (`'factorised'`, `'factorised_full'`, `'factorised_sparse'`, `'unfactorised'`, `'enumeration'`) or `bond_cutoff` (Å, or `0`/`None` for full-cluster all-pairs) after construction via `calc.calculation_parameters`, or inspect the chosen solver (`variant`, `backend`, `bond_cutoff`, `algorithm_requested`) via `calc.resources`.

Environment-variable controls remain supported for shell scripts and batch jobs (`export PYTHONPATH=$PWD/code/src`):
- `MSSPEC_EDGEDP=1` / `MSSPEC_EDGEDP_FACT=1`: select factorised edge recursion (`MSSPEC_EDGEDP=0` selects enumeration; `MSSPEC_EDGEDP=1`, `MSSPEC_EDGEDP_FACT=0` selects unfactorised triple-table DP).
- `MSSPEC_EDGEDP_GPU=0|1`: force CPU or request GPU for factorised recursion (when `backend=None`).
- `MSSPEC_EDGEDP_RCUT=<Å>`: sparse neighbor-graph bond distance cutoff for large clusters (`1K–10K+` atoms); `<= 0` keeps exact dense `N × N`.
- `MSSPEC_EDGEDP_GPU_MAXGB=<GB>`: GPU VRAM cap (triggers 2-buffer low-VRAM mode before falling back cleanly to CPU).
- `MSSPEC_EDGEDP_MAXGB` (default `1.5`): host memory budget in GB for storing distinct-bond factors (or the unfactorised triple table); if exceeded, factors are rebuilt per middle atom at each order instead of stored.
- `MSSPEC_EDGEDP_STREAM=1`: force on-the-fly per-atom slab reconstruction without caching bond factors.
- `MSSPEC_EDGEDP_ORDER_AMP=/path/to/out.oamp`: write bare unfiltered per-order complex detector amplitudes ($k = 0 \dots n$) computed in double precision in a single factorised pass (without altering the standard solver output).

### Fast CPU & GPU `PHAGEN`, Precision Modes, and CPU+GPU Co-Execution (`1K–10K+` clusters)

`PHAGEN` scattering potential and continuum phase-shift generation is accelerated via a C++17 OpenMP/AVX2 engine (`code/src/msspec/phagen/fortran/phagen_fast.cpp`, built by default with `./install.sh`) and optional CUDA GPU kernels (`code/src/msspec/phagen/fortran/gpu/phagen_gpu.cu`, built with `./install.sh --cuda`):

- **Backend dispatch & CPU+GPU co-execution**:
  `MSSPEC(..., backend=None|'auto'|'cpu'|'gpu'|'hybrid'|'cpu+gpu', phagen_backend=..., nthreads=..., gpu_memory_limit_mb=...)` selects GPU `PHAGEN` in `'auto'` mode when built with `CUDA=1` (raising `GPUBackendError` for explicit `'gpu'`/`'hybrid'` when unavailable). Setting `phagen_backend='hybrid'` (or `backend='hybrid'` / `'cpu+gpu'`, env `MSSPEC_PHAGEN_GPU=2` or `MSSPEC_PHAGEN_HYBRID=1`) runs **both OpenMP CPU workers and the CUDA GPU concurrently** via two-ended dynamic work-stealing queues across Stage A (`MOLPOT`) and Stage B (`VXC + LLMESH + VREL + CONTINUUM + RADIALX`, queueing across energies for multi-energy scans and across environment blocks for single-energy runs while CPU keeps the absorber `RADIALX` channel). When `backend='hybrid'` is passed to `MSSPEC`, `PHAGEN` runs CPU+GPU hybrid while `SPEC` runs on `'gpu'`.
- **Precision modes (`phagen_precision='double'|'mixed'|'single'`, env `MSSPEC_PHAGEN_PRECISION`)**:
  - `'double'`: full FP64 across `MOLPOT`, `VXC`, `VREL`, and continuum radial integration (exact reference; slower on 1:64 FP64 consumer/laptop GPUs such as `sm_86`).
  - `'mixed'` *(default)*: keeps tiny-N inputs (`Cu50` SE) in FP64, evaluates `ref_vxc` and continuum Numerov in FP64 with adaptive `GAUSS` FP32/FP64 `VXC` elsewhere — preserving `< 1e-5` parity (`tl_err ~ 1e-7`, `cs_err <= 3.05e-6`).
  - `'single'`: bypasses the 1:64 FP64 laptop GPU bottleneck via an end-to-end FP32 pipeline — same-cell cancellation-free FP32 `MOLPOT`, unguarded FP32 `VXC`/`VREL`, and rescaled (`0x1.0p±64`) Summed First-Difference Numerov continuum (`ContCenterPrecompFp32` 8-wide AVX2 on CPU, FP32 CUDA kernels on GPU) — yielding **up to 21.9×** faster multi-energy GPU runs and **7.5×–8.9×** on 10,111-atom 3D disordered clusters with ~`1e-5`–`4e-4` PED `cs_err`.
- **`1K–10K+` ordered & disordered clusters**: bypasses legacy `nat_=4000` / `neq_=48` limits with 3D cell-list 3-zone Mattheiss `MOLPOT`, exact local-environment prototype deduplication, spline/AVX2 `vxc`, `cKDTree`-vectorized `PhagenIO`, and `8`-digit `NAT` / `proto_index` `spec` Fortran formats.
- **Telemetry & cache safety**: `calc.resources` records `phagen_time`, `phagen_backend`, `phagen_native_backend` (`'cpu'|'gpu'|'hybrid'`), `phagen_precision`, `phagen_molpot_gpu_envs`, `phagen_molpot_cpu_envs`, `phagen_continuum_gpu_tasks`, `phagen_continuum_cpu_tasks`, `phagen_prototypes`, and `phagen_cache_reused`. The reuse manifest in `phagen_cache.py` records `phagen_precision` and invalidates mismatched precision runs cleanly.
- **Measured `3 × 3` Precision × Backend Benchmarks** (Intel Core i7-13700H `nthreads=8` + NVIDIA RTX A500 Laptop GPU `sm_86` 1:64 FP64, warm `PHAGEN` time & error vs `'double'` CPU reference; reproducible via `python tests/bench_phagen_precision_hybrid.py`):

| Case (`N` atoms) | `double` CPU / GPU / **Hybrid** (split G) | `mixed` CPU / GPU / **Hybrid** (split G) | `single` CPU / **GPU** / Hybrid | `mixed` `tl_err` / `cs_err` | `single` GPU `tl_err` / `cs_err` |
|---|---|---|---|---|---|
| `Cu50` SE (`N=50`) | `0.023s` / `0.038s` / `0.041s` | `0.037s` / `0.038s` / `0.040s` | `0.014s` / **`0.008s`** / `0.011s` | `0.00e+00` / `0.00e+00` | `3.25e-06` / `1.31e-05` |
| `Cu183` SE (`N=183`) | `0.035s` / `0.083s` / `0.038s` | `0.024s` / `0.025s` / `0.043s` | `0.017s` / **`0.010s`** / `0.014s` | `1.09e-07` / `3.05e-06` | `7.15e-04` / `4.11e-04` |
| `Cu 1,142` SE | `0.107s` / `0.214s` / `0.112s` | `0.059s` / `0.059s` / **`0.049s`** | `0.039s` / **`0.026s`** / `0.030s` | `1.09e-07` / `4.88e-07` | `5.11e-05` / `3.52e-05` |
| `Cu 5,377` SE | `0.494s` / `0.895s` / **`0.420s`** | `0.238s` / `0.232s` / **`0.204s`** | `0.183s` / **`0.134s`** / `0.138s` | `1.09e-07` / — | `3.08e-05` / — |
| `Cu 10,111` ord | `0.931s` / `1.650s` / **`0.797s`** | `0.529s` / `0.452s` / **`0.410s`** | `0.396s` / **`0.300s`** / `0.342s` | `1.09e-07` / `1.02e-06` | `6.87e-05` / `9.15e-06` |
| `Cu 10,111` 3D dis (`σ=0.05 Å`) | `11.793s` / `16.369s` / **`8.163s`** (40/45%) | `4.664s` / `3.701s` / **`3.246s`** (61/56%) | `3.762s` / **`1.327s`** / `1.720s` | `1.08e-07` / — | `7.29e-04` / — |
| `Cu 10,111` `(x,y)` dis (`σ=0.05 Å`) | `9.790s` / `16.199s` / **`8.178s`** (40/46%) | `6.428s` / `3.699s` / **`3.013s`** (53/56%) | `3.485s` / **`1.311s`** / `1.312s` | `1.08e-07` / `1.17e-06` | `3.57e-03` / `4.78e-05` |
| `Cu50` `NE=51` (`5..30 Ry`) | `0.299s` / `0.639s` / `0.376s` | `0.205s` / **`0.201s`** / `0.203s` | `0.083s` / **`0.023s`** / `0.058s` | `1.02e-07` / `5.06e-07` | `2.14e-04` / `4.05e-05` |
| `Cu183` `NE=51` (`5..30 Ry`) | `1.138s` / `1.783s` / **`1.001s`** (23/41%) | `0.467s` / `0.358s` / **`0.264s`** (26/39%) | `0.247s` / **`0.052s`** / `0.082s` | `1.02e-07` / — | `2.28e-04` / — |

- **Optional environment overrides**: `MSSPEC_PHAGEN_FAST=0` (force legacy Fortran `PHAGEN`), `MSSPEC_PHAGEN_GPU=0|1|2`, `MSSPEC_PHAGEN_HYBRID=1`, `MSSPEC_PHAGEN_PRECISION=double|mixed|single`, and `MSSPEC_PHAGEN_GPU_MAXGB=<GB>` (GPU VRAM budget).
- **Smart `'auto'` dispatch (`backend='auto'` / `phagen_backend='auto'`, default)**: Automatically inspects `phagen_precision`, GPU FP64 rate (`1:2` datacenter/workstation vs `1:32`/`1:64` consumer/laptop), `OMP_NUM_THREADS`, prototype count `n_envs`, and continuum work `kxe * n_envs`:
  - `single` precision routes directly to `'gpu'` (when CUDA is available).
  - `mixed` / `double` precision uses `'cpu'` for tiny single-energy runs (`n_envs <= 80` and `kxe * n_envs <= 250`) to avoid GPU launch overhead, then switches automatically to CPU+GPU `'hybrid'` two-ended dynamic work stealing (on `1:32`/`1:64` GPUs with multi-threaded OpenMP) or pure `'gpu'` (on `1:2` FP64 GPUs).
  - When `CUDA=0` or `CUDA_VISIBLE_DEVICES=-1`, Smart `'auto'` cleanly selects OpenMP `'cpu'`, while explicit `phagen_backend='gpu'` or `'hybrid'` raises `GPUBackendError`.
- **Precision & Hybrid Determinism**: `calc.resources` reports `phagen_backend`, `phagen_precision`, `phagen_molpot_{gpu,cpu}_envs`, `phagen_continuum_{gpu,cpu}_tasks`, `phagen_host_rss_mb`, and `phagen_gpu_vram_mb`. Dynamic `hybrid` execution matches single-run `fort.35` and `fort.55` across `nthreads=2, 4, 8` and repeated runs (`0.00e+00` relative difference).

### Multi-Material PHAGEN Validation & Scaling (`benchmarks/`)

Measured on Intel Core i7-13700H (`nthreads=8`) + NVIDIA RTX A500 Laptop GPU (4 GB `sm_86`, 1:64 FP64) via `tests/validate_phagen_materials_and_plots.py`:

- **Cross-material & core-shell accuracy vs Legacy Fortran PHAGEN** (`benchmarks/phagen_validation_summary.md`):
  - **1s, 2p, 3d, 4f core shells & crystal classes** (`MgO Mg/O 1s`, `Si 2p`, `Cu 2p`, `Cu50 3D disordered`, `Ag 3d`, `W 4f NR/SR/SO`, `TiO2 Ti 2p`, `theta_scan`, `phi_scan`, `energy_scan`, `XAS`, `LEED`): `mixed/auto` achieves $R_P \in [1.70\times 10^{-11}, 2.16\times 10^{-10}]$ (`1.60e-11`–`3.08e-11` across all 6 full-hemisphere 647-direction stereographic projections) and `tl_l2 < 1e-5` (exact `7.00e-07` max error on `W 4f NE=26` under non-adaptive `x_alpha_real`), while FP32 `single/gpu` achieves $R_P \in [3.35\times 10^{-11}, 5.52\times 10^{-09}]$ (`<= 1.67e-10` on 2D stereographic maps) including 1200 eV high-KE `true_ke` ($\ell_{\max}\approx 28$).
- **Scaling, Host RSS & GPU Arena VRAM (50 to 10,111 atoms, warm PHAGEN time)**:

| Cluster | Legacy (s / RSS) | `double/cpu` (s / RSS) | `mixed/auto` (`-> bk`, s / RSS / VRAM) | `single/auto` (`-> bk`, s / RSS / VRAM) |
|---|---|---|---|---|
| `Cu N=50` | `0.585s` / `169.9 MB` | `0.045s` / `280.1 MB` | `cpu`, `0.061s` / `280.7 MB` / `0.0 MB` | `gpu`, `0.015s` / `288.0 MB` / `0.4 MB` |
| `Cu N=845` | `21.746s` / `402.2 MB` | `0.090s` / `287.3 MB` | `hybrid`, `0.038s` / `290.5 MB` / `1.6 MB` | `gpu`, `0.020s` / `290.6 MB` / `4.4 MB` |
| `Cu50 NE=51` | `10.835s` / `177.6 MB` | `0.302s` / `295.6 MB` | `hybrid`, `0.127s` / `291.7 MB` / `4.5 MB` | `gpu`, `0.027s` / `290.2 MB` / `12.1 MB` |
| `Cu N=1,142` | — | `0.110s` / `290.2 MB` | `hybrid`, `0.047s` / `293.2 MB` / `2.0 MB` | `gpu`, `0.025s` / `292.7 MB` / `5.4 MB` |
| `Cu N=5,377` | — | `0.489s` / `342.8 MB` | `hybrid`, `0.211s` / `332.0 MB` / `8.5 MB` | `gpu`, `0.134s` / `328.0 MB` / `23.4 MB` |
| `Cu N=10,111 ord` | — | `1.024s` / `400.2 MB` | `hybrid`, `0.806s` / `401.0 MB` / `10.8 MB` | `gpu`, `0.575s` / `395.8 MB` / `41.3 MB` |
| `Cu N=10,111 dis3D` | — | `16.856s` / `1617.9 MB` | `hybrid`, `5.820s` / `1434.3 MB` / `8.9 MB` | `gpu`, `2.641s` / `1389.6 MB` / `454.7 MB` |

Publication figures (`PNG` + `PDF`) live in [`benchmarks/figures/`](benchmarks/figures/): [`fig1_tmatrix_radial_materials.png`](benchmarks/figures/fig1_tmatrix_radial_materials.png), [`fig2_theta_phi_energy_scans.png`](benchmarks/figures/fig2_theta_phi_energy_scans.png), [`fig3_stereographic_gallery.png`](benchmarks/figures/fig3_stereographic_gallery.png), and [`fig4_speed_memory_scaling.png`](benchmarks/figures/fig4_speed_memory_scaling.png).

High-order support and linear series renormalisation:
- Scattering orders $n > 10$ (up to `99`) are supported natively via `calculation_parameters.scattering_order`.
- Unfiltered linear series renormalisation (`renormalization_mode` in `{'G_n', 'Sigma_n', 'Z_n', 'Pi_1'}` with complex `renormalization_omega`) executes natively inside `EDGEDP_RUN_F` using `COEF_RENORM` (`code/src/msspec/spec/fortran/renormalization/renormalization.f`) with legacy indexing bugs resolved and zero forward-cone path filtering.

The edge recursion applies inside `phd_se_noso_nosp_nosym` (PED without spin--orbit coupling, spin polarisation, or cluster point-group symmetry) for Rehr--Albers truncation orders $1 \le N_{\mathrm{RA}} \le 8$, scattering orders $\ge 2$, no path-level filters, and either rigid-lattice $T$-matrices or thermally averaged $T$-matrices (`averaged_tl`). Whenever an unsupported option is requested, MsSpec automatically falls back to path-by-path summation and prints the reason.

## Building baselines

```bash
python baselines/make_trees.py
```

This writes `work/trees/vanilla/src` and `work/trees/parallel/src` sharing the exact phase-shift library and compiler options (`options.mk`) of `code/src`; build each with `make pybinding NO_VENV=1 PYTHON=python` inside its `src/` ancestor makefile directory (`code/BUILD_SE.md`).

## License

GPLv3 (as MsSpec, see `code/license.txt`).
