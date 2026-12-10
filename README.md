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
