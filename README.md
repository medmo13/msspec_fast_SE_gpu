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

Then enable the factorised edge recursion in any standard MsSpec PED script:

```bash
export PYTHONPATH=$PWD/code/src
export MSSPEC_EDGEDP=1
export MSSPEC_EDGEDP_FACT=1
export OMP_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=1
```

Optional controls:
- `MSSPEC_EDGEDP_MAXGB` (default `1.5`): memory budget in GB for storing distinct-bond factors (or the unfactorised triple table); if exceeded, factors are rebuilt per middle atom at each order instead of stored.
- `MSSPEC_EDGEDP_STREAM=1`: force on-the-fly per-atom slab reconstruction without caching bond factors.
- `MSSPEC_EDGEDP_FACT=0` (with `MSSPEC_EDGEDP=1`): select the unfactorised triple-table recursion.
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
