# Building the MsSpec series-expansion module

Requirements: `gfortran` (tested with 15.2.0), `make`, Python 3 with `numpy`, `scipy`, `ase`, and `setuptools` (`code/src/pip.freeze`), plus `meson` and `ninja` when building with `numpy.f2py` on Python >= 3.12 / NumPy >= 2.0 (where `distutils` was removed).

Quick build, optional `pip` install, and verification from the package root:

```bash
PYTHON=/path/to/python ./install.sh --test
PYTHON=/path/to/python ./install.sh --pip --test
```

Or build manually from the `code/` directory, with the target Python on `PATH`:

```bash
make pybinding NO_VENV=1 PYTHON=python
```

To install the compiled package into the target Python environment without network isolation:

```bash
python -m pip install --no-build-isolation --no-deps src
```

Do not pass `-j`: the Fortran sub-builds share a build directory and parallel `make` will race. This compiles `libphagen.so` and the Fortran modules including `src/msspec/spec/fortran/_phd_se_noso_nosp_nosym.so`. The path-search, matrix, and edge-recursion units (`OMP_SRCS` in `src/msspec/spec/fortran/phd_se_noso_nosp_nosym.mk`) are compiled with `-O3 -march=native -ffast-math -fopenmp`; all remaining units use `-O2 -ffast-math`, and `libphagen.so` is compiled serially with `-O2`.

Notes:
- After modifying any Fortran `.f` module file defining `.mod` interfaces (`memalloc/modules.f`, `omp_se_mod.f`, `pathfast.f`, `stage_mod.f`), delete `src/msspec/spec/fortran/build` before running `make pybinding`.
- `edgedp.f` uses `-ffixed-line-length-132` and depends on `PATHFAST_MOD` (`pathfast.f` precedes `edgedp.f` in `phd_se_noso_nosp_nosym.mk`).
- Enable the factorised edge recursion at runtime with `MSSPEC_EDGEDP=1 MSSPEC_EDGEDP_FACT=1`.
- Optional environment controls: `MSSPEC_EDGEDP_MAXGB` (default `1.5`, memory budget in GB above which per-atom slab rebuilds are used) and `MSSPEC_EDGEDP_STREAM=1` (force slab rebuilds without storing bond factors).

## Baseline builds

Run `python baselines/make_trees.py` from the repository root to populate `work/trees/vanilla/src` and `work/trees/parallel/src`, copying `code/src/options.mk` and `code/src/msspec/phagen/fortran`, then build each baseline with `make pybinding NO_VENV=1 PYTHON=python` in `work/trees/vanilla/src` and `work/trees/parallel/src`.
