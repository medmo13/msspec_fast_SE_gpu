# Example: Cu(001) cluster, Cu 2p, polar scan

`run_example.py` runs the same copper cluster (4 planes, 50 atoms, emitter in plane 3, $E_{\mathrm{kin}}=297$\,eV, $\ell_{\max}=12$, Rehr--Albers truncation order 3, scattering order 4) in three ways. `reference/` holds the outputs produced from this code tree.

Build the code first (`../code/BUILD_SE.md`), then run from this directory:

```bash
export PYTHONPATH=$PWD/../code/src
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=1
python run_example.py enumeration out      # series, path by path (MSSPEC_EDGEDP=0)
python run_example.py recursion   out      # factorised edge recursion (MSSPEC_EDGEDP=1, MSSPEC_EDGEDP_FACT=1)
python compare.py out/recursion.csv out/enumeration.csv
```

To compare with full matrix inversion (`inversion` mode), build the vanilla baseline tree with `python ../baselines/make_trees.py` (following `../code/BUILD_SE.md`), put `$PWD/../work/trees/vanilla/src` first on `PYTHONPATH`, and run:

```bash
python run_example.py inversion out
python compare.py out/recursion.csv out/inversion.csv
```

On the `reference/` outputs, `recursion.csv` agrees with `enumeration.csv` to `max|a-b|/peak(b) = 6.54e-06` (`relative L2 = 2.22e-06`), whereas at scattering order `n = 3` (`RA_cutoff = 3`) the rigid-lattice factorised series differs from exact matrix `inversion.csv` by `max|a-b|/peak(b) = 2.34e-01` (`relative L2 = 0.212`).
