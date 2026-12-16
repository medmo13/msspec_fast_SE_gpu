# Verification & Benchmarks

## Multi-Material Accuracy Matrix

Verified against standard Fortran `PHAGEN` across `1s` (`MgO`), `2p` (`Si`, `Cu` at `55`, `297`, and `1200 eV`, `TiO2`), `3d` (`Ag`), `4f` (`W` non-relativistic, scalar-relativistic, and spin--orbit), 1D `theta`/`phi`/`energy` scans, `XAS`, `LEED`, and six 647-direction stereographic hemispheres:

- **`mixed/auto`**: Pendry $R_P \in [1.70\times 10^{-11}, 2.16\times 10^{-10}]$ on 1D scans (`1.60e-11`--`3.08e-11` on 2D stereograms) and `tl_l2 < 1e-5`.
- **`single/gpu`**: Pendry $R_P \in [3.35\times 10^{-11}, 5.52\times 10^{-9}]$ (`<= 1.67e-10` on 2D stereographic hemispheres).

## Reproducibility Suite

```bash
./install.sh --test
python tests/test_expansion_api.py
python tests/test_gpu_parity.py
python tests/test_sparse_rcut.py
python tests/validate_phagen_materials_and_plots.py
python tests/bench_phagen_precision_hybrid.py
```
