# Installation & Build Modes

## Prerequisites

- Python 3 with `numpy`, `scipy`, and `ase`
- Fortran and C++17 compilers (`gfortran`, `g++`) with OpenMP and BLAS/LAPACK
- Optional: NVIDIA CUDA toolkit (`nvcc`) for GPU `EDGEDP` and GPU/hybrid `PHAGEN`

## Build Commands

=== "CPU (OpenMP + AVX2)"

    ```bash
    ./install.sh --test
    ```

=== "CUDA GPU + Hybrid"

    ```bash
    ./install.sh --cuda --test
    ```

=== "Pip Editable / Custom Python"

    ```bash
    PYTHON=/path/to/python ./install.sh --cuda --pip --test
    ```

Without `--pip`, point Python to the built tree:

```bash
export PYTHONPATH="$(pwd)/code/src:${PYTHONPATH:-}"
```

## Optional Baselines

To materialise serial and parallel path-enumeration baseline trees under `work/trees/`:

```bash
python baselines/make_trees.py
```
