# Solver Selection & Configuration

## Python `algorithm=` Options

| `algorithm` | Description | Scaling |
|---|---|---|
| `'expansion'` / `'expansion_factorised'` | Factorised edge recursion (auto GPU $\to$ CPU) | $O(n N^2 K)$ |
| `'expansion_factorised_cpu'` / `'expansion_factorised_gpu'` | Explicit CPU or GPU full-cluster factorised recursion | $O(n N^2 K)$ |
| `'expansion_factorised_sparse'` | Neighbor-cutoff factorised recursion (`bond_cutoff`, default `10.0` Å) | $O(n N Z K)$ |
| `'expansion_unfactorised_cpu'` | Triple-table edge recursion | $O(n N^3)$ |
| `'expansion_enumeration'` | Path-by-path enumeration reference | $O(N^n)$ |
| `'inversion'`, `'inversion_cpu'`, `'inversion_gpu'` | Dense LU matrix inversion | $O(N^3 K^3)$ |

## Precision & Hybrid Scheduling

```python
from msspec.calculator import MSSPEC

calc = MSSPEC(
    spectroscopy="PED",
    algorithm="expansion_factorised_sparse",
    bond_cutoff=12.0,
    gpu_memory_limit_mb=4096,
    phagen_backend="hybrid",      # 'auto', 'cpu', 'gpu', or 'hybrid'
    phagen_precision="mixed",     # 'double', 'mixed', or 'single'
    nthreads=8,
    folder="./calc/Cu",
)
```

## Environment Overrides

- `MSSPEC_EDGEDP_RCUT=<Å>`: Sparse bond cutoff (`<= 0` keeps full all-pairs)
- `MSSPEC_EDGEDP_MAXGB=<GB>` / `MSSPEC_EDGEDP_GPU_MAXGB=<GB>`: Host and GPU memory caps
- `MSSPEC_EDGEDP_STREAM=1`: On-the-fly slab reconstruction without factor caching
- `MSSPEC_EDGEDP_ORDER_AMP=/path/to/out.oamp`: Write unfiltered per-order complex amplitudes ($k=0\dots n$)
- `MSSPEC_PHAGEN_PRECISION=double|mixed|single`, `MSSPEC_PHAGEN_GPU=0|1|2`, `MSSPEC_REUSE_PHAGEN=0|1`
