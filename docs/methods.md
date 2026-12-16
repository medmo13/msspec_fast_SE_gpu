# Mathematical Formulation

## Factorised Rehr--Albers Edge Recursion

In the separable Rehr--Albers propagator representation with truncation order $N_{\mathrm{RA}} \in [1, 8]$ and $N_K = (\ell_{\max} + 1)^2$ angular channels, three-atom scattering vertices are expressed along directed bonds through a fixed reference direction $\hat{\mathbf{u}}$:

$$
\mathbf{F}(i, j, l) = \mathbf{B}(j \to l)\,\mathbf{D}(j)\,\mathbf{A}(i \to j)
$$

Regrouping partial waves by their terminal bond $(j \to l)$ collapses the exponential $(N-1)^n$ path sum into an order-by-order recurrence of complexity $O(N^2 N_K N_\lambda)$ per scattering order (and $O(N Z N_K N_\lambda)$ with sparse neighbor cutoffs). In ordered crystals, unique displacement vectors repeat linearly with $N$, allowing $\mathbf{A}$ and $\mathbf{B}$ factors to be computed and stored once per distinct bond.

## Unfiltered Series Renormalisation

Supported linear series renormalisation modes (`G_n`, `Sigma_n`, `Z_n`, `Pi_1`) operate directly on unfiltered per-order detector amplitudes inside `EDGEDP_RUN_F`.

## Multi-Precision `PHAGEN` Pipeline

- **`'double'`**: Full IEEE FP64 `MOLPOT`, `VXC`, `VREL`, and continuum Numerov integration.
- **`'mixed'`**: Preserves FP64 continuum Numerov integration and spherical Bessel/Hankel matching while accelerating adaptive `VXC` intermediates in FP32 (`tl_l2 < 1e-5`, Pendry $R_P \sim 10^{-11}$).
- **`'single'`**: Cancellation-free same-cell FP32 `MOLPOT` paired with exponent-rescaled ($2^{\pm 64}$) Summed First-Difference Numerov integration for throughput-oriented GPU runs.
