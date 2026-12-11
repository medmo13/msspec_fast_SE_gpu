"""Selection and scoped configuration for the PED series-expansion backend."""

from contextlib import contextmanager
import ctypes
import ctypes.util
import os

from msspec.inversion_backend import GPUBackendError, NATIVE_LOCK, gpu_free_bytes

DEFAULT_SPARSE_BOND_CUTOFF = 10.0
VALID_EXPANSION_MODES = (
    'factorised',
    'factorised_full',
    'factorised_sparse',
    'unfactorised',
    'enumeration',
)
_EXPANSION_MODE_ALIASES = {
    'factorized': 'factorised',
    'factorized_full': 'factorised_full',
    'full': 'factorised_full',
    'all_pairs': 'factorised_full',
    'factorized_sparse': 'factorised_sparse',
    'sparse': 'factorised_sparse',
    'unfactorized': 'unfactorised',
    'triple_table': 'unfactorised',
    'edgedp': 'unfactorised',
    'edge_dp': 'unfactorised',
    'path_enumeration': 'enumeration',
}
_EXPANSION_ENV_KEYS = (
    'MSSPEC_EDGEDP',
    'MSSPEC_EDGEDP_FACT',
    'MSSPEC_EDGEDP_GPU',
    'MSSPEC_EDGEDP_RCUT',
    'MSSPEC_EDGEDP_GPU_MAXGB',
)
_GPU_BUILT_CACHE = None

# Each preset maps algorithm name ->
# (base_algorithm, preset_backend, backend_locked, preset_mode, cutoff_policy)
_PED_ALGORITHM_PRESETS = {
    'inversion': ('inversion', None, False, None, 'non_expansion'),
    'inversion_cpu': ('inversion', 'cpu', True, None, 'non_expansion'),
    'inversion_gpu': ('inversion', 'gpu', True, None, 'non_expansion'),
    'correlation': ('correlation', None, False, None, 'non_expansion'),
    'expansion': ('expansion', None, False, None, 'inherit'),
    'expansion_enumeration': ('expansion', 'cpu', False, 'enumeration', 'forbid_cutoff'),
    'expansion_path_enumeration': ('expansion', 'cpu', False, 'enumeration', 'forbid_cutoff'),
    'expansion_enumeration_cpu': ('expansion', 'cpu', True, 'enumeration', 'forbid_cutoff'),
    'expansion_unfactorised': ('expansion', 'cpu', False, 'unfactorised', 'forbid_cutoff'),
    'expansion_unfactorized': ('expansion', 'cpu', False, 'unfactorised', 'forbid_cutoff'),
    'expansion_triple_table': ('expansion', 'cpu', False, 'unfactorised', 'forbid_cutoff'),
    'expansion_unfactorised_cpu': ('expansion', 'cpu', True, 'unfactorised', 'forbid_cutoff'),
    'expansion_unfactorized_cpu': ('expansion', 'cpu', True, 'unfactorised', 'forbid_cutoff'),
    'expansion_triple_table_cpu': ('expansion', 'cpu', True, 'unfactorised', 'forbid_cutoff'),
    'expansion_factorised': ('expansion', 'auto', False, 'factorised_full', 'require_full'),
    'expansion_factorized': ('expansion', 'auto', False, 'factorised_full', 'require_full'),
    'expansion_factorised_cpu': ('expansion', 'cpu', True, 'factorised_full', 'require_full'),
    'expansion_factorized_cpu': ('expansion', 'cpu', True, 'factorised_full', 'require_full'),
    'expansion_factorised_gpu': ('expansion', 'gpu', True, 'factorised_full', 'require_full'),
    'expansion_factorized_gpu': ('expansion', 'gpu', True, 'factorised_full', 'require_full'),
    'expansion_factorised_sparse': ('expansion', 'auto', False, 'factorised', 'require_sparse'),
    'expansion_factorized_sparse': ('expansion', 'auto', False, 'factorised', 'require_sparse'),
    'expansion_factorised_sparse_cpu': ('expansion', 'cpu', True, 'factorised', 'require_sparse'),
    'expansion_factorized_sparse_cpu': ('expansion', 'cpu', True, 'factorised', 'require_sparse'),
    'expansion_factorised_sparse_gpu': ('expansion', 'gpu', True, 'factorised', 'require_sparse'),
    'expansion_factorized_sparse_gpu': ('expansion', 'gpu', True, 'factorised', 'require_sparse'),
}


def normalize_expansion_mode(mode):
    """Return canonical expansion mode name or None, validating input."""
    if mode is None:
        return None
    if not isinstance(mode, str):
        raise ValueError(
            "expansion_mode must be 'factorised', 'factorised_full', "
            "'factorised_sparse', 'unfactorised', 'enumeration' or None"
        )
    key = mode.strip().lower().replace('-', '_')
    key = _EXPANSION_MODE_ALIASES.get(key, key)
    if key not in VALID_EXPANSION_MODES:
        raise ValueError(
            "expansion_mode must be 'factorised', 'factorised_full', "
            "'factorised_sparse', 'unfactorised', 'enumeration' or None"
        )
    return key


def expansion_engine_for_mode(mode):
    """Map user-level expansion_mode onto solver engine name."""
    if mode in ('factorised', 'factorised_full', 'factorised_sparse'):
        return 'factorised'
    return mode


def describe_expansion_variant(exp_mode, selected_backend, eff_rcut):
    """Return canonical human-readable variant identifier for calc.resources."""
    if exp_mode == 'enumeration':
        return 'expansion_enumeration'
    if exp_mode == 'unfactorised':
        return 'expansion_unfactorised_cpu'
    if eff_rcut is not None and eff_rcut > 0.0:
        return f'expansion_factorised_sparse_{selected_backend}'
    return f'expansion_factorised_{selected_backend}'


def _validate_bond_cutoff(bond_cutoff):
    if bond_cutoff is None:
        return None
    if (
        isinstance(bond_cutoff, bool)
        or not isinstance(bond_cutoff, (int, float))
        or bond_cutoff < 0
    ):
        raise ValueError('bond_cutoff must be a non-negative number or None')
    return float(bond_cutoff)


def resolve_ped_algorithm(algorithm, backend=None, expansion_mode=None, bond_cutoff=None):
    """Resolve PED algorithm preset into canonical (algorithm, key, backend, mode, rcut)."""
    if not isinstance(algorithm, str):
        raise ValueError('algorithm must be a string')
    alg_key = algorithm.strip().lower().replace('-', '_')
    if backend is not None:
        if not isinstance(backend, str):
            raise ValueError("backend must be 'cpu', 'gpu', 'auto', or 'hybrid'")
        bkey = backend.strip().lower()
        if bkey in ('hybrid', 'cpu+gpu', 'coexec'):
            backend = 'hybrid'
        elif bkey in ('cpu', 'gpu', 'auto'):
            backend = bkey
        else:
            raise ValueError("backend must be 'cpu', 'gpu', 'auto', or 'hybrid'")
    bond_cutoff = _validate_bond_cutoff(bond_cutoff)
    norm_mode = normalize_expansion_mode(expansion_mode)

    if alg_key not in _PED_ALGORITHM_PRESETS:
        raise ValueError(
            f"Unsupported PED algorithm {algorithm!r}. Use an explicit family prefix: "
            "matrix inversion (dense LU): 'inversion', 'inversion_cpu', 'inversion_gpu'; "
            "series expansion: 'expansion', 'expansion_enumeration', "
            "'expansion_unfactorised_cpu', 'expansion_factorised_cpu', "
            "'expansion_factorised_gpu', 'expansion_factorised_sparse_cpu', "
            "'expansion_factorised_sparse_gpu', 'expansion_factorised', "
            "'expansion_factorised_sparse'; or 'correlation'."
        )

    base_alg, preset_backend, backend_locked, preset_mode, cutoff_policy = (
        _PED_ALGORITHM_PRESETS[alg_key]
    )

    if backend_locked:
        if backend is not None and backend != preset_backend:
            raise ValueError(
                f"algorithm={algorithm!r} selects backend={preset_backend!r} "
                f"and conflicts with backend={backend!r}"
            )
        eff_backend = preset_backend
    elif preset_mode in ('enumeration', 'unfactorised'):
        if backend in ('gpu', 'hybrid'):
            raise ValueError(
                f"backend={backend!r} is not supported with algorithm={algorithm!r}"
            )
        eff_backend = 'cpu'
    elif preset_backend == 'auto':
        eff_backend = 'auto' if backend is None else backend
    else:
        eff_backend = backend

    if cutoff_policy == 'non_expansion':
        if norm_mode is not None or bond_cutoff is not None:
            raise ValueError(
                f"expansion_mode and bond_cutoff are not supported with algorithm={algorithm!r}"
            )
        return base_alg, alg_key, eff_backend, None, None

    if cutoff_policy == 'forbid_cutoff':
        if norm_mode is not None and norm_mode != preset_mode:
            raise ValueError(
                f"algorithm={algorithm!r} requires expansion_mode={preset_mode!r}, "
                f"got {expansion_mode!r}"
            )
        if bond_cutoff is not None and bond_cutoff > 0.0:
            raise ValueError(
                f"bond_cutoff is not supported with algorithm={algorithm!r}"
            )
        return 'expansion', alg_key, eff_backend, preset_mode, 0.0

    if cutoff_policy == 'require_full':
        if norm_mode is not None and norm_mode not in ('factorised', 'factorised_full'):
            raise ValueError(
                f"algorithm={algorithm!r} requires full-cluster factorised mode, "
                f"got expansion_mode={expansion_mode!r}"
            )
        if bond_cutoff is not None and bond_cutoff > 0.0:
            raise ValueError(
                f"algorithm={algorithm!r} uses the full cluster (no cutoff); "
                "use 'expansion_factorised_sparse_cpu' or "
                "'expansion_factorised_sparse_gpu' with bond_cutoff > 0"
            )
        return 'expansion', alg_key, eff_backend, 'factorised_full', 0.0

    if cutoff_policy == 'require_sparse':
        if norm_mode is not None and norm_mode not in ('factorised', 'factorised_sparse'):
            raise ValueError(
                f"algorithm={algorithm!r} requires sparse factorised mode, "
                f"got expansion_mode={expansion_mode!r}"
            )
        if bond_cutoff is not None and bond_cutoff <= 0.0:
            raise ValueError(
                f"algorithm={algorithm!r} requires a positive bond_cutoff in Angstroms"
            )
        return (
            'expansion',
            alg_key,
            eff_backend,
            'factorised',
            bond_cutoff if bond_cutoff is not None else DEFAULT_SPARSE_BOND_CUTOFF,
        )

    # cutoff_policy == 'inherit' (algorithm='expansion')
    if eff_backend in ('gpu', 'hybrid') and norm_mode in ('unfactorised', 'enumeration'):
        raise ValueError(
            f"backend={eff_backend!r} with algorithm='expansion' requires "
            "expansion_mode='factorised'"
        )
    if bond_cutoff is not None and bond_cutoff > 0.0 and norm_mode in ('unfactorised', 'enumeration'):
        raise ValueError("bond_cutoff requires expansion_mode='factorised'")
    if norm_mode == 'factorised_full':
        if bond_cutoff is not None and bond_cutoff > 0.0:
            raise ValueError(
                "expansion_mode='factorised_full' cannot be combined with bond_cutoff > 0"
            )
        return 'expansion', alg_key, eff_backend, 'factorised_full', 0.0
    if norm_mode == 'factorised_sparse':
        if bond_cutoff is not None and bond_cutoff <= 0.0:
            raise ValueError(
                "expansion_mode='factorised_sparse' requires a positive bond_cutoff in Angstroms"
            )
        return (
            'expansion',
            alg_key,
            eff_backend,
            'factorised_sparse',
            bond_cutoff if bond_cutoff is not None else DEFAULT_SPARSE_BOND_CUTOFF,
        )
    return 'expansion', alg_key, eff_backend, norm_mode, bond_cutoff


def expansion_gpu_is_built():
    """Return whether _phd_se_noso_nosp_nosym was compiled with CUDA=1."""
    global _GPU_BUILT_CACHE
    if _GPU_BUILT_CACHE is not None:
        return _GPU_BUILT_CACHE
    from msspec.spec.fortran import _phd_se_noso_nosp_nosym

    lib = ctypes.CDLL(_phd_se_noso_nosp_nosym.__file__)
    fn = lib.edgedp_gpu_is_built
    fn.argtypes = []
    fn.restype = ctypes.c_int
    _GPU_BUILT_CACHE = bool(fn())
    return _GPU_BUILT_CACHE


def resolve_expansion_mode(explicit_mode=None):
    """Resolve effective expansion mode from explicit setting or environment."""
    canonical = expansion_engine_for_mode(normalize_expansion_mode(explicit_mode))
    if canonical is not None:
        return canonical
    env_dp = os.environ.get('MSSPEC_EDGEDP')
    env_fact = os.environ.get('MSSPEC_EDGEDP_FACT')
    if env_dp is None and env_fact is None:
        return 'factorised'
    if env_dp == '0':
        return 'enumeration'
    if env_dp == '1' and env_fact == '0':
        return 'unfactorised'
    return 'factorised'


def select_expansion_backend(requested, expansion_mode=None,
                             gpu_memory_limit_mb=None, spinpol=False):
    """Select CPU or GPU execution backend for PED series expansion.

    Returns ``(selected, resolved_mode, effective_request, reason)``.
    """
    if requested not in (None, 'cpu', 'gpu', 'auto'):
        raise ValueError("backend must be 'cpu', 'gpu' or 'auto'")
    if gpu_memory_limit_mb is not None and (
        isinstance(gpu_memory_limit_mb, bool)
        or not isinstance(gpu_memory_limit_mb, int)
        or gpu_memory_limit_mb < 1
    ):
        raise ValueError('gpu_memory_limit_mb must be a positive integer or None')

    mode = resolve_expansion_mode(expansion_mode)
    if requested is None:
        req = 'cpu' if os.environ.get('MSSPEC_EDGEDP_GPU') == '0' else 'auto'
    else:
        req = requested

    if spinpol:
        if req == 'gpu':
            raise ValueError('GPU backend supports non-spin-polarized PED only')
        return 'cpu', mode, req, 'spin-polarized PED runs on CPU'

    if mode != 'factorised':
        if req == 'gpu':
            raise ValueError(
                "backend='gpu' with algorithm='expansion' requires "
                "expansion_mode='factorised'"
            )
        return 'cpu', mode, req, f"expansion_mode='{mode}' runs on CPU"

    if req == 'cpu':
        return 'cpu', mode, req, 'explicit CPU'

    if not expansion_gpu_is_built():
        msg = 'expansion extension was compiled without CUDA support (CUDA=0)'
        if req == 'gpu':
            raise GPUBackendError(msg)
        return 'cpu', mode, req, f'{msg}; using CPU'

    try:
        gpu_free_bytes()
    except GPUBackendError as error:
        if req == 'gpu':
            raise
        return 'cpu', mode, req, f'GPU unavailable ({error}); using CPU'

    return 'gpu', mode, req, 'CUDA extension built and GPU device available'


_GOMP_API_CACHE = None


def _get_gomp_api():
    global _GOMP_API_CACHE
    can_cache = (
        getattr(ctypes.util.find_library, '__module__', '') == 'ctypes.util'
        and getattr(ctypes.CDLL, '__module__', '') == 'ctypes'
    )
    if can_cache and _GOMP_API_CACHE is not None:
        return _GOMP_API_CACHE
    lib_name = ctypes.util.find_library('gomp')
    if lib_name is None:
        raise RuntimeError('nthreads requires a libgomp runtime library')
    lib = ctypes.CDLL(lib_name)
    get_threads = lib.omp_get_max_threads
    get_threads.argtypes = []
    get_threads.restype = ctypes.c_int
    set_threads = lib.omp_set_num_threads
    set_threads.argtypes = [ctypes.c_int]
    set_threads.restype = None
    api = (lib, get_threads, set_threads)
    if can_cache:
        _GOMP_API_CACHE = api
    return api


@contextmanager
def omp_threads(num_threads):
    """Temporarily set OpenMP max threads via libgomp and restore afterward."""
    if num_threads is None:
        yield
        return
    if isinstance(num_threads, bool) or not isinstance(num_threads, int) or num_threads < 1:
        raise ValueError('nthreads must be a positive integer or None')

    _lib, get_threads, set_threads = _get_gomp_api()

    previous = get_threads()
    set_threads(num_threads)
    try:
        yield
    finally:
        set_threads(previous)


@contextmanager
def expansion_environment(selected_backend, mode, bond_cutoff=None,
                          gpu_memory_limit_mb=None, nthreads=None):
    """Scope expansion solver environment variables and OpenMP thread count."""
    if selected_backend not in ('cpu', 'gpu'):
        raise ValueError("selected_backend must be 'cpu' or 'gpu'")
    canonical_mode = expansion_engine_for_mode(normalize_expansion_mode(mode))
    if canonical_mode is None:
        raise ValueError('mode must not be None')

    with NATIVE_LOCK:
        previous = {key: os.environ.get(key) for key in _EXPANSION_ENV_KEYS}
        try:
            if canonical_mode == 'factorised':
                os.environ['MSSPEC_EDGEDP'] = '1'
                os.environ['MSSPEC_EDGEDP_FACT'] = '1'
            elif canonical_mode == 'unfactorised':
                os.environ['MSSPEC_EDGEDP'] = '1'
                os.environ['MSSPEC_EDGEDP_FACT'] = '0'
            else:
                os.environ['MSSPEC_EDGEDP'] = '0'
                os.environ['MSSPEC_EDGEDP_FACT'] = '0'

            os.environ['MSSPEC_EDGEDP_GPU'] = '1' if selected_backend == 'gpu' else '0'

            if bond_cutoff is not None:
                val = float(bond_cutoff)
                if val > 0.0:
                    os.environ['MSSPEC_EDGEDP_RCUT'] = f'{val:.6f}'
                else:
                    os.environ.pop('MSSPEC_EDGEDP_RCUT', None)

            if gpu_memory_limit_mb is not None:
                os.environ['MSSPEC_EDGEDP_GPU_MAXGB'] = f'{gpu_memory_limit_mb / 1000.0:.6f}'

            with omp_threads(nthreads):
                yield
        finally:
            for key, value in previous.items():
                if value is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = value
