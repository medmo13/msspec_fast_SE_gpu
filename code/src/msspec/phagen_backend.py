"""Selection and scoped configuration for the PHAGEN scattering-phase backend."""

from contextlib import contextmanager
import ctypes
import ctypes.util
from functools import wraps
import os
import threading

try:
    from msspec.expansion_backend import omp_threads
except ImportError:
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

try:
    from msspec.inversion_backend import GPUBackendError, NATIVE_LOCK, serialized_native
except ImportError:
    NATIVE_LOCK = threading.RLock()

    class GPUBackendError(RuntimeError):
        """An explicitly requested GPU backend cannot execute the calculation."""

    def serialized_native(func):
        """Serialize native calls across threads while restoring process env."""
        @wraps(func)
        def wrapper(*args, **kwargs):
            with NATIVE_LOCK:
                return func(*args, **kwargs)
        return wrapper

_PHAGEN_ENV_KEYS = (
    'MSSPEC_PHAGEN_GPU',
    'MSSPEC_PHAGEN_HYBRID',
    'MSSPEC_PHAGEN_PRECISION',
    'MSSPEC_PHAGEN_GPU_MAXGB',
    'OMP_NUM_THREADS',
)
_GPU_BUILT_CACHE = {}
_PHAGEN_LIB_CACHE = {}
_PHAGEN_AVAIL_FN_CACHE = {}
_PHAGEN_STATS_FN_CACHE = {}


def normalize_phagen_precision(precision):
    """Validate and normalize PHAGEN precision mode to 'double', 'mixed', 'single', or None."""
    if precision is None:
        return None
    if not isinstance(precision, str):
        raise ValueError("phagen_precision must be 'double', 'mixed', 'single', or None")
    key = precision.strip().lower().replace('-', '_')
    if key in ('double', 'fp64', 'f64', 'double_precision'):
        return 'double'
    if key in ('mixed', 'mixed_precision', 'refined'):
        return 'mixed'
    if key in ('single', 'fp32', 'f32', 'single_precision', 'fast'):
        return 'single'
    raise ValueError("phagen_precision must be 'double', 'mixed', 'single', or None")


def resolve_phagen_precision(precision=None):
    """Resolve effective PHAGEN precision ('double', 'mixed', or 'single')."""
    explicit = normalize_phagen_precision(precision)
    if explicit is not None:
        return explicit
    env_prec = os.environ.get('MSSPEC_PHAGEN_PRECISION')
    if env_prec is not None and env_prec.strip():
        try:
            return normalize_phagen_precision(env_prec)
        except ValueError:
            pass
    if os.environ.get('MSSPEC_PHAGEN_FP64') == '1':
        return 'double'
    return 'mixed'


def normalize_phagen_backend(backend, param_name='backend'):
    """Validate and normalize backend request to 'cpu', 'gpu', 'auto', 'hybrid', or None."""
    if backend is None:
        return None
    if not isinstance(backend, str):
        raise ValueError(f"{param_name} must be 'cpu', 'gpu', 'auto', or 'hybrid'")
    key = backend.strip().lower()
    if key in ('cpu', 'gpu', 'auto'):
        return key
    if key in ('hybrid', 'cpu+gpu', 'coexec'):
        return 'hybrid'
    raise ValueError(f"{param_name} must be 'cpu', 'gpu', 'auto', or 'hybrid'")


def _phagen_so_path():
    from msspec.phagen.fortran import libphagen as phagen_library

    so_path = getattr(getattr(phagen_library, '_phagen', None), '__file__', None)
    if not so_path:
        so_path = phagen_library.__file__
    return so_path


def _load_phagen_lib(so_path):
    can_cache = getattr(ctypes.CDLL, '__module__', '') == 'ctypes'
    if can_cache:
        lib = _PHAGEN_LIB_CACHE.get(so_path)
        if lib is not None:
            return lib
    lib = ctypes.CDLL(so_path)
    if can_cache:
        _PHAGEN_LIB_CACHE[so_path] = lib
    return lib


def _validate_gpu_memory_limit_mb(gpu_memory_limit_mb):
    if gpu_memory_limit_mb is not None and (
        isinstance(gpu_memory_limit_mb, bool)
        or not isinstance(gpu_memory_limit_mb, int)
        or gpu_memory_limit_mb < 1
    ):
        raise ValueError('gpu_memory_limit_mb must be a positive integer or None')


def phagen_gpu_is_built():
    """Return whether the native PHAGEN library was compiled with CUDA=1."""
    can_cache = getattr(ctypes.CDLL, '__module__', '') == 'ctypes'
    so_path = _phagen_so_path()
    if can_cache and so_path in _GPU_BUILT_CACHE:
        return _GPU_BUILT_CACHE[so_path]
    try:
        lib = _load_phagen_lib(so_path)
        fn = lib.phagen_gpu_is_built
    except (AttributeError, OSError):
        return False
    fn.argtypes = []
    fn.restype = ctypes.c_int
    built = bool(fn())
    if can_cache:
        _GPU_BUILT_CACHE[so_path] = built
    return built


def phagen_gpu_device_available():
    """Return whether a CUDA device is visible and usable by PHAGEN."""
    if not phagen_gpu_is_built():
        return False
    can_cache = getattr(ctypes.CDLL, '__module__', '') == 'ctypes'
    so_path = _phagen_so_path()
    try:
        fn = _PHAGEN_AVAIL_FN_CACHE.get(so_path) if can_cache else None
        if fn is None:
            lib = _load_phagen_lib(so_path)
            fn = getattr(lib, 'phagen_gpu_device_available', None)
            if fn is None:
                return False
            fn.argtypes = [
                ctypes.POINTER(ctypes.c_size_t),
                ctypes.POINTER(ctypes.c_size_t),
            ]
            fn.restype = ctypes.c_int
            if can_cache:
                _PHAGEN_AVAIL_FN_CACHE[so_path] = fn
        free_b = ctypes.c_size_t()
        total_b = ctypes.c_size_t()
        if not fn(ctypes.byref(free_b), ctypes.byref(total_b)):
            return False
        return free_b.value > 0
    except OSError:
        return False


def phagen_get_last_stats():
    """Return execution & CPU/GPU split telemetry from the last native PHAGEN run."""
    so_path = _phagen_so_path()
    try:
        can_cache = getattr(ctypes.CDLL, '__module__', '') == 'ctypes'
        fn = _PHAGEN_STATS_FN_CACHE.get(so_path) if can_cache else None
        if fn is None:
            lib = _load_phagen_lib(so_path)
            fn = getattr(lib, 'phagen_get_last_stats', None)
            if fn is None:
                return None
            c_int_p = ctypes.POINTER(ctypes.c_int)
            fn.argtypes = [c_int_p, c_int_p, c_int_p, c_int_p, c_int_p, c_int_p]
            fn.restype = None
            if can_cache:
                _PHAGEN_STATS_FN_CACHE[so_path] = fn
        b_used = ctypes.c_int(0)
        p_used = ctypes.c_int(1)
        m_gpu = ctypes.c_int(0)
        m_cpu = ctypes.c_int(0)
        c_gpu = ctypes.c_int(0)
        c_cpu = ctypes.c_int(0)
        fn(
            ctypes.byref(b_used),
            ctypes.byref(p_used),
            ctypes.byref(m_gpu),
            ctypes.byref(m_cpu),
            ctypes.byref(c_gpu),
            ctypes.byref(c_cpu),
        )
        backend_map = {0: 'legacy', 1: 'cpu', 2: 'gpu', 3: 'hybrid'}
        prec_map = {0: 'double', 1: 'mixed', 2: 'single'}
        vram_bytes = 0
        try:
            lib = _load_phagen_lib(so_path)
            vfn = getattr(lib, 'phagen_get_last_vram_bytes', None)
            if vfn is not None:
                vfn.argtypes = []
                vfn.restype = ctypes.c_size_t
                vram_bytes = int(vfn())
        except OSError:
            vram_bytes = 0
        return {
            'backend_used': backend_map.get(b_used.value, 'unknown'),
            'precision_used': prec_map.get(p_used.value, 'mixed'),
            'molpot_gpu_envs': int(m_gpu.value),
            'molpot_cpu_envs': int(m_cpu.value),
            'continuum_gpu_tasks': int(c_gpu.value),
            'continuum_cpu_tasks': int(c_cpu.value),
            'gpu_vram_bytes': vram_bytes,
            'gpu_vram_mb': round(vram_bytes / (1024.0 * 1024.0), 3),
        }
    except OSError:
        return None


def select_phagen_backend(
    backend=None,
    gpu_memory_limit_mb=None,
    use_cache=False,
    external_potential=False,
    unsupported_reason=None,
    phagen_backend=None,
):
    """Select CPU, GPU, hybrid (CPU+GPU), or cache execution for PHAGEN.

    Returns ``(selected, effective_request, reason)`` where ``selected`` is
    ``'cpu'``, ``'gpu'``, ``'hybrid'``, or ``'cache'``.
    """
    norm_backend = normalize_phagen_backend(backend, param_name='backend')
    norm_ph_backend = normalize_phagen_backend(phagen_backend, param_name='phagen_backend')
    _validate_gpu_memory_limit_mb(gpu_memory_limit_mb)

    eff_param = norm_ph_backend if norm_ph_backend is not None else norm_backend
    env_fast = os.environ.get('MSSPEC_PHAGEN_FAST')
    env_gpu = (os.environ.get('MSSPEC_PHAGEN_GPU') or '').strip().lower()
    env_hybrid = os.environ.get('MSSPEC_PHAGEN_HYBRID') == '1'

    if eff_param is None:
        if env_gpu == '0':
            req = 'cpu'
        elif env_hybrid or env_gpu in ('2', 'hybrid', 'cpu+gpu', 'coexec'):
            req = 'hybrid'
        elif env_gpu == '1':
            req = 'gpu'
        else:
            req = 'auto'
    elif eff_param == 'auto':
        req = 'cpu' if env_gpu == '0' else 'auto'
    else:
        req = eff_param

    if use_cache:
        return 'cache', req, 'reused verified PHAGEN cache'

    if unsupported_reason:
        return 'cpu', req, f'legacy Fortran PHAGEN ({unsupported_reason})'

    if external_potential:
        return 'cpu', req, 'external potential runs on legacy Fortran CPU'

    if env_fast == '0':
        if req in ('gpu', 'hybrid'):
            raise GPUBackendError(
                f'{req.upper()} PHAGEN cannot execute when MSSPEC_PHAGEN_FAST=0'
            )
        return 'cpu', req, 'legacy Fortran PHAGEN (MSSPEC_PHAGEN_FAST=0)'

    if req == 'cpu':
        reason = (
            'explicit CPU (MSSPEC_PHAGEN_GPU=0)'
            if eff_param in (None, 'auto') and env_gpu == '0'
            else 'explicit CPU'
        )
        return 'cpu', req, reason

    if not phagen_gpu_is_built():
        msg = 'PHAGEN extension was compiled without CUDA support (CUDA=0)'
        if req in ('gpu', 'hybrid'):
            raise GPUBackendError(msg)
        return 'cpu', req, f'{msg}; using CPU'

    if not phagen_gpu_device_available():
        msg = 'no CUDA GPU device available for PHAGEN'
        if req in ('gpu', 'hybrid'):
            raise GPUBackendError(msg)
        return 'cpu', req, f'{msg}; using CPU'

    if req == 'hybrid':
        return (
            'hybrid',
            req,
            'CUDA PHAGEN extension built and GPU device available (CPU+GPU co-execution)',
        )
    if req == 'auto':
        return (
            'auto',
            req,
            'smart auto dispatch (CUDA + OpenMP available)',
        )
    return 'gpu', req, 'CUDA PHAGEN extension built and GPU device available'


@contextmanager
def phagen_env(selected_backend, nthreads=None, gpu_memory_limit_mb=None, precision=None):
    """Scope PHAGEN native environment variables, precision mode, and OpenMP thread count."""
    norm_selected = normalize_phagen_backend(selected_backend, param_name='selected_backend')
    if norm_selected not in ('cpu', 'gpu', 'hybrid', 'auto'):
        raise ValueError("selected_backend must be 'cpu', 'gpu', 'hybrid', or 'auto'")
    norm_precision = normalize_phagen_precision(precision)
    _validate_gpu_memory_limit_mb(gpu_memory_limit_mb)
    if nthreads is not None and (
        isinstance(nthreads, bool) or not isinstance(nthreads, int) or nthreads < 1
    ):
        raise ValueError('nthreads must be a positive integer or None')

    with NATIVE_LOCK:
        previous = {key: os.environ.get(key) for key in _PHAGEN_ENV_KEYS}
        try:
            os.environ['MSSPEC_PHAGEN_GPU'] = {
                'cpu': '0',
                'gpu': '1',
                'hybrid': '2',
                'auto': 'auto',
            }[norm_selected]
            os.environ['MSSPEC_PHAGEN_HYBRID'] = '1' if norm_selected == 'hybrid' else '0'
            if norm_precision is not None:
                os.environ['MSSPEC_PHAGEN_PRECISION'] = norm_precision
            if gpu_memory_limit_mb is not None:
                os.environ['MSSPEC_PHAGEN_GPU_MAXGB'] = (
                    f'{gpu_memory_limit_mb / 1000.0:.6f}'
                )
            if nthreads is not None:
                os.environ['OMP_NUM_THREADS'] = str(nthreads)

            with omp_threads(nthreads):
                yield
        finally:
            for key, value in previous.items():
                if value is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = value
