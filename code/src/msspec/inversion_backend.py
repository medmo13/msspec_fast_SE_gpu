"""Selection and scoped configuration of the PED inversion native backend."""

from contextlib import contextmanager
from functools import wraps
import ctypes
import ctypes.util
import importlib.util
import json
import os
from pathlib import Path
import sys
import threading


AUTO_DISPATCH_PROFILE = json.loads(Path(__file__).with_name('auto_dispatch_profile.json').read_text())
AUTO_GPU_MIN_ORDER = AUTO_DISPATCH_PROFILE['minimum_matrix_order']
NATIVE_LOCK = threading.RLock()
_EXTENSIONS = {}
_GPU_FLAGS = ('MSSPEC_GPU_ASSEMBLY', 'MSSPEC_GPU_MIXED_LU',
              'MSSPEC_GPU_MIXED_LU_FAST', 'MSSPEC_GPU_RESIDENT_REFINED', 'MSSPEC_GPU_MIXED_QR',
              'MSSPEC_GPU_LU_MIXED', 'MSSPEC_GPU_LU', 'MSSPEC_GPU_SCATTER')


class GPUBackendError(RuntimeError):
    """An explicitly requested GPU backend cannot execute the calculation."""


def load_extension(backend):
    """Load a stable packaged binary, with independent CPU/GPU module state."""
    if backend in _EXTENSIONS:
        return _EXTENSIONS[backend]
    filename = (Path(__file__).parent / '_native' / backend /
                '_phd_mi_noso_nosp_nosym.so')
    if not filename.is_file():
        raise FileNotFoundError(f'{backend} inversion extension is not installed: {filename}')
    name = f'msspec._native.{backend}._phd_mi_noso_nosp_nosym'
    spec = importlib.util.spec_from_file_location(name, filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    if module.msspec_backend_capability() != int(backend == 'gpu'):
        raise RuntimeError(f'Wrong backend binary installed at {filename}')
    sys.modules[name] = module
    _EXTENSIONS[backend] = module
    return module


_CUDART_MEM_INFO_CACHE = None


def _get_cudart_mem_info():
    global _CUDART_MEM_INFO_CACHE
    can_cache = (
        getattr(ctypes.util.find_library, '__module__', '') == 'ctypes.util'
        and getattr(ctypes.CDLL, '__module__', '') == 'ctypes'
    )
    if can_cache and _CUDART_MEM_INFO_CACHE is not None:
        return _CUDART_MEM_INFO_CACHE
    name = ctypes.util.find_library('cudart')
    if name is None:
        raise GPUBackendError('CUDA runtime library is not available')
    try:
        runtime = ctypes.CDLL(name)
    except OSError as error:
        raise GPUBackendError(f'Cannot load CUDA runtime: {error}') from error
    query = runtime.cudaMemGetInfo
    query.argtypes = [ctypes.POINTER(ctypes.c_size_t), ctypes.POINTER(ctypes.c_size_t)]
    query.restype = ctypes.c_int
    if can_cache:
        _CUDART_MEM_INFO_CACHE = query
    return query


def gpu_free_bytes():
    """Query the actual CUDA device only when GPU execution is considered."""
    query = _get_cudart_mem_info()
    free, total = ctypes.c_size_t(), ctypes.c_size_t()
    status = query(ctypes.byref(free), ctypes.byref(total))
    if status:
        raise GPUBackendError(f'CUDA memory query failed with error {status}')
    return free.value


def select_backend(requested, matrix_order, nrhs, memory_limit_mb=None):
    """Preflight dispatch; exact workspace/allocation guards remain native."""
    if requested not in ('cpu', 'gpu', 'auto'):
        raise ValueError("backend must be 'cpu', 'gpu' or 'auto'")
    if memory_limit_mb is not None and (isinstance(memory_limit_mb, bool)
            or not isinstance(memory_limit_mb, int) or memory_limit_mb < 1):
        raise ValueError('gpu_memory_limit_mb must be a positive integer or None')
    if requested == 'cpu' or (requested == 'auto' and matrix_order < AUTO_GPU_MIN_ORDER):
        reason = 'explicit CPU' if requested == 'cpu' else f'matrix below calibrated GPU dispatch threshold ({AUTO_GPU_MIN_ORDER})'
        return load_extension('cpu'), 'cpu', reason
    # Resident complex-FP32 matrix, RHS/scratch allowance and 320 MiB reserve.
    # This screening estimate is not a substitute for cuSOLVER workspace queries.
    estimated = 8 * matrix_order**2 + 32 * matrix_order * nrhs + 320 * 1024**2
    managed = os.environ.get('MSSPEC_GPU_MANAGED') == '1'   # out-of-core LU matrix (see gpu/complex_lu.cu)
    if managed:
        estimated = 32 * matrix_order * nrhs + 320 * 1024**2   # matrix pages via host memory
    if os.environ.get('MSSPEC_GPU_HALF') == '1':               # FP16-stored LU (gpu/half_lu.cuh): 4 B/element + panel/tile workspaces
        estimated = 4 * matrix_order**2 + 16 * matrix_order * 1024 + 32 * matrix_order * nrhs + 400 * 1024**2
    try:
        if memory_limit_mb is not None and estimated > memory_limit_mb * 1024**2:
            raise GPUBackendError(f'estimated {estimated} bytes exceed configured GPU budget')
        module = load_extension('gpu')
        module.msspec_release_backend()
        free = gpu_free_bytes()
        if estimated > free:
            raise GPUBackendError(f'estimated {estimated} bytes exceed {free} free GPU bytes')
    except (GPUBackendError, OSError, ImportError) as error:
        if requested == 'gpu':
            raise GPUBackendError(str(error)) from error
        return load_extension('cpu'), 'cpu', str(error)
    return module, 'gpu', 'GPU device and memory preflight passed'


@contextmanager
def backend_environment(backend, precision):
    """Serialize native configuration and restore caller environment on errors."""
    if precision not in ('refined', 'fast'):
        raise ValueError("gpu_precision must be 'refined' or 'fast'")
    with NATIVE_LOCK:
        previous = {name: os.environ.get(name) for name in _GPU_FLAGS}
        reserve = os.environ.get('MSSPEC_GPU_DIRECT_RESERVE_MB')
        try:
            for name in _GPU_FLAGS:
                os.environ[name] = '0'
            if backend == 'gpu':
                os.environ['MSSPEC_GPU_ASSEMBLY'] = '1'
                os.environ['MSSPEC_GPU_MIXED_LU'] = '1'
                os.environ['MSSPEC_GPU_MIXED_LU_FAST'] = str(int(precision == 'fast'))
                # Explicit 0 retains host staging for controlled comparisons.
                os.environ['MSSPEC_GPU_RESIDENT_REFINED'] = previous['MSSPEC_GPU_RESIDENT_REFINED'] or str(int(precision == 'refined'))
                os.environ['MSSPEC_GPU_DIRECT_RESERVE_MB'] = '256'
            yield
        finally:
            for name, value in {**previous, 'MSSPEC_GPU_DIRECT_RESERVE_MB': reserve}.items():
                if value is None:
                    os.environ.pop(name, None)
                else:
                    os.environ[name] = value


def serialized_native(function):
    """Protect process-wide native configuration and Fortran file units."""
    @wraps(function)
    def wrapped(*args, **kwargs):
        with NATIVE_LOCK:
            return function(*args, **kwargs)
    return wrapped
