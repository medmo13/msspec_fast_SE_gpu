"""Optional controls for the process-wide OpenBLAS thread pool."""

from contextlib import contextmanager
import ctypes
import ctypes.util


_OPENBLAS_API_CACHE = None


def _openblas_api():
    global _OPENBLAS_API_CACHE
    can_cache = (
        getattr(ctypes.util.find_library, '__module__', '') == 'ctypes.util'
        and getattr(ctypes.CDLL, '__module__', '') == 'ctypes'
    )
    if can_cache and _OPENBLAS_API_CACHE is not None:
        return _OPENBLAS_API_CACHE
    library_name = ctypes.util.find_library("openblas")
    if library_name is None:
        raise RuntimeError(
            "blas_threads requires an OpenBLAS library with its runtime API")
    try:
        library = ctypes.CDLL(library_name)
        get_num_threads = library.openblas_get_num_threads
        set_num_threads = library.openblas_set_num_threads
    except OSError as error:
        raise RuntimeError("Could not load the OpenBLAS runtime library") from error
    except AttributeError as error:
        raise RuntimeError(
            "blas_threads requires OpenBLAS thread-control functions") from error
    get_num_threads.restype = ctypes.c_int
    set_num_threads.argtypes = [ctypes.c_int]
    api = (library, get_num_threads, set_num_threads)
    if can_cache:
        _OPENBLAS_API_CACHE = api
    return api


@contextmanager
def openblas_threads(num_threads):
    """Temporarily set OpenBLAS threads for one native calculation.

    ``None`` preserves the backend setting. The setting is process-wide while
    the context is active.
    """
    if num_threads is None:
        yield
        return
    if (isinstance(num_threads, bool) or not isinstance(num_threads, int)
            or num_threads < 1):
        raise ValueError("blas_threads must be a positive integer or None")

    _openblas_library, get_num_threads, set_num_threads = _openblas_api()
    previous_threads = get_num_threads()
    set_num_threads(num_threads)
    try:
        actual_threads = get_num_threads()
        if actual_threads != num_threads:
            raise RuntimeError(
                f"OpenBLAS selected {actual_threads} threads, "
                f"requested {num_threads}")
        yield
    finally:
        set_num_threads(previous_threads)
