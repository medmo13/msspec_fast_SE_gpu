"""Cheap real-backend checks using one retained Cu reference."""

import ctypes
import ctypes.util
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from ase.io import read
import numpy as np

from msspec.calculator import MSSPEC
from msspec.inversion_backend import GPUBackendError, backend_environment, gpu_free_bytes, load_extension, select_backend
from msspec.utils import get_atom_index

REFERENCE = (Path(__file__).resolve().parents[2] / 'test/development_fixtures/'
             'Cu_250eV_5A/standard_3p')


def cu_calculator(tmp_path, backend):
    with np.load(REFERENCE / 'Cu_fixture.npz') as archive:
        reference = {key: archive[key] for key in archive.files}
    cluster = read(str(REFERENCE / 'Cu_cluster.xyz'))
    cluster.positions = reference['positions']
    cluster.absorber = get_atom_index(cluster, 0, 0, 0)
    folder = tmp_path / backend / 'calc'
    shutil.copytree(REFERENCE / 'full-cache', folder)
    calc = MSSPEC(spectroscopy='PED', algorithm='inversion', folder=str(folder),
                  backend=backend, blas_threads=2)
    calc.set_atoms(cluster)
    calc.tmatrix_parameters.tl_threshold = None
    return calc, reference


def scan_cu(calc):
    return calc.get_theta_phi_scan(level='3p', kinetic_energy=250,
        theta=np.array([0., 30., 60., 85.]), phi=np.array([0., 90., 180., 270.]),
        malloc={'NPH_M': 200000, 'NDIM_M': 1000000}).get_last_dset()


class InversionBackendTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix='msspec-backend-test-')
        self.addCleanup(temporary.cleanup)
        self.tmp_path = Path(temporary.name)
        env = patch.dict(os.environ, {'MSSPEC_REUSE_PHAGEN': '1'})
        env.start()
        self.addCleanup(env.stop)

    def require_gpu(self):
        try:
            gpu_free_bytes()
        except GPUBackendError as error:
            self.skipTest(str(error))

    def check_accuracy(self, backend):
        calc, reference = cu_calculator(self.tmp_path, backend)
        try:
            result = scan_cu(calc)
            self.assertTrue(np.array_equal(result['theta'], reference['theta']))
            self.assertTrue(np.array_equal(result['phi'], reference['phi']))
            self.assertTrue(np.isfinite(result['cross_section']).all())
            self.assertTrue(np.allclose(result['cross_section'], reference['cross_section'],
                                       rtol=1e-2, atol=1e-10))
            self.assertEqual(calc.resources['backend'], 'cpu' if backend == 'auto' else backend)
            print('BACKEND_ACCURACY', json.dumps(calc.resources, default=str))
        finally:
            calc.shutdown()

    def test_cpu_and_small_auto_match_retained_standard(self):
        for backend in ('cpu', 'auto'):
            with self.subTest(backend=backend):
                self.check_accuracy(backend)

    def test_gpu_matches_retained_standard(self):
        self.require_gpu()
        self.check_accuracy('gpu')

    def test_small_auto_case_does_not_load_cuda(self):
        code = '''
from msspec.calculator import MSSPEC
from msspec.inversion_backend import select_backend
from pathlib import Path
assert select_backend('auto', 845, 9)[1] == 'cpu'
maps = Path('/proc/self/maps').read_text()
assert 'libcudart.so' not in maps and 'libcuda.so' not in maps
'''
        subprocess.run([sys.executable, '-c', code], check=True)

    def test_controlled_budget_falls_back_or_raises_without_calculation(self):
        self.assertEqual(select_backend('auto', 20596, 25, memory_limit_mb=1)[1], 'cpu')
        with self.assertRaisesRegex(GPUBackendError, 'budget'):
            select_backend('gpu', 20596, 25, memory_limit_mb=1)

    def test_hidden_device_has_forced_gpu_error_and_auto_fallback(self):
        code = '''
from msspec.inversion_backend import select_backend, GPUBackendError
assert select_backend('auto', 10344, 9)[1] == 'cpu'
try:
    select_backend('gpu', 845, 9)
except GPUBackendError:
    pass
else:
    raise AssertionError('Explicit GPU silently succeeded without a device')
'''
        subprocess.run([sys.executable, '-c', code], check=True,
                       env={**os.environ, 'CUDA_VISIBLE_DEVICES': '-1'})

    def test_singular_gpu_factorization_is_not_reported_as_success(self):
        self.require_gpu()
        module = load_extension('gpu')
        native = ctypes.CDLL(module.__file__)
        solve = native.msspec_gpu_zgesv_
        integer_pointer = ctypes.POINTER(ctypes.c_int)
        solve.argtypes = [integer_pointer, integer_pointer, ctypes.c_void_p,
            integer_pointer, ctypes.c_void_p, integer_pointer, integer_pointer]
        solve.restype = ctypes.c_int
        dimension, nrhs, leading, info = map(ctypes.c_int, (2, 1, 2, 0))
        matrix = np.zeros((2, 2), dtype=np.complex128, order='F')
        rhs = np.ones((2, 1), dtype=np.complex128, order='F')
        try:
            with backend_environment('gpu', 'refined'):
                status = solve(ctypes.byref(dimension), ctypes.byref(nrhs),
                    matrix.ctypes.data, ctypes.byref(leading), rhs.ctypes.data,
                    ctypes.byref(leading), ctypes.byref(info))
            self.assertTrue(status != 1 or info.value != 0,
                f'Singular matrix falsely accepted: status={status}, info={info.value}')
            print('SINGULAR_RESULT', json.dumps({'status': status, 'lapack_info': info.value}))
        finally:
            module.msspec_release_backend()

    def test_resident_fast_rejection_fails_clearly_and_releases_matrix(self):
        self.require_gpu()
        module = load_extension('gpu')
        module.msspec_release_backend()
        before = gpu_free_bytes()
        native = ctypes.CDLL(module.__file__)

        class AssemblyRequest(ctypes.Structure):
            _fields_ = [(name, ctypes.c_int) for name in (
                'n', 'ncols', 'lda', 'firstcol', 'nl', 'ngaunt', 'maxlocal',
                'totallocal', 'natoms', 'absorber')] + [
                (name, ctypes.c_void_p) for name in (
                    'row_atom', 'row_l', 'row_m', 'row_gntcol', 'row_tlk',
                    'col_l', 'col_m', 'col_ind', 'ypair', 'hpair', 'attpair',
                    'gnt_cache', 'sm')]

        arrays = {
            'row_atom': np.array([1, 2], dtype=np.int32),
            'row_l': np.zeros(2, dtype=np.int32),
            'row_m': np.zeros(2, dtype=np.int32),
            'row_gntcol': np.ones(2, dtype=np.int32),
            'row_tlk': np.full(2, .999999, dtype=np.complex128),
            'col_l': np.zeros(1, dtype=np.int32),
            'col_m': np.zeros(1, dtype=np.int32),
            'col_ind': np.ones(1, dtype=np.int32),
            'ypair': np.ones(2, dtype=np.complex128),
            'hpair': np.full(2, -1j / (4 * np.pi), dtype=np.complex128),
            'attpair': np.ones(2, dtype=np.float64),
            'gnt_cache': np.ones(1, dtype=np.float64),
            # Resident assembly must not read this unmaterialized host buffer.
            'sm': np.full((2, 2), complex(np.nan, np.nan), dtype=np.complex128, order='F'),
        }
        request = AssemblyRequest(n=2, ncols=1, lda=2, nl=0, ngaunt=0,
            maxlocal=1, totallocal=1, natoms=2,
            **{name: data.ctypes.data for name, data in arrays.items()})
        assemble = native.msspec_gpu_assembly_columns
        assemble.argtypes = [ctypes.POINTER(AssemblyRequest)]
        assemble.restype = ctypes.c_int
        pending = native.msspec_gpu_assembly_pending_matrix
        pending.argtypes = [ctypes.c_int]
        pending.restype = ctypes.c_void_p
        native.msspec_gpu_assembly_end.argtypes = []
        native.msspec_gpu_assembly_end.restype = None
        integer_pointer = ctypes.POINTER(ctypes.c_int)
        solve = native.msspec_gpu_zgesv_
        solve.argtypes = [integer_pointer, integer_pointer, ctypes.c_void_p,
            integer_pointer, ctypes.c_void_p, integer_pointer, integer_pointer]
        solve.restype = ctypes.c_int
        n, nrhs, lda, info = map(ctypes.c_int, (2, 1, 2, 0))
        rhs = np.ones((2, 1), dtype=np.complex128, order='F')
        try:
            with backend_environment('gpu', 'fast'):
                for column in (1, 2):
                    request.firstcol = request.absorber = column
                    self.assertEqual(assemble(ctypes.byref(request)), 1)
                native.msspec_gpu_assembly_end()
                self.assertIsNotNone(pending(2), 'Test did not create a resident matrix')
                assembled = np.empty((2, 2), dtype=np.complex64, order='F')
                runtime = ctypes.CDLL(ctypes.util.find_library('cudart'))
                copy = runtime.cudaMemcpy
                copy.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int]
                copy.restype = ctypes.c_int
                self.assertEqual(copy(assembled.ctypes.data, pending(2), assembled.nbytes, 2), 0)
                condition = float(np.linalg.cond(assembled.astype(np.complex128), p=1).real)
                print('RESIDENT_TEST_MATRIX', assembled.real.tolist(), 'condition', condition)
                self.assertGreater(condition, 1e5, 'Test matrix is not ill-conditioned')
                status = solve(ctypes.byref(n), ctypes.byref(nrhs),
                    arrays['sm'].ctypes.data, ctypes.byref(lda), rhs.ctypes.data,
                    ctypes.byref(lda), ctypes.byref(info))
            print('RESIDENT_FAST_REJECTION', json.dumps(
                {'status': status, 'native_info': info.value, 'rhs': rhs.real.tolist()}))
            self.assertEqual(status, 1, 'Resident failure must prohibit an invalid CPU matrix retry')
            self.assertNotEqual(info.value, 0, 'Rejected FAST was reported as success')
            module.msspec_release_backend()
            self.assertIsNone(pending(2), 'Cleanup left a pending device matrix')
            self.assertGreaterEqual(gpu_free_bytes(), before - 16 * 1024**2)
        finally:
            module.msspec_release_backend()

    def test_repeated_gpu_calls_cleanup_and_remain_accurate(self):
        self.require_gpu()
        calc, reference = cu_calculator(self.tmp_path, 'gpu')
        available = []
        host_rss = []
        try:
            for _ in range(10):
                result = scan_cu(calc)
                self.assertTrue(np.allclose(result['cross_section'], reference['cross_section'],
                                           rtol=1e-2, atol=1e-10))
                available.append(gpu_free_bytes())
                host_rss.append(int(next(line for line in
                    Path("/proc/self/status").read_text().splitlines()
                    if line.startswith("VmRSS:")).split()[1]))
            print('REPEAT_SAMPLES', json.dumps({'free_GPU_bytes': available,
                                               'host_RSS_KiB': host_rss}))
            # GPU allocations must stabilize. Host RSS can oscillate between bounded
            # working sets; compare both envelopes across equal post-warm-up blocks.
            self.assertLess(max(available[-3:]) - min(available[-3:]), 16 * 1024**2)
            early, late = host_rss[2:6], host_rss[6:10]
            self.assertLess(max(late) - max(early), 16 * 1024)
            self.assertLess(min(late) - min(early), 16 * 1024)
            before = gpu_free_bytes()
            calc.shutdown()
            after = gpu_free_bytes()
            self.assertGreaterEqual(after, before - 16 * 1024**2)
            calc.shutdown()
            print('REPEAT_METRICS', json.dumps({'free_GPU_bytes': available,
                'free_after_cleanup': after, 'host_RSS_KiB': host_rss,
                'host_peak_RSS_KiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}))
        finally:
            calc.shutdown()
