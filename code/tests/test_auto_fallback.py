"""Bounded AUTO dispatch checks: real backends, controlled CUDA query boundary.

No PED simulations or large GPU allocations. CUDA responses are controlled so
low-memory/error cases are repeatable without exhausting the workstation GPU.
"""
import ctypes
import ctypes.util
from contextlib import contextmanager
import json
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from msspec.inversion_backend import AUTO_GPU_MIN_ORDER, GPUBackendError, select_backend

ROOT = Path(__file__).resolve().parents[2]
MIB = 1024**2


@contextmanager
def cuda_memory(free, status=0):
    """Replace only the external CUDA runtime discovery/load/query boundary."""
    def query(free_pointer, total_pointer):
        ctypes.cast(free_pointer, ctypes.POINTER(ctypes.c_size_t))[0] = free
        ctypes.cast(total_pointer, ctypes.POINTER(ctypes.c_size_t))[0] = max(free, 4*1024**3)
        return status
    original_load = ctypes.CDLL
    original_find = ctypes.util.find_library
    def find(name):
        return 'controlled-cudart' if name == 'cudart' else original_find(name)
    def load(name, *args, **kwargs):
        if name == 'controlled-cudart':
            return SimpleNamespace(cudaMemGetInfo=query)
        return original_load(name, *args, **kwargs)
    with patch('ctypes.util.find_library', side_effect=find), patch('ctypes.CDLL', side_effect=load):
        yield


class AutoFallbackTests(unittest.TestCase):
    def assert_backend(self, requested, n, rhs, expected, **kwargs):
        module, backend, reason = select_backend(requested, n, rhs, **kwargs)
        self.assertEqual(backend, expected)
        self.assertEqual(module.msspec_backend_capability(), int(expected == 'gpu'))
        self.assertTrue(reason)
        return reason

    def test_small_matrix_and_explicit_cpu_do_not_need_cuda(self):
        with patch('ctypes.util.find_library', side_effect=AssertionError('Unexpected CUDA lookup')):
            for requested, n in [('auto', AUTO_GPU_MIN_ORDER-1), ('cpu', 20596)]:
                with self.subTest(requested=requested, order=n):
                    self.assert_backend(requested, n, 25, 'cpu')

    def test_free_memory_boundary_selects_cpu_or_gpu(self):
        n, rhs = AUTO_GPU_MIN_ORDER, 25
        required = 8*n*n + 32*n*rhs + 320*MIB
        for free, expected in [(required-1, 'cpu'), (required, 'gpu')]:
            with self.subTest(free=free), cuda_memory(free):
                self.assert_backend('auto', n, rhs, expected)

    def test_more_right_hand_sides_can_force_cpu_at_same_matrix_order(self):
        n = AUTO_GPU_MIN_ORDER
        free = 8*n*n + 32*n*25 + 320*MIB
        with cuda_memory(free):
            self.assert_backend('auto', n, 25, 'gpu')
            self.assert_backend('auto', n, 26, 'cpu')

    def test_cuda_query_failure_falls_back_but_explicit_gpu_raises(self):
        for free, status in [(0, 0), (4*1024**3, 100)]:
            with self.subTest(free=free, status=status), cuda_memory(free, status):
                self.assert_backend('auto', 9883, 25, 'cpu')
                with self.assertRaises(GPUBackendError):
                    select_backend('gpu', 9883, 25)

    def test_budget_overrides_abundant_device_memory(self):
        with cuda_memory(16*1024**3):
            self.assert_backend('auto', 9883, 25, 'cpu', memory_limit_mb=1)
            with self.assertRaisesRegex(GPUBackendError, 'budget'):
                select_backend('gpu', 9883, 25, memory_limit_mb=1)

    def test_saved_material_orders_obey_size_and_available_memory(self):
        cases = json.loads((ROOT/'benchmarks/random_daily_cases_20261004.json').read_text())['cases']
        records = []
        for case in cases:
            meta = json.loads((ROOT/'test/matched_four_methods_20261004'/case['id']/'gpu/metadata.json').read_text())
            n = meta['matrix_order']
            # Controlled RHS count isolates dispatch; it is not a new material solve.
            for free in (0, 512*MIB, 1024*MIB, 4096*MIB):
                required = 8*n*n + 32*n*25 + 320*MIB
                expected = 'gpu' if n >= AUTO_GPU_MIN_ORDER and free >= required else 'cpu'
                with self.subTest(material=case['material'], order=n, free=free), cuda_memory(free):
                    reason = self.assert_backend('auto', n, 25, expected)
                    records.append({'material':case['material'], 'matrix_order':n,
                        'controlled_nrhs':25, 'controlled_free_MiB':free//MIB,
                        'selected':expected, 'reason':reason})
        print('DISPATCH_CASES', json.dumps(records))

    def test_100_to_300_atom_clusters_obey_free_memory_and_budget(self):
        import hashlib
        import numpy as np
        records = []
        for material, atoms in [('Cu',100),('Ti',140),('SiC',180),('MgO',220),('W',260),('AlN',300)]:
            folder = ROOT/'test/large_fallback_20261004'/f'{material}_fixture'
            meta = json.loads((folder/'metadata.json').read_text())
            geometry = folder/'geometry.npz'
            self.assertEqual(hashlib.sha256(geometry.read_bytes()).hexdigest(), meta['geometry_sha256'])
            with np.load(geometry) as data:
                self.assertEqual(len(data['positions']), atoms)
                self.assertTrue(np.isfinite(data['positions']).all())
            self.assertEqual(meta['atoms'], atoms)
            basis = folder/'phase_basis.npz'
            self.assertEqual(hashlib.sha256(basis.read_bytes()).hexdigest(), meta['phase_basis_sha256'])
            self.assertEqual(hashlib.sha256((folder/'tmatrix.tl').read_bytes()).hexdigest(), meta['phase_file_sha256'])
            with np.load(basis) as data:
                self.assertTrue(all(np.isfinite(data[k]).all() for k in data.files))
                self.assertEqual(len(data['proto_indices']), atoms)
                calculated_order = max(sum(len(data[f'tl_{int(proto)-1}_{ie}'])**2 for proto in data['proto_indices']) for ie in range(len(meta['phase_basis_lengths'][0])))
                self.assertEqual(calculated_order, meta['matrix_order'])
            n, rhs = meta['matrix_order'], meta['nrhs']
            required = 8*n*n + 32*n*rhs + 320*MIB
            # Exact-budget tests use controlled free bytes, including virtual
            # capacities above this workstation's 4 GiB. Never allocate them.
            scenarios = [('empty',0),('1GiB',1024*MIB),('4GiB',4096*MIB),
                         ('one_byte_short',required-1),('exact_required',required)]
            for label, free in scenarios:
                expected = 'gpu' if n>=AUTO_GPU_MIN_ORDER and free>=required else 'cpu'
                with self.subTest(material=material, atoms=atoms, scenario=label), cuda_memory(free):
                    reason = self.assert_backend('auto', n, rhs, expected)
                    if expected == 'cpu':
                        with self.assertRaises(GPUBackendError):
                            select_backend('gpu', n, rhs)
                    records.append({'material':material,'atoms':atoms,'energy_eV':meta['energy_eV'],
                        'matrix_order':n,'nrhs':rhs,'scenario':label,'controlled_free_bytes':free,
                        'estimated_required_bytes':required,'selected':expected,'reason':reason})
            with self.subTest(material=material, scenario='configured_budget'), cuda_memory(required):
                self.assert_backend('auto', n, rhs, 'cpu', memory_limit_mb=1)
        print('LARGE_DISPATCH_CASES', json.dumps(records))
