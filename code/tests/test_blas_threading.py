"""Tests for the optional per-calculation OpenBLAS thread limit."""

import ctypes
import ctypes.util
import unittest

from msspec._blas import openblas_threads


class OpenBLASThreadLimitTests(unittest.TestCase):
    def test_thread_limit_applies_during_context_and_restores_afterward(self):
        library_name = ctypes.util.find_library("openblas")
        self.assertIsNotNone(library_name)
        library = ctypes.CDLL(library_name)
        library.openblas_get_num_threads.restype = ctypes.c_int
        library.openblas_set_num_threads.argtypes = [ctypes.c_int]
        previous = library.openblas_get_num_threads()

        with openblas_threads(3):
            self.assertEqual(library.openblas_get_num_threads(), 3)

        self.assertEqual(library.openblas_get_num_threads(), previous)

    def test_invalid_thread_limit_is_rejected(self):
        for value in (0, -1, True, 2.5, "4"):
            with self.subTest(value=value):
                with self.assertRaises(ValueError):
                    with openblas_threads(value):
                        pass


if __name__ == "__main__":
    unittest.main()
