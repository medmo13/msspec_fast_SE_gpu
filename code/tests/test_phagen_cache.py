"""Low-cost tests for explicit, fail-closed PHAGEN cache reuse."""

import importlib
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from ase import Atoms

from msspec.calculator import MSSPEC, _MSCALCULATOR
from msspec.phagen_cache import import_legacy_phagen_cache_manifest
from msspec.phagen_cache import normalized_input_digest, validate_phagen_cache
from msspec.phagen_cache import write_phagen_cache_manifest

calculator_module = importlib.import_module("msspec.calculator")


class FakePhagenIO:
    def __init__(self, content):
        self.content = content
        self.loaded = []

    def write_input_file(self, filename):
        Path(filename).write_text(self.content)
        return True

    def load_tl_file(self, filename):
        self.loaded.append(filename)

    def load_cluster_file(self, filename):
        self.loaded.append(filename)

    def load_prototypical_atoms(self, filename):
        self.loaded.append(filename)


class FakeCalculator:
    def __init__(self, folder, expected_input):
        self.tmp_folder = folder
        self.init_folder = os.getcwd()
        self.phagenio = FakePhagenIO(expected_input)
        self.tmatrix_parameters = type(
            "Parameters", (), {"potential": "muffin_tin"}
        )()


def create_cache(folder, input_content):
    input_folder = Path(folder, "input")
    output_folder = Path(folder, "output")
    input_folder.mkdir(parents=True)
    (output_folder / "div").mkdir(parents=True)
    (input_folder / "input.ms").write_text(input_content)
    for relative_path in (
        "tmatrix.tl", "tmatrix.rad", "cluster.clu", "div/molinpot3.out"
    ):
        filename = output_folder / relative_path
        filename.parent.mkdir(parents=True, exist_ok=True)
        filename.write_text("cached " + relative_path + "\n")
    write_phagen_cache_manifest(
        str(input_folder / "input.ms"), str(output_folder)
    )


class PhagenCacheTests(unittest.TestCase):
    def test_manifest_without_provenance_remains_usable(self):
        content = " &job\n energy=250\n c timestamp\nEND\n"
        with tempfile.TemporaryDirectory() as folder:
            create_cache(folder, content)
            manifest_file = Path(folder, "output/phagen_cache.json")
            manifest = json.loads(manifest_file.read_text())
            manifest.pop("provenance")
            manifest_file.write_text(json.dumps(manifest))
            calculator = FakeCalculator(folder, content)

            with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "1"}):
                with patch.object(
                    calculator_module, "do_phagen"
                ) as run_phagen:
                    _MSCALCULATOR.run_phagen(calculator)
            run_phagen.assert_not_called()

    def test_legacy_import_is_labeled_and_can_be_reused(self):
        content = " &job\n energy=250\n c timestamp\nEND\n"
        with tempfile.TemporaryDirectory() as folder:
            create_cache(folder, content)
            output_folder = Path(folder, "output")
            import_legacy_phagen_cache_manifest(
                str(Path(folder, "input/input.ms")), str(output_folder)
            )
            manifest = json.loads(
                (output_folder / "phagen_cache.json").read_text()
            )
            self.assertEqual(manifest["provenance"], "legacy_import_unverified")

            calculator = FakeCalculator(folder, content)
            with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "1"}):
                with patch.object(
                    calculator_module, "do_phagen"
                ) as run_phagen:
                    _MSCALCULATOR.run_phagen(calculator)
            run_phagen.assert_not_called()

    def test_fresh_phagen_run_records_verified_outputs(self):
        content = " &job\n energy=250\n c timestamp\nEND\n"
        with tempfile.TemporaryDirectory() as folder:
            Path(folder, "input").mkdir()
            output_folder = Path(folder, "output")
            (output_folder / "clus").mkdir(parents=True)
            (output_folder / "div").mkdir()
            calculator = FakeCalculator(folder, content)

            def fake_phagen():
                Path("clus/clus.out").write_text("cluster\n")
                Path("fort.35").write_text("tl\n")
                Path("fort.55").write_text("radial\n")
                Path("div/molinpot3.out").write_text("potential\n")

            with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "0"}):
                with patch.object(
                    calculator_module, "do_phagen", side_effect=fake_phagen
                ) as run_phagen:
                    _MSCALCULATOR.run_phagen(calculator)
            run_phagen.assert_called_once()
            self.assertTrue((output_folder / "phagen_cache.json").is_file())
            manifest = json.loads((output_folder / "phagen_cache.json").read_text())
            self.assertEqual(manifest["provenance"], "fresh_phagen_run")
            self.assertEqual(
                manifest["producer"]["library_path"],
                os.path.realpath(calculator_module.phagen_library.__file__),
            )

    def test_matching_cache_loads_outputs_without_running_phagen(self):
        cached = " &job\n energy=250\n c old timestamp\nEND\n"
        expected = " &job\n energy=250\n c new timestamp\nEND\n"
        with tempfile.TemporaryDirectory() as folder:
            create_cache(folder, cached)
            calculator = FakeCalculator(folder, expected)
            with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "1"}):
                with patch.object(calculator_module, "do_phagen") as run_phagen:
                    _MSCALCULATOR.run_phagen(calculator)
            run_phagen.assert_not_called()
            self.assertEqual(
                calculator.phagenio.loaded,
                ["tmatrix.tl", "cluster.clu", "div/molinpot3.out"],
            )

    def test_input_mismatch_fails_closed_without_running_phagen(self):
        cached = " &job\n energy=250\n c old timestamp\nEND\n"
        expected = " &job\n energy=251\n c new timestamp\nEND\n"
        with tempfile.TemporaryDirectory() as folder:
            create_cache(folder, cached)
            calculator = FakeCalculator(folder, expected)
            with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "1"}):
                with patch.object(calculator_module, "do_phagen") as run_phagen:
                    with self.assertRaisesRegex(RuntimeError, "does not match"):
                        _MSCALCULATOR.run_phagen(calculator)
            run_phagen.assert_not_called()
            self.assertEqual(os.getcwd(), calculator.init_folder)

    def test_tampered_output_fails_closed_without_running_phagen(self):
        content = " &job\n energy=250\n c timestamp\nEND\n"
        with tempfile.TemporaryDirectory() as folder:
            create_cache(folder, content)
            Path(folder, "output/tmatrix.tl").write_text("corrupt\n")
            calculator = FakeCalculator(folder, content)
            with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "1"}):
                with patch.object(calculator_module, "do_phagen") as run_phagen:
                    with self.assertRaisesRegex(RuntimeError, "failed manifest"):
                        _MSCALCULATOR.run_phagen(calculator)
            run_phagen.assert_not_called()

    def test_missing_manifest_fails_closed_without_running_phagen(self):
        content = " &job\n energy=250\n c timestamp\nEND\n"
        with tempfile.TemporaryDirectory() as folder:
            create_cache(folder, content)
            Path(folder, "output/phagen_cache.json").unlink()
            calculator = FakeCalculator(folder, content)
            with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "1"}):
                with patch.object(calculator_module, "do_phagen") as run_phagen:
                    with self.assertRaisesRegex(RuntimeError, "manifest is missing"):
                        _MSCALCULATOR.run_phagen(calculator)
            run_phagen.assert_not_called()


def create_parser_cache(calculator):
    """Small synthetic tables exercise real parsers, not scientific accuracy."""
    output = Path(calculator.tmp_folder, "output")
    (output / "div").mkdir()
    calculator.phagenio.write_input_file(
        filename=str(Path(calculator.tmp_folder, "input/input.ms"))
    )
    calculator.phagenio.nat = 2
    calculator.phagenio.ne = 1
    calculator.phagenio.ipot = 1
    calculator.phagenio.lmax_mode = 2
    channels = np.array([[0., 0., .1, .2], [1., 0., .2, .3], [2., 0., .3, .4]])
    calculator.phagenio.tl = [[channels.copy()], [channels.copy()]]
    calculator.phagenio.write_tl_file(str(output / "tmatrix.tl"))
    (output / "tmatrix.rad").write_text("synthetic radial cache\n")
    (output / "cluster.clu").write_text(
        "2\n1 Cu 29 0.0 0.0 0.0 1\n2 Cu 29 2.0 0.0 0.0 2\n"
    )
    (output / "div/molinpot3.out").write_text(
        "1 29 0.0 0.0 0.0 0\n2 29 3.77945225 0.0 0.0 0\n"
    )


class DerivedPhagenCacheTests(unittest.TestCase):
    def test_filtered_reuse_preserves_origin_and_original_hashes(self):
        # Regression: get_tmatrix formerly promoted legacy reuse to a fresh run.
        for origin in ("legacy_import_unverified", "fresh_phagen_run", None):
            with self.subTest(origin=origin), tempfile.TemporaryDirectory() as folder:
                calculator = MSSPEC(algorithm="inversion", folder=str(Path(folder, "calc")))
                cluster = Atoms("Cu2", positions=[[0, 0, 0], [2, 0, 0]])
                cluster.absorber = 0
                calculator.set_atoms(cluster)
                create_parser_cache(calculator)
                input_file = str(Path(calculator.tmp_folder, "input/input.ms"))
                output_folder = str(Path(calculator.tmp_folder, "output"))
                if origin == "legacy_import_unverified":
                    import_legacy_phagen_cache_manifest(input_file, output_folder)
                else:
                    write_phagen_cache_manifest(
                        input_file, output_folder,
                        producer_filename=calculator_module.phagen_library.__file__,
                    )
                manifest_file = Path(output_folder, "phagen_cache.json")
                original = json.loads(manifest_file.read_text())
                if origin is None:
                    original.pop("provenance")
                    manifest_file.write_text(json.dumps(original))
                original_hashes = original["outputs"]
                calculator.tmatrix_parameters.max_tl = {"Cu": 2}
                with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "1"}), patch.object(
                    calculator_module, "do_phagen",
                    side_effect=AssertionError("Reuse must not execute PHAGEN"),
                ):
                    calculator.get_tmatrix()
                    calculator.get_tmatrix()
                derived = validate_phagen_cache(
                    input_file, normalized_input_digest(input_file), output_folder
                )
                self.assertEqual(derived["provenance"], origin or "legacy_import_unverified")
                self.assertEqual(derived["source_outputs"], original_hashes)
                self.assertEqual(derived.get("producer"), original.get("producer"))
                self.assertEqual(derived["derivation"]["max_tl"], {"Cu": 2})
                self.assertNotEqual(derived["outputs"]["tmatrix.tl"], original_hashes["tmatrix.tl"])
                self.assertEqual([len(atom[0]) for atom in calculator.phagenio.tl], [2, 2])
                self.assertEqual(os.getcwd(), calculator.init_folder)
                calculator.tmatrix_parameters.max_tl = None
                with patch.dict(os.environ, {"MSSPEC_REUSE_PHAGEN": "1"}), patch.object(
                    calculator_module, "do_phagen",
                    side_effect=AssertionError("Reuse must not execute PHAGEN"),
                ):
                    with self.assertRaisesRegex(RuntimeError, "different basis settings"):
                        calculator.get_tmatrix()
                self.assertEqual(json.loads(manifest_file.read_text()), derived)
                Path(output_folder, "tmatrix.tl").write_text("tampered\n")
                with self.assertRaisesRegex(RuntimeError, "failed manifest"):
                    validate_phagen_cache(input_file, normalized_input_digest(input_file), output_folder)


class PhagenBackendMockGuardTests(unittest.TestCase):
    def test_cdll_mock_bypasses_phagen_caches(self):
        import ctypes
        from msspec import phagen_backend

        # Prime caches with real ctypes.CDLL first
        real_built = phagen_backend.phagen_gpu_is_built()
        self.assertIsInstance(real_built, bool)

        class FakeFn:
            def __init__(self, ret):
                self.ret = ret
                self.argtypes = None
                self.restype = None

            def __call__(self, *args):
                return self.ret

        class FakeLib:
            phagen_gpu_is_built = FakeFn(0)
            phagen_gpu_device_available = FakeFn(0)

        with patch.object(ctypes, "CDLL", return_value=FakeLib()) as mock_cdll:
            self.assertFalse(phagen_backend.phagen_gpu_is_built())
            self.assertFalse(phagen_backend.phagen_gpu_device_available())
            mock_cdll.assert_called()


if __name__ == "__main__":
    unittest.main()
