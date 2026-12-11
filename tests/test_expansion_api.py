"""Tests for zero-env-var Python API ergonomics of PED series expansion."""
import ctypes
import ctypes.util
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplcfg")

import numpy as np

GPU_ROOT = pathlib.Path(__file__).resolve().parents[1]
GPU_SRC = GPU_ROOT / "code" / "src"
ENUM_CSV = GPU_ROOT / "examples" / "reference" / "enumeration.csv"
PY_EXE = sys.executable

if str(GPU_SRC) not in sys.path:
    sys.path.insert(0, str(GPU_SRC))

WORKER_CODE = r"""
import ctypes
import ctypes.util
import json
import os
import sys
import numpy as np
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index

cfg = json.loads(sys.argv[1])
if cfg.get("allow_preset_env"):
    env_snap = {k: os.environ.get(k) for k in sorted(os.environ) if k.startswith("MSSPEC_EDGEDP")}
else:
    assert not any(k.startswith("MSSPEC_EDGEDP") for k in os.environ), (
        f"Unexpected MSSPEC_EDGEDP env vars present: "
        f"{[k for k in os.environ if k.startswith('MSSPEC_EDGEDP')]}"
    )

gomp = ctypes.CDLL(ctypes.util.find_library("gomp"))
gomp.omp_get_max_threads.restype = ctypes.c_int
omp_before = gomp.omp_get_max_threads()

cl = hemispherical_cluster(bulk("Cu", crystalstructure="fcc", a=3.615), planes=4, emitter_plane=2)
cl.absorber = get_atom_index(cl, 0, 0, 0)

calc = MSSPEC(
    spectroscopy="PED",
    algorithm=cfg.get("algorithm", "expansion"),
    folder=cfg["folder"],
    **cfg["init_kwargs"],
)
calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
calc.tmatrix_parameters.set_parameter("lmaxt", 12)
calc.calculation_parameters.set_parameter("RA_cutoff", 3)
calc.calculation_parameters.set_parameter("scattering_order", cfg.get("order", 4))
calc.set_atoms(cl)

th = np.linspace(-70.0, 70.0, 141)
for key, val in cfg.get("post_calc_params", {}).items():
    calc.calculation_parameters.set_parameter(key, val)

try:
    if cfg.get("action") == "energy_scan":
        res = calc.get_energy_scan(theta=0.0, phi=0.0, level="2p", kinetic_energy=cfg["ke"])
    else:
        res = calc.get_theta_scan(theta=th, phi=0.0, level="2p", kinetic_energy=297.0)
except Exception as exc:
    if cfg.get("expect_error"):
        print("ERR_JSON=" + json.dumps({"type": type(exc).__name__, "msg": str(exc)}))
        sys.exit(0)
    raise

assert not cfg.get("expect_error"), "Expected an error but calculation succeeded"
dset = res.get_last_dset()
cs = np.asarray(dset.cross_section, dtype=float)
np.save(cfg["out_npy"], cs)

omp_after = gomp.omp_get_max_threads()
assert omp_before == omp_after, f"OpenMP threads leaked: before={omp_before}, after={omp_after}"
if cfg.get("allow_preset_env"):
    env_after = {k: os.environ.get(k) for k in sorted(os.environ) if k.startswith("MSSPEC_EDGEDP")}
    assert env_snap == env_after, f"Preset env mutated: before={env_snap}, after={env_after}"
else:
    assert not any(k.startswith("MSSPEC_EDGEDP") or k.startswith("MSSPEC_PHAGEN_") for k in os.environ), (
        f"Env var leaked after calculation: "
        f"{[k for k in os.environ if k.startswith('MSSPEC_EDGEDP') or k.startswith('MSSPEC_PHAGEN_')]}"
    )

print("API_JSON=" + json.dumps({"resources": calc.resources, "omp_before": omp_before, "omp_after": omp_after}, default=str))
"""


def rel_err(a, b):
    peak = float(np.max(np.abs(b))) + 1e-30
    return float(np.max(np.abs(a - b))) / peak


def clean_env(extra=None):
    env = os.environ.copy()
    env["PYTHONPATH"] = str(GPU_SRC)
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    env["OPENBLAS_NUM_THREADS"] = "1"
    for k in list(env):
        if k.startswith("MSSPEC_EDGEDP") or k.startswith("MSSPEC_PHAGEN_") or k == "MSSPEC_REUSE_PHAGEN":
            env.pop(k)
    if extra:
        env.update(extra)
    return env


def run_api_worker(cfg, phagen_tpl=None, tmp_dir=None, extra_env=None):
    if phagen_tpl is not None and not pathlib.Path(cfg["folder"]).exists():
        shutil.copytree(phagen_tpl, cfg["folder"])
    proc = subprocess.run(
        [PY_EXE, "-c", WORKER_CODE, json.dumps(cfg)],
        env=clean_env(extra_env),
        capture_output=True,
        text=True,
        check=False,
    )
    full_log = proc.stdout + "\n" + proc.stderr
    if proc.returncode != 0:
        raise RuntimeError(f"API worker failed ({cfg['label']}):\n{full_log[-2500:]}")
    if cfg.get("expect_error"):
        for ln in proc.stdout.splitlines():
            if ln.startswith("ERR_JSON="):
                return None, json.loads(ln[len("ERR_JSON="):]), full_log
        raise RuntimeError(f"Expected ERR_JSON missing:\n{full_log}")
    for ln in proc.stdout.splitlines():
        if ln.startswith("API_JSON="):
            meta = json.loads(ln[len("API_JSON="):])
            return np.load(cfg["out_npy"]), meta, full_log
    raise RuntimeError(f"Missing API_JSON ({cfg['label']}):\n{full_log[-2000:]}")


def main():
    enum_ref = np.loadtxt(ENUM_CSV, delimiter=",", skiprows=1, usecols=1)
    assert len(enum_ref) == 141

    with tempfile.TemporaryDirectory(prefix="msspec_exp_api_") as tmp:
        tmp_p = pathlib.Path(tmp)

        # 1. Zero-env-var default: MSSPEC(spectroscopy='PED', algorithm='expansion', folder=...)
        f_default = tmp_p / "calc_default"
        cs_def, meta_def, log_def = run_api_worker(
            {"label": "default_auto", "folder": str(f_default), "init_kwargs": {}, "out_npy": str(tmp_p / "def.npy")}
        )
        res_def = meta_def["resources"]
        assert res_def["expansion_mode"] == "factorised", f"Expected factorised default, got {res_def}"
        assert res_def["backend"] == "gpu", f"Expected GPU default, got {res_def}"
        assert res_def["bond_cutoff"] is None
        assert "EDGEDP: ON (factorised) [GPU]" in log_def
        e_def = rel_err(cs_def, enum_ref)
        assert e_def < 1e-5, f"default_auto vs enumeration.csv err {e_def:.3e}"
        print(f"[PASS] zero-env default (auto -> gpu factorised)      | err={e_def:.2e}", flush=True)

        # Keep f_default as cached Cu50 PHAGEN template for remaining fast sub-checks
        # 2. Explicit backend='cpu', nthreads=4 (must run on CPU cleanly and restore libgomp threads)
        cs_cpu4, meta_cpu4, log_cpu4 = run_api_worker(
            {"label": "explicit_cpu_4th", "folder": str(tmp_p / "c_cpu4"),
             "init_kwargs": {"backend": "cpu", "nthreads": 4}, "out_npy": str(tmp_p / "cpu4.npy")},
            phagen_tpl=f_default,
        )
        assert meta_cpu4["resources"]["backend"] == "cpu"
        assert "EDGEDP GPU:" not in log_cpu4
        assert "EDGEDP: ON (factorised)," in log_cpu4
        e_cpu4 = rel_err(cs_cpu4, enum_ref)
        assert e_cpu4 < 1e-5, f"cpu4 err {e_cpu4:.3e}"
        print(f"[PASS] backend='cpu', nthreads=4 (no CUDA touched)     | err={e_cpu4:.2e}", flush=True)

        # 3. Explicit backend='gpu' works; with CUDA_VISIBLE_DEVICES=-1 raises GPUBackendError while backend='auto' falls back to CPU
        cs_gpu, meta_gpu, log_gpu = run_api_worker(
            {"label": "explicit_gpu", "folder": str(tmp_p / "c_gpu"),
             "init_kwargs": {"backend": "gpu"}, "out_npy": str(tmp_p / "gpu.npy")},
            phagen_tpl=f_default,
        )
        assert meta_gpu["resources"]["backend"] == "gpu"
        assert "EDGEDP: ON (factorised) [GPU]" in log_gpu
        assert rel_err(cs_gpu, enum_ref) < 1e-5

        _, err_nogpu, _ = run_api_worker(
            {"label": "gpu_no_device_err", "folder": str(tmp_p / "c_nogpu"),
             "init_kwargs": {"backend": "gpu"}, "out_npy": str(tmp_p / "nogpu.npy"), "expect_error": True},
            phagen_tpl=f_default,
            extra_env={"CUDA_VISIBLE_DEVICES": "-1"},
        )
        assert err_nogpu["type"] == "GPUBackendError", f"Expected GPUBackendError, got {err_nogpu}"

        cs_autofb, meta_autofb, log_autofb = run_api_worker(
            {"label": "auto_no_device_fallback", "folder": str(tmp_p / "c_autofb"),
             "init_kwargs": {"backend": "auto"}, "out_npy": str(tmp_p / "autofb.npy")},
            phagen_tpl=f_default,
            extra_env={"CUDA_VISIBLE_DEVICES": "-1"},
        )
        assert meta_autofb["resources"]["backend"] == "cpu"
        assert "EDGEDP: ON (factorised)," in log_autofb
        e_autofb = rel_err(cs_autofb, enum_ref)
        assert e_autofb < 1e-5
        print(f"[PASS] explicit GPU + CUDA_VISIBLE_DEVICES=-1 fallback | err={e_autofb:.2e}", flush=True)

        # 4. bond_cutoff=100.0 (constructor & dynamic), bond_cutoff=8.0 GPU vs CPU, bond_cutoff=0 reset
        cs_rc100_g, meta_rc100_g, log_rc100_g = run_api_worker(
            {"label": "rcut100_ctor_gpu", "folder": str(tmp_p / "c_rc100_g"),
             "init_kwargs": {"backend": "gpu", "bond_cutoff": 100.0}, "out_npy": str(tmp_p / "rc100g.npy")},
            phagen_tpl=f_default,
        )
        assert meta_rc100_g["resources"]["bond_cutoff"] == 100.0
        assert "[GPU sparse]" in log_rc100_g
        assert rel_err(cs_rc100_g, enum_ref) < 1e-5

        cs_rc100_dyn, meta_rc100_dyn, log_rc100_dyn = run_api_worker(
            {"label": "rcut100_dyn_cpu", "folder": str(tmp_p / "c_rc100_c"),
             "init_kwargs": {"backend": "cpu"},
             "post_calc_params": {"bond_cutoff": 100.0},
             "out_npy": str(tmp_p / "rc100c.npy")},
            phagen_tpl=f_default,
        )
        assert meta_rc100_dyn["resources"]["bond_cutoff"] == 100.0
        assert "[CPU sparse]" in log_rc100_dyn
        assert rel_err(cs_rc100_dyn, enum_ref) < 1e-5

        cs_rc8_g, _, log_rc8_g = run_api_worker(
            {"label": "rcut8_gpu", "folder": str(tmp_p / "c_rc8_g"),
             "init_kwargs": {"backend": "gpu", "bond_cutoff": 8.0}, "out_npy": str(tmp_p / "rc8g.npy")},
            phagen_tpl=f_default,
        )
        cs_rc8_c, _, log_rc8_c = run_api_worker(
            {"label": "rcut8_cpu", "folder": str(tmp_p / "c_rc8_c"),
             "init_kwargs": {"backend": "cpu", "bond_cutoff": 8.0}, "out_npy": str(tmp_p / "rc8c.npy")},
            phagen_tpl=f_default,
        )
        assert "[GPU sparse]" in log_rc8_g and "[CPU sparse]" in log_rc8_c
        e_rc8 = rel_err(cs_rc8_g, cs_rc8_c)
        assert e_rc8 < 1e-5, f"bond_cutoff=8 GPU vs CPU err {e_rc8:.3e}"

        cs_rc0, meta_rc0, log_rc0 = run_api_worker(
            {"label": "rcut0_reset", "folder": str(tmp_p / "c_rc0"),
             "init_kwargs": {"backend": "gpu", "bond_cutoff": 10.0},
             "post_calc_params": {"bond_cutoff": 0},
             "out_npy": str(tmp_p / "rc0.npy")},
            phagen_tpl=f_default,
        )
        assert meta_rc0["resources"]["bond_cutoff"] is None
        assert "SPARSE" not in log_rc0 and "EDGEDP: ON (factorised) [GPU]" in log_rc0
        assert rel_err(cs_rc0, enum_ref) < 1e-5
        print(f"[PASS] bond_cutoff (100/8/0 ctor + dynamic reset)   | R=8 err={e_rc8:.2e}", flush=True)

        # 5. expansion_mode='enumeration', 'unfactorised' & alias 'edgedp' with zero env vars
        cs_enum, meta_enum, log_enum = run_api_worker(
            {"label": "mode_enum", "folder": str(tmp_p / "c_enum"),
             "init_kwargs": {"expansion_mode": "enumeration"}, "out_npy": str(tmp_p / "enum.npy")},
            phagen_tpl=f_default,
        )
        assert meta_enum["resources"]["expansion_mode"] == "enumeration"
        assert meta_enum["resources"]["variant"] == "expansion_enumeration"
        assert meta_enum["resources"]["backend"] == "cpu"
        assert "EDGEDP: OFF" in log_enum
        e_enum = rel_err(cs_enum, enum_ref)
        assert e_enum < 1e-5

        cs_dp, meta_dp, log_dp = run_api_worker(
            {"label": "mode_unfactorised", "folder": str(tmp_p / "c_dp"),
             "init_kwargs": {"expansion_mode": "unfactorised"}, "out_npy": str(tmp_p / "dp.npy")},
            phagen_tpl=f_default,
        )
        assert meta_dp["resources"]["expansion_mode"] == "unfactorised"
        assert meta_dp["resources"]["variant"] == "expansion_unfactorised_cpu"
        assert meta_dp["resources"]["backend"] == "cpu"
        assert "EDGEDP: ON, atoms " in log_dp and "EDGEDP: ON (factorised)" not in log_dp
        e_dp = rel_err(cs_dp, enum_ref)
        assert e_dp < 1e-5

        from msspec.calculator import MSSPEC

        c_alias = MSSPEC(spectroscopy="PED", algorithm="expansion",
                         expansion_mode="edgedp", folder=str(tmp_p / "c_alias"))
        assert c_alias.calculation_parameters.expansion_mode == "unfactorised"
        print(f"[PASS] expansion_mode='enumeration' & 'unfactorised' | err={max(e_enum, e_dp):.2e}", flush=True)

        # 6. gpu_memory_limit_mb and invalid constructor arguments
        cs_lim, meta_lim, _ = run_api_worker(
            {"label": "gpu_mem_lim_500", "folder": str(tmp_p / "c_lim"),
             "init_kwargs": {"backend": "gpu", "gpu_memory_limit_mb": 500}, "out_npy": str(tmp_p / "lim.npy")},
            phagen_tpl=f_default,
        )
        assert meta_lim["resources"]["gpu_memory_limit_mb"] == 500
        assert rel_err(cs_lim, enum_ref) < 1e-5

        invalid_cases = [
            {"expansion_mode": "bad"},
            {"bond_cutoff": -1},
            {"bond_cutoff": True},
            {"nthreads": 0},
            {"nthreads": True},
            {"backend": "invalid"},
            {"backend": "gpu", "expansion_mode": "enumeration"},
            {"backend": "gpu", "expansion_mode": "unfactorised"},
            {"backend": "gpu", "expansion_mode": "edgedp"},
            {"bond_cutoff": 8.0, "expansion_mode": "enumeration"},
            {"bond_cutoff": 8.0, "expansion_mode": "unfactorised"},
            {"bond_cutoff": 8.0, "expansion_mode": "edgedp"},
        ]
        for kw in invalid_cases:
            try:
                MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(tmp_p / "inv"), **kw)
            except ValueError:
                pass
            else:
                raise AssertionError(f"Expected ValueError for kwargs={kw}")
        print("[PASS] gpu_memory_limit_mb & invalid argument validation", flush=True)

        # 7. Unambiguous family-prefixed algorithm= presets (expansion_* & inversion_*)
        cs_v_enum, meta_v_enum, log_v_enum = run_api_worker(
            {"label": "alg_expansion_enumeration", "folder": str(tmp_p / "v_enum"),
             "algorithm": "expansion_enumeration", "init_kwargs": {},
             "allow_preset_env": True, "out_npy": str(tmp_p / "v_enum.npy")},
            phagen_tpl=f_default,
            extra_env={"MSSPEC_EDGEDP": "1", "MSSPEC_EDGEDP_FACT": "1"},
        )
        assert meta_v_enum["resources"]["variant"] == "expansion_enumeration"
        assert meta_v_enum["resources"]["backend"] == "cpu"
        assert "EDGEDP: OFF" in log_v_enum
        assert rel_err(cs_v_enum, enum_ref) < 1e-5

        for alg_dp in ("expansion_unfactorised_cpu", "expansion_unfactorised"):
            cs_v_dp, meta_v_dp, log_v_dp = run_api_worker(
                {"label": f"alg_{alg_dp}", "folder": str(tmp_p / f"v_{alg_dp}"),
                 "algorithm": alg_dp, "init_kwargs": {},
                 "allow_preset_env": True, "out_npy": str(tmp_p / f"v_{alg_dp}.npy")},
                phagen_tpl=f_default,
                extra_env={"MSSPEC_EDGEDP": "0"},
            )
            assert meta_v_dp["resources"]["variant"] == "expansion_unfactorised_cpu"
            assert meta_v_dp["resources"]["backend"] == "cpu"
            assert "EDGEDP: ON, atoms " in log_v_dp and "EDGEDP: ON (factorised)" not in log_v_dp
            assert rel_err(cs_v_dp, enum_ref) < 1e-5

        for alg_fc in ("expansion_factorised_cpu", "expansion_factorized_cpu"):
            cs_v_fc, meta_v_fc, log_v_fc = run_api_worker(
                {"label": f"alg_{alg_fc}", "folder": str(tmp_p / f"v_{alg_fc}"),
                 "algorithm": alg_fc, "init_kwargs": {},
                 "allow_preset_env": True, "out_npy": str(tmp_p / f"v_{alg_fc}.npy")},
                phagen_tpl=f_default,
                extra_env={"MSSPEC_EDGEDP_RCUT": "8.0", "MSSPEC_EDGEDP_GPU": "1"},
            )
            assert meta_v_fc["resources"]["variant"] == "expansion_factorised_cpu"
            assert meta_v_fc["resources"]["backend"] == "cpu"
            assert meta_v_fc["resources"]["bond_cutoff"] is None
            assert "EDGEDP: ON (factorised)," in log_v_fc
            assert rel_err(cs_v_fc, enum_ref) < 1e-5

        cs_v_fg, meta_v_fg, log_v_fg = run_api_worker(
            {"label": "alg_expansion_factorised_gpu", "folder": str(tmp_p / "v_fg"),
             "algorithm": "expansion_factorised_gpu", "init_kwargs": {},
             "allow_preset_env": True, "out_npy": str(tmp_p / "v_fg.npy")},
            phagen_tpl=f_default,
            extra_env={"MSSPEC_EDGEDP_RCUT": "8.0", "MSSPEC_EDGEDP_GPU": "0"},
        )
        assert meta_v_fg["resources"]["variant"] == "expansion_factorised_gpu"
        assert meta_v_fg["resources"]["backend"] == "gpu"
        assert meta_v_fg["resources"]["bond_cutoff"] is None
        assert "EDGEDP: ON (factorised) [GPU]" in log_v_fg
        assert rel_err(cs_v_fg, enum_ref) < 1e-5

        cs_v_sc, meta_v_sc, log_v_sc = run_api_worker(
            {"label": "alg_expansion_factorised_sparse_cpu", "folder": str(tmp_p / "v_sc"),
             "algorithm": "expansion_factorised_sparse_cpu", "init_kwargs": {},
             "out_npy": str(tmp_p / "v_sc.npy")},
            phagen_tpl=f_default,
        )
        assert meta_v_sc["resources"]["variant"] == "expansion_factorised_sparse_cpu"
        assert meta_v_sc["resources"]["backend"] == "cpu"
        assert meta_v_sc["resources"]["bond_cutoff"] == 10.0
        assert "[CPU sparse]" in log_v_sc

        cs_v_sc100, meta_v_sc100, log_v_sc100 = run_api_worker(
            {"label": "alg_expansion_factorised_sparse_cpu_100", "folder": str(tmp_p / "v_sc100"),
             "algorithm": "expansion_factorised_sparse_cpu", "init_kwargs": {"bond_cutoff": 100.0},
             "out_npy": str(tmp_p / "v_sc100.npy")},
            phagen_tpl=f_default,
        )
        assert meta_v_sc100["resources"]["variant"] == "expansion_factorised_sparse_cpu"
        assert meta_v_sc100["resources"]["bond_cutoff"] == 100.0
        assert "[CPU sparse]" in log_v_sc100
        assert rel_err(cs_v_sc100, enum_ref) < 1e-5

        cs_v_sg, meta_v_sg, log_v_sg = run_api_worker(
            {"label": "alg_expansion_factorised_sparse_gpu", "folder": str(tmp_p / "v_sg"),
             "algorithm": "expansion_factorised_sparse_gpu", "init_kwargs": {},
             "out_npy": str(tmp_p / "v_sg.npy")},
            phagen_tpl=f_default,
        )
        assert meta_v_sg["resources"]["variant"] == "expansion_factorised_sparse_gpu"
        assert meta_v_sg["resources"]["backend"] == "gpu"
        assert meta_v_sg["resources"]["bond_cutoff"] == 10.0
        assert "[GPU sparse]" in log_v_sg
        e_sparse_pair = rel_err(cs_v_sg, cs_v_sc)
        assert e_sparse_pair < 1e-5, f"sparse_gpu vs sparse_cpu err {e_sparse_pair:.3e}"

        _, err_sg_nogpu, _ = run_api_worker(
            {"label": "alg_expansion_factorised_sparse_gpu_nogpu", "folder": str(tmp_p / "v_sg_nogpu"),
             "algorithm": "expansion_factorised_sparse_gpu", "init_kwargs": {},
             "expect_error": True, "out_npy": str(tmp_p / "v_sg_nogpu.npy")},
            phagen_tpl=f_default,
            extra_env={"CUDA_VISIBLE_DEVICES": "-1"},
        )
        assert err_sg_nogpu["type"] == "GPUBackendError", f"Expected GPUBackendError, got {err_sg_nogpu}"

        cs_v_sauto, meta_v_sauto, log_v_sauto = run_api_worker(
            {"label": "alg_expansion_factorised_sparse_auto_fb", "folder": str(tmp_p / "v_sauto"),
             "algorithm": "expansion_factorised_sparse", "init_kwargs": {},
             "out_npy": str(tmp_p / "v_sauto.npy")},
            phagen_tpl=f_default,
            extra_env={"CUDA_VISIBLE_DEVICES": "-1"},
        )
        assert meta_v_sauto["resources"]["variant"] == "expansion_factorised_sparse_cpu"
        assert meta_v_sauto["resources"]["backend"] == "cpu"
        assert meta_v_sauto["resources"]["bond_cutoff"] == 10.0
        assert "[CPU sparse]" in log_v_sauto
        assert rel_err(cs_v_sauto, cs_v_sc) < 1e-5

        for dyn_mode in ("factorised_sparse", "sparse"):
            cs_v_dynsp, meta_v_dynsp, log_v_dynsp = run_api_worker(
                {"label": f"dyn_mode_{dyn_mode}", "folder": str(tmp_p / f"v_dynsp_{dyn_mode}"),
                 "algorithm": "expansion", "init_kwargs": {},
                 "post_calc_params": {"expansion_mode": dyn_mode},
                 "out_npy": str(tmp_p / f"v_dynsp_{dyn_mode}.npy")},
                phagen_tpl=f_default,
            )
            assert meta_v_dynsp["resources"]["variant"] == "expansion_factorised_sparse_gpu"
            assert meta_v_dynsp["resources"]["bond_cutoff"] == 10.0
            assert "[GPU sparse]" in log_v_dynsp
            assert rel_err(cs_v_dynsp, cs_v_sg) < 1e-5

        c_inv_cpu = MSSPEC(spectroscopy="PED", algorithm="inversion_cpu", folder=str(tmp_p / "inv_c"))
        assert c_inv_cpu.global_parameters.algorithm == "inversion"
        assert c_inv_cpu.backend == "cpu"
        c_inv_gpu = MSSPEC(spectroscopy="PED", algorithm="inversion_gpu", folder=str(tmp_p / "inv_g"))
        assert c_inv_gpu.global_parameters.algorithm == "inversion"
        assert c_inv_gpu.backend == "gpu"

        ambiguous_bare_names = [
            "enumeration",
            "edgedp",
            "dense",
            "dense_cpu",
            "dense_gpu",
            "sparse",
            "sparse_cpu",
            "sparse_gpu",
            "factorised",
            "factorised_cpu",
            "factorised_gpu",
        ]
        for bare in ambiguous_bare_names:
            try:
                MSSPEC(spectroscopy="PED", algorithm=bare, folder=str(tmp_p / "bare"))
            except ValueError:
                pass
            else:
                raise AssertionError(f"Expected ValueError rejecting ambiguous bare algorithm={bare!r}")

        preset_invalid = [
            {"spectroscopy": "PED", "algorithm": "expansion_factorised_cpu", "backend": "gpu"},
            {"spectroscopy": "PED", "algorithm": "expansion_factorised_cpu", "bond_cutoff": 8.0},
            {"spectroscopy": "PED", "algorithm": "expansion_factorised_sparse_gpu", "bond_cutoff": 0},
            {"spectroscopy": "PED", "algorithm": "expansion_enumeration", "backend": "gpu"},
            {"spectroscopy": "PED", "algorithm": "unknown"},
            {"spectroscopy": "EIG", "algorithm": "expansion_factorised_gpu"},
        ]
        for kw in preset_invalid:
            try:
                MSSPEC(folder=str(tmp_p / "pinv"), **kw)
            except ValueError:
                pass
            else:
                raise AssertionError(f"Expected ValueError for kwargs={kw}")

        print(f"[PASS] unambiguous expansion_* & inversion_* presets  | sparse err={e_sparse_pair:.2e}", flush=True)

        # Validate PHAGEN precision & hybrid backend options + aliases
        for prec_in, prec_exp in [
            ("double", "double"),
            ("fp64", "double"),
            ("mixed", "mixed"),
            ("single", "single"),
            ("fp32", "single"),
        ]:
            c_ok = MSSPEC(spectroscopy="PED", algorithm="expansion", phagen_precision=prec_in, folder=str(tmp_p / f"p_{prec_in}"))
            assert c_ok.phagen_precision == prec_exp, (prec_in, c_ok.phagen_precision)

        c_hyb = MSSPEC(spectroscopy="PED", algorithm="expansion", backend="cpu+gpu", folder=str(tmp_p / "hyb_alias"))
        assert c_hyb.backend == "hybrid", c_hyb.backend
        c_phhyb = MSSPEC(spectroscopy="PED", algorithm="expansion_factorised_sparse_gpu", phagen_backend="cpu+gpu", folder=str(tmp_p / "ph_hyb_alias"))
        assert c_phhyb.phagen_backend == "hybrid", c_phhyb.phagen_backend

        for kw in (
            {"spectroscopy": "PED", "algorithm": "expansion", "phagen_precision": "quad"},
            {"spectroscopy": "PED", "algorithm": "expansion", "phagen_precision": 32},
            {"spectroscopy": "PED", "algorithm": "expansion", "phagen_backend": "tpu"},
            {"spectroscopy": "PED", "algorithm": "expansion", "backend": "tpu"},
            {"spectroscopy": "PED", "algorithm": "expansion", "backend": "hybrid", "spinpol": True},
            {"spectroscopy": "PED", "algorithm": "expansion_enumeration", "backend": "hybrid"},
        ):
            try:
                MSSPEC(folder=str(tmp_p / "ph_inv"), **kw)
            except ValueError:
                pass
            else:
                raise AssertionError(f"Expected ValueError for kwargs={kw}")

        # Precision-aware PHAGEN cache reuse & invalidation check
        cache_dir = str(tmp_p / "ph_prec_cache")
        cs_s1, m_s1, _ = run_api_worker(
            {
                "label": "ph_cache_s1",
                "algorithm": "expansion_factorised_gpu",
                "folder": cache_dir,
                "init_kwargs": {"phagen_precision": "single", "nthreads": 2},
                "out_npy": str(tmp_p / "cache_s1.npy"),
            },
            extra_env={"MSSPEC_REUSE_PHAGEN": "auto"},
        )
        assert m_s1["resources"]["phagen_precision"] == "single"
        assert m_s1["resources"]["phagen_cache_reused"] is False

        cs_s2, m_s2, _ = run_api_worker(
            {
                "label": "ph_cache_s2",
                "algorithm": "expansion_factorised_gpu",
                "folder": cache_dir,
                "init_kwargs": {"phagen_precision": "single", "nthreads": 2},
                "out_npy": str(tmp_p / "cache_s2.npy"),
            },
            extra_env={"MSSPEC_REUSE_PHAGEN": "auto"},
        )
        assert m_s2["resources"]["phagen_precision"] == "single"
        assert m_s2["resources"]["phagen_cache_reused"] is True
        assert rel_err(cs_s2, cs_s1) == 0.0

        cs_m1, m_m1, _ = run_api_worker(
            {
                "label": "ph_cache_m1",
                "algorithm": "expansion_factorised_gpu",
                "folder": cache_dir,
                "init_kwargs": {"phagen_precision": "mixed", "nthreads": 2},
                "out_npy": str(tmp_p / "cache_m1.npy"),
            },
            extra_env={"MSSPEC_REUSE_PHAGEN": "auto"},
        )
        assert m_m1["resources"]["phagen_precision"] == "mixed"
        assert m_m1["resources"]["phagen_cache_reused"] is False
        assert rel_err(cs_m1, enum_ref) < 1e-5

        # Hybrid CPU+GPU PHAGEN co-execution telemetry check
        cs_hyb, m_hyb, _ = run_api_worker(
            {
                "label": "ph_hyb_run",
                "algorithm": "expansion_factorised_gpu",
                "folder": str(tmp_p / "hyb_run"),
                "init_kwargs": {"phagen_backend": "hybrid", "phagen_precision": "mixed", "nthreads": 4},
                "out_npy": str(tmp_p / "hyb_run.npy"),
            }
        )
        assert m_hyb["resources"]["phagen_backend"] == "hybrid", m_hyb["resources"]
        assert m_hyb["resources"]["phagen_native_backend"] in ("hybrid", "gpu", "cpu"), m_hyb["resources"]
        assert m_hyb["resources"]["phagen_molpot_gpu_envs"] > 0, m_hyb["resources"]
        assert m_hyb["resources"]["phagen_molpot_cpu_envs"] > 0, m_hyb["resources"]
        assert float(m_hyb["resources"]["phagen_gpu_vram_mb"]) > 0.0, m_hyb["resources"]
        assert float(m_hyb["resources"]["phagen_host_rss_mb"]) > 0.0, m_hyb["resources"]
        assert rel_err(cs_hyb, enum_ref) < 1e-5

        # Smart 'auto' dispatch checks (backend='auto', nthreads=4):
        #  - Small Cu50 SE in 'mixed' -> 'cpu' (avoids kernel/1:64 FP64 overhead)
        #  - Small Cu50 SE in 'single' -> 'gpu' (FP32 pipeline is fastest)
        #  - Cu50 NE=51 in 'mixed' -> 'hybrid' (est_tasks=612 >= 512, nthreads=4 >= 2)
        _, m_auto_mix, _ = run_api_worker(
            {
                "label": "smart_auto_cu50_mixed",
                "algorithm": "expansion",
                "folder": str(tmp_p / "auto_cu50_mix"),
                "init_kwargs": {"backend": "auto", "phagen_precision": "mixed", "nthreads": 4},
                "out_npy": str(tmp_p / "auto_mix.npy"),
            }
        )
        assert m_auto_mix["resources"]["phagen_backend"] == "cpu", m_auto_mix["resources"]
        assert m_auto_mix["resources"]["phagen_backend_requested"] == "auto"

        _, m_auto_sgl, _ = run_api_worker(
            {
                "label": "smart_auto_cu50_single",
                "algorithm": "expansion",
                "folder": str(tmp_p / "auto_cu50_sgl"),
                "init_kwargs": {"backend": "auto", "phagen_precision": "single", "nthreads": 4},
                "out_npy": str(tmp_p / "auto_sgl.npy"),
            }
        )
        assert m_auto_sgl["resources"]["phagen_backend"] == "gpu", m_auto_sgl["resources"]
        assert float(m_auto_sgl["resources"]["phagen_gpu_vram_mb"]) > 0.0

        _, m_auto_ne51, _ = run_api_worker(
            {
                "label": "smart_auto_cu50_ne51_mixed",
                "algorithm": "expansion",
                "folder": str(tmp_p / "auto_cu50_ne51"),
                "action": "energy_scan",
                "ke": [68.0, 408.0, 51],
                "init_kwargs": {"backend": "auto", "phagen_precision": "mixed", "nthreads": 4},
                "out_npy": str(tmp_p / "auto_ne51.npy"),
            }
        )
        assert m_auto_ne51["resources"]["phagen_backend"] == "hybrid", m_auto_ne51["resources"]
        assert m_auto_ne51["resources"]["phagen_continuum_gpu_tasks"] > 0, m_auto_ne51["resources"]
        assert m_auto_ne51["resources"]["phagen_continuum_cpu_tasks"] > 0, m_auto_ne51["resources"]
        print("[PASS] PHAGEN precision, Smart auto, VRAM/RSS telemetry, cache & hybrid API", flush=True)

    print("\nALL EXPANSION PYTHON API TESTS PASSED!")


if __name__ == "__main__":
    main()
