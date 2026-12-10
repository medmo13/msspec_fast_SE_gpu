"""Clean head-to-head CPU (default-env & OB=1) + GPU + FACT parity benchmark."""
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

GPU_ROOT = pathlib.Path(__file__).resolve().parents[1]
FACT_ROOT = GPU_ROOT.parent / "msspec_fast_SE_fact"
GPU_SRC = GPU_ROOT / "code" / "src"
FACT_SRC = FACT_ROOT / "code" / "src"
THIS_DIR = pathlib.Path(__file__).resolve().parent
BASELINE_JSON = THIS_DIR / "bench_results_v2_baseline.json"
OUT_JSON = THIS_DIR / "bench_results.json"

PY_EXE = sys.executable

PHAGEN_PREP_SCRIPT = r"""
import json, sys, time
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index

cfg = json.loads(sys.argv[1])
cl = hemispherical_cluster(bulk("Cu", crystalstructure="fcc", a=3.615),
                           planes=cfg["planes"], emitter_plane=cfg["emitter_plane"])
cl.absorber = get_atom_index(cl, 0, 0, 0)
calc = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=cfg["folder"])
calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
calc.tmatrix_parameters.set_parameter("lmaxt", 12)
calc.calculation_parameters.set_parameter("RA_cutoff", 3)
calc.calculation_parameters.set_parameter("scattering_order", 6)
calc.calculation_parameters.set_parameter("vibrational_damping", "averaged_tl")
calc.calculation_parameters.set_parameter("use_debye_model", True)
calc.calculation_parameters.set_parameter("temperature", 300.0)
calc.scan_parameters.set_parameter("kinetic_energy", 297.0)
calc.spectroscopy_parameters.set_parameter("level", "2p")
calc.set_atoms(cl)
t0 = time.perf_counter()
calc.get_tmatrix()
t_phagen = time.perf_counter() - t0
print(json.dumps({"natoms": len(cl), "t_phagen": t_phagen}))
"""

SOLVER_WORKER_SCRIPT = r"""
import json, resource, sys
import numpy as np
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index

cfg = json.loads(sys.argv[1])
cl = hemispherical_cluster(bulk("Cu", crystalstructure="fcc", a=3.615),
                           planes=cfg["planes"], emitter_plane=cfg["emitter_plane"])
cl.absorber = get_atom_index(cl, 0, 0, 0)
calc = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=cfg["folder"])
calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
calc.tmatrix_parameters.set_parameter("lmaxt", 12)
calc.calculation_parameters.set_parameter("RA_cutoff", 3)
calc.calculation_parameters.set_parameter("scattering_order", cfg["order"])
calc.calculation_parameters.set_parameter("vibrational_damping", "averaged_tl")
calc.calculation_parameters.set_parameter("use_debye_model", True)
calc.calculation_parameters.set_parameter("temperature", 300.0)
calc.set_atoms(cl)

if cfg["scan"] == "theta":
    th = np.linspace(-70.0, 70.0, 141)
    res = calc.get_theta_scan(theta=th, phi=0.0, level="2p", kinetic_energy=297.0)
elif cfg["scan"] == "theta_phi":
    th = np.linspace(0.0, 80.0, 41)
    ph = np.linspace(0.0, 358.0, 180)
    res = calc.get_theta_phi_scan(theta=th, phi=ph, level="2p", kinetic_energy=297.0)
else:
    raise ValueError(cfg["scan"])

dset = res.get_last_dset()
cs = np.asarray(dset.cross_section, dtype=float).copy()
np.save(cfg["out_npy"], cs)

t_cold = float(calc.resources["spec_time"])
t_warm = t_cold
if cfg.get("measure_warm", False):
    calc.run_spec()
    t_warm = float(calc.resources["spec_time"])

rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
print("BENCH_JSON=" + json.dumps({
    "natoms": len(cl),
    "npts": int(len(cs)),
    "t_spec_cold": t_cold,
    "t_spec_warm": t_warm,
    "rss_mb": rss_mb,
}))
"""


def parse_edgedp_logs(log):
    timings = re.findall(
        r"EDGEDP: seconds geom,bond factors,S1,recur\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)",
        log,
    )
    gpu_lines = re.findall(
        r"EDGEDP GPU:\s*(.+?)\s*\(([0-9.]+)\s+MB VRAM of\s+([0-9.]+)\s+MB free,\s*(.+?),\s*gpu_bonds\s+([0-9.]+)\s+ms\)",
        log,
    )
    blas_m = re.findall(r"EDGEDP: FACTORISED,.*?BLAS\s+([TF])\s+DIRECT\s+([TF])", log)
    is_gpu = "EDGEDP: ON (factorised) [GPU]" in log
    stages = [
        {
            "t_geom": float(geom),
            "t_bond": float(bond),
            "t_s1": float(s1),
            "t_recur": float(rec),
        }
        for geom, bond, s1, rec in timings
    ]
    gpu_info = None
    if gpu_lines:
        dev, vram_mb, free_mb, modes_str, gb_ms = gpu_lines[-1]
        gpu_info = {
            "device": dev.strip(),
            "vram_mb": float(vram_mb),
            "free_mb": float(free_mb),
            "modes": modes_str.strip(),
            "low_vram_2buf": "2-buf low-VRAM" in modes_str,
            "gpu_bonds_ms": float(gb_ms),
        }
    blas_used = (blas_m[-1][0] == "T") if blas_m else None
    return is_gpu, stages, gpu_info, blas_used


def prepare_phagen(base_tmp, planes, emitter_plane):
    f_cache = base_tmp / f"phagen_p{planes}_e{emitter_plane}"
    env = os.environ.copy()
    env["PYTHONPATH"] = str(GPU_SRC)
    env["OMP_NUM_THREADS"] = "8"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    cfg = {"planes": planes, "emitter_plane": emitter_plane, "folder": str(f_cache)}
    proc = subprocess.run(
        [PY_EXE, "-c", PHAGEN_PREP_SCRIPT, json.dumps(cfg)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"PHAGEN prep failed p={planes} e={emitter_plane}:\n{proc.stderr[-1500:]}"
        )
    last = [ln for ln in proc.stdout.splitlines() if ln.strip().startswith("{")][-1]
    meta = json.loads(last)
    return f_cache, meta["natoms"], float(meta["t_phagen"])


def run_solver(
    phagen_cache,
    work_dir,
    pythonpath,
    planes,
    emitter_plane,
    order,
    scan,
    threads,
    gpu_flag,
    openblas_threads="1",
    measure_warm=False,
):
    if work_dir.exists():
        shutil.rmtree(work_dir)
    shutil.copytree(phagen_cache, work_dir)
    out_npy = work_dir / "cs.npy"
    env = os.environ.copy()
    env["PYTHONPATH"] = str(pythonpath)
    env["OMP_NUM_THREADS"] = str(threads)
    if openblas_threads is None:
        env.pop("OPENBLAS_NUM_THREADS", None)
    else:
        env["OPENBLAS_NUM_THREADS"] = str(openblas_threads)
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    env["MSSPEC_EDGEDP"] = "1"
    env["MSSPEC_EDGEDP_FACT"] = "1"
    env["MSSPEC_REUSE_PHAGEN"] = "1"
    env["MSSPEC_EDGEDP_GPU"] = "1" if gpu_flag else "0"
    env.pop("MSSPEC_EDGEDP_GPU_MAXGB", None)
    env.pop("MSSPEC_EDGEDP_ORDER_AMP", None)
    env.pop("MSSPEC_EDGEDP_BLAS", None)

    cfg = {
        "planes": planes,
        "emitter_plane": emitter_plane,
        "folder": str(work_dir),
        "order": order,
        "scan": scan,
        "out_npy": str(out_npy),
        "measure_warm": measure_warm,
    }
    proc = subprocess.run(
        [PY_EXE, "-c", SOLVER_WORKER_SCRIPT, json.dumps(cfg)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Solver failed (p={planes}, n={order}, scan={scan}, th={threads}, gpu={gpu_flag}, ob={openblas_threads}):\n"
            f"STDOUT:\n{proc.stdout[-2000:]}\nSTDERR:\n{proc.stderr[-2000:]}"
        )
    full_log = proc.stdout + "\n" + proc.stderr
    m = re.search(r"BENCH_JSON=(\{.*\})", full_log)
    if not m:
        raise RuntimeError(f"Missing BENCH_JSON in output:\n{full_log[-1500:]}")
    info = json.loads(m.group(1))
    cs = np.load(out_npy)
    is_gpu, stages, gpu_info, blas_used = parse_edgedp_logs(full_log)
    if gpu_flag:
        assert is_gpu, f"Expected GPU mode but fell back to CPU!\n{full_log[-1500:]}"
    else:
        assert not is_gpu, f"Expected CPU mode but ran on GPU!\n{full_log[-1500:]}"

    stage_cold = stages[0] if stages else {}
    stage_warm = stages[-1] if stages else {}
    if stage_cold:
        stage_cold = dict(
            stage_cold,
            t_flush_proj=max(
                0.0,
                info["t_spec_cold"]
                - sum(stage_cold.get(k, 0.0) for k in ("t_geom", "t_bond", "t_s1", "t_recur")),
            ),
        )
    if stage_warm:
        t_ref_w = info["t_spec_warm"] if measure_warm else info["t_spec_cold"]
        stage_warm = dict(
            stage_warm,
            t_flush_proj=max(
                0.0,
                t_ref_w
                - sum(stage_warm.get(k, 0.0) for k in ("t_geom", "t_bond", "t_s1", "t_recur")),
            ),
        )

    info.update(
        {
            "is_gpu": is_gpu,
            "blas_used": blas_used,
            "openblas_env": openblas_threads,
            "stage_cold": stage_cold,
            "stage_warm": stage_warm,
            "t_flush_proj": stage_warm.get("t_flush_proj", 0.0),
            "gpu_info": gpu_info,
        }
    )
    shutil.rmtree(work_dir, ignore_errors=True)
    return cs, info


def rel_err(a, b):
    peak = float(np.max(np.abs(b))) + 1e-30
    mx = float(np.max(np.abs(a - b)))
    l2 = float(np.linalg.norm(a - b) / (np.linalg.norm(b) + 1e-30))
    return mx / peak, l2


def main():
    assert FACT_SRC.exists(), f"Missing {FACT_SRC}"
    assert GPU_SRC.exists(), f"Missing {GPU_SRC}"
    with open(BASELINE_JSON) as f:
        baseline = json.load(f)

    polar_base = {(r["order"], r["N"]): r for r in baseline["polar_1d"]}
    stereo_base = {r["N"]: r for r in baseline["stereo_2d"]}

    results = {
        "note": "Clean head-to-head CPU (default-env & OB=1) + GPU + FACT parity benchmarks.",
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "phagen_cold": baseline["phagen_cold"],
        "polar_1d": [],
        "stereo_2d": [],
    }

    polar_cases = [
        (6, [(4, 2), (6, 4), (8, 6), (9, 8), (10, 8), (11, 10), (12, 11)]),
        (10, [(4, 2), (6, 4), (8, 6), (9, 8), (10, 8), (11, 10)]),
    ]
    stereo_cases = [(6, (6, 4)), (6, (9, 8))]

    all_clusters = sorted(
        {pe for _, pes in polar_cases for pe in pes} | {pe for _, pe in stereo_cases}
    )

    with tempfile.TemporaryDirectory(prefix="msspec_swarm_bench_") as tmp:
        tmp_p = pathlib.Path(tmp)
        caches = {}
        print("=== Preparing PHAGEN caches ===", flush=True)
        for p, e in all_clusters:
            f_c, nat, t_ph = prepare_phagen(tmp_p, p, e)
            caches[(p, e)] = (f_c, nat, t_ph)
            print(f"[PHAGEN] planes={p:2d} em={e:2d} -> N={nat:4d} | t={t_ph:.2f}s", flush=True)

        print("\n=== 1D Polar Scans (141 angles, Cu 2p @ 297 eV, lmax=12, NO=3, T=300K) ===", flush=True)
        for order, pes in polar_cases:
            for p, e in pes:
                f_c, nat, _ = caches[(p, e)]
                b_row = polar_base[(order, nat)]

                # 1. Fresh FACT 8-thread parity & live baseline
                cs_fact, info_fact = run_solver(
                    f_c, tmp_p / "w_fact", FACT_SRC, p, e, order, "theta", 8, False, openblas_threads="1", measure_warm=False
                )
                # 2. Newly optimized 8-thread CPU WITHOUT OPENBLAS_NUM_THREADS=1
                cs_cpu_def, info_cpu_def = run_solver(
                    f_c, tmp_p / "w_cpu_def", GPU_SRC, p, e, order, "theta", 8, False, openblas_threads=None, measure_warm=True
                )
                # 3. Newly optimized 8-thread CPU WITH OPENBLAS_NUM_THREADS=1
                cs_cpu_ob1, info_cpu_ob1 = run_solver(
                    f_c, tmp_p / "w_cpu_ob1", GPU_SRC, p, e, order, "theta", 8, False, openblas_threads="1", measure_warm=True
                )
                # 4. Newly optimized GPU (cold + warm)
                cs_gpu, info_gpu = run_solver(
                    f_c, tmp_p / "w_gpu", GPU_SRC, p, e, order, "theta", 8, True, openblas_threads="1", measure_warm=True
                )

                err_gpu, l2_gpu = rel_err(cs_gpu, cs_fact)
                err_cdef, l2_cdef = rel_err(cs_cpu_def, cs_fact)
                err_cob1, l2_cob1 = rel_err(cs_cpu_ob1, cs_fact)
                err_gpu_cpu, _ = rel_err(cs_gpu, cs_cpu_ob1)

                assert info_cpu_def["blas_used"] is True, f"CPU default env did not enable BLAS for N={nat}, n={order}!"
                assert err_gpu < 1e-5, f"GPU parity failed N={nat}, n={order}: {err_gpu:.3e} >= 1e-5"
                assert err_cdef < 1e-5, f"CPU(def) parity failed N={nat}, n={order}: {err_cdef:.3e} >= 1e-5"
                assert err_cob1 < 1e-5, f"CPU(OB=1) parity failed N={nat}, n={order}: {err_cob1:.3e} >= 1e-5"

                s = info_gpu["stage_warm"]
                sc_cpu = info_cpu_def["stage_warm"]
                vram = info_gpu["gpu_info"]["vram_mb"] if info_gpu["gpu_info"] else 0.0
                modes = info_gpu["gpu_info"]["modes"] if info_gpu["gpu_info"] else ""
                print(
                    f"n={order:2d} N={nat:4d} | FACT8={info_fact['t_spec_cold']:6.3f}s (base={b_row['fact_8th_s']:6.3f}s) | "
                    f"CPU8(noOB)={info_cpu_def['t_spec_warm']:6.3f}s (cold={info_cpu_def['t_spec_cold']:6.3f}s) "
                    f"CPU8(OB=1)={info_cpu_ob1['t_spec_warm']:6.3f}s | "
                    f"GPU={info_gpu['t_spec_warm']:6.4f}s (cold={info_gpu['t_spec_cold']:6.4f}s, v2={b_row.get('gpu_v2_warm_s')}) | "
                    f"[g={s.get('t_geom',0):.3f} b={s.get('t_bond',0):.3f} s1={s.get('t_s1',0):.4f} "
                    f"r={s.get('t_recur',0):.4f} fp={info_gpu['t_flush_proj']:.4f}] VRAM={vram:6.1f}MB ({modes}) | "
                    f"err(GPU)={err_gpu:.2e} err(CPU)={err_cdef:.2e} | CPU_fl+pr={sc_cpu.get('t_flush_proj',0):.4f}s",
                    flush=True,
                )

                results["polar_1d"].append(
                    {
                        "N": nat,
                        "order": order,
                        "baseline_v2": b_row,
                        "fact_8th_live": info_fact,
                        "cpu_8th_default_env": info_cpu_def,
                        "cpu_8th_ob1": info_cpu_ob1,
                        "gpu": info_gpu,
                        "parity": {
                            "gpu_vs_fact_max": err_gpu,
                            "gpu_vs_fact_l2": l2_gpu,
                            "cpu_def_vs_fact_max": err_cdef,
                            "cpu_def_vs_fact_l2": l2_cdef,
                            "cpu_ob1_vs_fact_max": err_cob1,
                            "cpu_ob1_vs_fact_l2": l2_cob1,
                            "gpu_vs_cpu_max": err_gpu_cpu,
                        },
                    }
                )

        print("\n=== 2D Stereographic Scans (4,351 dirs, theta=0..80, n=6) ===", flush=True)
        for order, (p, e) in stereo_cases:
            f_c, nat, _ = caches[(p, e)]
            b_2d = stereo_base[nat]

            cs_fact, info_fact = run_solver(
                f_c, tmp_p / "w2d_fact", FACT_SRC, p, e, order, "theta_phi", 8, False, openblas_threads="1", measure_warm=False
            )
            cs_cpu_def, info_cpu_def = run_solver(
                f_c, tmp_p / "w2d_cpu_def", GPU_SRC, p, e, order, "theta_phi", 8, False, openblas_threads=None, measure_warm=True
            )
            cs_cpu_ob1, info_cpu_ob1 = run_solver(
                f_c, tmp_p / "w2d_cpu_ob1", GPU_SRC, p, e, order, "theta_phi", 8, False, openblas_threads="1", measure_warm=True
            )
            cs_gpu, info_gpu = run_solver(
                f_c, tmp_p / "w2d_gpu", GPU_SRC, p, e, order, "theta_phi", 8, True, openblas_threads="1", measure_warm=True
            )

            assert info_gpu["npts"] == 4351, f"Expected 4351 dirs, got {info_gpu['npts']}"
            err_gpu, l2_gpu = rel_err(cs_gpu, cs_fact)
            err_cdef, l2_cdef = rel_err(cs_cpu_def, cs_fact)
            err_cob1, l2_cob1 = rel_err(cs_cpu_ob1, cs_fact)
            err_gpu_cpu, _ = rel_err(cs_gpu, cs_cpu_ob1)

            assert info_cpu_def["blas_used"] is True, f"2D CPU default env did not enable BLAS for N={nat}!"
            assert err_gpu < 1e-5, f"2D GPU parity failed N={nat}: {err_gpu:.3e} >= 1e-5"
            assert err_cdef < 1e-5, f"2D CPU(def) parity failed N={nat}: {err_cdef:.3e} >= 1e-5"
            assert err_cob1 < 1e-5, f"2D CPU(OB=1) parity failed N={nat}: {err_cob1:.3e} >= 1e-5"

            s = info_gpu["stage_warm"]
            vram = info_gpu["gpu_info"]["vram_mb"] if info_gpu["gpu_info"] else 0.0
            print(
                f"2D N={nat:4d} npts={info_gpu['npts']} | FACT8={info_fact['t_spec_cold']:6.3f}s (base={b_2d['fact_8th_s']:6.2f}s) | "
                f"CPU8(noOB)={info_cpu_def['t_spec_warm']:6.3f}s (cold={info_cpu_def['t_spec_cold']:6.3f}s, base_hoist={b_2d['cpu_hoist_8th_s']:5.2f}s) "
                f"CPU8(OB=1)={info_cpu_ob1['t_spec_warm']:6.3f}s | "
                f"GPU={info_gpu['t_spec_warm']:6.4f}s (cold={info_gpu['t_spec_cold']:6.4f}s, v2={b_2d['gpu_v2_warm_s']:.4f}s) | "
                f"[g={s.get('t_geom',0):.3f} b={s.get('t_bond',0):.3f} s1={s.get('t_s1',0):.4f} "
                f"r={s.get('t_recur',0):.4f} fp={info_gpu['t_flush_proj']:.4f}] VRAM={vram:6.1f}MB | "
                f"err(GPU)={err_gpu:.2e} err(CPU)={err_cdef:.2e}",
                flush=True,
            )

            results["stereo_2d"].append(
                {
                    "N": nat,
                    "order": order,
                    "npts": info_gpu["npts"],
                    "baseline_v2": b_2d,
                    "fact_8th_live": info_fact,
                    "cpu_8th_default_env": info_cpu_def,
                    "cpu_8th_ob1": info_cpu_ob1,
                    "gpu": info_gpu,
                    "parity": {
                        "gpu_vs_fact_max": err_gpu,
                        "gpu_vs_fact_l2": l2_gpu,
                        "cpu_def_vs_fact_max": err_cdef,
                        "cpu_def_vs_fact_l2": l2_cdef,
                        "cpu_ob1_vs_fact_max": err_cob1,
                        "cpu_ob1_vs_fact_l2": l2_cob1,
                        "gpu_vs_cpu_max": err_gpu_cpu,
                    },
                }
            )

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved full benchmark results to {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
