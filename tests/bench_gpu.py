"""Comprehensive performance & parity benchmark: Paper 1 CPU vs RTX A500 GPU solver."""
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

GPU_ROOT = pathlib.Path(__file__).resolve().parents[1]
FACT_ROOT = GPU_ROOT.parent / "msspec_fast_SE_fact"
GPU_SRC = GPU_ROOT / "code" / "src"
FACT_SRC = FACT_ROOT / "code" / "src"
OUT_JSON = pathlib.Path(__file__).resolve().parent / "bench_results.json"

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
calc.set_atoms(cl)
t0 = time.perf_counter()
calc.get_tmatrix()
t_phagen = time.perf_counter() - t0
print(json.dumps({"natoms": len(cl), "t_phagen": t_phagen}))
"""

SOLVER_WORKER_SCRIPT = r"""
import json, resource, sys, time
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

t_cold = float(calc.resources["spec_time"])
t_warm = t_cold
if cfg.get("measure_warm", False):
    calc.run_spec()
    t_warm = float(calc.resources["spec_time"])

dset = res.get_last_dset()
cs = np.asarray(dset.cross_section, dtype=float)
np.save(cfg["out_npy"], cs)
rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
print("BENCH_JSON=" + json.dumps({
    "natoms": len(cl),
    "npts": int(len(cs)),
    "t_spec_cold": t_cold,
    "t_spec_warm": t_warm,
    "rss_mb": rss_mb,
}))
"""


def parse_edgedp_stages(log):
    # Find all EDGEDP timing blocks (last one corresponds to warm pass if measure_warm=True)
    timings = re.findall(
        r"EDGEDP: seconds geom,bond factors,S1,recur\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)",
        log,
    )
    gpu_lines = re.findall(
        r"EDGEDP GPU: .+?\(([0-9.]+) MB VRAM of ([0-9.]+) MB free, ([^,]+), gpu_bonds ([0-9.]+) ms\)",
        log,
    )
    is_gpu = "EDGEDP: ON (factorised) [GPU]" in log
    stages = []
    for geom, bond, s1, rec in timings:
        stages.append({
            "t_geom": float(geom),
            "t_bond": float(bond),
            "t_s1": float(s1),
            "t_recur": float(rec),
        })
    gpu_info = None
    if gpu_lines:
        vram_mb, free_mb, out_mode, gb_ms = gpu_lines[-1]
        gpu_info = {
            "vram_mb": float(vram_mb),
            "free_mb": float(free_mb),
            "out_mode": out_mode.strip(),
            "gpu_bonds_ms": float(gb_ms),
        }
    return is_gpu, stages, gpu_info


def prepare_phagen(base_tmp, planes, emitter_plane):
    f_cache = base_tmp / f"phagen_p{planes}_e{emitter_plane}"
    env = os.environ.copy()
    env["PYTHONPATH"] = str(GPU_SRC)
    env["OMP_NUM_THREADS"] = "8"
    env["OPENBLAS_NUM_THREADS"] = "1"
    cfg = {"planes": planes, "emitter_plane": emitter_plane, "folder": str(f_cache)}
    proc = subprocess.run(
        [PY_EXE, "-c", PHAGEN_PREP_SCRIPT, json.dumps(cfg)],
        env=env, capture_output=True, text=True, check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"PHAGEN prep failed p={planes} e={emitter_plane}:\n{proc.stderr[-1500:]}")
    last = [l for l in proc.stdout.splitlines() if l.strip().startswith("{")][-1]
    meta = json.loads(last)
    return f_cache, meta["natoms"], float(meta["t_phagen"])


def run_solver(phagen_cache, work_dir, pythonpath, planes, emitter_plane, order, scan,
               threads, gpu_flag, measure_warm=False):
    if work_dir.exists():
        shutil.rmtree(work_dir)
    shutil.copytree(phagen_cache, work_dir)
    out_npy = work_dir / "cs.npy"
    env = os.environ.copy()
    env["PYTHONPATH"] = str(pythonpath)
    env["OMP_NUM_THREADS"] = str(threads)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MSSPEC_EDGEDP"] = "1"
    env["MSSPEC_EDGEDP_FACT"] = "1"
    env["MSSPEC_REUSE_PHAGEN"] = "1"
    env["MSSPEC_EDGEDP_GPU"] = "1" if gpu_flag else "0"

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
        env=env, capture_output=True, text=True, check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Solver failed (p={planes}, n={order}, scan={scan}, th={threads}, gpu={gpu_flag}):\n"
            f"STDOUT:\n{proc.stdout[-2000:]}\nSTDERR:\n{proc.stderr[-2000:]}"
        )
    full_log = proc.stdout + "\n" + proc.stderr
    m = re.search(r"BENCH_JSON=(\{.*\})", full_log)
    if not m:
        raise RuntimeError(f"Missing BENCH_JSON in output:\n{full_log[-1500:]}")
    info = json.loads(m.group(1))
    cs = np.load(out_npy)
    is_gpu, stages, gpu_info = parse_edgedp_stages(full_log)
    if gpu_flag:
        assert is_gpu, f"Expected GPU mode but fell back to CPU!\n{full_log[-1500:]}"
    stage_use = stages[-1] if stages else {}
    t_used = info["t_spec_warm"] if measure_warm else info["t_spec_cold"]
    t_edge = sum(stage_use.get(k, 0.0) for k in ("t_geom", "t_bond", "t_s1", "t_recur"))
    info.update({
        "is_gpu": is_gpu,
        "stage_cold": stages[0] if stages else {},
        "stage_warm": stage_use,
        "t_flush_proj": max(0.0, t_used - t_edge),
        "gpu_info": gpu_info,
    })
    shutil.rmtree(work_dir, ignore_errors=True)
    return cs, info


def rel_err(a, b):
    return float(np.max(np.abs(a - b)) / (np.max(np.abs(b)) + 1e-30))


def main():
    assert FACT_SRC.exists() and GPU_SRC.exists()
    results = {"polar_1d": [], "stereo_2d": [], "phagen_cold": {}}

    with tempfile.TemporaryDirectory(prefix="msspec_bench_") as tmp:
        tmp_p = pathlib.Path(tmp)
        caches = {}

        # Cluster configurations: (planes, emitter_plane) -> expected N
        # N = 50, 183, 424, 581, 845, 1142
        clusters = [(4, 2), (6, 4), (8, 6), (9, 8), (10, 8), (11, 10)]
        # Also test if N=1494 ((12, 11)) fits in free VRAM cleanly as max-N stress point
        for p, e in clusters + [(12, 11)]:
            f_c, nat, t_ph = prepare_phagen(tmp_p, p, e)
            caches[(p, e)] = (f_c, nat, t_ph)
            results["phagen_cold"][str(nat)] = {"planes": p, "emitter_plane": e, "t_phagen_s": t_ph}
            print(f"[PHAGEN] planes={p:2d} em={e:2d} -> N={nat:4d} atoms | t_phagen={t_ph:.2f} s", flush=True)

        print("\n=== 1D Polar Scans (141 angles, Cu 2p @ 297 eV, lmax=12, NO=3, T=300K) ===", flush=True)
        for order in (6, 10):
            for p, e in clusters:
                f_c, nat, _ = caches[(p, e)]
                row = {"N": nat, "order": order}

                # 1-thread Paper 1 CPU baseline (all <=845 for n=6, <=581 for n=10 to keep runtime concise)
                run_1th = (order == 6 and nat <= 845) or (order == 10 and nat <= 581)
                if run_1th:
                    cs_1th, info_1th = run_solver(
                        f_c, tmp_p / "w_1th", FACT_SRC, p, e, order, "theta", 1, False
                    )
                    row["fact_1th"] = info_1th
                else:
                    cs_1th = None

                # 8-thread Paper 1 CPU baseline
                cs_8th, info_8th = run_solver(
                    f_c, tmp_p / "w_8th", FACT_SRC, p, e, order, "theta", 8, False
                )
                row["fact_8th"] = info_8th

                # GPU solver (RTX A500, cold + warm passes)
                cs_gpu, info_gpu = run_solver(
                    f_c, tmp_p / "w_gpu", GPU_SRC, p, e, order, "theta", 8, True, measure_warm=True
                )
                row["gpu"] = info_gpu

                err = rel_err(cs_gpu, cs_8th)
                assert err < 1e-5, f"Parity failed N={nat}, n={order}: err={err:.3e}"
                row["rel_err_vs_fact8th"] = err

                t1 = info_1th["t_spec_cold"] if run_1th else None
                t8 = info_8th["t_spec_cold"]
                tw = info_gpu["t_spec_warm"]
                tc = info_gpu["t_spec_cold"]
                sp1 = (t1 / tw) if t1 else None
                sp8 = t8 / tw
                s = info_gpu["stage_warm"]
                vram = info_gpu["gpu_info"]["vram_mb"] if info_gpu["gpu_info"] else 0.0
                s1_str = f"{t1:7.3f}s ({sp1:5.1f}x)" if t1 else "   skipped      "
                print(
                    f"n={order:2d} N={nat:4d} | 1-th={s1_str} | 8-th={t8:6.3f}s ({sp8:5.1f}x) | "
                    f"GPU warm={tw:6.4f}s (cold={tc:6.4f}s) | "
                    f"[geom={s.get('t_geom',0):.3f} bond={s.get('t_bond',0):.3f} rec={s.get('t_recur',0):.4f} "
                    f"fl+pr={info_gpu['t_flush_proj']:.3f}] VRAM={vram:6.1f}MB err={err:.2e}",
                    flush=True,
                )
                results["polar_1d"].append(row)

        # Probe max-VRAM cluster N=1494 at n=6
        p, e = (12, 11)
        f_c, nat, _ = caches[(p, e)]
        try:
            cs_8th_max, info_8th_max = run_solver(
                f_c, tmp_p / "w_8th_max", FACT_SRC, p, e, 6, "theta", 8, False
            )
            cs_gpu_max, info_gpu_max = run_solver(
                f_c, tmp_p / "w_gpu_max", GPU_SRC, p, e, 6, "theta", 8, True, measure_warm=True
            )
            err_max = rel_err(cs_gpu_max, cs_8th_max)
            assert err_max < 1e-5, f"Max-N parity failed: {err_max}"
            results["max_vram_probe"] = {
                "N": nat, "order": 6, "fit_gpu": True,
                "fact_8th": info_8th_max, "gpu": info_gpu_max, "rel_err": err_max,
            }
            print(
                f"[MAX-N] n= 6 N={nat:4d} | 8-th={info_8th_max['t_spec_cold']:6.3f}s | "
                f"GPU warm={info_gpu_max['t_spec_warm']:6.4f}s ({info_8th_max['t_spec_cold']/info_gpu_max['t_spec_warm']:.1f}x) | "
                f"VRAM={info_gpu_max['gpu_info']['vram_mb']:.1f}MB err={err_max:.2e}",
                flush=True,
            )
        except Exception as exc:
            print(f"[MAX-N] N={nat} note: {exc}", flush=True)
            results["max_vram_probe"] = {"N": nat, "fit_gpu": False, "note": str(exc)}

        print("\n=== 2D Stereographic Scans (theta=0..80, 41 rings -> ~4600 dirs, n=6) ===", flush=True)
        for p, e in [(6, 4), (9, 8)]:
            f_c, nat, _ = caches[(p, e)]
            cs_f8, info_f8 = run_solver(f_c, tmp_p / "w2d_f8", FACT_SRC, p, e, 6, "theta_phi", 8, False)
            cs_c8, info_c8 = run_solver(f_c, tmp_p / "w2d_c8", GPU_SRC, p, e, 6, "theta_phi", 8, False)
            cs_g, info_g = run_solver(f_c, tmp_p / "w2d_g", GPU_SRC, p, e, 6, "theta_phi", 8, True, measure_warm=True)
            err_g = rel_err(cs_g, cs_f8)
            err_c = rel_err(cs_c8, cs_f8)
            assert err_g < 1e-5 and err_c < 1e-5
            t_f8 = info_f8["t_spec_cold"]
            t_c8 = info_c8["t_spec_cold"]
            t_gw = info_g["t_spec_warm"]
            t_gc = info_g["t_spec_cold"]
            print(
                f"2D N={nat:4d} npts={info_g['npts']:4d} | FACT 8-th={t_f8:6.2f}s | "
                f"CPU-hoist 8-th={t_c8:6.2f}s ({t_f8/t_c8:4.1f}x) | "
                f"GPU warm={t_gw:6.4f}s (cold={t_gc:6.4f}s, {t_f8/t_gw:5.1f}x) | err={err_g:.2e}",
                flush=True,
            )
            results["stereo_2d"].append({
                "N": nat, "order": 6, "npts": info_g["npts"],
                "fact_8th": info_f8, "cpu_hoist_8th": info_c8, "gpu": info_g,
                "rel_err_gpu": err_g, "rel_err_cpu_hoist": err_c,
            })

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved full benchmark results to {OUT_JSON}")


if __name__ == "__main__":
    main()
