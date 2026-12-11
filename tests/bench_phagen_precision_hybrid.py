"""Comprehensive 3x3 accuracy-vs-speed and CPU+GPU co-execution benchmark for PHAGEN.

Evaluates the matrix:
  - precisions: 'double', 'mixed', 'single'
  - backends:   'cpu' (nthreads=8), 'gpu', 'hybrid' ('cpu+gpu', nthreads=8)

across:
  - Single-energy ordered Cu(001): N=50, 183, 424, 845, 1142, 5377, 10111
  - Single-energy multi-element MgO(001): N=50 (NO=3)
  - Single-energy disordered Cu(001) N=10,111: 3D thermal (sigma=0.05 A) & (x,y)
  - Multi-energy XPD scans (NE=51): Cu50 and Cu183
  - End-to-end PED angular/energy cross-section accuracy (cs_err) vs 'double' CPU reference.

Saves structured results to tests/phagen_precision_hybrid_results.json.
"""

import argparse
import json
import os
import pathlib
import resource
import shutil
import subprocess
import sys
import tempfile
import time

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplcfg")

import numpy as np

THIS_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent
CODE_SRC = REPO_ROOT / "code" / "src"
RESULTS_JSON = THIS_DIR / "phagen_precision_hybrid_results.json"

if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))
if str(CODE_SRC) not in sys.path:
    sys.path.insert(0, str(CODE_SRC))

from test_phagen_cpu_gpu import compare_phagen_outputs, rel_err  # noqa: E402

RYDBERG_EV = 13.605693009

WORKER_CODE = r"""
import json
import os
import resource
import sys
import time
import numpy as np
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index

cfg = json.loads(sys.argv[1])


def make_cluster():
    kind = cfg["cluster"]
    planes = cfg["planes"]
    ep = cfg["emitter_plane"]
    if kind in ("Cu", "Cu_dis3d", "Cu_disxy"):
        a0 = 3.615
        cl = hemispherical_cluster(bulk("Cu", crystalstructure="fcc", a=a0), planes=planes, emitter_plane=ep)
        cl.absorber = get_atom_index(cl, 0, 0, 0)
        if kind in ("Cu_dis3d", "Cu_disxy"):
            rng = np.random.default_rng(cfg.get("seed", 42))
            sigma = float(cfg.get("sigma", 0.05))
            pos = cl.get_positions().copy()
            if kind == "Cu_dis3d":
                disp = rng.normal(0.0, sigma, size=pos.shape)
            else:
                disp = np.zeros_like(pos)
                disp[:, :2] = rng.normal(0.0, sigma, size=(len(pos), 2))
            disp[cl.absorber] = 0.0
            cl.set_positions(pos + disp)
        return cl, "2p", 297.0
    elif kind == "MgO":
        cl = hemispherical_cluster(bulk("MgO", crystalstructure="rocksalt", a=4.212), planes=planes, emitter_plane=ep)
        pos = cl.get_positions()
        syms = cl.get_chemical_symbols()
        mg_candidates = [i for i, s in enumerate(syms) if s == "Mg"]
        abs_idx = min(mg_candidates, key=lambda i: np.linalg.norm(pos[i]))
        cl.absorber = int(abs_idx)
        return cl, "1s", 200.0
    else:
        raise ValueError(f"Unknown cluster kind: {kind}")


def configure_calc(folder, cl, level, default_ke):
    kw = dict(cfg["init_kwargs"])
    alg = cfg.get("algorithm", "expansion")
    calc = MSSPEC(spectroscopy="PED", algorithm=alg, folder=folder, txt=None, **kw)
    calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
    calc.tmatrix_parameters.set_parameter("lmaxt", cfg.get("lmaxt", 12))
    calc.tmatrix_parameters.set_parameter("exchange_correlation", cfg.get("xc", "hedin_lundqvist_complex"))
    if cfg.get("ra_cutoff") is not None:
        calc.calculation_parameters.set_parameter("RA_cutoff", cfg["ra_cutoff"])
    if cfg.get("scattering_order") is not None:
        calc.calculation_parameters.set_parameter("scattering_order", cfg["scattering_order"])
    calc.set_atoms(cl)
    ke = cfg.get("ke", default_ke)
    if isinstance(ke, list):
        ke_val = [float(ke[0]), float(ke[1]), int(ke[2])]
    else:
        ke_val = float(ke)
    return calc, ke_val


def run_once(calc, ke_val, level):
    action = cfg.get("action", "tmatrix")
    if action == "tmatrix":
        calc.scan_parameters.set_parameter("kinetic_energy", ke_val)
        calc.spectroscopy_parameters.set_parameter("level", level)
        # Write normalized input + trigger full PHAGEN flow via run_phagen/get_tmatrix
        calc.get_tmatrix()
        return None
    elif action == "theta_scan":
        th = np.linspace(-70.0, 70.0, 141)
        res = calc.get_theta_scan(theta=th, phi=0.0, level=level, kinetic_energy=ke_val)
        return np.asarray(res.get_last_dset().cross_section, dtype=float)
    elif action == "energy_scan":
        res = calc.get_energy_scan(theta=0.0, phi=0.0, level=level, kinetic_energy=ke_val)
        return np.asarray(res.get_last_dset().cross_section, dtype=float)
    else:
        raise ValueError(f"Unknown action: {action}")


cl, level, default_ke = make_cluster()

# 1. Cold run in primary folder: warm PHAGEN only (writes fort.35/fort.55)
calc_cold, ke_val = configure_calc(cfg["folder"], cl, level, default_ke)
t0 = time.perf_counter()
calc_cold.scan_parameters.set_parameter("kinetic_energy", ke_val)
calc_cold.spectroscopy_parameters.set_parameter("level", level)
calc_cold.get_tmatrix()
wall_cold = time.perf_counter() - t0
res_cold = dict(calc_cold.resources)

# 2. Warm run in sibling folder (measures steady-state full action)
warm_folder = cfg["folder"] + "_warm"
calc_warm, _ = configure_calc(warm_folder, cl, level, default_ke)
t1 = time.perf_counter()
cs_warm = run_once(calc_warm, ke_val, level)
wall_warm = time.perf_counter() - t1
res_warm = dict(calc_warm.resources)

if cs_warm is not None and cfg.get("out_npy"):
    np.save(cfg["out_npy"], cs_warm)

rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
out = {
    "natoms": len(cl),
    "wall_cold_s": wall_cold,
    "wall_warm_s": wall_warm,
    "phagen_cold_s": float(res_cold.get("phagen_time", wall_cold)),
    "phagen_warm_s": float(res_warm.get("phagen_time", wall_warm)),
    "spec_warm_s": float(res_warm.get("spec_time", 0.0)) if cfg.get("action") != "tmatrix" else None,
    "resources": res_warm,
    "resources_cold": res_cold,
    "rss_mb": rss_mb,
}
print("BENCH_JSON=" + json.dumps(out, default=str), flush=True)
"""


def run_bench_worker(cfg, timeout_s=600):
    env = os.environ.copy()
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    env["MSSPEC_REUSE_PHAGEN"] = "0"
    env["OMP_NUM_THREADS"] = "8"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["PYTHONPATH"] = f"{CODE_SRC}:{env.get('PYTHONPATH', '')}".rstrip(":")
    proc = subprocess.run(
        [sys.executable, "-c", WORKER_CODE, json.dumps(cfg)],
        capture_output=True,
        text=True,
        env=env,
        timeout=timeout_s,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Worker {cfg['label']} failed (rc={proc.returncode}):\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    meta = None
    for line in proc.stdout.splitlines():
        if line.startswith("BENCH_JSON="):
            meta = json.loads(line[len("BENCH_JSON="):])
    if meta is None:
        raise RuntimeError(f"Missing BENCH_JSON for {cfg['label']}:\n{proc.stdout}\n{proc.stderr}")
    cs = np.load(cfg["out_npy"]) if (cfg.get("out_npy") and os.path.isfile(cfg["out_npy"])) else None
    return cs, meta


def split_pct(g_cnt, c_cnt):
    tot = int(g_cnt) + int(c_cnt)
    if tot <= 0:
        return 0.0, 0.0
    return 100.0 * float(g_cnt) / tot, 100.0 * float(c_cnt) / tot


def main():
    parser = argparse.ArgumentParser(description="3x3 PHAGEN precision x backend benchmark")
    parser.add_argument("--quick", action="store_true", help="Run a quick subset")
    args = parser.parse_args()

    precisions = ["double", "mixed", "single"]
    backends = ["cpu", "gpu", "hybrid"]

    if args.quick:
        cases = [
            {"tag": "cu50_se", "cluster": "Cu", "planes": 4, "emitter_plane": 2, "action": "theta_scan", "algorithm": "expansion_factorised_gpu", "ra_cutoff": 3, "scattering_order": 4},
            {"tag": "cu183_ne51", "cluster": "Cu", "planes": 6, "emitter_plane": 4, "action": "tmatrix", "ke": [5.0 * RYDBERG_EV, 30.0 * RYDBERG_EV, 51]},
            {"tag": "cu1142_se", "cluster": "Cu", "planes": 11, "emitter_plane": 10, "action": "theta_scan", "algorithm": "expansion_factorised_sparse_gpu", "bond_cutoff": 10.0, "ra_cutoff": 3, "scattering_order": 6},
        ]
    else:
        cases = [
            {"tag": "cu50_se", "cluster": "Cu", "planes": 4, "emitter_plane": 2, "action": "theta_scan", "algorithm": "expansion_factorised_gpu", "ra_cutoff": 3, "scattering_order": 4},
            {"tag": "cu183_se", "cluster": "Cu", "planes": 6, "emitter_plane": 4, "action": "theta_scan", "algorithm": "expansion_factorised_gpu", "ra_cutoff": 3, "scattering_order": 4},
            {"tag": "cu424_se", "cluster": "Cu", "planes": 8, "emitter_plane": 6, "action": "tmatrix"},
            {"tag": "cu845_se", "cluster": "Cu", "planes": 10, "emitter_plane": 8, "action": "tmatrix"},
            {"tag": "mgo50_se", "cluster": "MgO", "planes": 4, "emitter_plane": 2, "action": "theta_scan", "algorithm": "expansion_factorised_gpu", "ra_cutoff": 3, "scattering_order": 4},
            {"tag": "cu1142_se", "cluster": "Cu", "planes": 11, "emitter_plane": 10, "action": "theta_scan", "algorithm": "expansion_factorised_sparse_gpu", "bond_cutoff": 10.0, "ra_cutoff": 3, "scattering_order": 6},
            {"tag": "cu5377_se", "cluster": "Cu", "planes": 18, "emitter_plane": 17, "action": "tmatrix"},
            {"tag": "cu10111_ord_se", "cluster": "Cu", "planes": 22, "emitter_plane": 21, "action": "theta_scan", "algorithm": "expansion_factorised_sparse_gpu", "bond_cutoff": 10.0, "ra_cutoff": 3, "scattering_order": 6},
            {"tag": "cu10111_dis3d_se", "cluster": "Cu_dis3d", "planes": 22, "emitter_plane": 21, "sigma": 0.05, "seed": 42, "action": "tmatrix"},
            {"tag": "cu10111_disxy_se", "cluster": "Cu_disxy", "planes": 22, "emitter_plane": 21, "sigma": 0.05, "seed": 43, "action": "theta_scan", "algorithm": "expansion_factorised_sparse", "bond_cutoff": 10.0, "ra_cutoff": 3, "scattering_order": 6},
            {"tag": "cu50_ne51", "cluster": "Cu", "planes": 4, "emitter_plane": 2, "action": "energy_scan", "algorithm": "expansion_factorised_gpu", "ra_cutoff": 3, "scattering_order": 4, "ke": [5.0 * RYDBERG_EV, 30.0 * RYDBERG_EV, 51]},
            {"tag": "cu183_ne51", "cluster": "Cu", "planes": 6, "emitter_plane": 4, "action": "tmatrix", "ke": [5.0 * RYDBERG_EV, 30.0 * RYDBERG_EV, 51]},
        ]

    all_results = {
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "hardware": "Intel Core i7-13700H (nthreads=8) + NVIDIA RTX A500 Laptop GPU (4GB sm_86)",
        "cases": {},
    }

    with tempfile.TemporaryDirectory(prefix="msspec_prec_hybrid_") as tmp:
        tmp_p = pathlib.Path(tmp)
        for cspec in cases:
            tag = cspec["tag"]
            print(f"\n=== Case {tag} ({cspec['cluster']}, action={cspec['action']}) ===", flush=True)
            case_rows = []
            ref_folder = None
            ref_cs = None
            ref_time = None

            # Always run (double, cpu) first as ground truth reference
            ordered_combos = [("double", "cpu")] + [
                (p, b) for p in precisions for b in backends if not (p == "double" and b == "cpu")
            ]
            # Keep folders inside case until all combos for case compare against (double, cpu)
            case_dir = tmp_p / tag
            case_dir.mkdir(parents=True, exist_ok=True)

            for prec, bk in ordered_combos:
                lbl = f"{tag}_{prec}_{bk}"
                f_run = case_dir / f"{prec}_{bk}"
                out_npy = str(case_dir / f"{prec}_{bk}.npy")

                alg = cspec.get("algorithm", "expansion")
                init_kw = {
                    "nthreads": 8,
                    "phagen_precision": prec,
                    "phagen_backend": bk,
                }
                if "bond_cutoff" in cspec:
                    init_kw["bond_cutoff"] = cspec["bond_cutoff"]
                # When running SPEC scans, let algorithm control SPEC while phagen_backend controls PHAGEN.
                if cspec["action"] not in ("theta_scan", "energy_scan"):
                    init_kw["backend"] = bk

                worker_cfg = {
                    "label": lbl,
                    "folder": str(f_run),
                    "cluster": cspec["cluster"],
                    "planes": cspec["planes"],
                    "emitter_plane": cspec["emitter_plane"],
                    "action": cspec["action"],
                    "algorithm": alg,
                    "ra_cutoff": cspec.get("ra_cutoff"),
                    "scattering_order": cspec.get("scattering_order"),
                    "ke": cspec.get("ke", 297.0),
                    "sigma": cspec.get("sigma", 0.05),
                    "seed": cspec.get("seed", 42),
                    "init_kwargs": init_kw,
                    "out_npy": out_npy,
                }
                cs, meta = run_bench_worker(worker_cfg)
                if prec == "double" and bk == "cpu":
                    ref_folder = f_run
                    ref_cs = cs
                    ref_time = meta["phagen_warm_s"]
                    tl_err, rad_err = 0.0, 0.0
                    cs_err, cs_l2 = (0.0, 0.0) if cs is not None else (None, None)
                    nat_proto = None
                else:
                    cmp_out = compare_phagen_outputs(f_run, ref_folder, check_rad=True)
                    tl_err = float(cmp_out["tl_err"])
                    rad_err = float(cmp_out["rad_err"])
                    nat_proto = int(cmp_out["nat_proto_test"])
                    if cs is not None and ref_cs is not None:
                        cs_err, cs_l2 = rel_err(cs, ref_cs)
                    else:
                        cs_err, cs_l2 = None, None
                    # Cleanup test non-ref directories immediately to save /tmp disk
                    shutil.rmtree(f_run, ignore_errors=True)
                    shutil.rmtree(pathlib.Path(str(f_run) + "_warm"), ignore_errors=True)

                res = meta["resources"]
                mg = int(res.get("phagen_molpot_gpu_envs", 0))
                mc = int(res.get("phagen_molpot_cpu_envs", 0))
                cg = int(res.get("phagen_continuum_gpu_tasks", 0))
                cc = int(res.get("phagen_continuum_cpu_tasks", 0))
                mg_pct, mc_pct = split_pct(mg, mc)
                cg_pct, cc_pct = split_pct(cg, cc)
                tg = mg + cg
                tc_cnt = mc + cc
                tg_pct, tc_pct = split_pct(tg, tc_cnt)

                row = {
                    "precision": prec,
                    "backend": bk,
                    "native_backend": res.get("phagen_native_backend"),
                    "N": meta["natoms"],
                    "prototypes": nat_proto if nat_proto is not None else res.get("phagen_prototypes"),
                    "phagen_cold_s": meta["phagen_cold_s"],
                    "phagen_warm_s": meta["phagen_warm_s"],
                    "speedup_vs_double_cpu": ref_time / max(meta["phagen_warm_s"], 1e-6),
                    "spec_warm_s": meta["spec_warm_s"],
                    "tl_err": tl_err,
                    "rad_err": rad_err,
                    "cs_err": cs_err,
                    "cs_l2": cs_l2,
                    "molpot_gpu_envs": mg,
                    "molpot_cpu_envs": mc,
                    "molpot_gpu_pct": round(mg_pct, 1),
                    "continuum_gpu_tasks": cg,
                    "continuum_cpu_tasks": cc,
                    "continuum_gpu_pct": round(cg_pct, 1),
                    "total_gpu_pct": round(tg_pct, 1),
                    "total_cpu_pct": round(tc_pct, 1),
                    "rss_mb": meta["rss_mb"],
                }
                case_rows.append(row)
                cs_str = f" | cs_err={cs_err:.2e}" if cs_err is not None else ""
                print(
                    f"  {prec:6s} | {bk:6s} (nat={str(row['native_backend']):6s}) | "
                    f"warm={row['phagen_warm_s']:6.3f}s ({row['speedup_vs_double_cpu']:4.2f}x) | "
                    f"tl_err={tl_err:.2e} rad_err={rad_err:.2e}{cs_str} | "
                    f"split(molpot={mg}/{mc} ({mg_pct:.0f}%G), cont={cg}/{cc} ({cg_pct:.0f}%G))",
                    flush=True,
                )

            all_results["cases"][tag] = case_rows
            shutil.rmtree(case_dir, ignore_errors=True)

    RESULTS_JSON.write_text(json.dumps(all_results, indent=2) + "\n")
    print(f"\nSaved benchmark results to {RESULTS_JSON}", flush=True)


if __name__ == "__main__":
    main()
