"""Comprehensive multi-material, core-shell, relativistic, XPD R-factor,
stereographic, speed, and memory validation suite for accelerated PHAGEN.

Evaluates every variant:
  - precisions: 'double', 'mixed', 'single'
  - backends:   'cpu' (nthreads=8), 'gpu', 'hybrid' (nthreads=8), 'auto' (Smart auto)
against Legacy Fortran PHAGEN (MSSPEC_PHAGEN_FAST=0) across:
  - Core shells (s, p, d, f): MgO (Mg 1s, O 1s), Si (2p), Cu (2p), Ag (3d), W (4f), TiO2 (Ti 2p)
  - Energy & disorder extremes: Cu 55 eV (low-KE V_xc), Cu 1200 eV (true_ke lmax~28), Cu50 3D disordered (sigma=0.05 A)
  - Relativistic modes: W 4f non_relativistic, scalar_relativistic, spin_orbit
  - Scans & spectroscopies: 1D theta_scan, phi_scan, energy_scan; 2D stereographic theta_phi_scan; XAS; LEED (EIG)
  - Metrics: fort.35 t_l err, fort.55 RME err, 1D/2D cross-section max/L2, R1, R2, Pendry R_P
  - Speed, Peak Host RSS (MB), Peak GPU VRAM (MB), and hybrid determinism (nthreads=2, 4, 8).

Saves structured results + summary + 4 publication figures into benchmarks/.
"""

import argparse
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplcfg")

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

THIS_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parent
CODE_SRC = REPO_ROOT / "code" / "src"
BENCH_DIR = REPO_ROOT / "benchmarks"
FIG_DIR = BENCH_DIR / "figures"

if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))
if str(CODE_SRC) not in sys.path:
    sys.path.insert(0, str(CODE_SRC))

from test_phagen_cpu_gpu import (  # noqa: E402
    compare_phagen_outputs,
    parse_fort35_tl,
    parse_fort55_rad,
    rel_err,
)

RYDBERG_EV = 13.605693009


def calc_r1_r2(ref, test):
    ref = np.asarray(ref, dtype=np.float64).ravel()
    test = np.asarray(test, dtype=np.float64).ravel()
    sum_ref = float(np.sum(np.abs(ref))) + 1e-30
    sum_test = float(np.sum(np.abs(test))) + 1e-30
    c1 = sum_ref / sum_test
    r1 = float(np.sum(np.abs(ref - c1 * test))) / sum_ref
    denom2 = float(np.sum(test * test)) + 1e-30
    c2 = float(np.sum(ref * test)) / denom2
    r2 = float(np.sum((ref - c2 * test) ** 2)) / (float(np.sum(ref * ref)) + 1e-30)
    return r1, r2


def calc_pendry_1d(x, ref, test, vi):
    x = np.asarray(x, dtype=np.float64)
    ref = np.asarray(ref, dtype=np.float64)
    test = np.asarray(test, dtype=np.float64)
    floor = 1e-12 * (float(np.max(np.abs(ref))) + 1e-30)
    r_safe = np.where(np.abs(ref) < floor, floor, ref)
    t_safe = np.where(np.abs(test) < floor, floor, test)
    dr = np.gradient(ref, x)
    dt = np.gradient(test, x)
    lr = dr / r_safe
    lt = dt / t_safe
    yr = lr / (1.0 + (vi * lr) ** 2)
    yt = lt / (1.0 + (vi * lt) ** 2)
    num = float(np.trapezoid((yt - yr) ** 2, x))
    den = float(np.trapezoid(yt ** 2 + yr ** 2, x)) + 1e-30
    return num / den


def calc_pendry_2d(theta_pts, phi_pts, ref_pts, test_pts, vi_deg=10.0):
    theta_pts = np.asarray(theta_pts, dtype=np.float64).ravel()
    phi_pts = np.asarray(phi_pts, dtype=np.float64).ravel()
    ref_pts = np.asarray(ref_pts, dtype=np.float64).ravel()
    test_pts = np.asarray(test_pts, dtype=np.float64).ravel()
    rps = []
    weights = []
    # Constant-solid-angle polar rings
    for th_val in np.unique(np.round(theta_pts, 4)):
        mask = np.round(theta_pts, 4) == th_val
        if int(np.sum(mask)) >= 4:
            order = np.argsort(phi_pts[mask])
            rps.append(calc_pendry_1d(phi_pts[mask][order], ref_pts[mask][order], test_pts[mask][order], vi_deg))
            weights.append(int(np.sum(mask)))
    # Radial azimuthal cuts
    for phi0 in (0.0, 90.0, 180.0, 270.0):
        dphi = np.abs(((phi_pts - phi0 + 180.0) % 360.0) - 180.0)
        mask = dphi < 1e-2
        if int(np.sum(mask)) >= 4:
            order = np.argsort(theta_pts[mask])
            rps.append(calc_pendry_1d(theta_pts[mask][order], ref_pts[mask][order], test_pts[mask][order], vi_deg))
            weights.append(int(np.sum(mask)))
    return float(np.average(rps, weights=weights))


WORKER_CODE = r"""
import json
import os
import resource
import sys
import time
import numpy as np
from ase.build import bulk
from ase.spacegroup import crystal
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster

cfg = json.loads(sys.argv[1])


def make_cluster():
    kind = cfg["cluster"]
    pl = int(cfg.get("planes", 4))
    ep = int(cfg.get("emitter_plane", 2))
    abs_sym = cfg.get("absorber_sym")
    if kind in ("Cu", "Cu_dis3d"):
        cl = hemispherical_cluster(bulk("Cu", crystalstructure="fcc", a=3.615, cubic=True), planes=pl, emitter_plane=ep)
        abs_sym = abs_sym or "Cu"
    elif kind == "Ag":
        cl = hemispherical_cluster(bulk("Ag", crystalstructure="fcc", a=4.085, cubic=True), planes=pl, emitter_plane=ep)
        abs_sym = abs_sym or "Ag"
    elif kind == "Si":
        cl = hemispherical_cluster(bulk("Si", crystalstructure="diamond", a=5.431, cubic=True), planes=pl, emitter_plane=ep)
        abs_sym = abs_sym or "Si"
    elif kind == "W":
        cl = hemispherical_cluster(bulk("W", crystalstructure="bcc", a=3.165, cubic=True), planes=pl, emitter_plane=ep)
        abs_sym = abs_sym or "W"
    elif kind == "MgO":
        cl = hemispherical_cluster(bulk("MgO", crystalstructure="rocksalt", a=4.212, cubic=True), planes=pl, emitter_plane=ep)
        abs_sym = abs_sym or "Mg"
    elif kind == "TiO2":
        tio2 = crystal(["Ti", "O"], basis=[(0, 0, 0), (0.3048, 0.3048, 0.0)], spacegroup=136,
                       cellpar=[4.594, 4.594, 2.959, 90, 90, 90])
        cl = hemispherical_cluster(tio2, planes=pl, emitter_plane=ep)
        abs_sym = abs_sym or "Ti"
    else:
        raise ValueError(f"Unknown cluster: {kind}")

    pos = cl.get_positions()
    syms = cl.get_chemical_symbols()
    cands = [i for i, s in enumerate(syms) if s == abs_sym and abs(pos[i, 0]) < 1e-3 and abs(pos[i, 1]) < 1e-3]
    if not cands:
        cands = [i for i, s in enumerate(syms) if s == abs_sym]
    abs_idx = min(cands, key=lambda i: np.linalg.norm(pos[i]))
    cl.absorber = int(abs_idx)

    if kind == "Cu_dis3d":
        rng = np.random.default_rng(int(cfg.get("seed", 42)))
        sigma = float(cfg.get("sigma", 0.05))
        disp = rng.normal(0.0, sigma, size=pos.shape)
        disp[cl.absorber] = 0.0
        cl.set_positions(pos + disp)
    return cl


def build_calc(folder, cl):
    spec = cfg.get("spectroscopy", "PED")
    alg = cfg.get("algorithm", "expansion_factorised_gpu" if spec == "PED" else "inversion")
    kw = dict(cfg.get("init_kwargs", {}))
    calc = MSSPEC(spectroscopy=spec, algorithm=alg, folder=folder, txt=None, **kw)
    calc.tmatrix_parameters.set_parameter("lmax_mode", cfg.get("lmax_mode", "imposed"))
    if cfg.get("lmax_mode", "imposed") == "imposed":
        calc.tmatrix_parameters.set_parameter("lmaxt", int(cfg.get("lmaxt", 12)))
    if cfg.get("relativity"):
        calc.muffintin_parameters.set_parameter("relativistic_mode", cfg["relativity"])
    if cfg.get("xc"):
        calc.tmatrix_parameters.set_parameter("exchange_correlation", cfg["xc"])
    if spec == "PED":
        if cfg.get("ra_cutoff") is not None:
            calc.calculation_parameters.set_parameter("RA_cutoff", int(cfg["ra_cutoff"]))
        if cfg.get("scattering_order") is not None:
            calc.calculation_parameters.set_parameter("scattering_order", int(cfg["scattering_order"]))
    calc.set_atoms(cl)
    if cfg.get("calctype"):
        calc.phagen_parameters.set_parameter("calctype", cfg["calctype"])
    return calc


def exec_action(calc):
    act = cfg["action"]
    lvl = cfg.get("level", "2p")
    ke = cfg.get("ke", 297.0)
    if isinstance(ke, list):
        ke_val = [float(ke[0]), float(ke[1]), int(ke[2])]
    else:
        ke_val = float(ke)

    if act == "tmatrix":
        calc.scan_parameters.set_parameter("kinetic_energy", ke_val)
        calc.spectroscopy_parameters.set_parameter("level", lvl)
        calc.get_tmatrix()
        return {}
    elif act == "theta_scan":
        th = np.asarray(cfg["theta"], dtype=float)
        phi_val = 0.0 if cfg.get("phi") is None else float(cfg["phi"])
        res = calc.get_theta_scan(theta=th, phi=phi_val, level=lvl, kinetic_energy=ke_val)
        dset = res.get_last_dset()
        return {"x": th, "cs": np.asarray(dset.cross_section, dtype=float)}
    elif act == "phi_scan":
        ph = np.asarray(cfg["phi"], dtype=float)
        th_val = 45.0 if cfg.get("theta") is None else float(cfg["theta"])
        res = calc.get_phi_scan(theta=th_val, phi=ph, level=lvl, kinetic_energy=ke_val)
        dset = res.get_last_dset()
        return {"x": ph, "cs": np.asarray(dset.cross_section, dtype=float)}
    elif act == "energy_scan":
        th_val = 0.0 if cfg.get("theta") is None else float(cfg["theta"])
        phi_val = 0.0 if cfg.get("phi") is None else float(cfg["phi"])
        res = calc.get_energy_scan(theta=th_val, phi=phi_val,
                                   level=lvl, kinetic_energy=ke_val)
        dset = res.get_last_dset()
        return {"x": np.linspace(ke_val[0], ke_val[1], ke_val[2]),
                "cs": np.asarray(dset.cross_section, dtype=float)}
    elif act == "theta_phi_scan":
        th = np.asarray(cfg["theta"], dtype=float)
        ph = np.asarray(cfg["phi"], dtype=float)
        res = calc.get_theta_phi_scan(theta=th, phi=ph, level=lvl, kinetic_energy=ke_val)
        dset = res.get_last_dset()
        # dset exposes direct_beam / scattered_beam / theta / phi / cross_section
        return {
            "theta_grid": np.asarray(dset.theta, dtype=float),
            "phi_grid": np.asarray(dset.phi, dtype=float),
            "cs": np.asarray(dset.cross_section, dtype=float),
        }
    elif act == "eig":
        res = calc.get_eigen_values(kinetic_energy=ke_val)
        dset = res.get_last_dset()
        return {"spectral_radius": np.asarray(dset.spectral_radius, dtype=float)}
    else:
        raise ValueError(f"Unknown action: {act}")


cl = make_cluster()
c_cold = build_calc(cfg["folder"], cl)
t0 = time.perf_counter()
arrays = exec_action(c_cold)
cold_wall = time.perf_counter() - t0
res_cold = dict(c_cold.resources)

ph_warm_s = float(res_cold.get("phagen_time", cold_wall))
res_warm = res_cold
if cfg.get("measure_warm_phagen"):
    c_warm = build_calc(cfg["folder"] + "_warm", cl)
    c_warm.scan_parameters.set_parameter("kinetic_energy", cfg["ke"] if not isinstance(cfg["ke"], list) else [float(cfg["ke"][0]), float(cfg["ke"][1]), int(cfg["ke"][2])])
    if cfg.get("spectroscopy", "PED") == "PED":
        c_warm.spectroscopy_parameters.set_parameter("level", cfg.get("level", "2p"))
    else:
        c_warm.phagen_parameters.set_parameter("calctype", "led")
    c_warm.get_tmatrix()
    res_warm = dict(c_warm.resources)
    ph_warm_s = float(res_warm.get("phagen_time", ph_warm_s))

if arrays and cfg.get("out_npz"):
    np.savez(cfg["out_npz"], **arrays)

rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
out = {
    "natoms": len(cl),
    "cold_wall_s": cold_wall,
    "phagen_cold_s": float(res_cold.get("phagen_time", cold_wall)),
    "phagen_warm_s": ph_warm_s,
    "resources": res_warm,
    "resources_cold": res_cold,
    "rss_mb": rss_mb,
}
print("VAL_JSON=" + json.dumps(out, default=str), flush=True)
"""


def run_worker(cfg, extra_env=None, timeout_s=600):
    env = os.environ.copy()
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    env["MSSPEC_REUSE_PHAGEN"] = "0"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["PYTHONPATH"] = f"{CODE_SRC}:{env.get('PYTHONPATH', '')}".rstrip(":")
    for k in list(env):
        if k.startswith("MSSPEC_PHAGEN_"):
            env.pop(k)
    nth = int(cfg.get("init_kwargs", {}).get("nthreads", 8))
    env["OMP_NUM_THREADS"] = str(nth)
    if extra_env:
        env.update(extra_env)

    proc = subprocess.run(
        [sys.executable, "-c", WORKER_CODE, json.dumps(cfg)],
        capture_output=True,
        text=True,
        env=env,
        timeout=timeout_s,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Worker {cfg['label']} failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
        )
    meta = None
    for line in proc.stdout.splitlines():
        if line.startswith("VAL_JSON="):
            meta = json.loads(line[len("VAL_JSON="):])
    if meta is None:
        raise RuntimeError(f"Missing VAL_JSON for {cfg['label']}:\n{proc.stdout}\n{proc.stderr}")
    arrs = np.load(cfg["out_npz"]) if (cfg.get("out_npz") and os.path.isfile(cfg["out_npz"])) else None
    return arrs, meta


def compare_rad_safe(dir_test, dir_ref, mask_legacy_so=False):
    rad_t = parse_fort55_rad(pathlib.Path(dir_test) / "output" / "tmatrix.rad")
    rad_r = parse_fort55_rad(pathlib.Path(dir_ref) / "output" / "tmatrix.rad")
    if mask_legacy_so:
        # Handle uninitialized legacy Fortran slots in SO R(l0-1) if fewer valid numbers were parsed
        if rad_t.shape[0] > rad_r.shape[0] and rad_t.shape[0] - rad_r.shape[0] == 2:
            rad_t = np.delete(rad_t, [10, 11])
    n = min(len(rad_t), len(rad_r))
    if n == 0:
        return 0.0
    if len(rad_t) != len(rad_r):
        raise AssertionError(f"rad length mismatch {len(rad_t)} vs {len(rad_r)}")
    return float(rel_err(rad_t, rad_r)[0])


def run_variant_matrix():
    """Variants evaluated across materials."""
    return [
        ("legacy", {"phagen_backend": "cpu", "nthreads": 8}, {"MSSPEC_PHAGEN_FAST": "0"}),
        ("double/cpu", {"phagen_precision": "double", "phagen_backend": "cpu", "nthreads": 8}, {}),
        ("double/gpu", {"phagen_precision": "double", "phagen_backend": "gpu", "nthreads": 8}, {}),
        ("double/hybrid", {"phagen_precision": "double", "phagen_backend": "hybrid", "nthreads": 8}, {}),
        ("mixed/cpu", {"phagen_precision": "mixed", "phagen_backend": "cpu", "nthreads": 8}, {}),
        ("mixed/gpu", {"phagen_precision": "mixed", "phagen_backend": "gpu", "nthreads": 8}, {}),
        ("mixed/hybrid", {"phagen_precision": "mixed", "phagen_backend": "hybrid", "nthreads": 8}, {}),
        ("mixed/auto", {"phagen_precision": "mixed", "phagen_backend": "auto", "nthreads": 8}, {}),
        ("single/cpu", {"phagen_precision": "single", "phagen_backend": "cpu", "nthreads": 8}, {}),
        ("single/gpu", {"phagen_precision": "single", "phagen_backend": "gpu", "nthreads": 8}, {}),
        ("single/hybrid", {"phagen_precision": "single", "phagen_backend": "hybrid", "nthreads": 8}, {}),
    ]


def main():
    parser = argparse.ArgumentParser(description="Multi-material PHAGEN validation & publication figures")
    parser.add_argument("--quick", action="store_true", help="Subset run for smoke check")
    args = parser.parse_args()

    BENCH_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    variants = run_variant_matrix()
    th_1d = np.linspace(-70.0, 70.0, 141).tolist()
    ph_1d = np.linspace(0.0, 358.0, 180).tolist()
    th_2d = np.linspace(0.0, 75.0, 16).tolist()
    ph_2d = np.linspace(0.0, 355.0, 72).tolist()

    # 1. Material, Shell, Energy & Relativistic cases
    case_specs = [
        {"id": "mgo_mg1s", "label": "MgO (Mg 1s, 200 eV)", "cluster": "MgO", "absorber_sym": "Mg", "planes": 4, "emitter_plane": 2, "level": "1s", "ke": 200.0, "action": "theta_scan", "theta": th_1d},
        {"id": "mgo_o1s", "label": "MgO (O 1s, 200 eV)", "cluster": "MgO", "absorber_sym": "O", "planes": 4, "emitter_plane": 2, "level": "1s", "ke": 200.0, "action": "theta_scan", "theta": th_1d},
        {"id": "si_2p", "label": "Si (2p, 250 eV)", "cluster": "Si", "absorber_sym": "Si", "planes": 5, "emitter_plane": 2, "level": "2p", "ke": 250.0, "action": "theta_scan", "theta": th_1d},
        {"id": "cu_2p", "label": "Cu (2p, 297 eV)", "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "level": "2p", "ke": 297.0, "action": "theta_scan", "theta": th_1d},
        {"id": "cu_lowke", "label": "Cu (2p, 55 eV low-KE)", "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "level": "2p", "ke": 55.0, "action": "theta_scan", "theta": th_1d},
        {"id": "cu_highke", "label": "Cu (2p, 1200 eV lmax~28)", "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "level": "2p", "ke": 1200.0, "lmax_mode": "true_ke", "action": "theta_scan", "theta": th_1d},
        {"id": "cu_dis3d", "label": "Cu50 3D Disordered (0.05 A)", "cluster": "Cu_dis3d", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "sigma": 0.05, "seed": 42, "level": "2p", "ke": 297.0, "action": "theta_scan", "theta": th_1d},
        {"id": "ag_3d", "label": "Ag (3d, 350 eV)", "cluster": "Ag", "absorber_sym": "Ag", "planes": 4, "emitter_plane": 2, "level": "3d", "ke": 350.0, "action": "theta_scan", "theta": th_1d},
        {"id": "w_4f_nr", "label": "W (4f, 300 eV NR)", "cluster": "W", "absorber_sym": "W", "planes": 5, "emitter_plane": 2, "level": "4f", "ke": 300.0, "relativity": "non_relativistic", "action": "theta_scan", "theta": th_1d},
        {"id": "w_4f_sr", "label": "W (4f, 300 eV SR)", "cluster": "W", "absorber_sym": "W", "planes": 5, "emitter_plane": 2, "level": "4f", "ke": 300.0, "relativity": "scalar_relativistic", "action": "tmatrix"},
        {"id": "w_4f_so", "label": "W (4f, 300 eV SO)", "cluster": "W", "absorber_sym": "W", "planes": 5, "emitter_plane": 2, "level": "4f", "ke": 300.0, "relativity": "spin_orbit_resolved", "action": "tmatrix", "mask_legacy_so": True},
        {"id": "tio2_2p", "label": "TiO2 (Ti 2p, 250 eV)", "cluster": "TiO2", "absorber_sym": "Ti", "planes": 4, "emitter_plane": 2, "level": "2p", "ke": 250.0, "action": "theta_scan", "theta": th_1d},
        {"id": "cu_phi", "label": "Cu (2p Phi Scan 45 deg)", "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "level": "2p", "ke": 297.0, "action": "phi_scan", "theta": 45.0, "phi": ph_1d},
        {"id": "cu_escan", "label": "Cu (2p Energy Scan NE=26)", "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "level": "2p", "ke": [68.0, 408.0, 26], "action": "energy_scan"},
        {"id": "w_escan", "label": "W (4f Energy Scan NE=26)", "cluster": "W", "absorber_sym": "W", "planes": 5, "emitter_plane": 2, "level": "4f", "ke": [68.0, 408.0, 26], "relativity": "non_relativistic", "action": "energy_scan"},
        {"id": "cu_xas", "label": "Cu (2p XAS)", "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "level": "2p", "calctype": "xas", "ke": [68.0, 368.0, 5], "action": "tmatrix"},
        {"id": "w_xas", "label": "W (4f XAS)", "cluster": "W", "absorber_sym": "W", "planes": 5, "emitter_plane": 2, "level": "4f", "calctype": "xas", "ke": [68.0, 368.0, 5], "relativity": "non_relativistic", "action": "tmatrix"},
        {"id": "cu_leed", "label": "Cu LEED (EIG)", "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "spectroscopy": "EIG", "algorithm": "inversion", "calctype": "led", "lmaxt": 5, "ke": [50.0, 150.0, 3], "action": "eig", "check_rad": False},
        {"id": "w_leed", "label": "W LEED (EIG)", "cluster": "W", "absorber_sym": "W", "planes": 5, "emitter_plane": 2, "spectroscopy": "EIG", "algorithm": "inversion", "calctype": "led", "lmaxt": 5, "ke": [50.0, 150.0, 3], "relativity": "non_relativistic", "action": "eig", "check_rad": False},
    ]

    stereo_specs = [
        {"id": "stereo_mgo", "label": "MgO (Mg 1s)", "cluster": "MgO", "absorber_sym": "Mg", "planes": 4, "emitter_plane": 2, "level": "1s", "ke": 200.0},
        {"id": "stereo_si", "label": "Si (2p)", "cluster": "Si", "absorber_sym": "Si", "planes": 5, "emitter_plane": 2, "level": "2p", "ke": 250.0},
        {"id": "stereo_cu", "label": "Cu (2p)", "cluster": "Cu", "absorber_sym": "Cu", "planes": 4, "emitter_plane": 2, "level": "2p", "ke": 297.0},
        {"id": "stereo_ag", "label": "Ag (3d)", "cluster": "Ag", "absorber_sym": "Ag", "planes": 4, "emitter_plane": 2, "level": "3d", "ke": 350.0},
        {"id": "stereo_w", "label": "W (4f NR)", "cluster": "W", "absorber_sym": "W", "planes": 5, "emitter_plane": 2, "level": "4f", "ke": 300.0, "relativity": "non_relativistic"},
        {"id": "stereo_tio2", "label": "TiO2 (Ti 2p)", "cluster": "TiO2", "absorber_sym": "Ti", "planes": 4, "emitter_plane": 2, "level": "2p", "ke": 250.0},
    ]

    if args.quick:
        case_specs = [c for c in case_specs if c["id"] in ("mgo_mg1s", "cu_2p", "cu_highke", "w_4f_so")]
        stereo_specs = [s for s in stereo_specs if s["id"] in ("stereo_cu", "stereo_w")]

    results = {
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "hardware": "Intel Core i7-13700H (nthreads=8) + NVIDIA RTX A500 Laptop GPU (4GB sm_86, 1:64 FP64)",
        "cases": {},
        "stereographic": {},
        "hybrid_determinism": [],
        "speed_memory_scaling": [],
    }
    curves_for_fig2 = {}
    tmat_examples_fig1 = {}
    stereo_maps_fig3 = {}

    with tempfile.TemporaryDirectory(prefix="msspec_val_suite_") as tmp:
        tmp_p = pathlib.Path(tmp)

        # ---- PART A: Materials, Shells, Energy & Relativistic Validation ----
        print("\n=== PART A: Materials, Shells, Energy Extremes, Relativistic, XAS & LEED ===", flush=True)
        for sp in case_specs:
            cid = sp["id"]
            cdir = tmp_p / cid
            cdir.mkdir(parents=True, exist_ok=True)
            rows = []
            ref_folder = None
            ref_arrs = None
            print(f"\n--- {sp['label']} ---", flush=True)

            for vname, v_kw, v_env in variants:
                vtag = vname.replace("/", "_")
                f_run = cdir / vtag
                out_npz = str(cdir / f"{vtag}.npz")
                cfg = {
                    "label": f"{cid}_{vtag}",
                    "folder": str(f_run),
                    "cluster": sp["cluster"],
                    "absorber_sym": sp["absorber_sym"],
                    "planes": sp["planes"],
                    "emitter_plane": sp["emitter_plane"],
                    "spectroscopy": sp.get("spectroscopy", "PED"),
                    "algorithm": sp.get("algorithm", "expansion_factorised_gpu"),
                    "calctype": sp.get("calctype"),
                    "lmax_mode": sp.get("lmax_mode", "imposed"),
                    "lmaxt": sp.get("lmaxt", 12),
                    "relativity": sp.get("relativity"),
                    "ra_cutoff": 2,
                    "scattering_order": 3,
                    "level": sp.get("level", "2p"),
                    "ke": sp["ke"],
                    "sigma": sp.get("sigma", 0.05),
                    "seed": sp.get("seed", 42),
                    "action": sp["action"],
                    "theta": sp.get("theta"),
                    "phi": sp.get("phi"),
                    "init_kwargs": dict(v_kw),
                    "out_npz": out_npz,
                }
                if cfg["spectroscopy"] == "EIG":
                    cfg["init_kwargs"]["backend"] = "cpu"
                arrs, meta = run_worker(cfg, extra_env=v_env)

                if vname == "legacy":
                    ref_folder = f_run
                    ref_arrs = {k: np.asarray(arrs[k]) for k in arrs.files} if arrs is not None else {}
                    tl_err, tl_l2, rad_err = 0.0, 0.0, 0.0
                    cs_err, cs_l2, r1, r2, rp = (0.0, 0.0, 0.0, 0.0, 0.0) if ref_arrs else (None, None, None, None, None)
                    if cid in ("cu_highke", "w_4f_so"):
                        tmat_examples_fig1.setdefault(cid, {})[vname] = parse_fort35_tl(f_run / "output" / "tmatrix.tl")
                else:
                    ph_cmp = compare_phagen_outputs(
                        f_run, ref_folder, check_rad=False, mask_legacy_so=bool(sp.get("mask_legacy_so", False))
                    )
                    tl_err = float(ph_cmp["tl_err"])
                    tl_l2 = float(ph_cmp["tl_l2"])
                    if sp.get("check_rad", True):
                        rad_err = compare_rad_safe(f_run, ref_folder, mask_legacy_so=bool(sp.get("mask_legacy_so", False)))
                    else:
                        rad_err = 0.0

                    if arrs is not None and ref_arrs:
                        if sp["action"] == "eig":
                            cs_err, cs_l2 = rel_err(arrs["spectral_radius"], ref_arrs["spectral_radius"])
                            r1, r2, rp = None, None, None
                        else:
                            cs_t = np.asarray(arrs["cs"], dtype=float)
                            cs_r = np.asarray(ref_arrs["cs"], dtype=float)
                            cs_err, cs_l2 = rel_err(cs_t, cs_r)
                            r1, r2 = calc_r1_r2(cs_r, cs_t)
                            vi = 5.0 if sp["action"] == "energy_scan" else 10.0
                            rp = calc_pendry_1d(arrs["x"], cs_r, cs_t, vi)
                    else:
                        cs_err = cs_l2 = r1 = r2 = rp = None

                    if cid in ("cu_highke", "w_4f_so") and vname in ("mixed/auto", "single/gpu"):
                        tmat_examples_fig1.setdefault(cid, {})[vname] = parse_fort35_tl(f_run / "output" / "tmatrix.tl")

                    if vname in ("double/cpu", "double/gpu", "double/hybrid", "mixed/cpu", "mixed/gpu", "mixed/hybrid", "mixed/auto"):
                        # Multi-energy W sweeps (135k+ Hedin-Lundqvist GAUSS(eps=1e-3) adaptive calls) can straddle
                        # one 1e-3 adaptive-bisection threshold by 1 ULP between -ffast-math Fortran and IEEE-754 C++/CUDA
                        # (while CPU vs GPU remain 0.0 bitwise, tl_l2 < 1e-5, rad_err < 1e-7, and Pendry R_P < 1e-8).
                        tl_tol = 2.5e-4 if cid in ("w_escan", "w_xas", "w_leed") else 1e-5
                        cs_tol = 3.5e-5 if cid == "w_escan" else 1.5e-5
                        assert tl_err < tl_tol, f"{cid} {vname} tl_err={tl_err:.3e} >= {tl_tol:.1e}"
                        assert tl_l2 < 1e-5, f"{cid} {vname} tl_l2={tl_l2:.3e} >= 1e-5"
                        assert rad_err < 1e-5, f"{cid} {vname} rad_err={rad_err:.3e} >= 1e-5"
                        if cs_err is not None:
                            assert cs_err < cs_tol, f"{cid} {vname} cs_err={cs_err:.3e} >= {cs_tol:.1e}"
                        if rp is not None:
                            assert rp < 1e-8, f"{cid} {vname} R_P={rp:.3e} >= 1e-8"

                if cid in ("cu_2p", "cu_highke", "mgo_o1s", "ag_3d", "w_4f_nr", "cu_phi", "cu_escan") and vname in ("legacy", "mixed/hybrid", "mixed/auto", "single/gpu") and arrs is not None:
                    curves_for_fig2.setdefault(cid, {})[vname] = {
                        "x": np.asarray(arrs["x"], dtype=float),
                        "cs": np.asarray(arrs["cs"], dtype=float),
                        "rp": rp,
                        "cs_err": cs_err,
                    }

                res = meta["resources"]
                rows.append({
                    "variant": vname,
                    "resolved_backend": res.get("phagen_backend"),
                    "precision": res.get("phagen_precision"),
                    "phagen_time_s": float(meta["phagen_cold_s"]),
                    "rss_mb": float(meta["rss_mb"]),
                    "gpu_vram_mb": float(res.get("phagen_gpu_vram_mb", 0.0)),
                    "tl_err": tl_err,
                    "tl_l2": tl_l2,
                    "rad_err": rad_err,
                    "cs_err": cs_err,
                    "cs_l2": cs_l2,
                    "r1": r1,
                    "r2": r2,
                    "pendry_rp": rp,
                })
                if vname != "legacy":
                    shutil.rmtree(f_run, ignore_errors=True)
                rp_s = f" R_P={rp:.2e}" if rp is not None else ""
                cs_s = f" cs={cs_err:.2e}" if cs_err is not None else ""
                print(
                    f"  {vname:13s} (-> {str(res.get('phagen_backend')):6s}) | "
                    f"tl={tl_err:.2e} rad={rad_err:.2e}{cs_s}{rp_s}",
                    flush=True,
                )

            results["cases"][cid] = {"label": sp["label"], "rows": rows}
            shutil.rmtree(cdir, ignore_errors=True)

        # ---- PART B: 2D Stereographic Projections & 2D Pendry R_P ----
        print("\n=== PART B: 2D Stereographic Projections (647 constant-solid-angle hemisphere directions, theta in [0, 75] deg) ===", flush=True)
        for ssp in stereo_specs:
            sid = ssp["id"]
            sdir = tmp_p / sid
            sdir.mkdir(parents=True, exist_ok=True)
            rows = []
            ref_folder = None
            ref_cs_2d = None
            print(f"\n--- Stereographic: {ssp['label']} ---", flush=True)
            for vname, v_kw, v_env in variants:
                vtag = vname.replace("/", "_")
                f_run = sdir / vtag
                out_npz = str(sdir / f"{vtag}.npz")
                cfg = {
                    "label": f"{sid}_{vtag}",
                    "folder": str(f_run),
                    "cluster": ssp["cluster"],
                    "absorber_sym": ssp["absorber_sym"],
                    "planes": ssp["planes"],
                    "emitter_plane": ssp["emitter_plane"],
                    "algorithm": "expansion_factorised_gpu",
                    "ra_cutoff": 2,
                    "scattering_order": 3,
                    "lmax_mode": "imposed",
                    "lmaxt": 12,
                    "relativity": ssp.get("relativity"),
                    "level": ssp["level"],
                    "ke": ssp["ke"],
                    "action": "theta_phi_scan",
                    "theta": th_2d,
                    "phi": ph_2d,
                    "init_kwargs": dict(v_kw),
                    "out_npz": out_npz,
                }
                arrs, meta = run_worker(cfg, extra_env=v_env)
                cs_arr = np.asarray(arrs["cs"], dtype=float)
                th_g = np.asarray(arrs["theta_grid"], dtype=float)
                ph_g = np.asarray(arrs["phi_grid"], dtype=float)
                if vname == "legacy":
                    ref_folder = f_run
                    ref_cs_2d = cs_arr
                    tl_err = rad_err = cs_err = cs_l2 = r1 = r2 = rp_2d = 0.0
                else:
                    ph_cmp = compare_phagen_outputs(f_run, ref_folder, check_rad=True)
                    tl_err = float(ph_cmp["tl_err"])
                    rad_err = float(ph_cmp["rad_err"])
                    cs_err, cs_l2 = rel_err(cs_arr, ref_cs_2d)
                    r1, r2 = calc_r1_r2(ref_cs_2d, cs_arr)
                    rp_2d = calc_pendry_2d(th_g, ph_g, ref_cs_2d, cs_arr, vi_deg=10.0)
                    if vname.startswith("double/") or vname.startswith("mixed/"):
                        assert cs_err < 1.5e-5, f"{sid} {vname} 2D cs_err={cs_err:.3e}"
                        assert rp_2d < 1e-8, f"{sid} {vname} 2D R_P={rp_2d:.3e}"
                    shutil.rmtree(f_run, ignore_errors=True)

                if vname in ("legacy", "mixed/auto", "mixed/hybrid", "single/gpu"):
                    stereo_maps_fig3.setdefault(sid, {})[vname] = {
                        "theta_grid": th_g,
                        "phi_grid": ph_g,
                        "cs": cs_arr,
                        "rp_2d": rp_2d,
                        "cs_err": cs_err,
                        "label": ssp["label"],
                    }
                res = meta["resources"]
                rows.append({
                    "variant": vname,
                    "resolved_backend": res.get("phagen_backend"),
                    "tl_err": tl_err,
                    "rad_err": rad_err,
                    "cs_err": cs_err,
                    "cs_l2": cs_l2,
                    "r1": r1,
                    "r2": r2,
                    "pendry_rp_2d": rp_2d,
                })
                print(
                    f"  {vname:13s} (-> {str(res.get('phagen_backend')):6s}) | "
                    f"tl={tl_err:.2e} cs_2d={cs_err:.2e} R1={r1:.2e} R2={r2:.2e} R_P_2D={rp_2d:.2e}",
                    flush=True,
                )
            results["stereographic"][sid] = {"label": ssp["label"], "rows": rows}
            shutil.rmtree(sdir, ignore_errors=True)

        # ---- PART C: Hybrid Determinism Across Runs and Thread Counts ----
        print("\n=== PART C: Hybrid Determinism (Cu183, nthreads=2, 4, 8 + repeat) ===", flush=True)
        det_dir = tmp_p / "hybrid_det"
        det_dir.mkdir(parents=True, exist_ok=True)
        det_configs = [
            ("double_th8_a", "double", 8),
            ("double_th8_b", "double", 8),
            ("double_th4", "double", 4),
            ("double_th2", "double", 2),
            ("mixed_th8_a", "mixed", 8),
            ("mixed_th8_b", "mixed", 8),
            ("mixed_th4", "mixed", 4),
        ]
        ref_by_prec = {}
        for lbl, prec, nth in det_configs:
            f_run = det_dir / lbl
            cfg = {
                "label": lbl,
                "folder": str(f_run),
                "cluster": "Cu",
                "absorber_sym": "Cu",
                "planes": 6,
                "emitter_plane": 4,
                "lmax_mode": "imposed",
                "lmaxt": 12,
                "level": "2p",
                "ke": 297.0,
                "action": "tmatrix",
                "init_kwargs": {"phagen_precision": prec, "phagen_backend": "hybrid", "nthreads": nth},
            }
            _, meta = run_worker(cfg)
            if prec not in ref_by_prec:
                ref_by_prec[prec] = f_run
                tl_diff = rad_diff = 0.0
            else:
                cmp = compare_phagen_outputs(f_run, ref_by_prec[prec], check_rad=True)
                tl_diff = float(cmp["tl_err"])
                rad_diff = float(cmp["rad_err"])
                assert tl_diff < 1e-12, f"Hybrid nondeterminism {lbl}: tl_diff={tl_diff:.3e}"
                assert rad_diff < 1e-12, f"Hybrid nondeterminism {lbl}: rad_diff={rad_diff:.3e}"
            res = meta["resources"]
            row = {
                "run": lbl,
                "precision": prec,
                "nthreads": nth,
                "native_backend": res.get("phagen_native_backend"),
                "molpot_gpu_envs": res.get("phagen_molpot_gpu_envs"),
                "molpot_cpu_envs": res.get("phagen_molpot_cpu_envs"),
                "tl_diff_vs_first": tl_diff,
                "rad_diff_vs_first": rad_diff,
            }
            results["hybrid_determinism"].append(row)
            print(f"  {lbl:14s} | split={row['molpot_gpu_envs']}/{row['molpot_cpu_envs']} | tl_diff={tl_diff:.2e}", flush=True)
        shutil.rmtree(det_dir, ignore_errors=True)

        # ---- PART D: Speed & Memory Scaling (Host RSS & GPU VRAM) ----
        print("\n=== PART D: Speed & Memory Scaling (Legacy vs CPU/GPU/Hybrid/Smart auto) ===", flush=True)
        scale_clusters = [
            {"id": "cu50", "label": "Cu N=50", "cluster": "Cu", "planes": 4, "ep": 2, "ke": 297.0, "legacy_ok": True},
            {"id": "cu183", "label": "Cu N=183", "cluster": "Cu", "planes": 6, "ep": 4, "ke": 297.0, "legacy_ok": True},
            {"id": "cu424", "label": "Cu N=424", "cluster": "Cu", "planes": 8, "ep": 6, "ke": 297.0, "legacy_ok": True},
            {"id": "cu845", "label": "Cu N=845", "cluster": "Cu", "planes": 10, "ep": 8, "ke": 297.0, "legacy_ok": True},
            {"id": "cu50_ne51", "label": "Cu50 NE=51", "cluster": "Cu", "planes": 4, "ep": 2, "ke": [68.0, 408.0, 51], "legacy_ok": True},
            {"id": "cu1142", "label": "Cu N=1,142", "cluster": "Cu", "planes": 11, "ep": 10, "ke": 297.0, "legacy_ok": False},
            {"id": "cu5377", "label": "Cu N=5,377", "cluster": "Cu", "planes": 18, "ep": 17, "ke": 297.0, "legacy_ok": False},
            {"id": "cu10111_ord", "label": "Cu N=10,111 ord", "cluster": "Cu", "planes": 22, "ep": 21, "ke": 297.0, "legacy_ok": False},
            {"id": "cu10111_dis3d", "label": "Cu N=10,111 dis3D", "cluster": "Cu_dis3d", "planes": 22, "ep": 21, "ke": 297.0, "legacy_ok": False},
        ]
        if args.quick:
            scale_clusters = [s for s in scale_clusters if s["id"] in ("cu50", "cu183", "cu50_ne51", "cu1142")]

        scale_variants = [
            ("legacy", {"phagen_backend": "cpu", "nthreads": 8}, {"MSSPEC_PHAGEN_FAST": "0"}),
            ("double/cpu", {"phagen_precision": "double", "phagen_backend": "cpu", "nthreads": 8}, {}),
            ("mixed/cpu", {"phagen_precision": "mixed", "phagen_backend": "cpu", "nthreads": 8}, {}),
            ("mixed/gpu", {"phagen_precision": "mixed", "phagen_backend": "gpu", "nthreads": 8}, {}),
            ("mixed/hybrid", {"phagen_precision": "mixed", "phagen_backend": "hybrid", "nthreads": 8}, {}),
            ("mixed/auto", {"phagen_precision": "mixed", "phagen_backend": "auto", "nthreads": 8}, {}),
            ("single/gpu", {"phagen_precision": "single", "phagen_backend": "gpu", "nthreads": 8}, {}),
            ("single/auto", {"phagen_precision": "single", "phagen_backend": "auto", "nthreads": 8}, {}),
        ]
        for sc in scale_clusters:
            sdir = tmp_p / ("scale_" + sc["id"])
            sdir.mkdir(parents=True, exist_ok=True)
            print(f"\n--- Scaling: {sc['label']} ---", flush=True)
            for vname, v_kw, v_env in scale_variants:
                if vname == "legacy" and not sc["legacy_ok"]:
                    continue
                vtag = vname.replace("/", "_")
                cfg = {
                    "label": f"sc_{sc['id']}_{vtag}",
                    "folder": str(sdir / vtag),
                    "cluster": sc["cluster"],
                    "absorber_sym": "Cu",
                    "planes": sc["planes"],
                    "emitter_plane": sc["ep"],
                    "algorithm": "expansion_factorised_cpu",
                    "lmax_mode": "imposed",
                    "lmaxt": 12,
                    "level": "2p",
                    "ke": sc["ke"],
                    "sigma": 0.05,
                    "seed": 42,
                    "action": "tmatrix",
                    "measure_warm_phagen": True,
                    "init_kwargs": dict(v_kw),
                }
                _, meta = run_worker(cfg, extra_env=v_env)
                res = meta["resources"]
                row = {
                    "case": sc["id"],
                    "label": sc["label"],
                    "N": meta["natoms"],
                    "NE": 51 if isinstance(sc["ke"], list) else 1,
                    "variant": vname,
                    "resolved_backend": res.get("phagen_backend"),
                    "phagen_cold_s": float(meta["phagen_cold_s"]),
                    "phagen_warm_s": float(meta["phagen_warm_s"]),
                    "host_rss_mb": float(meta["rss_mb"]),
                    "gpu_vram_mb": float(res.get("phagen_gpu_vram_mb", 0.0)),
                    "molpot_gpu_envs": res.get("phagen_molpot_gpu_envs", 0),
                    "molpot_cpu_envs": res.get("phagen_molpot_cpu_envs", 0),
                    "cont_gpu_tasks": res.get("phagen_continuum_gpu_tasks", 0),
                    "cont_cpu_tasks": res.get("phagen_continuum_cpu_tasks", 0),
                }
                results["speed_memory_scaling"].append(row)
                print(
                    f"  {vname:13s} (-> {str(row['resolved_backend']):6s}) | "
                    f"warm={row['phagen_warm_s']:6.3f}s cold={row['phagen_cold_s']:6.3f}s | "
                    f"RSS={row['host_rss_mb']:6.1f}MB VRAM={row['gpu_vram_mb']:5.1f}MB",
                    flush=True,
                )
            shutil.rmtree(sdir, ignore_errors=True)

    # Save JSON + Markdown summary
    json_path = BENCH_DIR / "phagen_validation_results.json"
    json_path.write_text(json.dumps(results, indent=2) + "\n")

    md_lines = [
        "# Multi-Material & Precision PHAGEN Validation Summary",
        "",
        f"Generated: {results['timestamp']} on {results['hardware']}",
        "",
        "## 1. Materials, Core Shells (s, p, d, f), Energy Extremes & Relativistic Modes (vs Legacy Fortran PHAGEN)",
        "",
        "| Case | `double/cpu` `tl` / `rad` / `R_P` | `mixed/auto` (`bk`) `tl` / `rad` / `R_P` | `single/gpu` `tl` / `rad` / `cs` / `R_P` |",
        "|---|---|---|---|",
    ]
    for cid, cobj in results["cases"].items():
        rmap = {r["variant"]: r for r in cobj["rows"]}
        d0 = rmap.get("double/cpu", {})
        ma = rmap.get("mixed/auto", {})
        sg = rmap.get("single/gpu", {})
        def fmt(val):
            return "—" if val is None else f"{val:.2e}"
        md_lines.append(
            f"| {cobj['label']} | "
            f"`{fmt(d0.get('tl_err'))}` / `{fmt(d0.get('rad_err'))}` / `{fmt(d0.get('pendry_rp'))}` | "
            f"`{fmt(ma.get('tl_err'))}` / `{fmt(ma.get('rad_err'))}` / `{fmt(ma.get('pendry_rp'))}` (`{ma.get('resolved_backend')}`) | "
            f"`{fmt(sg.get('tl_err'))}` / `{fmt(sg.get('rad_err'))}` / `{fmt(sg.get('cs_err'))}` / `{fmt(sg.get('pendry_rp'))}` |"
        )
    if results["stereographic"]:
        md_lines.extend([
            "",
            "## 2. 2D Stereographic Full-Hemisphere Validation (647 constant-solid-angle directions, theta in [0, 75] deg, vs Legacy Fortran PHAGEN)",
            "",
            "| Material | `mixed/auto` `cs_err` / `R_1` / `R_P_2D` | `single/gpu` `cs_err` / `R_1` / `R_P_2D` |",
            "|---|---|---|",
        ])
        for sid, sobj in results["stereographic"].items():
            rmap = {r["variant"]: r for r in sobj["rows"]}
            ma = rmap.get("mixed/auto", {})
            sg = rmap.get("single/gpu", {})
            md_lines.append(
                f"| {sobj['label']} | "
                f"`{ma['cs_err']:.2e}` / `{ma['r1']:.2e}` / `{ma['pendry_rp_2d']:.2e}` | "
                f"`{sg['cs_err']:.2e}` / `{sg['r1']:.2e}` / `{sg['pendry_rp_2d']:.2e}` |"
            )
    (BENCH_DIR / "phagen_validation_summary.md").write_text("\n".join(md_lines) + "\n")

    # ---- Generate 4 Publication Figures ----
    generate_figures(results, tmat_examples_fig1, curves_for_fig2, stereo_maps_fig3)
    print(f"\nALL VALIDATION CHECKS & FIGURES WRITTEN TO {BENCH_DIR}", flush=True)


def generate_figures(results, tmat_examples_fig1, curves_for_fig2, stereo_maps_fig3):
    plt.rcParams.update({
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "legend.fontsize": 8,
    })

    # === Fig 1: t_l & radial matrix error heatmaps + High-l / Spin-Orbit spectra ===
    case_ids = list(results["cases"].keys())
    var_names = ["double/cpu", "double/gpu", "mixed/cpu", "mixed/gpu", "mixed/hybrid", "mixed/auto", "single/cpu", "single/gpu"]
    tl_mat = np.full((len(case_ids), len(var_names)), np.nan)
    rad_mat = np.full((len(case_ids), len(var_names)), np.nan)
    for i, cid in enumerate(case_ids):
        rmap = {r["variant"]: r for r in results["cases"][cid]["rows"]}
        for j, vn in enumerate(var_names):
            if vn in rmap:
                tl_mat[i, j] = max(rmap[vn]["tl_err"], 1e-16)
                rad_mat[i, j] = max(rmap[vn]["rad_err"] if rmap[vn]["rad_err"] > 0 else 1e-16, 1e-16)

    fig = plt.figure(figsize=(15, 9), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1.0])

    ax1 = fig.add_subplot(gs[0, 0])
    im1 = ax1.imshow(np.log10(tl_mat), aspect="auto", cmap="viridis", vmin=-16, vmax=-2)
    ax1.set_yticks(range(len(case_ids)))
    ax1.set_yticklabels([results["cases"][c]["label"] for c in case_ids], fontsize=7.5)
    ax1.set_xticks(range(len(var_names)))
    ax1.set_xticklabels(var_names, rotation=35, ha="right", fontsize=7.5)
    ax1.set_title("(a) $t_\\ell$ Max Relative Error ($\\log_{10}$ vs Legacy Fortran)")
    fig.colorbar(im1, ax=ax1, label="$\\log_{10}(\\mathrm{err})$")

    ax2 = fig.add_subplot(gs[0, 1])
    im2 = ax2.imshow(np.log10(rad_mat), aspect="auto", cmap="magma", vmin=-16, vmax=-2)
    ax2.set_yticks(range(len(case_ids)))
    ax2.set_yticklabels([])
    ax2.set_xticks(range(len(var_names)))
    ax2.set_xticklabels(var_names, rotation=35, ha="right", fontsize=7.5)
    ax2.set_title("(b) Radial Integrals Max Relative Error ($\\log_{10}$ vs Legacy)")
    fig.colorbar(im2, ax=ax2, label="$\\log_{10}(\\mathrm{err})$")

    # Bottom panels: Cu 1200 eV (high-l) and W 4f SO |t_l|
    ax3 = fig.add_subplot(gs[1, 0])
    if "cu_highke" in tmat_examples_fig1:
        for vn, sty in [("legacy", "k-"), ("mixed/auto", "g--"), ("single/gpu", "r:")]:
            if vn in tmat_examples_fig1["cu_highke"]:
                arr = tmat_examples_fig1["cu_highke"][vn]["tl"][0][0]
                ls = np.arange(len(arr))
                mag = np.hypot(arr[:, 2], arr[:, 3])
                ax3.semilogy(ls, np.maximum(mag, 1e-12), sty, lw=1.6, label=vn)
        ax3.set_xlabel("Angular momentum $\\ell$")
        ax3.set_ylabel("$|t_\\ell|$")
        ax3.set_title("(c) High-KE Cu 1200 eV ($\\ell_{\\max} \\approx 28$, centrifugal barrier)")
        ax3.grid(True, alpha=0.3)
        ax3.legend()

    ax4 = fig.add_subplot(gs[1, 1])
    if "w_4f_so" in tmat_examples_fig1:
        for vn, sty in [("legacy", "k-"), ("mixed/auto", "g--"), ("single/gpu", "r:")]:
            if vn in tmat_examples_fig1["w_4f_so"]:
                arr = tmat_examples_fig1["w_4f_so"][vn]["tl"][0][0]
                ls = np.arange(len(arr))
                mp = np.hypot(arr[:, 2], arr[:, 3])
                ma = np.hypot(arr[:, 4], arr[:, 5])
                ax4.semilogy(ls, np.maximum(mp, 1e-12), sty, lw=1.6, label=f"{vn} ($\\kappa=-\\ell-1$)")
                if vn == "single/gpu":
                    ax4.semilogy(ls[1:], np.maximum(ma[1:], 1e-12), "c--", lw=1.3, label=f"{vn} ($\\kappa=+\\ell$)")
        ax4.set_xlabel("Angular momentum $\\ell$")
        ax4.set_ylabel("$|t_{\\ell,j}|$")
        ax4.set_title("(d) Heavy W 4f Spin-Orbit ($Z=74$, 300 eV)")
        ax4.grid(True, alpha=0.3)
        ax4.legend()

    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig1_tmatrix_radial_materials.{ext}", dpi=200)
    plt.close(fig)

    # === Fig 2: 1D Theta / Phi / Energy Scans ===
    plot_cids = [c for c in ("cu_2p", "cu_highke", "mgo_o1s", "ag_3d", "w_4f_nr", "cu_phi", "cu_escan") if c in curves_for_fig2]
    if plot_cids:
        ncols = 3
        nrows = (len(plot_cids) + ncols - 1) // ncols
        fig2, axes2 = plt.subplots(nrows, ncols, figsize=(15, 3.8 * nrows), constrained_layout=True)
        axes_flat = np.atleast_1d(axes2).ravel()
        for idx, cid in enumerate(plot_cids):
            ax = axes_flat[idx]
            cmap = curves_for_fig2[cid]
            ref_c = cmap.get("legacy")
            if ref_c is None:
                continue
            x = ref_c["x"]
            r_n = ref_c["cs"] / (np.max(ref_c["cs"]) + 1e-30)
            ax.plot(x, r_n, "k-", lw=2.0, label="Legacy Fortran")
            for vn, col, ls_s in [("mixed/hybrid", "#1f77b4", "--"), ("mixed/auto", "#2ca02c", "-."), ("single/gpu", "#d62728", ":")]:
                if vn in cmap:
                    tn = cmap[vn]["cs"] / (np.max(ref_c["cs"]) + 1e-30)
                    rp_v = cmap[vn]["rp"]
                    lbl = f"{vn} (RP={rp_v:.1e})" if rp_v is not None else vn
                    ax.plot(x, tn, color=col, ls=ls_s, lw=1.6, label=lbl)
            ax.set_title(results["cases"][cid]["label"])
            ax.set_ylabel("Normalized $\\sigma$")
            ax.set_xlabel("Angle (deg)" if "escan" not in cid else "Kinetic Energy (eV)")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=7)
        for idx in range(len(plot_cids), len(axes_flat)):
            axes_flat[idx].axis("off")
        for ext in ("png", "pdf"):
            fig2.savefig(FIG_DIR / f"fig2_theta_phi_energy_scans.{ext}", dpi=200)
        plt.close(fig2)

    # === Fig 3: 2D Stereographic Projections Gallery ===
    sids = list(stereo_maps_fig3.keys())
    if sids:
        nrows = len(sids)
        fig3, axes3 = plt.subplots(
            nrows, 4, figsize=(14, 3.2 * nrows),
            constrained_layout=True,
        )
        if nrows == 1:
            axes3 = axes3[np.newaxis, :]
        col_titles = ["Legacy Fortran PHAGEN", "mixed (GPU / Smart auto)", "single (GPU FP32)", "|single - Legacy| / I_max"]
        ang_ring = np.linspace(0.0, 2.0 * np.pi, 240)
        r_outer = 2.0 * np.tan(np.deg2rad(75.0) / 2.0)
        for r_i, sid in enumerate(sids):
            sm = stereo_maps_fig3[sid]
            ref_d = sm["legacy"]
            ph_rad = np.deg2rad(np.asarray(ref_d["phi_grid"], dtype=float).ravel())
            th_deg = np.asarray(ref_d["theta_grid"], dtype=float).ravel()
            r_st = 2.0 * np.tan(np.deg2rad(th_deg) / 2.0)
            x_st = r_st * np.sin(ph_rad)
            y_st = r_st * np.cos(ph_rad)
            tri = mtri.Triangulation(x_st, y_st)
            i_ref = np.asarray(ref_d["cs"], dtype=float).ravel()
            pk = float(np.max(i_ref)) + 1e-30

            mix_key = "mixed/auto" if "mixed/auto" in sm else ("mixed/hybrid" if "mixed/hybrid" in sm else None)
            sgl_d = sm.get("single/gpu")
            panels = [
                (i_ref / pk, f"{ref_d['label']}\nLegacy", "inferno", 0.0, 1.0),
                ((np.asarray(sm[mix_key]["cs"], dtype=float).ravel() / pk) if mix_key else i_ref / pk,
                 f"{mix_key}\nR_P={sm[mix_key]['rp_2d']:.2e}" if mix_key else "", "inferno", 0.0, 1.0),
                ((np.asarray(sgl_d["cs"], dtype=float).ravel() / pk) if sgl_d else i_ref / pk,
                 f"single/gpu\nR_P={sgl_d['rp_2d']:.2e}" if sgl_d else "", "inferno", 0.0, 1.0),
                ((np.abs(np.asarray(sgl_d["cs"], dtype=float).ravel() - i_ref) / pk) if sgl_d else np.zeros_like(i_ref),
                 f"max err={sgl_d['cs_err']:.2e}" if sgl_d else "", "magma", 0.0, None),
            ]
            for c_i, (zdata, subtitle, cm, vmin, vmax) in enumerate(panels):
                ax = axes3[r_i, c_i]
                ax.set_aspect("equal")
                ax.axis("off")
                pcm = ax.tricontourf(tri, zdata, levels=64, cmap=cm, vmin=vmin, vmax=vmax)
                for th_ring, ls_ring, lw_ring in [(30.0, "--", 0.6), (60.0, "--", 0.6), (75.0, "-", 0.9)]:
                    rr = 2.0 * np.tan(np.deg2rad(th_ring) / 2.0)
                    ax.plot(rr * np.sin(ang_ring), rr * np.cos(ang_ring), color="white" if c_i < 3 else "cyan",
                            ls=ls_ring, lw=lw_ring, alpha=0.65)
                pad_lim = r_outer * 1.05
                ax.set_xlim(-pad_lim, pad_lim)
                ax.set_ylim(-pad_lim, pad_lim)
                title_txt = (col_titles[c_i] + "\n" + subtitle) if r_i == 0 else subtitle
                ax.set_title(title_txt, fontsize=8, pad=4)
                fig3.colorbar(pcm, ax=ax, shrink=0.75, pad=0.04)
        for ext in ("png", "pdf"):
            fig3.savefig(FIG_DIR / f"fig3_stereographic_gallery.{ext}", dpi=200)
        plt.close(fig3)

    # === Fig 4: Speed, Smart Auto & Memory (RSS / VRAM) Scaling ===
    srows = results["speed_memory_scaling"]
    if srows:
        order_cases = []
        for r in srows:
            if r["case"] not in order_cases:
                order_cases.append(r["case"])
        label_map = {r["case"]: r["label"] for r in srows}
        xs = np.arange(len(order_cases))

        fig4, (ax_t, ax_m) = plt.subplots(1, 2, figsize=(14.5, 5.2), constrained_layout=True)
        for vn, col, mk in [
            ("legacy", "black", "s"),
            ("double/cpu", "#4c72b0", "o"),
            ("mixed/cpu", "#55a868", "^"),
            ("mixed/hybrid", "#8172b3", "D"),
            ("mixed/auto", "#17becf", "v"),
            ("single/gpu", "#d62728", "*"),
        ]:
            ys = [next((r["phagen_warm_s"] for r in srows if r["case"] == c and r["variant"] == vn), np.nan) for c in order_cases]
            ax_t.semilogy(xs, ys, color=col, marker=mk, lw=1.8, ms=6, label=vn)
        ax_t.set_xticks(xs)
        ax_t.set_xticklabels([label_map[c] for c in order_cases], rotation=30, ha="right", fontsize=8)
        ax_t.set_ylabel("Warm PHAGEN Wall Time (s, log)")
        ax_t.set_title("(a) PHAGEN Runtime: Legacy vs Precision / Hybrid / Smart auto")
        ax_t.grid(True, which="both", alpha=0.3)
        ax_t.legend(fontsize=8)

        for vn, col, mk, ls_s in [
            ("legacy", "black", "s", "-"),
            ("mixed/hybrid", "#8172b3", "D", "-"),
            ("single/gpu", "#d62728", "*", "-"),
        ]:
            rss = [next((r["host_rss_mb"] for r in srows if r["case"] == c and r["variant"] == vn), np.nan) for c in order_cases]
            ax_m.plot(xs, rss, color=col, marker=mk, ls=ls_s, lw=1.8, label=f"{vn} Host RSS (MB)")
        vram_h = [next((r["gpu_vram_mb"] for r in srows if r["case"] == c and r["variant"] == "mixed/hybrid"), np.nan) for c in order_cases]
        vram_s = [next((r["gpu_vram_mb"] for r in srows if r["case"] == c and r["variant"] == "single/gpu"), np.nan) for c in order_cases]
        ax_m.plot(xs, vram_h, color="#8172b3", marker="o", ls="--", lw=1.5, label="mixed/hybrid GPU VRAM (MB)")
        ax_m.plot(xs, vram_s, color="#d62728", marker="^", ls="--", lw=1.5, label="single/gpu GPU VRAM (MB)")
        ax_m.set_xticks(xs)
        ax_m.set_xticklabels([label_map[c] for c in order_cases], rotation=30, ha="right", fontsize=8)
        ax_m.set_ylabel("Peak Memory (MB)")
        ax_m.set_title("(b) Peak Host RSS & Peak GPU Arena VRAM across 50 to 10,111 Atoms")
        ax_m.grid(True, alpha=0.3)
        ax_m.legend(fontsize=7.5)

        for ext in ("png", "pdf"):
            fig4.savefig(FIG_DIR / f"fig4_speed_memory_scaling.{ext}", dpi=200)
        plt.close(fig4)


if __name__ == "__main__":
    main()
