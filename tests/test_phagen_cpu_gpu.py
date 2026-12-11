"""Comprehensive PHAGEN CPU + GPU verification and head-to-head benchmark suite.

Usage:
    python tests/test_phagen_cpu_gpu.py --mode parity
    python tests/test_phagen_cpu_gpu.py --mode bench
    python tests/test_phagen_cpu_gpu.py --mode all
    python tests/test_phagen_cpu_gpu.py --mode cuda0
"""
import argparse
import json
import os
import pathlib
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplcfg")

import numpy as np
from scipy.spatial import cKDTree

GPU_ROOT = pathlib.Path(__file__).resolve().parents[1]
GPU_SRC = GPU_ROOT / "code" / "src"
ENUM_CSV = GPU_ROOT / "examples" / "reference" / "enumeration.csv"
OUT_JSON = GPU_ROOT / "tests" / "phagen_bench_results.json"
PY_EXE = sys.executable

LEGACY_SINGLE_N845_S = 34.24
LEGACY_MULTI_N50_NE51_S = 23.34
RYDBERG_EV = 13.605693009


def rel_err(a, b):
    """Return (max_rel_err_vs_peak, l2_rel_err)."""
    a_arr = np.asarray(a)
    b_arr = np.asarray(b)
    if a_arr.shape != b_arr.shape:
        raise AssertionError(f"Shape mismatch: {a_arr.shape} vs {b_arr.shape}")
    if a_arr.size == 0:
        return 0.0, 0.0
    if not (np.all(np.isfinite(a_arr)) and np.all(np.isfinite(b_arr))):
        raise AssertionError("Non-finite values encountered in comparison")
    peak = float(np.max(np.abs(b_arr))) + 1e-30
    diff = np.abs(a_arr - b_arr)
    mx = float(np.max(diff)) / peak
    l2 = float(np.linalg.norm(diff) / (np.linalg.norm(b_arr) + 1e-30))
    return mx, l2


def clean_env(extra=None):
    """Build a clean subprocess environment without leaked MSSPEC_* variables."""
    env = os.environ.copy()
    env["PYTHONPATH"] = str(GPU_SRC)
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    for k in list(env):
        if k.startswith("MSSPEC_") or k == "CUDA_VISIBLE_DEVICES":
            if extra and k in extra:
                continue
            env.pop(k)
    if extra:
        for k, v in extra.items():
            if v is None:
                env.pop(k, None)
            else:
                env[k] = str(v)
    return env


def parse_fort35_tl(path):
    """Parse fort.35 / tmatrix.tl handling both 4-col (nr/sr) and 6-col (so) formats."""
    with open(path, "r") as fd:
        lines = [ln.rstrip("\n") for ln in fd]
    idx = 0
    header = [int(x) for x in lines[idx].split()]
    idx += 1
    nat, ne, itl, ipot, lmax_mode = header[:5]
    energies_ev = []
    tl_all = [[None for _ in range(ne)] for _ in range(nat)]
    lmax_all = np.zeros((nat, ne), dtype=int)
    for ie in range(ne):
        while idx < len(lines) and not lines[idx].strip():
            idx += 1
        if idx < len(lines) and "KINETIC ENERGY POINT" in lines[idx]:
            m = re.search(r":\s*([+-]?[0-9.eEdD+-]+)\s*eV", lines[idx])
            energies_ev.append(float(m.group(1)) if m else float("nan"))
            idx += 1
        lmaxs = []
        while len(lmaxs) < nat and idx < len(lines):
            toks = lines[idx].split()
            if toks and all(re.match(r"^[+-]?\d+$", t) for t in toks):
                lmaxs.extend(int(t) for t in toks)
                idx += 1
            else:
                break
        lmaxs = lmaxs[:nat]
        lmax_all[:, ie] = lmaxs
        for ia in range(nat):
            while idx < len(lines) and "ATOM" not in lines[idx]:
                idx += 1
            if idx >= len(lines):
                raise RuntimeError(f"Unexpected EOF in {path} at ie={ie}, ia={ia}")
            idx += 1  # skip ATOM header line
            nl = lmaxs[ia] + 1
            rows = []
            float_re = re.compile(r"[+-]?(?:\d+\.\d*|\.\d+)(?:[EeDd][+-]?\d+)?")
            for _ in range(nl):
                vals = [float(x.replace("D", "E").replace("d", "e")) for x in float_re.findall(lines[idx])]
                rows.append(vals)
                idx += 1
            tl_all[ia][ie] = np.asarray(rows, dtype=np.float64)
    return {
        "nat": nat,
        "ne": ne,
        "itl": itl,
        "ipot": ipot,
        "lmax_mode": lmax_mode,
        "energies_ev": np.asarray(energies_ev, dtype=np.float64),
        "lmax": lmax_all,
        "tl": tl_all,
    }


def parse_fort55_rad(path):
    """Extract all scientific floating-point RME values from fort.55 / tmatrix.rad."""
    num_re = re.compile(r"[+-]?(?:\d+\.\d*|\.\d+)[EeDd][+-]?\d+")
    vals = []
    with open(path, "r") as fd:
        for ln in fd:
            if "irregular" in ln.lower() and "==" in ln:
                continue
            for tok in num_re.findall(ln):
                vals.append(float(tok.replace("D", "E").replace("d", "e")))
    return np.asarray(vals, dtype=np.float64)


def parse_cluster_clu(path):
    """Parse cluster.clu / clus.out into (positions_rel_angs, proto_indices_1based)."""
    with open(path, "r") as fd:
        lines = [ln.rstrip("\r\n") for ln in fd if ln.strip()]
    # Line 0 is ipha (1=au, 2=angs), followed by N atom rows (fixed Fortran 3F10.4,I5 at cols 20:55)
    atom_lines = lines[1:]
    nat = len(atom_lines)
    pos = np.zeros((nat, 3), dtype=np.float64)
    proto = np.zeros(nat, dtype=int)
    for i, ln in enumerate(atom_lines):
        if (
            len(ln) >= 51
            and "." in ln[20:30]
            and "." in ln[30:40]
            and "." in ln[40:50]
        ):
            pos[i, 0] = float(ln[20:30])
            pos[i, 1] = float(ln[30:40])
            pos[i, 2] = float(ln[40:50])
            proto[i] = int(ln[50:].strip().split()[0])
        else:
            toks = ln.split()
            pos[i, 0] = float(toks[3])
            pos[i, 1] = float(toks[4])
            pos[i, 2] = float(toks[5])
            proto[i] = int(toks[6])
    return pos, proto


def compare_phagen_outputs(dir_test, dir_ref, check_rad=True, mask_legacy_so=False):
    """Compare tmatrix.tl (mapped by physical atom position), tmatrix.rad, and cluster.clu."""
    clu_t_pos, clu_t_proto = parse_cluster_clu(pathlib.Path(dir_test) / "output" / "cluster.clu")
    clu_r_pos, clu_r_proto = parse_cluster_clu(pathlib.Path(dir_ref) / "output" / "cluster.clu")
    assert clu_t_pos.shape == clu_r_pos.shape, (
        f"Cluster atom count mismatch: {clu_t_pos.shape} vs {clu_r_pos.shape}"
    )

    tree_t = cKDTree(clu_t_pos)
    dists, idx_t = tree_t.query(clu_r_pos)
    max_pos_diff = float(np.max(dists))
    assert max_pos_diff < 1e-3, f"cluster.clu position mismatch {max_pos_diff:.3e} A"

    tl_t = parse_fort35_tl(pathlib.Path(dir_test) / "output" / "tmatrix.tl")
    tl_r = parse_fort35_tl(pathlib.Path(dir_ref) / "output" / "tmatrix.tl")
    assert tl_t["ne"] == tl_r["ne"], f"ne mismatch: {tl_t['ne']} vs {tl_r['ne']}"
    assert tl_t["ipot"] == tl_r["ipot"], f"ipot mismatch: {tl_t['ipot']} vs {tl_r['ipot']}"
    assert tl_t["lmax_mode"] == tl_r["lmax_mode"], (
        f"lmax_mode mismatch: {tl_t['lmax_mode']} vs {tl_r['lmax_mode']}"
    )

    # Compare t_l mapped via physical atom coordinates (supports deduplicated prototypes!)
    p_t_mapped = clu_t_proto[idx_t]
    t_vals_test = []
    t_vals_ref = []
    k_vals_test = []
    k_vals_ref = []
    for iat in range(len(clu_r_pos)):
        pt = int(p_t_mapped[iat]) - 1
        pr = int(clu_r_proto[iat]) - 1
        for ie in range(tl_r["ne"]):
            assert tl_t["lmax"][pt, ie] == tl_r["lmax"][pr, ie], (
                f"lmax mismatch atom {iat} ie={ie}: {tl_t['lmax'][pt, ie]} vs {tl_r['lmax'][pr, ie]}"
            )
            arr_t = tl_t["tl"][pt][ie].copy()
            arr_r = tl_r["tl"][pr][ie].copy()
            if mask_legacy_so and arr_t.shape[1] >= 6 and arr_t.shape[0] > 0:
                # Legacy phagen_scf.f:15026 leaves l=0 second SO component (stmat2) uninitialized;
                # verify new backend sets it cleanly to 0.0 before masking out legacy garbage.
                assert np.all(arr_t[0, 4:6] == 0.0), (
                    f"Expected zero l=0 stmat2 in new SO output, got {arr_t[0, 4:6]}"
                )
                arr_t[0, 4:6] = 0.0
                arr_r[0, 4:6] = 0.0
            k_vals_test.append(arr_t[:, :2])
            k_vals_ref.append(arr_r[:, :2])
            t_vals_test.append(arr_t[:, 2:])
            t_vals_ref.append(arr_r[:, 2:])

    tl_err, tl_l2 = rel_err(np.concatenate(t_vals_test, axis=0), np.concatenate(t_vals_ref, axis=0))
    k_err, _ = rel_err(np.concatenate(k_vals_test, axis=0), np.concatenate(k_vals_ref, axis=0))

    rad_err = 0.0
    if check_rad:
        rad_t = parse_fort55_rad(pathlib.Path(dir_test) / "output" / "tmatrix.rad")
        rad_r = parse_fort55_rad(pathlib.Path(dir_ref) / "output" / "tmatrix.rad")
        if mask_legacy_so and rad_t.shape == (20,) and rad_r.shape == (18,):
            # Legacy phagen_scf.f:6439 leaves second SO R(l0-1) component as NaN for l0=1 (skipped by regex).
            assert rad_t[10] == 0.0 and rad_t[11] == 0.0, (
                f"Expected 0.0 at new SO dmxxa(1) slots [10:12], got {rad_t[10:12]}"
            )
            rad_t = np.delete(rad_t, [10, 11])
        assert rad_t.shape == rad_r.shape, (
            f"tmatrix.rad value count mismatch: {rad_t.shape} vs {rad_r.shape}"
        )
        rad_err, _ = rel_err(rad_t, rad_r)

    return {
        "tl_err": tl_err,
        "tl_l2": tl_l2,
        "k_err": k_err,
        "rad_err": rad_err,
        "nat_proto_test": tl_t["nat"],
        "nat_proto_ref": tl_r["nat"],
    }


WORKER_SCRIPT = r"""
import json
import os
import resource
import shutil
import sys
import time
import numpy as np
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.phagen_backend import phagen_gpu_is_built
from msspec.utils import hemispherical_cluster, get_atom_index

cfg = json.loads(sys.argv[1])
folder = cfg["folder"]
os.makedirs(os.path.join(folder, "input"), exist_ok=True)
os.makedirs(os.path.join(folder, "output"), exist_ok=True)

kind = cfg["cluster"]
if kind == "Cu":
    cl = hemispherical_cluster(
        bulk("Cu", crystalstructure="fcc", a=3.615),
        planes=cfg["planes"],
        emitter_plane=cfg["emitter_plane"],
    )
    cl.absorber = get_atom_index(cl, 0, 0, 0)
elif kind in ("Cu_disordered", "Cu_disordered_xy"):
    cl = hemispherical_cluster(
        bulk("Cu", crystalstructure="fcc", a=3.615),
        planes=cfg["planes"],
        emitter_plane=cfg["emitter_plane"],
    )
    abs_idx = get_atom_index(cl, 0, 0, 0)
    rng = np.random.default_rng(cfg.get("seed", 12345))
    disp = rng.normal(scale=cfg.get("sigma", 0.03), size=cl.positions.shape)
    if kind == "Cu_disordered_xy":
        # Keep 22 z-planes so SPEC Fortran I3 NPLAN format handles 10,111 unique (x,y) atoms cleanly
        disp[:, 2] = 0.0
    disp[abs_idx] = 0.0
    cl.positions = cl.positions + disp
    cl.absorber = abs_idx
elif kind == "MgO":
    cl = hemispherical_cluster(
        bulk("MgO", crystalstructure="rocksalt", a=4.212),
        planes=cfg.get("planes", 4),
        emitter_plane=cfg.get("emitter_plane", 2),
    )
    z0 = np.min(np.abs(cl.positions[:, 2]))
    mgs = [i for i, a in enumerate(cl) if a.symbol == "Mg" and abs(abs(a.position[2]) - z0) < 1e-3]
    best = min(mgs, key=lambda i: cl.positions[i, 0] ** 2 + cl.positions[i, 1] ** 2)
    cl.absorber = int(best)
else:
    raise ValueError(f"Unknown cluster kind: {kind}")

init_kwargs = dict(cfg.get("init_kwargs", {}))
spectro = cfg.get("spectroscopy", "PED")
alg = cfg.get("algorithm", "expansion" if spectro == "PED" else "inversion")

try:
    calc = MSSPEC(spectroscopy=spectro, algorithm=alg, folder=folder, **init_kwargs)
except Exception as exc:
    if cfg.get("expect_error"):
        print("ERR_JSON=" + json.dumps({"type": type(exc).__name__, "msg": str(exc)}))
        sys.exit(0)
    raise

if cfg.get("lmax_mode") is not None:
    calc.tmatrix_parameters.set_parameter("lmax_mode", cfg["lmax_mode"])
if cfg.get("lmaxt") is not None:
    calc.tmatrix_parameters.set_parameter("lmaxt", cfg["lmaxt"])
if cfg.get("exchange_correlation") is not None:
    calc.tmatrix_parameters.set_parameter("exchange_correlation", cfg["exchange_correlation"])
if cfg.get("relativistic_mode") is not None:
    calc.muffintin_parameters.set_parameter("relativistic_mode", cfg["relativistic_mode"])
if cfg.get("charge_relaxation") is not None:
    calc.muffintin_parameters.set_parameter("charge_relaxation", cfg["charge_relaxation"])

if spectro == "PED":
    if cfg.get("ra_cutoff") is not None:
        calc.calculation_parameters.set_parameter("RA_cutoff", cfg["ra_cutoff"])
    if cfg.get("scattering_order") is not None:
        calc.calculation_parameters.set_parameter("scattering_order", cfg["scattering_order"])
    if cfg.get("bond_cutoff") is not None:
        calc.calculation_parameters.set_parameter("bond_cutoff", cfg["bond_cutoff"])

calc.set_atoms(cl)
if cfg.get("max_tl") is not None:
    calc.tmatrix_parameters.set_parameter("max_tl", cfg["max_tl"])
if cfg.get("calctype") is not None:
    calc.phagen_parameters.set_parameter("calctype", cfg["calctype"])

action = cfg["action"]
res_data = {}
t_warm_phagen = None
t_warm_spec = None
initial_resources = None

malloc_cfg = cfg.get("malloc") or {}
try:
    if action == "theta_scan":
        th = np.asarray(cfg.get("theta", np.linspace(-70.0, 70.0, 141)), dtype=float)
        phi = float(cfg.get("phi", 0.0))
        ke = cfg.get("ke", 297.0)
        lvl = cfg.get("level", "2p")
        res = calc.get_theta_scan(theta=th, phi=phi, level=lvl, kinetic_energy=ke, malloc=malloc_cfg)
        dset = res.get_last_dset()
        res_data["cs"] = np.asarray(dset.cross_section, dtype=np.float64)
        initial_resources = dict(calc.resources)
        if cfg.get("measure_warm_phagen"):
            calc.run_phagen()
            t_warm_phagen = float(calc.resources.get("phagen_time", 0.0))
        if cfg.get("measure_warm_spec"):
            calc.run_spec(malloc=malloc_cfg)
            t_warm_spec = float(calc.resources.get("spec_time", 0.0))
    elif action == "energy_scan":
        ke = cfg["ke"]
        lvl = cfg.get("level", "2p")
        th = float(cfg.get("theta", 0.0))
        phi = float(cfg.get("phi", 0.0))
        res = calc.get_energy_scan(theta=th, phi=phi, level=lvl, kinetic_energy=ke, malloc=malloc_cfg)
        dset = res.get_last_dset()
        res_data["cs"] = np.asarray(dset.cross_section, dtype=np.float64)
        res_data["energy"] = np.asarray(dset.energy, dtype=np.float64)
    elif action == "tmatrix":
        ke = cfg["ke"]
        lvl = cfg.get("level", "2p")
        calc.scan_parameters.set_parameter("kinetic_energy", ke)
        if spectro == "PED":
            calc.spectroscopy_parameters.set_parameter("level", lvl)
        t0 = time.perf_counter()
        calc.get_tmatrix()
        t_cold = time.perf_counter() - t0
        res_data["t_tmatrix_wall"] = np.array([t_cold], dtype=np.float64)
        initial_resources = dict(calc.resources)
        if cfg.get("measure_warm_phagen"):
            t0w = time.perf_counter()
            calc.run_phagen()
            t_warm_phagen = float(calc.resources.get("phagen_time", time.perf_counter() - t0w))
    elif action == "potential":
        ke = cfg.get("ke", 297.0)
        lvl = cfg.get("level", "2p")
        calc.scan_parameters.set_parameter("kinetic_energy", ke)
        calc.spectroscopy_parameters.set_parameter("level", lvl)
        pot_res = calc.get_potential()
        dset = pot_res.get_last_dset()
        res_data["pot_r"] = np.asarray(dset.distance, dtype=np.float64)
        res_data["pot_v"] = np.asarray(dset.potential, dtype=np.float64)
        res_data["pot_idx"] = np.asarray(dset.index, dtype=np.int64)
        proto_arr = cl.get_array("proto_indices")
        abs_proto = int(proto_arr[cl.absorber])
        mask_abs = res_data["pot_idx"] == abs_proto
        res_data["abs_pot_r"] = res_data["pot_r"][mask_abs]
        res_data["abs_pot_v"] = res_data["pot_v"][mask_abs]
    elif action == "eig":
        ke = cfg["ke"]
        res = calc.get_eigen_values(kinetic_energy=ke)
        dset = res.get_last_dset()
        res_data["eig_energy"] = np.asarray(dset.energy, dtype=np.float64)
        res_data["spectral_radius"] = np.asarray(dset.spectral_radius, dtype=np.float64)
    else:
        raise ValueError(f"Unknown action: {action}")
except Exception as exc:
    if cfg.get("expect_error"):
        print("ERR_JSON=" + json.dumps({"type": type(exc).__name__, "msg": str(exc)}))
        sys.exit(0)
    raise

if cfg.get("expect_error"):
    raise AssertionError("Expected an error but action succeeded")

if initial_resources is None:
    initial_resources = dict(calc.resources)
cache_resources = None
if cfg.get("test_cache_reuse"):
    os.environ["MSSPEC_REUSE_PHAGEN"] = "1"
    calc.run_phagen()
    cache_resources = dict(calc.resources)
    res_data["cache_reused_resources"] = np.array([
        1 if calc.resources.get("phagen_cache_reused") else 0
    ])
    assert calc.resources.get("phagen_cache_reused") is True, f"Expected cache reuse, got {calc.resources}"
    assert calc.resources.get("phagen_backend") == "cache", f"Expected phagen_backend='cache', got {calc.resources}"

np.savez(cfg["out_npz"], **res_data)
rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
out_meta = {
    "natoms": len(cl),
    "phagen_gpu_is_built": bool(phagen_gpu_is_built()),
    "resources": initial_resources,
    "cache_resources": cache_resources,
    "t_warm_phagen": t_warm_phagen,
    "t_warm_spec": t_warm_spec,
    "rss_mb": rss_mb,
}
print("RESULT_JSON=" + json.dumps(out_meta, default=str))
"""


def run_worker(cfg, extra_env=None, check_expect_error=False):
    """Execute WORKER_SCRIPT in an isolated subprocess."""
    timeout_s = cfg.get("timeout_s", 300)
    try:
        proc = subprocess.run(
            [PY_EXE, "-c", WORKER_SCRIPT, json.dumps(cfg)],
            env=clean_env(extra_env),
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"Worker timed out after {timeout_s}s ({cfg.get('label', cfg['action'])})") from exc
    full_log = proc.stdout + "\n" + proc.stderr
    if proc.returncode != 0:
        raise RuntimeError(f"Worker failed ({cfg.get('label', cfg['action'])}):\n{full_log[-3000:]}")
    if check_expect_error:
        for ln in proc.stdout.splitlines():
            if ln.startswith("ERR_JSON="):
                return None, json.loads(ln[len("ERR_JSON="):]), full_log
        raise RuntimeError(f"Expected ERR_JSON missing:\n{full_log[-2000:]}")
    for ln in proc.stdout.splitlines():
        if ln.startswith("RESULT_JSON="):
            meta = json.loads(ln[len("RESULT_JSON="):])
            npz = np.load(cfg["out_npz"])
            return npz, meta, full_log
    raise RuntimeError(f"Missing RESULT_JSON ({cfg.get('label', cfg['action'])}):\n{full_log[-2500:]}")


def run_cuda0_checks():
    """Verify CUDA=0 build behavior."""
    print("\n=== CUDA=0 Verification ===", flush=True)
    enum_ref = np.loadtxt(ENUM_CSV, delimiter=",", skiprows=1, usecols=1)
    with tempfile.TemporaryDirectory(prefix="msspec_phagen_cuda0_") as tmp:
        tmp_p = pathlib.Path(tmp)
        npz_auto, meta_auto, _ = run_worker(
            {
                "label": "cuda0_auto",
                "folder": str(tmp_p / "auto"),
                "cluster": "Cu",
                "planes": 4,
                "emitter_plane": 2,
                "lmax_mode": "imposed",
                "lmaxt": 12,
                "ra_cutoff": 3,
                "scattering_order": 4,
                "action": "theta_scan",
                "out_npz": str(tmp_p / "auto.npz"),
            },
            extra_env={"MSSPEC_REUSE_PHAGEN": "0"},
        )
        assert meta_auto["phagen_gpu_is_built"] is False, "Expected phagen_gpu_is_built() == False under CUDA=0"
        assert meta_auto["resources"]["phagen_backend"] == "cpu", (
            f"Expected CPU PHAGEN fallback under CUDA=0, got {meta_auto['resources']}"
        )
        err_enum, _ = rel_err(npz_auto["cs"], enum_ref)
        assert err_enum < 1e-5, f"CUDA=0 vs enumeration.csv err={err_enum:.3e} >= 1e-5"

        _, err_gpu, _ = run_worker(
            {
                "label": "cuda0_explicit_gpu",
                "folder": str(tmp_p / "gpu"),
                "cluster": "Cu",
                "planes": 4,
                "emitter_plane": 2,
                "init_kwargs": {"backend": "gpu"},
                "action": "theta_scan",
                "expect_error": True,
                "out_npz": str(tmp_p / "gpu.npz"),
            },
            extra_env={"MSSPEC_REUSE_PHAGEN": "0"},
            check_expect_error=True,
        )
        assert err_gpu["type"] == "GPUBackendError", f"Expected GPUBackendError, got {err_gpu}"

        _, err_hyb_ph, _ = run_worker(
            {
                "label": "cuda0_explicit_hybrid_phagen",
                "folder": str(tmp_p / "hyb_ph"),
                "cluster": "Cu",
                "planes": 4,
                "emitter_plane": 2,
                "init_kwargs": {"phagen_backend": "hybrid"},
                "action": "theta_scan",
                "expect_error": True,
                "out_npz": str(tmp_p / "hyb_ph.npz"),
            },
            extra_env={"MSSPEC_REUSE_PHAGEN": "0"},
            check_expect_error=True,
        )
        assert err_hyb_ph["type"] == "GPUBackendError", (
            f"Expected GPUBackendError for phagen_backend='hybrid', got {err_hyb_ph}"
        )

        _, err_hyb_bk, _ = run_worker(
            {
                "label": "cuda0_explicit_hybrid_backend",
                "folder": str(tmp_p / "hyb_bk"),
                "cluster": "Cu",
                "planes": 4,
                "emitter_plane": 2,
                "init_kwargs": {"backend": "hybrid"},
                "action": "theta_scan",
                "expect_error": True,
                "out_npz": str(tmp_p / "hyb_bk.npz"),
            },
            extra_env={"MSSPEC_REUSE_PHAGEN": "0"},
            check_expect_error=True,
        )
        assert err_hyb_bk["type"] == "GPUBackendError", (
            f"Expected GPUBackendError for backend='hybrid', got {err_hyb_bk}"
        )

        for prec in ("double", "mixed", "single"):
            npz_p, meta_p, _ = run_worker(
                {
                    "label": f"cuda0_prec_{prec}",
                    "folder": str(tmp_p / f"prec_{prec}"),
                    "cluster": "Cu",
                    "planes": 4,
                    "emitter_plane": 2,
                    "lmax_mode": "imposed",
                    "lmaxt": 12,
                    "ra_cutoff": 3,
                    "scattering_order": 4,
                    "init_kwargs": {"backend": "cpu", "phagen_precision": prec},
                    "action": "theta_scan",
                    "out_npz": str(tmp_p / f"prec_{prec}.npz"),
                },
                extra_env={"MSSPEC_REUSE_PHAGEN": "0"},
            )
            assert meta_p["resources"]["phagen_backend"] == "cpu", meta_p["resources"]
            assert meta_p["resources"]["phagen_precision"] == prec, meta_p["resources"]
            p_err, _ = rel_err(npz_p["cs"], enum_ref)
            max_tol = 2e-2 if prec == "single" else 1e-5
            assert p_err < max_tol, f"CUDA=0 precision={prec} cs err={p_err:.3e} >= {max_tol}"

        print(
            f"[PASS] CUDA=0: phagen_gpu_is_built=False, auto->cpu err={err_enum:.2e}, "
            f"explicit gpu/hybrid->GPUBackendError, double/mixed/single CPU OK",
            flush=True,
        )


def run_parity_suite(continue_on_error=False):
    """Run exhaustive < 1e-5 parity tests (CPU fast & GPU fast vs legacy MSSPEC_PHAGEN_FAST=0)."""
    print("\n=== PHAGEN CPU & GPU Parity Suite (< 1e-5 vs legacy MSSPEC_PHAGEN_FAST=0) ===", flush=True)
    summary = []
    failures = []

    with tempfile.TemporaryDirectory(prefix="msspec_phagen_parity_") as tmp:
        tmp_p = pathlib.Path(tmp)

        # 0. Verify CUDA=1 built & CUDA_VISIBLE_DEVICES=-1 behavior
        _, err_nogpu, _ = run_worker(
            {
                "label": "novis_gpu_err",
                "folder": str(tmp_p / "novis_gpu"),
                "cluster": "Cu",
                "planes": 4,
                "emitter_plane": 2,
                "init_kwargs": {"backend": "gpu"},
                "action": "theta_scan",
                "expect_error": True,
                "out_npz": str(tmp_p / "novis_gpu.npz"),
            },
            extra_env={"CUDA_VISIBLE_DEVICES": "-1", "MSSPEC_REUSE_PHAGEN": "0"},
            check_expect_error=True,
        )
        assert err_nogpu["type"] == "GPUBackendError", f"Expected GPUBackendError, got {err_nogpu}"

        npz_fb, meta_fb, _ = run_worker(
            {
                "label": "novis_auto_fb",
                "folder": str(tmp_p / "novis_auto"),
                "cluster": "Cu",
                "planes": 4,
                "emitter_plane": 2,
                "lmax_mode": "imposed",
                "lmaxt": 12,
                "ra_cutoff": 3,
                "scattering_order": 4,
                "init_kwargs": {"backend": "auto"},
                "action": "theta_scan",
                "out_npz": str(tmp_p / "novis_auto.npz"),
            },
            extra_env={"CUDA_VISIBLE_DEVICES": "-1", "MSSPEC_REUSE_PHAGEN": "0"},
        )
        assert meta_fb["phagen_gpu_is_built"] is True
        assert meta_fb["resources"]["phagen_backend"] == "cpu", (
            f"Expected CPU fallback with CUDA_VISIBLE_DEVICES=-1, got {meta_fb['resources']}"
        )
        assert meta_fb["resources"]["backend"] == "cpu"
        enum_ref = np.loadtxt(ENUM_CSV, delimiter=",", skiprows=1, usecols=1)
        e_fb, _ = rel_err(npz_fb["cs"], enum_ref)
        assert e_fb < 1e-5, f"CUDA_VISIBLE_DEVICES=-1 auto fallback err={e_fb:.3e}"
        print(f"[PASS] CUDA_VISIBLE_DEVICES=-1: auto->CPU (err={e_fb:.2e}), gpu->GPUBackendError", flush=True)
        summary.append({"case": "cuda_visible_devices_neg1", "err": e_fb, "status": "PASS"})

        def check_triplet(
            name, base_cfg, compare_key="cs", check_rad=True, verify_proto_count=None, mask_legacy_so=False
        ):
            f_leg = tmp_p / f"{name}_leg"
            f_cpu = tmp_p / f"{name}_cpu"
            f_gpu = tmp_p / f"{name}_gpu"
            try:
                cfg_leg = dict(base_cfg, label=f"{name}_leg", folder=str(f_leg), out_npz=str(tmp_p / f"{name}_leg.npz"))
                cfg_leg["init_kwargs"] = dict(base_cfg.get("init_kwargs", {}), backend="cpu", nthreads=8)
                npz_leg, meta_leg, _ = run_worker(
                    cfg_leg, extra_env={"MSSPEC_PHAGEN_FAST": "0", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"}
                )

                cfg_cpu = dict(base_cfg, label=f"{name}_cpu", folder=str(f_cpu), out_npz=str(tmp_p / f"{name}_cpu.npz"))
                cfg_cpu["init_kwargs"] = dict(base_cfg.get("init_kwargs", {}), backend="cpu", nthreads=8)
                npz_cpu, meta_cpu, _ = run_worker(
                    cfg_cpu, extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"}
                )

                cfg_gpu = dict(base_cfg, label=f"{name}_gpu", folder=str(f_gpu), out_npz=str(tmp_p / f"{name}_gpu.npz"))
                gpu_bk = base_cfg.get("gpu_backend_kw", "gpu")
                gpu_init = dict(base_cfg.get("init_kwargs", {}), backend=gpu_bk, nthreads=8)
                if gpu_bk == "auto":
                    gpu_init.setdefault("phagen_backend", "gpu")
                cfg_gpu["init_kwargs"] = gpu_init
                npz_gpu, meta_gpu, _ = run_worker(
                    cfg_gpu, extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"}
                )

                assert meta_cpu["resources"].get("phagen_backend") == "cpu", (
                    f"{name}: expected phagen_backend='cpu', got {meta_cpu['resources']}"
                )
                assert meta_gpu["resources"].get("phagen_backend") == "gpu", (
                    f"{name}: expected phagen_backend='gpu', got {meta_gpu['resources']}"
                )
                assert meta_cpu["resources"].get("phagen_cache_reused") is False
                assert meta_gpu["resources"].get("phagen_cache_reused") is False
                assert float(meta_cpu["resources"].get("phagen_time", 0.0)) > 0.0
                assert float(meta_gpu["resources"].get("phagen_time", 0.0)) > 0.0
                assert bool(meta_cpu["resources"].get("phagen_backend_reason"))
                assert bool(meta_gpu["resources"].get("phagen_backend_reason"))

                ph_cpu = compare_phagen_outputs(
                    f_cpu, f_leg, check_rad=check_rad, mask_legacy_so=mask_legacy_so
                )
                ph_gpu = compare_phagen_outputs(
                    f_gpu, f_leg, check_rad=check_rad, mask_legacy_so=mask_legacy_so
                )
                if mask_legacy_so:
                    ph_cg = compare_phagen_outputs(f_gpu, f_cpu, check_rad=check_rad, mask_legacy_so=False)
                    assert ph_cg["tl_err"] < 1e-12 and ph_cg["rad_err"] < 1e-12, (
                        f"{name} unmasked GPU vs CPU mismatch: {ph_cg}"
                    )
                assert meta_cpu["resources"].get("phagen_prototypes") == ph_cpu["nat_proto_test"]
                assert meta_gpu["resources"].get("phagen_prototypes") == ph_gpu["nat_proto_test"]

                if verify_proto_count is not None:
                    assert ph_cpu["nat_proto_test"] == verify_proto_count, (
                        f"{name} CPU proto count {ph_cpu['nat_proto_test']} != {verify_proto_count}"
                    )
                    assert ph_gpu["nat_proto_test"] == verify_proto_count, (
                        f"{name} GPU proto count {ph_gpu['nat_proto_test']} != {verify_proto_count}"
                    )

                val_err_cpu = 0.0
                val_err_gpu = 0.0
                if compare_key is not None:
                    val_err_cpu, _ = rel_err(npz_cpu[compare_key], npz_leg[compare_key])
                    val_err_gpu, _ = rel_err(npz_gpu[compare_key], npz_leg[compare_key])

                bad = []
                if ph_cpu["tl_err"] >= 1e-5:
                    bad.append(f"CPU tl={ph_cpu['tl_err']:.3e}")
                if ph_gpu["tl_err"] >= 1e-5:
                    bad.append(f"GPU tl={ph_gpu['tl_err']:.3e}")
                if check_rad and ph_cpu["rad_err"] >= 1e-5:
                    bad.append(f"CPU rad={ph_cpu['rad_err']:.3e}")
                if check_rad and ph_gpu["rad_err"] >= 1e-5:
                    bad.append(f"GPU rad={ph_gpu['rad_err']:.3e}")
                if compare_key is not None and val_err_cpu >= 1e-5:
                    bad.append(f"CPU {compare_key}={val_err_cpu:.3e}")
                if compare_key is not None and val_err_gpu >= 1e-5:
                    bad.append(f"GPU {compare_key}={val_err_gpu:.3e}")
                if bad:
                    raise AssertionError(
                        f"{name} FAILED ({', '.join(bad)}) | proto(L/C/G)={ph_cpu['nat_proto_ref']}/{ph_cpu['nat_proto_test']}/{ph_gpu['nat_proto_test']} | "
                        f"tl(C/G)={ph_cpu['tl_err']:.2e}/{ph_gpu['tl_err']:.2e} | "
                        f"rad(C/G)={ph_cpu['rad_err']:.2e}/{ph_gpu['rad_err']:.2e} | "
                        f"spec(C/G)={val_err_cpu:.2e}/{val_err_gpu:.2e}"
                    )

                print(
                    f"[PASS] {name:30s} | proto(L/C/G)={ph_cpu['nat_proto_ref']}/{ph_cpu['nat_proto_test']}/{ph_gpu['nat_proto_test']} | "
                    f"tl(C/G)={ph_cpu['tl_err']:.2e}/{ph_gpu['tl_err']:.2e} | "
                    f"rad(C/G)={ph_cpu['rad_err']:.2e}/{ph_gpu['rad_err']:.2e} | "
                    f"spec(C/G)={val_err_cpu:.2e}/{val_err_gpu:.2e}",
                    flush=True,
                )
                summary.append({
                    "case": name,
                    "tl_err_cpu": ph_cpu["tl_err"],
                    "tl_err_gpu": ph_gpu["tl_err"],
                    "rad_err_cpu": ph_cpu["rad_err"],
                    "rad_err_gpu": ph_gpu["rad_err"],
                    "spec_err_cpu": val_err_cpu,
                    "spec_err_gpu": val_err_gpu,
                    "status": "PASS",
                })
            except Exception as exc:
                if not continue_on_error:
                    raise
                print(f"[FAIL] {name:30s} | {exc}", flush=True)
                failures.append({"case": name, "error": str(exc)})
                summary.append({"case": name, "status": "FAIL", "error": str(exc)})
            finally:
                for d in (f_leg, f_cpu, f_gpu):
                    shutil.rmtree(d, ignore_errors=True)

        def check_cpu_gpu_pair(name, base_cfg, compare_key="cs", check_rad=True):
            """Compare fast CPU 8-th vs fast GPU (< 1e-12) where legacy Fortran GAUSS hangs."""
            f_cpu = tmp_p / f"{name}_cpu"
            f_gpu = tmp_p / f"{name}_gpu"
            try:
                cfg_cpu = dict(base_cfg, label=f"{name}_cpu", folder=str(f_cpu), out_npz=str(tmp_p / f"{name}_cpu.npz"))
                cfg_cpu["init_kwargs"] = dict(base_cfg.get("init_kwargs", {}), backend="cpu", nthreads=8)
                npz_cpu, meta_cpu, _ = run_worker(
                    cfg_cpu, extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"}
                )

                cfg_gpu = dict(base_cfg, label=f"{name}_gpu", folder=str(f_gpu), out_npz=str(tmp_p / f"{name}_gpu.npz"))
                gpu_bk = base_cfg.get("gpu_backend_kw", "gpu")
                gpu_init = dict(base_cfg.get("init_kwargs", {}), backend=gpu_bk, nthreads=8)
                if gpu_bk == "auto":
                    gpu_init.setdefault("phagen_backend", "gpu")
                cfg_gpu["init_kwargs"] = gpu_init
                npz_gpu, meta_gpu, _ = run_worker(
                    cfg_gpu, extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"}
                )

                assert meta_cpu["resources"].get("phagen_backend") == "cpu"
                assert meta_gpu["resources"].get("phagen_backend") == "gpu"
                ph_gc = compare_phagen_outputs(f_gpu, f_cpu, check_rad=check_rad)
                val_err_gc = 0.0
                if compare_key is not None:
                    val_err_gc, _ = rel_err(npz_gpu[compare_key], npz_cpu[compare_key])
                assert ph_gc["tl_err"] < 1e-12, f"{name} GPU vs CPU tl={ph_gc['tl_err']:.3e}"
                if check_rad:
                    assert ph_gc["rad_err"] < 1e-12, f"{name} GPU vs CPU rad={ph_gc['rad_err']:.3e}"
                assert val_err_gc < 1e-5, f"{name} GPU vs CPU {compare_key}={val_err_gc:.3e}"
                print(
                    f"[PASS] {name:30s} | CPUvsGPU proto={ph_gc['nat_proto_test']}/{ph_gc['nat_proto_ref']} | "
                    f"tl={ph_gc['tl_err']:.2e} | rad={ph_gc['rad_err']:.2e} | spec={val_err_gc:.2e} "
                    f"(legacy FAST=0 GAUSS hangs)",
                    flush=True,
                )
                summary.append({
                    "case": name,
                    "tl_err_cpu_vs_gpu": ph_gc["tl_err"],
                    "rad_err_cpu_vs_gpu": ph_gc["rad_err"],
                    "spec_err_cpu_vs_gpu": val_err_gc,
                    "status": "PASS",
                })
            except Exception as exc:
                if not continue_on_error:
                    raise
                print(f"[FAIL] {name:30s} | {exc}", flush=True)
                failures.append({"case": name, "error": str(exc)})
                summary.append({"case": name, "status": "FAIL", "error": str(exc)})
            finally:
                for d in (f_cpu, f_gpu):
                    shutil.rmtree(d, ignore_errors=True)

        # 1. relc = 'nr', 'sr', 'so' on Cu50
        for rel_name, rel_mode in [("relc_nr", "non_relativistic"), ("relc_sr", "scalar_relativistic")]:
            check_triplet(
                f"cu50_{rel_name}",
                {
                    "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                    "lmax_mode": "imposed", "lmaxt": 12, "ra_cutoff": 3, "scattering_order": 4,
                    "relativistic_mode": rel_mode, "action": "theta_scan", "test_cache_reuse": (rel_name == "relc_nr"),
                },
            )
        check_triplet(
            "cu50_relc_so",
            {
                "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                "lmax_mode": "imposed", "lmaxt": 12,
                "relativistic_mode": "spin_orbit_resolved", "ke": 297.0, "level": "2p",
                "action": "tmatrix",
            },
            compare_key=None,
            mask_legacy_so=True,
        )

        # 2. All 5 exchange-correlation potentials on Cu50
        for xc in (
            "hedin_lundqvist_complex",
            "hedin_lundqvist_real",
            "dirac_hara_complex",
            "dirac_hara_real",
            "x_alpha_real",
        ):
            cfg_xc = {
                "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                "lmax_mode": "imposed", "lmaxt": 12, "ra_cutoff": 3, "scattering_order": 4,
                "exchange_correlation": xc, "action": "theta_scan",
            }
            if xc in ("hedin_lundqvist_real", "dirac_hara_real"):
                check_cpu_gpu_pair(f"cu50_xc_{xc}", cfg_xc)
            else:
                check_triplet(f"cu50_xc_{xc}", cfg_xc)

        # 3. All 3 lmax_mode options on Cu50 (energy scan tests max_ke & true_ke energy variation)
        check_triplet(
            "cu50_lmax_imposed",
            {
                "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                "lmax_mode": "imposed", "lmaxt": 12, "ra_cutoff": 3, "scattering_order": 4,
                "action": "theta_scan",
            },
        )
        for lm in ("max_ke", "true_ke"):
            check_triplet(
                f"cu50_lmax_{lm}",
                {
                    "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                    "lmax_mode": lm, "ra_cutoff": 3, "scattering_order": 4,
                    "ke": [68.0, 297.0, 4], "theta": 0.0, "phi": 0.0, "action": "energy_scan",
                },
            )

        # 4. charge_relaxation = True & False + get_potential() parity on Cu50
        for chrel in (True, False):
            tag = "relaxed" if chrel else "unrelaxed"
            check_triplet(
                f"cu50_charelx_{tag}_ped",
                {
                    "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                    "lmax_mode": "imposed", "lmaxt": 12, "ra_cutoff": 3, "scattering_order": 4,
                    "charge_relaxation": chrel, "action": "theta_scan",
                },
            )
            check_triplet(
                f"cu50_charelx_{tag}_pot",
                {
                    "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                    "lmax_mode": "imposed", "lmaxt": 12,
                    "charge_relaxation": chrel, "action": "potential",
                },
                compare_key="abs_pot_v",
            )

        # 5. Multi-element MgO (NO=3)
        check_triplet(
            "mgo50_no3",
            {
                "cluster": "MgO", "planes": 4, "emitter_plane": 2,
                "lmax_mode": "imposed", "lmaxt": 10, "max_tl": {"Mg": 10, "O": 8},
                "ra_cutoff": 3, "scattering_order": 4, "action": "theta_scan",
            },
        )

        # 6. Disordered Cu50 & Cu183 (0.03 A random displacements, all atoms unique!)
        check_triplet(
            "cu50_disordered_0p03A",
            {
                "cluster": "Cu_disordered", "planes": 4, "emitter_plane": 2, "sigma": 0.03,
                "lmax_mode": "imposed", "lmaxt": 12, "ra_cutoff": 3, "scattering_order": 4,
                "action": "theta_scan",
            },
            verify_proto_count=50,
        )
        check_triplet(
            "cu183_disordered_0p03A",
            {
                "cluster": "Cu_disordered", "planes": 6, "emitter_plane": 4, "sigma": 0.03,
                "lmax_mode": "imposed", "lmaxt": 12, "ra_cutoff": 3, "scattering_order": 4,
                "action": "theta_scan",
            },
            verify_proto_count=183,
        )

        # 7. Multi-energy scan Cu50 NE=51 (emin=5.0, emax=30.0, delta=0.5 Ry)
        check_triplet(
            "cu50_ne51_ry5_30",
            {
                "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                "lmax_mode": "imposed", "lmaxt": 12, "ra_cutoff": 3, "scattering_order": 4,
                "ke": [5.0 * RYDBERG_EV, 30.0 * RYDBERG_EV, 51],
                "theta": 0.0, "phi": 0.0, "action": "energy_scan",
            },
        )

        # 8. XAS (calctype='xas') and LEED (spectroscopy='EIG', calctype='led')
        check_triplet(
            "cu50_xas",
            {
                "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                "lmax_mode": "imposed", "lmaxt": 12, "calctype": "xas",
                "ke": [68.0, 297.0, 5], "level": "2p", "action": "tmatrix",
            },
            compare_key=None,
        )
        check_triplet(
            "cu50_leed_eig",
            {
                "cluster": "Cu", "planes": 4, "emitter_plane": 2,
                "spectroscopy": "EIG", "algorithm": "inversion",
                "lmax_mode": "imposed", "lmaxt": 5,
                "ke": [50.0, 150.0, 3], "action": "eig",
                "gpu_backend_kw": "auto",
            },
            compare_key="spectral_radius",
            check_rad=False,
        )

    if failures:
        print(f"\nPARITY FAILURES ({len(failures)}/{len(summary)}):", flush=True)
        for f in failures:
            print(f"  - {f['case']}: {f['error']}", flush=True)
        raise AssertionError(f"{len(failures)} parity case(s) failed")

    print(f"\nALL {len(summary)} PHAGEN PARITY CASES PASSED (< 1e-5 relative error)!", flush=True)
    return summary


def run_benchmarks():
    """Run live head-to-head PHAGEN + large-cluster end-to-head benchmarks."""
    print("\n=== Head-to-Head PHAGEN & Large-Cluster End-to-End Benchmarks ===", flush=True)
    bench_results = {
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "baselines": {
            "single_energy_n845_old_s": LEGACY_SINGLE_N845_S,
            "multi_energy_n50_ne51_old_s": LEGACY_MULTI_N50_NE51_S,
        },
        "single_energy": [],
        "multi_energy": [],
        "large_end_to_end": [],
    }

    with tempfile.TemporaryDirectory(prefix="msspec_phagen_bench_") as tmp:
        tmp_p = pathlib.Path(tmp)

        # 1. Single-energy Cu(001) N=50, 183, 424, 845
        print("\n--- Single-Energy PHAGEN Benchmarks (Cu(001), lmaxt=12, 297 eV) ---", flush=True)
        for planes, ep in [(4, 2), (6, 4), (8, 6), (10, 8)]:
            f_leg = tmp_p / f"se_p{planes}_leg"
            f_cpu = tmp_p / f"se_p{planes}_cpu"
            f_gpu = tmp_p / f"se_p{planes}_gpu"
            base = {
                "cluster": "Cu", "planes": planes, "emitter_plane": ep,
                "lmax_mode": "imposed", "lmaxt": 12, "ke": 297.0, "level": "2p",
                "action": "tmatrix", "measure_warm_phagen": True,
            }
            _, m_leg, _ = run_worker(
                dict(base, label=f"se_leg_{planes}", folder=str(f_leg),
                     init_kwargs={"backend": "cpu", "nthreads": 8},
                     measure_warm_phagen=False, out_npz=str(tmp_p / f"se_{planes}_leg.npz")),
                extra_env={"MSSPEC_PHAGEN_FAST": "0", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"},
            )
            _, m_cpu, _ = run_worker(
                dict(base, label=f"se_cpu_{planes}", folder=str(f_cpu),
                     init_kwargs={"backend": "cpu", "nthreads": 8},
                     out_npz=str(tmp_p / f"se_{planes}_cpu.npz")),
                extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"},
            )
            _, m_gpu, _ = run_worker(
                dict(base, label=f"se_gpu_{planes}", folder=str(f_gpu),
                     init_kwargs={"backend": "gpu", "nthreads": 8},
                     out_npz=str(tmp_p / f"se_{planes}_gpu.npz")),
                extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"},
            )
            ph_c = compare_phagen_outputs(f_cpu, f_leg)
            ph_g = compare_phagen_outputs(f_gpu, f_leg)
            assert ph_c["tl_err"] < 1e-5 and ph_g["tl_err"] < 1e-5
            assert ph_c["rad_err"] < 1e-5 and ph_g["rad_err"] < 1e-5

            nat = m_leg["natoms"]
            t_leg = float(m_leg["resources"]["phagen_time"])
            t_cpu_c = float(m_cpu["resources"]["phagen_time"])
            t_cpu_w = float(m_cpu["t_warm_phagen"])
            t_gpu_c = float(m_gpu["resources"]["phagen_time"])
            t_gpu_w = float(m_gpu["t_warm_phagen"])
            row = {
                "N": nat,
                "planes": planes,
                "emitter_plane": ep,
                "legacy_s": t_leg,
                "cpu_cold_s": t_cpu_c,
                "cpu_warm_s": t_cpu_w,
                "gpu_cold_s": t_gpu_c,
                "gpu_warm_s": t_gpu_w,
                "speedup_cpu_vs_legacy": t_leg / max(t_cpu_w, 1e-6),
                "speedup_gpu_warm_vs_legacy": t_leg / max(t_gpu_w, 1e-6),
                "speedup_gpu_cold_vs_legacy": t_leg / max(t_gpu_c, 1e-6),
                "speedup_gpu_warm_vs_old_n845_34p24s": (LEGACY_SINGLE_N845_S / max(t_gpu_w, 1e-6)) if nat == 845 else None,
                "tl_err_cpu": ph_c["tl_err"],
                "tl_err_gpu": ph_g["tl_err"],
                "proto_cpu": ph_c["nat_proto_test"],
                "proto_gpu": ph_g["nat_proto_test"],
            }
            bench_results["single_energy"].append(row)
            extra_base = f" (vs 34.24s={row['speedup_gpu_warm_vs_old_n845_34p24s']:.1f}x)" if nat == 845 else ""
            print(
                f"N={nat:4d} (proto={ph_g['nat_proto_test']:3d}) | Legacy={t_leg:7.3f}s | "
                f"CPU8={t_cpu_w:6.3f}s (c={t_cpu_c:6.3f}s, {row['speedup_cpu_vs_legacy']:5.1f}x) | "
                f"GPU warm={t_gpu_w:6.3f}s cold={t_gpu_c:6.3f}s ({row['speedup_gpu_warm_vs_legacy']:5.1f}x){extra_base} | "
                f"tl_err={ph_g['tl_err']:.2e}",
                flush=True,
            )
            for d in (f_leg, f_cpu, f_gpu):
                shutil.rmtree(d, ignore_errors=True)

        # 2. Multi-energy Cu(001) N=50 & N=183, NE=51 (emin=5.0, emax=30.0, delta=0.5 Ry)
        print("\n--- Multi-Energy PHAGEN Benchmarks (Cu(001), NE=51, 5..30 Ry, lmaxt=12) ---", flush=True)
        ke_51 = [5.0 * RYDBERG_EV, 30.0 * RYDBERG_EV, 51]
        for planes, ep in [(4, 2), (6, 4)]:
            f_leg = tmp_p / f"me_p{planes}_leg"
            f_cpu = tmp_p / f"me_p{planes}_cpu"
            f_gpu = tmp_p / f"me_p{planes}_gpu"
            base = {
                "cluster": "Cu", "planes": planes, "emitter_plane": ep,
                "lmax_mode": "imposed", "lmaxt": 12, "ke": ke_51, "level": "2p",
                "action": "tmatrix", "measure_warm_phagen": True,
            }
            _, m_leg, _ = run_worker(
                dict(base, label=f"me_leg_{planes}", folder=str(f_leg),
                     init_kwargs={"backend": "cpu", "nthreads": 8},
                     measure_warm_phagen=False, out_npz=str(tmp_p / f"me_{planes}_leg.npz")),
                extra_env={"MSSPEC_PHAGEN_FAST": "0", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"},
            )
            _, m_cpu, _ = run_worker(
                dict(base, label=f"me_cpu_{planes}", folder=str(f_cpu),
                     init_kwargs={"backend": "cpu", "nthreads": 8},
                     out_npz=str(tmp_p / f"me_{planes}_cpu.npz")),
                extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"},
            )
            _, m_gpu, _ = run_worker(
                dict(base, label=f"me_gpu_{planes}", folder=str(f_gpu),
                     init_kwargs={"backend": "gpu", "nthreads": 8},
                     out_npz=str(tmp_p / f"me_{planes}_gpu.npz")),
                extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"},
            )
            ph_c = compare_phagen_outputs(f_cpu, f_leg)
            ph_g = compare_phagen_outputs(f_gpu, f_leg)
            assert ph_c["tl_err"] < 1e-5 and ph_g["tl_err"] < 1e-5
            assert ph_c["rad_err"] < 1e-5 and ph_g["rad_err"] < 1e-5

            nat = m_leg["natoms"]
            t_leg = float(m_leg["resources"]["phagen_time"])
            t_cpu_c = float(m_cpu["resources"]["phagen_time"])
            t_cpu_w = float(m_cpu["t_warm_phagen"])
            t_gpu_c = float(m_gpu["resources"]["phagen_time"])
            t_gpu_w = float(m_gpu["t_warm_phagen"])
            row = {
                "N": nat,
                "NE": 51,
                "legacy_s": t_leg,
                "cpu_cold_s": t_cpu_c,
                "cpu_warm_s": t_cpu_w,
                "gpu_cold_s": t_gpu_c,
                "gpu_warm_s": t_gpu_w,
                "speedup_cpu_vs_legacy": t_leg / max(t_cpu_w, 1e-6),
                "speedup_gpu_warm_vs_legacy": t_leg / max(t_gpu_w, 1e-6),
                "speedup_gpu_warm_vs_old_n50_23p34s": (LEGACY_MULTI_N50_NE51_S / max(t_gpu_w, 1e-6)) if nat == 50 else None,
                "tl_err_cpu": ph_c["tl_err"],
                "tl_err_gpu": ph_g["tl_err"],
            }
            bench_results["multi_energy"].append(row)
            extra_base = f" (vs 23.34s={row['speedup_gpu_warm_vs_old_n50_23p34s']:.1f}x)" if nat == 50 else ""
            print(
                f"N={nat:4d} NE=51 | Legacy={t_leg:7.3f}s | "
                f"CPU8={t_cpu_w:6.3f}s (c={t_cpu_c:6.3f}s, {row['speedup_cpu_vs_legacy']:5.1f}x) | "
                f"GPU warm={t_gpu_w:6.3f}s cold={t_gpu_c:6.3f}s ({row['speedup_gpu_warm_vs_legacy']:5.1f}x){extra_base} | "
                f"tl_err={ph_g['tl_err']:.2e}",
                flush=True,
            )
            for d in (f_leg, f_cpu, f_gpu):
                shutil.rmtree(d, ignore_errors=True)

        # 3. Large-cluster end-to-end (PHAGEN + SPEC sparse factorised, bond_cutoff=10.0, max_order=6)
        #    Plus full-3D sigma=0.03A 10,111-atom PHAGEN tmatrix + (x,y) 22-plane E2E (per coordinator #53).
        print("\n--- Large-Cluster End-to-End Benchmarks (PHAGEN + SPEC sparse, R_cut=10 A, n=6) ---", flush=True)
        large_specs = [
            ("ordered_1142", "Cu", 11, 10, False, "theta_scan"),
            ("ordered_5377", "Cu", 18, 17, False, "theta_scan"),
            ("ordered_10111", "Cu", 22, 21, False, "theta_scan"),
            ("disordered_10111_3d_phagen", "Cu_disordered", 22, 21, True, "tmatrix"),
            ("disordered_10111_xy_e2e", "Cu_disordered_xy", 22, 21, True, "theta_scan"),
        ]
        for tag, ckind, planes, ep, is_dis, act in large_specs:
            f_cpu = tmp_p / f"lg_{tag}_cpu"
            f_gpu = tmp_p / f"lg_{tag}_gpu"
            is_e2e = (act == "theta_scan")
            base = {
                "cluster": ckind, "planes": planes, "emitter_plane": ep,
                "lmax_mode": "imposed", "lmaxt": 12,
                "ke": 297.0, "level": "2p",
                "action": act,
                "measure_warm_phagen": True,
                "measure_warm_spec": (is_e2e and not is_dis),
                "timeout_s": 600,
            }
            if is_e2e:
                base["ra_cutoff"] = 3
                base["scattering_order"] = 6
                base["bond_cutoff"] = 10.0
            if is_dis:
                base["sigma"] = 0.03
                base["seed"] = 12345

            npz_c, m_cpu, _ = run_worker(
                dict(base, label=f"lg_{tag}_cpu", folder=str(f_cpu),
                     init_kwargs={"backend": "cpu", "nthreads": 8},
                     measure_warm_phagen=False, measure_warm_spec=False,
                     out_npz=str(tmp_p / f"lg_{tag}_cpu.npz")),
                extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"},
            )

            gpu_bk = "auto" if (is_dis and is_e2e) else "gpu"
            lg_gpu_init = {"backend": gpu_bk, "nthreads": 8}
            if gpu_bk == "auto":
                lg_gpu_init["phagen_backend"] = "gpu"
            npz_g, m_gpu, _ = run_worker(
                dict(base, label=f"lg_{tag}_gpu", folder=str(f_gpu),
                     init_kwargs=lg_gpu_init,
                     out_npz=str(tmp_p / f"lg_{tag}_gpu.npz")),
                extra_env={"MSSPEC_PHAGEN_FAST": "1", "MSSPEC_REUSE_PHAGEN": "0", "OMP_NUM_THREADS": "8"},
            )

            ph_gc = compare_phagen_outputs(f_gpu, f_cpu, check_rad=True)
            assert m_cpu["resources"]["phagen_backend"] == "cpu"
            assert m_gpu["resources"]["phagen_backend"] == "gpu"
            if is_dis:
                assert ph_gc["nat_proto_test"] == m_gpu["natoms"] == 10111, (
                    f"Expected 10111 unique prototypes, got {ph_gc['nat_proto_test']}"
                )
            assert ph_gc["tl_err"] < 1e-5, f"{tag}: PHAGEN GPU vs CPU tl err={ph_gc['tl_err']:.3e}"
            assert ph_gc["rad_err"] < 1e-5, f"{tag}: PHAGEN GPU vs CPU rad err={ph_gc['rad_err']:.3e}"

            t_ph_c = float(m_cpu["resources"]["phagen_time"])
            t_ph_g_cold = float(m_gpu["resources"]["phagen_time"])
            t_ph_g_warm = float(m_gpu["t_warm_phagen"])
            if is_e2e:
                cs_err, cs_l2 = rel_err(npz_g["cs"], npz_c["cs"])
                assert cs_err < 1e-5, f"{tag}: End-to-end GPU vs CPU cs err={cs_err:.3e}"
                t_sp_c = float(m_cpu["resources"]["spec_time"])
                t_sp_g_cold = float(m_gpu["resources"]["spec_time"])
                t_sp_g_warm = float(m_gpu["t_warm_spec"]) if m_gpu["t_warm_spec"] is not None else t_sp_g_cold
                cpu_tot = t_ph_c + t_sp_c
                gpu_tot_c = t_ph_g_cold + t_sp_g_cold
                gpu_tot_w = t_ph_g_warm + t_sp_g_warm
                spec_bk = m_gpu["resources"].get("backend")
            else:
                cs_err, cs_l2 = None, None
                t_sp_c = t_sp_g_cold = t_sp_g_warm = None
                cpu_tot = t_ph_c
                gpu_tot_c = t_ph_g_cold
                gpu_tot_w = t_ph_g_warm
                spec_bk = None

            row = {
                "case": tag,
                "action": act,
                "N": m_gpu["natoms"],
                "disordered": is_dis,
                "prototypes_cpu": ph_gc["nat_proto_ref"],
                "prototypes_gpu": ph_gc["nat_proto_test"],
                "phagen_backend_gpu_run": m_gpu["resources"]["phagen_backend"],
                "spec_backend_gpu_run": spec_bk,
                "cpu_phagen_s": t_ph_c,
                "cpu_spec_s": t_sp_c,
                "cpu_total_s": cpu_tot,
                "cpu_rss_mb": m_cpu["rss_mb"],
                "gpu_phagen_cold_s": t_ph_g_cold,
                "gpu_phagen_warm_s": t_ph_g_warm,
                "gpu_spec_cold_s": t_sp_g_cold,
                "gpu_spec_warm_s": t_sp_g_warm,
                "gpu_total_cold_s": gpu_tot_c,
                "gpu_total_warm_s": gpu_tot_w,
                "gpu_rss_mb": m_gpu["rss_mb"],
                "tl_gpu_vs_cpu": ph_gc["tl_err"],
                "rad_gpu_vs_cpu": ph_gc["rad_err"],
                "cs_gpu_vs_cpu_max": cs_err,
                "cs_gpu_vs_cpu_l2": cs_l2,
            }
            bench_results["large_end_to_end"].append(row)
            if is_e2e:
                print(
                    f"{tag:26s} | N={row['N']:5d} proto={row['prototypes_gpu']:5d} | "
                    f"CPU8(ph={t_ph_c:5.2f}s sp={t_sp_c:5.2f}s tot={cpu_tot:6.2f}s RSS={row['cpu_rss_mb']:5.0f}MB) | "
                    f"GPU(ph_w={t_ph_g_warm:5.2f}s sp_w={t_sp_g_warm:5.2f}s tot_c={gpu_tot_c:5.2f}s tot_w={gpu_tot_w:5.2f}s "
                    f"bk={row['phagen_backend_gpu_run']}/{spec_bk}) | "
                    f"tl={ph_gc['tl_err']:.2e} cs={cs_err:.2e}",
                    flush=True,
                )
            else:
                print(
                    f"{tag:26s} | N={row['N']:5d} proto={row['prototypes_gpu']:5d} | "
                    f"CPU8(ph={t_ph_c:5.2f}s RSS={row['cpu_rss_mb']:5.0f}MB) | "
                    f"GPU(ph_c={t_ph_g_cold:5.2f}s ph_w={t_ph_g_warm:5.2f}s RSS={row['gpu_rss_mb']:5.0f}MB bk={row['phagen_backend_gpu_run']}) | "
                    f"tl={ph_gc['tl_err']:.2e} rad={ph_gc['rad_err']:.2e}",
                    flush=True,
                )
            shutil.rmtree(f_cpu, ignore_errors=True)
            shutil.rmtree(f_gpu, ignore_errors=True)

    with open(OUT_JSON, "w") as fd:
        json.dump(bench_results, fd, indent=2)
    print(f"\nSaved PHAGEN benchmark results to {OUT_JSON}", flush=True)
    return bench_results


def main():
    parser = argparse.ArgumentParser(description="PHAGEN CPU+GPU parity & benchmark suite")
    parser.add_argument(
        "--mode",
        choices=("all", "parity", "bench", "cuda0"),
        default="all",
        help="Which suite stage to execute.",
    )
    parser.add_argument(
        "--continue-on-error",
        action="store_true",
        help="Run all parity cases and report all failures before raising.",
    )
    args = parser.parse_args()

    if args.mode == "cuda0":
        run_cuda0_checks()
        return

    if args.mode in ("all", "parity"):
        run_parity_suite(continue_on_error=args.continue_on_error)
    if args.mode in ("all", "bench"):
        run_benchmarks()


if __name__ == "__main__":
    main()
