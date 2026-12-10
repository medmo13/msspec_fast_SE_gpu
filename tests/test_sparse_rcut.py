"""Comprehensive sparse neighbor-graph cutoff (MSSPEC_EDGEDP_RCUT) test & benchmark suite.

Part A: Exact dense-limit (RCUT=100 A) & edge-case parity against Paper 1 dense FACT (< 1e-5).
Part B: Physical R_cut convergence sweep on Cu(001) N=581 (n=6, RA=3, 141 polar angles).
Part C: Live 1K (1,142), 5K (5,377), and 10K (10,111) Cu(001) CPU-sparse + GPU-sparse benchmarks.

Saves structured results to tests/sparse_rcut_results.json.
"""
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import time

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mplcfg")

import numpy as np

GPU_ROOT = pathlib.Path(__file__).resolve().parents[1]
FACT_ROOT = GPU_ROOT.parent / "msspec_fast_SE_fact"
GPU_SRC = GPU_ROOT / "code" / "src"
FACT_SRC = FACT_ROOT / "code" / "src"
OUT_JSON = GPU_ROOT / "tests" / "sparse_rcut_results.json"
PY_EXE = sys.executable

MSSPEC_WORKER_SCRIPT = r"""
import json
import os
import resource
import sys
import time
import numpy as np
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index

spec = json.loads(sys.argv[1])
folder = spec["folder"]

calc = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=folder)
calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
calc.tmatrix_parameters.set_parameter("lmaxt", spec["lmaxt"])
calc.calculation_parameters.set_parameter("RA_cutoff", spec["ra_cutoff"])
calc.calculation_parameters.set_parameter("scattering_order", spec["order"])

kind = spec["cluster"]
if kind == "Cu":
    cl = hemispherical_cluster(
        bulk("Cu", crystalstructure="fcc", a=3.615),
        planes=spec["planes"],
        emitter_plane=spec["emitter_plane"],
    )
    cl.absorber = get_atom_index(cl, 0, 0, 0)
elif kind == "Cu50_disordered":
    cl = hemispherical_cluster(
        bulk("Cu", crystalstructure="fcc", a=3.615), planes=4, emitter_plane=2
    )
    abs_idx = get_atom_index(cl, 0, 0, 0)
    rng = np.random.default_rng(42)
    disp = rng.normal(scale=0.05, size=cl.positions.shape)
    disp[abs_idx] = 0.0
    cl.positions = cl.positions + disp
    cl.absorber = abs_idx
elif kind == "MgO":
    cl = hemispherical_cluster(
        bulk("MgO", crystalstructure="rocksalt", a=4.212), planes=4, emitter_plane=2
    )
    z0 = np.min(np.abs(cl.positions[:, 2]))
    mgs = [
        i for i, a in enumerate(cl)
        if a.symbol == "Mg" and abs(abs(a.position[2]) - z0) < 1e-3
    ]
    best = min(mgs, key=lambda i: cl.positions[i, 0] ** 2 + cl.positions[i, 1] ** 2)
    cl.absorber = int(best)
else:
    raise ValueError(kind)

calc.set_atoms(cl)
if spec.get("max_tl"):
    calc.tmatrix_parameters.set_parameter("max_tl", spec["max_tl"])

scan = spec["scan"]
ke = float(spec.get("ke", 297.0))
lvl = spec.get("level", "2p")
if scan == "theta":
    th = np.asarray(spec["theta"], dtype=float)
    phi = float(spec.get("phi", 0.0))
    res = calc.get_theta_scan(theta=th, phi=phi, level=lvl, kinetic_energy=ke)
elif scan == "theta_phi":
    th = np.asarray(spec["theta"], dtype=float)
    ph = np.asarray(spec["phi"], dtype=float)
    res = calc.get_theta_phi_scan(theta=th, phi=ph, level=lvl, kinetic_energy=ke)
else:
    raise ValueError(scan)

dset = res.get_last_dset()
cs = np.asarray(dset.cross_section, dtype=float).copy()
np.save(spec["out_npy"], cs)

t_cold = float(calc.resources.get("spec_time", 0.0))
t_warm = t_cold
if spec.get("measure_warm", False):
    calc.run_spec()
    t_warm = float(calc.resources.get("spec_time", 0.0))

rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
print(
    "WORKER_JSON="
    + json.dumps(
        {
            "natoms": len(cl),
            "npts": int(len(cs)),
            "t_spec_cold": t_cold,
            "t_spec_warm": t_warm,
            "rss_mb": rss_mb,
        }
    )
)
"""

PREP_2TYPE_SCRIPT = r"""
import json
import pathlib
import shutil
import sys
import numpy as np
from ase import Atoms
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index

cfg = json.loads(sys.argv[1])
out_dir = pathlib.Path(cfg["out_dir"])
out_dir.mkdir(parents=True, exist_ok=True)

# 1. Realistic Cu(001) muffin-tin t-matrices & radial matrix elements from N=183
cl183 = hemispherical_cluster(
    bulk("Cu", crystalstructure="fcc", a=3.615), planes=6, emitter_plane=4
)
cl183.absorber = get_atom_index(cl183, 0, 0, 0)
c183 = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(out_dir / "c183"))
c183.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
c183.tmatrix_parameters.set_parameter("lmaxt", 12)
c183.calculation_parameters.set_parameter("RA_cutoff", 3)
c183.calculation_parameters.set_parameter("scattering_order", 6)
c183.scan_parameters.set_parameter("kinetic_energy", 297.0)
c183.spectroscopy_parameters.set_parameter("level", "2p")
c183.set_atoms(cl183)
c183.get_tmatrix()

# Pick emitter (proto index 1 -> tl[0]) and nearest interior neighbor (bulk-like)
pos183 = cl183.positions - cl183.positions[cl183.absorber]
dists = np.linalg.norm(pos183, axis=1)
cands = [i for i in range(len(cl183)) if i != cl183.absorber and abs(dists[i] - 2.5562) < 0.1]
bulk_idx = min(cands, key=lambda i: pos183[i, 2]) if cands else int(np.argsort(dists)[1])
proto_arr = cl183.get_array("proto_indices")
emit_proto = int(proto_arr[cl183.absorber]) - 1
bulk_proto = int(proto_arr[bulk_idx]) - 1

tl_emit = c183.phagenio.tl[emit_proto]
tl_bulk = c183.phagenio.tl[bulk_proto]
c183.phagenio.nat = 2
c183.phagenio.tl = [tl_emit, tl_bulk]
c183.phagenio.write_tl_file(str(out_dir / "tmatrix_2type.tl"))
shutil.copy(out_dir / "c183/output/tmatrix.rad", out_dir / "tmatrix_2type.rad")

# 2. Generate valid NAT=2 spec.dat & kdirs.dat from a 2-atom Cu cluster
cl2 = Atoms("Cu2", positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 2.55619]])
cl2.absorber = 0
c2 = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(out_dir / "c2"))
c2.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
c2.tmatrix_parameters.set_parameter("lmaxt", 12)
c2.calculation_parameters.set_parameter("RA_cutoff", 3)
c2.calculation_parameters.set_parameter("scattering_order", 6)
c2.set_atoms(cl2)
th = np.linspace(-70.0, 70.0, 141)
c2.get_theta_scan(theta=th, phi=0.0, level="2p", kinetic_energy=297.0)
shutil.copy(out_dir / "c2/input/spec.dat", out_dir / "spec_2type.dat")
shutil.copy(out_dir / "c2/input/kdirs.dat", out_dir / "kdirs_2type.dat")

print(
    "PREP2_JSON="
    + json.dumps(
        {
            "cu183_natoms": len(cl183),
            "emit_proto": emit_proto + 1,
            "bulk_proto": bulk_proto + 1,
            "bulk_dist_A": float(dists[bulk_idx]),
        }
    )
)
"""

DIRECT_2TYPE_WORKER = r"""
import json
import os
import pathlib
import resource
import sys
import time
import numpy as np
from msspec.spec.fortran import _phd_se_noso_nosp_nosym

cfg = json.loads(sys.argv[1])
work_dir = pathlib.Path(cfg["work_dir"])
N = int(cfg["natoms"])
out_npy = pathlib.Path(cfg["out_npy"])
measure_warm = bool(cfg.get("measure_warm", False))

os.chdir(work_dir / "output")

def run_once():
    t0 = time.perf_counter()
    _phd_se_noso_nosp_nosym.run(
        2,          # NATP_M
        N,          # NATCLU_M
        N - 1,      # NAT_EQ_M
        1,          # N_CL_L_M
        1,          # NE_M
        13,         # NL_M (lmax=12 -> 13)
        2,          # LI_M (2p -> li=1 -> 2)
        1,          # NEMET_M
        3,          # NO_ST_M (RA=3)
        10,         # NDIF_M (>=6)
        2,          # NSO_M
        1,          # NTEMP_M
        3,          # NODES_EX_M
        1,          # NSPIN_M
        2000,       # NTH_M
        8000,       # NPH_M
        100000,     # NDIM_M
        11,         # N_TILT_M
        250,        # N_ORD_M
        100000,     # NPATH_M
        10,         # NGR_M
    )
    return time.perf_counter() - t0

t_cold = run_once()
data = np.loadtxt(str(work_dir / "output/results.dat"), skiprows=27, unpack=True)
if data.ndim == 1:
    data = data.reshape((2, -1))
rows = data[0] == -1
cs = np.asarray(data[5, rows], dtype=float).copy()
np.save(out_npy, cs)

t_warm = t_cold
if measure_warm:
    t_warm = run_once()

rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
print(
    "DIRECT_JSON="
    + json.dumps(
        {
            "natoms": N,
            "npts": int(len(cs)),
            "t_spec_cold": t_cold,
            "t_spec_warm": t_warm,
            "rss_mb": rss_mb,
            "cs_min": float(np.min(cs)),
            "cs_max": float(np.max(cs)),
            "all_finite": bool(np.all(np.isfinite(cs))),
        }
    )
)
"""


def rel_err(a, b):
    peak = float(np.max(np.abs(b))) + 1e-30
    mx = float(np.max(np.abs(a - b)))
    l2 = float(np.linalg.norm(a - b) / (np.linalg.norm(b) + 1e-30))
    return mx / peak, l2


def load_oamp(path):
    rows = []
    with open(path, "r") as f:
        for ln in f:
            if not ln.strip() or ln.startswith("#"):
                continue
            parts = ln.split()
            vals = [float(x) for x in parts[12:]]
            cplx = [vals[2 * k] + 1j * vals[2 * k + 1] for k in range(len(vals) // 2)]
            rows.append(cplx)
    return np.asarray(rows, dtype=np.complex128)


def parse_logs(log):
    timings = re.findall(
        r"EDGEDP: seconds geom,bond factors,S1,recur\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)",
        log,
    )
    stages = [
        {"t_geom": float(g), "t_bond": float(b), "t_s1": float(s1), "t_recur": float(r)}
        for g, b, s1, r in timings
    ]
    sp_hdrs = re.findall(
        r"EDGEDP:\s+SPARSE\s+RCUT=\s*([0-9.]+)\s+NO=\s*(\d+)\s+NLAM=\s*(\d+)\s+K=\s*(\d+)\s+edges\s+(\d+)\s+distinct bonds in/out\s+(\d+)\s+(\d+)\s+bond factors\s+(\S+)",
        log,
    )
    sparse_info = None
    if sp_hdrs:
        rc, no_, nlam_, k_, ne_, nui_, nuo_, bmode_ = sp_hdrs[-1]
        sparse_info = {
            "rcut": float(rc),
            "no": int(no_),
            "nlam": int(nlam_),
            "k": int(k_),
            "n_edges": int(ne_),
            "nui": int(nui_),
            "nuo": int(nuo_),
            "bond_mode": bmode_,
        }
    gpu_lines = re.findall(
        r"EDGEDP GPU:\s*(.+?)\s*\(([0-9.]+)\s+MB VRAM of\s+([0-9.]+)\s+MB free,\s*(.+?),\s*gpu_bonds\s+([0-9.]+)\s+ms\)",
        log,
    )
    gpu_info = None
    if gpu_lines:
        dev, vram_mb, free_mb, modes_str, gb_ms = gpu_lines[-1]
        gpu_info = {
            "device": dev.strip(),
            "vram_mb": float(vram_mb),
            "free_mb": float(free_mb),
            "modes": modes_str.strip(),
            "low_vram_2buf": "2-buf low-VRAM" in modes_str,
            "is_sparse_tag": "[sparse]" in modes_str,
            "gpu_bonds_ms": float(gb_ms),
        }
    return {
        "is_gpu_sparse": "EDGEDP: ON (factorised) [GPU sparse]" in log,
        "is_cpu_sparse": "EDGEDP: ON (factorised) [CPU sparse]" in log,
        "is_zero_edges": "edges 0" in log,
        "fell_back_cpu": "falling back to CPU" in log,
        "stages": stages,
        "stage_cold": stages[0] if stages else {},
        "stage_warm": stages[-1] if stages else {},
        "sparse_info": sparse_info,
        "gpu_info": gpu_info,
    }


def run_msspec_worker(pythonpath, spec, extra_env=None):
    env = os.environ.copy()
    env["PYTHONPATH"] = str(pythonpath)
    env["OMP_NUM_THREADS"] = "8"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    env["MSSPEC_EDGEDP"] = "1"
    env["MSSPEC_EDGEDP_FACT"] = "1"
    for k in (
        "MSSPEC_EDGEDP_GPU",
        "MSSPEC_EDGEDP_GPU_MAXGB",
        "MSSPEC_EDGEDP_ORDER_AMP",
        "MSSPEC_EDGEDP_RCUT",
        "MSSPEC_EDGEDP_STREAM",
        "MSSPEC_REUSE_PHAGEN",
    ):
        env.pop(k, None)
    if extra_env:
        env.update(extra_env)

    proc = subprocess.run(
        [PY_EXE, "-c", MSSPEC_WORKER_SCRIPT, json.dumps(spec)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    full_log = proc.stdout + "\n" + proc.stderr
    if proc.returncode != 0:
        raise RuntimeError(
            f"Worker failed ({spec['label']} rc={proc.returncode}):\n{full_log[-3000:]}"
        )
    m = re.search(r"WORKER_JSON=(\{.*\})", full_log)
    if not m:
        raise RuntimeError(f"Missing WORKER_JSON ({spec['label']}):\n{full_log[-2000:]}")
    info = json.loads(m.group(1))
    info.update(parse_logs(full_log))
    cs = np.load(spec["out_npy"])
    return cs, info, full_log


def build_hemisphere_cluster(planes, emitter_plane):
    if str(GPU_SRC) not in sys.path:
        sys.path.insert(0, str(GPU_SRC))
    from ase.build import bulk
    from msspec.utils import hemispherical_cluster, get_atom_index

    cl = hemispherical_cluster(
        bulk("Cu", crystalstructure="fcc", a=3.615),
        planes=planes,
        emitter_plane=emitter_plane,
    )
    cl.absorber = get_atom_index(cl, 0, 0, 0)
    return cl


def setup_2type_cluster_dir(cl, work_dir, tpl_dir):
    work_dir = pathlib.Path(work_dir)
    if work_dir.exists():
        shutil.rmtree(work_dir)
    (work_dir / "input").mkdir(parents=True)
    (work_dir / "output").mkdir(parents=True)
    shutil.copy(tpl_dir / "spec_2type.dat", work_dir / "input/spec.dat")
    shutil.copy(tpl_dir / "kdirs_2type.dat", work_dir / "input/kdirs.dat")
    shutil.copy(tpl_dir / "tmatrix_2type.tl", work_dir / "output/tmatrix.tl")
    shutil.copy(tpl_dir / "tmatrix_2type.rad", work_dir / "output/tmatrix.rad")

    pos = cl.positions - cl.positions[cl.absorber]
    sp11 = " " * 11
    sp5 = " " * 5
    lines = [" " * 30 + "2\n"]
    x0, y0, z0 = pos[cl.absorber]
    lines.append(f"{sp11}Cu{sp5}29{x0:10.4f}{y0:10.4f}{z0:10.4f}{1:5d}\n")
    for idx in range(len(cl)):
        if idx == cl.absorber:
            continue
        x, y, z = pos[idx]
        lines.append(f"{sp11}Cu{sp5}29{x:10.4f}{y:10.4f}{z:10.4f}{2:5d}\n")
    with open(work_dir / "output/cluster.clu", "w") as f:
        f.writelines(lines)


def run_direct_2type(work_dir, natoms, out_npy, rcut, gpu_flag, measure_warm=False, extra_env=None):
    env = os.environ.copy()
    env["PYTHONPATH"] = str(GPU_SRC)
    env["OMP_NUM_THREADS"] = "8"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MPLCONFIGDIR"] = "/tmp/mplcfg"
    env["MSSPEC_EDGEDP"] = "1"
    env["MSSPEC_EDGEDP_FACT"] = "1"
    env["MSSPEC_EDGEDP_RCUT"] = f"{rcut:.4f}"
    env["MSSPEC_EDGEDP_GPU"] = "1" if gpu_flag else "0"
    for k in ("MSSPEC_EDGEDP_GPU_MAXGB", "MSSPEC_EDGEDP_ORDER_AMP", "MSSPEC_EDGEDP_STREAM"):
        env.pop(k, None)
    if extra_env:
        env.update(extra_env)

    cfg = {
        "work_dir": str(work_dir),
        "natoms": int(natoms),
        "out_npy": str(out_npy),
        "measure_warm": bool(measure_warm),
    }
    proc = subprocess.run(
        [PY_EXE, "-c", DIRECT_2TYPE_WORKER, json.dumps(cfg)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    full_log = proc.stdout + "\n" + proc.stderr
    if proc.returncode != 0:
        raise RuntimeError(
            f"Direct 2-type failed (N={natoms}, Rcut={rcut}, gpu={gpu_flag}, rc={proc.returncode}):\n"
            f"{full_log[-3000:]}"
        )
    m = re.search(r"DIRECT_JSON=(\{.*\})", full_log)
    if not m:
        raise RuntimeError(f"Missing DIRECT_JSON (N={natoms}, Rcut={rcut}):\n{full_log[-2000:]}")
    info = json.loads(m.group(1))
    info.update(parse_logs(full_log))
    cs = np.load(out_npy)
    return cs, info, full_log


def main():
    assert FACT_SRC.exists(), f"Missing FACT_SRC at {FACT_SRC}"
    assert GPU_SRC.exists(), f"Missing GPU_SRC at {GPU_SRC}"

    results = {
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "part_a_parity": [],
        "part_b_convergence_cu581": {},
        "part_c_large_clusters": [],
    }

    with tempfile.TemporaryDirectory(prefix="msspec_sparse_rcut_") as tmp:
        tmp_p = pathlib.Path(tmp)

        print("================================================================", flush=True)
        print("PART A: Exact Dense-Limit (RCUT=100 A) & Edge-Case Parity Suite", flush=True)
        print("================================================================", flush=True)

        phagen_cache = {}

        def get_fact_ref(cache_key, name, base_spec, ref_env=None):
            f_ref = tmp_p / f"ref_{name}"
            if cache_key in phagen_cache:
                shutil.copytree(phagen_cache[cache_key], f_ref)
                r_env = {"MSSPEC_REUSE_PHAGEN": "1"}
                if ref_env:
                    r_env.update(ref_env)
            else:
                r_env = dict(ref_env or {})
            s_ref = dict(base_spec, folder=str(f_ref), out_npy=str(tmp_p / f"{name}_ref.npy"), label=f"{name}_ref")
            cs_ref, info_ref, log_ref = run_msspec_worker(FACT_SRC, s_ref, extra_env=r_env)
            if cache_key not in phagen_cache:
                phagen_cache[cache_key] = f_ref
            return cs_ref, info_ref, log_ref, f_ref

        def run_sparse_pair(
            name,
            cache_key,
            base_spec,
            rcut=100.0,
            ref_spec=None,
            ref_env=None,
            gpu_env=None,
            cpu_env=None,
            expect_gpu_log=None,
            expect_cpu_log=None,
            extra_check=None,
        ):
            cs_ref, info_ref, log_ref, f_ref = get_fact_ref(
                cache_key, name, ref_spec if ref_spec is not None else base_spec, ref_env=ref_env
            )

            f_gpu = tmp_p / f"gpu_{name}"
            shutil.copytree(f_ref, f_gpu)
            g_env = {
                "MSSPEC_REUSE_PHAGEN": "1",
                "MSSPEC_EDGEDP_GPU": "1",
                "MSSPEC_EDGEDP_RCUT": f"{rcut:.4f}",
            }
            if gpu_env:
                g_env.update(gpu_env)
            s_gpu = dict(base_spec, folder=str(f_gpu), out_npy=str(tmp_p / f"{name}_gpu.npy"), label=f"{name}_gpu")
            cs_gpu, info_gpu, log_gpu = run_msspec_worker(GPU_SRC, s_gpu, extra_env=g_env)

            f_cpu = tmp_p / f"cpu_{name}"
            shutil.copytree(f_ref, f_cpu)
            c_env = {
                "MSSPEC_REUSE_PHAGEN": "1",
                "MSSPEC_EDGEDP_GPU": "0",
                "MSSPEC_EDGEDP_RCUT": f"{rcut:.4f}",
            }
            if cpu_env:
                c_env.update(cpu_env)
            s_cpu = dict(base_spec, folder=str(f_cpu), out_npy=str(tmp_p / f"{name}_cpu.npy"), label=f"{name}_cpu")
            cs_cpu, info_cpu, log_cpu = run_msspec_worker(GPU_SRC, s_cpu, extra_env=c_env)

            assert cs_gpu.shape == cs_ref.shape == cs_cpu.shape, (
                f"{name}: shape mismatch {cs_gpu.shape} vs {cs_ref.shape} vs {cs_cpu.shape}"
            )
            e_gpu_ref, l2_gpu_ref = rel_err(cs_gpu, cs_ref)
            e_cpu_ref, l2_cpu_ref = rel_err(cs_cpu, cs_ref)
            e_gpu_cpu, l2_gpu_cpu = rel_err(cs_gpu, cs_cpu)

            for tok in (expect_gpu_log or []):
                assert tok in log_gpu, f"{name}: missing {tok!r} in GPU log:\n" + "\n".join(
                    l for l in log_gpu.splitlines() if "EDGEDP" in l
                )
            for tok in (expect_cpu_log or []):
                assert tok in log_cpu, f"{name}: missing {tok!r} in CPU log:\n" + "\n".join(
                    l for l in log_cpu.splitlines() if "EDGEDP" in l
                )

            assert e_gpu_ref < 1e-5, f"{name}: sparse GPU vs FACT {e_gpu_ref:.3e} >= 1e-5"
            assert e_cpu_ref < 1e-5, f"{name}: sparse CPU vs FACT {e_cpu_ref:.3e} >= 1e-5"
            assert e_gpu_cpu < 1e-5, f"{name}: sparse GPU vs CPU {e_gpu_cpu:.3e} >= 1e-5"
            if extra_check:
                extra_check(log_gpu, log_cpu, log_ref)

            rec = {
                "case": name,
                "natoms": info_gpu["natoms"],
                "npts": info_gpu["npts"],
                "rcut": rcut,
                "gpu_vs_fact_max": e_gpu_ref,
                "gpu_vs_fact_l2": l2_gpu_ref,
                "cpu_vs_fact_max": e_cpu_ref,
                "cpu_vs_fact_l2": l2_cpu_ref,
                "gpu_vs_cpu_max": e_gpu_cpu,
                "gpu_info": info_gpu["gpu_info"],
                "sparse_info": info_gpu["sparse_info"],
                "status": "PASS",
            }
            results["part_a_parity"].append(rec)
            print(
                f"[PASS] {name:30s} | N={info_gpu['natoms']:4d} npts={info_gpu['npts']:4d} | "
                f"GPU-FACT={e_gpu_ref:.2e} CPU-FACT={e_cpu_ref:.2e} GPU-CPU={e_gpu_cpu:.2e}",
                flush=True,
            )
            shutil.rmtree(f_gpu, ignore_errors=True)
            shutil.rmtree(f_cpu, ignore_errors=True)
            return cs_ref, info_gpu, info_cpu

        th141 = np.linspace(-70.0, 70.0, 141).tolist()
        th71 = np.linspace(0.0, 70.0, 71).tolist()

        # 1. Cu50 RCUT=100, RA=3, n=6
        run_sparse_pair(
            "cu50_rcut100_ra3",
            "cu50",
            {"cluster": "Cu", "planes": 4, "emitter_plane": 2, "lmaxt": 12, "ra_cutoff": 3, "order": 6,
             "scan": "theta", "theta": th141, "phi": 0.0},
            rcut=100.0,
            expect_gpu_log=["EDGEDP: ON (factorised) [GPU sparse]"],
            expect_cpu_log=["EDGEDP: ON (factorised) [CPU sparse]"],
        )

        # 2. Cu50 RCUT=100, RA=1 (PF_NO=1, NLAM=3), n=6
        run_sparse_pair(
            "cu50_rcut100_ra1",
            "cu50",
            {"cluster": "Cu", "planes": 4, "emitter_plane": 2, "lmaxt": 12, "ra_cutoff": 1, "order": 6,
             "scan": "theta", "theta": th141, "phi": 0.0},
            rcut=100.0,
            expect_gpu_log=["EDGEDP: ON (factorised) [GPU sparse]"],
            expect_cpu_log=["EDGEDP: ON (factorised) [CPU sparse]"],
        )

        # 3. Cu50 disordered RCUT=100 (W-cached outgoing fallback + direct incoming sparse kernels)
        run_sparse_pair(
            "cu50_disordered_rcut100",
            "cu50_dis",
            {"cluster": "Cu50_disordered", "lmaxt": 12, "ra_cutoff": 3, "order": 6,
             "scan": "theta", "theta": th71, "phi": 0.0},
            rcut=100.0,
            expect_gpu_log=["W-cached outgoing fallback", "direct incoming [sparse]", "EDGEDP: ON (factorised) [GPU sparse]"],
            expect_cpu_log=["EDGEDP: ON (factorised) [CPU sparse]"],
        )

        # 4. MgO50 RCUT=100, RA=4 (NLAM=15, differing LMAX Mg=10 / O=8)
        run_sparse_pair(
            "mgo50_rcut100_ra4",
            "mgo50",
            {"cluster": "MgO", "lmaxt": 10, "max_tl": {"Mg": 10, "O": 8}, "ra_cutoff": 4, "order": 6,
             "level": "2p", "ke": 297.0, "scan": "theta", "theta": th71, "phi": 0.0},
            rcut=100.0,
            expect_gpu_log=["EDGEDP: ON (factorised) [GPU sparse]"],
            expect_cpu_log=["EDGEDP: ON (factorised) [CPU sparse]"],
        )

        # 5. Cu183 RCUT=100 1D polar
        run_sparse_pair(
            "cu183_rcut100_polar",
            "cu183",
            {"cluster": "Cu", "planes": 6, "emitter_plane": 4, "lmaxt": 12, "ra_cutoff": 3, "order": 6,
             "scan": "theta", "theta": th141, "phi": 0.0},
            rcut=100.0,
            expect_gpu_log=["EDGEDP: ON (factorised) [GPU sparse]"],
            expect_cpu_log=["EDGEDP: ON (factorised) [CPU sparse]"],
        )

        # 6. Cu183 RCUT=100 2D stereographic (16 x 72)
        run_sparse_pair(
            "cu183_rcut100_stereo",
            "cu183",
            {"cluster": "Cu", "planes": 6, "emitter_plane": 4, "lmaxt": 12, "ra_cutoff": 3, "order": 6,
             "scan": "theta_phi", "theta": np.linspace(0.0, 70.0, 16).tolist(),
             "phi": np.linspace(0.0, 355.0, 72).tolist()},
            rcut=100.0,
            expect_gpu_log=["EDGEDP: ON (factorised) [GPU sparse]"],
            expect_cpu_log=["EDGEDP: ON (factorised) [CPU sparse]"],
        )

        # 7. Cu50 RCUT=100 per-order complex amplitudes (k=0..4)
        oamp_ref = tmp_p / "sp_ref.oamp"
        oamp_gpu = tmp_p / "sp_gpu.oamp"
        oamp_cpu = tmp_p / "sp_cpu.oamp"

        def chk_oamp(_lg, _lc, _lr):
            ar = load_oamp(oamp_ref)
            ag = load_oamp(oamp_gpu)
            ac = load_oamp(oamp_cpu)
            assert ar.shape == ag.shape == ac.shape, f"oamp shape mismatch {ar.shape}/{ag.shape}/{ac.shape}"
            assert ar.shape[1] == 5, f"expected 5 orders (0..4), got {ar.shape[1]}"
            for k in range(5):
                pk = float(np.max(np.abs(ar[:, k]))) + 1e-30
                eg = float(np.max(np.abs(ag[:, k] - ar[:, k]))) / pk
                ec = float(np.max(np.abs(ac[:, k] - ar[:, k]))) / pk
                print(f"       order k={k}: GPU-FACT={eg:.2e}  CPU-FACT={ec:.2e}", flush=True)
                assert eg < 1e-5, f"oamp GPU order {k} err {eg:.3e} >= 1e-5"
                assert ec < 1e-5, f"oamp CPU order {k} err {ec:.3e} >= 1e-5"

        run_sparse_pair(
            "cu50_rcut100_order_amp",
            "cu50",
            {"cluster": "Cu", "planes": 4, "emitter_plane": 2, "lmaxt": 12, "ra_cutoff": 3, "order": 4,
             "scan": "theta", "theta": np.linspace(0.0, 70.0, 36).tolist(), "phi": 0.0},
            rcut=100.0,
            ref_env={"MSSPEC_EDGEDP_ORDER_AMP": str(oamp_ref)},
            gpu_env={"MSSPEC_EDGEDP_ORDER_AMP": str(oamp_gpu)},
            cpu_env={"MSSPEC_EDGEDP_ORDER_AMP": str(oamp_cpu)},
            expect_gpu_log=["EDGEDP: ON (factorised) [GPU sparse]"],
            expect_cpu_log=["EDGEDP: ON (factorised) [CPU sparse]"],
            extra_check=chk_oamp,
        )

        # 8. Cu50 RCUT=1.0 (0 edges) matches dense scattering_order=1
        run_sparse_pair(
            "cu50_rcut1_zero_edges",
            "cu50",
            {"cluster": "Cu", "planes": 4, "emitter_plane": 2, "lmaxt": 12, "ra_cutoff": 3, "order": 6,
             "scan": "theta", "theta": th141, "phi": 0.0},
            rcut=1.0,
            ref_spec={"cluster": "Cu", "planes": 4, "emitter_plane": 2, "lmaxt": 12, "ra_cutoff": 3, "order": 1,
                      "scan": "theta", "theta": th141, "phi": 0.0},
            expect_gpu_log=["edges 0"],
            expect_cpu_log=["edges 0"],
        )

        # 9a. Cu183 RCUT=8.0 low-VRAM 2-buf sparse GPU vs 3-buf sparse GPU
        f_183_8g = tmp_p / "gpu_cu183_r8_3buf"
        shutil.copytree(phagen_cache["cu183"], f_183_8g)
        sp183 = {"cluster": "Cu", "planes": 6, "emitter_plane": 4, "lmaxt": 12, "ra_cutoff": 3, "order": 6,
                 "scan": "theta", "theta": th141, "phi": 0.0}
        cs_183_r8_3b, info_183_r8_3b, _ = run_msspec_worker(
            GPU_SRC,
            dict(sp183, folder=str(f_183_8g), out_npy=str(tmp_p / "cu183_r8_3b.npy"), label="cu183_r8_3b"),
            extra_env={"MSSPEC_REUSE_PHAGEN": "1", "MSSPEC_EDGEDP_GPU": "1", "MSSPEC_EDGEDP_RCUT": "8.0"},
        )
        v3_183_r8 = info_183_r8_3b["gpu_info"]["vram_mb"]
        si183 = info_183_r8_3b["sparse_info"]
        nr_cu2p = 6
        delta_183 = (
            si183["n_edges"] * si183["nlam"] * nr_cu2p
            - si183["nuo"] * si183["nlam"] * si183["k"]
            - 183 * nr_cu2p * si183["k"]
        ) * 8.0 / 1e6
        maxgb_183_r8 = (v3_183_r8 - 0.5 * delta_183) / 1000.0
        f_183_8g2 = tmp_p / "gpu_cu183_r8_2buf"
        shutil.copytree(phagen_cache["cu183"], f_183_8g2)
        cs_183_r8_2b, info_183_r8_2b, log_183_r8_2b = run_msspec_worker(
            GPU_SRC,
            dict(sp183, folder=str(f_183_8g2), out_npy=str(tmp_p / "cu183_r8_2b.npy"), label="cu183_r8_2b"),
            extra_env={
                "MSSPEC_REUSE_PHAGEN": "1",
                "MSSPEC_EDGEDP_GPU": "1",
                "MSSPEC_EDGEDP_RCUT": "8.0",
                "MSSPEC_EDGEDP_GPU_MAXGB": f"{maxgb_183_r8:.5f}",
            },
        )
        assert "[2-buf low-VRAM] [sparse]" in log_183_r8_2b, (
            f"Expected [2-buf low-VRAM] [sparse] for Cu183@8A MAXGB={maxgb_183_r8:.5f} (3buf={v3_183_r8:.1f}MB):\n"
            + "\n".join(l for l in log_183_r8_2b.splitlines() if "EDGEDP" in l)
        )
        e_2b_3b, _ = rel_err(cs_183_r8_2b, cs_183_r8_3b)
        assert e_2b_3b < 1e-5, f"cu183_rcut8_low_vram_2buf err {e_2b_3b:.3e} >= 1e-5"
        print(
            f"[PASS] {'cu183_rcut8_low_vram_2buf':30s} | N= 183 | 3buf={v3_183_r8:.1f}MB -> "
            f"2buf={info_183_r8_2b['gpu_info']['vram_mb']:.1f}MB | 2buf-3buf={e_2b_3b:.2e}",
            flush=True,
        )
        results["part_a_parity"].append(
            {
                "case": "cu183_rcut8_low_vram_2buf",
                "natoms": 183,
                "npts": 141,
                "rcut": 8.0,
                "vram_3buf_mb": v3_183_r8,
                "vram_2buf_mb": info_183_r8_2b["gpu_info"]["vram_mb"],
                "maxgb_used": maxgb_183_r8,
                "gpu_2buf_vs_3buf_max": e_2b_3b,
                "status": "PASS",
            }
        )
        shutil.rmtree(f_183_8g, ignore_errors=True)
        shutil.rmtree(f_183_8g2, ignore_errors=True)

        # 9b. Exact dense-limit 2-buf low-VRAM on Cu581 RCUT=100 (also prepares Cu581 PHAGEN + FACT dense ref for Part B)
        sp581 = {"cluster": "Cu", "planes": 9, "emitter_plane": 8, "lmaxt": 12, "ra_cutoff": 3, "order": 6,
                 "scan": "theta", "theta": th141, "phi": 0.0}
        cs_581_fact, info_581_fact, _, f_581_ref = get_fact_ref("cu581", "cu581_dense", sp581)
        f_581_3b = tmp_p / "gpu_cu581_r100_3buf"
        shutil.copytree(f_581_ref, f_581_3b)
        cs_581_3b, info_581_3b, _ = run_msspec_worker(
            GPU_SRC,
            dict(sp581, folder=str(f_581_3b), out_npy=str(tmp_p / "cu581_r100_3b.npy"), label="cu581_r100_3b"),
            extra_env={"MSSPEC_REUSE_PHAGEN": "1", "MSSPEC_EDGEDP_GPU": "1", "MSSPEC_EDGEDP_RCUT": "100.0"},
        )
        v3_581 = info_581_3b["gpu_info"]["vram_mb"]
        si581 = info_581_3b["sparse_info"]
        delta_581 = (
            si581["n_edges"] * si581["nlam"] * nr_cu2p
            - si581["nuo"] * si581["nlam"] * si581["k"]
            - info_581_3b["natoms"] * nr_cu2p * si581["k"]
        ) * 8.0 / 1e6
        maxgb_581 = (v3_581 - 0.5 * delta_581) / 1000.0
        f_581_2b = tmp_p / "gpu_cu581_r100_2buf"
        shutil.copytree(f_581_ref, f_581_2b)
        cs_581_2b, info_581_2b, log_581_2b = run_msspec_worker(
            GPU_SRC,
            dict(sp581, folder=str(f_581_2b), out_npy=str(tmp_p / "cu581_r100_2b.npy"), label="cu581_r100_2b"),
            extra_env={
                "MSSPEC_REUSE_PHAGEN": "1",
                "MSSPEC_EDGEDP_GPU": "1",
                "MSSPEC_EDGEDP_RCUT": "100.0",
                "MSSPEC_EDGEDP_GPU_MAXGB": f"{maxgb_581:.5f}",
            },
        )
        assert "[2-buf low-VRAM] [sparse]" in log_581_2b, (
            f"Expected [2-buf low-VRAM] [sparse] for Cu581@100A MAXGB={maxgb_581:.5f} (3buf={v3_581:.1f}MB):\n"
            + "\n".join(l for l in log_581_2b.splitlines() if "EDGEDP" in l)
        )
        e_581_2b_fact, l2_581_2b_fact = rel_err(cs_581_2b, cs_581_fact)
        e_581_3b_fact, _ = rel_err(cs_581_3b, cs_581_fact)
        assert e_581_2b_fact < 1e-5, f"cu581_rcut100_low_vram_2buf err {e_581_2b_fact:.3e} >= 1e-5"
        assert e_581_3b_fact < 1e-5, f"cu581_rcut100_3buf err {e_581_3b_fact:.3e} >= 1e-5"
        print(
            f"[PASS] {'cu581_rcut100_low_vram_2buf':30s} | N={info_581_2b['natoms']:4d} | "
            f"3buf={v3_581:.1f}MB -> 2buf={info_581_2b['gpu_info']['vram_mb']:.1f}MB | "
            f"2buf-FACT={e_581_2b_fact:.2e}",
            flush=True,
        )
        results["part_a_parity"].append(
            {
                "case": "cu581_rcut100_low_vram_2buf",
                "natoms": info_581_2b["natoms"],
                "npts": info_581_2b["npts"],
                "rcut": 100.0,
                "vram_3buf_mb": v3_581,
                "vram_2buf_mb": info_581_2b["gpu_info"]["vram_mb"],
                "maxgb_used": maxgb_581,
                "gpu_2buf_vs_fact_max": e_581_2b_fact,
                "gpu_2buf_vs_fact_l2": l2_581_2b_fact,
                "status": "PASS",
            }
        )
        shutil.rmtree(f_581_3b, ignore_errors=True)
        shutil.rmtree(f_581_2b, ignore_errors=True)

        # 10. Cu50 RCUT=100 GPU -> CPU sparse fallback via MAXGB=0.0001
        run_sparse_pair(
            "cu50_rcut100_gpu_fallback",
            "cu50",
            {"cluster": "Cu", "planes": 4, "emitter_plane": 2, "lmaxt": 12, "ra_cutoff": 3, "order": 6,
             "scan": "theta", "theta": th141, "phi": 0.0},
            rcut=100.0,
            gpu_env={"MSSPEC_EDGEDP_GPU_MAXGB": "0.0001"},
            expect_gpu_log=["falling back to CPU", "EDGEDP: ON (factorised) [CPU sparse]"],
            expect_cpu_log=["EDGEDP: ON (factorised) [CPU sparse]"],
        )

        print("\n================================================================", flush=True)
        print("PART B: Physical R_cut Convergence Sweep on Cu(001) N=581 (n=6, RA=3)", flush=True)
        print("================================================================", flush=True)

        f_581_dg = tmp_p / "b_dense_gpu"
        shutil.copytree(f_581_ref, f_581_dg)
        cs_581_dg, info_581_dg, _ = run_msspec_worker(
            GPU_SRC,
            dict(sp581, folder=str(f_581_dg), out_npy=str(tmp_p / "b_dg.npy"), label="b_dg", measure_warm=True),
            extra_env={"MSSPEC_REUSE_PHAGEN": "1", "MSSPEC_EDGEDP_GPU": "1"},
        )
        e_dg_fact, _ = rel_err(cs_581_dg, cs_581_fact)
        assert e_dg_fact < 1e-5, f"Cu581 dense GPU vs FACT {e_dg_fact:.3e}"
        shutil.rmtree(f_581_dg, ignore_errors=True)

        f_581_dc = tmp_p / "b_dense_cpu"
        shutil.copytree(f_581_ref, f_581_dc)
        cs_581_dc, info_581_dc, _ = run_msspec_worker(
            GPU_SRC,
            dict(sp581, folder=str(f_581_dc), out_npy=str(tmp_p / "b_dc.npy"), label="b_dc", measure_warm=True),
            extra_env={"MSSPEC_REUSE_PHAGEN": "1", "MSSPEC_EDGEDP_GPU": "0"},
        )
        shutil.rmtree(f_581_dc, ignore_errors=True)

        part_b = {
            "natoms": info_581_fact["natoms"],
            "npts": info_581_fact["npts"],
            "order": 6,
            "ra_cutoff": 3,
            "dense_fact_cold_s": info_581_fact["t_spec_cold"],
            "dense_cpu_warm_s": info_581_dc["t_spec_warm"],
            "dense_cpu_rss_mb": info_581_dc["rss_mb"],
            "dense_gpu_cold_s": info_581_dg["t_spec_cold"],
            "dense_gpu_warm_s": info_581_dg["t_spec_warm"],
            "dense_gpu_vram_mb": info_581_dg["gpu_info"]["vram_mb"],
            "sweep": [],
        }
        print(
            f"[DENSE REF] N={part_b['natoms']} | CPU_warm={part_b['dense_cpu_warm_s']:.3f}s "
            f"(RSS={part_b['dense_cpu_rss_mb']:.0f}MB) | GPU_warm={part_b['dense_gpu_warm_s']:.4f}s "
            f"(VRAM={part_b['dense_gpu_vram_mb']:.1f}MB)",
            flush=True,
        )

        for rcut in [6.0, 8.0, 10.0, 12.0, 15.0, 20.0]:
            fg = tmp_p / f"b_gpu_r{int(rcut)}"
            fc = tmp_p / f"b_cpu_r{int(rcut)}"
            shutil.copytree(f_581_ref, fg)
            shutil.copytree(f_581_ref, fc)

            cs_g, info_g, _ = run_msspec_worker(
                GPU_SRC,
                dict(sp581, folder=str(fg), out_npy=str(tmp_p / f"bg_{int(rcut)}.npy"),
                     label=f"b_gpu_r{rcut}", measure_warm=True),
                extra_env={"MSSPEC_REUSE_PHAGEN": "1", "MSSPEC_EDGEDP_GPU": "1", "MSSPEC_EDGEDP_RCUT": f"{rcut:.2f}"},
            )
            cs_c, info_c, _ = run_msspec_worker(
                GPU_SRC,
                dict(sp581, folder=str(fc), out_npy=str(tmp_p / f"bc_{int(rcut)}.npy"),
                     label=f"b_cpu_r{rcut}", measure_warm=True),
                extra_env={"MSSPEC_REUSE_PHAGEN": "1", "MSSPEC_EDGEDP_GPU": "0", "MSSPEC_EDGEDP_RCUT": f"{rcut:.2f}"},
            )
            assert info_g["is_gpu_sparse"], f"Part B R={rcut} did not use [GPU sparse]"
            assert info_c["is_cpu_sparse"], f"Part B R={rcut} did not use [CPU sparse]"
            e_gc, _ = rel_err(cs_g, cs_c)
            e_dense_max, e_dense_l2 = rel_err(cs_g, cs_581_fact)
            assert e_gc < 1e-5, f"Part B R={rcut}: GPU vs CPU err {e_gc:.3e} >= 1e-5"

            n_edges = info_g["sparse_info"]["n_edges"]
            avg_z = n_edges / float(part_b["natoms"])
            nui = info_g["sparse_info"]["nui"]
            vram_mb = info_g["gpu_info"]["vram_mb"]
            row = {
                "rcut_A": rcut,
                "n_edges": n_edges,
                "avg_degree_Z": avg_z,
                "nui": nui,
                "max_rel_err_vs_dense": e_dense_max,
                "l2_rel_err_vs_dense": e_dense_l2,
                "gpu_vs_cpu_max": e_gc,
                "cpu_cold_s": info_c["t_spec_cold"],
                "cpu_warm_s": info_c["t_spec_warm"],
                "cpu_stage_warm": info_c["stage_warm"],
                "cpu_rss_mb": info_c["rss_mb"],
                "gpu_cold_s": info_g["t_spec_cold"],
                "gpu_warm_s": info_g["t_spec_warm"],
                "gpu_stage_warm": info_g["stage_warm"],
                "gpu_vram_mb": vram_mb,
                "gpu_modes": info_g["gpu_info"]["modes"],
                "gpu_rss_mb": info_g["rss_mb"],
            }
            part_b["sweep"].append(row)
            print(
                f"R_cut={rcut:4.1f} A | edges={n_edges:6d} (Z={avg_z:5.1f}) NUI={nui:4d} | "
                f"vs_dense max={e_dense_max:.3e} L2={e_dense_l2:.3e} | GPU-CPU={e_gc:.2e} | "
                f"CPU={info_c['t_spec_warm']:.3f}s (rec={info_c['stage_warm'].get('t_recur',0):.3f}s, RSS={info_c['rss_mb']:.0f}MB) | "
                f"GPU={info_g['t_spec_warm']:.4f}s (rec={info_g['stage_warm'].get('t_recur',0):.4f}s, VRAM={vram_mb:.1f}MB)",
                flush=True,
            )
            shutil.rmtree(fg, ignore_errors=True)
            shutil.rmtree(fc, ignore_errors=True)

        results["part_b_convergence_cu581"] = part_b

        print("\n================================================================", flush=True)
        print("PART C: Live 1K / 5K / 10K Cluster Benchmarks (CPU Sparse & GPU Sparse)", flush=True)
        print("================================================================", flush=True)

        tpl_dir = tmp_p / "tpl_2type"
        env_prep = os.environ.copy()
        env_prep["PYTHONPATH"] = str(GPU_SRC)
        env_prep["OMP_NUM_THREADS"] = "8"
        env_prep["OPENBLAS_NUM_THREADS"] = "1"
        env_prep["MPLCONFIGDIR"] = "/tmp/mplcfg"
        env_prep["MSSPEC_EDGEDP"] = "1"
        env_prep["MSSPEC_EDGEDP_FACT"] = "1"
        proc_p = subprocess.run(
            [PY_EXE, "-c", PREP_2TYPE_SCRIPT, json.dumps({"out_dir": str(tpl_dir)})],
            env=env_prep,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc_p.returncode != 0:
            raise RuntimeError(f"2-type prep failed:\n{proc_p.stdout[-1500:]}\n{proc_p.stderr[-1500:]}")
        m_p = re.search(r"PREP2_JSON=(\{.*\})", proc_p.stdout)
        prep_meta = json.loads(m_p.group(1))
        print(f"[2-TYPE TPL] prepared from Cu183: {prep_meta}", flush=True)

        # Quick sanity check on N=183 with the 2-type runner
        cl183 = build_hemisphere_cluster(6, 4)
        wd183 = tmp_p / "wd_183"
        setup_2type_cluster_dir(cl183, wd183, tpl_dir)
        cs_183g, i_183g, _ = run_direct_2type(wd183, len(cl183), tmp_p / "s183_g.npy", 10.0, True, measure_warm=True)
        cs_183c, i_183c, _ = run_direct_2type(wd183, len(cl183), tmp_p / "s183_c.npy", 10.0, False, measure_warm=False)
        e_183_gc, _ = rel_err(cs_183g, cs_183c)
        assert i_183g["all_finite"] and i_183g["cs_max"] > 0.0, f"Sanity N=183 invalid cs: {i_183g}"
        assert e_183_gc < 1e-5, f"Sanity N=183 GPU vs CPU {e_183_gc:.3e} >= 1e-5"
        print(
            f"[SANITY PASS] 2-type N={len(cl183)} R=10A | cs_max={i_183g['cs_max']:.4f} | GPU-CPU={e_183_gc:.2e}",
            flush=True,
        )
        shutil.rmtree(wd183, ignore_errors=True)

        part_c_specs = [
            (11, 10, [8.0, 10.0, 12.0]),
            (18, 17, [8.0, 10.0, 12.0]),
            (22, 21, [8.0, 10.0]),
        ]

        for planes, ep, rcuts in part_c_specs:
            cl = build_hemisphere_cluster(planes, ep)
            nat = len(cl)
            wd = tmp_p / f"wd_{nat}"
            setup_2type_cluster_dir(cl, wd, tpl_dir)
            for rcut in rcuts:
                cs_g, info_g, log_g = run_direct_2type(
                    wd, nat, tmp_p / f"c_{nat}_r{int(rcut)}_g.npy", rcut, True, measure_warm=True
                )
                assert info_g["all_finite"] and info_g["cs_max"] > 0.0, (
                    f"N={nat} R={rcut} GPU invalid cross section: {info_g}"
                )
                assert info_g["is_gpu_sparse"], (
                    f"N={nat} R={rcut} GPU unexpectedly fell back to CPU!\n"
                    + "\n".join(l for l in log_g.splitlines() if "EDGEDP" in l)
                )

                cs_c, info_c, log_c = run_direct_2type(
                    wd, nat, tmp_p / f"c_{nat}_r{int(rcut)}_c.npy", rcut, False, measure_warm=False
                )
                assert info_c["all_finite"] and info_c["cs_max"] > 0.0, (
                    f"N={nat} R={rcut} CPU invalid cross section: {info_c}"
                )
                assert info_c["is_cpu_sparse"], (
                    f"N={nat} R={rcut} CPU did not use [CPU sparse]!\n"
                    + "\n".join(l for l in log_c.splitlines() if "EDGEDP" in l)
                )

                e_gc, l2_gc = rel_err(cs_g, cs_c)
                assert e_gc < 1e-5, f"N={nat} R={rcut}: sparse GPU vs CPU err {e_gc:.3e} >= 1e-5"

                n_edges = info_g["sparse_info"]["n_edges"]
                avg_z = n_edges / float(nat)
                nui = info_g["sparse_info"]["nui"]
                ginfo = info_g["gpu_info"]
                row = {
                    "planes": planes,
                    "emitter_plane": ep,
                    "natoms": nat,
                    "rcut_A": rcut,
                    "order": 6,
                    "ra_cutoff": 3,
                    "npts": info_g["npts"],
                    "n_edges": n_edges,
                    "avg_degree_Z": avg_z,
                    "nui": nui,
                    "gpu_vs_cpu_max": e_gc,
                    "gpu_vs_cpu_l2": l2_gc,
                    "cpu_wall_s": info_c["t_spec_cold"],
                    "cpu_stage": info_c["stage_cold"],
                    "cpu_rss_mb": info_c["rss_mb"],
                    "gpu_cold_s": info_g["t_spec_cold"],
                    "gpu_warm_s": info_g["t_spec_warm"],
                    "gpu_stage_cold": info_g["stage_cold"],
                    "gpu_stage_warm": info_g["stage_warm"],
                    "gpu_vram_mb": ginfo["vram_mb"],
                    "gpu_free_mb": ginfo["free_mb"],
                    "gpu_low_vram_2buf": ginfo["low_vram_2buf"],
                    "gpu_modes": ginfo["modes"],
                    "gpu_bonds_ms": ginfo["gpu_bonds_ms"],
                    "gpu_rss_mb": info_g["rss_mb"],
                    "speedup_gpu_warm_vs_cpu": info_c["t_spec_cold"] / max(info_g["t_spec_warm"], 1e-6),
                }
                results["part_c_large_clusters"].append(row)
                buf_tag = "2-buf" if ginfo["low_vram_2buf"] else "3-buf"
                print(
                    f"[PASS] N={nat:5d} R={rcut:4.1f}A | edges={n_edges:7d} (Z={avg_z:5.1f}) NUI={nui:4d} | "
                    f"CPU8={info_c['t_spec_cold']:6.2f}s (rec={info_c['stage_cold'].get('t_recur',0):6.2f}s, RSS={info_c['rss_mb']:6.0f}MB) | "
                    f"GPU warm={info_g['t_spec_warm']:6.3f}s cold={info_g['t_spec_cold']:6.3f}s "
                    f"(rec={info_g['stage_warm'].get('t_recur',0):5.3f}s, VRAM={ginfo['vram_mb']:6.1f}MB {buf_tag}) | "
                    f"speedup={row['speedup_gpu_warm_vs_cpu']:5.1f}x | GPU-CPU={e_gc:.2e}",
                    flush=True,
                )
            shutil.rmtree(wd, ignore_errors=True)

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL SPARSE RCUT TESTS & BENCHMARKS PASSED! Results written to {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
