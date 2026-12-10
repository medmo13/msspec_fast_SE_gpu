"""8-case GPU vs Paper 1 CPU parity verification suite for msspec_fast_SE_gpu."""
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

import numpy as np

GPU_ROOT = pathlib.Path(__file__).resolve().parents[1]
FACT_ROOT = GPU_ROOT.parent / "msspec_fast_SE_fact"
GPU_SRC = GPU_ROOT / "code" / "src"
FACT_SRC = FACT_ROOT / "code" / "src"
ENUM_CSV = GPU_ROOT / "examples" / "reference" / "enumeration.csv"

PY_EXE = sys.executable

WORKER_SCRIPT = r"""
import json
import os
import sys
import numpy as np
from ase.build import bulk
from msspec.calculator import MSSPEC
from msspec.utils import hemispherical_cluster, get_atom_index

spec = json.loads(sys.argv[1])
folder = spec["folder"]
mode = spec["mode"]

calc = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=folder)
calc.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
calc.tmatrix_parameters.set_parameter("lmaxt", spec["lmaxt"])

calc.calculation_parameters.set_parameter("RA_cutoff", spec["ra_cutoff"])
calc.calculation_parameters.set_parameter("scattering_order", spec["order"])
if spec.get("renorm_mode") is not None:
    calc.calculation_parameters.set_parameter("renormalization_mode", spec["renorm_mode"])
if spec.get("renorm_omega") is not None:
    om = spec["renorm_omega"]
    calc.calculation_parameters.set_parameter("renormalization_omega", complex(om[0], om[1]))
if spec.get("debye"):
    calc.calculation_parameters.set_parameter("vibrational_damping", "averaged_tl")
    calc.calculation_parameters.set_parameter("use_debye_model", True)
    calc.calculation_parameters.set_parameter("temperature", 300.0)

kind = spec["cluster"]
if kind == "Cu50":
    cl = hemispherical_cluster(bulk("Cu", crystalstructure="fcc", a=3.615), planes=4, emitter_plane=2)
    cl.absorber = get_atom_index(cl, 0, 0, 0)
elif kind == "Cu50_disordered":
    cl = hemispherical_cluster(bulk("Cu", crystalstructure="fcc", a=3.615), planes=4, emitter_plane=2)
    abs_idx = get_atom_index(cl, 0, 0, 0)
    rng = np.random.default_rng(42)
    disp = rng.normal(scale=0.05, size=cl.positions.shape)
    disp[abs_idx] = 0.0
    cl.positions = cl.positions + disp
    cl.absorber = abs_idx
elif kind == "MgO":
    cl = hemispherical_cluster(bulk("MgO", crystalstructure="rocksalt", a=4.212), planes=4, emitter_plane=2)
    z0 = np.min(np.abs(cl.positions[:, 2]))
    mgs = [i for i, a in enumerate(cl) if a.symbol == "Mg" and abs(abs(a.position[2]) - z0) < 1e-3]
    best = min(mgs, key=lambda i: cl.positions[i, 0]**2 + cl.positions[i, 1]**2)
    cl.absorber = int(best)
else:
    raise ValueError(kind)

calc.set_atoms(cl)
if spec.get("max_tl"):
    calc.tmatrix_parameters.set_parameter("max_tl", spec["max_tl"])

scan = spec["scan"]
ke = spec.get("ke", 297.0)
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
np.savez(spec["out_npz"], theta=np.asarray(dset.theta, dtype=float),
         phi=np.asarray(dset.phi, dtype=float),
         cs=np.asarray(dset.cross_section, dtype=float))
"""


def run_worker(pythonpath, spec, extra_env=None):
    env = os.environ.copy()
    env["PYTHONPATH"] = str(pythonpath)
    env["OMP_NUM_THREADS"] = "4"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MSSPEC_EDGEDP"] = "1"
    env["MSSPEC_EDGEDP_FACT"] = "1"
    env.pop("MSSPEC_EDGEDP_GPU", None)
    env.pop("MSSPEC_EDGEDP_GPU_MAXGB", None)
    env.pop("MSSPEC_EDGEDP_ORDER_AMP", None)
    if extra_env:
        env.update(extra_env)
    proc = subprocess.run(
        [PY_EXE, "-c", WORKER_SCRIPT, json.dumps(spec)],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Worker failed ({spec['label']} rc={proc.returncode}):\n"
            f"STDOUT:\n{proc.stdout[-2500:]}\nSTDERR:\n{proc.stderr[-2500:]}"
        )
    data = np.load(spec["out_npz"])
    return data["cs"], proc.stdout + "\n" + proc.stderr


def rel_err(a, b):
    peak = float(np.max(np.abs(b)))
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


def main():
    assert FACT_SRC.exists(), f"Missing FACT_SRC at {FACT_SRC}"
    results = []
    with tempfile.TemporaryDirectory(prefix="msspec_gpu_parity_") as tmp:
        tmp_p = pathlib.Path(tmp)

        def check_pair(name, base_spec, gpu_env=None, ref_env=None,
                       expect_in_gpu_log=None, forbid_in_gpu_log=None, extra_check=None):
            f_ref = tmp_p / f"{name}_ref"
            f_gpu = tmp_p / f"{name}_gpu"
            f_cpu = tmp_p / f"{name}_cpu"
            ref_npz = tmp_p / f"{name}_ref.npz"
            gpu_npz = tmp_p / f"{name}_gpu.npz"
            cpu_npz = tmp_p / f"{name}_cpu.npz"

            s_ref = dict(base_spec, folder=str(f_ref), out_npz=str(ref_npz), mode="ref", label=f"{name}_ref")
            cs_ref, log_ref = run_worker(FACT_SRC, s_ref, extra_env=ref_env)

            # Reuse computed PHAGEN outputs into f_gpu and f_cpu to test pure solver speed and save setup time
            shutil.copytree(f_ref, f_gpu)
            s_gpu = dict(base_spec, folder=str(f_gpu), out_npz=str(gpu_npz), mode="gpu", label=f"{name}_gpu")
            g_env = {"MSSPEC_EDGEDP_GPU": "1", "MSSPEC_REUSE_PHAGEN": "1"}
            if gpu_env:
                g_env.update(gpu_env)
            cs_gpu, log_gpu = run_worker(GPU_SRC, s_gpu, extra_env=g_env)

            shutil.copytree(f_ref, f_cpu)
            s_cpu = dict(base_spec, folder=str(f_cpu), out_npz=str(cpu_npz), mode="cpu", label=f"{name}_cpu")
            cs_cpu, log_cpu = run_worker(GPU_SRC, s_cpu, extra_env={"MSSPEC_EDGEDP_GPU": "0", "MSSPEC_REUSE_PHAGEN": "1"})

            assert cs_gpu.shape == cs_ref.shape == cs_cpu.shape, (
                f"{name}: shape mismatch {cs_gpu.shape} vs {cs_ref.shape} vs {cs_cpu.shape}"
            )
            e_gpu_ref, l2_gpu_ref = rel_err(cs_gpu, cs_ref)
            e_cpu_ref, _ = rel_err(cs_cpu, cs_ref)

            for tok in (expect_in_gpu_log or []):
                assert tok in log_gpu, f"{name}: expected {tok!r} in GPU log!\n" + "\n".join(
                    l for l in log_gpu.splitlines() if "EDGEDP" in l
                )
            for tok in (forbid_in_gpu_log or []):
                assert tok not in log_gpu, f"{name}: forbidden {tok!r} in GPU log!\n" + "\n".join(
                    l for l in log_gpu.splitlines() if "EDGEDP" in l
                )

            assert e_gpu_ref < 1e-5, f"{name}: GPU vs FACT rel err {e_gpu_ref:.3e} >= 1e-5"
            assert e_cpu_ref < 1e-5, f"{name}: CPU0 vs FACT rel err {e_cpu_ref:.3e} >= 1e-5"
            if extra_check:
                extra_check(log_gpu, log_ref, f_gpu, f_ref)
            print(f"[PASS] {name:28s} | npts={len(cs_ref):4d} | GPU vs FACT: max={e_gpu_ref:.3e} L2={l2_gpu_ref:.3e} | CPU0={e_cpu_ref:.3e}")
            results.append((name, e_gpu_ref, e_cpu_ref))

        # Case 1a: Standard Cu(001) N=50 polar scan phi=0 + enumeration.csv check
        def chk_enum(log_gpu, log_ref, f_gpu, f_ref):
            enum_vals = np.loadtxt(ENUM_CSV, delimiter=",", skiprows=1, usecols=1)
            g = np.load(tmp_p / "case1a_cu50_phi0_gpu.npz")["cs"]
            e_enum, _ = rel_err(g, enum_vals)
            assert e_enum < 1e-5, f"vs enumeration.csv err {e_enum:.3e} >= 1e-5"

        check_pair(
            "case1a_cu50_phi0",
            {"cluster": "Cu50", "lmaxt": 12, "ra_cutoff": 3, "order": 4,
             "scan": "theta", "theta": np.linspace(-70, 70, 141).tolist(), "phi": 0.0},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]", "bond-grouped outgoing"],
            extra_check=chk_enum,
        )

        # Case 1b: Polar scan at phi=180.0 (tests DIRAN ITHETA=1 RPHI > pi/2 wraparound!)
        check_pair(
            "case1b_cu50_phi180_wrap",
            {"cluster": "Cu50", "lmaxt": 12, "ra_cutoff": 3, "order": 4,
             "scan": "theta", "theta": np.linspace(-70, 70, 141).tolist(), "phi": 180.0},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]"],
        )

        # Case 2: Rehr-Albers NO=1 (NLAM=3, PATHFAST_FLUSH1)
        check_pair(
            "case2_cu50_ra1",
            {"cluster": "Cu50", "lmaxt": 12, "ra_cutoff": 1, "order": 4,
             "scan": "theta", "theta": np.linspace(0, 70, 71).tolist(), "phi": 0.0},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]"],
        )

        # Case 3: Multi-species MgO(001) NO=4 (NLAM=15 -> kGroupLamBatch=12 multi-batch + mixed species lmax)
        check_pair(
            "case3_mgo_multispecies_no4",
            {"cluster": "MgO", "lmaxt": 10, "max_tl": {"Mg": 10, "O": 8}, "ra_cutoff": 4, "order": 4,
             "level": "2p", "ke": 297.0,
             "scan": "theta", "theta": np.linspace(0, 70, 71).tolist(), "phi": 0.0},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]"],
        )

        # Case 4: Disordered Cu(001) N=50 (W-cached outgoing fallback kernel)
        check_pair(
            "case4_cu50_disordered",
            {"cluster": "Cu50_disordered", "lmaxt": 12, "ra_cutoff": 3, "order": 4,
             "scan": "theta", "theta": np.linspace(0, 70, 71).tolist(), "phi": 0.0},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]", "W-cached outgoing fallback"],
        )

        # Case 5: Complex linear renormalization G_n, complex omega, order 10
        check_pair(
            "case5_cu50_renorm_gn_n10",
            {"cluster": "Cu50", "lmaxt": 12, "ra_cutoff": 3, "order": 10,
             "renorm_mode": "G_n", "renorm_omega": [1.0, 0.3],
             "scan": "theta", "theta": np.linspace(0, 70, 71).tolist(), "phi": 0.0},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]"],
        )

        # Case 6: Per-order complex amplitude export MSSPEC_EDGEDP_ORDER_AMP (k=0..6)
        oamp_ref = tmp_p / "ref.oamp"
        oamp_gpu = tmp_p / "gpu.oamp"
        def chk_oamp(log_gpu, log_ref, f_gpu, f_ref):
            ar = load_oamp(oamp_ref)
            ag = load_oamp(oamp_gpu)
            assert ar.shape == ag.shape, f"oamp shape {ag.shape} vs {ar.shape}"
            assert ar.shape[1] == 7, f"expected 7 orders (0..6), got {ar.shape[1]}"
            for k in range(7):
                pk = float(np.max(np.abs(ar[:, k])))
                err = float(np.max(np.abs(ag[:, k] - ar[:, k]))) / (pk + 1e-30)
                print(f"    order k={k}: max|A_gpu-A_ref|/peak = {err:.3e}")
                assert err < 1e-5, f"oamp order {k} err {err:.3e} >= 1e-5"

        check_pair(
            "case6_cu50_oamp_n6",
            {"cluster": "Cu50", "lmaxt": 12, "ra_cutoff": 3, "order": 6,
             "scan": "theta", "theta": np.linspace(0, 70, 36).tolist(), "phi": 0.0},
            ref_env={"MSSPEC_EDGEDP_ORDER_AMP": str(oamp_ref)},
            gpu_env={"MSSPEC_EDGEDP_ORDER_AMP": str(oamp_gpu)},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]"],
            extra_check=chk_oamp,
        )

        # Case 7: 2D stereographic scan (>1000 directions)
        check_pair(
            "case7_cu50_stereo_2d",
            {"cluster": "Cu50", "lmaxt": 12, "ra_cutoff": 3, "order": 4,
             "scan": "theta_phi",
             "theta": np.linspace(0, 75, 16).tolist(),
             "phi": np.linspace(0, 355, 72).tolist()},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]"],
        )

        # Case 8: High lmax=18 (K=361) + VRAM budget fallback MAXGB=0.0001
        check_pair(
            "case8a_cu50_lmax18_k361",
            {"cluster": "Cu50", "lmaxt": 18, "ra_cutoff": 3, "order": 4, "debye": True,
             "scan": "theta", "theta": np.linspace(0, 70, 71).tolist(), "phi": 0.0},
            expect_in_gpu_log=["EDGEDP: ON (factorised) [GPU]"],
        )

        check_pair(
            "case8b_cu50_maxgb_fallback",
            {"cluster": "Cu50", "lmaxt": 12, "ra_cutoff": 3, "order": 4,
             "scan": "theta", "theta": np.linspace(0, 70, 71).tolist(), "phi": 0.0},
            gpu_env={"MSSPEC_EDGEDP_GPU_MAXGB": "0.0001"},
            expect_in_gpu_log=["falling back to CPU", "EDGEDP: ON (factorised), atoms"],
            forbid_in_gpu_log=["[GPU]"],
        )

    print(f"\nALL {len(results)} PARITY CASES PASSED (< 1e-5 relative error)!")


if __name__ == "__main__":
    main()
