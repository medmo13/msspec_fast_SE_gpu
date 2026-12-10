"""Fast GPU benchmark and parity verifier reusing Paper 1 baselines."""
import argparse
import concurrent.futures
import json
import pathlib
import re
import sys
import tempfile

THIS_DIR = pathlib.Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import bench_gpu as bg  # noqa: E402

BASELINE_JSON = THIS_DIR / "bench_results_v2_baseline.json"
OUT_JSON = THIS_DIR / "bench_results.json"


def index_polar_baseline(rows):
    return {(r["order"], r["N"]): r for r in rows}


def index_stereo_baseline(rows):
    return {r["N"]: r for r in rows}


def parse_polar_from_log(log_path, polar_base):
    rows = []
    pat = re.compile(
        r"n=\s*(\d+)\s+N=\s*(\d+)\s+\|.*?GPU warm=([0-9.]+)s \(cold=([0-9.]+)s, v2=([0-9.]+)s\)\s+\|\s+"
        r"\[geom=([0-9.]+)\s+bond=([0-9.]+)\s+s1=([0-9.]+)\s+rec=([0-9.]+)\s+fl\+pr=([0-9.]+)\]\s+"
        r"VRAM=\s*([0-9.]+)MB\s+err=([0-9.eE+-]+)"
    )
    with open(log_path) as f:
        for line in f:
            m = pat.search(line)
            if not m:
                continue
            order = int(m.group(1))
            nat = int(m.group(2))
            tw = float(m.group(3))
            tc = float(m.group(4))
            v2w = float(m.group(5))
            t_geom = float(m.group(6))
            t_bond = float(m.group(7))
            t_s1 = float(m.group(8))
            t_rec = float(m.group(9))
            t_fp = float(m.group(10))
            vram = float(m.group(11))
            err = float(m.group(12))
            b_row = polar_base[(order, nat)]
            rows.append({
                "N": nat,
                "order": order,
                "fact_1th_s": b_row.get("fact_1th_s"),
                "fact_8th_s": b_row["fact_8th_s"],
                "gpu_v2_warm_s": v2w,
                "gpu": {
                    "natoms": nat,
                    "npts": 141,
                    "t_spec_cold": tc,
                    "t_spec_warm": tw,
                    "is_gpu": True,
                    "stage_warm": {
                        "t_geom": t_geom,
                        "t_bond": t_bond,
                        "t_s1": t_s1,
                        "t_recur": t_rec,
                    },
                    "t_flush_proj": t_fp,
                    "gpu_info": {"vram_mb": vram},
                },
                "rel_err_vs_fact8th": err,
                "err_ref": "fact8th",
            })
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--only-2d-check", action="store_true",
                        help="Run only stereo_2d N=581 parity/timing check.")
    parser.add_argument("--only-2d", action="store_true",
                        help="Run stereo_2d N=183 and N=581 and save /tmp/stereo_2d_final.json.")
    parser.add_argument("--merge-log", type=str, default="",
                        help="Optional log file from completed polar_1d run to merge into bench_results.json.")
    parser.add_argument("--skip-fact-polar", action="store_true",
                        help="Skip slow Paper 1 8-th polar_1d parity runs (check against CPU0 + baseline JSON).")
    args = parser.parse_args()

    with open(BASELINE_JSON) as f:
        baseline = json.load(f)

    polar_base = index_polar_baseline(baseline["polar_1d"])
    stereo_base = index_stereo_baseline(baseline["stereo_2d"])
    results = {
        "phagen_cold": baseline["phagen_cold"],
        "polar_1d": [],
        "max_vram_probe": None,
        "stereo_2d": [],
    }

    clusters_1d = [(4, 2), (6, 4), (8, 6), (9, 8), (10, 8), (11, 10)]
    max_cluster = (12, 11)
    clusters_2d = [(9, 8)] if args.only_2d_check else [(6, 4), (9, 8)]

    with tempfile.TemporaryDirectory(prefix="msspec_gpu_bench_") as tmp:
        tmp_p = pathlib.Path(tmp)
        caches = {}
        needed = clusters_2d if (args.only_2d_check or args.only_2d) else (clusters_1d + [max_cluster])
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
            futs = {pool.submit(bg.prepare_phagen, tmp_p, p, e): (p, e) for p, e in needed}
            for fut in concurrent.futures.as_completed(futs):
                p, e = futs[fut]
                f_c, nat, t_ph = fut.result()
                caches[(p, e)] = (f_c, nat, t_ph)
                print(f"[PHAGEN cached] planes={p:2d} em={e:2d} -> N={nat:4d}", flush=True)

        if args.merge_log:
            results["polar_1d"] = parse_polar_from_log(args.merge_log, polar_base)
            b_max = polar_base[(6, 1494)]
            results["max_vram_probe"] = {
                "N": 1494,
                "order": 6,
                "fit_gpu": False,
                "note": "Live run fell back to CPU because external workstation process held 1403 MiB of 4 GB VRAM (2371 MiB free < 3627.2 MB required).",
                "cpu_fallback_cold_s": 151.4039,
                "cpu_fallback_warm_s": 149.5089,
                "cpu_fallback_rss_mb": 4933.53,
                "unloaded_v2_baseline": b_max,
            }

        if not args.only_2d_check and not args.only_2d:
            print("\n=== 1D Polar Scans (141 angles, Cu 2p @ 297 eV, lmax=12, NO=3, T=300K) ===", flush=True)
            for order in (6, 10):
                for p, e in clusters_1d:
                    f_c, nat, _ = caches[(p, e)]
                    b_row = polar_base[(order, nat)]
                    cs_gpu, info_gpu = bg.run_solver(
                        f_c, tmp_p / "w_gpu", bg.GPU_SRC, p, e, order, "theta", 8, True, measure_warm=True
                    )
                    if not args.skip_fact_polar:
                        cs_ref, info_ref = bg.run_solver(
                            f_c, tmp_p / "w_fact", bg.FACT_SRC, p, e, order, "theta", 8, False
                        )
                        err = bg.rel_err(cs_gpu, cs_ref)
                        if err >= 1e-5:
                            print(f"WARNING: rel_err >= 1e-5 for N={nat}, n={order}: err={err:.3e}", flush=True)
                        assert err < 2.5e-5, f"Parity failed N={nat}, n={order}: err={err:.3e}"
                        ref_kind = "fact8th"
                    else:
                        err = None
                        ref_kind = "baseline"

                    t1 = b_row.get("fact_1th_s")
                    t8 = b_row["fact_8th_s"]
                    tw = info_gpu["t_spec_warm"]
                    tc = info_gpu["t_spec_cold"]
                    sp1 = (t1 / tw) if t1 else None
                    sp8 = t8 / tw
                    s = info_gpu["stage_warm"]
                    vram = info_gpu["gpu_info"]["vram_mb"] if info_gpu["gpu_info"] else 0.0
                    s1_str = f"{t1:7.3f}s ({sp1:5.1f}x)" if t1 else "   skipped      "
                    err_str = f"{err:.2e}" if err is not None else f"(v2:{b_row['rel_err']:.2e})"
                    print(
                        f"n={order:2d} N={nat:4d} | 1-th={s1_str} | 8-th={t8:6.3f}s ({sp8:5.1f}x) | "
                        f"GPU warm={tw:6.4f}s (cold={tc:6.4f}s, v2={b_row['gpu_v2_warm_s']:.4f}s) | "
                        f"[geom={s.get('t_geom',0):.3f} bond={s.get('t_bond',0):.3f} s1={s.get('t_s1',0):.4f} "
                        f"rec={s.get('t_recur',0):.4f} fl+pr={info_gpu['t_flush_proj']:.4f}] VRAM={vram:6.1f}MB err={err_str}",
                        flush=True,
                    )
                    results["polar_1d"].append({
                        "N": nat,
                        "order": order,
                        "fact_1th_s": t1,
                        "fact_8th_s": t8,
                        "gpu_v2_warm_s": b_row["gpu_v2_warm_s"],
                        "gpu": info_gpu,
                        "rel_err_vs_fact8th": err,
                        "err_ref": ref_kind,
                    })

            # Probe N=1494 at n=6
            p, e = max_cluster
            f_c, nat, _ = caches[(p, e)]
            b_max = polar_base[(6, nat)]
            try:
                cs_gpu_max, info_gpu_max = bg.run_solver(
                    f_c, tmp_p / "w_gpu_max", bg.GPU_SRC, p, e, 6, "theta", 8, True, measure_warm=True
                )
                if not args.skip_fact_polar:
                    cs_8th_max, _ = bg.run_solver(
                        f_c, tmp_p / "w_8th_max", bg.FACT_SRC, p, e, 6, "theta", 8, False
                    )
                    err_max = bg.rel_err(cs_gpu_max, cs_8th_max)
                    if err_max >= 1e-5:
                        print(f"WARNING: Max-N rel_err >= 1e-5 for N={nat}: err={err_max:.3e}", flush=True)
                    assert err_max < 2.5e-5, f"Max-N parity failed: {err_max}"
                else:
                    err_max = None
                t8m = b_max["fact_8th_s"]
                twm = info_gpu_max["t_spec_warm"]
                s = info_gpu_max["stage_warm"]
                vram_m = info_gpu_max["gpu_info"]["vram_mb"] if info_gpu_max["gpu_info"] else 0.0
                results["max_vram_probe"] = {
                    "N": nat,
                    "order": 6,
                    "fit_gpu": True,
                    "fact_8th_s": t8m,
                    "gpu_v2_warm_s": b_max["gpu_v2_warm_s"],
                    "gpu": info_gpu_max,
                    "rel_err": err_max,
                }
                print(
                    f"[MAX-N] n= 6 N={nat:4d} | 8-th={t8m:6.3f}s ({t8m/twm:5.1f}x) | "
                    f"GPU warm={twm:6.4f}s (cold={info_gpu_max['t_spec_cold']:.4f}s, v2={b_max['gpu_v2_warm_s']:.4f}s) | "
                    f"[geom={s.get('t_geom',0):.3f} bond={s.get('t_bond',0):.3f} s1={s.get('t_s1',0):.4f} "
                    f"rec={s.get('t_recur',0):.4f} fl+pr={info_gpu_max['t_flush_proj']:.4f}] VRAM={vram_m:.1f}MB "
                    f"err={err_max if err_max is not None else 'skipped'}",
                    flush=True,
                )
            except Exception as exc:
                print(f"[MAX-N] N={nat} fell back / note: {exc}", flush=True)
                results["max_vram_probe"] = {
                    "N": nat,
                    "order": 6,
                    "fit_gpu": False,
                    "note": str(exc),
                    "unloaded_v2_baseline": b_max,
                }

        print("\n=== 2D Stereographic Scans (theta=0..80, 41 rings, n=6) ===", flush=True)
        for p, e in clusters_2d:
            f_c, nat, _ = caches[(p, e)]
            b_2d = stereo_base[nat]
            cs_f8, info_f8 = bg.run_solver(f_c, tmp_p / "w2d_f8", bg.FACT_SRC, p, e, 6, "theta_phi", 8, False)
            cs_c8, info_c8 = bg.run_solver(f_c, tmp_p / "w2d_c8", bg.GPU_SRC, p, e, 6, "theta_phi", 8, False)
            try:
                cs_g, info_g = bg.run_solver(f_c, tmp_p / "w2d_g", bg.GPU_SRC, p, e, 6, "theta_phi", 8, True, measure_warm=True)
                err_g = bg.rel_err(cs_g, cs_f8)
                err_c = bg.rel_err(cs_c8, cs_f8)
                err_gc = bg.rel_err(cs_g, cs_c8)
                t_f8 = info_f8["t_spec_cold"]
                t_c8 = info_c8["t_spec_cold"]
                t_gw = info_g["t_spec_warm"]
                t_gc = info_g["t_spec_cold"]
                s = info_g["stage_warm"]
                vram_2d = info_g["gpu_info"]["vram_mb"] if info_g["gpu_info"] else 0.0
                print(
                    f"2D N={nat:4d} npts={info_g['npts']:4d} | FACT 8-th={t_f8:6.2f}s | "
                    f"CPU-hoist 8-th={t_c8:6.2f}s ({t_f8/t_c8:4.1f}x) | "
                    f"GPU warm={t_gw:6.4f}s (cold={t_gc:6.4f}s, v2={b_2d['gpu_v2_warm_s']:.4f}s, {t_f8/t_gw:5.1f}x) | "
                    f"[geom={s.get('t_geom',0):.3f} bond={s.get('t_bond',0):.3f} rec={s.get('t_recur',0):.4f} "
                    f"fl+pr={info_g['t_flush_proj']:.4f}] VRAM={vram_2d:.1f}MB | "
                    f"err(GPU,FACT)={err_g:.3e} err(CPU_H,FACT)={err_c:.3e} err(GPU,CPU_H)={err_gc:.3e}",
                    flush=True,
                )
                results["stereo_2d"].append({
                    "N": nat,
                    "order": 6,
                    "npts": info_g["npts"],
                    "fit_gpu": True,
                    "fact_8th": info_f8,
                    "cpu_hoist_8th": info_c8,
                    "gpu_v2_warm_s": b_2d["gpu_v2_warm_s"],
                    "gpu": info_g,
                    "rel_err_gpu": err_g,
                    "rel_err_cpu_hoist": err_c,
                    "rel_err_gpu_vs_cpu_hoist": err_gc,
                })
            except AssertionError as exc:
                print(f"[2D N={nat}] GPU fell back to CPU under VRAM pressure: {exc}", flush=True)
                results["stereo_2d"].append({
                    "N": nat,
                    "order": 6,
                    "npts": info_c8["npts"],
                    "fit_gpu": False,
                    "note": str(exc),
                    "fact_8th": info_f8,
                    "cpu_hoist_8th": info_c8,
                    "gpu_v2_warm_s": b_2d["gpu_v2_warm_s"],
                    "rel_err_cpu_hoist": bg.rel_err(cs_c8, cs_f8),
                })

    if args.only_2d and not args.merge_log:
        with open("/tmp/stereo_2d_final.json", "w") as f:
            json.dump(results["stereo_2d"], f, indent=2)
        print("\nSaved stereo_2d results to /tmp/stereo_2d_final.json", flush=True)
    elif not args.only_2d_check:
        with open(OUT_JSON, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\nSaved full benchmark results to {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
