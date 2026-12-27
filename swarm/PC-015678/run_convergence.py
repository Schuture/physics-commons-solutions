#!/usr/bin/env python3
"""Convergence study for 3D multiband nonlocal penetration depth of Sr2RuO4.

Tests:
  1. Graded composite Gauss-Legendre FS quadrature: gl=(4,4), (6,6), (8,8), (12,12)
     (production uses (8,8); (12,12) is one full refinement beyond!)
     PLUS independent cross-check against uniform midpoint 256x64 grid!
  2. q-grid cutoff & degree convergence: (q_max, n_q) from (500, 100) to (40000, 320)
     for both specular and diffuse boundary conditions.
  3. Matsubara frequency cutoff factor: nmf = 4, 8, 12, 20, 32.
  4. Exact T=0 self-consistent lambda_L (so lambda(0) = 134.0 nm) vs fixed lambda_L = 134.0 nm.
"""
import json
import os
import time
import numpy as np
from nonlocal_sro import (
    build_fermi_surface, make_q_grid, make_gap_fn,
    eval_K0_exact, eval_K_matsubara, delta_lambda_exact_diff,
    penetration_depth_from_K, gap_temp_factor,
)

HERE = os.path.dirname(os.path.abspath(__file__))


def eval_points(fs, gap_spec, ts, q_max, n_q, n_mats_factor, bc="specular", lam0_nm=134.0):
    qs, ws = make_q_grid(q_max=q_max, n_q=n_q)
    d0 = np.abs(make_gap_fn(gap_spec)(fs["kx"], fs["ky"], fs["kz"], fs["theta"], fs["band_id"]))
    K0 = eval_K0_exact(qs, d0, fs["vy"], fs["weight_k"], lam0_nm=lam0_nm)
    lam0_rat = penetration_depth_from_K(qs, ws, K0, bc=bc)
    out = []
    for t in ts:
        KT = eval_K_matsubara(qs, t * 1.5, d0 * gap_temp_factor(t), fs["vy"], fs["weight_k"],
                              lam0_nm=lam0_nm, n_mats_factor=n_mats_factor)
        out.append(delta_lambda_exact_diff(qs, ws, KT, K0, bc=bc) / lam0_rat)
    return np.array(out), lam0_rat


def main():
    t0 = time.time()
    ts = [0.04, 0.10, 0.20, 0.40, 0.50]
    gaps = {
        "V_R": {"kind": "b1g_cos2th", "gaps_meV": [0.35, 0.35, 0.175]},
        "VVH": {"kind": "band_selective", "types": ["V", "V", "H_sin2"], "gaps_meV": [0.25, 0.25, 0.25]},
        "VxH": {"kind": "b1g_times_sinkz2", "gaps_meV": [0.35, 0.35, 0.35]},
        "VVX": {"kind": "band_selective", "types": ["V", "V", "VxH_cos"], "gaps_meV": [0.28, 0.24, 0.70]},
    }
    results = {"ts": ts, "kmesh": {}, "qgrid": {}, "diffuse_qgrid": {}, "matsubara": {}, "sc_lamL": {}}

    print("=== 1. Graded GL FS mesh convergence + uniform cross-check (3D warped, specular) ===")
    mesh_list = [
        ("GL_4x4", dict(graded=True, gl_th=4, gl_kz=4)),
        ("GL_6x6", dict(graded=True, gl_th=6, gl_kz=6)),
        ("GL_8x8", dict(graded=True, gl_th=8, gl_kz=8)),
        ("GL_12x12", dict(graded=True, gl_th=12, gl_kz=12)),
        ("Unif_128x64", dict(graded=False, n_th=128, n_kz=64)),
    ]
    fs_cache = {}
    for label, kw in mesh_list:
        fs_cache[label] = build_fermi_surface(kz_mode="3d", **kw)
        print(f"  built {label}: nk_total={len(fs_cache[label]['kx'])}, vbar={fs_cache[label]['meta']['vbar_eVA']:.6f}")

    for gname, gspec in gaps.items():
        print(f"--- {gname} ---")
        results["kmesh"][gname] = {}
        rows = []
        for label, _ in mesh_list:
            vals, lrat = eval_points(fs_cache[label], gspec, ts, q_max=8000.0, n_q=200, n_mats_factor=12.0)
            results["kmesh"][gname][label] = {"dl": vals.tolist(), "lam0_rat": float(lrat)}
            rows.append((label, vals, lrat))
        ref = dict((l, v) for l, v, _ in rows)["GL_12x12"]
        for label, vals, lrat in rows:
            print(f"  {label:12s} (lrat={lrat:.5f}): " + " ".join(f"{v:.6f}" for v in vals)
                  + f" | max|d-GL12|={np.max(np.abs(vals - ref)):.2e}")

    print("\n=== 2. (q_max, n_q) convergence (GL_8x8 3D FS, nmf=12) ===")
    fs_p = fs_cache["GL_8x8"]
    q_configs = [(500.0, 100), (2000.0, 140), (4000.0, 180), (8000.0, 200), (20000.0, 260), (40000.0, 320)]
    for gname in ("VVH", "VxH"):
        for bc in ("specular", "diffuse"):
            key_top = "qgrid" if bc == "specular" else "diffuse_qgrid"
            results[key_top][gname] = {}
            print(f"--- {gname} ({bc}) ---")
            rows = []
            for qm, nq in q_configs:
                vals, lrat = eval_points(fs_p, gaps[gname], ts, q_max=qm, n_q=nq, n_mats_factor=12.0, bc=bc)
                key = f"q{int(qm)}_n{nq}"
                results[key_top][gname][key] = {"dl": vals.tolist(), "lam0_rat": float(lrat)}
                rows.append((key, vals))
            ref = rows[-1][1]
            for key, vals in rows:
                print(f"  {key:13s}: " + " ".join(f"{v:.6f}" for v in vals) + f" | max|d-ref|={np.max(np.abs(vals - ref)):.2e}")

    print("\n=== 3. Matsubara cutoff convergence (VVH, GL_8x8, q8000_n200) ===")
    m_rows = []
    for nmf in [4.0, 8.0, 12.0, 20.0, 32.0]:
        vals, _ = eval_points(fs_p, gaps["VVH"], ts, q_max=8000.0, n_q=200, n_mats_factor=nmf)
        results["matsubara"][f"nmf_{int(nmf)}"] = vals.tolist()
        m_rows.append((nmf, vals))
    ref = m_rows[-1][1]
    for nmf, vals in m_rows:
        print(f"  nmf={nmf:4.0f}: " + " ".join(f"{v:.7f}" for v in vals) + f" | max|d-ref|={np.max(np.abs(vals - ref)):.2e}")

    print("\n=== 4. Self-consistent lambda_L (so lambda(0) = 134.0 nm) vs fixed lambda_L = 134.0 nm ===")
    for gname in ("V_R", "VVH", "VxH", "VVX"):
        vals_fix, lrat_fix = eval_points(fs_p, gaps[gname], ts, q_max=8000.0, n_q=200, n_mats_factor=12.0, lam0_nm=134.0)
        lamL = 134.0
        for _ in range(5):
            _, lrat_sc = eval_points(fs_p, gaps[gname], [0.04], q_max=8000.0, n_q=200, n_mats_factor=12.0, lam0_nm=lamL)
            lamL = 134.0 / lrat_sc
        vals_sc, lrat_sc = eval_points(fs_p, gaps[gname], ts, q_max=8000.0, n_q=200, n_mats_factor=12.0, lam0_nm=lamL)
        results["sc_lamL"][gname] = {
            "lamL_nm": float(lamL),
            "lrat_sc": float(lrat_sc),
            "fixed_dl": vals_fix.tolist(),
            "sc_dl": vals_sc.tolist(),
            "max_diff": float(np.max(np.abs(vals_sc - vals_fix))),
        }
        print(f"  {gname:4s}: lamL={lamL:.2f} nm (lrat={lrat_sc:.5f}), max|sc - fix| = {np.max(np.abs(vals_sc - vals_fix)):.5f}")

    out_path = os.path.join(HERE, "convergence_data.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
