"""
part0_critical_point.py — High-precision equilibrium 3D-Ising critical point
determination across N = 16, 18, 20, 26, 32, 36 bipartite square tori for:
  - Model A: Pure 2D PXP (V2 = 0, V3 = 0)
  - Model B: 2D PXP + R_b/a=1.2 NNN vdW tail (V2 = 0.373248, V3 = 0)
  - Model B3: 2D PXP + R_b/a=1.2 NNN+N3 tail (V2 = 0.373248, V3 = 0.046656)
  - Plus an exact N=16 soft-blockade full-vdW (R_b/a=1.2) reconciliation check
    comparing against Samajdar et al. (2020) delta_c/Omega ~ 1.15.

Observables computed at each (N, delta):
  - Ground-state energy per site e0 = E0/N
  - Gap Delta_E = E0(pi,pi,A1) - E0(0,A1) and scaled gap L * Delta_E (z = 1)
  - Second gap Delta_E2 = E1(0,A1) - E0(0,A1)
  - Staggered order parameter <M_stag^2>, <M_stag^4>, and Binder cumulant
    U4 = 1 - <M_stag^4> / (3 <M_stag^2>^2) (3D Ising torus U4* ~ 0.465)
  - Ground-state fidelity susceptibility chi_F / N
  - Symmetry-broken initial staggered magnetization M_init = <GS_0|M_stag|GS_P>
"""

import os
import json
import time
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
from pxp2d_lib import SquarePXP, V2_RB12, V3_RB12, make_square_torus, _build_sectors_numba, _binsearch, _canonicalize, popcount64
import numba as nb

NU_3D_ISING = 0.629971  # Kos et al. (2016) conformal bootstrap


def scan_critical_point(sys, delta_grid, V2=0.0, V3=0.0, eps=2.5e-3):
    """Scan equilibrium critical diagnostics along delta_grid."""
    N = sys.N
    L = sys.L
    ms2_diag = sys.ms0 ** 2
    ms4_diag = sys.ms0 ** 4
    rows = []
    v0_prev = None
    vP_prev = None

    for d in delta_grid:
        ev0, ec0 = sys.ground_state("0", d, V2=V2, V3=V3, k=2, v0=v0_prev)
        evP, ecP = sys.ground_state("P", d, V2=V2, V3=V3, k=1, v0=vP_prev)
        gs0 = ec0[:, 0]
        gsP = ecP[:, 0]
        v0_prev = gs0
        vP_prev = gsP

        # Fidelity susceptibility via centered 2-point overlap at d +/- eps
        _, ec_m = sys.ground_state("0", d - eps, V2=V2, V3=V3, k=1, v0=gs0)
        _, ec_p = sys.ground_state("0", d + eps, V2=V2, V3=V3, k=1, v0=gs0)
        ov = abs(float(np.dot(ec_m[:, 0], ec_p[:, 0])))
        ov = min(1.0, ov)
        # |<psi(d-eps)|psi(d+eps)>| = 1 - (1/2) chi_F (2 eps)^2 = 1 - 2 eps^2 chi_F
        chi_per_site = (1.0 - ov) / (2.0 * eps * eps * N)

        p0_sq = gs0 * gs0
        m2 = float(np.dot(p0_sq, ms2_diag))
        m4 = float(np.dot(p0_sq, ms4_diag))
        u4 = 1.0 - m4 / (3.0 * m2 * m2) if m2 > 1e-14 else 0.0
        n_avg = float(np.dot(p0_sq, sys.n0)) / N
        _, _, m_sb = sys.align_sb_ground_state(gs0, gsP)

        rows.append({
            "delta": float(d),
            "e0": float(ev0[0] / N),
            "gap_pipi": float(evP[0] - ev0[0]),
            "L_gap_pipi": float(L * (evP[0] - ev0[0])),
            "gap_01": float(ev0[1] - ev0[0]),
            "L_gap_01": float(L * (ev0[1] - ev0[0])),
            "m2": m2,
            "u4": float(u4),
            "chi_N": float(chi_per_site),
            "n_avg": n_avg,
            "m_sb": float(m_sb),
        })

    # Parabolic peak refinement for chi_N
    chis = np.array([r["chi_N"] for r in rows])
    ds = np.array([r["delta"] for r in rows])
    idx = int(np.argmax(chis))
    if 0 < idx < len(ds) - 1:
        x0, x1, x2 = ds[idx - 1], ds[idx], ds[idx + 1]
        y0, y1, y2 = chis[idx - 1], chis[idx], chis[idx + 1]
        denom = (y0 - 2 * y1 + y2)
        if abs(denom) > 1e-14:
            dc_chi = float(x1 + 0.5 * (x1 - x0) * (y0 - y2) / denom)
            chi_max = float(y1 - 0.125 * (y0 - y2) ** 2 / denom)
        else:
            dc_chi, chi_max = float(x1), float(y1)
    else:
        dc_chi, chi_max = float(ds[idx]), float(chis[idx])

    return {
        "N": N,
        "L": L,
        "dim0": sys.dim0,
        "dimP": sys.dimP,
        "dc_chi": dc_chi,
        "chi_max": chi_max,
        "scan": rows,
    }


def find_crossing(scan1, scan2, key):
    """Find linear-interpolated crossing delta where scan1[key] == scan2[key]."""
    d1 = np.array([r["delta"] for r in scan1])
    y1 = np.array([r[key] for r in scan1])
    d2 = np.array([r["delta"] for r in scan2])
    y2 = np.array([r[key] for r in scan2])
    # Interpolate onto common fine grid
    lo = max(d1[0], d2[0])
    hi = min(d1[-1], d2[-1])
    grid = np.linspace(lo, hi, 2001)
    diff = np.interp(grid, d1, y1) - np.interp(grid, d2, y2)
    crossings = []
    for i in range(len(grid) - 1):
        if diff[i] == 0.0:
            crossings.append((float(grid[i]), float(np.interp(grid[i], d1, y1))))
        elif diff[i] * diff[i + 1] < 0.0:
            frac = abs(diff[i]) / (abs(diff[i]) + abs(diff[i + 1]))
            dc = float(grid[i] + frac * (grid[i + 1] - grid[i]))
            yc = float(np.interp(dc, d1, y1))
            crossings.append((dc, yc))
    return crossings


def extrapolate_dc(N_list, dc_list):
    """Fit dc(L) = dc_inf + a * L^{-1/nu} (3D Ising) and return estimate + fit uncertainty."""
    Ls = np.sqrt(np.array(N_list, dtype=np.float64))
    xs = Ls ** (-1.0 / NU_3D_ISING)
    ys = np.array(dc_list, dtype=np.float64)
    # Full fit and leave-smallest-out fit for systematic error bar
    c_all = np.polyfit(xs, ys, 1)
    c_hi = np.polyfit(xs[1:], ys[1:], 1)
    c_top3 = np.polyfit(xs[-3:], ys[-3:], 1) if len(xs) >= 3 else c_all
    dc_inf = float(c_hi[1])
    err = float(max(abs(c_all[1] - c_hi[1]), abs(c_top3[1] - c_hi[1])))
    return {
        "dc_inf": dc_inf,
        "err_sys": err,
        "dc_inf_all": float(c_all[1]),
        "dc_inf_top3": float(c_top3[1]),
        "slope_hi": float(c_hi[0]),
    }


@nb.njit
def _build_full_vdw_sector0(reps, orbs, N, dist_mat, Rb_a, perms, chi_pipi):
    D = len(reps)
    n_arr = np.empty(D, dtype=np.float64)
    v_arr = np.empty(D, dtype=np.float64)
    ms_arr = np.empty(D, dtype=np.float64)
    rows = np.empty(D * N, dtype=np.int32)
    cols = np.empty(D * N, dtype=np.int32)
    vals = np.empty(D * N, dtype=np.float64)
    ptr = 0
    for r in range(D):
        s = reps[r]
        n_arr[r] = float(popcount64(s))
        vsum = 0.0
        for i in range(N):
            if (s >> i) & 1:
                for j in range(i + 1, N):
                    if (s >> j) & 1:
                        vsum += (Rb_a / dist_mat[i, j]) ** 6
        v_arr[r] = vsum
        for i in range(N):
            s2 = s ^ (np.int64(1) << i)
            rep2, _ = _canonicalize(s2, perms, chi_pipi)
            c = _binsearch(reps, rep2)
            if c >= 0:
                rows[ptr] = c
                cols[ptr] = r
                vals[ptr] = 0.5 * np.sqrt(orbs[r] / orbs[c])
                ptr += 1
    return rows[:ptr], cols[:ptr], vals[:ptr], n_arr, v_arr


def check_soft_vdw_N16(Rb_a=1.2):
    """Exact N=16 (4x4) soft-blockade full vdW check to reconcile Samajdar et al. delta_c ~ 1.15."""
    geo = make_square_torus(4, 0)
    N = 16
    pts = geo["pts"]
    # Minimum-image torus Euclidean distance matrix
    dist_mat = np.zeros((N, N), dtype=np.float64)
    for i, (xi, yi) in enumerate(pts):
        for j, (xj, yj) in enumerate(pts):
            if i == j:
                continue
            dx = abs(xi - xj)
            dy = abs(yi - yj)
            dx = min(dx, 4 - dx)
            dy = min(dy, 4 - dy)
            dist_mat[i, j] = np.sqrt(dx * dx + dy * dy)
    all_states = np.arange(1 << N, dtype=np.int64)
    reps0, orb0, _, _ = _build_sectors_numba(all_states, geo["perms"], geo["chi_pipi"])
    r0, c0, v0, n0, v_arr = _build_full_vdw_sector0(
        reps0, orb0, N, dist_mat, Rb_a, geo["perms"], geo["chi_pipi"]
    )
    HX0 = csr_matrix((v0, (r0, c0)), shape=(len(reps0), len(reps0)))
    subA_mask = sum((1 << i) for i in range(16) if geo["sublat"][i] == 0)
    ms2 = np.array([((2 * bin(int(s) & subA_mask).count("1") - bin(int(s)).count("1")) / 16.0) ** 2 for s in reps0])
    ms4 = ms2 ** 2

    deltas = np.linspace(0.4, 2.0, 33)
    eps = 2.5e-3
    chis = []
    u4s = []
    vprev = None
    for d in deltas:
        H = HX0 + diags(v_arr - d * n0, format="csr")
        _, ec = eigsh(H, k=1, which="SA", tol=1e-12, v0=vprev)
        gs = ec[:, 0]
        vprev = gs
        _, ecm = eigsh(HX0 + diags(v_arr - (d - eps) * n0, format="csr"), k=1, which="SA", tol=1e-12, v0=gs)
        _, ecp = eigsh(HX0 + diags(v_arr - (d + eps) * n0, format="csr"), k=1, which="SA", tol=1e-12, v0=gs)
        ov = min(1.0, abs(float(np.dot(ecm[:, 0], ecp[:, 0]))))
        chis.append((1.0 - ov) / (2.0 * eps * eps * N))
        p = gs * gs
        m2 = float(np.dot(p, ms2))
        m4 = float(np.dot(p, ms4))
        u4s.append(1.0 - m4 / (3.0 * m2 * m2))
    idx = int(np.argmax(chis))
    return {
        "N": 16,
        "Rb_a": Rb_a,
        "dim0_full_2N": int(len(reps0)),
        "dc_chi_soft_vdw": float(deltas[idx]),
        "chi_max": float(chis[idx]),
        "u4_at_peak": float(u4s[idx]),
        "deltas": [float(x) for x in deltas],
        "chi_N": [float(x) for x in chis],
        "u4": [float(x) for x in u4s],
    }


def main():
    t0 = time.time()
    sizes = [16, 18, 20, 26, 32, 36]
    systems = {}
    for N in sizes:
        ts = time.time()
        systems[N] = SquarePXP(N, keep_full_states=False)
        print(f"Built N={N} (full_dim={systems[N].full_dim}, dim0={systems[N].dim0}, dimP={systems[N].dimP}) in {time.time()-ts:.2f}s")

    models = {
        "ModelA_purePXP": {"V2": 0.0, "V3": 0.0, "grid": np.linspace(-0.40, 0.25, 27)},
        "ModelB_V2_Rb12": {"V2": V2_RB12, "V3": 0.0, "grid": np.linspace(0.25, 0.95, 29)},
        "ModelB3_V2V3_Rb12": {"V2": V2_RB12, "V3": V3_RB12, "grid": np.linspace(0.35, 1.05, 29)},
    }

    out = {"sizes": sizes, "models": {}}
    for mname, cfg in models.items():
        print(f"\n=== Equilibrium Critical Point Scan: {mname} (V2={cfg['V2']:.6f}, V3={cfg['V3']:.6f}) ===")
        mres = {"V2": cfg["V2"], "V3": cfg["V3"], "by_N": {}, "u4_crossings": {}, "Lgap_crossings": {}}
        ns_used = sizes if mname != "ModelB3_V2V3_Rb12" else [16, 18, 20, 26, 32]
        dc_list = []
        for N in ns_used:
            ts = time.time()
            res = scan_critical_point(systems[N], cfg["grid"], V2=cfg["V2"], V3=cfg["V3"])
            mres["by_N"][str(N)] = res
            dc_list.append(res["dc_chi"])
            # Evaluate U4 and m_sb at dc_chi
            ds = np.array([r["delta"] for r in res["scan"]])
            u4_c = float(np.interp(res["dc_chi"], ds, [r["u4"] for r in res["scan"]]))
            lg_c = float(np.interp(res["dc_chi"], ds, [r["L_gap_pipi"] for r in res["scan"]]))
            msb_c = float(np.interp(res["dc_chi"], ds, [r["m_sb"] for r in res["scan"]]))
            print(
                f"  N={N:2d} (L={res['L']:.2f}): dc_chi={res['dc_chi']:+.4f}, chi_max={res['chi_max']:.3f}, "
                f"U4(dc)={u4_c:.4f}, L*gap(dc)={lg_c:.4f}, m_sb(dc)={msb_c:.4f} [{time.time()-ts:.2f}s]"
            )

        # Pairwise U4 and L*gap crossings across adjacent sizes
        for i in range(len(ns_used) - 1):
            N1, N2 = ns_used[i], ns_used[i + 1]
            c_u4 = find_crossing(mres["by_N"][str(N1)]["scan"], mres["by_N"][str(N2)]["scan"], "u4")
            c_lg = find_crossing(mres["by_N"][str(N1)]["scan"], mres["by_N"][str(N2)]["scan"], "L_gap_pipi")
            mres["u4_crossings"][f"{N1}-{N2}"] = c_u4
            mres["Lgap_crossings"][f"{N1}-{N2}"] = c_lg
            print(f"  Crossing {N1}-{N2}: U4={c_u4}, L*gap={c_lg}")

        extrap = extrapolate_dc(ns_used, dc_list)
        mres["extrap_chi"] = extrap
        print(f"  => 3D-Ising FSS extrap dc_chi(inf) = {extrap['dc_inf']:+.4f} +/- {extrap['err_sys']:.4f} (top3={extrap['dc_inf_top3']:+.4f})")
        out["models"][mname] = mres

    print("\n=== Soft-blockade full vdW N=16 (R_b/a = 1.2) reconciliation ===")
    soft = check_soft_vdw_N16(1.2)
    out["soft_vdw_N16"] = soft
    print(f"  N=16 full 2^16 (dim0={soft['dim0_full_2N']}): dc_chi_soft_vdw = {soft['dc_chi_soft_vdw']:+.3f} (chi_max={soft['chi_max']:.3f}, U4={soft['u4_at_peak']:.3f})")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_part0_critical.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
