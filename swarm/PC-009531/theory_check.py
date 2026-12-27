#!/usr/bin/env python3
"""Phase 1: Exact 2D periodic Eshelby kernel, Westergaard-PBC theory,
single-pass vs multi-pass tip stress, and finite-width factor c_w.
"""
import os
import json
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np


def eshelby_kernel(L, mode="picard", beta=1.0):
    """Return real-space Eshelby propagator G(x, y) normalized so G(0, 0) = -1,
    plus self_factor = |G_raw(0, 0)| (actual self-stress drop per unit bare drop).
    mode='continuum': q_a = 2*pi*m/L (m in -L/2..L/2-1, Nyquist symmetrized)
    mode='picard':    q_a = 2*sin(pi*m/L) (exact discrete finite-diff force balance)
    mode='picard_central': q_a = sin(2*pi*m/L) (central-diff)
    """
    m = np.fft.fftfreq(L) * L  # integer wavevectors
    mx, my = np.meshgrid(m, m, indexing="ij")
    if mode == "continuum":
        qx = 2.0 * np.pi * mx / L
        qy = 2.0 * np.pi * my / L
        q2 = qx * qx + qy * qy
        Ghat = np.zeros((L, L), dtype=np.float64)
        nz = q2 > 0
        Ghat[nz] = -beta * 4.0 * (qx[nz] ** 2) * (qy[nz] ** 2) / (q2[nz] ** 2)
        if L % 2 == 0:
            # Make real-space strictly symmetric under x<->y and x->-x
            Ghat[L // 2, :] = Ghat[L // 2, :]
    elif mode == "picard":
        qx = 2.0 * np.sin(np.pi * mx / L)
        qy = 2.0 * np.sin(np.pi * my / L)
        q2 = qx * qx + qy * qy
        Ghat = np.zeros((L, L), dtype=np.float64)
        nz = q2 > 0
        Ghat[nz] = -beta * 4.0 * (qx[nz] ** 2) * (qy[nz] ** 2) / (q2[nz] ** 2)
    elif mode == "picard_fd_staggered":
        # Exact Picard 2004 Eq.(14) staggered finite-diff propagator
        # Uses cos(kx)-1 etc., equivalent to 2*sin(k/2) for both derivatives
        # Wait: Picard 2004 Eq. (14) uses k_x = 2*sin(q_x/2), which gives
        # Ghat = -4*(1-cos qx)*(1-cos qy) / (2 - cos qx - cos qy)^2
        # which equals -4*sin^2(qx/2)*sin^2(qy/2) / (sin^2(qx/2)+sin^2(qy/2))^2!
        sx = np.sin(np.pi * mx / L) ** 2
        sy = np.sin(np.pi * my / L) ** 2
        s2 = sx + sy
        Ghat = np.zeros((L, L), dtype=np.float64)
        nz = s2 > 0
        Ghat[nz] = -beta * 4.0 * sx[nz] * sy[nz] / (s2[nz] ** 2)
    else:
        raise ValueError(mode)
    G_raw = np.fft.ifft2(Ghat).real
    self_factor = -G_raw[0, 0]
    G = G_raw / self_factor  # normalized: G(0, 0) = -1
    return G, self_factor, G_raw


def solve_constant_traction_band(G, lb, w=1, dSigma=1.0):
    """Solve sum_{j in band} G(r_i - r_j) gamma_p(r_j) = -dSigma for i in band.
    Band occupies x in [0, lb-1], y in [0, w-1].
    Returns slip array (lb, w), macro drop (in units of actual self-drop sum),
    and tip stress profile ahead of right tip on center row y0 = w//2.
    """
    L = G.shape[0]
    xs = np.arange(lb)
    ys = np.arange(w)
    pts = [(x, y) for y in ys for x in xs]
    n = len(pts)
    M = np.empty((n, n), dtype=np.float64)
    px = np.array([p[0] for p in pts])
    py = np.array([p[1] for p in pts])
    dx = (px[:, None] - px[None, :]) % L
    dy = (py[:, None] - py[None, :]) % L
    M = G[dx, dy]
    # M is symmetric negative definite (since Ghat <= 0 and not all band sites wrap)
    rhs = -dSigma * np.ones(n)
    gp = np.linalg.solve(M, rhs)
    gp_grid = gp.reshape(w, lb).T  # shape (lb, w)
    # Stress transferred to right tip row y0 = w//2 at r = 1..max_r
    y0 = w // 2
    max_r = min(L // 2 - lb // 2, 60)
    rs = np.arange(1, max_r + 1)
    tip_stress = np.zeros(len(rs))
    for k, r in enumerate(rs):
        rx = (lb - 1 + r) % L
        dx_r = (rx - px) % L
        dy_r = (y0 - py) % L
        tip_stress[k] = G[dx_r, dy_r] @ gp
    # Off-axis stress at r_off for angular check
    return gp_grid, rs, tip_stress, gp.sum()


def main():
    out = {}

    print("=== 1. Kernel verification & discretization comparison ===")
    k_summary = {}
    for mode in ["continuum", "picard"]:
        for L in [128, 256, 512, 1024]:
            G, sf, _ = eshelby_kernel(L, mode=mode, beta=1.0)
            row_err = float(np.max(np.abs(G.sum(axis=0))))
            col_err = float(np.max(np.abs(G.sum(axis=1))))
            s_inf_1 = float(G[1 : L // 2, 0].sum() + 0.5 * G[L // 2, 0])
            asymp_ratio = float(G[20, 0] * (20**2) / (2.0 / np.pi))
            k_summary[f"{mode}_L{L}"] = {
                "self_factor": sf,
                "row_sum_err": row_err,
                "col_sum_err": col_err,
                "G10": float(G[1, 0]),
                "G20": float(G[2, 0]),
                "G30": float(G[3, 0]),
                "G11": float(G[1, 1]),
                "G20_over_2overpi_r2": asymp_ratio,
                "s_inf_1": s_inf_1,
            }
            print(
                f"  {mode:9s} L={L:4d}: self={sf:.6f} G(1,0)={G[1,0]:.5f} "
                f"G(2,0)={G[2,0]:.5f} G(1,1)={G[1,1]:.5f} "
                f"r2*G(20)/(2/pi)={asymp_ratio:.5f} s_inf(1)={s_inf_1:.6f} sum_err={row_err:.1e}"
            )
    out["kernel"] = k_summary

    print("\n=== 2. Single-pass strip stress s_inf^(1)(r; w) (L=512, picard) ===")
    G512, sf512, _ = eshelby_kernel(512, mode="picard", beta=1.0)
    Gcont, _, _ = eshelby_kernel(512, mode="continuum", beta=1.0)
    sp_out = {}
    for w in [1, 3, 5, 7, 11]:
        h = w // 2
        lb = 200
        vals = {}
        for r in [1, 2, 3, 5, 8, 12, 20]:
            s = 0.0
            for dy in range(-h, h + 1):
                s += G512[r : r + lb, dy % 512].sum()
            vals[r] = float(s)
        # Peak over r=1..40
        all_r = [
            float(sum(G512[r : r + lb, dy % 512].sum() for dy in range(-h, h + 1)))
            for r in range(1, 41)
        ]
        rmax = int(np.argmax(all_r) + 1)
        smax = float(max(all_r))
        cont = [float(sum(Gcont[r : r+lb, dy % 512].sum() for dy in range(-h,h+1)))
                for r in range(1, 41)]
        sp_out[str(w)] = {"vals": vals, "r_max": rmax, "s_max": smax,
                          "continuum_s_max": max(cont),
                          "continuum_r_max": int(np.argmax(cont)+1)}
        print(
            f"  w={w:2d}: s(r=1)={vals[1]:.4f}, s(r=2)={vals[2]:.4f}, "
            f"s(r=5)={vals[5]:.4f}, peak={smax:.4f} at r={rmax} (2/pi={2/np.pi:.4f})"
        )
    out["single_pass"] = sp_out

    print("\n=== 3. Exact multi-pass constant-traction band vs Westergaard-PBC ===")
    mp_out = {}
    for mode in ["continuum", "picard"]:
        for L in [256, 512, 1024]:
            G, sf, _ = eshelby_kernel(L, mode=mode, beta=1.0)
            rows = []
            for lb in [8, 16, 32, 64, 128, 256]:
                if lb >= L // 2 + 1:
                    continue
                gp, rs, tip, sum_gp = solve_constant_traction_band(G, lb, w=1, dSigma=1.0)
                a = 0.5 * lb
                # Westergaard-PBC prediction for stress at x = a + r - 0.5
                x_eff = a + rs - 0.5
                west = np.sin(np.pi * x_eff / L) / np.sqrt(
                    np.sin(np.pi * x_eff / L) ** 2 - np.sin(np.pi * a / L) ** 2
                ) - 1.0
                # K_II / sqrt(2*pi*r) prediction (r = rs - 0.5)
                KII = np.sqrt(L * np.tan(np.pi * a / L))
                asympt = KII / np.sqrt(2.0 * np.pi * rs)
                # Macro plastic slip integral sum(gp_bare)/L^2 vs (1/pi) ln sec(pi a/L)
                slip_num = float((sum_gp / sf) / (L * L))
                slip_th = float(-np.log(np.cos(np.pi * a / L)) / np.pi)
                # Discrete tip factor c_1 = tip[0] / sqrt(L/2 * tan(pi*a/L) / (pi/2)) = tip[0] / sqrt(a_eff)
                a_eff = (L / np.pi) * np.tan(np.pi * a / L)
                c1 = float(tip[0] / np.sqrt(a_eff))
                c5 = float(tip[4] * np.sqrt(5.0 / a_eff))
                rows.append({
                    "lb": lb,
                    "tip_r1": float(tip[0]),
                    "tip_r5": float(tip[4]),
                    "west_r5": float(west[4]),
                    "tip_r10": float(tip[9]),
                    "west_r10": float(west[9]),
                    "c1": c1,
                    "c5_sqrt5": c5,
                    "gp_center": float(gp[lb // 2, 0] / sf),
                    "gp_center_th": float((L / np.pi) * np.arccosh(1.0 / np.cos(np.pi * a / L))),
                    "slip_num": slip_num,
                    "slip_th": slip_th,
                    "slip_ratio": slip_num / slip_th,
                })
                if L == 512 and mode == "picard":
                    print(
                        f"  picard L=512 lb={lb:3d}: tip(1)={tip[0]:.4f} c1={c1:.5f} | "
                        f"tip(5)={tip[4]:.4f} vs west={west[4]:.4f} | "
                        f"tip(10)={tip[9]:.4f} vs west={west[9]:.4f} | "
                        f"slip/th={slip_num/slip_th:.5f} | gp0/th={rows[-1]['gp_center']/rows[-1]['gp_center_th']:.5f}"
                    )
            mp_out[f"{mode}_L{L}"] = rows
    # Print c1 convergence across mode and L at lb=64, 128
    print("\n  c1 convergence (lb=64, 128):")
    for mode in ["continuum", "picard"]:
        for L in [256, 512, 1024]:
            r64 = [r for r in mp_out[f"{mode}_L{L}"] if r["lb"] == 64][0]
            r128 = [r for r in mp_out[f"{mode}_L{L}"] if r["lb"] == 128][0]
            print(
                f"    {mode:9s} L={L:4d}: c1(64)={r64['c1']:.5f} c1(128)={r128['c1']:.5f} "
                f"slip/th(64)={r64['slip_ratio']:.5f} slip/th(128)={r128['slip_ratio']:.5f}"
            )
    out["multi_pass_w1"] = mp_out

    print("\n=== 4. Finite-width multi-pass tip factor c_w (L=512, picard) ===")
    fw_out = {}
    for w in [1, 2, 3, 5, 7]:
        rows = []
        for lb in [16, 32, 64, 128]:
            if w * lb > 1000:
                continue
            gp, rs, tip, sum_gp = solve_constant_traction_band(G512, lb, w=w, dSigma=1.0)
            a = 0.5 * lb
            a_eff = (512.0 / np.pi) * np.tan(np.pi * a / 512.0)
            cw_r1 = float((tip[0]+1.) * np.sqrt(w / a_eff))
            cw_max = float((np.max(tip)+1.) * np.sqrt(w / a_eff))
            rmax = int(np.argmax(tip) + 1)
            # Compare total bare slip against the thin-band reference in §1.
            slip_num = float(sum_gp / (sf512 * 512.0 * 512.0))
            slip_th = float(-np.log(np.cos(np.pi * a / 512.0)) / np.pi)
            rows.append({
                "lb": lb,
                "tip_r1": float(tip[0]),
                "tip_max": float(np.max(tip)),
                "r_max": rmax,
                "cw_r1": cw_r1,
                "cw_max": cw_max,
                "tip_r10": float(tip[9]),
                "slip_ratio": slip_num / slip_th,
            })
        fw_out[str(w)] = rows
        last = rows[-1]
        print(
            f"  w={w}: lb={last['lb']:3d} tip(1)={last['tip_r1']:.4f} tip_max={last['tip_max']:.4f}(r={last['r_max']}) "
            f"c_w(r=1)={last['cw_r1']:.5f} c_w(max)={last['cw_max']:.5f} tip(10)={last['tip_r10']:.4f} slip/th={last['slip_ratio']:.4f}"
        )
    out["finite_width"] = fw_out

    print("\n=== 5. Exact Westergaard-PBC angular field ahead of tip (L=1024, lb=256, r=20, w=1) ===")
    _, _, Graw1024 = eshelby_kernel(1024, mode="picard", beta=1.0)
    px = np.arange(256)
    gp256 = np.linalg.solve(-Graw1024[(px[:, None] - px[None, :]) % 1024, 0], np.ones(256))
    a_h = 128.0
    ang_out = []
    for deg in [0, 15, 30, 45, 60, 63, 65, 75, 90, 120, 125, 135, 140]:
        th = np.deg2rad(deg)
        tx = int(round(255.5 + 20.0 * np.cos(th)))
        ty = int(round(20.0 * np.sin(th)))
        val = float(Graw1024[(tx - px) % 1024, ty % 1024] @ gp256)
        z = (tx - 127.5) + 1j * ty
        s = np.sin(np.pi * z / 1024.0)
        c = np.cos(np.pi * z / 1024.0)
        sa = np.sin(np.pi * a_h / 1024.0)
        denom = np.sqrt(s * s - sa * sa)
        if np.real(s / denom) < 0:
            denom = -denom
        Z = s / denom
        Zp = -(np.pi / 1024.0) * c * sa * sa / (denom ** 3)
        west = float(np.real(Z) - ty * np.imag(Zp) - 1.0)
        r_act = float(np.hypot(tx - 255.5, ty))
        th_act = float(np.rad2deg(np.arctan2(ty, tx - 255.5)))
        ang_out.append({"r": r_act, "deg": th_act, "num": val, "west_pbc": west, "diff": val - west})
        print(f"  r={r_act:5.2f} deg={th_act:6.2f}: num={val:+.4f} west_pbc={west:+.4f} diff={val-west:+.4f}")
    out["angular_field"] = ang_out

    import sys
    out_p = os.path.join(sys.argv[1], "theory_check.json") if len(sys.argv) > 1 else (
        "theory_check.json" if os.path.isfile("theory_check.py") else "work/PC-009531/theory_check.json"
    )
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_p}")


if __name__ == "__main__":
    main()
