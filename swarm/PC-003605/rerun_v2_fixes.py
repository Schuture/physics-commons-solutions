"""Recompute all items flagged by verifier-2 (#49) cleanly and reproducibly:
  1. 1D dark_thresholds & abs_sweep low-loss B_loc using CLARABEL + certified -i*eps shift
     (keeps exact minimum of Newton and CLARABEL certified bounds with Z_min_eig > 0!).
  2. 2D TE real-space (Suite 3B & 3C) using exact transverse plane-wave Gram Im(G0) (0 clipping!).
  3. 2D TM shapes (Suite 5) using exact plane-wave Gram Im(G0) (0 clipping!).
  4. Verify Theorem 4 approximate-feasibility Ohmic loss formula vs exact splitter QCQP.
  5. Remove superseded eta=1.9999 'thm1_1d_witness' entry from suite_polish.json.
"""
import json, os, sys
import numpy as np
from scipy.linalg import eigh
from scipy.special import hankel1, jv

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
from certified_bounds import (
    sym, asym, solve_dual_certified, solve_dual_clarabel_check, solve_real_power_glob,
    theorem1_diagnostics_and_witness, build_1d_G0, build_disk_blocks,
    build_2d_tm_dda, build_2d_te_dda,
)

K0 = 2.0 * np.pi


def load(n):
    with open(os.path.join(DATA, n)) as f:
        return json.load(f)


def save(n, o):
    with open(os.path.join(DATA, n), "w") as f:
        json.dump(o, f, indent=2)


def main():
    # --- Verify exact 2D TE plane-wave Gram error vs analytical Hankel ---
    L_t, nx_t = 0.80, 6
    h_t = L_t / nx_t
    xs_t = -L_t / 2 + (np.arange(nx_t) + 0.5) * h_t
    X, Y = np.meshgrid(xs_t, xs_t, indexing='ij')
    coords_t = np.column_stack([X.ravel(), Y.ravel()])
    G_te, _ = build_2d_te_dda(coords_t, h_t, K0)
    ev_te = np.linalg.eigvalsh(sym(G_te.imag))
    diff = coords_t[:, None, :] - coords_t[None, :, :]
    r = np.sqrt(diff[..., 0] ** 2 + diff[..., 1] ** 2)
    mask = r > 0; kr = K0 * r[mask]
    J0 = np.real(hankel1(0, kr)); J1 = np.real(hankel1(1, kr))
    c1 = 0.25 * h_t ** 2 * (K0 ** 2 * J0 - (K0 / r[mask]) * J1)
    c2 = 0.25 * h_t ** 2 * (-K0 ** 2 * J0 + (2.0 * K0 / r[mask]) * J1)
    rx, ry = diff[..., 0][mask] / r[mask], diff[..., 1][mask] / r[mask]
    N_t = len(coords_t)
    ex_xx = np.full((N_t, N_t), K0 ** 2 * h_t ** 2 / 8.0)
    ex_xx[mask] = c1 + c2 * rx * rx
    err_te_im = float(np.max(np.abs(G_te.imag[:N_t, :N_t] - ex_xx)) / np.max(np.abs(ex_xx)))
    print(f"[Gram check 2D TE] min_eig(Im G0)={ev_te[0]:.2e}, off/diag max rel err={err_te_im:.2e}")

    # --- 1. Re-solve 1D dark_thresholds & abs_sweep low-loss B_loc with CLARABEL+shift ---
    print("\n=== [1A] 1D DARK THRESHOLDS B_loc (CLARABEL + eigh-certified shift) ===")
    s1 = load("suite1_1d.json")
    for d in s1["dark_thresholds"]:
        chi = d["chi_re"] + 1e-4j
        b = float(np.imag(np.conj(1.0 / chi)))
        for p in d["points"]:
            Lv = p["L"]
            N = 24
            G0, xs, dx, sf, _ = build_1d_G0(Lv, N, K0)
            U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
            s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
            P_pix = [np.eye(N)[j] for j in range(N)]
            cl_a = solve_dual_clarabel_check([U], [s], [1j * K0 * s], [K0 * sym(asym(G0))], P_pix, tol=1e-9)
            cl_b = solve_dual_clarabel_check([U], [s], [np.zeros(N)], [-K0 * b * np.eye(N)], P_pix, tol=1e-9)
            best_l = p["B_loc"]
            zmin_l = p["Zmin_l"]
            for c_res in (cl_a, cl_b):
                if c_res["Z_min_eig"] > 0 and c_res["bound"] < best_l:
                    best_l = c_res["bound"]
                    zmin_l = c_res["Z_min_eig"]
            p["B_loc"] = best_l
            p["Zmin_l"] = zmin_l
            print(f"  chi'={d['chi_re']:.0f} L={Lv:.4f} ({Lv/d['L_dark']:.2f}*Ld): Bg={p['B_glob']:.5f} Bl_cert={best_l:.6f} Bg/Bl={p['B_glob']/best_l:8.1f}x Zmin={zmin_l:.1e}")

    print("\n=== [1B] 1D abs_sweep low-loss B_loc (L=0.5..4.0, chi''=1e-2, 1e-4) ===")
    for r in s1["abs_sweep"]:
        if r["mat"] in ("lowloss_diel", "vlowloss_diel") and r["L"] >= 0.50:
            chi = r["chi_re"] + 1j * r["chi_im"]
            b = float(np.imag(np.conj(1.0 / chi)))
            N = r["N"]
            G0, xs, dx, sf, _ = build_1d_G0(r["L"], N, K0)
            U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
            s = np.sqrt(dx) * sf * np.exp(1j * K0 * xs)
            P_pix = [np.eye(N)[j] for j in range(N)]
            cl_a = solve_dual_clarabel_check([U], [s], [1j * K0 * s], [K0 * sym(asym(G0))], P_pix, tol=1e-9)
            cl_b = solve_dual_clarabel_check([U], [s], [np.zeros(N)], [-K0 * b * np.eye(N)], P_pix, tol=1e-9)
            old_l = r["B_loc"]
            best_l = old_l
            zmin_l = r["Zmin_l"]
            t_info = []
            for lbl, c_res in (("a", cl_a), ("b", cl_b)):
                t_info.append(f"{lbl}:t={c_res.get('t_val', np.nan):.6f},c={c_res['bound']:.6f},eps={c_res.get('shift_eps', 0):.0e}")
                if c_res["Z_min_eig"] > 0 and c_res["bound"] < best_l:
                    best_l = c_res["bound"]
                    zmin_l = c_res["Z_min_eig"]
            r["B_loc"] = best_l
            r["Zmin_l"] = zmin_l
            r["Bg_over_Bl"] = r["B_glob"] / max(best_l, 1e-12)
            r["clar_note"] = "; ".join(t_info)
            print(f"  {r['mat']:13s} L={r['L']:4.2f} N={N}: old={old_l:.5f} -> cert={best_l:.6f} (Bg/Bl={r['Bg_over_Bl']:7.1f}x) [{r['clar_note']}]")
    save("suite1_1d.json", s1)

    # --- 2. Re-run Suite 3B & 3C with exact 2D TE Gram Im(G0) (ZERO clipping!) ---
    print("\n=== [2] 2D TE REAL-SPACE EXACT GRAM (Suite 3B & 3C, ZERO clipping!) ===")
    s3 = load("suite3_2d_te.json")
    s3["realspace_square"] = []
    s3["convergence"] = []
    for L, nx in [(0.20, 6), (0.40, 6), (0.60, 6), (0.80, 6), (1.20, 6)]:
        h = L / nx
        xs = -L / 2 + (np.arange(nx) + 0.5) * h
        X, Y = np.meshgrid(xs, xs, indexing='ij')
        coords = np.column_stack([X.ravel(), Y.ravel()])
        N = len(coords)
        G0, clip = build_2d_te_dda(coords, h, K0)
        d_dip = 0.03
        rd = np.array([-L / 2 - d_dip, 0.0])
        dist = np.linalg.norm(coords - rd[None, :], axis=1)
        H0 = hankel1(0, K0 * dist); H1 = hankel1(1, K0 * dist)
        c1 = (0.25j * h) * (K0 ** 2 * H0 - (K0 / dist) * H1)
        c2 = (0.25j * h) * (-K0 ** 2 * H0 + (2.0 * K0 / dist) * H1)
        rx = (coords[:, 0] - rd[0]) / dist; ry = (coords[:, 1] - rd[1]) / dist
        s = np.concatenate([c1 + c2 * rx * rx, c2 * rx * ry])
        o = (8.0j / K0 ** 2) * np.conj(s)
        O = np.zeros((2 * N, 2 * N), dtype=np.complex128)
        P_pix = [np.concatenate([np.eye(N)[j], np.eye(N)[j]]) for j in range(N)]
        lam_max_G = float(np.linalg.eigvalsh(sym(G0.real))[-1])
        for chi in [(5.0 + 1.0j), (5.0 + 0.1j), (5.0 + 1e-2j), (5.0 + 1e-4j), (-2.0 + 0.1j)]:
            U = np.conj(1.0 / chi) * np.eye(2 * N) - G0.conj().T
            p_sol = np.linalg.solve(np.eye(2 * N) / chi - G0, s)
            p_unif = 1.0 + (8.0 / K0 ** 2) * float(np.imag(np.dot(s, p_sol)))
            bg = solve_dual_certified([U], [s], [o], [O], [np.ones(2 * N)], c0=1.0)
            bl1 = solve_dual_certified([U], [s], [o], [O], P_pix, c0=1.0, psi0=bg["psi"],
                                       barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 0.0), max_iter=150)
            bl2 = solve_dual_certified([U], [s], [o], [O], P_pix, c0=1.0,
                                       barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 0.0), max_iter=150)
            bl_v = min(bg["bound"], bl1["bound"], bl2["bound"])
            rec = {"chi_re": chi.real, "chi_im": chi.imag, "L": L, "nx": nx, "d": d_dip,
                   "lam_max_G": lam_max_G, "min_ev_im_clip": clip,
                   "B_glob": bg["bound"], "B_loc_pix": bl_v, "P_unif": p_unif,
                   "Bg_over_Bl": bg["bound"] / max(bl_v, 1e-12), "Bg_over_Pu": bg["bound"] / max(p_unif, 1e-12),
                   "Zmin_g": bg["Z_min_eig"], "Zmin_l": min(bl1["Z_min_eig"], bl2["Z_min_eig"])}
            s3["realspace_square"].append(rec)
            print(f"  L={L:.2f} chi={str(chi):11s}: Bg={bg['bound']:10.3f} Bl={bl_v:10.3f} Pu={p_unif:7.3f} Bg/Bl={rec['Bg_over_Bl']:8.2f} lamG={lam_max_G:.3f}")

    # Suite 3C convergence (L=0.80, d=0.05, chi=5+1e-2j, nx=4,6,8, and d=0.03 nx=6,8!)
    L, d_dip, chi_t = 0.80, 0.05, 5.0 + 1e-2j
    for nx in [4, 6, 8]:
        h = L / nx
        xs = -L / 2 + (np.arange(nx) + 0.5) * h
        X, Y = np.meshgrid(xs, xs, indexing='ij')
        coords = np.column_stack([X.ravel(), Y.ravel()])
        N = len(coords)
        G0, clip = build_2d_te_dda(coords, h, K0)
        rd = np.array([-L / 2 - d_dip, 0.0])
        dist = np.linalg.norm(coords - rd[None, :], axis=1)
        H0 = hankel1(0, K0 * dist); H1 = hankel1(1, K0 * dist)
        c1 = (0.25j * h) * (K0 ** 2 * H0 - (K0 / dist) * H1)
        c2 = (0.25j * h) * (-K0 ** 2 * H0 + (2.0 * K0 / dist) * H1)
        rx = (coords[:, 0] - rd[0]) / dist; ry = (coords[:, 1] - rd[1]) / dist
        s = np.concatenate([c1 + c2 * rx * rx, c2 * rx * ry])
        o = (8.0j / K0 ** 2) * np.conj(s)
        O = np.zeros((2 * N, 2 * N), dtype=np.complex128)
        U = np.conj(1.0 / chi_t) * np.eye(2 * N) - G0.conj().T
        P_4 = []
        bx = np.floor((coords[:, 0] + L / 2) / L * 4).clip(0, 3).astype(int)
        by = np.floor((coords[:, 1] + L / 2) / L * 4).clip(0, 3).astype(int)
        for i in range(4):
            for j in range(4):
                v = ((bx == i) & (by == j)).astype(float)
                if v.sum() > 0:
                    P_4.append(np.concatenate([v, v]))
        bg = solve_dual_certified([U], [s], [o], [O], [np.ones(2 * N)], c0=1.0)
        bl = solve_dual_certified([U], [s], [o], [O], P_4, c0=1.0,
                                  barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 0.0), max_iter=120)
        p_sol = np.linalg.solve(np.eye(2 * N) / chi_t - G0, s)
        p_unif = 1.0 + (8.0 / K0 ** 2) * float(np.imag(np.dot(s, p_sol)))
        print(f"  [3C L=0.80 d=0.05] nx={nx}: Bg={bg['bound']:10.3f} Bl_16={min(bg['bound'], bl['bound']):10.3f} Pu={p_unif:.4f}")
        s3["convergence"].append({"L": L, "d": d_dip, "nx": nx, "N": N, "B_glob": bg["bound"], "B_loc_16": min(bg["bound"], bl["bound"]), "P_unif": p_unif, "min_ev_im_clip": clip})
    save("suite3_2d_te.json", s3)

    # Also update 2d_te_fine_check (d=0.03, nx=6,8, chi=5+1e-2j) in suite_polish.json with exact Gram!
    sp = load("suite_polish.json")
    te_fine = []
    for nx in [6, 8]:
        L, d_dip, chi_t = 0.80, 0.03, 5.0 + 1e-2j
        h = L / nx
        xs = -L / 2 + (np.arange(nx) + 0.5) * h
        X, Y = np.meshgrid(xs, xs, indexing='ij')
        coords = np.column_stack([X.ravel(), Y.ravel()])
        N = len(coords)
        G0, clip = build_2d_te_dda(coords, h, K0)
        rd = np.array([-L / 2 - d_dip, 0.0])
        dist = np.linalg.norm(coords - rd[None, :], axis=1)
        H0 = hankel1(0, K0 * dist); H1 = hankel1(1, K0 * dist)
        c1 = (0.25j * h) * (K0 ** 2 * H0 - (K0 / dist) * H1)
        c2 = (0.25j * h) * (-K0 ** 2 * H0 + (2.0 * K0 / dist) * H1)
        rx = (coords[:, 0] - rd[0]) / dist; ry = (coords[:, 1] - rd[1]) / dist
        s = np.concatenate([c1 + c2 * rx * rx, c2 * rx * ry])
        o = (8.0j / K0 ** 2) * np.conj(s)
        O = np.zeros((2 * N, 2 * N), dtype=np.complex128)
        U = np.conj(1.0 / chi_t) * np.eye(2 * N) - G0.conj().T
        P_pix = [np.concatenate([np.eye(N)[j], np.eye(N)[j]]) for j in range(N)]
        bg = solve_dual_certified([U], [s], [o], [O], [np.ones(2 * N)], c0=1.0)
        bl = solve_dual_certified([U], [s], [o], [O], P_pix, c0=1.0,
                                  barrier_schedule=(1e0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-6, 1e-8, 0.0), max_iter=150)
        p_sol = np.linalg.solve(np.eye(2 * N) / chi_t - G0, s)
        pu = 1.0 + (8.0 / K0 ** 2) * float(np.imag(np.dot(s, p_sol)))
        print(f"  [TE fine d=0.03] nx={nx}: Bg={bg['bound']:.3f} Bl_pix={min(bg['bound'], bl['bound']):.3f} Pu={pu:.3f} Bg/Bl={bg['bound']/min(bg['bound'],bl['bound']):.2f}")
        te_fine.append({"nx": nx, "h": h, "B_glob": bg["bound"], "B_loc_pix": min(bg["bound"], bl["bound"]), "P_unif": pu, "clip": clip})
    sp["2d_te_fine_check"] = te_fine
    # Remove superseded eta=1.9999 witness!
    if "thm1_1d_witness" in sp:
        del sp["thm1_1d_witness"]

    # --- 3. Re-run Suite 5 (shapes) with exact 2D TM Gram Im(G0) (ZERO clipping!) ---
    print("\n=== [3] 2D TM SHAPES EXACT GRAM (Suite 5, ZERO clipping!) ===")
    s5 = load("suite5_shapes.json")
    s5["rows"] = []
    for shape in ["square", "strip_broad", "strip_endfire", "pair_gapL"]:
        for mname, chi in [("lossy_metal", -4.0 + 2.0j), ("mod_diel", 4.0 + 0.1j), ("vlowloss_diel", 4.0 + 1e-4j)]:
            b = float(np.imag(np.conj(1.0 / chi)))
            for L in [0.4, 0.8, 1.5]:
                if shape == "square":
                    nx = 6; h = L / nx
                    xs = -L / 2 + (np.arange(nx) + 0.5) * h
                    X, Y = np.meshgrid(xs, xs, indexing='ij')
                    coords = np.column_stack([X.ravel(), Y.ravel()])
                    sigma_geo = L
                    P_blk = []
                    bx = np.floor((coords[:, 0] + L / 2) / L * 4).clip(0, 3).astype(int)
                    by = np.floor((coords[:, 1] + L / 2) / L * 4).clip(0, 3).astype(int)
                    for i in range(4):
                        for j in range(4):
                            v = ((bx == i) & (by == j)).astype(float)
                            if v.sum() > 0: P_blk.append(v)
                elif shape == "strip_broad":
                    t = 0.08; ny = int(np.clip(np.round(16 * L), 10, 28))
                    h = np.sqrt(t * (L / ny))
                    ys = -L / 2 + (np.arange(ny) + 0.5) * (L / ny)
                    coords = np.column_stack([np.zeros(ny), ys]); sigma_geo = L
                    P_blk = [np.eye(ny)[j] for j in range(ny)] if ny <= 16 else [
                        np.isin(np.arange(ny), ch).astype(float) for ch in np.array_split(np.arange(ny), 16)]
                elif shape == "strip_endfire":
                    t = 0.08; nx = int(np.clip(np.round(16 * L), 10, 28))
                    h = np.sqrt(t * (L / nx))
                    xs = -L / 2 + (np.arange(nx) + 0.5) * (L / nx)
                    coords = np.column_stack([xs, np.zeros(nx)]); sigma_geo = t
                    P_blk = [np.eye(nx)[j] for j in range(nx)] if nx <= 16 else [
                        np.isin(np.arange(nx), ch).astype(float) for ch in np.array_split(np.arange(nx), 16)]
                else:
                    t = 0.08; ny = 12; h = np.sqrt(t * (L / ny))
                    ys = -L / 2 + (np.arange(ny) + 0.5) * (L / ny)
                    coords = np.vstack([np.column_stack([np.full(ny, -L / 2), ys]),
                                        np.column_stack([np.full(ny, +L / 2), ys])])
                    sigma_geo = L; P_blk = []
                    for side in (-1, 1):
                        idxs = np.where(coords[:, 0] * side > 0)[0]
                        for ch in np.array_split(idxs, 6):
                            v = np.zeros(len(coords)); v[ch] = 1.0; P_blk.append(v)
                N = len(coords)
                G0, clip = build_2d_tm_dda(coords, h, K0)
                U = np.conj(1.0 / chi) * np.eye(N) - G0.conj().T
                s = h * np.exp(1j * K0 * coords[:, 0])
                AG = sym(asym(G0))
                o1, O1 = 1j * (K0 / sigma_geo) * s, (K0 / sigma_geo) * AG
                o2, O2 = np.zeros(N, dtype=np.complex128), -(K0 / sigma_geo) * b * np.eye(N, dtype=np.complex128)
                b_rp, _, _ = solve_real_power_glob([U], [s], [o1], [O1])
                bg1 = solve_dual_certified([U], [s], [o1], [O1], [np.ones(N)])
                bg2 = solve_dual_certified([U], [s], [o2], [O2], [np.ones(N)])
                bg_v = min(bg1["bound"], bg2["bound"], b_rp)
                bl1 = solve_dual_certified([U], [s], [o1], [O1], P_blk, barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=100)
                bl2 = solve_dual_certified([U], [s], [o2], [O2], P_blk, barrier_schedule=(1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-7, 0.0), max_iter=100)
                bl_v = min(bg_v, bl1["bound"], bl2["bound"])
                p_sol = np.linalg.solve(np.eye(N) / chi - G0, s)
                p_u = (K0 / sigma_geo) * float(np.imag(np.vdot(s, p_sol)) - np.real(np.vdot(p_sol, AG @ p_sol)))
                d1 = theorem1_diagnostics_and_witness(G0, U, s, o2, O1, chi, eps_dark=1e-2)
                rec = {"shape": shape, "mat": mname, "L": L, "N": N, "K_blk": len(P_blk),
                       "B_glob": bg_v, "B_loc": bl_v, "P_unif": p_u,
                       "Bg_over_Bl": bg_v / max(bl_v, 1e-12), "mu_minus": d1["mu_minus"], "min_ev_im_clip": clip}
                s5["rows"].append(rec)
                if mname == "vlowloss_diel":
                    print(f"  {shape:13s} vlowloss L={L:.1f}: Bg={bg_v:.5f} Bl={bl_v:.5f} Pu={p_u:.5f} Bg/Bl={rec['Bg_over_Bl']:.2f} mu-={d1['mu_minus']:+.4f}")
    save("suite5_shapes.json", s5)

    # --- 4. Verify Theorem 4 Ohmic-loss approximate feasibility condition ---
    print("\n=== [4] THEOREM 4 OHMIC-LOSS FORMULA CHECK (R=0.25, chi=11+1e-3i) ===")
    chi_sp = 11.0 + 1e-3j
    zeta_sp = abs(chi_sp) ** 2 / chi_sp.imag
    R = 0.25; Nr = 12
    t4_rows = []
    from scipy.optimize import minimize_scalar
    for M_t in [1, 2, 3, 4, 5, 6, 8]:
        K = 2 * M_t + 1
        _, rho_m, _, _, _ = build_disk_blocks(R, Nr, M_t, K0)
        # Verify unitary S_target gives P_abs == 0 identically!
        st = 1.0 / np.sqrt(K)
        T0 = 0.5 * (st - 1.0)
        Tm = 0.5 * st
        p_abs_unit = -T0 - (T0 ** 2 + 2 * M_t * Tm ** 2)
        c_k = 1.0 - st
        L_ohm = (c_k ** 2) / (zeta_sp * rho_m[0]) + (2.0 / K) * sum(1.0 / (zeta_sp * rho_m[m]) for m in range(1, M_t + 1))
        # Exact uniform scaling T -> (1-delta)*T: (1-delta)^2 * L_ohm <= 2*delta*(1-delta)*c_k
        d_unif = L_ohm / (2.0 * c_k + L_ohm)
        eps_unif = 2.0 * c_k * (d_unif ** 2)
        # Exact 1D Lagrange dual of min ||S-S_target||^2 s.t. L_ohm(S) <= 1 - sum|S_m|^2
        def _dual(lam):
            if lam <= 0:
                return -1e9
            a0 = 1.0 / (zeta_sp * rho_m[0])
            S0 = (st + lam * a0) / (1.0 + lam * (1.0 + a0))
            val = (S0 - st) ** 2 + lam * ((1.0 + a0) * S0 ** 2 - 2.0 * a0 * S0 + a0 - 1.0)
            for m in range(1, M_t + 1):
                am = 1.0 / (zeta_sp * rho_m[m])
                Sm = st / (1.0 + lam * (1.0 + am))
                val += 2.0 * ((Sm - st) ** 2 + lam * (1.0 + am) * Sm ** 2)
            return -val
        r1 = minimize_scalar(_dual, bounds=(1e-12, 1e6), method="bounded", options={"xatol": 1e-14})
        r2 = minimize_scalar(lambda t: _dual(10.0 ** t), bounds=(-12, 6), method="bounded", options={"xatol": 1e-13})
        exact_rp = -min(r1.fun, r2.fun)
        print(f"  M_t={M_t} (K={K:2d}): p_abs_unit={p_abs_unit:.1e}, L_ohm={L_ohm:.3e}, d_unif={d_unif:.3e}, eps_unif={eps_unif:.3e}, exact_rp={exact_rp:.6e}")
        t4_rows.append({"R": R, "M_t": M_t, "K": K, "p_abs_unitary": float(p_abs_unit),
                        "L_ohm": float(L_ohm), "d_unif": float(d_unif),
                        "eps_unif_scaled": float(eps_unif), "exact_rp_err": float(exact_rp)})
    sp["thm4_ohmic_check"] = t4_rows
    save("suite_polish.json", sp)
    print("\nDONE: all v2 verification fixes saved.")


if __name__ == "__main__":
    main()
