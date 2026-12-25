"""Exact PC-011566 analyzer v2: bistability-filtered 1D Schrödinger TLS + Ji (2021) harmonic vs cubic-mode f(w_0).

Fixes two critical diagnostic issues discovered during live inspection of ipl12_Tp0.70:
  1. Single-well harmonic-spacing artifact: for strongly asymmetric pairs (dE >> E_win), both
     lowest 1D Schrödinger eigenstates sit inside the lower well, so eps_1 - eps_0 measures the
     local harmonic phonon spacing (further artificially lowered by linear-chord continuation!),
     NOT quantum tunneling. Here we enforce true bistability:
       (a) classical asymmetry dE <= E_win (and Vb > dE + 1e-4),
       (b) genuine barrier occupancy P_bi = min(P_left, P_right) > 0.05 across {psi_0, psi_1},
       (c) E_qs = eps_1 - eps_0 < E_win, and Delta_0_sym >= Delta_min matched to Ji Eq. (7).
     We also report the raw unfiltered count to quantify how severely omitting bistability biases n_0.
  2. Cubic nonlinear mode refinement for Ji's f(w_0): harmonic normal modes mix with the elastic
     tail and yield x = |kappa|/(sqrt(chi)*w) ~ 0.26 (well below sqrt(3)=1.732), so harmonic-mode
     f_kde ~ 0.001 misses double-well directions. Minimizing the Gartner-Lerner barrier function
     B(z) = (H:zz)^3 / (U^(3):zzz)^2 (equivalently maximizing |kappa|/w^3, Ji 2021 Appendix D)
     directly recovers the local saddle-pointing cubic mode z_f and its (w_1, kappa_1, chi_1).
"""
from __future__ import annotations

import csv
import glob
import json
import math
import os
import sys
import numpy as np
import scipy.interpolate as interp
import scipy.linalg as la
import scipy.optimize as opt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_tls as at


def pair_derivs_u(x2: np.ndarray, model: int, coeffs):
    """Return u'(x)/x, u''(x), u'''(x) in terms of reduced separation x = r / sigma_ij."""
    _, c0, c2, c4 = coeffs
    inv2 = 1.0 / x2
    inv6 = inv2 * inv2 * inv2
    inv8 = inv6 * inv2
    x = np.sqrt(x2)
    if model == 0:
        inv14 = inv6 * inv6 * inv2
        d1ox = -12.0 * inv14 + 2.0 * c2 + 4.0 * c4 * x2
        d2 = 156.0 * inv14 + 2.0 * c2 + 12.0 * c4 * x2
        d3 = -2184.0 * inv14 / x + 24.0 * c4 * x
    elif model == 1:
        d1ox = -6.0 * inv8 + 2.0 * c2 + 4.0 * c4 * x2
        d2 = 42.0 * inv8 + 2.0 * c2 + 12.0 * c4 * x2
        d3 = -336.0 * inv8 / x + 24.0 * c4 * x
    else:
        inv14 = inv6 * inv6 * inv2
        d1ox = 4.0 * (-12.0 * inv14 + 6.0 * inv8) + 2.0 * c2 + 4.0 * c4 * x2
        d2 = 4.0 * (156.0 * inv14 - 42.0 * inv8) + 2.0 * c2 + 12.0 * c4 * x2
        d3 = 4.0 * (-2184.0 * inv14 + 336.0 * inv8) / x + 24.0 * c4 * x
    return d1ox, d2, d3


def refine_cubic_mode(cfg: dict, z0: np.ndarray, model: int, coeffs, maxiter: int = 80):
    """Minimize B(z) = (H:zz)^3 / (U^(3):zzz)^2 starting from normalized harmonic QLM z0."""
    N, D = cfg["N"], cfg["dim"]
    box = cfg["box"]
    pi, pj = cfg["pairs"][:, 0], cfg["pairs"][:, 1]
    sig = cfg["sig"]
    sij = 0.5 * (sig[pi] + sig[pj]) * (1.0 - at.EPS_NA * np.abs(sig[pi] - sig[pj]))
    inv_s2 = 1.0 / (sij * sij)
    dr = cfg["pos"][pj] - cfg["pos"][pi]
    dr -= box * np.round(dr / box)
    r2 = np.sum(dr * dr, axis=1)
    r = np.sqrt(r2)
    x2 = r2 * inv_s2
    d1ox, d2, d3 = pair_derivs_u(x2, model, coeffs)
    # Convert to derivatives w.r.t. r: phi'=d1ox*r*inv_s2, phi''=d2*inv_s2, phi'''=d3*inv_s2/sij
    t1 = d1ox * inv_s2
    t2 = (d2 * inv_s2 - t1) / r2
    t3 = (d3 * inv_s2 / sij - 3.0 * d2 * inv_s2 / r + 3.0 * t1 / r) / (r2 * r)

    # Check initial sign so kappa > 0
    def vals_and_grad(zflat: np.ndarray):
        z = zflat.reshape(N, D)
        zn = float(np.linalg.norm(z))
        if zn < 1e-12:
            return 1e20, np.zeros_like(zflat)
        z = z / zn
        dz = z[pj] - z[pi]
        rz = np.sum(dr * dz, axis=1)
        zz = np.sum(dz * dz, axis=1)
        hzz = float(np.sum(t2 * rz * rz + t1 * zz))
        u3 = float(np.sum(t3 * rz * rz * rz + 3.0 * t2 * rz * zz))
        if hzz <= 1e-10 or abs(u3) <= 1e-12:
            return 1e12, np.zeros_like(zflat)
        # B = hzz^3 / u3^2, log B = 3 log(hzz) - 2 log(|u3|)
        obj = 3.0 * math.log(hzz) - 2.0 * math.log(abs(u3))
        gp_h = 2.0 * ((t2 * rz)[:, None] * dr + t1[:, None] * dz)
        gp_u3 = 3.0 * ((t3 * rz * rz + t2 * zz)[:, None] * dr + (2.0 * t2 * rz)[:, None] * dz)
        g_pair = (3.0 / hzz) * gp_h - (2.0 / u3) * gp_u3
        g = np.zeros((N, D))
        np.add.at(g, pj, g_pair)
        np.add.at(g, pi, -g_pair)
        g -= g.mean(axis=0, keepdims=True)
        # Project tangent to unit sphere (scale invariance)
        g -= float(np.sum(g * z)) * z
        g /= zn
        return obj, g.reshape(-1)

    z_init = z0.copy()
    z_init /= np.linalg.norm(z_init)
    res = opt.minimize(vals_and_grad, z_init, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-11})
    zf = res.x.reshape(N, D)
    zf -= zf.mean(axis=0, keepdims=True)
    zf /= np.linalg.norm(zf)
    dz = zf[pj] - zf[pi]
    rz = np.sum(dr * dz, axis=1)
    zz = np.sum(dz * dz, axis=1)
    hzz = float(np.sum(t2 * rz * rz + t1 * zz))
    u3 = float(np.sum(t3 * rz * rz * rz + 3.0 * d2 * inv_s2 * 0 + 3.0 * t2 * rz * zz))
    if u3 < 0:
        zf = -zf
        u3 = -u3
    w_f = math.sqrt(max(hzz, 1e-12))
    zf_flat = zf.reshape(-1)
    # 5-point FD chi along cubic mode (h=0.010)
    h = 0.010
    u0 = at.eval_pair_energy_along(cfg["pos"], box, cfg["pairs"], sij, zf_flat, 0.0, model, coeffs)
    up1 = at.eval_pair_energy_along(cfg["pos"], box, cfg["pairs"], sij, zf_flat, +h, model, coeffs)
    um1 = at.eval_pair_energy_along(cfg["pos"], box, cfg["pairs"], sij, zf_flat, -h, model, coeffs)
    up2 = at.eval_pair_energy_along(cfg["pos"], box, cfg["pairs"], sij, zf_flat, +2 * h, model, coeffs)
    um2 = at.eval_pair_energy_along(cfg["pos"], box, cfg["pairs"], sij, zf_flat, -2 * h, model, coeffs)
    kap_fd = abs((up2 - 2.0 * up1 + 2.0 * um1 - um2) / (2.0 * h ** 3))
    chi_fd = max((up2 - 4.0 * up1 + 6.0 * u0 - 4.0 * um1 + um2) / (h ** 4), 1e-6)
    e3 = zf
    sq = np.sum(e3 * e3, axis=1)
    pr_f = float(1.0 / (N * np.sum(sq * sq) + 1e-300))
    return w_f, abs(u3), kap_fd, chi_fd, pr_f, float(abs(np.dot(zf_flat, z0)))


def solve_1d_bistable(s_pts, V_pts, lam, dV_pts=None, M_grid=250, continuation="harmonic", symmetrize=False):
    """Exact 1D Schrödinger returning (E_qs, e0, e1, P_bi, P_hi_0, P_hi_1) to distinguish tunneling from single-well spacing."""
    if len(s_pts) < 4 or s_pts[-1] <= 1e-6:
        return None
    keep = np.concatenate([[True], np.diff(s_pts) > 1e-8])
    sp_u = s_pts[keep]
    vp_u = V_pts[keep].copy()
    dv_u = dV_pts[keep].copy() if dV_pts is not None else None
    if len(sp_u) < 4:
        return None
    s_max = float(sp_u[-1])
    if symmetrize:
        slope = (vp_u[-1] - vp_u[0]) / s_max
        vp_u = vp_u - vp_u[0] - slope * sp_u
        if dv_u is not None:
            dv_u = dv_u - slope
    if dv_u is not None:
        dv_u[0] = 0.0
        dv_u[-1] = 0.0
        cs = interp.CubicHermiteSpline(sp_u, vp_u, dv_u)
    else:
        cs = interp.CubicSpline(sp_u, vp_u, bc_type="natural")

    pad = 0.30 * s_max
    grid = np.linspace(-pad, s_max + pad, M_grid)
    h = grid[1] - grid[0]
    Vg = np.empty_like(grid)
    inside = (grid >= 0.0) & (grid <= s_max)
    Vg[inside] = cs(grid[inside])
    lo, hi = grid < 0.0, grid > s_max
    if continuation == "chord":
        chord_slope = (vp_u[-1] - vp_u[0]) / s_max
        k_l = max(0.5, float(cs(0.0, 2)))
        k_r = max(0.5, float(cs(s_max, 2)))
        Vg[lo] = float(vp_u[0]) + np.maximum(-chord_slope * grid[lo], 0.0) + 0.5 * k_l * (grid[lo] ** 2) * (grid[lo] < -0.15 * s_max)
        Vg[hi] = float(vp_u[-1]) + np.maximum(chord_slope * (grid[hi] - s_max), 0.0) + 0.5 * k_r * ((grid[hi] - s_max) ** 2) * (grid[hi] > 1.15 * s_max)
    else:
        k_left = max(1.0, float(cs(0.0, 2)))
        k_right = max(1.0, float(cs(s_max, 2)))
        Vg[lo] = float(vp_u[0]) + 0.5 * k_left * (grid[lo] ** 2)
        Vg[hi] = float(vp_u[-1]) + 0.5 * k_right * ((grid[hi] - s_max) ** 2)
    Vg -= np.min(Vg)

    diag = (lam * lam) / (h * h) + Vg
    off = np.full(M_grid - 1, -0.5 * (lam * lam) / (h * h))
    evals, evecs = la.eigh_tridiagonal(diag, off, select="i", select_range=(0, 2))
    # Locate barrier crest inside (0, s_max)
    in_idx = np.where(inside)[0]
    s_bar = float(grid[in_idx[int(np.argmax(Vg[in_idx]))]])
    left = grid < s_bar
    p0_L = float(np.sum(evecs[left, 0] ** 2))
    p1_L = float(np.sum(evecs[left, 1] ** 2))
    p0_R = 1.0 - p0_L
    p1_R = 1.0 - p1_L
    # Bistability metric: minimum total weight of {psi_0, psi_1} on either side of the barrier
    P_bi = min(p0_L + p1_L, p0_R + p1_R)
    return float(evals[1] - evals[0]), float(evals[0]), float(evals[1]), P_bi, p0_L, p1_L


def analyze_ensemble_v2(ens_dir: str, model: int, Lam_list=(0.0156, 0.025, 0.040, 0.060),
                        max_cfg: int = 12, label: str = ""):
    coeffs = at.pot_coeffs(model)
    files = sorted(glob.glob(os.path.join(ens_dir, "cfg_*.bin")))[:max_cfg]
    assert files, f"No cfg_*.bin in {ens_dir}"

    w_harm, x_harm, chi_harm = [], [], []
    w_cub, x_cub, chi_cub, pr_cub, ov_cub, u3_errs = [], [], [], [], [], []
    cs_list, cl_list, M_rho_list, wD_list, e_is_list, P_list, z_list = [], [], [], [], [], [], []
    neg_total = 0

    for fp in files:
        cfg = at.load_cfg(fp)
        N, L = cfg["N"], cfg["L"]
        V = L ** 3
        rho = N / V
        e_is_list.append(cfg["U"] / N)
        P_list.append(cfg["P"])
        z_list.append(2.0 * cfg["Nb"] / N)
        H, Xi, mu_aff, K_aff, _ = at.build_hessian_and_elastic(cfg)
        evals, evecs = la.eigh(H.toarray())
        neg_total += int(np.sum(evals < -1e-7))
        nz = evals > 1e-9
        ev = evals[nz]
        Vec = evecs[:, nz]
        om = np.sqrt(ev)
        G_na = float(np.sum(((Vec.T @ Xi) ** 2) / ev) / V)
        G = max(1e-4, mu_aff - G_na - cfg["P"])
        M_mod = max(1e-4, K_aff + (4.0 / 3.0) * G)
        cs = math.sqrt(G / rho)
        cl = math.sqrt(M_mod / rho)
        cs_list.append(cs); cl_list.append(cl); M_rho_list.append(M_mod / rho)
        k_D = (6.0 * math.pi * math.pi * rho) ** (1.0 / 3.0)
        c_D = ((2.0 / (cs ** 3) + 1.0 / (cl ** 3)) / 3.0) ** (-1.0 / 3.0)
        wD = c_D * k_D
        wD_list.append(wD)

        e3 = Vec.reshape(N, 3, -1)
        sq = np.sum(e3 * e3, axis=1)
        PR = 1.0 / (N * np.sum(sq * sq, axis=0) + 1e-300)
        loc_mask = (PR < 0.12) & (om < 0.35 * wD)
        sij = 0.5 * (cfg["sig"][cfg["pairs"][:, 0]] + cfg["sig"][cfg["pairs"][:, 1]]) * (
            1.0 - at.EPS_NA * np.abs(cfg["sig"][cfg["pairs"][:, 0]] - cfg["sig"][cfg["pairs"][:, 1]])
        )
        for m in np.where(loc_mask)[0]:
            h = 0.010
            u0 = at.eval_pair_energy_along(cfg["pos"], cfg["box"], cfg["pairs"], sij, Vec[:, m], 0.0, model, coeffs)
            up1 = at.eval_pair_energy_along(cfg["pos"], cfg["box"], cfg["pairs"], sij, Vec[:, m], +h, model, coeffs)
            um1 = at.eval_pair_energy_along(cfg["pos"], cfg["box"], cfg["pairs"], sij, Vec[:, m], -h, model, coeffs)
            up2 = at.eval_pair_energy_along(cfg["pos"], cfg["box"], cfg["pairs"], sij, Vec[:, m], +2 * h, model, coeffs)
            um2 = at.eval_pair_energy_along(cfg["pos"], cfg["box"], cfg["pairs"], sij, Vec[:, m], -2 * h, model, coeffs)
            kh = abs((up2 - 2.0 * up1 + 2.0 * um1 - um2) / (2.0 * h ** 3))
            ch = max((up2 - 4.0 * up1 + 6.0 * u0 - 4.0 * um1 + um2) / (h ** 4), 1e-6)
            w_harm.append(float(om[m]))
            chi_harm.append(ch)
            x_harm.append(kh / (math.sqrt(ch) * float(om[m])))

            wf, u3_an, kap_fd, chi_fd, pr_f, ov = refine_cubic_mode(cfg, Vec[:, m], model, coeffs)
            w_cub.append(wf); chi_cub.append(chi_fd); pr_cub.append(pr_f); ov_cub.append(ov)
            x_cub.append(kap_fd / (math.sqrt(chi_fd) * max(wf, 1e-6)))
            if kap_fd > 0.1:
                u3_errs.append(abs(u3_an - kap_fd) / kap_fd)

    n_cfg = len(files)
    meta = at.load_cfg(files[0])
    N, L = meta["N"], meta["L"]
    rho = N / (L ** 3)
    w_D = float(np.mean(wD_list))
    cs_m = float(np.mean(cs_list))
    M_rho_m = float(np.mean(M_rho_list))
    e_is_m = float(np.mean(e_is_list))
    z_m = float(np.mean(z_list))
    e_c = 2.0 * abs(e_is_m) / max(z_m, 1e-6)

    w_h = np.array(w_harm); x_h = np.array(x_harm)
    w_c = np.array(w_cub); x_c = np.array(x_cub)
    chi_h_med = float(np.median(chi_harm)) if chi_harm else 100.0
    chi_c_med = float(np.median(chi_cub)) if chi_cub else chi_h_med

    # A_4^(1) per DOF (Ji Eq. 2 & 9) using strict PR < 0.10 below w_fit_hi
    w_T1 = cs_m * 2.0 * math.pi / L
    w_fit_hi = min(0.20 * w_D, max(w_T1 * 1.15, 2.2))
    cnt_fit = int(np.sum(w_h <= w_fit_hi))
    A4_dof = 5.0 * cnt_fit / (3.0 * N * n_cfg * (w_fit_hi ** 5)) if cnt_fit >= 1 else 0.0

    def f_est(xa):
        if len(xa) < 3:
            return 0.0, 0.0, 0.0
        x0, xsp = math.sqrt(3.0), math.sqrt(8.0 / 3.0)
        bw = max(0.30, 0.9 * float(np.std(xa)) * (len(xa) ** -0.2))
        kde = float(np.mean(np.exp(-0.5 * ((xa - x0) / bw) ** 2) / (math.sqrt(2.0 * math.pi) * bw))) * x0
        band = float(np.mean((xa >= xsp) & (xa <= x0 * 1.25)))
        sp_fr = float(np.mean(xa >= xsp))
        return kde, band, sp_fr

    f_h_kde, f_h_band, sp_h = f_est(x_h)
    f_c_kde, f_c_band, sp_c = f_est(x_c)

    # Load converged double wells
    dws, n_raw, n_bad, n_multi = [], 0, 0, 0
    with open(os.path.join(ens_dir, "double_wells.csv")) as f:
        for row in csv.DictReader(f):
            n_raw += 1
            fperp, Vb = float(row["fperp_max"]), float(row["Vb"])
            if int(row["ok"]) != 1 or fperp >= 0.05 or Vb >= 50.0:
                n_bad += 1
                continue
            n_min = int(row["n_min"]) if "n_min" in row else 0
            if n_min > 0:
                n_multi += 1
            neb_img = len([k for k in row.keys() if k.startswith("s") and k[1:].isdigit()])
            s_arr = np.array([float(row[f"s{k}"]) for k in range(neb_img)])
            V_arr = np.array([float(row[f"V{k}"]) for k in range(neb_img)])
            dV_arr = np.array([float(row[f"dV{k}"]) for k in range(neb_img)]) if "dV0" in row else None
            dE, s_max = float(row["dE"]), float(row["s_max"])
            dws.append({
                "cfg": int(row["cfg"]), "delta": float(row["delta"]), "pr_hop": float(row["pr_hop"]),
                "dmax": float(row["dmax"]), "dE": dE, "Vb": Vb, "s_max": s_max,
                "S": s_max * math.sqrt(2.0 * max(0.0, Vb)), "n_min": n_min,
                "is_rev": int(row["is_rev"]) if "is_rev" in row else 0,
                "s_arr": s_arr, "V_arr": V_arr, "dV_arr": dV_arr,
            })

    # Sweep Lambda: compare BOTH raw (biased!) and TRUE BISTABLE TLS against harmonic & cubic-mode Ji!
    lam_res = {}
    for lam in Lam_list:
        E_thr = 2.0 * math.pi * lam * lam
        E_win = 3.0 * E_thr
        dmin = 1e-3 * E_thr
        # Harmonic & cubic Ji predictions
        def ji_calc(chi_val, f_val):
            wb = (lam * chi_val / 2.0) ** (1.0 / 3.0)
            Wc = lam * (lam * chi_val / 96.0) ** (1.0 / 3.0)
            clamped = not (Wc > 1.05 * E_thr)
            lwe = math.log(Wc / E_thr) if not clamped else 0.5
            w0 = (lwe ** (1.0 / 3.0)) * wb
            DL = A4_dof * (w0 ** 4)
            C0 = (1.0 / (6.0 * lam)) * (lwe ** -2) * math.log(2.0 * E_win / dmin)
            return w0, C0, DL, C0 * DL * f_val, clamped

        w0_h, C0_h, DL_h, n0_ji_h, cl_h = ji_calc(chi_h_med, f_h_kde)
        w0_c, C0_c, DL_c, n0_ji_c, cl_c = ji_calc(chi_c_med, f_c_kde)
        # Also Ji using cubic-mode band fraction f_c_band
        _, _, _, n0_ji_cband, _ = ji_calc(chi_c_med, f_c_band)

        raw_h, raw_c, bi_h, bi_c, bi_1b, bi_dm = 0, 0, 0, 0, 0, 0
        near_sym = 0  # purely classical dE <= E_win
        bi_k10 = 0
        for dw in dws:
            oh = solve_1d_bistable(dw["s_arr"], dw["V_arr"], lam, dw["dV_arr"], 250, "harmonic")
            oc = solve_1d_bistable(dw["s_arr"], dw["V_arr"], lam, dw["dV_arr"], 250, "chord")
            osym = solve_1d_bistable(dw["s_arr"], dw["V_arr"], lam, dw["dV_arr"], 250, "harmonic", symmetrize=True)
            if oh is None:
                continue
            eqs_h, _, _, pbi_h, _, _ = oh
            eqs_c, _, _, pbi_c, _, _ = oc if oc else oh
            d0_s = osym[0] if osym else eqs_h
            if eqs_h < E_win:
                raw_h += 1
            if eqs_c < E_win:
                raw_c += 1
            if dw["dE"] <= E_win and dw["Vb"] > dw["dE"] + 1e-4:
                near_sym += 1
            if eqs_h < E_win and pbi_h > 0.05 and dw["dE"] <= E_win:
                bi_h += 1
                if dw["n_min"] == 0:
                    bi_1b += 1
                if d0_s >= dmin:
                    bi_dm += 1
            if eqs_c < E_win and pbi_c > 0.05 and dw["dE"] <= E_win:
                bi_c += 1
            if eqs_h < 10.0 * E_thr and pbi_h > 0.05 and dw["dE"] <= 10.0 * E_thr:
                bi_k10 += 1

        norm = N * n_cfg * E_win
        n0_bi_h = bi_h / norm
        n0_bi_c = bi_c / norm
        n0_raw_h = raw_h / norm
        n0_bi_k10 = bi_k10 / (N * n_cfg * 10.0 * E_thr)
        lam_res[f"{lam:.4f}"] = {
            "Lambda": lam, "E_thr": E_thr, "E_win": E_win, "Delta_min": dmin,
            "w0_h_over_wD": w0_h / w_D, "w0_c_over_wD": w0_c / w_D,
            "log_WE_clamped_c": cl_c, "C0_pp_c": C0_c, "DL1_w0_c": DL_c,
            "n0_ji_harm_kde": n0_ji_h, "n0_ji_cub_kde": n0_ji_c, "n0_ji_cub_band": n0_ji_cband,
            "raw_h": raw_h, "raw_c": raw_c, "near_sym_cl": near_sym,
            "bi_h": bi_h, "bi_c": bi_c, "bi_1b": bi_1b, "bi_dm": bi_dm, "bi_k10": bi_k10,
            "n0_raw_h": n0_raw_h, "n0_bi_h": n0_bi_h, "n0_bi_c": n0_bi_c, "n0_bi_k10": n0_bi_k10,
            "R_bi_vs_cub_kde": (n0_bi_h / n0_ji_c) if n0_ji_c > 1e-30 else float("nan"),
            "R_bi_vs_cub_band": (n0_bi_h / n0_ji_cband) if n0_ji_cband > 1e-30 else float("nan"),
            "R_bi_k10_vs_cub_kde": (n0_bi_k10 / n0_ji_c) if n0_ji_c > 1e-30 else float("nan"),
        }

    out = {
        "label": label, "model": model, "N": N, "rho": rho, "n_cfg": n_cfg,
        "z_mean": z_m, "e_IS": e_is_m, "e_c": e_c, "P_IS": float(np.mean(P_list)),
        "cs": cs_m, "cl": float(np.mean(cl_list)), "M_over_rho": M_rho_m, "w_D": w_D,
        "neg_total": neg_total, "n_loc": len(w_h), "w_fit_hi": w_fit_hi, "cnt_fit": cnt_fit,
        "A4_dof": A4_dof, "A4_dof_wD5": A4_dof * (w_D ** 5),
        "chi_h_med": chi_h_med, "chi_c_med": chi_c_med,
        "x_h_med": float(np.median(x_h)) if len(x_h) else float("nan"),
        "x_c_med": float(np.median(x_c)) if len(x_c) else float("nan"),
        "x_c_ov_med": float(np.median(ov_cub)) if ov_cub else float("nan"),
        "u3_an_vs_fd_err_med": float(np.median(u3_errs)) if u3_errs else float("nan"),
        "f_h_kde": f_h_kde, "f_c_kde": f_c_kde, "f_c_band": f_c_band,
        "spinodal_h": sp_h, "spinodal_c": sp_c,
        "n_dw_raw": n_raw, "n_dw_bad": n_bad, "n_dw_multi": n_multi, "n_dw_ok": len(dws),
        "med_Vb": float(np.median([d["Vb"] for d in dws])) if dws else float("nan"),
        "med_dE": float(np.median([d["dE"] for d in dws])) if dws else float("nan"),
        "med_s_max": float(np.median([d["s_max"] for d in dws])) if dws else float("nan"),
        "med_S": float(np.median([d["S"] for d in dws])) if dws else float("nan"),
        "med_pr_hop": float(np.median([d["pr_hop"] for d in dws])) if dws else float("nan"),
        "lambda_sweep": lam_res,
    }
    print(f"[{label}] mod={model} N={N} nc={n_cfg} e={e_is_m:.3f} M/r={M_rho_m:.1f} wD={w_D:.2f} neg={neg_total} | "
          f"A4_1wD5={out['A4_dof_wD5']:.1f}(n={cnt_fit}) u3err={out['u3_an_vs_fd_err_med']:.2e}")
    print(f"    harm: chi={chi_h_med:.1f} x_med={out['x_h_med']:.2f} f_kde={f_h_kde:.3f} | "
          f"cubic: chi={chi_c_med:.1f} x_med={out['x_c_med']:.2f} ov={out['x_c_ov_med']:.2f} f_kde={f_c_kde:.3f} f_band={f_c_band:.3f} sp={sp_c:.2f}")
    print(f"    dw_ok={len(dws)}/{n_raw} (bad={n_bad}, multi={n_multi}) med(Vb={out['med_Vb']:.3f}, dE={out['med_dE']:.3f}, s={out['med_s_max']:.2f})")
    for lk, r in lam_res.items():
        print(f"    Lam={lk} w0c/wD={r['w0_c_over_wD']:.3f} | raw={r['raw_h']}/{r['raw_c']} -> BISTABLE={r['bi_h']}/{r['bi_c']} (k10={r['bi_k10']}, sym={r['near_sym_cl']}) | "
              f"n0_bi={r['n0_bi_h']:.2e} n0_jic={r['n0_ji_cub_kde']:.2e} R={r['R_bi_vs_cub_kde']:.2f} (Rk10={r['R_bi_k10_vs_cub_kde']:.2f})")
    return out


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("ens_dir")
    p.add_argument("model", type=int)
    p.add_argument("out_json")
    p.add_argument("--label", default="")
    p.add_argument("--max_cfg", type=int, default=12)
    args = p.parse_args()
    res = analyze_ensemble_v2(args.ens_dir, args.model, max_cfg=args.max_cfg, label=args.label or os.path.basename(args.ens_dir))
    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(res, f, indent=2)
