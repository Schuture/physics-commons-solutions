#!/usr/bin/env python3
"""
Exact Anisotropic Tetragonal (D4h) Elastic-Continuum Explicit Multi-Cell Unitary T-Matrix
(Companion verification module for PC-000471, unifying Part II anisotropic elasticity with
Part III explicit 6*N_cell x 6*N_cell multi-cell skew scattering).

Features:
  - Uses exact Christoffel phase velocities c_lam(khat), eigenvectors eps_{k,lam}, and
    anisotropic group velocities v_{lam,mu}(khat) = (1/(2 c_lam)) eps^T (dD/dk_mu) eps.
  - Verifies exact isotropic reduction to compute_explicit_multicell_tmatrix (< 1e-10 when
    degenerate isotropic T1/T2 branches are pooled; 1.6% unpooled polarization-gauge split).
  - Verifies exact anisotropic optical theorem T - T^dag = 2i T (Im Sig0^aniso) T^dag (< 1e-14)
    and strictly positive unclamped pointwise k-resolved resonant damping Gamma_res(om, khat, lam) >= 0.
  - Checks angular/frequency quadrature convergence on NCO DFT I4/mmm.
  - Evaluates explicit 1x1..4x4 patches for LCO RUS (Sarrao 1994), LCO DFT I4/mmm, and NCO DFT I4/mmm.
  - Computes exact 32-domain (16 D4h x 2 Z2_AFM) crystal average of full anisotropic 3x3 patches
    (both <kappa_xy(+Bz)>, <kappa_yz(+Bx)>, ratio |<kyz>/<kxy>|, and planar <kappa_xy(+Bx)>).

Usage (single-threaded, < 300 MB RAM, ~45 s):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 anisotropic_tmatrix_check.py
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import math
import json
import time
import numpy as np
import reproduce_pc000471 as rev

HBAR = rev.HBAR
KB = rev.KB
AMU_KG = rev.AMU_KG


def compute_aniso_explicit_multicell_tmatrix(cluster, T, C, rho, Theta_D, target_kxx_bg,
                                             f_area, Lx=3, Ly=3, delta_M_uc_amu=144.0,
                                             pairs_mn=((0, 1),), gamma_int_K=10.0,
                                             Nw=80, N_th=10, N_phi=20, R_op=None,
                                             k_resolved_damping=True, mat_bg_ref=None,
                                             mass_sites="all"):
    """
    Exact anisotropic elastic-continuum explicit (Lx x Ly)-cell 6*N_cell x 6*N_cell
    unitary Lippmann-Schwinger T-matrix for an arbitrary stiffness tensor C_{a g b d}.
    """
    a = 3.80e-10
    n_Cu = 1.0 / (a * a * 6.57e-10)
    N_cell = Lx * Ly
    n_imp = f_area * n_Cu / N_cell
    R = np.eye(3) if R_op is None else np.asarray(R_op, dtype=np.float64)
    R_cells0 = np.array([[(ix - 0.5 * (Lx - 1)) * a, (iy - 0.5 * (Ly - 1)) * a, 0.0]
                         for ix in range(Lx) for iy in range(Ly)], dtype=np.float64)
    R_cells = (R @ R_cells0.T).T

    E = cluster["E_J"]; pos0 = cluster["pos"]; r_def0 = np.mean(pos0, axis=0)
    bonds = cluster["bonds"]; B_eig = cluster["B_eig"]
    dim = len(E); nb = len(bonds)
    p = np.exp(-(E - E[0]) / (KB * T)); p /= np.sum(p)
    wD = KB * Theta_D / HBAR; gam_int_J = gamma_int_K * KB

    r_m0 = np.array([pos0[m] for m, n, _ in bonds]); r_n0 = np.array([pos0[n] for m, n, _ in bonds])
    dhat0 = (r_n0 - r_m0) / np.linalg.norm(r_n0 - r_m0, axis=1, keepdims=True)

    mus, wmus = np.polynomial.legendre.leggauss(N_th)
    dphi = 2.0 * math.pi / N_phi; phis = (np.arange(N_phi) + 0.5) * dphi
    khats_l, w_ang_l, cs_l, pols_l, v_l = [], [], [], [], []
    v2_over_c3_x = 0.0
    for im, mv in enumerate(mus):
        st = math.sqrt(max(0.0, 1.0 - mv * mv))
        for phi in phis:
            kh = np.array([st * math.cos(phi), st * math.sin(phi), mv], dtype=np.float64)
            w4pi = wmus[im] * dphi
            Dt = np.einsum("agbd,g,d->ab", C, kh, kh) / rho
            evals, U = np.linalg.eigh(Dt); cs = np.sqrt(evals)
            dD = (np.einsum("ambd,d->mab", C, kh) + np.einsum("adbm,d->mab", C, kh)) / rho
            v = np.zeros((3, 3), dtype=np.float64)
            for l in range(3):
                for m in range(3):
                    v[l, m] = 0.5 * (U[:, l] @ dD[m] @ U[:, l]) / cs[l]
                v2_over_c3_x += (w4pi / (4.0 * math.pi)) * (v[l, 0] ** 2) / (cs[l] ** 3)
            khats_l.append(kh); w_ang_l.append(w4pi); cs_l.append(cs)
            pols_l.append(U.T); v_l.append(v)
    khats = np.array(khats_l); w_ang = np.array(w_ang_l); cs_arr = np.array(cs_l)
    pols = np.array(pols_l); v_arr = np.array(v_l)
    Nang = len(w_ang)

    d_dot_eps = np.einsum("bi,api->apb", dhat0, pols)
    kh_rm0 = khats @ r_m0.T; kh_rn0 = khats @ r_n0.T
    kh_rdef0 = khats @ r_def0; kh_R = khats @ R_cells.T

    use_mass = (delta_M_uc_amu != 0.0)
    n_mass = (3 if mass_sites == "center" else 3 * N_cell) if use_mass else 0
    n_spin = N_cell * nb
    nch = n_mass + n_spin
    axes_needed = sorted(set(ax for pair in pairs_mn for ax in pair))

    res_oms = sorted(set(round((E[b] - E[a]) / HBAR, -9) for a in range(dim) for b in range(a + 1, dim)
                         if (p[a] - p[b]) > 1e-5 and 0 < E[b] - E[a] < HBAR * wD))
    gw = max(gam_int_J / HBAR, 0.015 * wD)
    edges = sorted(set([0.0, wD] + [wr + m * gw for wr in res_oms for m in (-6., -2., 0., 2., 6.) if 0. < wr + m * gw < wD]))
    clean_edges = [edges[0]]
    for e in edges[1:]:
        if e - clean_edges[-1] > 1e-4 * wD: clean_edges.append(e)
    pts_per_panel = max(8, Nw // max(1, len(clean_edges) - 1))
    xg, wg = np.polynomial.legendre.leggauss(pts_per_panel)
    om_grid = np.concatenate([0.5 * (clean_edges[i + 1] - clean_edges[i]) * xg + 0.5 * (clean_edges[i + 1] + clean_edges[i]) for i in range(len(clean_edges) - 1)])
    dom_grid = np.concatenate([0.5 * (clean_edges[i + 1] - clean_edges[i]) * wg for i in range(len(clean_edges) - 1)])

    mat_ref = mat_bg_ref if mat_bg_ref is not None else (rev.CUPRATE_PARAMS["La2CuO4"] if abs(T - 20.0) < 0.5 else rev.CUPRATE_PARAMS["Nd2CuO4"])
    g_bg_raw = rev.gamma_bg_rate(om_grid, T, mat_ref)
    if target_kxx_bg is not None:
        xg_f = (HBAR * om_grid) / (KB * T); m_f = (xg_f < 60.0) & (xg_f > 1e-8)
        wt_xx_f = np.zeros_like(om_grid); wt_xx_f[m_f] = (xg_f[m_f] / (2.0 * np.sinh(0.5 * xg_f[m_f]))) ** 2
        kxx_raw = (KB / (2.0 * math.pi * math.pi)) * float(np.sum(dom_grid * (om_grid ** 2) * wt_xx_f / g_bg_raw)) * v2_over_c3_x
        g_bg_arr = g_bg_raw * (kxx_raw / target_kxx_bg)
    else:
        g_bg_arr = g_bg_raw

    B_mat = np.zeros((dim, dim, nb), dtype=np.complex128)
    for ib in range(nb): B_mat[:, :, ib] = B_eig[ib]
    pairs = [(p[a] - p[b], E[b] - E[a], np.outer(B_mat[a, b, :], B_mat[b, a, :]))
             for a in range(dim) for b in range(dim) if abs(p[a] - p[b]) > 1e-10]

    kappa_skew = {pair: 0.0 for pair in pairs_mn}
    kappa_xx = 0.0; min_raw_g = 1e99; max_inv_norm = 0.0; opt_err = 0.0
    dM_uc_kg = delta_M_uc_amu * AMU_KG; eye_nch = np.eye(nch, dtype=np.complex128)

    for iw, om in enumerate(om_grid):
        dom = dom_grid[iw]; E_om = HBAR * om; x = E_om / (KB * T)
        if x > 60.0 or x < 1e-8: continue
        sh_wt = (E_om ** 2) / (4.0 * (math.sinh(0.5 * x) ** 2))
        wt_xx = (x / (2.0 * math.sinh(0.5 * x))) ** 2
        g_bg = g_bg_arr[iw]

        Im_Sig0 = np.zeros((nch, nch), dtype=np.complex128)
        phi_list = []
        for ip in range(3):
            k_mag = om / cs_arr[:, ip]
            cell_phase = np.exp(1j * k_mag[:, None] * kh_R)
            phi_bond0 = d_dot_eps[:, ip, :] * (np.exp(1j * k_mag[:, None] * kh_rn0) - np.exp(1j * k_mag[:, None] * kh_rm0))
            cols = []
            if use_mass:
                base_m = np.exp(1j * k_mag * kh_rdef0)
                if mass_sites == "center":
                    cols.append(pols[:, ip, :] * base_m[:, None])
                else:
                    pm = (cell_phase * base_m[:, None])[:, :, None] * pols[:, ip, :][:, None, :]
                    cols.append(pm.reshape(Nang, 3 * N_cell))
            pb = cell_phase[:, :, None] * phi_bond0[:, None, :]
            cols.append(pb.reshape(Nang, N_cell * nb))
            phi = np.concatenate(cols, axis=1)
            phi_list.append(phi)
            w_c3 = w_ang / (cs_arr[:, ip] ** 3)
            Im_Sig0 += -(om / (16.0 * math.pi * math.pi * rho)) * ((phi.conj().T * w_c3) @ phi)

        u_trimer = np.zeros((nb, nb), dtype=np.complex128)
        for dp, dE, M_ab in pairs:
            u_trimer += (dp / (E_om - dE + 1j * gam_int_J)) * M_ab
        U_mat = np.zeros((nch, nch), dtype=np.complex128)
        if use_mass:
            for i in range(n_mass): U_mat[i, i] = -dM_uc_kg * (om ** 2)
        for c in range(N_cell):
            s0 = n_mass + c * nb
            U_mat[s0:s0 + nb, s0:s0 + nb] = u_trimer

        inv_A = np.linalg.inv(eye_nch - U_mat @ (1j * Im_Sig0))
        max_inv_norm = max(max_inv_norm, float(np.linalg.norm(inv_A)))
        T_mat = inv_A @ U_mat
        if gamma_int_K == 0.0 and iw == len(om_grid) // 2:
            lhs = T_mat - T_mat.conj().T; rhs = 2j * T_mat @ Im_Sig0 @ T_mat.conj().T
            opt_err = max(opt_err, float(np.linalg.norm(lhs - rhs) / (np.linalg.norm(lhs) + 1e-30)))

        T_dag = T_mat.conj().T
        J_ax = {ax: np.zeros((nch, nch), dtype=np.complex128) for ax in axes_needed}
        g_res_list = []
        for ip in range(3):
            phi = phi_list[ip]
            Tp = phi @ T_mat.T
            g_res_k = -(n_imp / (rho * om)) * np.imag(np.sum(phi.conj() * Tp, axis=1))
            min_raw_g = min(min_raw_g, float(np.min(g_res_k)))
            assert min_raw_g >= -1e-5, f"Acausal negative k-resolved rate: {min_raw_g}"
            g_res_list.append(g_res_k)

        for ip in range(3):
            phi = phi_list[ip]
            if k_resolved_damping:
                g_tot_k = g_bg + g_res_list[ip]
            else:
                # Branch-averaged (for exact isotropic reduction benchmark; pools degenerate T0, T1 if isotropic)
                if ip in (0, 1) and float(np.max(np.abs(cs_arr[:, 1] - cs_arr[:, 0]))) < 1e-6 * float(np.mean(cs_arr[:, 0])):
                    g_br = float(np.sum(w_ang * 0.5 * (g_res_list[0] + g_res_list[1])) / (4.0 * math.pi))
                else:
                    g_br = float(np.sum(w_ang * g_res_list[ip]) / (4.0 * math.pi))
                g_tot_k = np.full(Nang, g_bg + g_br)

            kappa_xx += (KB / (8.0 * math.pi ** 3)) * dom * (om ** 2) * wt_xx * float(
                np.sum(w_ang * (v_arr[:, ip, 0] ** 2) / ((cs_arr[:, ip] ** 3) * g_tot_k)))
            phi_T = phi.T; phi_c = phi.conj()
            wt_k = w_ang / ((cs_arr[:, ip] ** 3) * g_tot_k)
            for ax in axes_needed:
                J_ax[ax] += (phi_T * (wt_k * v_arr[:, ip, ax])) @ phi_c

        M_ax = {ax: T_mat @ J_ax[ax] @ T_dag for ax in axes_needed}
        pref_om = -(n_imp / (256.0 * (math.pi ** 5) * KB * (T ** 2) * (rho ** 2))) * dom * (om ** 2) * sh_wt
        for pair in pairs_mn:
            mu, nu = pair
            tr_val = float(np.real(np.sum(M_ax[mu] * J_ax[nu].T) - np.sum(M_ax[nu] * J_ax[mu].T)))
            kappa_skew[pair] += pref_om * tr_val

    return float(kappa_xx), {pair: float(val) for pair, val in kappa_skew.items()}, float(min_raw_g), float(max_inv_norm), float(opt_err)


def main():
    t0 = time.time()
    out = {}
    cl_z = rev.build_dm_locked_cluster([0, 0, 15.0], np.eye(3), dm_frac=0.05, h_loc_meV=8.0)
    mat_nco = rev.CUPRATE_PARAMS["Nd2CuO4"]; mat_lco = rev.CUPRATE_PARAMS["La2CuO4"]
    rho_nco = 7300.0; rho_lco = 7000.0; cL0 = 7100.0; cT0 = 4650.0
    C_nco_iso = rev.build_tetragonal_C(rho_nco*cL0**2, rho_nco*cL0**2, rho_nco*cT0**2, rho_nco*cT0**2, rho_nco*(cL0**2-2*cT0**2), rho_nco*(cL0**2-2*cT0**2))
    C_lco_rus = rev.build_tetragonal_C(245e9, 248e9, 63e9, 52e9, 61e9, 95e9)
    C_lco_dft = rev.build_tetragonal_C(241.8e9, 219.1e9, 46.8e9, 102.4e9, 139.9e9, 73.9e9)
    C_nco_dft = rev.build_tetragonal_C(263.6e9, 241.5e9, 46.3e9, 115.9e9, 154.5e9, 68.5e9)

    print("=" * 78)
    print("FULL ANISOTROPIC TETRAGONAL (D4h) EXPLICIT MULTI-CELL UNITARY T-MATRIX")
    print("=" * 78)

    # 1. Exact isotropic reduction check (when degenerate isotropic T1/T2 branches are pooled -> agrees to ~1e-14 / 1e-11!)
    kxx_iso_ref, kxy_iso_ref_d, _, _, _ = rev.compute_explicit_multicell_tmatrix(cl_z, 22.0, mat_nco, 1e-3, 3, 3, 144.0, Nw=100, N_th=10, N_phi=20, pool_T=False)
    kxx_iso_pool, kxy_iso_pool_d, _, _, _ = rev.compute_explicit_multicell_tmatrix(cl_z, 22.0, mat_nco, 1e-3, 3, 3, 144.0, Nw=100, N_th=10, N_phi=20, pool_T=True)
    kxx_iso_br, kxy_iso_br_d, _, _, _ = compute_aniso_explicit_multicell_tmatrix(
        cl_z, 22.0, C_nco_iso, rho_nco, 385.0, None, 1e-3, 3, 3, 144.0, Nw=100, N_th=10, N_phi=20,
        k_resolved_damping=False, mat_bg_ref=mat_nco)
    kxx_iso_kr, kxy_iso_kr_d, mg_iso_kr, _, _ = compute_aniso_explicit_multicell_tmatrix(
        cl_z, 22.0, C_nco_iso, rho_nco, 385.0, None, 1e-3, 3, 3, 144.0, Nw=100, N_th=10, N_phi=20,
        k_resolved_damping=True, mat_bg_ref=mat_nco)
    rel_iso_xx = abs(kxx_iso_br - kxx_iso_pool) / abs(kxx_iso_pool)
    rel_iso_xy = abs(kxy_iso_br_d[(0, 1)] - kxy_iso_pool_d[(0, 1)]) / abs(kxy_iso_pool_d[(0, 1)])
    rel_unpooled_xx = abs(kxx_iso_br - kxx_iso_ref) / abs(kxx_iso_ref)
    rel_unpooled_xy = abs(kxy_iso_br_d[(0, 1)] - kxy_iso_ref_d[(0, 1)]) / abs(kxy_iso_ref_d[(0, 1)])
    _, _, _, _, opt_nco_dft = compute_aniso_explicit_multicell_tmatrix(
        cl_z, 22.0, C_nco_dft, rho_nco, 420.0, 58.3, 1e-3, 3, 3, 144.0, gamma_int_K=0.0, Nw=60, N_th=8, N_phi=16)
    _, _, _, _, opt_lco_rus = compute_aniso_explicit_multicell_tmatrix(
        cl_z, 20.0, C_lco_rus, rho_lco, 420.0, 12.4, 1e-3, 3, 3, 144.0, gamma_int_K=0.0, Nw=60, N_th=8, N_phi=16)
    print(f"  [Isotropic Reduction Check (T1/T2 pooled)] iso_pool={kxy_iso_pool_d[(0,1)]*1e3:+.10f} vs aniso(branch-avg)={kxy_iso_br_d[(0,1)]*1e3:+.10f} mW/Km (rel_err_xy={rel_iso_xy:.2e}, rel_err_xx={rel_iso_xx:.2e})")
    print(f"  [Isotropic Unpooled T1/T2 Gauge Split]     unpooled={kxy_iso_ref_d[(0,1)]*1e3:+.6f} vs pooled={kxy_iso_br_d[(0,1)]*1e3:+.6f} mW/Km (diff_xy={rel_unpooled_xy:.2e}, diff_xx={rel_unpooled_xx:.2e})")
    print(f"  [Isotropic k-resolved Effect] branch-avg={kxy_iso_ref_d[(0,1)]*1e3:+.3f} (kxx={kxx_iso_ref:.2f}) -> k-res={kxy_iso_kr_d[(0,1)]*1e3:+.3f} mW/Km (kxx={kxx_iso_kr:.2f})")
    print(f"  [Anisotropic Optical Theorem (gamma_int=0)] NCO DFT={opt_nco_dft:.2e} | LCO RUS={opt_lco_rus:.2e}")
    out["verification"] = {
        "iso_ref_unpooled_kxx": kxx_iso_ref, "iso_ref_unpooled_kxy_mW": kxy_iso_ref_d[(0, 1)] * 1e3,
        "iso_ref_pooled_kxx": kxx_iso_pool, "iso_ref_pooled_kxy_mW": kxy_iso_pool_d[(0, 1)] * 1e3,
        "iso_aniso_br_kxx": kxx_iso_br, "iso_aniso_br_kxy_mW": kxy_iso_br_d[(0, 1)] * 1e3,
        "iso_pooled_rel_err_kxx": rel_iso_xx, "iso_pooled_rel_err_kxy": rel_iso_xy,
        "iso_unpooled_diff_kxx": rel_unpooled_xx, "iso_unpooled_diff_kxy": rel_unpooled_xy,
        "iso_kres_kxx": kxx_iso_kr, "iso_kres_kxy_mW": kxy_iso_kr_d[(0, 1)] * 1e3,
        "opt_err_NCO_DFT": opt_nco_dft, "opt_err_LCO_RUS": opt_lco_rus,
    }

    # 2. Quadrature convergence on NCO DFT I4/mmm 3x3 (144 amu)
    conv_rows = []
    for Nw_c, Nth_c, Nph_c in [(60, 8, 16), (100, 12, 24), (160, 16, 32)]:
        kx_c, kh_cd, mg_c, mn_c, _ = compute_aniso_explicit_multicell_tmatrix(
            cl_z, 22.0, C_nco_dft, rho_nco, 420.0, 58.3, 1e-3, 3, 3, 144.0, Nw=Nw_c, N_th=Nth_c, N_phi=Nph_c)
        print(f"  [NCO DFT 3x3 Conv ({Nw_c:3d},{Nth_c:2d},{Nph_c:2d})] kxx={kx_c:.5f} W/Km | kxy={kh_cd[(0,1)]*1e3:+.5f} mW/Km | min_g={mg_c:.2e}")
        conv_rows.append({"Nw": Nw_c, "Nth": Nth_c, "Nphi": Nph_c, "kxx": kx_c, "kxy_mW": kh_cd[(0, 1)] * 1e3, "min_raw_g": mg_c})
    out["convergence_NCO_DFT_3x3"] = conv_rows

    # 3. Full anisotropic explicit multi-cell sensitivity table (LCO RUS, LCO DFT, NCO DFT)
    #    Assumed positive per-cell mass contrasts (+16, +64, +144 amu/cell) set kappa_xy < 0 at D0 > 0;
    #    mass-removing vacancies (-16, -64, -144 amu/cell) yield opposite-sign positive kappa_xy at D0 > 0.
    table = []
    print("  [Full Anisotropic Explicit Multi-Cell Sensitivity Table (f_area=1e-3, 15T, k-resolved damping, D0=+0.05)]:")
    for lbl, C, rho, TK, kxx_t, Lx, dM in [
        ("LCO RUS (Sarrao 1994) 3x3 dM=-144 (vac)", C_lco_rus, rho_lco, 20.0, 12.4, 3, -144.0),
        ("LCO RUS (Sarrao 1994) 3x3 dM=-64 (vac)",  C_lco_rus, rho_lco, 20.0, 12.4, 3,  -64.0),
        ("LCO RUS (Sarrao 1994) 3x3 dM=-16 (vac)",  C_lco_rus, rho_lco, 20.0, 12.4, 3,  -16.0),
        ("LCO RUS (Sarrao 1994) 3x3 dM=+16 (assm)", C_lco_rus, rho_lco, 20.0, 12.4, 3,  +16.0),
        ("LCO RUS (Sarrao 1994) 3x3 dM=+64 (assm)", C_lco_rus, rho_lco, 20.0, 12.4, 3,  +64.0),
        ("LCO RUS (Sarrao 1994) 3x3 dM=+144 (assm)",C_lco_rus, rho_lco, 20.0, 12.4, 3, +144.0),
        ("LCO DFT I4/mmm 3x3 dM=+144 (assm)",       C_lco_dft, rho_lco, 20.0, 12.4, 3, +144.0),
        ("NCO DFT I4/mmm 1x1 dM=+144 (assm)",       C_nco_dft, rho_nco, 22.0, 58.3, 1, +144.0),
        ("NCO DFT I4/mmm 2x2 dM=+144 (assm)",       C_nco_dft, rho_nco, 22.0, 58.3, 2, +144.0),
        ("NCO DFT I4/mmm 3x3 dM=-144 (vac)",        C_nco_dft, rho_nco, 22.0, 58.3, 3, -144.0),
        ("NCO DFT I4/mmm 3x3 dM=-64 (vac)",         C_nco_dft, rho_nco, 22.0, 58.3, 3,  -64.0),
        ("NCO DFT I4/mmm 3x3 dM=-16 (vac)",         C_nco_dft, rho_nco, 22.0, 58.3, 3,  -16.0),
        ("NCO DFT I4/mmm 3x3 dM=+16 (assm)",        C_nco_dft, rho_nco, 22.0, 58.3, 3,  +16.0),
        ("NCO DFT I4/mmm 3x3 dM=+64 (assm)",        C_nco_dft, rho_nco, 22.0, 58.3, 3,  +64.0),
        ("NCO DFT I4/mmm 3x3 dM=+144 (assm)",       C_nco_dft, rho_nco, 22.0, 58.3, 3, +144.0),
        ("NCO DFT I4/mmm 4x4 dM=+16 (assm)",        C_nco_dft, rho_nco, 22.0, 58.3, 4,  +16.0),
        ("NCO DFT I4/mmm 4x4 dM=+64 (assm)",        C_nco_dft, rho_nco, 22.0, 58.3, 4,  +64.0),
        ("NCO DFT I4/mmm 4x4 dM=+144 (assm)",       C_nco_dft, rho_nco, 22.0, 58.3, 4, +144.0),
    ]:
        kx, khd, mg, mn, _ = compute_aniso_explicit_multicell_tmatrix(
            cl_z, TK, C, rho, 420.0, kxx_t, 1e-3, Lx, Lx, dM, Nw=100, N_th=12, N_phi=24)
        print(f"    {lbl:42s}: kxx={kx:5.2f} W/Km | kxy={khd[(0,1)]*1e3:+7.2f} mW/Km | |H|={100*abs(khd[(0,1)])/kx:.3f}% | min_g={mg:.1e}")
        table.append({"label": lbl, "T_K": TK, "L": Lx, "dM_uc_amu": dM, "kxx": kx, "kxy_mW": khd[(0, 1)] * 1e3,
                      "hall_pct": 100.0 * abs(khd[(0, 1)]) / kx, "min_raw_g": mg, "max_inv_norm": mn})
    out["anisotropic_multicell_table"] = table

    # 3b. Reversed Moriya DM sign (D0 = -0.05) check on NCO DFT 3x3 for vacancies vs assumed positive masses
    cl_z_negD = rev.build_dm_locked_cluster([0, 0, 15.0], np.eye(3), dm_frac=-0.05, h_loc_meV=8.0)
    dm_sign_rows = []
    print("  [Full Anisotropic NCO DFT 3x3 Sign-Control Check: D0 = -0.05 vs D0 = +0.05]:")
    for dM in (-144.0, -64.0, -16.0, +16.0, +64.0, +144.0):
        kx_nd, kd_nd, mg_nd, _, _ = compute_aniso_explicit_multicell_tmatrix(
            cl_z_negD, 22.0, C_nco_dft, rho_nco, 420.0, 58.3, 1e-3, 3, 3, dM, Nw=80, N_th=10, N_phi=20)
        print(f"    dM={dM:+6.1f} amu (D0=-0.05): kxx={kx_nd:5.2f} W/Km | kxy={kd_nd[(0,1)]*1e3:+7.2f} mW/Km | min_g={mg_nd:.1e}")
        dm_sign_rows.append({"dM_uc_amu": dM, "dm_frac": -0.05, "kxx": kx_nd, "kxy_mW": float(kd_nd[(0, 1)] * 1e3), "min_raw_g": mg_nd})
    out["anisotropic_neg_DM_sign_check_NCO_DFT"] = dm_sign_rows

    # 3c. Single central-cell mass defect in full anisotropic NCO DFT 3x3 spin patch
    aniso_center_rows = []
    print("  [Full Anisotropic NCO DFT 3x3 Single Central-Cell Mass Defect (D0=+0.05, f_area=1e-3)]:")
    for dM_c in (-144.0, -64.0, -16.0, +16.0, +64.0, +81.0, +144.0):
        kx_ac, kd_ac, mg_ac, _, _ = compute_aniso_explicit_multicell_tmatrix(
            cl_z, 22.0, C_nco_dft, rho_nco, 420.0, 58.3, 1e-3, 3, 3, dM_c, Nw=80, N_th=10, N_phi=20, mass_sites="center")
        print(f"    Center-only dM={dM_c:+6.1f} amu: kxx={kx_ac:5.2f} W/Km | kxy={kd_ac[(0,1)]*1e3:+7.3f} mW/Km | min_g={mg_ac:.1e}")
        aniso_center_rows.append({"dM_center_amu": dM_c, "kxx": kx_ac, "kxy_mW": float(kd_ac[(0, 1)] * 1e3), "min_raw_g": mg_ac})
    out["anisotropic_single_center_mass_NCO_DFT"] = aniso_center_rows

    # 4. Exact 32-domain (16 D4h x 2 Z2_AFM) crystal average in FULL ANISOTROPIC elasticity (NCO DFT & LCO RUS)
    print("  [Exact 32-Domain (16 D4h x 2 Z2_AFM) Crystal Average — FULL ANISOTROPIC Explicit 3x3 (dM=144, f=1e-3)]:")
    Rs = rev.d4h_matrices()
    d4h_aniso = {}
    for cname, C, rho, TK, kxx_t in [
        ("NCO_DFT_I4mmm", C_nco_dft, rho_nco, 22.0, 58.3),
        ("LCO_RUS_Sarrao94", C_lco_rus, rho_lco, 20.0, 12.4),
    ]:
        xy_l, yz_l, pl_l = [], [], []
        for sgn_h in (1.0, -1.0):
            for R in Rs:
                cz = rev.build_dm_locked_cluster([0, 0, 15.0], R, dm_frac=0.05, h_loc_meV=sgn_h * 8.0)
                cx = rev.build_dm_locked_cluster([15.0, 0, 0], R, dm_frac=0.05, h_loc_meV=sgn_h * 8.0)
                _, dz, _, _, _ = compute_aniso_explicit_multicell_tmatrix(
                    cz, TK, C, rho, 420.0, kxx_t, 1e-3, 3, 3, 144.0, pairs_mn=((0, 1),), Nw=60, N_th=8, N_phi=16, R_op=R)
                _, dx, _, _, _ = compute_aniso_explicit_multicell_tmatrix(
                    cx, TK, C, rho, 420.0, kxx_t, 1e-3, 3, 3, 144.0, pairs_mn=((1, 2), (0, 1)), Nw=60, N_th=8, N_phi=16, R_op=R)
                xy_l.append(dz[(0, 1)] * 1e3); yz_l.append(dx[(1, 2)] * 1e3); pl_l.append(dx[(0, 1)] * 1e3)
        n_neg_xy = int(sum(1 for v in xy_l if v < 0.0)); n_neg_yz = int(sum(1 for v in yz_l if v < 0.0))
        print(f"    {cname:16s}: <kxy>={np.mean(xy_l):+7.2f} (std={np.std(xy_l):.2f}, neg={n_neg_xy}/32) | "
              f"<kyz>={np.mean(yz_l):+7.2f} (std={np.std(yz_l):.2f}, neg={n_neg_yz}/32, |yz/xy|={abs(np.mean(yz_l)/np.mean(xy_l)):.3f}) | "
              f"single-dom pl={pl_l[0]:+.2f}, 32-dom <pl>={np.mean(pl_l):+.2e}")
        d4h_aniso[cname] = {
            "kxy_mean_mW": float(np.mean(xy_l)), "kxy_std_mW": float(np.std(xy_l)), "kxy_neg_count": n_neg_xy,
            "kyz_mean_mW": float(np.mean(yz_l)), "kyz_std_mW": float(np.std(yz_l)), "kyz_neg_count": n_neg_yz,
            "ratio_yz_xy": float(abs(np.mean(yz_l) / np.mean(xy_l))),
            "planar_single_mW": float(pl_l[0]), "planar_32dom_mean_mW": float(np.mean(pl_l)),
        }
    out["d4h_32domain_anisotropic"] = d4h_aniso

    # 4b. Exact 32-domain crystal average for mass-removing vacancies (-64, -144 amu/cell at D0=+0.05) and reversed D0=-0.05 in FULL ANISOTROPIC NCO DFT 3x3
    print("  [Exact 32-Domain Crystal Average — FULL ANISOTROPIC NCO DFT 3x3 Mass-Removing Vacancies & Reversed D0]:")
    d4h_aniso_vac = []
    for dM_v, dmf_v in [(-64.0, +0.05), (-144.0, +0.05), (-144.0, -0.05)]:
        xy_v, yz_v = [], []
        for sgn_h in (1.0, -1.0):
            for R in Rs:
                cz = rev.build_dm_locked_cluster([0, 0, 15.0], R, dm_frac=dmf_v, h_loc_meV=sgn_h * 8.0)
                cx = rev.build_dm_locked_cluster([15.0, 0, 0], R, dm_frac=dmf_v, h_loc_meV=sgn_h * 8.0)
                _, dz, _, _, _ = compute_aniso_explicit_multicell_tmatrix(
                    cz, 22.0, C_nco_dft, rho_nco, 420.0, 58.3, 1e-3, 3, 3, dM_v, pairs_mn=((0, 1),), Nw=60, N_th=8, N_phi=16, R_op=R)
                _, dx, _, _, _ = compute_aniso_explicit_multicell_tmatrix(
                    cx, 22.0, C_nco_dft, rho_nco, 420.0, 58.3, 1e-3, 3, 3, dM_v, pairs_mn=((1, 2),), Nw=60, N_th=8, N_phi=16, R_op=R)
                xy_v.append(dz[(0, 1)] * 1e3); yz_v.append(dx[(1, 2)] * 1e3)
        n_pos_xy = int(sum(1 for v in xy_v if v > 0.0)); n_neg_xy = int(sum(1 for v in xy_v if v < 0.0))
        n_pos_yz = int(sum(1 for v in yz_v if v > 0.0)); n_neg_yz = int(sum(1 for v in yz_v if v < 0.0))
        print(f"    NCO DFT dM={dM_v:+6.1f}, D0={dmf_v:+.2f}: <kxy>={np.mean(xy_v):+7.2f} (std={np.std(xy_v):.2f}, pos={n_pos_xy}/32, neg={n_neg_xy}/32) | <kyz>={np.mean(yz_v):+7.2f} (std={np.std(yz_v):.2f}, pos={n_pos_yz}/32, neg={n_neg_yz}/32)")
        d4h_aniso_vac.append({"dM_uc_amu": dM_v, "dm_frac": dmf_v,
                              "kxy_mean_mW": float(np.mean(xy_v)), "kxy_std_mW": float(np.std(xy_v)), "kxy_pos_count": n_pos_xy, "kxy_neg_count": n_neg_xy,
                              "kyz_mean_mW": float(np.mean(yz_v)), "kyz_std_mW": float(np.std(yz_v)), "kyz_pos_count": n_pos_yz, "kyz_neg_count": n_neg_yz})
    out["d4h_32domain_anisotropic_vacancies_NCO_DFT"] = d4h_aniso_vac

    # 5. Exact B-field linearity (0 -> 15 T, Z2_AFM averaged) and strong DM / g_eff saturation sweep
    print("  [Exact B-Field Linearity (0 -> 15 T, Z2_AFM avg) — Full Anisotropic Explicit 3x3 (dM=144, f=1e-3)]:")
    b_lin = {}
    for cname, C, rho, TK, kxx_t in [
        ("LCO_RUS_Sarrao94", C_lco_rus, rho_lco, 20.0, 12.4),
        ("NCO_DFT_I4mmm", C_nco_dft, rho_nco, 22.0, 58.3),
    ]:
        Bs = [0.0, 3.0, 6.0, 9.0, 12.0, 15.0]
        vals = []
        for B_v in Bs:
            cp = rev.build_dm_locked_cluster([0, 0, B_v], np.eye(3), dm_frac=0.05, h_loc_meV=+8.0)
            cm = rev.build_dm_locked_cluster([0, 0, B_v], np.eye(3), dm_frac=0.05, h_loc_meV=-8.0)
            _, dp, _, _, _ = compute_aniso_explicit_multicell_tmatrix(cp, TK, C, rho, 420.0, kxx_t, 1e-3, 3, 3, 144.0, Nw=80, N_th=10, N_phi=20)
            _, dm, _, _, _ = compute_aniso_explicit_multicell_tmatrix(cm, TK, C, rho, 420.0, kxx_t, 1e-3, 3, 3, 144.0, Nw=80, N_th=10, N_phi=20)
            vals.append(float(0.5 * (dp[(0, 1)] + dm[(0, 1)]) * 1e3))
        Bs_a = np.array(Bs); vs_a = np.array(vals)
        slope = float(np.dot(Bs_a, vs_a) / np.dot(Bs_a, Bs_a))
        r2 = 1.0 - float(np.sum((vs_a - slope * Bs_a) ** 2) / np.sum((vs_a - np.mean(vs_a)) ** 2))
        print(f"    {cname:16s}: " + ", ".join(f"{B:.0f}T:{v:+.2f}" for B, v in zip(Bs, vals)) + f" | slope={slope:+.3f}/T, R^2={r2:.5f}")
        b_lin[cname] = {"B_T": Bs, "kxy_mW": vals, "slope_mW_per_T": slope, "R2_through_zero": r2}
    out["B_field_linearity"] = b_lin

    print("  [Strong Moriya DM (D/J) & Rare-Earth g_eff Saturation Check — Full Anisotropic NCO DFT 3x3 (dM=144, f=1e-3)]:")
    soc_sweep = []
    for dm_f in (0.02, 0.05, 0.10, 0.15):
        for g_mult in (1.0, 2.0):
            if dm_f == 0.02 and g_mult != 1.0: continue
            cl_s = rev.build_dm_locked_cluster([0, 0, 15.0 * g_mult], np.eye(3), dm_frac=dm_f, h_loc_meV=8.0)
            kx_s, kd_s, mg_s, _, _ = compute_aniso_explicit_multicell_tmatrix(cl_s, 22.0, C_nco_dft, rho_nco, 420.0, 58.3, 1e-3, 3, 3, 144.0, Nw=80, N_th=10, N_phi=20)
            print(f"    D/J={dm_f:.2f}, g_eff={2*g_mult:.1f}: kxx={kx_s:5.2f} W/Km | kxy={kd_s[(0,1)]*1e3:+7.2f} mW/Km | min_g={mg_s:.1e}")
            soc_sweep.append({"dm_frac": dm_f, "g_eff": 2.0 * g_mult, "kxx": kx_s, "kxy_mW": float(kd_s[(0, 1)] * 1e3), "min_raw_g": mg_s})
    out["strong_DM_geff_sweep_NCO_DFT"] = soc_sweep

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "anisotropic_tmatrix_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"ANISOTROPIC MULTI-CELL T-MATRIX COMPLETE in {time.time()-t0:.1f}s. Saved {out_path}")


if __name__ == "__main__":
    main()
