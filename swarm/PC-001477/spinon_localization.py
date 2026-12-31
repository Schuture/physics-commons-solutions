"""
Module 2 (PC-001477): Exact 2D Triangular-Lattice Spinon Localization,
Planar Domain-Wall Transmission, Landauer-Buttiker kappa_0/T Bounds,
and Multi-Realization Magnetic-Field (10 T) Sensitivity Audit for
beta'-EtMe3Sb[Pd(dmit)2]2.

Self-contained module used by run_all.py.
"""
import math
import time
import numpy as np
from scipy import linalg

# Fundamental constants (SI)
KB = 1.380649e-23        # J / K
HBAR = 1.054571817e-34   # J s
H_PLANCK = 2.0 * math.pi * HBAR
MU_B = 9.2740100783e-24  # J / T
NA = 6.02214076e23       # mol^-1

# Material constants for beta'-EtMe3Sb[Pd(dmit)2]2 (Kato 2022, Fujiyama 2025)
T_PRIME = 0.907
D_PERP = 18.37e-10       # interlayer spacing c sin(beta)/2 (m)
A_DIM = 45.28e-20        # area per dimer in ab-plane (m^2)
A0 = math.sqrt(2.0 * A_DIM / math.sqrt(3.0))  # 7.23e-10 m
J_EXCH_K = 250.0         # K

# Thermal conductance quantum per spin-degenerate channel per layer in mW K^-2 cm^-1:
GQ_SPIN_DEG_MW_K2_CM = 10.0 * (2.0 * (math.pi ** 2) * (KB ** 2) / (3.0 * H_PLANCK)) / D_PERP
# Exact triangular-lattice strip geometry: each slice runs along a_2 (width W_phys = M * a0),
# while adjacent slices advance perpendicular by d_slice = (sqrt(3)/2) * a0 (L_phys = (sqrt(3)/2) * L * a0).
# For L = M: sigma / G_Q = (L_phys / W_phys) * G = (sqrt(3)/2) * G.
D_SLICE = 0.5 * math.sqrt(3.0) * A0  # 6.262e-10 m
GEOM_SQ = 0.5 * math.sqrt(3.0)       # 0.8660254


def slice_matrices(M, x_idx, model="sfs", t_prime=T_PRIME, W_site=0.0, W_bond=0.0,
                   phi_y=0.0, rng=None):
    H0 = np.zeros((M, M), dtype=np.complex128)
    V = np.zeros((M, M), dtype=np.complex128)
    if W_site > 0.0 and rng is not None:
        np.fill_diagonal(H0, rng.uniform(-0.5 * W_site, 0.5 * W_site, size=M))
    sign_y = 1.0 if model == "sfs" else (1.0 if (x_idx % 2 == 0) else -1.0)

    if W_bond > 0.0 and rng is not None:
        rb = 1.0 + rng.uniform(-W_bond, W_bond, size=M)
        ra = 1.0 + rng.uniform(-W_bond, W_bond, size=M)
        rd = 1.0 + rng.uniform(-W_bond, W_bond, size=M)
    else:
        rb = ra = rd = np.ones(M)

    idx = np.arange(M)
    idx_p = (idx + 1) % M
    if phi_y != 0.0:
        py = np.where(idx == M - 1, np.exp(1j * phi_y), 1.0 + 0.0j)
        H0[idx, idx_p] = -sign_y * rb * py
        H0[idx_p, idx] = -sign_y * rb * np.conj(py)
        V[idx, idx] = -ra
        td_sign = 1.0 if model == "sfs" else sign_y
        V[idx, idx_p] = -td_sign * t_prime * rd * py
    else:
        H0[idx, idx_p] = -sign_y * rb
        H0[idx_p, idx] = -sign_y * rb
        V[idx, idx] = -ra
        td_sign = 1.0 if model == "sfs" else sign_y
        V[idx, idx_p] = -td_sign * t_prime * rd
    return H0, V


def sancho_rubio_surface_gf(E, H_cell, V_cell, eta=1e-9, max_iter=80, tol=1e-12):
    N = H_cell.shape[0]
    zI = (E + 1j * eta) * np.eye(N, dtype=np.complex128)

    eps, eps_s = H_cell.copy(), H_cell.copy()
    alpha, beta = V_cell.copy(), V_cell.conj().T.copy()
    for _ in range(max_iter):
        g_inv = zI - eps
        X = linalg.solve(g_inv, alpha, assume_a="gen")
        Y = linalg.solve(g_inv, beta, assume_a="gen")
        eps_s = eps_s + alpha @ Y
        eps = eps + alpha @ Y + beta @ X
        alpha = alpha @ X
        beta = beta @ Y
        if max(linalg.norm(alpha, ord=np.inf), linalg.norm(beta, ord=np.inf)) < tol:
            break
    g_right = linalg.inv(zI - eps_s)

    eps, eps_s = H_cell.copy(), H_cell.copy()
    alpha, beta = V_cell.conj().T.copy(), V_cell.copy()
    for _ in range(max_iter):
        g_inv = zI - eps
        X = linalg.solve(g_inv, alpha, assume_a="gen")
        Y = linalg.solve(g_inv, beta, assume_a="gen")
        eps_s = eps_s + alpha @ Y
        eps = eps + alpha @ Y + beta @ X
        alpha = alpha @ X
        beta = beta @ Y
        if max(linalg.norm(alpha, ord=np.inf), linalg.norm(beta, ord=np.inf)) < tol:
            break
    g_left = linalg.inv(zI - eps_s)
    return g_left, g_right


def lead_self_energies(E, M, model="sfs", t_prime=T_PRIME, phi_y=0.0, eta=1e-9):
    if model == "sfs":
        H0, V = slice_matrices(M, 0, model="sfs", t_prime=t_prime, phi_y=phi_y)
        gL, gR = sancho_rubio_surface_gf(E, H0, V, eta=eta)
        return V.conj().T @ gL @ V, V @ gR @ V.conj().T
    else:
        H_e, V_e = slice_matrices(M, 0, model="dirac", t_prime=t_prime, phi_y=phi_y)
        H_o, V_o = slice_matrices(M, 1, model="dirac", t_prime=t_prime, phi_y=phi_y)
        H_cell = np.zeros((2 * M, 2 * M), dtype=np.complex128)
        H_cell[:M, :M] = H_e
        H_cell[M:, M:] = H_o
        H_cell[:M, M:] = V_e
        H_cell[M:, :M] = V_e.conj().T
        V_cell = np.zeros((2 * M, 2 * M), dtype=np.complex128)
        V_cell[M:, :M] = V_o
        gL, gR = sancho_rubio_surface_gf(E, H_cell, V_cell, eta=eta)
        return V_o.conj().T @ gL[M:, M:] @ V_o, V_o @ gR[:M, :M] @ V_o.conj().T


def rgf_landauer_conductance(E, M, L, model="sfs", W_site=0.0, W_bond=0.0,
                             t_prime=T_PRIME, phi_y=0.0, eta=1e-9, rng=None,
                             Sigma_L=None, Sigma_R=None, wall_params=None):
    if Sigma_L is None or Sigma_R is None:
        Sigma_L, Sigma_R = lead_self_energies(E, M, model=model, t_prime=t_prime, phi_y=phi_y, eta=eta)
    Gamma_L = 1j * (Sigma_L - Sigma_L.conj().T)
    Gamma_R = 1j * (Sigma_R - Sigma_R.conj().T)
    zI = (E + 1j * eta) * np.eye(M, dtype=np.complex128)

    H0, V_prev = slice_matrices(M, 0, model=model, t_prime=t_prime, W_site=W_site, W_bond=W_bond, phi_y=phi_y, rng=rng)
    if wall_params is not None:
        xs, ww, Vw, dtw = wall_params
        if xs <= 0 < xs + ww:
            H0 = (1.0 + dtw) * H0 + Vw * np.eye(M)
            V_prev = (1.0 + dtw) * V_prev
    G_nn = linalg.inv(zI - H0 - Sigma_L)
    G_1n = G_nn.copy()

    for x in range(1, L):
        H_x, V_x = slice_matrices(M, x, model=model, t_prime=t_prime, W_site=W_site, W_bond=W_bond, phi_y=phi_y, rng=rng)
        if wall_params is not None:
            xs, ww, Vw, dtw = wall_params
            if xs <= x < xs + ww:
                H_x = (1.0 + dtw) * H_x + Vw * np.eye(M)
                V_x = (1.0 + dtw) * V_x
        self_e = V_prev.conj().T @ G_nn @ V_prev
        if x == L - 1:
            G_nn = linalg.inv(zI - H_x - self_e - Sigma_R)
        else:
            G_nn = linalg.inv(zI - H_x - self_e)
        G_1n = G_1n @ V_prev @ G_nn
        V_prev = V_x

    G = float(np.real(np.trace(Gamma_L @ G_1n @ Gamma_R @ G_1n.conj().T)))
    return max(G, 0.0)


def rgf_localization_length(E, M, L_steps, model="sfs", W_site=0.0, W_bond=0.0,
                            t_prime=T_PRIME, seed=42, block_size=250):
    """Exact MacKinnon-Kramer quasi-1D localization length lambda_M (orthogonal class AI, float64 RGF)."""
    rng = np.random.default_rng(seed)
    EI = E * np.eye(M, dtype=np.float64)
    idx = np.arange(M)
    idx_p = (idx + 1) % M

    def real_slice(x_idx):
        H0 = np.zeros((M, M), dtype=np.float64)
        V = np.zeros((M, M), dtype=np.float64)
        if W_site > 0.0:
            np.fill_diagonal(H0, rng.uniform(-0.5 * W_site, 0.5 * W_site, size=M))
        sign_y = 1.0 if model == "sfs" else (1.0 if (x_idx % 2 == 0) else -1.0)
        if W_bond > 0.0:
            rb = 1.0 + rng.uniform(-W_bond, W_bond, size=M)
            ra = 1.0 + rng.uniform(-W_bond, W_bond, size=M)
            rd = 1.0 + rng.uniform(-W_bond, W_bond, size=M)
        else:
            rb = ra = rd = np.ones(M)
        H0[idx, idx_p] = -sign_y * rb
        H0[idx_p, idx] = -sign_y * rb
        V[idx, idx] = -ra
        td_sign = 1.0 if model == "sfs" else sign_y
        V[idx, idx_p] = -td_sign * t_prime * rd
        return H0, V

    H0, V_prev = real_slice(0)
    G_nn = linalg.inv(EI - H0)
    G_1n = G_nn.copy()

    log_accum = 0.0
    block_lyaps = []
    block_accum = 0.0
    n_warm = 200
    for x in range(1, n_warm + L_steps + 1):
        H_x, V_x = real_slice(x)
        self_e = V_prev.T @ G_nn @ V_prev
        G_nn = linalg.inv(EI - H_x - self_e)
        G_1n = G_1n @ V_prev @ G_nn
        V_prev = V_x

        frob = float(np.sqrt(np.sum(G_1n * G_1n)))
        if frob > 0.0 and math.isfinite(frob):
            G_1n /= frob
            step_log = math.log(frob)
        else:
            G_1n = np.eye(M, dtype=np.float64) / math.sqrt(M)
            step_log = -50.0
        if x > n_warm:
            log_accum += step_log
            block_accum += step_log
            if (x - n_warm) % block_size == 0:
                block_lyaps.append(-block_accum / block_size)
                block_accum = 0.0

    gamma_mean = -log_accum / L_steps
    gamma_se = float(np.std(block_lyaps, ddof=1) / math.sqrt(len(block_lyaps))) if len(block_lyaps) > 1 else 0.0
    lam_M = 1.0 / gamma_mean if gamma_mean > 1e-12 else 1e12
    lam_M_err = (gamma_se / (gamma_mean ** 2)) if gamma_mean > 1e-12 else 0.0
    return float(lam_M), float(lam_M_err), float(gamma_mean), float(gamma_se)


def clean_band_properties(t_prime=T_PRIME, Nk=400):
    k = np.linspace(-math.pi, math.pi, Nk, endpoint=False)
    kx, ky = np.meshgrid(k, k, indexing="ij")
    E_sfs = -2.0 * np.cos(kx) - 2.0 * np.cos(ky) - 2.0 * t_prime * np.cos(kx + ky)
    ef_sfs = float(np.median(E_sfs))

    de = 0.025
    w = np.exp(-0.5 * ((E_sfs - ef_sfs) / de) ** 2) / (math.sqrt(2.0 * math.pi) * de)
    dos_spinless = float(np.mean(w))
    dos_both_spins = 2.0 * dos_spinless

    dE_dk1 = 2.0 * np.sin(kx) + 2.0 * t_prime * np.sin(kx + ky)
    dE_dk2 = 2.0 * np.sin(ky) + 2.0 * t_prime * np.sin(kx + ky)
    vx_a0 = dE_dk1 - 0.5 * dE_dk2
    vy_a0 = 0.5 * math.sqrt(3.0) * dE_dk2
    v_rms_a0 = math.sqrt(float(np.mean(w * (vx_a0 ** 2 + vy_a0 ** 2)) / dos_spinless))
    vx2_avg = float(np.mean(w * (vx_a0 ** 2)) / dos_spinless)
    drude_g2d_per_ell_a0 = 2.0 * math.pi * dos_spinless / (0.5 * math.sqrt(3.0)) * (vx2_avg / v_rms_a0)

    R_GAS = NA * KB
    ts_for_gamma15 = (math.pi ** 2 / 3.0) * R_GAS * dos_both_spins / 0.015
    ts_for_gamma18 = (math.pi ** 2 / 3.0) * R_GAS * dos_both_spins / 0.018
    ts_for_gamma20 = (math.pi ** 2 / 3.0) * R_GAS * dos_both_spins / 0.020

    def _dirac_univ_tensor(tp):
        C_sum = np.zeros((2, 2), dtype=np.float64)
        for k2_0 in (+0.5 * math.pi, -0.5 * math.pi):
            k1_0 = 0.5 * math.pi
            dhx_dk1 = 2.0 * math.sin(k1_0)
            dhz_dk2 = 2.0 * math.sin(k2_0)
            dhy_dk12 = 2.0 * tp * math.cos(k1_0 + k2_0)
            J = np.array([
                [dhx_dk1, 0.0],
                [0.5 * dhy_dk12, 0.5 * math.sqrt(3.0) * dhy_dk12],
                [-0.5 * dhz_dk2, 0.5 * math.sqrt(3.0) * dhz_dk2],
            ])
            M_met = J.T @ J
            C_sum += 2.0 * M_met / math.sqrt(abs(np.linalg.det(M_met)))
        pref = 10.0 * (KB ** 2) / (6.0 * HBAR * D_PERP)
        return float(pref * C_sum[0, 0]), float(pref * C_sum[1, 1])

    k_iso_xx, k_iso_yy = _dirac_univ_tensor(1.0)
    k_tp_xx, k_tp_yy = _dirac_univ_tensor(t_prime)
    assert abs(k_iso_xx - k_iso_yy) / k_iso_xx < 1e-12

    return {
        "ef_sfs": ef_sfs,
        "dos_sfs_both_spins_per_dimer_ts": dos_both_spins,
        "sfs_drude_g2d_per_ell_a0": drude_g2d_per_ell_a0,
        "ts_K_for_gamma_15": ts_for_gamma15,
        "ts_K_for_gamma_18": ts_for_gamma18,
        "ts_K_for_gamma_20": ts_for_gamma20,
        "GQ_spin_deg_mW_K2_cm": GQ_SPIN_DEG_MW_K2_CM,
        "GEOM_SQ": GEOM_SQ,
        "D_SLICE_nm": D_SLICE * 1e9,
        "kappa_dirac_univ_isotropic_mW_K2_cm": k_iso_xx,
        "kappa_dirac_univ_xx_mW_K2_cm": k_tp_xx,
        "kappa_dirac_univ_yy_mW_K2_cm": k_tp_yy,
    }


def verify_dirac_universal_kubo(Nk_list=(120, 240, 360, 480, 640), eta=0.04, t_prime=T_PRIME):
    """Exact momentum-space Kubo verification for C6-symmetric staggered (0, pi) flux Dirac spinons."""
    res = []
    A_mag = math.sqrt(3.0)
    pref = 10.0 * (2.0 * math.pi * (KB ** 2) / (3.0 * HBAR * D_PERP)) / A_mag
    for Nk in Nk_list:
        k1 = np.linspace(-0.5 * math.pi, 0.5 * math.pi, Nk, endpoint=False)
        k2 = np.linspace(-math.pi, math.pi, 2 * Nk, endpoint=False)
        K1, K2 = np.meshgrid(k1, k2, indexing="ij")
        hx = -2.0 * np.cos(K1)
        hy = 2.0 * t_prime * np.sin(K1 + K2)
        hz = -2.0 * np.cos(K2)
        im_g = -eta / (hx ** 2 + hy ** 2 + hz ** 2 + eta ** 2)
        dhx_dk1 = 2.0 * np.sin(K1)
        dhy_dk12 = 2.0 * t_prime * np.cos(K1 + K2)
        dhz_dk2 = 2.0 * np.sin(K2)
        dhx_dqX, dhx_dqY = dhx_dk1, 0.0
        dhy_dqX, dhy_dqY = 0.5 * dhy_dk12, 0.5 * math.sqrt(3.0) * dhy_dk12
        dhz_dqX, dhz_dqY = -0.5 * dhz_dk2, 0.5 * math.sqrt(3.0) * dhz_dk2
        k_xx = float(pref * np.mean(2.0 * (dhx_dqX ** 2 + dhy_dqX ** 2 + dhz_dqX ** 2) * (im_g ** 2)))
        k_yy = float(pref * np.mean(2.0 * (dhx_dqY ** 2 + dhy_dqY ** 2 + dhz_dqY ** 2) * (im_g ** 2)))
        res.append({"Nk": Nk, "eta": eta, "kappa_xx_mW_K2_cm": k_xx, "kappa_yy_mW_K2_cm": k_yy})
    return res


def test_macroscopic_domain_walls(ef_sfs):
    width_conv = []
    for M in [24, 48, 72, 96]:
        SL, SR = lead_self_energies(ef_sfs, M, model="sfs")
        G_clean = rgf_landauer_conductance(ef_sfs, M, 8, model="sfs", Sigma_L=SL, Sigma_R=SR)
        G_wall = rgf_landauer_conductance(ef_sfs, M, 8, model="sfs", Sigma_L=SL, Sigma_R=SR,
                                          wall_params=(2, 3, 0.2, -0.20))
        width_conv.append({"M": M, "G_clean_channels": G_clean, "G_wall": G_wall, "T_wall_avg": G_wall / G_clean})

    M = 48
    SL_s, SR_s = lead_self_energies(ef_sfs, M, model="sfs")
    G0_s = rgf_landauer_conductance(ef_sfs, M, 10, model="sfs", Sigma_L=SL_s, Sigma_R=SR_s)
    wall_cases = [
        ("Cation domain wall (dt=-10%, w=2)", 2, 0.0, -0.10),
        ("Strong exchange wall (dt=-15%, V=0.15, w=3)", 3, 0.15, -0.15),
        ("Severe strain wall (dt=-30%, V=0.5, w=4)", 4, 0.50, -0.30),
        ("Half-severed bond plane (dt=-50%, V=1.0, w=3)", 3, 1.00, -0.50),
        ("Extreme 80%-cut barrier (dt=-80%, V=2.0, w=3)", 3, 2.00, -0.80),
        ("Near-crack 95%-cut (dt=-95%, V=4.0, w=3)", 3, 4.00, -0.95),
    ]
    wall_sweep = []
    ell0_um = 0.10
    kappa_clean = 1.93
    for label, ww, Vw, dtw in wall_cases:
        Gw = rgf_landauer_conductance(ef_sfs, M, 10, model="sfs", Sigma_L=SL_s, Sigma_R=SR_s,
                                      wall_params=(3, ww, Vw, dtw))
        Tw = Gw / G0_s
        out_row = {"label": label, "w_a0": ww, "V_wall": Vw, "dt_frac": dtw, "T_wall": Tw}
        for xi_um in [1.0, 5.0, 15.0]:
            ell_eff = 1.0 / (1.0 / ell0_um + (1.0 - Tw) / (xi_um * max(Tw, 1e-12)))
            out_row[f"kappa_xi{int(xi_um)}um"] = kappa_clean * (ell_eff / ell0_um)
        wall_sweep.append(out_row)

    req_Tw = {}
    for xi_um in [1.0, 5.0, 15.0]:
        for name, target in [("Sherbrooke_0.02", 0.02), ("Fudan_0.004", 0.004)]:
            ell_req = ell0_um * (target / kappa_clean)
            rhs = xi_um * (1.0 / ell_req - 1.0 / ell0_um)
            req_Tw[f"{name}_xi{int(xi_um)}um"] = 1.0 / (1.0 + rhs)

    return {"width_convergence": width_conv, "wall_sweep": wall_sweep, "required_T_wall_bounds": req_Tw}


def _project_2d_wl(k_ref, L_ref_slices, L_phi_nm, lam_nm=None):
    unit_k = GQ_SPIN_DEG_MW_K2_CM
    L_ref_nm = L_ref_slices * D_SLICE * 1e9
    g_ref = k_ref / unit_k
    if g_ref <= 0.5:
        xi_nm = lam_nm if lam_nm is not None else (2.0 * L_ref_nm / max(-math.log(max(g_ref, 1e-30)), 0.5))
        return k_ref * math.exp(-2.0 * (L_phi_nm - L_ref_nm) / max(xi_nm, 0.5)), xi_nm
    xi_wl_nm = L_ref_nm * math.exp(math.pi * (g_ref - 0.5))
    xi_nm = min(xi_wl_nm, 1e8)
    g_lphi = g_ref - (1.0 / math.pi) * math.log(L_phi_nm / L_ref_nm)
    if g_lphi > 0.5:
        return unit_k * g_lphi, xi_nm
    return unit_k * 0.5 * math.exp(-2.0 * (L_phi_nm - xi_wl_nm) / max(xi_wl_nm, 0.5)), xi_nm


def scaling_2d_extrapolation(landauer_rows, mk_dict, param_key, drude_factor=None):
    """
    Combine L=64 dimensionless 2D sheet conductance g_2D(64) = GEOM_SQ * G_spinless = kappa_0^typ(64) / GQ_SPIN_DEG
    with 2D orthogonal-class weak-localization RG to project macroscopic kappa_0(l_phi)/T
    at l_phi = 0.5, 1.0, 5.0 um (when l_phi is not cut off by dephasing).
    """
    unit_k = GQ_SPIN_DEG_MW_K2_CM
    out = []
    for e in landauer_rows:
        pv = e[param_key]
        row64 = [r for r in e["by_L"] if r["L"] == 64][0]
        k64 = row64["kappa0_T_typ"]
        g64 = k64 / unit_k
        mk_key = f"{pv:.2f}" if (param_key == "W_bond" or abs(pv * 10 - round(pv * 10)) > 1e-6) else f"{pv:.1f}"
        lam64_nm = None
        if mk_key in mk_dict:
            lam64_nm = [r["lambda_M_nm"] for r in mk_dict[mk_key] if r["M"] == 64][0]
        if pv == 0.0:
            out.append({
                param_key: pv,
                "kappa0_T_L64": k64,
                "g_2D_L64": g64,
                "lambda_64_nm": None,
                "xi_2D_est_nm": None,
                "kappa0_T_at_0.5um": k64,
                "kappa0_T_at_1.0um": k64,
                "kappa0_T_at_5.0um": k64,
            })
            continue
        k05, xi_nm = _project_2d_wl(k64, 64, 500.0, lam_nm=lam64_nm)
        k10, _ = _project_2d_wl(k64, 64, 1000.0, lam_nm=lam64_nm)
        k50, _ = _project_2d_wl(k64, 64, 5000.0, lam_nm=lam64_nm)
        row_out = {
            param_key: pv,
            "kappa0_T_L64": k64,
            "kappa0_T_L64_log_se": row64["log_se"],
            "g_2D_L64": g64,
            "lambda_64_nm": lam64_nm,
            "xi_2D_est_nm": xi_nm,
            "kappa0_T_at_0.5um": k05,
            "kappa0_T_at_1.0um": k10,
            "kappa0_T_at_5.0um": k50,
        }
        if drude_factor is not None:
            row_out["implied_drude_ell_s_nm"] = float((g64 / drude_factor) * A0 * 1e9)
        out.append(row_out)
    return out


def run_localization_and_landauer(ef_sfs, drude_factor):
    M_list = [12, 20, 32, 48, 64]
    L_by_M = {12: 6000, 20: 5000, 32: 4000, 48: 3000, 64: 2000}

    def run_mk(model, E_val, param_name, param_vals, seed_base):
        res = {}
        for pv in param_vals:
            rows = []
            for M in M_list:
                Ls = L_by_M[M]
                kw = {"W_site": pv} if param_name == "W_site" else {"W_bond": pv}
                lam_slices, err_slices, _, _ = rgf_localization_length(
                    E_val, M, Ls, model=model, seed=seed_base + M + int(round(pv * 100)), block_size=250, **kw
                )
                lam_a0 = 0.5 * math.sqrt(3.0) * lam_slices
                err_a0 = 0.5 * math.sqrt(3.0) * err_slices
                rows.append({
                    "M": M, "L_steps": Ls,
                    "lambda_M_a0": lam_a0, "lambda_M_err": err_a0,
                    "Lambda_M_over_M": lam_a0 / M, "Lambda_err": err_a0 / M,
                    "lambda_M_nm": lam_a0 * A0 * 1e9,
                    "lambda_M_nm_err": err_a0 * A0 * 1e9,
                })
            k = f"{pv:.2f}" if (param_name == "W_bond" or abs(pv * 10 - round(pv * 10)) > 1e-6) else f"{pv:.1f}"
            res[k] = rows
        return res

    mk_sfs = run_mk("sfs", ef_sfs, "W_site", [3.6, 4.0, 4.6, 5.0, 6.0, 8.0], 1000)
    mk_sfs_bond = run_mk("sfs", ef_sfs, "W_bond", [0.65, 0.72, 0.84, 0.90, 1.00], 1500)
    mk_dirac = run_mk("dirac", 0.0, "W_site", [2.0, 3.0, 3.8, 4.2, 5.0, 6.0, 8.0], 2000)
    mk_dirac_bond = run_mk("dirac", 0.0, "W_bond", [0.50, 0.65, 0.72, 0.86, 1.00], 2500)

    L_land = [12, 16, 24, 32, 48, 64]
    ns_by_L = {12: 20, 16: 20, 24: 16, 32: 14, 48: 14, 64: 24}
    leads_sfs = {L: lead_self_energies(ef_sfs, L, model="sfs") for L in L_land}
    leads_dir = {L: lead_self_energies(0.5, L, model="dirac") for L in L_land}

    def run_land_grid(model, E_val, param_name, param_vals, leads_dict, seed_base):
        out = []
        for pv in param_vals:
            entry = {param_name: pv, "by_L": []}
            for L in L_land:
                ns = 1 if pv == 0.0 else ns_by_L[L]
                SL, SR = leads_dict[L]
                vals = []
                for s in range(ns):
                    rng = np.random.default_rng(seed_base + 1000 * L + int(round(pv * 1000)) + s)
                    kw = {"W_site": pv} if param_name == "W_site" else {"W_bond": pv}
                    G = rgf_landauer_conductance(E_val, L, L, model=model, rng=rng, Sigma_L=SL, Sigma_R=SR, **kw)
                    vals.append(GEOM_SQ * GQ_SPIN_DEG_MW_K2_CM * G)
                arr = np.array(vals)
                log_arr = np.log(np.maximum(arr, 1e-30))
                entry["by_L"].append({
                    "L": L,
                    "kappa0_T_mean": float(np.mean(arr)),
                    "kappa0_T_se": float(np.std(arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0,
                    "kappa0_T_typ": float(math.exp(float(np.mean(log_arr)))),
                    "log_se": float(np.std(log_arr, ddof=1) / math.sqrt(len(arr))) if len(arr) > 1 else 0.0,
                })
            out.append(entry)
        return out

    landauer_sfs = run_land_grid("sfs", ef_sfs, "W_site", [1.0, 2.0, 3.0, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 5.0, 6.0, 8.0], leads_sfs, 30000)
    landauer_sfs_bond = run_land_grid("sfs", ef_sfs, "W_bond", [0.30, 0.50, 0.65, 0.70, 0.73, 0.76, 0.84, 0.86, 0.90, 1.00], leads_sfs, 40000)
    landauer_dirac = run_land_grid("dirac", 0.0, "W_site", [0.0, 1.0, 2.0, 3.0, 3.5, 3.8, 4.0, 4.2, 4.5, 5.0, 6.0, 8.0], leads_dir, 50000)
    landauer_dirac_bond = run_land_grid("dirac", 0.0, "W_bond", [0.30, 0.50, 0.65, 0.72, 0.78, 0.86, 0.90, 1.00], leads_dir, 60000)

    # +1 size step beyond L=64 (L=80) for Korringa-calibrated SFS disorder points
    SL80, SR80 = lead_self_energies(ef_sfs, 80, model="sfs")
    sfs_L80_check = []
    for pname, pv in [("W_site", 3.6), ("W_site", 3.8), ("W_site", 4.0), ("W_site", 4.6),
                      ("W_bond", 0.65), ("W_bond", 0.72), ("W_bond", 0.84)]:
        vals = []
        for s in range(12):
            rng = np.random.default_rng(75000 + int(round(pv * 1000)) + s)
            kw = {pname: pv}
            G = rgf_landauer_conductance(ef_sfs, 80, 80, model="sfs", rng=rng, Sigma_L=SL80, Sigma_R=SR80, **kw)
            vals.append(GEOM_SQ * GQ_SPIN_DEG_MW_K2_CM * G)
        log_arr = np.log(np.maximum(vals, 1e-30))
        k80 = float(math.exp(float(np.mean(log_arr))))
        k05_from_80, xi80 = _project_2d_wl(k80, 80, 500.0)
        sfs_L80_check.append({
            "param": pname, "value": pv, "L": 80,
            "kappa0_T_L80": k80,
            "log_se": float(np.std(log_arr, ddof=1) / math.sqrt(len(vals))),
            "kappa0_T_at_0.5um_from_L80": k05_from_80,
            "xi_WL_nm": xi80,
        })

    # Transverse-twist-averaged Dirac L=64 verification (eliminates M = 0 mod 4 zero-mode spike)
    phis = [math.pi * (k + 0.5) / 4.0 for k in range(4)]
    leads_dir_tw = [lead_self_energies(0.5, 64, model="dirac", phi_y=p) for p in phis]
    dirac_twist_landauer_L64 = []
    for pname, pv in [("W_site", 0.0), ("W_site", 3.8), ("W_site", 4.2), ("W_site", 5.0),
                      ("W_bond", 0.72), ("W_bond", 0.87)]:
        ns_t = 1 if pv == 0.0 else 6
        vals = []
        for s in range(ns_t):
            gtw = []
            for ip, p in enumerate(phis):
                rng = np.random.default_rng(88000 + int(round(pv * 1000)) + s)
                kw = {pname: pv} if pv > 0.0 else {}
                G = rgf_landauer_conductance(0.0, 64, 64, model="dirac", phi_y=p, rng=rng,
                                             Sigma_L=leads_dir_tw[ip][0], Sigma_R=leads_dir_tw[ip][1], **kw)
                gtw.append(GEOM_SQ * GQ_SPIN_DEG_MW_K2_CM * G)
            vals.append(float(np.mean(gtw)))
        ktyp = float(math.exp(float(np.mean(np.log(np.maximum(vals, 1e-30))))))
        k05_tw, xi_tw = _project_2d_wl(ktyp, 64, 500.0) if pv > 0.0 else (ktyp, None)
        dirac_twist_landauer_L64.append({
            "param": pname, "value": pv, "L": 64, "n_phi_y": 4,
            "kappa0_T_L64_twist_avg": ktyp,
            "g_2D_L64_twist_avg": ktyp / GQ_SPIN_DEG_MW_K2_CM,
            "kappa0_T_at_0.5um_twist_avg": k05_tw,
            "xi_WL_nm_twist_avg": xi_tw,
        })

    # Sensitivity check: evaluating SFS Landauer at disorder-shifted half-filling E_F(W) vs clean E_F(0)
    sfs_ef_shift_check = []
    for pname, pv, ef_w in [("W_site", 3.8, 0.618), ("W_site", 4.0, 0.605), ("W_site", 4.6, 0.567),
                            ("W_bond", 0.70, 0.625), ("W_bond", 0.73, 0.612), ("W_bond", 0.84, 0.565)]:
        SLw, SRw = lead_self_energies(ef_w, 64, model="sfs")
        vals = []
        for s in range(20):
            rng = np.random.default_rng(91000 + int(round(pv * 1000)) + s)
            kw = {pname: pv}
            G = rgf_landauer_conductance(ef_w, 64, 64, model="sfs", rng=rng, Sigma_L=SLw, Sigma_R=SRw, **kw)
            vals.append(GEOM_SQ * GQ_SPIN_DEG_MW_K2_CM * G)
        k64_w = float(math.exp(float(np.mean(np.log(np.maximum(vals, 1e-30))))))
        k05_w, xi_w = _project_2d_wl(k64_w, 64, 500.0)
        sfs_ef_shift_check.append({
            "param": pname, "value": pv, "ef_half_filling": ef_w,
            "kappa0_T_L64": k64_w, "kappa0_T_at_0.5um": k05_w, "xi_WL_nm": xi_w,
        })

    return {
        "mk_sfs_onsite": mk_sfs,
        "mk_sfs_bond": mk_sfs_bond,
        "mk_dirac_onsite": mk_dirac,
        "mk_dirac_bond": mk_dirac_bond,
        "landauer_sfs_onsite": landauer_sfs,
        "landauer_sfs_bond": landauer_sfs_bond,
        "landauer_dirac_onsite": landauer_dirac,
        "landauer_dirac_bond": landauer_dirac_bond,
        "sfs_L80_convergence_check": sfs_L80_check,
        "sfs_ef_shift_check": sfs_ef_shift_check,
        "dirac_L64_transverse_twist_check": dirac_twist_landauer_L64,
        "scaling_extrapolation_0.5um": {
            "sfs_onsite": scaling_2d_extrapolation(landauer_sfs, mk_sfs, "W_site", drude_factor=drude_factor),
            "sfs_bond": scaling_2d_extrapolation(landauer_sfs_bond, mk_sfs_bond, "W_bond", drude_factor=drude_factor),
            "dirac_onsite": scaling_2d_extrapolation(landauer_dirac, mk_dirac, "W_site"),
            "dirac_bond": scaling_2d_extrapolation(landauer_dirac_bond, mk_dirac_bond, "W_bond"),
        },
    }


def _build_twisted_triangular_H(L, model="sfs", W_site=0.0, W_bond=0.0, t_prime=T_PRIME,
                                phi_x=0.0, phi_y=0.0, rng=None):
    """Complex Hermitian L x L triangular-lattice Hamiltonian with boundary twists (phi_x, phi_y)."""
    if rng is None:
        rng = np.random.default_rng(42)
    N = L * L
    H = np.zeros((N, N), dtype=np.complex128)
    if W_site > 0.0:
        np.fill_diagonal(H, rng.uniform(-0.5 * W_site, 0.5 * W_site, size=N))
    ex = np.exp(1j * phi_x)
    ey = np.exp(1j * phi_y)
    for x in range(L):
        xp = (x + 1) % L
        px = ex if x == L - 1 else 1.0
        sign_y = 1.0 if model == "sfs" else (1.0 if (x % 2 == 0) else -1.0)
        td_base = t_prime if model == "sfs" else (sign_y * t_prime)
        for y in range(L):
            yp = (y + 1) % L
            py = ey if y == L - 1 else 1.0
            i = x * L + y
            ja = xp * L + y
            ta = 1.0 * (1.0 + rng.uniform(-W_bond, W_bond)) if W_bond > 0.0 else 1.0
            H[i, ja] += -ta * px
            H[ja, i] += -ta * np.conj(px)
            jb = x * L + yp
            tb = sign_y * (1.0 + rng.uniform(-W_bond, W_bond)) if W_bond > 0.0 else sign_y
            H[i, jb] += -tb * py
            H[jb, i] += -tb * np.conj(py)
            jd = xp * L + yp
            td = td_base * (1.0 + rng.uniform(-W_bond, W_bond)) if W_bond > 0.0 else td_base
            pd = px * py
            H[i, jd] += -td * pd
            H[jd, i] += -td * np.conj(pd)
    return H


def magnetic_field_sensitivity_test(ts_list=(125.0, 440.9), H_tesla=10.0, T_K=0.3):
    """Multi-realization (n_s=4, 4x4 twist, L=20) bulk 10 T DOS audit + clean Dirac & random-singlet C(10 T)."""
    h_K = 2.0 * MU_B * H_tesla / KB

    def dirac_clean_C_over_T(T, h):
        u = np.linspace(-30.0, 30.0, 6000)
        ker = (u ** 2) / (4.0 * (np.cosh(0.5 * u) ** 2))
        return sum(float(np.trapezoid(np.abs(sgn * h + T * u) * ker, u)) for sgn in (+0.5, -0.5))

    c0_dirac = dirac_clean_C_over_T(T_K, 0.0)
    cH_dirac = dirac_clean_C_over_T(T_K, h_K)

    dis_results = []
    ev_cache = {}
    twists = [(2.0 * math.pi * (ix + 0.5) / 4.0, 2.0 * math.pi * (iy + 0.5) / 4.0) for ix in range(4) for iy in range(4)]
    cases = [
        ("dirac", 1.0, 0.0), ("dirac", 2.0, 0.0), ("dirac", 3.0, 0.0),
        ("dirac", 3.8, 0.0), ("dirac", 4.0, 0.0), ("dirac", 4.2, 0.0),
        ("dirac", 4.5, 0.0), ("dirac", 5.0, 0.0), ("dirac", 5.2, 0.0),
        ("dirac", 0.0, 0.65), ("dirac", 0.0, 0.72), ("dirac", 0.0, 0.80), ("dirac", 0.0, 0.87),
        ("sfs", 0.0, 0.0), ("sfs", 3.6, 0.0), ("sfs", 3.8, 0.0), ("sfs", 4.0, 0.0), ("sfs", 4.6, 0.0),
        ("sfs", 0.0, 0.65), ("sfs", 0.0, 0.72), ("sfs", 0.0, 0.84),
    ]
    for model, Ws, Wb in cases:
        ns_m = 1 if (Ws == 0.0 and Wb == 0.0) else 4
        evals_all = []
        for s in range(ns_m):
            rng = np.random.default_rng(30000 + int(round(Ws * 100)) + int(round(Wb * 1000)) + 97 * s + (0 if model == "sfs" else 50))
            for (px, py) in twists:
                evals_all.append(np.linalg.eigvalsh(
                    _build_twisted_triangular_H(20, model=model, W_site=Ws, W_bond=Wb, phi_x=px, phi_y=py, rng=rng)
                ))
        ev = np.concatenate(evals_all)
        ef = 0.0 if model == "dirac" else float(np.median(ev))
        ev_cache[(model, Ws, Wb)] = (ev, ef)

    sig = 0.05
    for ts_K in ts_list:
        h_ts = h_K / ts_K
        for (model, Ws, Wb), (ev, ef) in ev_cache.items():
            dos_at = lambda e0: float(np.mean(np.exp(-0.5 * ((ev - e0) / sig) ** 2) / (math.sqrt(2.0 * math.pi) * sig)))
            rho_0 = dos_at(ef)
            rho_H = 0.5 * (dos_at(ef + 0.5 * h_ts) + dos_at(ef - 0.5 * h_ts))
            dis_results.append({
                "ts_K": ts_K, "model": model, "W_site": Ws, "W_bond": Wb,
                "rho_0": rho_0, "rho_10T": rho_H,
                "rel_change_pct": 100.0 * (rho_H - rho_0) / rho_0,
            })

    rs_results = []
    ld = np.linspace(math.log(1e-4), math.log(J_EXCH_K), 4000)
    D_arr = np.exp(ld)
    for alpha_s in [0.0, 0.3, 0.5]:
        w_D = (D_arr ** (-alpha_s)) * D_arr
        def rs_C(T, h):
            E0, Ep, Ez, Em = np.zeros_like(D_arr), D_arr - h, D_arr, D_arr + h
            Emin = np.minimum(E0, Ep)
            e0 = np.exp(np.clip(-(E0 - Emin) / T, -500.0, 0.0))
            ep = np.exp(np.clip(-(Ep - Emin) / T, -500.0, 0.0))
            ez = np.exp(np.clip(-(Ez - Emin) / T, -500.0, 0.0))
            em = np.exp(np.clip(-(Em - Emin) / T, -500.0, 0.0))
            Z = e0 + ep + ez + em
            d0, dp, dz, dm = E0 - Emin, Ep - Emin, Ez - Emin, Em - Emin
            Ebar = (d0 * e0 + dp * ep + dz * ez + dm * em) / Z
            E2bar = (d0 ** 2 * e0 + dp ** 2 * ep + dz ** 2 * ez + dm ** 2 * em) / Z
            return float(np.trapezoid(w_D * (E2bar - Ebar ** 2) / (T ** 2), ld))
        C0, CH = rs_C(T_K, 0.0), rs_C(T_K, h_K)
        rs_results.append({"alpha_s": alpha_s, "C_10T_over_C_0": CH / C0, "rel_change_pct": 100.0 * (CH - C0) / C0})

    return {
        "H_tesla": H_tesla, "Zeeman_h_K": h_K, "T_K": T_K,
        "clean_dirac_C10T_over_C0": cH_dirac / c0_dirac,
        "clean_dirac_rel_change_pct": 100.0 * (cH_dirac / c0_dirac - 1.0),
        "disordered_lattice_dos": dis_results,
        "random_singlet_C": rs_results,
    }


def run_module2():
    t0 = time.time()
    clean = clean_band_properties()
    kubo_dirac = verify_dirac_universal_kubo()
    assert abs(kubo_dirac[-1]["kappa_xx_mW_K2_cm"] - clean["kappa_dirac_univ_xx_mW_K2_cm"]) / clean["kappa_dirac_univ_xx_mW_K2_cm"] < 0.02
    assert abs(kubo_dirac[-1]["kappa_yy_mW_K2_cm"] - clean["kappa_dirac_univ_yy_mW_K2_cm"]) / clean["kappa_dirac_univ_yy_mW_K2_cm"] < 0.02

    walls = test_macroscopic_domain_walls(clean["ef_sfs"])
    for r in walls["width_convergence"]:
        assert abs(r["G_clean_channels"] - round(r["G_clean_channels"])) < 1e-5

    loc = run_localization_and_landauer(clean["ef_sfs"], clean["sfs_drude_g2d_per_ell_a0"])
    mag = magnetic_field_sensitivity_test()
    return {
        "clean_band": clean,
        "dirac_kubo_verification": kubo_dirac,
        "macroscopic_walls": walls,
        "localization_and_landauer": loc,
        "magnetic_field_10T": mag,
        "elapsed_s": time.time() - t0,
    }


if __name__ == "__main__":
    res = run_module2()
    print(f"Module 2 complete in {res['elapsed_s']:.1f} s")
