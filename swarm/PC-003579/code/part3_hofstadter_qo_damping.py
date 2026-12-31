#!/usr/bin/env python3
"""
Part III: Exact Peierls-substituted Hofstadter recursive Green's function (RGF)
quantum oscillations of the reconstructed YBCO nodal diamond pocket, exact
Lifshitz-Kosevich temperature dependence in both pure 2P-CDW and one-loop
purely vestigial CDW+4e coexistence (rho_2e = 0, E_Bog = 0.282 meV),
anomalously weak damping at hbar*wc/Delta_PG <= 0.06 (Hsu et al. 2102.04927),
direct head-to-head comparison with uniform d-wave SC (Brandt-Pesch-Tewordt /
Maki-Stephen and anisotropic BCS), exact real-space finite-xi_CDW disordered
Hofstadter cylinder verification of Gannot-Ramshaw-Kivelson Bragg-scattering
Dingle damping, and scoped end-to-end field onset B_on(B) combining Parts I-III.
"""
import json
import os
import time
import numpy as np
import numba as nb
from scipy.optimize import brentq
from scipy.special import wofz

# Physical constants
HBAR = 1.054571817e-34
ME = 9.1093837015e-31
EV = 1.602176634e-19
PHI0 = 2.067833848e-15
KB_MEV = 0.08617333262  # meV / K
A0_YBCO = 3.85e-10      # m
F_BZ_YBCO = 2.0 * PHI0 / (A0_YBCO**2)  # 27901.3 T

TB_DSL_BASE = dict(t=154.0, tp=-24.0, tpp=25.0, tppp=-5.0)


def eps_dsl(kx, ky, tb):
    return (-2.0 * tb['t'] * (np.cos(kx) + np.cos(ky))
            - 4.0 * tb['tp'] * np.cos(kx) * np.cos(ky)
            - 2.0 * tb['tpp'] * (np.cos(2.0 * kx) + np.cos(2.0 * ky))
            - 4.0 * tb['tppp'] * (np.cos(2.0 * kx) * np.cos(ky) + np.cos(2.0 * ky) * np.cos(kx))
            - tb['mu'])


# =============================================================================
# 1. Calibrate Exact 4-Arc Nearest-Neighbor Hofstadter Model to YBCO Band 3
# =============================================================================

def calibrate_4arc_cosine(F_target_T, m_target_me, V_cdw=45.0, qc=0.58):
    """
    Calibrate the 4-arc nearest-neighbor shifted-cosine Hamiltonian H4_cos(qx, qy)
    so its Band-3 central diamond electron pocket matches the exact YBCO Part II
    diamond pocket frequency F_target_T and band cyclotron mass m_target_me to
    better than 1e-4 relative accuracy.
    """
    def H4(qx, qy, t_a, mu_a):
        s_list = [(+qc, +qc), (-qc, +qc), (+qc, -qc), (-qc, -qc)]
        H = np.diag([2.0 * t_a * (2.0 - np.cos(qx - sx) - np.cos(qy - sy)) - mu_a
                     for (sx, sy) in s_list])
        for (i, j) in [(0, 1), (1, 0), (2, 3), (3, 2), (0, 2), (2, 0), (1, 3), (3, 1)]:
            H[i, j] = V_cdw
        return H

    def area_b3(mu_a, t_a, E_lvl=0.0, Nth=120):
        ths = np.linspace(0.0, 2.0 * np.pi, Nth, endpoint=False)
        rs = [brentq(lambda r: np.linalg.eigvalsh(H4(r * np.cos(th), r * np.sin(th), t_a, mu_a))[3] - E_lvl,
                     0.0, 2.2, xtol=1e-11) for th in ths]
        return 0.5 * float(np.sum(np.array(rs)**2) * (2.0 * np.pi / Nth))

    target_A = (F_target_T / F_BZ_YBCO) * 4.0 * np.pi**2
    t_a = 200.0
    for _ in range(7):
        mu_lo = 4.0 * t_a * (1.0 - np.cos(qc)) + 2.0 * V_cdw + 5.0
        mu_a = brentq(lambda m: area_b3(m, t_a) - target_A, mu_lo, 2.8 * t_a, xtol=1e-10)
        Ap = area_b3(mu_a, t_a, +1.0)
        Am = area_b3(mu_a, t_a, -1.0)
        m_b = (HBAR**2 / (2.0 * np.pi)) * (((Ap - Am) / 2.0) / (A0_YBCO**2 * 1e-3 * EV)) / ME
        t_a *= m_b / m_target_me
    mu_lo = 4.0 * t_a * (1.0 - np.cos(qc)) + 2.0 * V_cdw + 5.0
    mu_a = brentq(lambda m: area_b3(m, t_a) - target_A, mu_lo, 2.8 * t_a, xtol=1e-10)
    Ap = area_b3(mu_a, t_a, +1.0)
    Am = area_b3(mu_a, t_a, -1.0)
    m_b = (HBAR**2 / (2.0 * np.pi)) * (((Ap - Am) / 2.0) / (A0_YBCO**2 * 1e-3 * EV)) / ME
    r_tip = brentq(lambda r: np.linalg.eigvalsh(H4(r, 0.0, t_a, mu_a))[3], 0.0, 2.2, xtol=1e-11)
    return {
        't_a': float(t_a), 'mu_a': float(mu_a), 'V_cdw': float(V_cdw), 'qc': float(qc),
        'F_calibrated_T': float(area_b3(mu_a, t_a) / (4.0 * np.pi**2) * F_BZ_YBCO),
        'm_band_calibrated_me': float(m_b),
        'dk_span_a0inv': float(2.0 * r_tip),
    }


# =============================================================================
# 2. Exact Numba-JIT Recursive Block-Tridiagonal Hofstadter Green's Function
# =============================================================================

@nb.njit(cache=False)
def rgf_4arc_dos_at_z(Lx, phi, t_a, mu_a, qc, V, z_eff, th_x, ky_cut=0.58, ky_abs=0.65):
    """
    Exact recursive block-tridiagonal Green's function (Lee & Fisher PRL 1981)
    for the Peierls-substituted 4-arc Hofstadter cylinder of length Lx at
    complex energy argument z_eff = (omega - Sigma^R(omega) + i*Gamma) / Z_qp:
      G^R(z_eff) = (z_eff * I - H)^{-1}.
    A smooth complex absorbing potential i*eta_abs(ky_x) for |ky_x| > ky_abs
    (strictly outside the Band-3 diamond pocket |ky| <= 0.496 and inside the
    outer Band-2 turning point |ky| = 0.811) cleanly absorbs outer-band states
    and open-wall reflections without perturbing Band-3 Landau levels.
    Returns the Band-3-projected (symmetric state |sym>=(1,1,1,1)/2) bulk DOS
    per lattice site: rho(omega) = (-1/pi) * phi * sum_{|ky_x| <= ky_cut} Im <sym|G_xx|sym>.
    """
    sx = np.array([qc, -qc, qc, -qc])
    sy = np.array([qc, qc, -qc, -qc])
    mf = t_a * np.exp(1j * sx)
    mb = t_a * np.exp(-1j * sx)
    xc = 0.5 * (Lx - 1)

    gL = np.zeros((Lx, 4, 4), dtype=np.complex128)
    gR = np.zeros((Lx, 4, 4), dtype=np.complex128)
    M_all = np.zeros((Lx, 4, 4), dtype=np.complex128)
    for x in range(Lx):
        ky_x = 2.0 * np.pi * phi * (x - xc)
        eta_abs = 0.0
        if abs(ky_x) > ky_abs:
            eta_abs = 80.0 * ((abs(ky_x) - ky_abs) / 0.3)**2
        for s in range(4):
            M_all[x, s, s] = z_eff + 1j * eta_abs - ((4.0 * t_a - mu_a) - 2.0 * t_a * np.cos(ky_x - sy[s]))
        ep = -V * np.exp(1j * th_x[x])
        em = -V * np.exp(-1j * th_x[x])
        M_all[x, 0, 1] = ep; M_all[x, 1, 0] = em
        M_all[x, 2, 3] = ep; M_all[x, 3, 2] = em
        M_all[x, 0, 2] = -V; M_all[x, 2, 0] = -V
        M_all[x, 1, 3] = -V; M_all[x, 3, 1] = -V

    gL[0] = np.linalg.inv(M_all[0])
    tmp = np.zeros((4, 4), dtype=np.complex128)
    for x in range(1, Lx):
        for i in range(4):
            for j in range(4):
                tmp[i, j] = M_all[x, i, j] - mf[i] * gL[x - 1, i, j] * mb[j]
        gL[x] = np.linalg.inv(tmp)

    gR[Lx - 1] = np.linalg.inv(M_all[Lx - 1])
    for x in range(Lx - 2, -1, -1):
        for i in range(4):
            for j in range(4):
                tmp[i, j] = M_all[x, i, j] - mb[i] * gR[x + 1, i, j] * mf[j]
        gR[x] = np.linalg.inv(tmp)

    acc = 0.0
    for x in range(1, Lx - 1):
        ky_x = 2.0 * np.pi * phi * (x - xc)
        if abs(ky_x) > ky_cut:
            continue
        for i in range(4):
            for j in range(4):
                tmp[i, j] = (M_all[x, i, j]
                             - mf[i] * gL[x - 1, i, j] * mb[j]
                             - mb[i] * gR[x + 1, i, j] * mf[j])
        Gxx = np.linalg.inv(tmp)
        sval = 0.0j
        for i in range(4):
            for j in range(4):
                sval += 0.25 * Gxx[i, j]
        acc += -np.imag(sval)
    return acc * phi / np.pi


def thermal_rgf_dos(B_T, T_K, cal, Lx, Gamma_meV, Z_qp=1.0, mode='normal',
                    Delta_dSC_rms=0.0, Gamma_v=0.0, N_w=24):
    """Exact thermally-averaged Hofstadter RGF DOS at field B_T and temperature T_K."""
    phi = B_T / F_BZ_YBCO
    th0 = np.zeros(Lx)
    if T_K <= 1e-4:
        w_nodes = np.array([0.0])
        w_wts = np.array([1.0])
    else:
        xs, ws = np.polynomial.legendre.leggauss(N_w)
        u = 6.5 * xs
        w_nodes = 2.0 * KB_MEV * T_K * u
        w_wts = 6.5 * ws / (2.0 * np.cosh(u)**2)
        w_wts /= np.sum(w_wts)

    acc = 0.0
    for w, wt in zip(w_nodes, w_wts):
        if mode == 'normal':
            # G^R = Z_qp / (w - Z_qp*H + i*Gamma) = ( (w + i*Gamma)/Z_qp - H )^{-1}
            z_eff = (w + 1j * Gamma_meV) / Z_qp
        elif mode == 'dSC_BPT':
            # Exact Brandt-Pesch-Tewordt / Maki-Stephen mixed-state vortex self-energy
            z_b = (w + 1j * Gamma_meV) / Gamma_v
            sig_bpt = -1j * np.sqrt(np.pi) * (Delta_dSC_rms**2 / Gamma_v) * wofz(z_b)
            z_eff = w - sig_bpt + 1j * Gamma_meV
        else:
            raise ValueError(mode)
        acc += wt * rgf_4arc_dos_at_z(Lx, phi, cal['t_a'], cal['mu_a'], cal['qc'],
                                      cal['V_cdw'], z_eff, th0, 0.58, 0.65)
    return float(acc)


# =============================================================================
# 3. Independent Cross-Check: Exact Onsager-Landau Spectrum of Full YBCO DSL
# =============================================================================

def exact_onsager_dsl_levels(tb, Q_val, V_cdw=20.0):
    """
    Compute exact Area(E) table of the FULL Dai-Senthil-Lee YBCO 4-arc diamond
    pocket over E in [-140, +140] meV to obtain exact Bohr-Sommerfeld Landau
    levels E_n(B) satisfying A(E_n) = (2 pi e B / hbar) * (n + 1/2).
    """
    def H4(qx, qy):
        ks = [(qx + Q_val / 2, qy + Q_val / 2), (qx - Q_val / 2, qy + Q_val / 2),
              (qx + Q_val / 2, qy - Q_val / 2), (qx - Q_val / 2, qy - Q_val / 2)]
        H = np.diag([eps_dsl(k[0], k[1], tb) for k in ks])
        for (i, j) in [(0, 1), (1, 0), (2, 3), (3, 2), (0, 2), (2, 0), (1, 3), (3, 1)]:
            H[i, j] = V_cdw
        return H

    E_bot = float(np.linalg.eigvalsh(H4(0.0, 0.0))[3])
    E_grid = np.linspace(E_bot + 1.0, 160.0, 121)
    A_grid = np.zeros_like(E_grid)
    ths = np.linspace(0.0, 2.0 * np.pi, 96, endpoint=False)
    for iE, Elvl in enumerate(E_grid):
        rs = []
        for th in ths:
            ct, st = np.cos(th), np.sin(th)
            r_hi = 0.05
            while np.linalg.eigvalsh(H4(r_hi * ct, r_hi * st))[3] < Elvl and r_hi < 1.8:
                r_hi += 0.08
            rs.append(brentq(lambda r: np.linalg.eigvalsh(H4(r * ct, r * st))[3] - Elvl, 0.0, r_hi, xtol=1e-9))
        A_grid[iE] = 0.5 * float(np.sum(np.array(rs)**2) * (2.0 * np.pi / len(ths)))
    return E_grid, A_grid


def onsager_dos(B_T, T_K, E_grid, A_grid, Z_qp=1.0, Gamma_meV=0.45,
                mode='normal', Delta_dSC_rms=0.0, Gamma_v=0.0, d_pocket_dist=None):
    """Exact DOS from Onsager-quantized Landau levels of full DSL Band 3."""
    phi = B_T / F_BZ_YBCO
    dA_LL = 4.0 * np.pi**2 * phi  # 2*pi*e*B/hbar in a0^-2
    n_max = int(A_grid[-1] / dA_LL)
    A_levels = dA_LL * (np.arange(n_max) + 0.5)
    valid = (A_levels >= A_grid[0]) & (A_levels <= A_grid[-1])
    E_n = np.interp(A_levels[valid], A_grid, E_grid)

    if T_K <= 1e-4:
        w_nodes = np.array([0.0]); w_wts = np.array([1.0])
    else:
        xs, ws = np.polynomial.legendre.leggauss(48)
        u = 7.0 * xs
        w_nodes = 2.0 * KB_MEV * T_K * u
        w_wts = 7.0 * ws / (2.0 * np.cosh(u)**2); w_wts /= np.sum(w_wts)

    W = w_nodes[:, None]; E = E_n[None, :]
    if mode == 'normal':
        G = Z_qp / (W - Z_qp * E + 1j * Gamma_meV)
    elif mode == 'dSC_BPT':
        z = (W + 1j * Gamma_meV) / Gamma_v
        sig = -1j * np.sqrt(np.pi) * (Delta_dSC_rms**2 / Gamma_v) * wofz(z)
        G = 1.0 / (W - E - sig + 1j * Gamma_meV)
    elif mode == 'dSC_BCS_avg':
        G = np.zeros_like(W + E, dtype=np.complex128)
        for dd in d_pocket_dist:
            z = W + 1j * Gamma_meV
            G += (z + E) / (z**2 - E**2 - dd**2)
        G /= len(d_pocket_dist)
    else:
        raise ValueError(mode)
    rho_w = (-phi / np.pi) * np.sum(np.imag(G), axis=1)
    return float(np.sum(w_wts * rho_w))


# =============================================================================
# 4. Main Execution, Convergence Tables, LK & Disordered Cylinder Checks
# =============================================================================

def fft_peak_in_band(invB, dos, f_lo=300.0, f_hi=700.0):
    osc = (dos - np.polyval(np.polyfit(invB, dos, 2), invB)) * np.hanning(len(invB))
    spec = np.abs(np.fft.rfft(osc, n=4096))
    freqs = np.fft.rfftfreq(4096, d=(invB[1] - invB[0]))
    band = (freqs > f_lo) & (freqs < f_hi)
    f_pk = float(freqs[band][np.argmax(spec[band])])
    a_pk = float(np.max(spec[band]))
    h2 = (freqs > 1.8 * f_pk) & (freqs < 2.2 * f_pk)
    a_2f = float(np.max(spec[h2])) if np.any(h2) else 0.0
    return f_pk, a_pk, a_2f


def main():
    t0 = time.time()
    outdir = os.environ.get('PC003579_OUTDIR', 'work/PC-003579')
    with open(os.path.join(outdir, 'part1_results.json')) as f:
        p1 = json.load(f)
    with open(os.path.join(outdir, 'part2_results.json')) as f:
        p2 = json.load(f)

    mu_108 = p2['nodal_diamond_pockets']['mu_p0.108_meV']
    tb_108 = dict(TB_DSL_BASE, mu=mu_108)
    Q_108 = 0.308 * 2.0 * np.pi
    pk_info = p2['nodal_diamond_pockets']['YBCO_p0.108_Q0.308_sCDW']
    F_Ons = pk_info['F_Onsager_T']
    m_band = pk_info['m_band_me']
    dk_span_dsl = pk_info['dk_span_a0inv']
    vF_avg = pk_info['vF_avg_meV_a0']

    reg15 = p2['self_energy_regimes']['Delta_b_15meV']
    Z_pocket = reg15['Z_pocket_avg']
    m_ren = reg15['m_renormalized_me']
    T_p2 = np.array([g['T_K'] for g in reg15['Gamma_vs_T']])
    G_p2 = np.array([g['Gamma_TIP_meV'] for g in reg15['Gamma_vs_T']])

    reg_coex = p2['self_energy_regimes']['Coex_Ebog_0.28meV']
    Z_coex = reg_coex['Z_pocket_avg']
    m_ren_coex = reg_coex['m_renormalized_me']
    T_coex = np.array([g['T_K'] for g in reg_coex['Gamma_vs_T']])
    G_coex = np.array([g['Gamma_TIP_meV'] for g in reg_coex['Gamma_vs_T']])

    sd_info = p2['spectral_dichotomy_and_dSC_comparison']
    Delta_PG = sd_info['Delta_PG_avg_meV']
    Delta_dSC_rms = sd_info['uniform_dSC_gap_on_pocket_rms_meV']
    fd_max = pk_info['fd_max']
    d_pocket_dist = Delta_PG * fd_max * np.sin(np.linspace(0.0, np.pi / 2.0, 16))
    d_pocket_dist *= Delta_dSC_rms / np.sqrt(np.mean(d_pocket_dist**2))

    # Calibrate 4-arc cosine Hofstadter model to exact YBCO Band 3
    cal = calibrate_4arc_cosine(F_Ons, m_band, V_cdw=45.0, qc=0.58)
    # Warm up Numba JIT
    _ = rgf_4arc_dos_at_z(120, 0.002, cal['t_a'], cal['mu_a'], cal['qc'], cal['V_cdw'], 0.0 + 1j, np.zeros(120), 0.58, 0.65)

    out = {'hofstadter_model_calibration': cal}

    # =========================================================================
    # A. Exact Peierls Hofstadter RGF Sweep (B = 22..60 T) & Convergence Table
    # =========================================================================
    Gamma_imp = 0.65  # meV (clean regime where fundamental harmonic dominates cleanly!)
    invB_full = np.linspace(1.0 / 60.0, 1.0 / 22.0, 96)
    B_full = 1.0 / invB_full
    Lx_main = 420

    # Convergence table at B = 25 T (worst-case largest orbit radius!) in Lx = 260, 340, 420, 520, 620 and N_w = 12, 20, 28, 40
    conv_rgf = {'Lx_at_B25T_T1K': {}, 'Nw_at_B32T_T4K': {}}
    for lx in [260, 340, 420, 520, 620]:
        val = thermal_rgf_dos(25.0, 1.0, cal, lx, Gamma_imp, Z_qp=Z_pocket, mode='normal', N_w=24)
        conv_rgf['Lx_at_B25T_T1K'][str(lx)] = val
    for nw in [12, 20, 28, 40]:
        val = thermal_rgf_dos(32.0, 4.0, cal, Lx_main, Gamma_imp, Z_qp=Z_pocket, mode='normal', N_w=nw)
        conv_rgf['Nw_at_B32T_T4K'][str(nw)] = val
    out['hofstadter_rgf_convergence'] = conv_rgf

    # Clean Hofstadter FFT frequency across B = 22..60 T at T = 0.04 K
    dos_hof_full = np.array([
        thermal_rgf_dos(B, 0.04, cal, Lx_main, Gamma_imp, Z_qp=Z_pocket, mode='normal')
        for B in B_full
    ])
    F_hof, A_hof, A2_hof = fft_peak_in_band(invB_full, dos_hof_full)

    # =========================================================================
    # B. Lifshitz-Kosevich T-Dependence (0.04..15 K) on B in [25, 45] T
    #    Both Exact Hofstadter RGF AND Independent Full-DSL Onsager Cross-Check!
    # =========================================================================
    invB_win = np.linspace(1.0 / 45.0, 1.0 / 25.0, 48)
    B_win = 1.0 / invB_win
    B_eff_win = 1.0 / float(np.mean(invB_win))
    T_lk = [0.04, 0.3, 0.6, 1.0, 1.5, 2.0, 2.5, 3.0, 4.5, 6.0, 8.0, 10.0, 12.0, 15.0]

    # Exact Onsager DSL table for independent cross-check
    E_dsl_grid, A_dsl_grid = exact_onsager_dsl_levels(tb_108, Q_108, V_cdw=20.0)
    dos_ons_full = np.array([onsager_dos(B, 0.04, E_dsl_grid, A_dsl_grid, Z_qp=Z_pocket, Gamma_meV=Gamma_imp) for B in B_full])
    F_ons_fft, _, _ = fft_peak_in_band(invB_full, dos_ons_full)

    lk_hof_pdw = []; lk_hof_coex = []; lk_hof_bpt = []
    lk_ons_pdw = []; lk_ons_coex = []; lk_ons_bpt = []; lk_ons_bcs = []

    for T_K in T_lk:
        g_pdw_T = float(np.interp(T_K, T_p2, G_p2))
        g_coex_T = float(np.interp(T_K, T_coex, G_coex))
        d_hp = []; d_hc = []; d_hb = []; d_op = []; d_ocx = []; d_ob = []; d_oc = []
        for B in B_win:
            gv = vF_avg * np.sqrt(2.0 * np.pi * B / F_BZ_YBCO)
            d_hp.append(thermal_rgf_dos(B, T_K, cal, Lx_main, Gamma_imp + g_pdw_T, Z_qp=Z_pocket, mode='normal', N_w=24))
            d_hc.append(thermal_rgf_dos(B, T_K, cal, Lx_main, Gamma_imp + g_coex_T, Z_qp=Z_coex, mode='normal', N_w=24))
            d_hb.append(thermal_rgf_dos(B, T_K, cal, Lx_main, Gamma_imp, Z_qp=1.0, mode='dSC_BPT',
                                        Delta_dSC_rms=Delta_dSC_rms, Gamma_v=gv, N_w=24))
            d_op.append(onsager_dos(B, T_K, E_dsl_grid, A_dsl_grid, Z_qp=Z_pocket, Gamma_meV=Gamma_imp + g_pdw_T, mode='normal'))
            d_ocx.append(onsager_dos(B, T_K, E_dsl_grid, A_dsl_grid, Z_qp=Z_coex, Gamma_meV=Gamma_imp + g_coex_T, mode='normal'))
            d_ob.append(onsager_dos(B, T_K, E_dsl_grid, A_dsl_grid, Z_qp=1.0, Gamma_meV=Gamma_imp,
                                    mode='dSC_BPT', Delta_dSC_rms=Delta_dSC_rms, Gamma_v=gv))
            d_oc.append(onsager_dos(B, T_K, E_dsl_grid, A_dsl_grid, Z_qp=1.0, Gamma_meV=Gamma_imp,
                                    mode='dSC_BCS_avg', d_pocket_dist=d_pocket_dist))
        _, ahp, _ = fft_peak_in_band(invB_win, np.array(d_hp))
        _, ahc, _ = fft_peak_in_band(invB_win, np.array(d_hc))
        _, ahb, _ = fft_peak_in_band(invB_win, np.array(d_hb))
        _, aop, _ = fft_peak_in_band(invB_win, np.array(d_op))
        _, aocx, _ = fft_peak_in_band(invB_win, np.array(d_ocx))
        _, aob, _ = fft_peak_in_band(invB_win, np.array(d_ob))
        _, aoc, _ = fft_peak_in_band(invB_win, np.array(d_oc))
        lk_hof_pdw.append({'T_K': T_K, 'amp': ahp, 'Gamma_PDW_meV': g_pdw_T})
        lk_hof_coex.append({'T_K': T_K, 'amp': ahc, 'Gamma_PDW_meV': g_coex_T})
        lk_hof_bpt.append({'T_K': T_K, 'amp': ahb})
        lk_ons_pdw.append({'T_K': T_K, 'amp': aop})
        lk_ons_coex.append({'T_K': T_K, 'amp': aocx})
        lk_ons_bpt.append({'T_K': T_K, 'amp': aob})
        lk_ons_bcs.append({'T_K': T_K, 'amp': aoc})

    def analyze_lk(series, m_ref, B_eff):
        A0 = series[0]['amp']
        c0 = (2.0 * np.pi**2 * (KB_MEV * 1e-3 * EV) * ME) / (HBAR * EV * B_eff)
        x2s = []; drops = []
        for row in series:
            T = row['T_K']
            X = c0 * m_ref * T
            row['X'] = float(X)
            row['A_over_A0'] = float(row['amp'] / A0) if A0 > 0 else 0.0
            row['LK_RT_exact'] = float(X / np.sinh(X)) if X > 1e-5 else 1.0
            if 0.25 <= T <= 1.6:
                x2s.append(X**2)
                drops.append(1.0 - row['A_over_A0'])
        slope = float(np.polyfit(x2s, drops, 1)[0])
        # Fit full m*_LK over T <= 12 K
        Ts = np.array([r['T_K'] for r in series if r['T_K'] <= 12.0])
        As = np.array([r['A_over_A0'] for r in series if r['T_K'] <= 12.0])
        ms = np.linspace(0.1, 2.5, 2401)
        errs = [np.sum(((c0 * m * Ts) / np.sinh(np.maximum(1e-7, c0 * m * Ts)) - As)**2) for m in ms]
        m_fit = float(ms[int(np.argmin(errs))])
        return {
            'A0_abs': float(A0),
            'lowT_LK_slope_vs_X2': slope,
            'exact_FD_slope': 1.0 / 6.0,
            'm_LK_fitted_me': m_fit,
            'series': series,
        }

    an_hp = analyze_lk(lk_hof_pdw, m_ren, B_eff_win)
    an_hc = analyze_lk(lk_hof_coex, m_ren_coex, B_eff_win)
    an_hb = analyze_lk(lk_hof_bpt, m_band, B_eff_win)
    an_op = analyze_lk(lk_ons_pdw, m_ren, B_eff_win)
    an_ocx = analyze_lk(lk_ons_coex, m_ren_coex, B_eff_win)
    an_ob = analyze_lk(lk_ons_bpt, m_band, B_eff_win)
    an_oc = analyze_lk(lk_ons_bcs, m_band, B_eff_win)

    # Field-dependent superconducting damping ratio across B = 20..60 T (T = 0.5 K)
    field_damping = []
    for (B_lo, B_hi) in [(20.0, 26.0), (26.0, 34.0), (34.0, 44.0), (44.0, 60.0)]:
        ib_sub = np.linspace(1.0 / B_hi, 1.0 / B_lo, 32)
        B_sub = 1.0 / ib_sub
        B_mid = 1.0 / float(np.mean(ib_sub))
        rp = np.array([thermal_rgf_dos(B, 0.5, cal, Lx_main, Gamma_imp, Z_qp=Z_pocket, mode='normal', N_w=16) for B in B_sub])
        rb = np.array([thermal_rgf_dos(B, 0.5, cal, Lx_main, Gamma_imp, Z_qp=1.0, mode='dSC_BPT',
                                       Delta_dSC_rms=Delta_dSC_rms,
                                       Gamma_v=vF_avg * np.sqrt(2.0 * np.pi * B / F_BZ_YBCO), N_w=16) for B in B_sub])
        rc = np.array([onsager_dos(B, 0.5, E_dsl_grid, A_dsl_grid, Z_qp=1.0, Gamma_meV=Gamma_imp,
                                   mode='dSC_BCS_avg', d_pocket_dist=d_pocket_dist) for B in B_sub])
        rp_o = np.array([onsager_dos(B, 0.5, E_dsl_grid, A_dsl_grid, Z_qp=Z_pocket, Gamma_meV=Gamma_imp, mode='normal') for B in B_sub])
        _, ap, _ = fft_peak_in_band(ib_sub, rp)
        _, ab, _ = fft_peak_in_band(ib_sub, rb)
        _, ac, _ = fft_peak_in_band(ib_sub, rc)
        _, apo, _ = fft_peak_in_band(ib_sub, rp_o)
        hwc = (HBAR * EV * B_mid / (m_ren * ME)) / (1e-3 * EV)
        field_damping.append({
            'B_window_T': [B_lo, B_hi], 'B_eff_T': B_mid,
            'hbar_wc_meV': float(hwc), 'hbar_wc_over_Delta_PG': float(hwc / Delta_PG),
            'ratio_dSC_BPT_over_PDW_Hofstadter': float(ab / ap),
            'ratio_dSC_BCS_over_PDW_Onsager': float(ac / apo),
        })

    out['hofstadter_QO_and_LK'] = {
        'F_Onsager_exact_T': F_Ons,
        'F_Hofstadter_RGF_FFT_T': F_hof,
        'F_Onsager_DSL_FFT_T': F_ons_fft,
        'Hofstadter_vs_Onsager_rel_diff': abs(F_hof - F_Ons) / F_Ons,
        'second_harmonic_ratio': A2_hof / A_hof,
        'B_eff_LK_window_T': B_eff_win,
        'hbar_wc_over_Delta_PG_at_B20T': sd_info['hbar_wc_over_Delta_PG_20T'],
        'hbar_wc_over_Delta_PG_at_Beff': float(((HBAR * EV * B_eff_win / (m_ren * ME)) / (1e-3 * EV)) / Delta_PG),
        'Hofstadter_PDW_vestigial_CDW': an_hp,
        'Hofstadter_PDW_coex_CDW_4e_1loop': an_hc,
        'Hofstadter_uniform_dSC_BPT': an_hb,
        'Onsager_PDW_vestigial_CDW': an_op,
        'Onsager_PDW_coex_CDW_4e_1loop': an_ocx,
        'Onsager_uniform_dSC_BPT': an_ob,
        'Onsager_uniform_dSC_BCS_avg': an_oc,
        'Hofstadter_coex_over_pureCDW_at_T0': an_hc['A0_abs'] / an_hp['A0_abs'],
        'Hofstadter_BPT_over_PDW_at_T0': an_hb['A0_abs'] / an_hp['A0_abs'],
        'Onsager_BPT_over_PDW_at_T0': an_ob['A0_abs'] / an_op['A0_abs'],
        'Onsager_BCS_over_PDW_at_T0': an_oc['A0_abs'] / an_op['A0_abs'],
        'field_dependent_damping': field_damping,
    }

    # =========================================================================
    # C. Exact Real-Space Disordered Finite-xi_CDW Hofstadter Cylinder Check
    #    (with Lx = 260 vs Lx = 340 finite-size convergence check!)
    # =========================================================================
    invB_dis = np.linspace(1.0 / 90.0, 1.0 / 40.0, 128)
    B_dis = 1.0 / invB_dis
    B_dis_mean = 1.0 / float(np.mean(invB_dis))
    eta_dis = 0.8
    rng = np.random.default_rng(2026)

    def run_disordered(Lx_d, xi_list, n_real):
        res = {}
        for xi in xi_list:
            nr = 1 if xi > 1e6 else n_real
            dos = np.zeros(len(B_dis))
            for _ in range(nr):
                th = np.zeros(Lx_d) if xi > 1e6 else np.cumsum(rng.normal(0.0, np.sqrt(2.0 / xi), size=Lx_d))
                for ib, B in enumerate(B_dis):
                    dos[ib] += rgf_4arc_dos_at_z(Lx_d, B / F_BZ_YBCO, cal['t_a'], cal['mu_a'],
                                                 cal['qc'], cal['V_cdw'], 0.0 + 1j * eta_dis, th, 0.58, 0.65)
            dos /= nr
            fp, ap, _ = fft_peak_in_band(invB_dis, dos)
            res[str(xi)] = {'xi_a0': float(xi), 'n_real': nr, 'F_peak_T': fp, 'fft_amp': ap}
        a0 = res[str(1e9)]['fft_amp']
        xs_f = []; ys_f = []
        for xi in xi_list:
            d = res[str(xi)]
            d['R_D_measured'] = float(d['fft_amp'] / a0)
            rd_grk = 1.0 if xi > 1e6 else float(np.exp(-(F_BZ_YBCO / (2.0 * np.pi * B_dis_mean)) * cal['dk_span_a0inv'] / xi))
            d['R_D_GRK_semiclassical'] = rd_grk
            if xi < 1e6 and d['R_D_measured'] > 0.06:
                xs_f.append(1.0 / (xi * B_dis_mean))
                ys_f.append(np.log(d['R_D_measured']))
        slope = -float(np.polyfit(xs_f, ys_f, 1)[0]) if len(xs_f) >= 2 else np.nan
        grk_exp = (F_BZ_YBCO / (2.0 * np.pi)) * cal['dk_span_a0inv']
        return {
            'Lx': Lx_d, 'n_real': n_real, 'B_mean_T': B_dis_mean,
            'fitted_1D_exponent_T_a0': slope,
            'GRK_semiclassical_1D_exponent_T_a0': float(grk_exp),
            'fitted_over_GRK_ratio': float(slope / grk_exp),
            'by_xi': res,
        }

    dis_260 = run_disordered(260, (1e9, 400.0, 200.0, 100.0, 50.0), n_real=48)
    # One size beyond reported: Lx = 340 at xi = inf, 200, 100!
    dis_340 = run_disordered(340, (1e9, 200.0, 100.0), n_real=32)
    out['disordered_cdw_cylinder'] = {'Lx_260': dis_260, 'Lx_340_convergence': dis_340}

    # =========================================================================
    # D. Combined End-to-End Field-Onset Envelope R_tot(B) Linking Part I -> III
    #    Using Part I Model B (smooth quantum-vortex-matter suppression -> B_CDW = 14 T)
    # =========================================================================
    xi_pin_a0 = 150.0  # Realistic YBCO high-field 3D-CDW correlation length (100-200 a0)
    envelope_B = []
    for row in p1['largeN_field_evolution']['sweep_B_quantum_vortex_tail']:
        B = row['B_T']
        if B < 5.0:
            continue
        lB2 = F_BZ_YBCO / (2.0 * np.pi * B)
        hwc = (HBAR * EV * B / (m_ren * ME)) / (1e-3 * EV)
        # Exact Poisson-summation Dingle factor for Lorentzian half-width Gamma = -Im Sigma^R = hbar/(2*tau):
        # R_D = exp(-2*pi*Gamma / (hbar*omega_c))
        R_imp = float(np.exp(-2.0 * np.pi * Gamma_imp / hwc))
        xi_cdw_clean = row['xi_CDW_a0']  # None means vestigial LRO (infinity)
        xi_cdw_pin = xi_pin_a0 if (xi_cdw_clean is None) else (1.0 / (1.0 / xi_cdw_clean + 1.0 / xi_pin_a0))
        xi_pdw = row['xi_PDW_a0']

        # 2D isotropic CDW phase disorder Dingle factor: R_CDW = exp(-2 * l_B^2 * dk_span / xi_CDW)
        R_cdw_clean = 1.0 if (xi_cdw_clean is None) else float(np.exp(-2.0 * lB2 * dk_span_dsl / xi_cdw_clean))
        R_cdw_pin = float(np.exp(-2.0 * lB2 * dk_span_dsl / xi_cdw_pin))
        # Static smooth phase-disordered PDW (Caplan & Orgad Eq. 40): 4x larger exponent (2*theta_x, 2*theta_y)
        R_pdw_static = float(np.exp(-8.0 * lB2 * dk_span_dsl / xi_pdw))
        # Uniform d-wave SC vortex-state BPT Dingle factor at matched Delta_dSC_rms
        gv = vF_avg * np.sqrt(2.0 * np.pi * B / F_BZ_YBCO)
        Gam_bpt = np.sqrt(np.pi) * (Delta_dSC_rms**2) / gv
        R_dSC_bpt = float(np.exp(-2.0 * np.pi * Gam_bpt / hwc))

        envelope_B.append({
            'B_T': B,
            'ordered_CDW': row['ordered_CDW'],
            'rho_2P': row['rho_2P_dimless'],
            'r_crit_CDW_saddle': row['r_crit_CDW_saddle'],
            'xi_PDW_a0': xi_pdw,
            'xi_CDW_clean_a0': xi_cdw_clean,
            'xi_CDW_pinned_a0': xi_cdw_pin,
            'R_imp': R_imp,
            'R_tot_PDW_vestigialCDW_clean': R_imp * R_cdw_clean,
            'R_tot_PDW_vestigialCDW_pinned150': R_imp * R_cdw_pin,
            'R_tot_staticPDW_CaplanOrgad': R_imp * R_pdw_static,
            'R_tot_uniform_dSC_BPT': R_imp * R_dSC_bpt,
        })
    out['field_onset_envelope_ModelB'] = envelope_B

    # Annotate phase classification at g_4e/g_cdw = 0.05 (purely vestigial across all 14-60 T)
    if 'coupled_cdw_4e_phase_diagram' in p1:
        sw005 = p1['coupled_cdw_4e_phase_diagram']['modelB_fixed_coupling_sweeps']['0.05']['triangular']
        out['field_onset_coex_g0.05_summary'] = [
            {
                'B_T': r['B_T'], 'phase': r['phase'], 'sigma': r['sigma'],
                'Delta_4e': r['Delta_4e'], 'E_Bog_min_meV': r['E_Bog_min_meV'],
                'rho_2e': r['rho_2e'],
            }
            for r in sw005
        ]

    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, 'part3_results.json'), 'w') as f:
        json.dump(out, f, indent=2)

    # Crisp summary printout
    print(f'=== PART III SUMMARY (total runtime {time.time() - t0:.1f} s) ===')
    print(f"1. Exact Peierls Hofstadter RGF FFT: F_Hof = {F_hof:.2f} T vs exact Onsager F_Ons = {F_Ons:.2f} T "
          f"(rel_diff = {abs(F_hof-F_Ons)/F_Ons:.3%}); Full-DSL Onsager FFT = {F_ons_fft:.2f} T")
    print(f"2. RGF convergence:")
    print(f"   Lx at B=25 T, T=1 K: " + ", ".join(f"{k}:{v:.6f}" for k, v in conv_rgf['Lx_at_B25T_T1K'].items()))
    print(f"   N_w at B=32 T, T=4 K: " + ", ".join(f"{k}:{v:.6f}" for k, v in conv_rgf['Nw_at_B32T_T4K'].items()))
    print(f"3. Lifshitz-Kosevich T-dependence (B in [25,45] T, B_eff={B_eff_win:.1f} T):")
    print(f"   Hofstadter PDW + vestigial CDW: low-T slope={an_hp['lowT_LK_slope_vs_X2']:.4f} (FD=0.1667), m*_LK={an_hp['m_LK_fitted_me']:.3f} m_e (input {m_ren:.3f})")
    print(f"   Hofstadter Coex (CDW+4e, 1-lp): low-T slope={an_hc['lowT_LK_slope_vs_X2']:.4f} (FD=0.1667), m*_LK={an_hc['m_LK_fitted_me']:.3f} m_e, amp_ratio={an_hc['A0_abs']/an_hp['A0_abs']:.4f}")
    print(f"   Onsager DSL PDW + vestigial CDW: low-T slope={an_op['lowT_LK_slope_vs_X2']:.4f} (FD=0.1667), m*_LK={an_op['m_LK_fitted_me']:.3f} m_e")
    print(f"   Onsager DSL Coex (CDW+4e, 1-lp): low-T slope={an_ocx['lowT_LK_slope_vs_X2']:.4f} (FD=0.1667), m*_LK={an_ocx['m_LK_fitted_me']:.3f} m_e")
    print(f"   Hofstadter Uniform d-SC (BPT):  low-T slope={an_hb['lowT_LK_slope_vs_X2']:.4f}, amp_ratio vs PDW={an_hb['A0_abs']/an_hp['A0_abs']:.4f}")
    print(f"   Onsager Uniform d-SC (BPT):     low-T slope={an_ob['lowT_LK_slope_vs_X2']:.4f}, amp_ratio vs PDW={an_ob['A0_abs']/an_op['A0_abs']:.4f}")
    print(f"   Onsager Uniform d-SC (BCS avg): low-T slope={an_oc['lowT_LK_slope_vs_X2']:.4f}, amp_ratio vs PDW={an_oc['A0_abs']/an_op['A0_abs']:.4f}")
    print(f"4. Field-dependent superconducting damping ratio:")
    for fd in field_damping:
        print(f"   B={fd['B_eff_T']:4.1f} T (hwc/Delta_PG={fd['hbar_wc_over_Delta_PG']:.4f}): dSC_BPT/PDW(Hof)={fd['ratio_dSC_BPT_over_PDW_Hofstadter']:.4f}, dSC_BCS/PDW(Ons)={fd['ratio_dSC_BCS_over_PDW_Onsager']:.4f}")
    print(f"5. Real-space finite-xi_CDW disordered Hofstadter cylinder (B_mean={B_dis_mean:.1f} T):")
    for xi in (1e9, 400.0, 200.0, 100.0, 50.0):
        d = dis_260['by_xi'][str(xi)]
        c_str = f" [Lx=340: {dis_340['by_xi'][str(xi)]['R_D_measured']:.4f}]" if str(xi) in dis_340['by_xi'] else ""
        print(f"   xi={xi:10.0f} a0: F_pk={d['F_peak_T']:6.2f} T, R_D={d['R_D_measured']:.4f} (GRK={d['R_D_GRK_semiclassical']:.4f}){c_str}")
    print(f"   Fitted 1D Dingle exp={dis_260['fitted_1D_exponent_T_a0']:.0f} T*a0 vs GRK={dis_260['GRK_semiclassical_1D_exponent_T_a0']:.0f} T*a0 (ratio={dis_260['fitted_over_GRK_ratio']:.2f})")
    print(f"6. End-to-end field onset envelope R_tot(B) (Part I Model B -> Part III):")
    print(f"   {'B(T)':>5s} {'xi_PDW':>7s} {'xi_CDW':>8s} {'PDW+vCDW(pin)':>14s} {'staticPDW(CO)':>14s} {'dSC_BPT':>10s}")
    for e in envelope_B:
        xic = f"{e['xi_CDW_pinned_a0']:6.1f}a0"
        print(f"   {e['B_T']:5.1f} {e['xi_PDW_a0']:5.1f}a0 {xic:>8s} {e['R_tot_PDW_vestigialCDW_pinned150']:14.4e} {e['R_tot_staticPDW_CaplanOrgad']:14.4e} {e['R_tot_uniform_dSC_BPT']:10.4e}")


if __name__ == '__main__':
    main()
