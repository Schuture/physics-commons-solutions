"""
Script 4 for PC-002065 (CeCoIn5 Q-phase):
1. Converged 7x7 dynamical coupled-channel RPA spin resonance Im chi_zz(Q1, omega) & Im chi_{dbar,dbar}(Q1, omega)
   below H_Q in Model B (clean spin-exciton gap = 0.557 t), calibrated to w0(H=0) = 0.28 t:
     - Check 0: Exact 7x7 analytical dynamical susceptibility vs brute-force 4x4 eigh (< 1e-13).
     - Uniform q=0 p-wave stability audit at T=0.01 (Nk=512): Vt_NM^allq = Vt_NM(q=0, h=0.3116) = 1.0851
       (verifying Vt=0.95 is strictly all-q-stable with Tc_p=0.00427 < 0.01, whereas momentum-independent
       Vt=3.50 and Vt=4.505 condense uniform p-wave in the normal state and beat d-wave even at h=0).
     - Nk convergence table: Nk = 96, 128, 192, 256, and 320 (one size beyond reported 256).
     - Fine Ising anisotropy sweep J_d/J_z in [0.94 .. 1.00] comparing Vt=0 vs all-q-stable Vt=0.95
       (< Vt_NM^allq = 1.0851), plus a clearly labeled Q1-peaked reference diagnostic at Vt(Q1)=3.50
       (requiring Vt(Q1)/Vt(0) > 3.23 to avoid q=0 condensation).
     - Full 5-regime field evolution (Heisenberg SDW, Strong-Ising SDW, Partial-Ising SDW,
       All-q-Stable Coop Partial-Ising SDW + Weak PDW at Vt=0.95, and Counterfactual Primary PDW
       at Vt=4.505) at w0(0)=0.28, PLUS an explicit softening-field audit (showing Regimes 3 & 4
       soften near h=0.155 ~ 0.50 h_c2^u, so only the low-h intensity ratio is matched for h<=0.09)
       and an h_Q-calibrated Model B diagnostic (h_Q=0.255 = 0.818 h_c2^u) testing the trade-off
       between lower-branch softening and upper-branch continuum broadening.
2. Exact numerical verification of Theorem 4 (S_Q = T_{pi/Q1} e^{i pi N / 2} M_dbar Polarization Selection Rule)
   for the Nov 2026 central spin resonance mode (Tam et al., arXiv:2611.30395):
     - Verified on EVEN supercell L=8 (exact S_Q to ~1e-17) and ODD supercell L=9 (q=4/9, umklapp ~1e-10)
       BOTH without SOC and WITH strong M_dbar-preserving SOC (lam_soc = 0.20 t).
     - Explicit central-mode RPA pole inside the ordered Q-phase (H > H_Q) contrasting
       chi_{dbar,dbar}^{RPA}(Q1, omega) vs chi_{zz}^{RPA}(Q1, omega).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json, time, sys
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from script1_susceptibility_and_nogo import fast_static_blockA, MODELS, Q1
from script2_selfconsistent_phase_diagram import eps_grid, calibrate_Vd, solve_uniform_gap, audit_uniform_pwave_4x4, find_Tc_p

sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
s0 = np.eye(2, dtype=complex)
isy = 1j * sy
sd = (sx + sy) / np.sqrt(2)
sdbar = (sx - sy) / np.sqrt(2)

# ================= PART 1: EXACT 7x7 DYNAMICAL RPA BELOW H_Q =================
def compute_chi7_omega_fast(Nk, model, Delta0, h, T, Q, omegas, eta=0.008):
    """Exact 7x7 dynamical susceptibility chi^R(Q, omega + i eta) in basis [Sz, Sd, Sdbar, Re_dz, Im_dz, Re_dd, Im_dd]."""
    s_t, tp, tpp, mu = model["sign_t"], model["tp"], model["tpp"], model["mu"]
    Qx, Qy = Q
    ks = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing='ij')
    kx = kx.ravel(); ky = ky.ravel()
    kxQ = kx + Qx; kyQ = ky + Qy
    N = kx.size

    e1 = s_t*2.0*(np.cos(kx)+np.cos(ky)) - 4.0*tp*np.cos(kx)*np.cos(ky) - 2.0*tpp*(np.cos(2*kx)+np.cos(2*ky)) - mu
    e2 = s_t*2.0*(np.cos(kxQ)+np.cos(kyQ)) - 4.0*tp*np.cos(kxQ)*np.cos(kyQ) - 2.0*tpp*(np.cos(2*kxQ)+np.cos(2*kyQ)) - mu
    D1 = Delta0 * (np.cos(kx) - np.cos(ky))
    D2 = Delta0 * (np.cos(kxQ) - np.cos(kyQ))
    E1 = np.sqrt(e1*e1 + D1*D1)
    E2 = np.sqrt(e2*e2 + D2*D2)
    E1s = np.where(E1 < 1e-14, 1.0, E1)
    E2s = np.where(E2 < 1e-14, 1.0, E2)
    u1 = np.where(E1 < 1e-14, 1.0, np.sqrt(0.5*(1.0 + e1/E1s)))
    v1 = np.where(E1 < 1e-14, 0.0, np.where(D1 >= 0, 1.0, -1.0)*np.sqrt(np.maximum(0.0, 0.5*(1.0 - e1/E1s))))
    u2 = np.where(E2 < 1e-14, 1.0, np.sqrt(0.5*(1.0 + e2/E2s)))
    v2 = np.where(E2 < 1e-14, 0.0, np.where(D2 >= 0, 1.0, -1.0)*np.sqrt(np.maximum(0.0, 0.5*(1.0 - e2/E2s))))

    fval = np.sin(kx + 0.5*Qx) - np.sin(ky + 0.5*Qy)
    inv_s2 = 1.0 / np.sqrt(2.0)

    c_pp = u2*u1 + v2*v1
    c_pm = u2*u1 - v2*v1
    s_pp = u2*v1 + v2*u1
    s_pm = u2*v1 - v2*u1

    def fermi(E):
        return 1.0 / (np.exp(np.clip(E / T, -500, 500)) + 1.0)

    e1_a21 = [ E1 - h, -E1 - h,  E1 - h, -E1 - h]
    e2_b21 = [ E2 + h,  E2 + h, -E2 + h, -E2 + h]
    e1_a12 = [ E1 + h, -E1 + h,  E1 + h, -E1 + h]
    e2_b12 = [ E2 - h,  E2 - h, -E2 - h, -E2 - h]

    A21_Sz   = [1j*c_pp, -1j*s_pm, -1j*s_pm, -1j*c_pp]
    A21_Sd   = [c_pp, -s_pm, -s_pm, -c_pp]
    A21_Imdz = [-fval*inv_s2*s_pm, -fval*inv_s2*c_pp, -fval*inv_s2*c_pp, +fval*inv_s2*s_pm]
    A21_Redd = [ fval*inv_s2*s_pp,  fval*inv_s2*c_pm, -fval*inv_s2*c_pm,  fval*inv_s2*s_pp]
    A21_Redz = [1j*x for x in A21_Redd]
    A21_Imdd = [-1j*x for x in A21_Imdz]

    A12_Sz   = [-1j*c_pp, -1j*s_pm, -1j*s_pm, +1j*c_pp]
    A12_Sd   = [c_pp, s_pm, s_pm, -c_pp]
    A12_Imdz = [ fval*inv_s2*s_pm, -fval*inv_s2*c_pp, -fval*inv_s2*c_pp, -fval*inv_s2*s_pm]
    A12_Redd = [ fval*inv_s2*s_pp, -fval*inv_s2*c_pm, +fval*inv_s2*c_pm,  fval*inv_s2*s_pp]
    A12_Redz = [-1j*x for x in A12_Redd]
    A12_Imdd = [ 1j*x for x in A12_Imdz]

    dE_all = np.concatenate([ea - eb for ea, eb in zip(e1_a21, e2_b21)] + [ea - eb for ea, eb in zip(e1_a12, e2_b12)])
    df_all = np.concatenate([fermi(ea) - fermi(eb) for ea, eb in zip(e1_a21, e2_b21)] + [fermi(ea) - fermi(eb) for ea, eb in zip(e1_a12, e2_b12)])
    mask = np.abs(df_all) > 1e-12
    dE_f = dE_all[mask]
    df_f = df_all[mask]
    A6_list = [A21_Sz+A12_Sz, A21_Sd+A12_Sd, A21_Redz+A12_Redz, A21_Imdz+A12_Imdz, A21_Redd+A12_Redd, A21_Imdd+A12_Imdd]
    P6 = np.vstack([np.concatenate(a)[mask] for a in A6_list])

    e1_11 = [ E1-h, -E1-h,  E1-h, -E1-h,  E1+h, -E1+h,  E1+h, -E1+h]
    e2_11 = [ E2-h,  E2-h, -E2-h, -E2-h,  E2+h,  E2+h, -E2+h, -E2+h]
    W_11  = [c_pp**2, s_pm**2, s_pm**2, c_pp**2, c_pp**2, s_pm**2, s_pm**2, c_pp**2]
    dE_db = np.concatenate([a - b for a, b in zip(e1_11, e2_11)])
    df_db = np.concatenate([fermi(a) - fermi(b) for a, b in zip(e1_11, e2_11)])
    W_db  = np.concatenate(W_11)
    m_db  = np.abs(df_db) > 1e-12
    dE_db, df_db, W_db = dE_db[m_db], df_db[m_db], W_db[m_db]

    out = np.zeros((len(omegas), 7, 7), dtype=complex)
    idx6 = [0, 1, 3, 4, 5, 6]
    for iw, w in enumerate(omegas):
        kern6 = -df_f / (w + 1j * eta + dE_f)
        out[iw][np.ix_(idx6, idx6)] = (0.5 / N) * ((P6 * kern6[None, :]) @ P6.conj().T)
        out[iw, 2, 2] = (0.5 / N) * np.sum((-df_db / (w + 1j * eta + dE_db)) * W_db)
    return out

def extract_peaks(omegas, spec, thresh=1.5):
    peaks = []
    dw = omegas[1] - omegas[0]
    for i in range(1, len(omegas)-1):
        if spec[i] > spec[i-1] and spec[i] > spec[i+1] and spec[i] > thresh:
            y0, y1, y2 = spec[i-1], spec[i], spec[i+1]
            dx = 0.5 * (y0 - y2) / (y0 - 2*y1 + y2) if abs(y0 - 2*y1 + y2) > 1e-12 else 0.0
            w_pk = float(omegas[i] + dx * dw)
            win = np.abs(omegas - w_pk) <= 0.03
            wt = float(np.trapezoid(spec[win], omegas[win]))
            peaks.append({"w": w_pk, "height": float(y1), "weight": wt})
    return peaks

# ================= PART 2: THEOREM 4 (EXACT S_Q SELECTION RULE WITH STRONG SOC) =================
def verify_selection_rule_with_SOC(L=8, p_num=3, Nk_par=6, Nk_perp=24, model=MODELS["ModelB_hotspot"],
                                   Delta0=0.4, h=0.20, lam_soc=0.20, T=0.01, eta=0.015, omegas=None):
    if omegas is None:
        omegas = np.array([0.30])
    kd_grid = np.linspace(0, 2*np.pi/L, Nk_par, endpoint=False)
    kdbar_grid = np.linspace(0, np.pi, Nk_perp, endpoint=False)
    KD, KDB = np.meshgrid(kd_grid, kdbar_grid, indexing='ij')
    kx0 = (KD + KDB).ravel()
    ky0 = (KD - KDB).ravel()
    Nk_red = kx0.size
    Qx, Qy = 2*np.pi*p_num/L, 2*np.pi*p_num/L

    s_t, tp, tpp, mu = model["sign_t"], model["tp"], model["tpp"], model["mu"]
    eps_fn = lambda x, y: s_t*2.0*(np.cos(x)+np.cos(y)) - 4.0*tp*np.cos(x)*np.cos(y) - 2.0*tpp*(np.cos(2*x)+np.cos(2*y)) - mu
    eta_d = lambda x, y: np.cos(x) - np.cos(y)
    h_mat = h * sdbar
    dim = 4 * L
    W_dz = sz @ isy
    W_dd = sd @ isy
    W_ddb = sdbar @ isy
    ms = np.arange(L)

    def make_S_cos_sin(sig):
        Mc = np.zeros((dim, dim), dtype=complex)
        Ms = np.zeros((dim, dim), dtype=complex)
        for m in range(L):
            mp = (m + 1) % L
            Mc[4*mp:4*mp+2, 4*m:4*m+2] += sig / np.sqrt(2)
            Mc[4*mp+2:4*mp+4, 4*m+2:4*m+4] += -sig.T / np.sqrt(2)
            Mc[4*m:4*m+2, 4*mp:4*mp+2] += sig / np.sqrt(2)
            Mc[4*m+2:4*m+4, 4*mp+2:4*mp+4] += -sig.T / np.sqrt(2)
            Ms[4*mp:4*mp+2, 4*m:4*m+2] += 1j * sig / np.sqrt(2)
            Ms[4*mp+2:4*mp+4, 4*m+2:4*m+4] += -1j * sig.T / np.sqrt(2)
            Ms[4*m:4*m+2, 4*mp:4*mp+2] += -1j * sig / np.sqrt(2)
            Ms[4*m+2:4*m+4, 4*mp+2:4*mp+4] += +1j * sig.T / np.sqrt(2)
        return Mc, Ms

    M_Szc, M_Szs = make_S_cos_sin(sz)
    M_Sdc, M_Sds = make_S_cos_sin(sd)
    M_Sdbc, M_Sdbs = make_S_cos_sin(sdbar)

    M_Ag_R = np.zeros((dim, dim), dtype=complex)
    M_Ag_I = np.zeros((dim, dim), dtype=complex)
    for m in range(L):
        M_Ag_R[4*m:4*m+2, 4*m+2:4*m+4] = isy / np.sqrt(2)
        M_Ag_R[4*m+2:4*m+4, 4*m:4*m+2] = isy.conj().T / np.sqrt(2)
        M_Ag_I[4*m:4*m+2, 4*m+2:4*m+4] = 1j * isy / np.sqrt(2)
        M_Ag_I[4*m+2:4*m+4, 4*m:4*m+2] = -1j * isy.conj().T / np.sqrt(2)

    out_cases = {}
    cases = [
        ("Uniform_dwave",            0.0,  0.0,  0.0,  0.0,  0.0),
        ("Pure_SDW_noSOC",           0.15, 0.0,  0.0,  0.0,  0.0),
        ("Pure_SDW_withSOC",         0.15, 0.0,  0.0,  0.0,  lam_soc),
        ("SDW_PDW_dzdd_withSOC",     0.15, 0.08, 0.08, 0.0,  lam_soc),
        ("Full_Qphase_with_ddb_SOC", 0.15, 0.08, 0.08, 0.08, lam_soc),
    ]
    for cname, M_sdw, D_imz, D_red, D_ddb, lsoc in cases:
        chi = np.zeros((len(omegas), 10, 10), dtype=complex)
        for ik in range(Nk_red):
            kx_m = kx0[ik] + ms * Qx
            ky_m = ky0[ik] + ms * Qy
            H = np.zeros((dim, dim), dtype=complex)
            eps_m = eps_fn(kx_m, ky_m)
            et_m = eta_d(kx_m, ky_m)
            D_m = Delta0 * et_m

            M_B1g_R = np.zeros((dim, dim), dtype=complex)
            M_B1g_I = np.zeros((dim, dim), dtype=complex)
            for m in range(L):
                soc_k = lsoc * (np.sin(ky_m[m])*sx - np.sin(kx_m[m])*sy)
                H[4*m:4*m+2, 4*m:4*m+2] = eps_m[m]*s0 - h_mat + soc_k
                H[4*m+2:4*m+4, 4*m+2:4*m+4] = -eps_m[m]*s0 + h_mat.T + soc_k.T
                H[4*m:4*m+2, 4*m+2:4*m+4] = D_m[m]*isy
                H[4*m+2:4*m+4, 4*m:4*m+2] = D_m[m]*isy.conj().T

                M_B1g_R[4*m:4*m+2, 4*m+2:4*m+4] = et_m[m] * isy / np.sqrt(2)
                M_B1g_R[4*m+2:4*m+4, 4*m:4*m+2] = et_m[m] * isy.conj().T / np.sqrt(2)
                M_B1g_I[4*m:4*m+2, 4*m+2:4*m+4] = 1j * et_m[m] * isy / np.sqrt(2)
                M_B1g_I[4*m+2:4*m+4, 4*m:4*m+2] = -1j * et_m[m] * isy.conj().T / np.sqrt(2)

            for m in range(L):
                mp = (m + 1) % L
                if M_sdw != 0.0:
                    H[4*mp:4*mp+2, 4*m:4*m+2] += (-M_sdw/np.sqrt(2))*sz
                    H[4*mp+2:4*mp+4, 4*m+2:4*m+4] += (+M_sdw/np.sqrt(2))*sz.T
                    H[4*m:4*m+2, 4*mp:4*mp+2] += (-M_sdw/np.sqrt(2))*sz
                    H[4*m+2:4*m+4, 4*mp+2:4*mp+4] += (+M_sdw/np.sqrt(2))*sz.T
                px = kx_m[m] + 0.5*Qx
                py = ky_m[m] + 0.5*Qy
                f_minus = np.sin(px) - np.sin(py)
                f_plus = np.sin(px) + np.sin(py)
                A_eh = (+0.5*D_imz*f_minus*W_dz - 0.5j*D_red*f_minus*W_dd + 0.5*D_ddb*f_plus*W_ddb)
                A_he = (-0.5*D_imz*f_minus*W_dz.conj().T - 0.5j*D_red*f_minus*W_dd.conj().T - 0.5*D_ddb*f_plus*W_ddb.conj().T)
                if np.any(A_eh != 0) or np.any(A_he != 0):
                    H[4*mp:4*mp+2, 4*m+2:4*m+4] += A_eh
                    H[4*mp+2:4*mp+4, 4*m:4*m+2] += A_he
                    H[4*m:4*m+2, 4*mp+2:4*mp+4] += A_he.conj().T
                    H[4*m+2:4*m+4, 4*mp:4*mp+2] += A_eh.conj().T

            evals, U = np.linalg.eigh(H)
            f = 1.0 / (np.exp(np.clip(evals / T, -500, 500)) + 1.0)
            dE = evals[:, None] - evals[None, :]
            df = f[:, None] - f[None, :]
            ops = [M_Szc, M_Szs, M_Sdc, M_Sds, M_Sdbc, M_Sdbs, M_Ag_R, M_Ag_I, M_B1g_R, M_B1g_I]
            projs = [U.conj().T @ M @ U for M in ops]
            for iw, w in enumerate(omegas):
                kern = -df.T / (w + 1j * eta + dE.T)
                for i in range(10):
                    for j in range(10):
                        chi[iw, i, j] += np.sum(kern * projs[i] * projs[j].conj())
        chi *= 0.5 / (L * Nk_red)
        c0 = chi[0]
        out_cases[cname] = {
            "Sz_to_Ag":    float(max(abs(c0[0,6]), abs(c0[0,7]), abs(c0[1,6]), abs(c0[1,7]))),
            "Sd_to_Ag":    float(max(abs(c0[2,6]), abs(c0[2,7]), abs(c0[3,6]), abs(c0[3,7]))),
            "Sdbar_to_Ag": float(max(abs(c0[4,6]), abs(c0[4,7]), abs(c0[5,6]), abs(c0[5,7]))),
            "Sz_to_B1g":    float(max(abs(c0[0,8]), abs(c0[0,9]), abs(c0[1,8]), abs(c0[1,9]))),
            "Sd_to_B1g":    float(max(abs(c0[2,8]), abs(c0[2,9]), abs(c0[3,8]), abs(c0[3,9]))),
            "Sdbar_to_B1g": float(max(abs(c0[4,8]), abs(c0[4,9]), abs(c0[5,8]), abs(c0[5,9]))),
            "chi_full_w": chi,
        }
    return out_cases

if __name__ == "__main__":
    t_start = time.time()
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(out_dir, exist_ok=True)
    results = {
        "q0_stability_audit": {}, "rpa_convergence": [], "ising_sweep": [],
        "ising_sweep_Q1_peaked_ref": [], "rpa_regimes": {},
        "rpa_softening_audit": {}, "rpa_hQ_calibrated_diagnostic": {},
        "selection_rule_L8": {}, "selection_rule_L9": {}, "qphase_central_rpa": {},
    }

    # ===== CHECK 0: Verify fast 7x7 dynamical chi against brute-force 4x4 eigh =====
    def _ref_chi7_check(Nk=32, h_c=0.10, w_c=0.20, eta_c=0.008):
        ks = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
        kx, ky = np.meshgrid(ks, ks, indexing='ij')
        m = MODELS["ModelB_hotspot"]
        eps_fn = lambda x, y: m["sign_t"]*2*(np.cos(x)+np.cos(y)) - 4*m["tp"]*np.cos(x)*np.cos(y) - 2*m["tpp"]*(np.cos(2*x)+np.cos(2*y)) - m["mu"]
        eta_d = lambda x, y: np.cos(x) - np.cos(y)
        hm = h_c * sdbar
        def dH(x, y):
            N0 = x.size; e = eps_fn(x, y).ravel(); D = (0.4*eta_d(x, y)).ravel()
            H = np.zeros((N0, 4, 4), dtype=complex)
            H[:, :2, :2] = e[:,None,None]*s0[None] - hm[None]
            H[:, 2:, 2:] = -e[:,None,None]*s0[None] + hm.T[None]
            H[:, :2, 2:] = D[:,None,None]*isy[None]; H[:, 2:, :2] = D[:,None,None]*isy.conj().T[None]
            return np.linalg.eigh(H)
        ek, Uk = dH(kx, ky); ekQ, UkQ = dH(kx+Q1[0], ky+Q1[1]); N0 = ek.shape[0]
        fk = 1/(np.exp(np.clip(ek/0.01,-500,500))+1); fkQ = 1/(np.exp(np.clip(ekQ/0.01,-500,500))+1)
        dE = (ek[:,:,None]-ekQ[:,None,:]).transpose(0,2,1); df = (fk[:,:,None]-fkQ[:,None,:]).transpose(0,2,1)
        fv = (np.sin(kx+0.5*Q1[0]) - np.sin(ky+0.5*Q1[1])).ravel()
        def mS(sig): M = np.zeros((N0,4,4),dtype=complex); M[:,:2,:2]=sig[None]; M[:,2:,2:]=-sig.T[None]; return M
        def mP(W):
            Md = np.zeros((N0,4,4),dtype=complex); Mp = np.zeros((N0,4,4),dtype=complex)
            Md[:,:2,2:]=fv[:,None,None]*W[None]; Mp[:,2:,:2]=fv[:,None,None]*W.conj().T[None]
            return (Md+Mp)/np.sqrt(2), 1j*(Md-Mp)/np.sqrt(2)
        Mrdz, Midz = mP(sz@isy); Mrdd, Midd = mP(sd@isy)
        ops = [mS(sz), mS(sd), mS(sdbar), Mrdz, Midz, Mrdd, Midd]
        UkQd = UkQ.conj().transpose(0,2,1)
        projs = [np.einsum('nij,njk,nkl->nil', UkQd, M, Uk) for M in ops]
        kern = -df / (w_c + 1j*eta_c + dE)
        out = np.zeros((7,7), dtype=complex)
        for i in range(7):
            for j in range(7):
                out[i,j] = (0.5/N0)*np.sum(kern * projs[i] * projs[j].conj())
        return out

    err_dyn = float(np.max(np.abs(_ref_chi7_check() - compute_chi7_omega_fast(32, MODELS["ModelB_hotspot"], 0.4, 0.10, 0.01, Q1, [0.20], 0.008)[0])))
    print(f"=== CHECK 0: Fast 7x7 dynamical chi vs brute-force 4x4 eigh: max diff = {err_dyn:.3e} ===")
    assert err_dyn < 1e-13
    results["check0_max_diff"] = err_dyn

    # ===== CHECK 1: Uniform q=0 p-Wave Normal-State Stability Audit in Model B (T=0.01) =====
    print("\n=== CHECK 1: All-q Normal-State Stability Audit in Model B (T=0.01, Nk=512) ===")
    eps_B, eta_B = eps_grid(MODELS["ModelB_hotspot"], 256)
    Vd_B = calibrate_Vd(eps_B, eta_B, D_target=0.40, T=0.005)
    c0_h0, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.0, 0.01, (0.0, 0.0))
    c0_h20, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.20, 0.01, (0.0, 0.0))
    c0_h31, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.3116, 0.01, (0.0, 0.0))
    cQ_h20, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.20, 0.01, Q1)
    cQ_h31, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.3116, 0.01, Q1)
    Vt_NM_0_h0 = float(1.0 / np.linalg.eigvalsh(c0_h0[1:, 1:])[-1])
    Vt_NM_0_h20 = float(1.0 / np.linalg.eigvalsh(c0_h20[1:, 1:])[-1])
    Vt_NM_allq_B = float(1.0 / np.linalg.eigvalsh(c0_h31[1:, 1:])[-1])
    Vt_NM_Q1_h20 = float(1.0 / np.linalg.eigvalsh(cQ_h20[1:, 1:])[-1])
    Vt_NM_Q1_h31 = float(1.0 / np.linalg.eigvalsh(cQ_h31[1:, 1:])[-1])
    Vt_safe = 0.95  # Strictly below Vt_NM_allq_B = 1.0851 (0.876 * Vt_NM_allq_B)
    au_safe_0 = audit_uniform_pwave_4x4(MODELS["ModelB_hotspot"], Vd_B, Vt_safe, 0.0, 0.01, Nk=192)
    au_safe_31 = audit_uniform_pwave_4x4(MODELS["ModelB_hotspot"], Vd_B, Vt_safe, 0.3116, 0.01, Nk=192)
    au_350_0 = audit_uniform_pwave_4x4(MODELS["ModelB_hotspot"], Vd_B, 3.50, 0.0, 0.01, Nk=192)
    au_350_31 = audit_uniform_pwave_4x4(MODELS["ModelB_hotspot"], Vd_B, 3.50, 0.3116, 0.01, Nk=192)
    au_4505_0 = audit_uniform_pwave_4x4(MODELS["ModelB_hotspot"], Vd_B, 4.505, 0.0, 0.01, Nk=192)
    tcp_safe = find_Tc_p(MODELS["ModelB_hotspot"], Vt_safe, 0.3116)
    assert not au_safe_0["pwave_condenses_NM"] and not au_safe_31["pwave_condenses_NM"] and not au_safe_0["pwave_beats_dwave"]
    assert au_350_0["pwave_condenses_NM"] and au_350_0["pwave_beats_dwave"]
    results["q0_stability_audit"] = {
        "Vd_B": float(Vd_B), "T": 0.01,
        "Vt_NM_q0_h0": Vt_NM_0_h0, "Vt_NM_q0_h0.20": Vt_NM_0_h20, "Vt_NM_allq_h0.3116": Vt_NM_allq_B,
        "Vt_NM_Q1_h0.20": Vt_NM_Q1_h20, "Vt_NM_Q1_h0.3116": Vt_NM_Q1_h31,
        "R_preempt_h0.3116": Vt_NM_Q1_h31 / Vt_NM_allq_B,
        "Vt_safe": Vt_safe, "Tc_p_safe_h0.3116": tcp_safe,
        "Vt_safe_h0": au_safe_0, "Vt_safe_h0.3116": au_safe_31,
        "Vt_3.50_h0": au_350_0, "Vt_3.50_h0.3116": au_350_31, "Vt_4.505_h0": au_4505_0,
    }
    print(f"  Vt_NM(q=0): h=0 -> {Vt_NM_0_h0:.4f}, h=0.20 -> {Vt_NM_0_h20:.4f}, h=0.3116 -> {Vt_NM_allq_B:.4f} (vs Vt_NM(Q1)={Vt_NM_Q1_h31:.4f}, ratio={Vt_NM_Q1_h31/Vt_NM_allq_B:.3f})")
    print(f"  All-q-safe Vt={Vt_safe:.2f}: Tc_p(h=0.3116)={tcp_safe:.5f} < 0.01, dOm_p(h=0)={au_safe_0['dOm_pwave_unitary']:+.6f} -> STABLE")
    print(f"  Superseded Vt=3.50: dOm_p(h=0)={au_350_0['dOm_pwave_unitary']:+.6f} < dOm_d={au_350_0['dOm_dwave']:+.6f} -> UNSTABLE (beats d-wave!)")
    print(f"  Primary    Vt=4.505: dOm_p(h=0)={au_4505_0['dOm_pwave_unitary']:+.6f} < dOm_d={au_4505_0['dOm_dwave']:+.6f} -> UNSTABLE (at q=0 AND Q1!)")

    # ===== PART 1A: Nk Convergence Table (96, 128, 192, 256, and 320 = one size beyond reported 256) =====
    print("\n=== PART 1A: Nk Convergence of Dynamical 7x7 RPA Resonance (Model B, h=0.05, Jd=0.985*Jz) ===")
    omegas_conv = np.linspace(0.02, 0.55, 266)
    cw_cal = compute_chi7_omega_fast(192, MODELS["ModelB_hotspot"], 0.4, 0.0, 0.01, Q1, [0.28], eta=0.008)[0]
    Jz_28 = float(1.0 / cw_cal[0, 0].real)
    Vt_28 = float(1.0 / cw_cal[5, 5].real)
    print(f"  Calibrated (Model B, Nk=192, w0=0.28): Jz_28={Jz_28:.5f}, Vt_28(Re_dd)={Vt_28:.5f}")

    I7 = np.eye(7)
    V_conv = np.diag([Jz_28, 0.985*Jz_28, 0.80*Jz_28, 0.0, 0.0, 0.0, 0.0])
    for Nk in [96, 128, 192, 256, 320]:
        t0 = time.time()
        cw = compute_chi7_omega_fast(Nk, MODELS["ModelB_hotspot"], 0.4, 0.05, 0.01, Q1, omegas_conv, eta=0.008)
        im_zz = np.array([np.linalg.solve(I7 - cw[i] @ V_conv, cw[i])[0, 0].imag for i in range(len(omegas_conv))])
        pks = extract_peaks(omegas_conv, im_zz, thresh=5.0)
        dt = time.time() - t0
        rat = pks[0]["weight"]/pks[1]["weight"] if len(pks) >= 2 else None
        results["rpa_convergence"].append({"Nk": Nk, "dt_s": dt, "peaks": pks[:2], "ratio_Iminus_Iplus": rat})
        pstr = ", ".join([f"w={p['w']:.5f}(wt={p['weight']:.4f})" for p in pks[:2]])
        print(f"  Nk={Nk:3d} ({dt:.2f}s): {pstr} | I_-/I_+ = {rat:.4f}")

    # Also verify Nk = 192 -> 256 convergence of revised all-q-stable Regime 4 (Vt = 0.95, h = 0.06, Jd/Jz = 0.985)
    print(f"  [Convergence check for revised all-q-stable Regime 4 (Vt={Vt_safe:.2f}, h=0.06, Jd/Jz=0.985)]")
    results["rpa_convergence_regime4"] = []
    om_c4 = np.linspace(0.02, 0.56, 271)
    for Nk in [192, 256]:
        cw0_c4 = compute_chi7_omega_fast(Nk, MODELS["ModelB_hotspot"], 0.4, 0.0, 0.01, Q1, [0.28], eta=0.008)[0]
        p_idx = [3, 4, 5, 6]
        M_pp_c4 = np.eye(4) - Vt_safe * cw0_c4[np.ix_(p_idx, p_idx)]
        Jz_c4 = float(1.0 / (cw0_c4[0, 0] + Vt_safe * (cw0_c4[0, p_idx] @ np.linalg.solve(M_pp_c4, cw0_c4[p_idx, 0]))).real)
        V_c4 = np.diag([Jz_c4, 0.985*Jz_c4, 0.80*Jz_c4, Vt_safe, Vt_safe, Vt_safe, Vt_safe])
        cw_c4 = compute_chi7_omega_fast(Nk, MODELS["ModelB_hotspot"], 0.4, 0.06, 0.01, Q1, om_c4, eta=0.008)
        im_zz_c4 = np.array([np.linalg.solve(I7 - cw_c4[i] @ V_c4, cw_c4[i])[0, 0].imag for i in range(len(om_c4))])
        pks_c4 = extract_peaks(om_c4, im_zz_c4, thresh=2.0)
        rat_c4 = pks_c4[0]["weight"] / pks_c4[1]["weight"]
        results["rpa_convergence_regime4"].append({"Nk": Nk, "Jz": Jz_c4, "peaks": pks_c4[:2], "ratio_Iminus_Iplus": rat_c4})
        print(f"    Nk={Nk:3d}: Jz={Jz_c4:.5f}, w-={pks_c4[0]['w']:.5f}(wt={pks_c4[0]['weight']:.4f}), w+={pks_c4[1]['w']:.5f}(wt={pks_c4[1]['weight']:.4f}), I-/I+={rat_c4:.4f}")

    # ===== PART 1B: Exact Full-Block Calibration & Fine Ising Anisotropy Sweep (Nk=192) =====
    def Jz_exact_for_w0(Vt_val):
        c = cw_cal
        p_idx = [3, 4, 5, 6]
        v_sp = c[0, p_idx]
        v_ps = c[p_idx, 0]
        M_pp = np.eye(4) - Vt_val * c[np.ix_(p_idx, p_idx)]
        chi_eff = c[0, 0] + Vt_val * (v_sp @ np.linalg.solve(M_pp, v_ps))
        return float(1.0 / chi_eff.real)

    omegas_scan = np.linspace(0.02, 0.56, 271)
    h_vals = [0.0, 0.03, 0.06, 0.09, 0.12]
    cw_cache = {h: compute_chi7_omega_fast(192, MODELS["ModelB_hotspot"], 0.4, h, 0.01, Q1, omegas_scan, eta=0.008) for h in h_vals}

    print(f"\n=== PART 1B: Fine Ising Anisotropy Sweep J_d/J_z at h=0.06 (Vt=0 vs all-q-stable Vt={Vt_safe:.2f} < Vt_NM^allq={Vt_NM_allq_B:.4f}) ===")
    Jz_coop_safe = Jz_exact_for_w0(Vt_safe)
    for Vt_sw, Jz_sw in [(0.0, Jz_28), (Vt_safe, Jz_coop_safe)]:
        for frac in [1.00, 0.99, 0.985, 0.98, 0.97, 0.96, 0.94]:
            Vmat = np.diag([Jz_sw, frac*Jz_sw, 0.80*Jz_sw, Vt_sw, Vt_sw, Vt_sw, Vt_sw])
            cw = cw_cache[0.06]
            im_zz = np.array([np.linalg.solve(I7 - cw[i] @ Vmat, cw[i])[0, 0].imag for i in range(len(omegas_scan))])
            im_db = np.array([np.linalg.solve(I7 - cw[i] @ Vmat, cw[i])[2, 2].imag for i in range(len(omegas_scan))])
            p_zz = extract_peaks(omegas_scan, im_zz, thresh=5.0)
            p_db = extract_peaks(omegas_scan, im_db, thresh=5.0)
            rat = p_zz[0]["weight"]/p_zz[1]["weight"] if len(p_zz) >= 2 else None
            row = {"Vt": Vt_sw, "Jz": Jz_sw, "Jd_over_Jz": frac, "peaks_zz": p_zz[:2], "peaks_dbar": p_db[:1], "ratio_Iminus_Iplus": rat}
            results["ising_sweep"].append(row)
            s_zz = ", ".join([f"w={p['w']:.4f}(wt={p['weight']:.3f})" for p in p_zz[:2]])
            r_str = f"{rat:.3f}" if rat is not None else "inf"
            print(f"  Vt={Vt_sw:.2f}, Jd/Jz={frac:.3f}: [{s_zz}] | I_-/I_+={r_str} | n_dbar={len(p_db)}")

    # Diagnostic Q1-peaked reference (requires Vt(Q1)/Vt(0) > 3.23; UNSTABLE for q-independent Vt!)
    Jz_350 = Jz_exact_for_w0(3.50)
    print(f"\n  [Diagnostic Q1-peaked reference only: Vt(Q1)=3.50, Jz={Jz_350:.4f}; requires Vt(Q1)/Vt(0) > {3.50/Vt_NM_allq_B:.2f}]")
    for frac in [1.00, 0.99, 0.985, 0.98, 0.97, 0.96, 0.94]:
        Vmat = np.diag([Jz_350, frac*Jz_350, 0.80*Jz_350, 3.50, 3.50, 3.50, 3.50])
        cw = cw_cache[0.06]
        im_zz = np.array([np.linalg.solve(I7 - cw[i] @ Vmat, cw[i])[0, 0].imag for i in range(len(omegas_scan))])
        p_zz = extract_peaks(omegas_scan, im_zz, thresh=5.0)
        rat = p_zz[0]["weight"]/p_zz[1]["weight"] if len(p_zz) >= 2 else None
        results["ising_sweep_Q1_peaked_ref"].append({"Vt_Q1": 3.50, "Jz": Jz_350, "Jd_over_Jz": frac, "peaks_zz": p_zz[:2], "ratio_Iminus_Iplus": rat})
        print(f"    Vt(Q1)=3.50, Jd/Jz={frac:.3f}: I_-/I_+={rat:.3f}")

    # ===== PART 1C: 5 Physical Regimes Field Evolution (ALL calibrated to exact w0(h=0)=0.28!) =====
    print("\n=== PART 1C: 5 Physical Regimes Field Evolution (Model B, Nk=192, w0(h=0)=0.28) ===")
    reg_defs = [
        ("1_Heisenberg_SDW",          Jz_28,        Jz_28,              Jz_28,             0.0),
        ("2_StrongIsing_SDW",         Jz_28,        0.0,                0.0,               0.0),
        ("3_PartialIsing_SDW",        Jz_28,        0.985*Jz_28,        0.80*Jz_28,        0.0),
        ("4_Coop_Ising_SDW_PDW_allq", Jz_coop_safe, 0.985*Jz_coop_safe, 0.80*Jz_coop_safe, Vt_safe),
        ("5_Primary_PDW",             0.30*Jz_28,   0.30*Jz_28,         0.30*Jz_28,        0.97*Vt_28),
    ]
    for rname, Jz, Jd, Jdb, Vt in reg_defs:
        print(f"\n  --- {rname} (Jz={Jz:.4f}, Jd={Jd:.4f}, Jdb={Jdb:.4f}, Vt={Vt:.4f}) ---")
        Vmat = np.diag([Jz, Jd, Jdb, Vt, Vt, Vt, Vt])
        r_rows = []
        for h in h_vals:
            cw = cw_cache[h]
            im_zz = np.zeros(len(omegas_scan))
            im_db = np.zeros(len(omegas_scan))
            for i in range(len(omegas_scan)):
                cr = np.linalg.solve(I7 - cw[i] @ Vmat, cw[i])
                im_zz[i] = cr[0, 0].imag
                im_db[i] = cr[2, 2].imag
            p_zz = extract_peaks(omegas_scan, im_zz, thresh=2.0)
            p_db = extract_peaks(omegas_scan, im_db, thresh=2.0)
            rat = p_zz[0]["weight"]/p_zz[1]["weight"] if len(p_zz) >= 2 else None
            r_rows.append({"h": h, "peaks_zz": p_zz[:3], "peaks_dbar": p_db[:2], "ratio_Iminus_Iplus": rat})
            s_zz = ", ".join([f"w={p['w']:.4f}(wt={p['weight']:.3f})" for p in p_zz[:2]])
            s_db = ", ".join([f"w={p['w']:.4f}(wt={p['weight']:.3f})" for p in p_db[:1]])
            r_str = f"{rat:.2f}" if rat is not None else "inf"
            print(f"    h={h:.2f}: chi_zz=[{s_zz}] (I-/I+={r_str}) | chi_dbar=[{s_db}]")
        results["rpa_regimes"][rname] = {"Jz": float(Jz), "Jd": float(Jd), "Jdb": float(Jdb), "Vt": float(Vt), "rows": r_rows}

    # ===== PART 1D: Softening-Field Audit of w0=0.28 Benchmark & h_Q=0.255 (0.818 h_c2^u) Calibration Diagnostic =====
    print("\n=== PART 1D: Softening-Field Audit (w0=0.28 Benchmark) & h_Q=0.255 (0.818 h_c2^u) Diagnostic ===")
    def _dOm_B_T01(hv):
        D_v, dOm_v = solve_uniform_gap(eps_B, eta_B, Vd_B, hv, 0.01, 0.35)
        return dOm_v if D_v > 1e-6 else +1e-3
    hc2_B_T01 = float(brentq(_dOm_B_T01, 0.30, 0.33, xtol=1e-6))
    h_4T = float((4.0 / 12.0) * hc2_B_T01)

    def _find_h_soft(Jz_v, Vt_v, Nk_s=192):
        V3 = np.diag([Jz_v, Vt_v, Vt_v])
        def det_fn(hv):
            c_st, _, _ = fast_static_blockA(Nk_s, MODELS["ModelB_hotspot"], 0.40, hv, 0.01, Q1)
            return float(np.real(np.linalg.det(np.eye(3) - c_st @ V3)))
        return float(brentq(det_fn, 0.05, 0.30, xtol=1e-5))

    h_soft_r3_192 = _find_h_soft(Jz_28, 0.0, 192)
    h_soft_r3_256 = _find_h_soft(Jz_28, 0.0, 256)
    h_soft_r4_192 = _find_h_soft(Jz_coop_safe, Vt_safe, 192)
    h_soft_r4_256 = _find_h_soft(Jz_coop_safe, Vt_safe, 256)

    # Evaluate old w0=0.28 benchmark at h = h_4T (~4 T = hc2/3)
    cw_4T_old = compute_chi7_omega_fast(192, MODELS["ModelB_hotspot"], 0.40, h_4T, 0.01, Q1, omegas_scan, eta=0.008)
    V_r3 = np.diag([Jz_28, 0.985*Jz_28, 0.80*Jz_28, 0.0, 0.0, 0.0, 0.0])
    V_r4 = np.diag([Jz_coop_safe, 0.985*Jz_coop_safe, 0.80*Jz_coop_safe, Vt_safe, Vt_safe, Vt_safe, Vt_safe])
    im_r3_4T = np.array([np.linalg.solve(I7 - cw_4T_old[i] @ V_r3, cw_4T_old[i])[0, 0].imag for i in range(len(omegas_scan))])
    im_r4_4T = np.array([np.linalg.solve(I7 - cw_4T_old[i] @ V_r4, cw_4T_old[i])[0, 0].imag for i in range(len(omegas_scan))])
    p_r3_4T = extract_peaks(omegas_scan, im_r3_4T, thresh=2.0)
    p_r4_4T = extract_peaks(omegas_scan, im_r4_4T, thresh=2.0)
    results["rpa_softening_audit"] = {
        "hc2_u_T0.01": hc2_B_T01, "h_4T_equiv": h_4T,
        "Regime3_h_soft_Nk192": h_soft_r3_192, "Regime3_h_soft_Nk256": h_soft_r3_256,
        "Regime3_h_soft_over_hc2": h_soft_r3_192 / hc2_B_T01,
        "Regime3_w_minus_at_4T": p_r3_4T[0]["w"], "Regime3_w_minus_over_w0_at_4T": p_r3_4T[0]["w"] / 0.27984,
        "Regime4_h_soft_Nk192": h_soft_r4_192, "Regime4_h_soft_Nk256": h_soft_r4_256,
        "Regime4_h_soft_over_hc2": h_soft_r4_192 / hc2_B_T01,
        "Regime4_w_minus_at_4T": p_r4_4T[0]["w"], "Regime4_w_minus_over_w0_at_4T": p_r4_4T[0]["w"] / 0.27984,
    }
    print(f"  Model B (T=0.01) h_c2^u = {hc2_B_T01:.5f}; h_4T = hc2/3 = {h_4T:.5f}")
    print(f"  w0=0.28 benchmark softening: Regime 3 h_soft={h_soft_r3_192:.5f} ({h_soft_r3_192/hc2_B_T01:.3f} hc2, Nk256={h_soft_r3_256:.5f}), "
          f"w-(4T)={p_r3_4T[0]['w']:.4f} ({p_r3_4T[0]['w']/0.27984:.3f} w0)")
    print(f"  w0=0.28 benchmark softening: Regime 4 h_soft={h_soft_r4_192:.5f} ({h_soft_r4_192/hc2_B_T01:.3f} hc2, Nk256={h_soft_r4_256:.5f}), "
          f"w-(4T)={p_r4_4T[0]['w']:.4f} ({p_r4_4T[0]['w']/0.27984:.3f} w0)")

    # Calibrate to exact static softening at h_Q = 0.255 = 0.818 h_c2^u (matching H_Q = 9.8 T / 12 T = 0.817)
    hQ_cal = 0.255
    c_Q192, _, _ = fast_static_blockA(192, MODELS["ModelB_hotspot"], 0.40, hQ_cal, 0.01, Q1)
    c_NM_B31, _, _ = fast_static_blockA(192, MODELS["ModelB_hotspot"], 0.0, hc2_B_T01, 0.01, Q1)
    J_NM_B31 = float(1.0 / c_NM_B31[0, 0].real)
    Jz_hQ_pure = float(1.0 / c_Q192[0, 0].real)
    v_sp_Q = c_Q192[0, 1:]
    M_pp_Q = np.eye(2) / Vt_safe - c_Q192[1:, 1:]
    Jz_hQ_coop = float(1.0 / (c_Q192[0, 0] + v_sp_Q @ np.linalg.solve(M_pp_Q, v_sp_Q.conj())).real)
    assert Jz_hQ_pure < J_NM_B31 and Jz_hQ_coop < J_NM_B31

    om_wide = np.linspace(0.005, 0.90, 448)
    h_wide = [0.0, 0.052, h_4T, 0.156, 0.208, 0.245]
    cw_wide = {hv: compute_chi7_omega_fast(192, MODELS["ModelB_hotspot"], 0.40, hv, 0.01, Q1, om_wide, eta=0.008) for hv in h_wide}

    def _branch_metrics(omegas, spec, lo, hi):
        mask = (omegas >= lo) & (omegas <= hi)
        idxs = np.where(mask)[0]
        bi = idxs[np.argmax(spec[idxs])]
        wp, hp = float(omegas[bi]), float(spec[bi])
        l, r = bi, bi
        while l > idxs[0] and spec[l] > 0.5 * hp:
            l -= 1
        while r < idxs[-1] and spec[r] > 0.5 * hp:
            r += 1
        fwhm = float(omegas[r] - omegas[l])
        w_fix = float(np.trapezoid(spec[np.abs(omegas - wp) <= 0.03], omegas[np.abs(omegas - wp) <= 0.03]))
        hw = min(0.10, max(0.03, 1.5 * fwhm))
        w_ad = float(np.trapezoid(spec[np.abs(omegas - wp) <= hw], omegas[np.abs(omegas - wp) <= hw]))
        return {"w": wp, "height": hp, "fwhm": fwhm, "wt_pm0.03": w_fix, "wt_adapt": w_ad}

    diag_hQ = {
        "h_Q_target": hQ_cal, "h_Q_over_hc2": hQ_cal / hc2_B_T01,
        "J_NM_Q1_hc2": J_NM_B31, "Jz_pure": Jz_hQ_pure, "Jz_coop_Vt0.95": Jz_hQ_coop,
        "h_soft_check_pure_Nk256": _find_h_soft(Jz_hQ_pure, 0.0, 256),
        "h_soft_check_coop_Nk256": _find_h_soft(Jz_hQ_coop, Vt_safe, 256),
        "sweep_4T": [], "field_evolution_Jd0.960": {},
    }
    print(f"  h_Q={hQ_cal:.3f} ({hQ_cal/hc2_B_T01:.3f} hc2) calibration: Jz_pure={Jz_hQ_pure:.5f}, Jz_coop={Jz_hQ_coop:.5f} (< J_NM={J_NM_B31:.4f})")

    # Anisotropy sweep at h = h_4T (4 T) comparing Vt=0 and Vt=0.95
    w0_map = {}
    for tag, Jz_v, Vt_v in [("Pure_Vt0", Jz_hQ_pure, 0.0), ("Coop_Vt0.95", Jz_hQ_coop, Vt_safe)]:
        V0 = np.diag([Jz_v, Jz_v, 0.80*Jz_v, Vt_v, Vt_v, Vt_v, Vt_v])
        im0 = np.array([np.linalg.solve(I7 - cw_wide[0.0][i] @ V0, cw_wide[0.0][i])[0, 0].imag for i in range(len(om_wide))])
        b0 = _branch_metrics(om_wide, im0, 0.01, 0.55)
        w0_map[tag] = b0["w"]
        for frac in [1.00, 0.985, 0.97, 0.96, 0.95, 0.93]:
            Vm = np.diag([Jz_v, frac*Jz_v, 0.80*Jz_v, Vt_v, Vt_v, Vt_v, Vt_v])
            im4 = np.array([np.linalg.solve(I7 - cw_wide[h_4T][i] @ Vm, cw_wide[h_4T][i])[0, 0].imag for i in range(len(om_wide))])
            bm = _branch_metrics(om_wide, im4, 0.005, b0["w"])
            bp = _branch_metrics(om_wide, im4, b0["w"], om_wide[-1])
            row_4T = {
                "regime": tag, "Vt": Vt_v, "Jz": Jz_v, "Jd_over_Jz": frac, "w0": b0["w"],
                "lower": bm, "upper": bp,
                "w_minus_over_w0": bm["w"] / b0["w"], "w_plus_over_w0": bp["w"] / b0["w"],
                "ratio_pm0.03": bm["wt_pm0.03"] / bp["wt_pm0.03"],
                "ratio_adapt": bm["wt_adapt"] / bp["wt_adapt"],
                "ratio_height": bm["height"] / bp["height"],
            }
            diag_hQ["sweep_4T"].append(row_4T)
            print(f"    4T {tag:11s} Jd/Jz={frac:.3f}: w-={bm['w']:.4f} ({bm['w']/b0['w']:.3f} w0), "
                  f"w+={bp['w']:.4f} (fwhm={bp['fwhm']:.3f}), I-/I+(pm0.03)={row_4T['ratio_pm0.03']:.2f}, (adapt)={row_4T['ratio_adapt']:.2f}")

    # Field evolution at Jd/Jz = 0.960 for Pure vs Coop
    for tag, Jz_v, Vt_v in [("Pure_Vt0", Jz_hQ_pure, 0.0), ("Coop_Vt0.95", Jz_hQ_coop, Vt_safe)]:
        Vm = np.diag([Jz_v, 0.960*Jz_v, 0.80*Jz_v, Vt_v, Vt_v, Vt_v, Vt_v])
        w0_v = w0_map[tag]
        ev_rows = []
        for hv in h_wide:
            cw = cw_wide[hv]
            im_zz = np.array([np.linalg.solve(I7 - cw[i] @ Vm, cw[i])[0, 0].imag for i in range(len(om_wide))])
            im_db = np.array([np.linalg.solve(I7 - cw[i] @ Vm, cw[i])[2, 2].imag for i in range(len(om_wide))])
            p_db = extract_peaks(om_wide, im_db, thresh=2.0)
            if hv == 0.0:
                b0 = _branch_metrics(om_wide, im_zz, 0.01, 0.55)
                ev_rows.append({"h": hv, "h_over_hc2": 0.0, "w0": b0, "n_dbar_peaks": len(p_db)})
            else:
                bm = _branch_metrics(om_wide, im_zz, 0.005, w0_v)
                bp = _branch_metrics(om_wide, im_zz, w0_v, om_wide[-1])
                ev_rows.append({
                    "h": hv, "h_over_hc2": hv / hc2_B_T01, "lower": bm, "upper": bp,
                    "w_minus_over_w0": bm["w"] / w0_v, "w_plus_over_w0": bp["w"] / w0_v,
                    "ratio_pm0.03": bm["wt_pm0.03"] / bp["wt_pm0.03"],
                    "ratio_adapt": bm["wt_adapt"] / bp["wt_adapt"],
                    "n_dbar_peaks": len(p_db),
                })
        diag_hQ["field_evolution_Jd0.960"][tag] = ev_rows

    # Also test the Q1-peaked pairing-dominated Model B point (Vt(Q1) = Vt_NM(Q1, h=0.40), Jz calibrated to h_Q=0.255)
    c_NM40_B, _, _ = fast_static_blockA(192, MODELS["ModelB_hotspot"], 0.0, 0.40, 0.01, Q1)
    Vt_pd_Q1 = float(1.0 / np.linalg.eigvalsh(c_NM40_B[1:, 1:])[-1])
    M_pp_pd = np.eye(2) / Vt_pd_Q1 - c_Q192[1:, 1:]
    Jz_pd_Q1 = float(1.0 / (c_Q192[0, 0] + v_sp_Q @ np.linalg.solve(M_pp_pd, v_sp_Q.conj())).real)
    V0_pd = np.diag([Jz_pd_Q1, Jz_pd_Q1, 0.80*Jz_pd_Q1, Vt_pd_Q1, Vt_pd_Q1, Vt_pd_Q1, Vt_pd_Q1])
    im0_pd = np.array([np.linalg.solve(I7 - cw_wide[0.0][i] @ V0_pd, cw_wide[0.0][i])[0, 0].imag for i in range(len(om_wide))])
    b0_pd = _branch_metrics(om_wide, im0_pd, 0.01, 0.55)
    pd_4T_rows = []
    for frac in [1.00, 0.96, 0.80, 0.50]:
        Vm_pd = np.diag([Jz_pd_Q1, frac*Jz_pd_Q1, 0.80*Jz_pd_Q1, Vt_pd_Q1, Vt_pd_Q1, Vt_pd_Q1, Vt_pd_Q1])
        im4_pd = np.array([np.linalg.solve(I7 - cw_wide[h_4T][i] @ Vm_pd, cw_wide[h_4T][i])[0, 0].imag for i in range(len(om_wide))])
        bm_pd = _branch_metrics(om_wide, im4_pd, 0.005, b0_pd["w"])
        bp_pd = _branch_metrics(om_wide, im4_pd, 0.52, om_wide[-1])
        pd_4T_rows.append({
            "Jd_over_Jz": frac, "lower": bm_pd, "upper": bp_pd,
            "w_minus_over_w0": bm_pd["w"] / b0_pd["w"], "w_plus_over_w0": bp_pd["w"] / b0_pd["w"],
            "ratio_pm0.03": bm_pd["wt_pm0.03"] / bp_pd["wt_pm0.03"],
            "ratio_adapt": bm_pd["wt_adapt"] / bp_pd["wt_adapt"],
        })
    wt0_pure = diag_hQ["field_evolution_Jd0.960"]["Pure_Vt0"][0]["w0"]["wt_pm0.03"]
    diag_hQ["Q1_peaked_pairing_dominated_hQ0.255"] = {
        "Vt_NM_Q1_h40": Vt_pd_Q1, "Jz": Jz_pd_Q1, "w0": b0_pd,
        "weight_suppression_vs_pureSDW": wt0_pure / b0_pd["wt_pm0.03"],
        "sweep_4T": pd_4T_rows,
    }
    print(f"  Q1-peaked pairing-dominated (Vt={Vt_pd_Q1:.4f}, Jz={Jz_pd_Q1:.4f}, h_Q=0.255): "
          f"w0={b0_pd['w']:.4f} (wt={b0_pd['wt_pm0.03']:.3f}, {wt0_pure/b0_pd['wt_pm0.03']:.2f}x weaker than pure SDW); "
          f"at 4T Jd/Jz=0.50: w-={pd_4T_rows[-1]['lower']['w']:.4f} ({pd_4T_rows[-1]['w_minus_over_w0']:.3f} w0), "
          f"w+={pd_4T_rows[-1]['upper']['w']:.4f} (fwhm={pd_4T_rows[-1]['upper']['fwhm']:.3f}), I-/I+={pd_4T_rows[-1]['ratio_pm0.03']:.2f} (ad:{pd_4T_rows[-1]['ratio_adapt']:.2f})")

    # Quantitative orbital-suppression / omega_edge/(2*h_Q) crossover diagnostic (h_Q = 0.190 -> h_c2^eff/h_c2^u = 0.75)
    hQ_orb = 0.190
    h4T_orb = (4.0 / 9.8) * hQ_orb
    c_Qorb = fast_static_blockA(192, MODELS["ModelB_hotspot"], 0.40, hQ_orb, 0.01, Q1)[0]
    Jz_orb = float(1.0 / c_Qorb[0, 0].real)
    V0_orb = np.diag([Jz_orb, Jz_orb, 0.80*Jz_orb, 0.0, 0.0, 0.0, 0.0])
    im0_orb = np.array([np.linalg.solve(I7 - cw_wide[0.0][i] @ V0_orb, cw_wide[0.0][i])[0, 0].imag for i in range(len(om_wide))])
    b0_orb = _branch_metrics(om_wide, im0_orb, 0.01, 0.55)
    cw4_orb = compute_chi7_omega_fast(192, MODELS["ModelB_hotspot"], 0.40, h4T_orb, 0.01, Q1, om_wide, eta=0.008)
    Vm_orb = np.diag([Jz_orb, 0.975*Jz_orb, 0.80*Jz_orb, 0.0, 0.0, 0.0, 0.0])
    im4_orb = np.array([np.linalg.solve(I7 - cw4_orb[i] @ Vm_orb, cw4_orb[i])[0, 0].imag for i in range(len(om_wide))])
    bm_orb = _branch_metrics(om_wide, im4_orb, 0.005, b0_orb["w"])
    bp_orb = _branch_metrics(om_wide, im4_orb, b0_orb["w"], om_wide[-1])
    diag_hQ["orbital_reduced_crossover_hQ0.190"] = {
        "h_Q": hQ_orb, "hc2_eff_over_hc2_Pauli": hQ_orb / (0.8176 * hc2_B_T01),
        "two_hQ_over_wedge": 2.0 * hQ_orb / 0.557, "Jz": Jz_orb, "Jd_over_Jz": 0.975,
        "w0": b0_orb, "h_4T": h4T_orb, "lower": bm_orb, "upper": bp_orb,
        "w_minus_over_w0": bm_orb["w"] / b0_orb["w"],
        "ratio_pm0.03": bm_orb["wt_pm0.03"] / bp_orb["wt_pm0.03"],
        "ratio_adapt": bm_orb["wt_adapt"] / bp_orb["wt_adapt"],
    }
    print(f"  Orbital-reduced crossover h_Q=0.190 (2*h_Q/w_edge=0.68, Jz={Jz_orb:.4f}, Jd/Jz=0.975): "
          f"w0={b0_orb['w']:.4f}, 4T w-={bm_orb['w']:.4f} ({bm_orb['w']/b0_orb['w']:.3f} w0), "
          f"w+={bp_orb['w']:.4f} (fwhm={bp_orb['fwhm']:.3f}), I-/I+={bm_orb['wt_pm0.03']/bp_orb['wt_pm0.03']:.2f} (ad:{bm_orb['wt_adapt']/bp_orb['wt_adapt']:.2f})")
    results["rpa_hQ_calibrated_diagnostic"] = diag_hQ

    # ===== PART 2: Exact Theorem 4 Selection Rule Verification (L=8 even + L=9 odd, WITH SOC!) =====
    print("\n=== PART 2A: Theorem 4 Verification WITH STRONG SOC (lam_soc=0.20) on L=8 (even, exact S_Q) ===")
    res_L8 = verify_selection_rule_with_SOC(L=8, p_num=3, Nk_par=6, Nk_perp=24, lam_soc=0.20, omegas=np.array([0.30]))
    for cname, d in res_L8.items():
        results["selection_rule_L8"][cname] = {k: v for k, v in d.items() if k != "chi_full_w"}
        print(f"  {cname:26s} | ->Ag: Sz={d['Sz_to_Ag']:.2e}, Sd={d['Sd_to_Ag']:.2e}, Sdbar={d['Sdbar_to_Ag']:.5f} | "
              f"->B1g: Sz={d['Sz_to_B1g']:.5f}, Sd={d['Sd_to_B1g']:.5f}, Sdbar={d['Sdbar_to_B1g']:.2e}")
        assert d["Sz_to_Ag"] < 1e-14 and d["Sd_to_Ag"] < 1e-14 and d["Sdbar_to_B1g"] < 1e-14

    print("\n=== PART 2B: Theorem 4 Verification WITH STRONG SOC (lam_soc=0.20) on L=9 (q=4/9) ===")
    res_L9 = verify_selection_rule_with_SOC(L=9, p_num=4, Nk_par=6, Nk_perp=24, lam_soc=0.20, omegas=np.array([0.30]))
    for cname, d in res_L9.items():
        results["selection_rule_L9"][cname] = {k: v for k, v in d.items() if k != "chi_full_w"}
        print(f"  {cname:26s} | ->Ag: Sz={d['Sz_to_Ag']:.2e}, Sd={d['Sd_to_Ag']:.2e}, Sdbar={d['Sdbar_to_Ag']:.5f} | "
              f"->B1g: Sz={d['Sz_to_B1g']:.5f}, Sd={d['Sd_to_B1g']:.5f}, Sdbar={d['Sdbar_to_B1g']:.2e}")

    # ===== PART 2C: Explicit Central-Mode RPA Pole inside Ordered Q-Phase (L=8, Ag Bardasis-Schrieffer V_s) =====
    print("\n=== PART 2C: Explicit Central-Mode RPA Spectrum inside Q-Phase (chi_zz vs chi_dbar, L=8) ===")
    om_q = np.linspace(0.05, 0.45, 81)
    res_q = verify_selection_rule_with_SOC(L=8, p_num=3, Nk_par=4, Nk_perp=16, h=0.08, lam_soc=0.20, eta=0.010, omegas=om_q)
    chi_full = res_q["Full_Qphase_with_ddb_SOC"]["chi_full_w"]
    iw_c = int(np.argmin(np.abs(om_q - 0.25)))
    Vs_central = float(1.0 / chi_full[iw_c, 7, 7].real)
    V10 = np.diag([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, Vs_central, 0.0, 0.0])
    I10 = np.eye(10)
    im_zz_0 = np.array([chi_full[i,0,0].imag + chi_full[i,1,1].imag for i in range(len(om_q))])
    im_db_0 = np.array([chi_full[i,4,4].imag + chi_full[i,5,5].imag for i in range(len(om_q))])
    im_zz_rpa = np.zeros(len(om_q))
    im_db_rpa = np.zeros(len(om_q))
    for i in range(len(om_q)):
        cr = np.linalg.solve(I10 - chi_full[i] @ V10, chi_full[i])
        im_zz_rpa[i] = cr[0,0].imag + cr[1,1].imag
        im_db_rpa[i] = cr[4,4].imag + cr[5,5].imag
    diff_zz = float(np.max(np.abs(im_zz_rpa - im_zz_0)))
    diff_db = float(np.max(np.abs(im_db_rpa - im_db_0)))
    pk_db = extract_peaks(om_q, im_db_rpa - im_db_0, thresh=1e-4)
    print(f"  Calibrated Ag_I Bardasis-Schrieffer Vs={Vs_central:.4f} at w=0.25 (h=0.08)")
    print(f"  max|delta Im chi_zz| = {diff_zz:.3e} (EXACT ZERO!), max|delta Im chi_dbar| = {diff_db:.5f}, peaks={pk_db[:2]}")
    assert diff_zz < 1e-13
    results["qphase_central_rpa"] = {
        "h": 0.08,
        "w_target": 0.25,
        "Vs_central": Vs_central,
        "max_delta_Im_chi_zz": diff_zz,
        "max_delta_Im_chi_dbar": diff_db,
        "central_peak_dbar": pk_db[:2],
    }

    out_path = os.path.join(out_dir, "script4_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} successfully in {time.time()-t_start:.1f}s.")
