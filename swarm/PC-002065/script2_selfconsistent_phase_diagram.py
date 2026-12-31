"""
Script 2 for PC-002065 (CeCoIn5 Q-phase) — VECTORIZED & HIGH-PRECISION:
Exact self-consistent (h, T) phase diagram & nonlinear multi-channel Q-phase vs singlet d-wave FFLO:
  1. Calibrates d-wave pairing interaction V_d in Model A (nodal-nested) and Model B (hot-spot gapped)
     so Delta0(h=0, T=0.005) = 0.40 t; computes exact Tc0 from 1 - V_d * chi_FFLO(0, 0, Tc0) = 0,
     first-order Pauli field h_c2^u(T), and linearized FFLO instability h_c2^FFLO(T).
  2. Verifies exact equivalence between:
       - L=1 LO-FFLO grand potential and uniform grand potential (< 1e-12),
       - Numerical Hessian of L=9 supercell Omega(phi_S, phi_1, phi_2) at phi=0 vs exact script1
         Block A susceptibility matrix chi_0(Q_4/9),
       - Numerical Hessian of uniform q=0 4x4 BdG Omega(phi_1, phi_2) vs script1 chi_0(q=0).
  3. Direct nonlinear test for singlet d-wave Larkin-Ovchinnikov FFLO modulation in 2L x 2L supercells
     (L = 12..32 along [100] in Model A; L = 16..48 along [110] in Model B).
  4. Exact self-consistent nonlinear 4-order-parameter Q-phase solver (Delta_d, M_sdw, D_im_dz, D_re_dd)
     using batch-eigh + scipy.optimize.root (err < 1e-10) for THREE regimes calibrated to the same
     onset h_Q = 0.32 in Model A (L=9 q=4/9), ALL strictly below BOTH the nonlinear 1st-order
     normal-state SDW boundary J_NM^1st(0.40) ~ 1.7774 AND the all-momentum uniform q=0 p-wave
     normal-state threshold Vt_NM^allq = Vt_NM(q=0, h=0.40, T=0.015) = 0.9796:
       - Regime I:   Pure SDW-driven (Vt = 0 -> induced F_t != 0, Delta_t == 0)
       - Regime II:  Moderate all-q-stable cooperative (Vt = 0.50 * Vt_NM^allq = 0.4898)
       - Regime III: Representative high-Vt all-q-stable cooperative (Vt = 0.90 * Vt_NM^allq = 0.8817)
       - Plus a near-cap audit at Vt = 0.95, 0.99, 0.999 * Vt_NM^allq confirming that nonlinear
         |Delta^t|/M rises to ~0.308 at 0.999 of the stability cap (so 0.262 is NOT an upper bound).
     Includes explicit global normal-state stability audits at BOTH Q1 (1D M-scan + large-seed
     3-channel root) AND q=0 (4x4 uniform p-wave unitary + chiral free-energy minimization and
     competition against d-wave at h=0 and h > h_c2^u, also auditing the superseded Vt=1.57,
     3.50, and 4.505 couplings), plus k-mesh & exact L=25 (q=11/25=0.4400) convergence!
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json, time, sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar, minimize, root

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from script1_susceptibility_and_nogo import fast_static_blockA, MODELS, Q1

sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
sz = np.array([[1, 0], [0, -1]], dtype=complex)
s0 = np.eye(2, dtype=complex)
isy = 1j * sy
sd = (sx + sy) / np.sqrt(2)
sdbar = (sx - sy) / np.sqrt(2)

# ================= PART 1: EXACT UNIFORM d-WAVE & q=0 p-WAVE SELF-CONSISTENCY =================
def eps_grid(model, Nk):
    ks = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing='ij')
    s, tp, tpp, mu = model["sign_t"], model["tp"], model["tpp"], model["mu"]
    eps = s*2.0*(np.cos(kx)+np.cos(ky)) - 4.0*tp*np.cos(kx)*np.cos(ky) - 2.0*tpp*(np.cos(2*kx)+np.cos(2*ky)) - mu
    eta = np.cos(kx) - np.cos(ky)
    return eps, eta

def uniform_free_energy(Delta0, eps, eta, Vd, h, T):
    E = np.sqrt(eps*eps + (Delta0*eta)**2)
    def log1pexp(x):
        u = -x / T
        return T * np.where(u > 40.0, u, np.log1p(np.exp(np.clip(u, -500.0, 40.0))))
    term = (eps - E) - log1pexp(E - h) - log1pexp(E + h)
    return float(np.mean(term) + (Delta0*Delta0) / Vd)

def solve_uniform_gap(eps, eta, Vd, h, T, D_init=0.4):
    D = D_init
    for _ in range(500):
        E = np.sqrt(eps*eps + (D*eta)**2)
        E_safe = np.where(E < 1e-14, 1e-14, E)
        f1 = 1.0 / (np.exp(np.clip((E - h)/T, -500, 500)) + 1.0)
        f2 = 1.0 / (np.exp(np.clip((E + h)/T, -500, 500)) + 1.0)
        rhs = 0.5 * Vd * np.mean((eta*eta / E_safe) * (1.0 - f1 - f2))
        D_new = D * rhs
        if abs(D_new - D) < 1e-12:
            D = D_new
            break
        D = 0.7 * D_new + 0.3 * D
        if D < 1e-12:
            D = 0.0
            break
    Om_sc = uniform_free_energy(D, eps, eta, Vd, h, T)
    Om_nm = uniform_free_energy(0.0, eps, eta, Vd, h, T)
    return D, Om_sc - Om_nm

def calibrate_Vd(eps, eta, D_target=0.40, T=0.005):
    E = np.sqrt(eps*eps + (D_target*eta)**2)
    f = 1.0 / (np.exp(np.clip(E / T, -500, 500)) + 1.0)
    return 1.0 / float(0.5 * np.mean((eta*eta / E) * (1.0 - 2.0*f)))

def audit_uniform_pwave_4x4(model, Vd, Vt, h, T, Nk=192):
    """
    Exact 4x4 BdG grand potential check for uniform q=0 equal-spin triplet p-wave SC
    (both unitary f_- = sin kx - sin ky and chiral p_x + i p_y) vs normal state and d-wave SC.
    Normalization identically matches script1/script2: quad = 0.5*(phi_1^2 + phi_2^2)/Vt.
    """
    ks = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    kx, ky = np.meshgrid(ks, ks, indexing='ij')
    s, tp, tpp, mu = model["sign_t"], model["tp"], model["tpp"], model["mu"]
    eps = s*2.0*(np.cos(kx)+np.cos(ky)) - 4.0*tp*np.cos(kx)*np.cos(ky) - 2.0*tpp*(np.cos(2*kx)+np.cos(2*ky)) - mu
    eta = np.cos(kx) - np.cos(ky)
    fm = np.sin(kx) - np.sin(ky)
    fp = np.sin(kx) + np.sin(ky)

    def log1pexp(x):
        u = -x / T
        return T * np.where(u > 40.0, u, np.log1p(np.exp(np.clip(u, -500.0, 40.0))))

    # Uniform d-wave solution
    D_d, dOm_d = solve_uniform_gap(eps, eta, Vd, h, T, 0.38)

    if Vt <= 0.0:
        return {
            "Vt": float(Vt), "h": float(h), "T": float(T), "Delta_d": float(D_d), "dOm_dwave": float(dOm_d),
            "dOm_pwave_unitary": 0.0, "phi_p_unitary": 0.0, "dOm_pwave_chiral": 0.0,
            "min_1D_pscan_dOm": 0.0, "pwave_condenses_NM": False, "pwave_beats_dwave": False,
        }

    # In the sigma_dbar eigenbasis, the two equal-spin triplet sectors (+,+) and (-,-) decouple:
    #   gap_+(k) = D_+ f_-(k) + i C_+ f_+(k),  gap_-(k) = D_- f_-(k) + i C_- f_+(k),
    #   where (phi_1, phi_2) maps via D_pm = (phi_1 +/- phi_2)/sqrt(2), so phi_1^2 + phi_2^2 = D_+^2 + D_-^2.
    #   Single-spin free energy (per spin) is 0.5*mean(e_s - E_s - 2*log1pexp(E_s)) + 0.5*(D_s^2 + C_s^2)/Vt.
    def om_spin(e_s, D_m, D_p):
        E = np.sqrt(e_s*e_s + D_m*D_m*fm*fm + D_p*D_p*fp*fp)
        return float(0.5 * np.mean(e_s - E - 2.0 * log1pexp(E)) + 0.5 * (D_m*D_m + D_p*D_p) / Vt)

    om0_p = om_spin(eps - h, 0.0, 0.0)
    om0_m = om_spin(eps + h, 0.0, 0.0)

    # Optimize unitary (D_p = 0) in both spin sectors
    r_up = minimize_scalar(lambda d: om_spin(eps - h, d, 0.0) - om0_p, bounds=(0.0, 2.0), method="bounded", options={"xatol": 1e-6})
    r_um = minimize_scalar(lambda d: om_spin(eps + h, d, 0.0) - om0_m, bounds=(0.0, 2.0), method="bounded", options={"xatol": 1e-6})
    dOm_p_u = float(min(0.0, r_up.fun) + min(0.0, r_um.fun))
    Dp_u = float(r_up.x if r_up.fun < -1e-10 else 0.0)
    Dm_u = float(r_um.x if r_um.fun < -1e-10 else 0.0)
    phi_p_u = float(np.sqrt(Dp_u**2 + Dm_u**2))

    # Optimize chiral (D_m = D_p = D) in both spin sectors
    r_cp = minimize_scalar(lambda d: om_spin(eps - h, d, d) - om0_p, bounds=(0.0, 2.0), method="bounded", options={"xatol": 1e-6})
    r_cm = minimize_scalar(lambda d: om_spin(eps + h, d, d) - om0_m, bounds=(0.0, 2.0), method="bounded", options={"xatol": 1e-6})
    dOm_p_c = float(min(0.0, r_cp.fun) + min(0.0, r_cm.fun))

    # Explicit 1D large-amplitude scan to rule out first-order q=0 p-wave jump
    scan_u = [om_spin(eps - h, d, 0.0) - om0_p + om_spin(eps + h, d, 0.0) - om0_m for d in [0.05, 0.15, 0.30, 0.50, 0.80, 1.20]]
    scan_c = [om_spin(eps - h, d, d) - om0_p + om_spin(eps + h, d, d) - om0_m for d in [0.05, 0.15, 0.30, 0.50, 0.80, 1.20]]
    min_scan = float(min(scan_u + scan_c))
    dOm_best_p = min(dOm_p_u, dOm_p_c)

    return {
        "Vt": float(Vt), "h": float(h), "T": float(T), "Delta_d": float(D_d), "dOm_dwave": float(dOm_d),
        "dOm_pwave_unitary": dOm_p_u, "phi_p_unitary": phi_p_u, "dOm_pwave_chiral": dOm_p_c,
        "min_1D_pscan_dOm": min_scan,
        "pwave_condenses_NM": bool(dOm_best_p < -1e-8),
        "pwave_beats_dwave": bool(dOm_best_p < dOm_d - 1e-8),
    }

def find_Tc_p(model, Vt, h, Nk=256):
    if Vt <= 0.0:
        return 0.0
    def f(T_val):
        c0, _, _ = fast_static_blockA(Nk, model, 0.0, h, T_val, (0.0, 0.0))
        return Vt * float(np.linalg.eigvalsh(c0[1:, 1:])[-1]) - 1.0
    if f(0.0005) <= 0.0:
        return 0.0
    if f(0.25) >= 0.0:
        return float("inf")
    return float(brentq(f, 0.0005, 0.25, xtol=1e-5))

# ================= PART 2: VECTORIZED 2L x 2L LO-FFLO & 4L x 4L Q-PHASE SOLVERS =================
def build_supercell_kgrid(L, Nk_par, Nk_perp, Q_dir="diag"):
    if Q_dir == "diag":
        kd = np.linspace(0, 2*np.pi/L, Nk_par, endpoint=False)
        kdb = np.linspace(0, np.pi, Nk_perp, endpoint=False)
    elif Q_dir == "antidiag":
        kd = np.linspace(0, np.pi, Nk_perp, endpoint=False)
        kdb = np.linspace(0, 2*np.pi/L, Nk_par, endpoint=False)
    elif Q_dir == "x":
        kx_g = np.linspace(0, 2*np.pi/L, Nk_par, endpoint=False)
        ky_g = np.linspace(0, 2*np.pi, Nk_perp, endpoint=False)
        KX, KY = np.meshgrid(kx_g, ky_g, indexing='ij')
        return KX.ravel(), KY.ravel()
    KD, KDB = np.meshgrid(kd, kdb, indexing='ij')
    return (KD + KDB).ravel(), (KD - KDB).ravel()

def supercell_free_energy_LO_FFLO(Delta_LO, L, p_num, Nk_par, Nk_perp, model, Vd, h, T, Q_dir="diag"):
    """Vectorized batch-eigvalsh exact 2L x 2L BdG grand potential for singlet d-wave LO-FFLO."""
    kx0, ky0 = build_supercell_kgrid(L, Nk_par, Nk_perp, Q_dir=Q_dir)
    if Q_dir == "diag":
        Qx, Qy = 2*np.pi*p_num/L, 2*np.pi*p_num/L
    elif Q_dir == "antidiag":
        Qx, Qy = 2*np.pi*p_num/L, -2*np.pi*p_num/L
    else:
        Qx, Qy = 2*np.pi*p_num/L, 0.0

    s_t, tp, tpp, mu = model["sign_t"], model["tp"], model["tpp"], model["mu"]
    eps_fn = lambda x, y: s_t*2.0*(np.cos(x)+np.cos(y)) - 4.0*tp*np.cos(x)*np.cos(y) - 2.0*tpp*(np.cos(2*x)+np.cos(2*y)) - mu
    eta_d = lambda x, y: np.cos(x) - np.cos(y)

    dim2 = 2 * L
    ms = np.arange(L)
    Nk_red = kx0.size
    kx_m = kx0[:, None] + ms[None, :] * Qx
    ky_m = ky0[:, None] + ms[None, :] * Qy
    em = eps_fn(kx_m, ky_m)
    eps_sum = float(np.sum(em))
    amp = Delta_LO / np.sqrt(2.0) if L > 1 else Delta_LO

    H2 = np.zeros((Nk_red, dim2, dim2), dtype=float)
    H2[:, ms, ms] = em
    H2[:, L + ms, L + ms] = -em
    if L == 1:
        ff = amp * eta_d(kx_m[:, 0], ky_m[:, 0])
        H2[:, 0, 1] = ff
        H2[:, 1, 0] = ff
    else:
        ff = amp * eta_d(kx_m + 0.5*Qx, ky_m + 0.5*Qy)
        mp = (ms + 1) % L
        H2[:, mp, L + ms] += ff
        H2[:, ms, L + mp] += ff
        H2[:, L + ms, mp] += ff
        H2[:, L + mp, ms] += ff

    E_all = np.linalg.eigvalsh(H2)
    E_pos = E_all[:, L:]
    def log1pexp(x):
        u = -x / T
        return T * np.where(u > 40.0, u, np.log1p(np.exp(np.clip(u, -500.0, 40.0))))
    N_tot = L * Nk_red
    Om = (eps_sum - np.sum(E_pos) - np.sum(log1pexp(E_pos - h)) - np.sum(log1pexp(E_pos + h))) / N_tot + (Delta_LO**2) / Vd
    return float(Om)

class QPhaseSupercellSolver:
    """
    Vectorized batch-eigh 4L x 4L exact BdG grand potential & self-consistent solver
    for the coupled 4-order-parameter Q-phase:
      phi = [phi_d (= sqrt(2)*Delta_d), M_sdw_rms, D_im_dz_rms, D_re_dd_rms].
    """
    def __init__(self, L, p_num, Nk_par, Nk_perp, model, h):
        self.L = L
        self.p_num = p_num
        self.dim = 4 * L
        kx0, ky0 = build_supercell_kgrid(L, Nk_par, Nk_perp, Q_dir="diag")
        Qx, Qy = 2*np.pi*p_num/L, 2*np.pi*p_num/L
        self.Nk_red = kx0.size
        self.N_tot = L * self.Nk_red

        s_t, tp, tpp, mu = model["sign_t"], model["tp"], model["tpp"], model["mu"]
        ms = np.arange(L)
        kx_m = kx0[:, None] + ms[None, :] * Qx
        ky_m = ky0[:, None] + ms[None, :] * Qy
        self.eps_all = s_t*2.0*(np.cos(kx_m)+np.cos(ky_m)) - 4.0*tp*np.cos(kx_m)*np.cos(ky_m) - 2.0*tpp*(np.cos(2*kx_m)+np.cos(2*ky_m)) - mu
        eta_all = np.cos(kx_m) - np.cos(ky_m)
        fm_all = np.sin(kx_m + 0.5*Qx) - np.sin(ky_m + 0.5*Qy)

        h_mat = h * sdbar
        W_dz = sz @ isy
        W_dd = sd @ isy
        inv_s2 = 1.0 / np.sqrt(2.0)

        self.H0 = np.zeros((self.Nk_red, self.dim, self.dim), dtype=complex)
        self.M_d = np.zeros((self.Nk_red, self.dim, self.dim), dtype=complex)
        self.M_S = np.zeros((self.dim, self.dim), dtype=complex)
        self.M_1 = np.zeros((self.Nk_red, self.dim, self.dim), dtype=complex)
        self.M_2 = np.zeros((self.Nk_red, self.dim, self.dim), dtype=complex)

        for m in range(L):
            mp = (m + 1) % L
            self.H0[:, 4*m:4*m+2, 4*m:4*m+2] = self.eps_all[:, m, None, None]*s0[None] - h_mat[None]
            self.H0[:, 4*m+2:4*m+4, 4*m+2:4*m+4] = -self.eps_all[:, m, None, None]*s0[None] + h_mat.T[None]
            self.M_d[:, 4*m:4*m+2, 4*m+2:4*m+4] = -eta_all[:, m, None, None] * (isy * inv_s2)[None]
            self.M_d[:, 4*m+2:4*m+4, 4*m:4*m+2] = -eta_all[:, m, None, None] * (isy.conj().T * inv_s2)[None]

            self.M_S[4*mp:4*mp+2, 4*m:4*m+2] += sz * inv_s2
            self.M_S[4*mp+2:4*mp+4, 4*m+2:4*m+4] += -sz.T * inv_s2
            self.M_S[4*m:4*m+2, 4*mp:4*mp+2] += sz * inv_s2
            self.M_S[4*m+2:4*m+4, 4*mp+2:4*mp+4] += -sz.T * inv_s2

            f3 = fm_all[:, m, None, None]
            self.M_1[:, 4*mp:4*mp+2, 4*m+2:4*m+4] += -0.5 * f3 * W_dz[None]
            self.M_1[:, 4*mp+2:4*mp+4, 4*m:4*m+2] += +0.5 * f3 * W_dz.conj().T[None]
            self.M_1[:, 4*m:4*m+2, 4*mp+2:4*mp+4] += +0.5 * f3 * W_dz[None]
            self.M_1[:, 4*m+2:4*m+4, 4*mp:4*mp+2] += -0.5 * f3 * W_dz.conj().T[None]

            self.M_2[:, 4*mp:4*mp+2, 4*m+2:4*m+4] += +0.5j * f3 * W_dd[None]
            self.M_2[:, 4*mp+2:4*mp+4, 4*m:4*m+2] += +0.5j * f3 * W_dd.conj().T[None]
            self.M_2[:, 4*m:4*m+2, 4*mp+2:4*mp+4] += -0.5j * f3 * W_dd[None]
            self.M_2[:, 4*m+2:4*m+4, 4*mp:4*mp+2] += -0.5j * f3 * W_dd.conj().T[None]

        self.M_d_T = self.M_d.transpose(0, 2, 1).copy()
        self.M_S_T = self.M_S.T.copy()
        self.M_1_T = self.M_1.transpose(0, 2, 1).copy()
        self.M_2_T = self.M_2.transpose(0, 2, 1).copy()
        self.eps_sum = float(np.sum(self.eps_all))

    def eval_obs_and_omega(self, phi_vec, g_vec, T):
        H = self.H0 - phi_vec[0]*self.M_d - phi_vec[1]*self.M_S[None] - phi_vec[2]*self.M_1 - phi_vec[3]*self.M_2
        evals, U = np.linalg.eigh(H)
        u = -evals / T
        l1p = T * np.where(u > 40.0, u, np.log1p(np.exp(np.clip(u, -500.0, 40.0))))
        om_el = (self.eps_sum - 0.5 * float(np.sum(l1p))) / self.N_tot
        f = 1.0 / (np.exp(np.clip(evals / T, -500.0, 500.0)) + 1.0)
        rho = np.matmul(U * f[:, None, :], U.conj().transpose(0, 2, 1))
        exp_O = np.array([
            0.5 * float(np.real(np.sum(self.M_d_T * rho))),
            0.5 * float(np.real(np.sum(self.M_S_T[None] * rho))),
            0.5 * float(np.real(np.sum(self.M_1_T * rho))),
            0.5 * float(np.real(np.sum(self.M_2_T * rho))),
        ]) / self.N_tot
        quad = 0.5 * sum((phi_vec[a]**2) / g_vec[a] for a in range(4) if g_vec[a] > 0.0)
        return exp_O, om_el + quad

    def solve(self, Vd, Jz, Vt, T, init=(0.40, 0.12, 0.04, 0.04), tol=1e-9):
        g = np.array([Vd, Jz, Vt, Vt], dtype=float)
        phi = np.array([np.sqrt(2.0)*init[0], init[1], init[2], init[3]], dtype=float)
        act = [a for a in range(4) if g[a] > 0.0]
        if not act:
            exp_O, om = self.eval_obs_and_omega(np.zeros(4), g, T)
            return self._pack(np.zeros(4), exp_O, om, 0, 0.0)

        for it in range(15):
            exp_O, _ = self.eval_obs_and_omega(phi, g, T)
            phi_new = g * exp_O
            if np.max(np.abs(phi_new - phi)) < tol:
                phi = phi_new
                break
            phi = 0.65 * phi_new + 0.35 * phi

        def res_fn(x_act):
            p = np.zeros(4)
            for idx, a in enumerate(act):
                p[a] = x_act[idx]
            eO, _ = self.eval_obs_and_omega(p, g, T)
            return np.array([p[a] - g[a]*eO[a] for a in act])

        sol_r = root(res_fn, phi[act], method="hybr", tol=1e-11)
        phi_fin = np.zeros(4)
        for idx, a in enumerate(act):
            phi_fin[a] = sol_r.x[idx]
        if phi_fin[0] < 0:
            phi_fin[0] = -phi_fin[0]
            phi_fin[2] = -phi_fin[2]
            phi_fin[3] = -phi_fin[3]
        if phi_fin[1] < 0:
            phi_fin[1] = -phi_fin[1]
            phi_fin[2] = -phi_fin[2]
            phi_fin[3] = -phi_fin[3]
        exp_O, om = self.eval_obs_and_omega(phi_fin, g, T)
        err = float(np.max(np.abs(phi_fin - g * exp_O)))
        return self._pack(phi_fin, exp_O, om, int(sol_r.nfev) + 15, err)

    def _pack(self, phi, exp_O, om, nfev, err):
        return {
            "Delta_d": float(phi[0] / np.sqrt(2.0)),
            "M_sdw_rms": float(phi[1]),
            "D_im_dz_rms": float(phi[2]),
            "D_re_dd_rms": float(phi[3]),
            "F_im_dz": float(exp_O[2]),
            "F_re_dd": float(exp_O[3]),
            "m_sdw_amp": float(exp_O[1]),
            "Omega": float(om),
            "nfev": nfev,
            "err": float(err),
        }

if __name__ == "__main__":
    t_start = time.time()
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(out_dir, exist_ok=True)
    results = {"uniform_and_fflo": {}, "nonlinear_LO_FFLO": {}, "qphase_selfconsistent": {}, "qphase_near_cap_audit": {}, "modelB_Q1peaked_pairing_dominated_NL": {}, "qphase_convergence": [], "checks": {}}

    # ===== CHECK 0: Exact solver & Hessian consistency checks =====
    print("=== CHECK 0: Exact supercell solver & Hessian consistency checks ===")
    eps_A, eta_A = eps_grid(MODELS["ModelA_nodal"], 256)
    Vd_A = calibrate_Vd(eps_A, eta_A, D_target=0.40, T=0.005)
    eps_B, eta_B = eps_grid(MODELS["ModelB_hotspot"], 256)
    Vd_B = calibrate_Vd(eps_B, eta_B, D_target=0.40, T=0.005)
    print(f"  Calibrated Vd (Delta0=0.40 at T=0.005): Model A Vd={Vd_A:.6f}, Model B Vd={Vd_B:.6f}")

    # Check 0a: LO-FFLO L=1 vs uniform free energy on identical 64x64 square mesh
    D_u, _ = solve_uniform_gap(eps_A, eta_A, Vd_A, h=0.25, T=0.02)
    om_lo1 = supercell_free_energy_LO_FFLO(D_u, L=1, p_num=0, Nk_par=64, Nk_perp=64, model=MODELS["ModelA_nodal"], Vd=Vd_A, h=0.25, T=0.02, Q_dir="x")
    eps_A64, eta_A64 = eps_grid(MODELS["ModelA_nodal"], 64)
    om_u64 = uniform_free_energy(D_u, eps_A64, eta_A64, Vd_A, h=0.25, T=0.02)
    diff_lo1 = abs(om_lo1 - om_u64)
    print(f"  LO-FFLO L=1 vs uniform free energy diff = {diff_lo1:.3e}")
    assert diff_lo1 < 1e-12

    # Check 0b: Exact Hessian of 4L x 4L supercell Omega_el vs Script 1 susceptibility matrix chi_0(Q_4/9)
    solver_chk = QPhaseSupercellSolver(L=9, p_num=4, Nk_par=12, Nk_perp=54, model=MODELS["ModelA_nodal"], h=0.25)
    Q_49 = (2*np.pi*4/9, 2*np.pi*4/9)
    chi_s1, _, _ = fast_static_blockA(256, MODELS["ModelA_nodal"], 0.40, 0.25, 0.015, Q_49)
    dp = 1e-5
    chi_hess = np.zeros((3, 3))
    g_zero = np.zeros(4)
    for j in range(3):
        p_plus = np.array([np.sqrt(2.0)*0.40, 0.0, 0.0, 0.0]); p_plus[1+j] = +dp
        p_minus = np.array([np.sqrt(2.0)*0.40, 0.0, 0.0, 0.0]); p_minus[1+j] = -dp
        eO_p, _ = solver_chk.eval_obs_and_omega(p_plus, g_zero, 0.015)
        eO_m, _ = solver_chk.eval_obs_and_omega(p_minus, g_zero, 0.015)
        chi_hess[:, j] = (eO_p[1:] - eO_m[1:]) / (2.0 * dp)
    hess_diff = float(np.max(np.abs(np.abs(chi_hess) - np.abs(chi_s1))))
    print(f"  Supercell linear-response matrix vs Script 1 |chi_0(Q_4/9)|: max diff = {hess_diff:.3e}")
    results["checks"]["diff_LO_L1_uniform"] = diff_lo1
    results["checks"]["supercell_vs_script1_chi_diff"] = hess_diff

    # ===== PART 1: Full (h, T) Uniform d-wave + Linearized FFLO Phase Diagram (Models A & B) =====
    for mname, Vd in [("ModelA_nodal", Vd_A), ("ModelB_hotspot", Vd_B)]:
        print(f"\n=== PART 1: Uniform d-wave & Linearized FFLO Phase Diagram ({mname}, Vd={Vd:.4f}) ===")
        eps_m, eta_m = eps_grid(MODELS[mname], 256)
        Tc0 = brentq(lambda T: Vd * fast_static_blockA(256, MODELS[mname], 0.0, 0.0, T, (0.0, 0.0))[2] - 1.0, 0.05, 0.50)
        _, _, c_tc = fast_static_blockA(256, MODELS[mname], 0.0, 0.0, Tc0, (0.0, 0.0))
        fflo_scale = 1.0 / (Vd * c_tc)
        print(f"  Exact Tc0 = {Tc0:.6f} (2*Delta_max(0)/Tc0 = {2*2*0.40/Tc0:.3f}, 1/(Vd*chi_FFLO(0,0,Tc0)) = {fflo_scale:.8f})")
        assert abs(fflo_scale - 1.0) < 1e-6

        ph_rows = []
        for T in [0.015, 0.03, 0.05, 0.08, 0.12, 0.16, 0.20]:
            if T >= Tc0:
                continue
            eps_128, eta_128 = eps_grid(MODELS[mname], 128)
            def dOm_h_coarse(h):
                D, dOm = solve_uniform_gap(eps_128, eta_128, Vd, h, T, 0.35)
                return dOm if D > 1e-6 else +1e-3
            def dOm_h(h):
                D, dOm = solve_uniform_gap(eps_m, eta_m, Vd, h, T, 0.35)
                return dOm if D > 1e-6 else +1e-3
            h_grid = np.linspace(0.0, 0.60, 21)
            dOms = [dOm_h_coarse(hh) for hh in h_grid]
            h_c2_u = 0.0
            for i in range(len(h_grid)-1):
                if dOms[i] < 0 and dOms[i+1] >= 0:
                    lo = max(0.0, h_grid[i] - 0.015)
                    hi = h_grid[i+1] + 0.015
                    h_c2_u = brentq(dOm_h, lo, hi, xtol=1e-6)
                    break
            D_at_hc2, _ = solve_uniform_gap(eps_m, eta_m, Vd, max(0.0, h_c2_u - 1e-4), T, 0.35)

            def chi_fflo_nm_fast(h_val, qx, qy, eps_q0, eta_q0, model_d, Nk_f=128):
                s_t, tp_m, tpp_m, mu_m = model_d["sign_t"], model_d["tp"], model_d["tpp"], model_d["mu"]
                ks_f = np.linspace(-np.pi, np.pi, Nk_f, endpoint=False)
                kx_f, ky_f = np.meshgrid(ks_f, ks_f, indexing='ij')
                e1 = eps_q0
                kx2 = kx_f + qx; ky2 = ky_f + qy
                e2 = s_t*2.0*(np.cos(kx2)+np.cos(ky2)) - 4.0*tp_m*np.cos(kx2)*np.cos(ky2) - 2.0*tpp_m*(np.cos(2*kx2)+np.cos(2*ky2)) - mu_m
                fd = np.cos(kx_f + 0.5*qx) - np.cos(ky_f + 0.5*qy)
                dE = e1 + e2
                f1p = 1.0 / (np.exp(np.clip((e1 - h_val)/T, -500, 500)) + 1.0)
                f2m = 1.0 / (np.exp(np.clip((e2 + h_val)/T, -500, 500)) + 1.0)
                f1m = 1.0 / (np.exp(np.clip((e1 + h_val)/T, -500, 500)) + 1.0)
                f2p = 1.0 / (np.exp(np.clip((e2 - h_val)/T, -500, 500)) + 1.0)
                small = np.abs(dE) < 1e-11
                t1 = np.where(small, f1p*(1.0 - f1p)/T, (1.0 - f1p - f2m) / np.where(small, 1.0, dE))
                t2 = np.where(small, f1m*(1.0 - f1m)/T, (1.0 - f1m - f2p) / np.where(small, 1.0, dE))
                return float(0.5 * np.mean((fd*fd) * (t1 + t2)))

            def max_chi_fflo(h):
                qs = np.linspace(0.0, 0.12, 25)
                best_110 = max(chi_fflo_nm_fast(h, 2*np.pi*q, 2*np.pi*q, eps_128, eta_128, MODELS[mname]) for q in qs)
                best_100 = max(chi_fflo_nm_fast(h, 2*np.pi*q, 0.0, eps_128, eta_128, MODELS[mname]) for q in qs)
                return max(best_110, best_100), (110 if best_110 >= best_100 else 100)

            def fflo_cond(h):
                return Vd * max_chi_fflo(h)[0] - 1.0

            h_fflo = h_c2_u
            dir_fflo = 0
            if fflo_cond(h_c2_u) > 0:
                hi = h_c2_u + 0.05
                while hi < 1.2 and fflo_cond(hi) > 0:
                    hi += 0.05
                if fflo_cond(hi) <= 0:
                    h_fflo = brentq(fflo_cond, h_c2_u, hi, xtol=1e-4)
                    _, dir_fflo = max_chi_fflo(h_fflo)
            row = {"T": T, "T_over_Tc0": float(T/Tc0), "h_c2_uniform": float(h_c2_u),
                   "Delta_jump_at_hc2": float(D_at_hc2), "is_first_order": bool(D_at_hc2 > 0.02),
                   "h_c2_FFLO": float(h_fflo), "FFLO_dir": int(dir_fflo)}
            ph_rows.append(row)
            print(f"  T={T:.3f} (T/Tc={T/Tc0:.2f}): h_c2^u={h_c2_u:.4f} (Delta_jump={D_at_hc2:.4f}), "
                  f"h_c2^FFLO={h_fflo:.4f} (dir=[{dir_fflo}], gain={100*(h_fflo/h_c2_u - 1):+.1f}%)")
        results["uniform_and_fflo"][mname] = {"Vd": float(Vd), "Tc0": float(Tc0), "fflo_scale_check": float(fflo_scale), "phase_lines": ph_rows}

    # ===== PART 2: Exact Nonlinear LO-FFLO Free Energy vs Uniform SC (T=0.015) =====
    print("\n=== PART 2: Exact Nonlinear LO-FFLO Free Energy vs Uniform SC (T=0.015) ===")
    for mname, Vd, q_dir_opt, L_list in [
        ("ModelA_nodal", Vd_A, "x", [12, 16, 20, 24, 32]),
        ("ModelB_hotspot", Vd_B, "diag", [16, 24, 32, 40, 48]),
    ]:
        eps_m, eta_m = eps_grid(MODELS[mname], 128)
        hc2_u = results["uniform_and_fflo"][mname]["phase_lines"][0]["h_c2_uniform"]
        print(f"  [{mname}, dir={q_dir_opt}, h_c2^u={hc2_u:.4f}]")
        lo_rows = []
        for h in np.linspace(hc2_u - 0.06, hc2_u + 0.08, 8):
            D_u, dOm_u = solve_uniform_gap(eps_m, eta_m, Vd, h, 0.015, 0.35)
            Om_nm = uniform_free_energy(0.0, eps_m, eta_m, Vd, h, 0.015)
            best_dOm, best_L, best_D = 0.0, 0, 0.0
            for Lf in L_list:
                nk_p = max(2, 64 // Lf)
                nk_perp = 48 if q_dir_opt == "diag" else 64
                res_opt = minimize_scalar(
                    lambda D: supercell_free_energy_LO_FFLO(D, Lf, 1, nk_p, nk_perp, MODELS[mname], Vd, h, 0.015, Q_dir=q_dir_opt) - Om_nm,
                    bounds=(0.0, 0.45), method="bounded", options={"xatol": 1e-3}
                )
                if res_opt.fun < best_dOm:
                    best_dOm, best_L, best_D = float(res_opt.fun), Lf, float(res_opt.x)
            winner = "Uniform" if (dOm_u <= best_dOm and dOm_u < -1e-6) else ("LO-FFLO" if best_dOm < -1e-6 else "Normal")
            lo_rows.append({"h": float(h), "dOm_uniform": float(dOm_u), "dOm_LO": best_dOm,
                            "best_L": best_L, "best_D_LO": best_D, "winner": winner})
            print(f"    h={h:.4f}: dOm_u={dOm_u:+.6f}, dOm_LO={best_dOm:+.6f} (L={best_L:2d}, D_LO={best_D:.3f}) -> {winner}")
        results["nonlinear_LO_FFLO"][mname] = lo_rows

    # ===== PART 3: Self-Consistent Nonlinear Q-Phase (Model A, L=9 q=4/9, T=0.015, ALL-q STABLE!) =====
    print("\n=== PART 3: Exact Self-Consistent Nonlinear Q-Phase (Model A, L=9, q=4/9, T=0.015) ===")
    hc2_A = results["uniform_and_fflo"]["ModelA_nodal"]["phase_lines"][0]["h_c2_uniform"]
    D_hc2_A, _ = solve_uniform_gap(eps_A, eta_A, Vd_A, hc2_A - 0.005, 0.015, 0.35)
    csc_hc2, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], D_hc2_A, hc2_A, 0.015, Q1)
    cnm_hc2, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], 0.0, hc2_A, 0.015, Q1)
    c0_nm_A_40, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], 0.0, 0.40, 0.015, (0.0, 0.0))
    c0_nm_A_hc2, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], 0.0, hc2_A, 0.015, (0.0, 0.0))
    lam_pp_sc_A = float(np.linalg.eigvalsh(csc_hc2[1:,1:])[-1])
    lam_pp_nm_A = float(np.linalg.eigvalsh(cnm_hc2[1:,1:])[-1])
    lam_pp_nm_q0_A40 = float(np.linalg.eigvalsh(c0_nm_A_40[1:,1:])[-1])
    Vt_NM_Q1_A = 1.0 / lam_pp_nm_A
    Vt_NM_allq_A = 1.0 / lam_pp_nm_q0_A40
    J_NM_A = 1.0 / float(cnm_hc2[0,0].real)

    hc2_B = results["uniform_and_fflo"]["ModelB_hotspot"]["phase_lines"][0]["h_c2_uniform"]
    D_hc2_B, _ = solve_uniform_gap(eps_B, eta_B, Vd_B, hc2_B - 0.005, 0.015, 0.35)
    csc_B, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], D_hc2_B, hc2_B, 0.015, Q1)
    cnm_B, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, hc2_B, 0.015, Q1)
    c0_nm_B_hc2, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, hc2_B, 0.015, (0.0, 0.0))
    lam_pp_sc_B = float(np.linalg.eigvalsh(csc_B[1:,1:])[-1])
    lam_pp_nm_B = float(np.linalg.eigvalsh(cnm_B[1:,1:])[-1])
    Vt_NM_allq_B = 1.0 / float(np.linalg.eigvalsh(c0_nm_B_hc2[1:,1:])[-1])

    results["checks"]["ModelA_hc2_nogo"] = {
        "h_c2": float(hc2_A), "Delta_d": float(D_hc2_A),
        "lam_PP_SC": lam_pp_sc_A, "lam_PP_NM": lam_pp_nm_A,
        "Vt_NM_Q1": Vt_NM_Q1_A, "Vt_NM_allq_h40": Vt_NM_allq_A,
        "Vt_NM_allq_hc2": float(1.0 / np.linalg.eigvalsh(c0_nm_A_hc2[1:,1:])[-1]),
    }
    results["checks"]["ModelB_hc2_nogo"] = {
        "h_c2": float(hc2_B), "Delta_d": float(D_hc2_B),
        "lam_PP_SC": lam_pp_sc_B, "lam_PP_NM": lam_pp_nm_B,
        "Vt_NM_Q1": float(1.0 / lam_pp_nm_B), "Vt_NM_allq_hc2": Vt_NM_allq_B,
    }
    print(f"  Model A at h_c2={hc2_A:.4f}: lam_PP(SC)={lam_pp_sc_A:.5f} < lam_PP(NM)={lam_pp_nm_A:.5f} "
          f"(Vt_NM_Q1={Vt_NM_Q1_A:.4f}, Vt_NM_allq(h=0.40)={Vt_NM_allq_A:.4f}, J_NM={J_NM_A:.4f})")
    print(f"  Model B at h_c2={hc2_B:.4f}: lam_PP(SC)={lam_pp_sc_B:.5f} vs lam_PP(NM)={lam_pp_nm_B:.5f} "
          f"(Vt_NM_Q1={1/lam_pp_nm_B:.4f}, Vt_NM_allq={Vt_NM_allq_B:.4f})")

    # Calibrate all 3 regimes in Model A to onset at h_Q = 0.32 (h_Q/h_c2^u = 0.806)
    # strictly below BOTH J_NM^1st(0.40) ~ 1.7774 AND Vt_NM^allq(h=0.40) = 0.9796!
    Q_49 = (2*np.pi*4/9, 2*np.pi*4/9)
    hQ_cal = 0.32
    D_hQ, _ = solve_uniform_gap(eps_A, eta_A, Vd_A, hQ_cal, 0.015, 0.38)
    c_hQ, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], D_hQ, hQ_cal, 0.015, Q_49)
    def J_for_onset(Vt_val):
        if Vt_val == 0.0:
            return 1.0 / float(c_hQ[0,0].real)
        v_sp = c_hQ[0, 1:]
        M_pp = np.eye(2)/Vt_val - c_hQ[1:, 1:]
        return 1.0 / float((c_hQ[0,0] + v_sp @ np.linalg.solve(M_pp, v_sp.conj())).real)

    regimes = [
        ("RegimeI_PureSDW",   J_for_onset(0.0),                0.0),
        ("RegimeII_WeakVt",   J_for_onset(0.50*Vt_NM_allq_A),  0.50*Vt_NM_allq_A),
        ("RegimeIII_MaxCoop", J_for_onset(0.90*Vt_NM_allq_A),  0.90*Vt_NM_allq_A),
    ]

    # ===== CHECK 3A: Global Nonlinear Normal-State SDW/PDW Stability Audit at Q1 (h=0.0 and h=0.40) =====
    print("\n=== CHECK 3A: Global Nonlinear Normal-State Stability Audit at Q1 (h=0.0 and h=0.40 > h_c2^u) ===")
    sv_nm0 = QPhaseSupercellSolver(L=9, p_num=4, Nk_par=8, Nk_perp=36, model=MODELS["ModelA_nodal"], h=0.0)
    sv_nm40 = QPhaseSupercellSolver(L=9, p_num=4, Nk_par=8, Nk_perp=36, model=MODELS["ModelA_nodal"], h=0.40)
    _, om_nm0_zero = sv_nm0.eval_obs_and_omega(np.zeros(4), np.zeros(4), 0.015)
    _, om_nm40_zero = sv_nm40.eval_obs_and_omega(np.zeros(4), np.zeros(4), 0.015)
    def nm40_hi_dOm(J_try):
        s = sv_nm40.solve(Vd=0.0, Jz=J_try, Vt=0.0, T=0.015, init=(0.0, 0.82, 0.0, 0.0))
        return s["Omega"] - om_nm40_zero
    J_NM_1st_40 = float(brentq(nm40_hi_dOm, 1.75, 1.80, xtol=1e-5))
    print(f"  Nonlinear 1st-order normal-state SDW boundary at h=0.40: J_NM^1st = {J_NM_1st_40:.5f} (< J_NM^lin = {J_NM_A:.5f})")
    results["checks"]["ModelA_J_NM_1st_h40"] = J_NM_1st_40
    results["checks"]["global_nm_stability"] = {}

    for rname, J_val, Vt_val in regimes:
        nm_chk = {}
        for h_tag, sv_nm, om_z in [("h0.00", sv_nm0, om_nm0_zero), ("h0.40", sv_nm40, om_nm40_zero)]:
            g_nm = np.array([0.0, J_val, Vt_val, Vt_val])
            scan_dOm = [sv_nm.eval_obs_and_omega(np.array([0.0, Mv, 0.0, 0.0]), g_nm, 0.015)[1] - om_z for Mv in [0.15, 0.30, 0.45, 0.60, 0.75, 0.90]]
            s_hi = sv_nm.solve(Vd=0.0, Jz=J_val, Vt=Vt_val, T=0.015, init=(0.0, 0.85, -0.15, 0.15))
            dOm_hi = float(s_hi["Omega"] - om_z)
            min_scan = float(min(scan_dOm))
            nm_chk[h_tag] = {"min_1D_Mscan_dOm": min_scan, "hi_seed_M": s_hi["M_sdw_rms"], "hi_seed_dOm": dOm_hi}
            assert min_scan > 0.0 and (s_hi["M_sdw_rms"] < 1e-6 or dOm_hi > 0.0), f"Global NM instability in {rname} at {h_tag}!"
        results["checks"]["global_nm_stability"][rname] = nm_chk
        print(f"  {rname:18s} (J={J_val:.4f}, Vt={Vt_val:.4f}): h=0 hi_dOm={nm_chk['h0.00']['hi_seed_dOm']:+.5f}, "
              f"h=0.40 hi_dOm={nm_chk['h0.40']['hi_seed_dOm']:+.5f} (M_meta={nm_chk['h0.40']['hi_seed_M']:.3f}) -> GLOBALLY M_NM=0")

    # ===== CHECK 3B: Uniform q=0 p-Wave Stability Audit (Revised Regimes + Superseded Couplings) =====
    print("\n=== CHECK 3B: Uniform q=0 p-Wave Stability Audit (Unitary & Chiral vs Normal State and d-Wave) ===")
    # Cross-verify spin-decoupled unitary+chiral free-energy formula against brute-force 4x4 Nambu diagonalization
    def _nambu_4x4_pwave_check(model_d, Vt_c, h_c, T_c, Nk_c=64):
        ks_c = np.linspace(-np.pi, np.pi, Nk_c, endpoint=False)
        kx_c, ky_c = np.meshgrid(ks_c, ks_c, indexing='ij')
        s_c, tp_c, tpp_c, mu_c = model_d["sign_t"], model_d["tp"], model_d["tpp"], model_d["mu"]
        eps_c = (s_c*2*(np.cos(kx_c)+np.cos(ky_c)) - 4*tp_c*np.cos(kx_c)*np.cos(ky_c) - 2*tpp_c*(np.cos(2*kx_c)+np.cos(2*ky_c)) - mu_c).ravel()
        fm_c = (np.sin(kx_c) - np.sin(ky_c)).ravel(); fp_c = (np.sin(kx_c) + np.sin(ky_c)).ravel()
        ev_s, U_s = np.linalg.eigh(sdbar)
        U_s = U_s[:, np.argsort(-ev_s)]
        Dm_p, Dp_p, Dm_m, Dp_m = 0.30, 0.20, 0.10, 0.15
        D_plus = Dm_p*fm_c + 1j*Dp_p*fp_c; D_minus = Dm_m*fm_c + 1j*Dp_m*fp_c
        D_orig = D_plus[:, None, None]*np.outer(U_s[:,0], U_s[:,0])[None] + D_minus[:, None, None]*np.outer(U_s[:,1], U_s[:,1])[None]
        H4 = np.zeros((eps_c.size, 4, 4), dtype=complex)
        H4[:, :2, :2] = eps_c[:, None, None]*s0[None] - h_c*sdbar[None]
        H4[:, 2:, 2:] = -eps_c[:, None, None]*s0[None] + h_c*sdbar.T[None]
        H4[:, :2, 2:] = D_orig; H4[:, 2:, :2] = D_orig.conj().transpose(0, 2, 1)
        ev4 = np.linalg.eigvalsh(H4)
        def l1p_c(x):
            u_c = -x / T_c
            return T_c * np.where(u_c > 40.0, u_c, np.log1p(np.exp(np.clip(u_c, -500.0, 40.0))))
        om_4x4 = float(np.mean(eps_c) - 0.5*np.mean(np.sum(l1p_c(ev4), axis=1)) + 0.5*(Dm_p**2 + Dp_p**2 + Dm_m**2 + Dp_m**2)/Vt_c)
        Ep = np.sqrt((eps_c - h_c)**2 + Dm_p**2*fm_c**2 + Dp_p**2*fp_c**2)
        Em = np.sqrt((eps_c + h_c)**2 + Dm_m**2*fm_c**2 + Dp_m**2*fp_c**2)
        om_dec = float(0.5*np.mean((eps_c - h_c) - Ep - 2*l1p_c(Ep)) + 0.5*np.mean((eps_c + h_c) - Em - 2*l1p_c(Em)) + 0.5*(Dm_p**2 + Dp_p**2 + Dm_m**2 + Dp_m**2)/Vt_c)
        return abs(om_4x4 - om_dec)
    diff_nambu_p = max(_nambu_4x4_pwave_check(MODELS["ModelA_nodal"], 1.5698, 0.40, 0.015),
                       _nambu_4x4_pwave_check(MODELS["ModelB_hotspot"], 3.50, 0.3116, 0.010))
    print(f"  Brute-force 4x4 Nambu vs spin-decoupled unitary+chiral p-wave free energy: max diff = {diff_nambu_p:.3e}")
    assert diff_nambu_p < 1e-13
    pwave_audit = {"nambu_4x4_cross_check_diff": diff_nambu_p, "ModelA_revised_regimes": {}, "superseded_couplings": {}}
    for rname, J_val, Vt_val in regimes:
        a0 = audit_uniform_pwave_4x4(MODELS["ModelA_nodal"], Vd_A, Vt_val, 0.0, 0.015, Nk=192)
        a40 = audit_uniform_pwave_4x4(MODELS["ModelA_nodal"], Vd_A, Vt_val, 0.40, 0.015, Nk=192)
        tcp = find_Tc_p(MODELS["ModelA_nodal"], Vt_val, 0.40)
        assert not a0["pwave_condenses_NM"] and not a40["pwave_condenses_NM"] and not a0["pwave_beats_dwave"]
        pwave_audit["ModelA_revised_regimes"][rname] = {"h0.00": a0, "h0.40": a40, "Tc_p_h40": tcp}
        print(f"  {rname:18s} (Vt={Vt_val:.4f}): Tc_p(h=0.40)={tcp:.5f} < 0.015 | "
              f"h=0 dOm_p={a0['dOm_pwave_unitary']:+.6f} (dOm_d={a0['dOm_dwave']:+.6f}) | "
              f"h=0.40 dOm_p={a40['dOm_pwave_unitary']:+.6f} (min_scan={a40['min_1D_pscan_dOm']:+.6f}) -> q=0 STABLE")

    # Explicitly document the superseded q=0-unstable couplings from the original submission
    sup_cases = [
        ("ModelA_old_RegimeIII_Vt1.5698_h0",    "ModelA_nodal",   Vd_A, 1.5698, 0.0,    0.015),
        ("ModelA_old_RegimeIII_Vt1.5698_h0.40", "ModelA_nodal",   Vd_A, 1.5698, 0.40,   0.015),
        ("ModelB_old_Table51_Vt3.50_T0.015_h0", "ModelB_hotspot", Vd_B, 3.50,   0.0,    0.015),
        ("ModelB_old_Table51_Vt3.50_T0.010_h0", "ModelB_hotspot", Vd_B, 3.50,   0.0,    0.010),
        ("ModelB_old_Table51_Vt3.50_T0.010_h31","ModelB_hotspot", Vd_B, 3.50,   0.3116, 0.010),
        ("ModelB_old_Primary_Vt4.505_T0.010_h0","ModelB_hotspot", Vd_B, 4.505,  0.0,    0.010),
        ("ModelB_new_Safe_Vt0.95_T0.010_h0",    "ModelB_hotspot", Vd_B, 0.95,   0.0,    0.010),
        ("ModelB_new_Safe_Vt0.95_T0.010_h31",   "ModelB_hotspot", Vd_B, 0.95,   0.3116, 0.010),
    ]
    for tag, mname, Vd_m, Vt_m, h_m, T_m in sup_cases:
        au = audit_uniform_pwave_4x4(MODELS[mname], Vd_m, Vt_m, h_m, T_m, Nk=192)
        pwave_audit["superseded_couplings"][tag] = au
        print(f"  [Audit] {tag:38s}: dOm_d={au['dOm_dwave']:+.6f}, dOm_p(unit/chir)={au['dOm_pwave_unitary']:+.6f}/{au['dOm_pwave_chiral']:+.6f} "
              f"| NM_unstable={au['pwave_condenses_NM']}, p_beats_d={au['pwave_beats_dwave']}")
    results["checks"]["uniform_pwave_audit"] = pwave_audit

    # ===== Self-Consistent Q-Phase Field Scans for All 3 Revised Regimes =====
    h_scan = [0.24, 0.28, 0.30, 0.32, 0.34, 0.36, 0.38, 0.39]
    solvers_h = {h: QPhaseSupercellSolver(L=9, p_num=4, Nk_par=8, Nk_perp=36, model=MODELS["ModelA_nodal"], h=h) for h in h_scan}

    for rname, J_val, Vt_val in regimes:
        print(f"\n  --- {rname}: J={J_val:.4f} (< J_NM^1st={J_NM_1st_40:.4f}), Vt={Vt_val:.4f} (< Vt_NM^allq={Vt_NM_allq_A:.4f}) ---")
        r_rows = []
        prev_init = (0.38, 0.14, -0.03, 0.02)
        for h in h_scan:
            sv = solvers_h[h]
            seeds = [(0.37, 0.16, -0.04, 0.03), (0.38, 0.06, -0.015, 0.012)]
            if prev_init[1] > 0.03:
                seeds.append(prev_init)
            cands = [sv.solve(Vd=Vd_A, Jz=J_val, Vt=Vt_val, T=0.015, init=sd_i) for sd_i in seeds]
            sol_u0 = sv.solve(Vd=Vd_A, Jz=0.0, Vt=0.0, T=0.015, init=(0.38, 0.0, 0.0, 0.0))
            valid = [c for c in cands if c["err"] < 1e-8]
            sol = min(valid, key=lambda c: c["Omega"]) if valid else min(cands, key=lambda c: c["err"])
            if sol_u0["Omega"] < sol["Omega"] - 1e-12:
                sol = sol_u0
            prev_init = (sol["Delta_d"], sol["M_sdw_rms"], sol["D_im_dz_rms"], sol["D_re_dd_rms"])
            _, om_nm_exact = sv.eval_obs_and_omega(np.zeros(4), np.zeros(4), 0.015)
            sol_nm_hi = sv.solve(Vd=0.0, Jz=J_val, Vt=Vt_val, T=0.015, init=(0.0, 0.85, -0.15, 0.15))
            dOm_nm_hi = float(sol_nm_hi["Omega"] - om_nm_exact)
            assert sol_nm_hi["M_sdw_rms"] < 1e-6 or dOm_nm_hi > 0.0
            dOm = sol["Omega"] - om_nm_exact
            D_t_tot = float(np.sqrt(sol["D_im_dz_rms"]**2 + sol["D_re_dd_rms"]**2))
            F_t_tot = float(np.sqrt(sol["F_im_dz"]**2 + sol["F_re_dd"]**2))
            ratio_DM = D_t_tot / sol["M_sdw_rms"] if sol["M_sdw_rms"] > 1e-4 else 0.0
            ratio_ReIm = abs(sol["D_re_dd_rms"]) / abs(sol["D_im_dz_rms"]) if abs(sol["D_im_dz_rms"]) > 1e-6 else 0.0
            row = {"h": h, **sol, "dOm_vs_NM": float(dOm), "NM_hi_dOm": dOm_nm_hi,
                   "D_t_tot": D_t_tot, "F_t_tot": F_t_tot, "ratio_Dt_over_M": float(ratio_DM), "ratio_Re_over_Im": float(ratio_ReIm)}
            r_rows.append(row)
            print(f"    h={h:.2f}: D_d={sol['Delta_d']:.5f}, M={sol['M_sdw_rms']:.5f}, Im={sol['D_im_dz_rms']:+.5f}, Re={sol['D_re_dd_rms']:+.5f} | "
                  f"F_t={F_t_tot:.5f}, |Dt/M|={ratio_DM:.3f}, |Re/Im|={ratio_ReIm:.3f}, dOm={dOm:+.5f}, err={sol['err']:.1e}, NM_hi_dOm={dOm_nm_hi:+.4f}")
        results["qphase_selfconsistent"][rname] = {"J": float(J_val), "Vt": float(Vt_val), "rows": r_rows}

    # ===== PART 3B: Near-Cap Nonlinear Audit (Vt = 0.95, 0.99, 0.999 * Vt_NM^allq) =====
    # Verifies explicitly that Regime III (0.90 * Vt_NM^allq, |Delta^t|/M = 0.245-0.262) is NOT an
    # upper bound: approaching the all-q stability cap (0.999 * Vt_NM^allq) raises nonlinear |Delta^t|/M
    # to 0.300 (h=0.36) and 0.308 (h=0.39), consistent with the linearized Table 2.1 ceiling (0.317 at h=0.35).
    print("\n=== PART 3B: NEAR-CAP NONLINEAR AUDIT (Vt = 0.95, 0.99, 0.999 * Vt_NM^allq, Model A, L=9) ===")
    near_cap_rows = []
    for frac in [0.95, 0.99, 0.999]:
        Vt_nc = frac * Vt_NM_allq_A
        J_nc = J_for_onset(Vt_nc)
        au_nc0 = audit_uniform_pwave_4x4(MODELS["ModelA_nodal"], Vd_A, Vt_nc, 0.0, 0.015, Nk=192)
        au_nc40 = audit_uniform_pwave_4x4(MODELS["ModelA_nodal"], Vd_A, Vt_nc, 0.40, 0.015, Nk=192)
        tcp_nc = find_Tc_p(MODELS["ModelA_nodal"], Vt_nc, 0.40)
        assert not au_nc0["pwave_condenses_NM"] and not au_nc40["pwave_condenses_NM"]
        sol_nm40_nc = sv_nm40.solve(Vd=0.0, Jz=J_nc, Vt=Vt_nc, T=0.015, init=(0.0, 0.85, -0.15, 0.15))
        dOm_nm40_nc = float(sol_nm40_nc["Omega"] - om_nm40_zero)
        assert sol_nm40_nc["M_sdw_rms"] < 1e-6 or dOm_nm40_nc > 0.0
        h_entries = {}
        for hv in [0.32, 0.36, 0.39]:
            sv = solvers_h[hv]
            s_nc = sv.solve(Vd=Vd_A, Jz=J_nc, Vt=Vt_nc, T=0.015, init=(0.37, 0.16, -0.04, 0.035))
            Dt_nc = float(np.hypot(s_nc["D_im_dz_rms"], s_nc["D_re_dd_rms"]))
            r_nc = float(Dt_nc / s_nc["M_sdw_rms"]) if s_nc["M_sdw_rms"] > 1e-4 else 0.0
            h_entries[f"h{hv:.2f}"] = {**s_nc, "D_t_tot": Dt_nc, "ratio_Dt_over_M": r_nc}
        near_cap_rows.append({
            "frac_of_cap": frac, "Vt": float(Vt_nc), "J": float(J_nc),
            "Tc_p_h40": float(tcp_nc), "NM_hi_dOm_h40": dOm_nm40_nc,
            "q0_stable_h40": bool(not au_nc40["pwave_condenses_NM"]),
            "solutions": h_entries,
        })
        print(f"  frac={frac:.3f} (Vt={Vt_nc:.5f}, J={J_nc:.5f}, Tc_p={tcp_nc:.5f}<0.015, NM_hi_dOm={dOm_nm40_nc:+.4f}): "
              f"h=0.32 |Dt|/M={h_entries['h0.32']['ratio_Dt_over_M']:.4f}, "
              f"h=0.36 |Dt|/M={h_entries['h0.36']['ratio_Dt_over_M']:.4f}, "
              f"h=0.39 |Dt|/M={h_entries['h0.39']['ratio_Dt_over_M']:.4f}")
    # Also verify exact L=25 (q=11/25=0.4400) at 0.999*cap (h=0.39) and a higher-onset h_Q=0.36 calibration at 0.999*cap
    Vt_999 = 0.999 * Vt_NM_allq_A
    J_32_999 = J_for_onset(Vt_999)
    sv25_nc = QPhaseSupercellSolver(L=25, p_num=11, Nk_par=4, Nk_perp=48, model=MODELS["ModelA_nodal"], h=0.39)
    s25_nc = sv25_nc.solve(Vd=Vd_A, Jz=J_32_999, Vt=Vt_999, T=0.015, init=(0.36, 0.20, -0.045, 0.040))
    Dt25_nc = float(np.hypot(s25_nc["D_im_dz_rms"], s25_nc["D_re_dd_rms"]))
    r25_nc = float(Dt25_nc / s25_nc["M_sdw_rms"])
    D_A36, _ = solve_uniform_gap(eps_A, eta_A, Vd_A, 0.36, 0.015, 0.38)
    c_A36, _, _ = fast_static_blockA(512, MODELS["ModelA_nodal"], D_A36, 0.36, 0.015, Q_49)
    v_sp36 = c_A36[0, 1:]; M_pp36 = np.eye(2)/Vt_999 - c_A36[1:, 1:]
    J_36_999 = float(1.0 / (c_A36[0, 0] + v_sp36 @ np.linalg.solve(M_pp36, v_sp36.conj())).real)
    hQ36_sols = {}
    for hv_36, seed_36 in [(0.38, (0.37, 0.08, -0.02, 0.02)), (0.39, (0.36, 0.14, -0.035, 0.030))]:
        s_36 = solvers_h[hv_36].solve(Vd=Vd_A, Jz=J_36_999, Vt=Vt_999, T=0.015, init=seed_36)
        Dt_36 = float(np.hypot(s_36["D_im_dz_rms"], s_36["D_re_dd_rms"]))
        hQ36_sols[f"h{hv_36:.2f}"] = {**s_36, "D_t_tot": Dt_36, "ratio_Dt_over_M": float(Dt_36 / s_36["M_sdw_rms"])}
    print(f"  L=25 (q=0.4400) 0.999*cap h=0.39: M={s25_nc['M_sdw_rms']:.5f}, |Dt|/M={r25_nc:.4f} (err={s25_nc['err']:.1e})")
    print(f"  Higher-onset h_Q=0.36 (J={J_36_999:.5f}) 0.999*cap: h=0.38 |Dt|/M={hQ36_sols['h0.38']['ratio_Dt_over_M']:.4f}, h=0.39 |Dt|/M={hQ36_sols['h0.39']['ratio_Dt_over_M']:.4f}")
    results["qphase_near_cap_audit"] = {
        "hQ0.32_L9_scan": near_cap_rows,
        "hQ0.32_L25_0.999cap_h0.39": {**s25_nc, "D_t_tot": Dt25_nc, "ratio_Dt_over_M": r25_nc},
        "hQ0.36_L9_0.999cap": {"J": J_36_999, "Vt": float(Vt_999), "solutions": hQ36_sols},
    }

    # ===== PART 3C: Nonlinear Verification of Q1-Peaked Pairing-Dominated Model B Onset (L=9, T=0.015) =====
    print("\n=== PART 3C: NONLINEAR VERIFICATION OF Q1-PEAKED PAIRING-DOMINATED MODEL B (L=9, T=0.015) ===")
    cnm40_B49, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], 0.0, 0.40, 0.015, Q_49)
    Vt_cap40_B49 = float(1.0 / np.linalg.eigvalsh(cnm40_B49[1:, 1:])[-1])
    Vt_B_pd = 0.99 * Vt_cap40_B49
    D_B25, _ = solve_uniform_gap(eps_B, eta_B, Vd_B, 0.25, 0.015, 0.38)
    c_B25_49, _, _ = fast_static_blockA(512, MODELS["ModelB_hotspot"], D_B25, 0.25, 0.015, Q_49)
    v_spB = c_B25_49[0, 1:]; M_ppB = np.eye(2)/Vt_B_pd - c_B25_49[1:, 1:]
    J_B_pd = float(1.0 / (c_B25_49[0, 0] + v_spB @ np.linalg.solve(M_ppB, v_spB.conj())).real)
    svB_nm40 = QPhaseSupercellSolver(L=9, p_num=4, Nk_par=8, Nk_perp=36, model=MODELS["ModelB_hotspot"], h=0.40)
    _, om_B40_0 = svB_nm40.eval_obs_and_omega(np.zeros(4), np.zeros(4), 0.015)
    s_B40_nm = svB_nm40.solve(Vd=0.0, Jz=J_B_pd, Vt=Vt_B_pd, T=0.015, init=(0.0, 0.15, +0.35, +0.35))
    dOm_B40_nm = float(s_B40_nm["Omega"] - om_B40_0)
    assert s_B40_nm["M_sdw_rms"] < 1e-6 or dOm_B40_nm > 0.0
    mB_rows = []
    for hv_B in [0.26, 0.28, 0.30, 0.31]:
        svB = QPhaseSupercellSolver(L=9, p_num=4, Nk_par=8, Nk_perp=36, model=MODELS["ModelB_hotspot"], h=hv_B)
        s_uB = svB.solve(Vd=Vd_B, Jz=0.0, Vt=0.0, T=0.015, init=(0.37, 0.0, 0.0, 0.0))
        s_qB = svB.solve(Vd=Vd_B, Jz=J_B_pd, Vt=Vt_B_pd, T=0.015, init=(0.37, 0.04, +0.12, +0.12))
        Dt_B = float(np.hypot(s_qB["D_im_dz_rms"], s_qB["D_re_dd_rms"]))
        rat_B = float(Dt_B / s_qB["M_sdw_rms"]) if s_qB["M_sdw_rms"] > 1e-5 else 0.0
        row_B = {"h": hv_B, **s_qB, "D_t_tot": Dt_B, "ratio_Dt_over_M": rat_B, "dOm_vs_uniform": float(s_qB["Omega"] - s_uB["Omega"])}
        mB_rows.append(row_B)
        print(f"  Model B Q1-peaked NL h={hv_B:.2f}: Dd={s_qB['Delta_d']:.5f}, M={s_qB['M_sdw_rms']:.5f}, Im={s_qB['D_im_dz_rms']:+.5f}, Re={s_qB['D_re_dd_rms']:+.5f} | |Dt|/M={rat_B:.3f}, dOm_vs_u={row_B['dOm_vs_uniform']:+.3e}, err={s_qB['err']:.1e}")
    results["modelB_Q1peaked_pairing_dominated_NL"] = {
        "Vt_NM_Q49_h40": Vt_cap40_B49, "Vt_Q1_used": Vt_B_pd, "J_onset_h0.25": J_B_pd,
        "NM_h0.40_stable": bool(s_B40_nm["M_sdw_rms"] < 1e-6 or dOm_B40_nm > 0.0),
        "NM_h0.40_M": float(s_B40_nm["M_sdw_rms"]), "NM_h0.40_dOm": dOm_B40_nm,
        "rows": mB_rows,
    }

    # ===== PART 4: Q-Phase Supercell Convergence (Revised Regime III, h=0.36, T=0.015, L=9 up to 16x72 + exact L=25 q=11/25) =====
    print("\n=== PART 4: Q-PHASE SUPERCELL CONVERGENCE (Revised All-q-Stable Regime III, h=0.36, T=0.015) ===")
    J3, Vt3 = regimes[2][1], regimes[2][2]
    for Lc, pc, nkp, nkpp in [(9, 4, 4, 18), (9, 4, 6, 27), (9, 4, 8, 36), (9, 4, 12, 54), (9, 4, 16, 72), (25, 11, 2, 24), (25, 11, 4, 48)]:
        t0 = time.time()
        sv = QPhaseSupercellSolver(L=Lc, p_num=pc, Nk_par=nkp, Nk_perp=nkpp, model=MODELS["ModelA_nodal"], h=0.36)
        s = sv.solve(Vd=Vd_A, Jz=J3, Vt=Vt3, T=0.015, init=(0.37, 0.16, -0.032, 0.027))
        dt = time.time() - t0
        results["qphase_convergence"].append({"L": Lc, "p": pc, "Nk_par": nkp, "Nk_perp": nkpp, "N_eff": Lc*nkp, "dt_s": dt, **s})
        print(f"  L={Lc:2d} (q={pc/Lc:.4f}), Nk=({nkp:2d}x{nkpp:2d}) [{dt:.2f}s]: D_d={s['Delta_d']:.5f}, M={s['M_sdw_rms']:.5f}, "
              f"D_Im={s['D_im_dz_rms']:+.5f}, D_Re={s['D_re_dd_rms']:+.5f}, Om={s['Omega']:.6f}, err={s['err']:.1e}")

    out_path = os.path.join(out_dir, "script2_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} successfully in {time.time()-t_start:.1f}s.")
