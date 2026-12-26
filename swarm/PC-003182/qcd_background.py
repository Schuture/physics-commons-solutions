"""Pure NumPy/SciPy Standard-Model QCD-crossover thermal history.

Implements the Saikawa & Shirai (2018, arXiv:1803.01038) analytic fits for
g*_rho(T), g*_s(T), blended smoothly with the lattice-QCD table
(data/lattice_gstar_table.txt, T in [1 MeV, 282 GeV]) as in Franciolini,
Pritchard & Tada (2026, arXiv:2609.29078). Solves:
  1. The continuity ODE for T(eta), a(eta), H(eta), w(eta), cs2(eta)
     with scipy DOP853 (rtol=1e-11, atol=1e-13).
  2. The linear-perturbation ODE for Phi(a) across the QCD crossover
     (Franciolini, Musco, Pani & Urbano 2022, arXiv:2209.05959, Eq. 6).
"""
import os
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp

M_PL_GEV = 2.435e18
HBARC_GEV_CM = 1.973269804e-14
CM_PER_MPC = 3.0856775814913673e24
GEV_TO_INV_MPC = CM_PER_MPC / HBARC_GEV_CM
C_M_S = 2.99792458e8
M_PER_MPC = CM_PER_MPC * 1e-2
# Exact f = c k / (2 pi Mpc) in Hz per Mpc^-1
MPC_INV_TO_HZ_EXACT = C_M_S / (2.0 * np.pi * M_PER_MPC)
# Convention in QCD-SIGW tabulated kernels (checked directly from kernels_ng15.npz)
T0_KELVIN = 2.725
KELVIN_TO_GEV = 8.617333262e-14
T0_GEV = T0_KELVIN * KELVIN_TO_GEV
M_SUN_GEV = 1.115746e57  # M_sun * c^2 in GeV
OMEGA_R0_H2 = 4.2e-5
OMEGA_DM = 0.264

# --- Saikawa & Shirai (2018, arXiv:1803.01038) App. C ---
_A = np.array([1.0, 1.11724e0, 3.12672e-1, -4.68049e-2, -2.65004e-2, -1.19760e-3,
               1.82812e-4, 1.36436e-4, 8.55051e-5, 1.22840e-5, 3.82259e-7, -6.87035e-9])
_B = np.array([1.43382e-2, 1.37559e-2, 2.92108e-3, -5.38533e-4, -1.62496e-4, -2.87906e-5,
               -3.84278e-6, 2.78776e-6, 7.40342e-7, 1.17210e-7, 3.72499e-9, -6.74107e-11])
_C = np.array([1.0, 6.07869e-1, -1.54485e-1, -2.24034e-1, -2.82147e-2, 2.90620e-2,
               6.86778e-3, -1.00005e-3, -1.69104e-4, 1.06301e-5, 1.69528e-6, -9.33311e-8])
_D = np.array([7.07388e1, 9.18011e1, 3.31892e1, -1.39779e0, -1.52558e0, -1.97857e-2,
               -1.60146e-1, 8.22615e-5, 2.02651e-2, -1.82134e-5, 7.83943e-5, 7.13518e-5])
_POW = np.arange(12)

_M_E, _M_MU = 511e-6, 0.1056
_M_PI0, _M_PIC = 0.135, 0.140
_M_1, _M_2, _M_3, _M_4 = 0.5, 0.77, 1.2, 2.0
_T_MATCH = 0.120
_T_ASYMPTOTIC_RD = 1.5e-5
_ASYMPTOTIC_BLEND_WIDTH = 0.3
_BLEND_WIDTH = 0.5


def _poly(t, coeffs):
    return np.sum(t[..., None] ** _POW * coeffs, axis=-1)


def _gstar_high(T):
    t = np.log(T)
    grho = _poly(t, _A) / _poly(t, _B)
    ratio = 1.0 + _poly(t, _C) / _poly(t, _D)
    return grho, grho / ratio


def _f_rho(x):
    return np.exp(-1.04855 * x) * (1.0 + 1.03757 * x + 0.508630 * x**2 + 0.0893988 * x**3)


def _b_rho(x):
    return np.exp(-1.03149 * x) * (1.0 + 1.03317 * x + 0.398264 * x**2 + 0.0648056 * x**3)


def _f_s(x):
    return np.exp(-1.04190 * x) * (1.0 + 1.03400 * x + 0.456426 * x**2 + 0.0595248 * x**3)


def _b_s(x):
    return np.exp(-1.03365 * x) * (1.0 + 1.03397 * x + 0.342548 * x**2 + 0.0506182 * x**3)


def _S_fit(x):
    return 1.0 + 1.75 * np.exp(-1.0419 * x) * (1.0 + 1.034 * x + 0.456426 * x**2 + 0.0595249 * x**3)


def _gstar_low_nu(T):
    xe = _M_E / T
    return 1.353 * _S_fit(xe) ** (4.0 / 3.0), 1.923 * _S_fit(xe)


def _gstar_low_nonnu(T):
    xe, xmu = _M_E / T, _M_MU / T
    xpi0, xpic = _M_PI0 / T, _M_PIC / T
    x1, x2, x3, x4 = _M_1 / T, _M_2 / T, _M_3 / T, _M_4 / T
    grho = (2.030 + 3.495 * _f_rho(xe) + 3.446 * _f_rho(xmu)
            + 1.05 * _b_rho(xpi0) + 2.08 * _b_rho(xpic) + 4.165 * _b_rho(x1)
            + 30.55 * _b_rho(x2) + 89.4 * _b_rho(x3) + 8209.0 * _b_rho(x4))
    gs = (2.008 + 3.442 * _f_s(xe) + 3.468 * _f_s(xmu)
          + 1.034 * _b_s(xpi0) + 2.068 * _b_s(xpic) + 4.16 * _b_s(x1)
          + 30.55 * _b_s(x2) + 90.0 * _b_s(x3) + 6209.0 * _b_s(x4))
    return grho, gs


def _P_low(T):
    grho_nu, gs_nu = _gstar_low_nu(T)
    grho_x, gs_x = _gstar_low_nonnu(T)
    Tnu_over_T = (4.0 / 11.0) ** (1.0 / 3.0) * _S_fit(_M_E / T) ** (1.0 / 3.0)
    return ((4.0 / 3.0) * gs_x - grho_x) + ((4.0 / 3.0) * Tnu_over_T * gs_nu - grho_nu)


def _grho_low_tot(T):
    return _gstar_low_nu(T)[0] + _gstar_low_nonnu(T)[0]


def _ss_w_cs2(T):
    T = np.asarray(T, dtype=float)
    eps = 1e-5
    T_p = T * np.exp(eps)
    T_m = T * np.exp(-eps)

    # High branch (mask out T < T_MATCH safely where poly can go negative)
    with np.errstate(divide="ignore", invalid="ignore"):
        gr_h, gs_h = _gstar_high(T)
        gr_hp, gs_hp = _gstar_high(T_p)
        gr_hm, gs_hm = _gstar_high(T_m)
        dln_gr_h = (np.log(np.maximum(gr_hp, 1e-300)) - np.log(np.maximum(gr_hm, 1e-300))) / (2.0 * eps)
        dln_gs_h = (np.log(np.maximum(gs_hp, 1e-300)) - np.log(np.maximum(gs_hm, 1e-300))) / (2.0 * eps)
        w_h = np.minimum(4.0 * gs_h / (3.0 * gr_h) - 1.0, 1.0 / 3.0)
        cs2_h = np.minimum(4.0 * gs_h * (4.0 + dln_gs_h) / (3.0 * gr_h * (4.0 + dln_gr_h)) - 1.0, 1.0 / 3.0)

    # Low branch (two-sector)
    P0 = _P_low(T)
    gr_l = _grho_low_tot(T)
    w_l = P0 / gr_l
    TdP = (_P_low(T_p) - _P_low(T_m)) / (2.0 * eps)
    Tdgr = (_grho_low_tot(T_p) - _grho_low_tot(T_m)) / (2.0 * eps)
    cs2_l = (4.0 * P0 + TdP) / (4.0 * gr_l + Tdgr)

    hi = T >= _T_MATCH
    w = np.where(hi, w_h, w_l)
    cs2 = np.where(hi, cs2_h, cs2_l)
    blend = 0.5 * (1.0 + np.tanh((np.log(T) - np.log(_T_ASYMPTOTIC_RD)) / _ASYMPTOTIC_BLEND_WIDTH))
    w = blend * w + (1.0 - blend) * (1.0 / 3.0)
    cs2 = blend * cs2 + (1.0 - blend) * (1.0 / 3.0)
    return w, cs2


def _ss_gstar(T):
    T = np.asarray(T, dtype=float)
    gr_h, gs_h = _gstar_high(T)
    gn, gsn = _gstar_low_nu(T)
    gx, gsx = _gstar_low_nonnu(T)
    hi = T >= _T_MATCH
    return np.where(hi, gr_h, gx + gn), np.where(hi, gs_h, gsx + gsn)


class QCDBackground:
    """Solved SM thermal history across the QCD crossover."""

    def __init__(self, table_path=None, n_dense=20000):
        if table_path is None:
            table_path = os.path.join(os.path.dirname(__file__), "data", "lattice_gstar_table.txt")
        tab_T, tab_gr, tab_gs = np.loadtxt(table_path, unpack=True)
        self._T_min_tab, self._T_max_tab = float(tab_T[0]), float(tab_T[-1])
        l10T = np.log10(tab_T)
        self._gr_sp = CubicSpline(l10T, tab_gr, bc_type="not-a-knot")
        self._gs_sp = CubicSpline(l10T, tab_gs, bc_type="not-a-knot")
        self._dgr_sp = self._gr_sp.derivative()
        self._dgs_sp = self._gs_sp.derivative()

        # Precompute lookup tables for fast ODE RHS evaluation
        self._TAB_T = np.geomspace(1e-15, 1e15, 80000)
        self._log_T = np.log(self._TAB_T)
        gr, gs = self.gstar_gstars(self._TAB_T)
        w, cs2 = self.w_cs2_of_T(self._TAB_T)
        self._log_gr = np.log(gr)
        self._log_gs = np.log(gs)
        self._w_tab = w
        self._cs2_tab = cs2
        self._dln_gr_dlnT = np.gradient(self._log_gr, self._log_T)

        # Solve continuity equation from T_i = 1e13 GeV to eta_f = 1e4 Mpc
        T_i = 1e13
        gs0 = float(self.gstar_gstars(T0_GEV)[1])
        gs_i = float(self.gstar_gstars(T_i)[1])
        a_i = (gs0 / gs_i) ** (1.0 / 3.0) * (T0_GEV / T_i)
        H_i = self._calH(a_i, T_i)
        eta_i = 1.0 / H_i
        eta_f = 1e4
        s_i, s_f = np.log(eta_i), np.log(eta_f)
        s_dense = np.linspace(s_i, s_f, n_dense)

        def rhs(s, y):
            lnT, lnA = y
            T = np.exp(lnT)
            a = np.exp(lnA)
            eta = np.exp(s)
            w_val = float(np.interp(lnT, self._log_T, self._w_tab))
            dln_gr = float(np.interp(lnT, self._log_T, self._dln_gr_dlnT))
            gr_val = float(np.exp(np.interp(lnT, self._log_T, self._log_gr)))
            rho = (np.pi**2 / 30.0) * gr_val * T**4
            H = a * np.sqrt(rho / (3.0 * M_PL_GEV**2)) * GEV_TO_INV_MPC
            dlnT_deta = -3.0 * (1.0 + w_val) * H / (4.0 + dln_gr)
            return [eta * dlnT_deta, eta * H]

        sol = solve_ivp(rhs, (s_i, s_f), [np.log(T_i), np.log(a_i)],
                        method="DOP853", t_eval=s_dense, rtol=1e-11, atol=1e-13)
        if not sol.success:
            raise RuntimeError(f"QCD background ODE failed: {sol.message}")

        lnT_raw, lnA_raw = sol.y[0], sol.y[1]
        self.norm = float((np.exp(lnT_raw[-1]) / T0_GEV) * np.exp(lnA_raw[-1]))
        self.eta = self.norm * np.exp(s_dense)
        self.log_eta = np.log(self.eta)
        self.T = np.exp(lnT_raw)
        self.lnT = lnT_raw
        self.a = np.exp(lnA_raw) / self.norm
        self.lna = np.log(self.a)
        gr_d, gs_d = self.gstar_gstars(self.T)
        self.grho = gr_d
        self.gs = gs_d
        self.w, self.cs2 = self.w_cs2_of_T(self.T)
        rho_d = (np.pi**2 / 30.0) * gr_d * self.T**4
        self.H = self.a * np.sqrt(rho_d / (3.0 * M_PL_GEV**2)) * GEV_TO_INV_MPC  # conformal H [Mpc^-1]
        self.lnH = np.log(self.H)

        # Solve Phi(a) ODE [Franciolini, Musco, Pani & Urbano 2022, arXiv:2209.05959 Eq. 6]
        # dPhi/d(ln a) + (5 + 3 w)/2 Phi - (3/2)(1 + w) = 0, Phi(a->0) = 2/3
        def rhs_phi(lna, y):
            wv = float(np.interp(lna, self.lna, self.w))
            return [1.5 * (1.0 + wv) - 0.5 * (5.0 + 3.0 * wv) * y[0]]

        sol_phi = solve_ivp(rhs_phi, (self.lna[0], self.lna[-1]), [2.0 / 3.0],
                            method="DOP853", t_eval=self.lna, rtol=1e-10, atol=1e-12)
        if not sol_phi.success:
            raise RuntimeError(f"Phi(a) ODE failed: {sol_phi.message}")
        self.Phi = sol_phi.y[0]

        # Exact horizon mass at k = aH = calH [M_sun]
        # M_H = (4 pi / 3) rho / H_phys^3, H_phys = calH / (a * GEV_TO_INV_MPC) [GeV]
        H_phys_GeV = self.H / (self.a * GEV_TO_INV_MPC)
        self.M_H_exact = (4.0 * np.pi / 3.0) * rho_d / (H_phys_GeV**3 * M_SUN_GEV)
        self.lnM_H_exact = np.log(self.M_H_exact)
        # Note: as eta increases, H decreases monotonically, M_H increases monotonically
        # Sort for interp by k = H (decreasing with eta)
        self._lnH_inc = self.lnH[::-1]
        self._lnT_by_k = self.lnT[::-1]
        self._lnMH_by_k = self.lnM_H_exact[::-1]
        self._w_by_k = self.w[::-1]
        self._cs2_by_k = self.cs2[::-1]
        self._Phi_by_k = self.Phi[::-1]
        self._gr_by_k = self.grho[::-1]
        self._gs_by_k = self.gs[::-1]

    def _weight(self, T):
        lnT = np.log(T)
        w_lo = 0.5 * (1.0 + np.tanh((lnT - np.log(self._T_min_tab)) / _BLEND_WIDTH))
        w_hi = 0.5 * (1.0 - np.tanh((lnT - np.log(self._T_max_tab)) / _BLEND_WIDTH))
        return w_lo * w_hi

    def gstar_gstars(self, T):
        scalar = np.ndim(T) == 0
        T = np.atleast_1d(np.asarray(T, dtype=float))
        wt = self._weight(T)
        Tc = np.clip(T, self._T_min_tab, self._T_max_tab)
        l10 = np.log10(Tc)
        gr_t, gs_t = self._gr_sp(l10), self._gs_sp(l10)
        gr_s, gs_s = _ss_gstar(T)
        gr = wt * gr_t + (1.0 - wt) * gr_s
        gs = wt * gs_t + (1.0 - wt) * gs_s
        if scalar:
            return float(gr[0]), float(gs[0])
        return gr, gs

    def w_cs2_of_T(self, T):
        scalar = np.ndim(T) == 0
        T = np.atleast_1d(np.asarray(T, dtype=float))
        wt = self._weight(T)
        inside = (T > self._T_min_tab) & (T < self._T_max_tab)
        Tc = np.clip(T, self._T_min_tab, self._T_max_tab)
        l10 = np.log10(Tc)
        gr_t, gs_t = self._gr_sp(l10), self._gs_sp(l10)
        dgr_t = np.where(inside, self._dgr_sp(l10) / (Tc * np.log(10.0)), 0.0)
        dgs_t = np.where(inside, self._dgs_sp(l10) / (Tc * np.log(10.0)), 0.0)
        w_t = np.minimum(4.0 * gs_t / (3.0 * gr_t) - 1.0, 1.0 / 3.0)
        cs2_t = np.minimum(4.0 * (dgs_t * Tc + 4.0 * gs_t) / (3.0 * (dgr_t * Tc + 4.0 * gr_t)) - 1.0, 1.0 / 3.0)
        w_s, cs2_s = _ss_w_cs2(T)
        w = wt * w_t + (1.0 - wt) * w_s
        cs2 = wt * cs2_t + (1.0 - wt) * cs2_s
        if scalar:
            return float(w[0]), float(cs2[0])
        return w, cs2

    def _calH(self, a, T):
        gr = self.gstar_gstars(T)[0]
        rho = (np.pi**2 / 30.0) * gr * T**4
        return float(a * np.sqrt(rho / (3.0 * M_PL_GEV**2)) * GEV_TO_INV_MPC)

    def a_of_eta(self, eta):
        return np.exp(np.interp(np.log(eta), self.log_eta, self.lna))

    def H_of_eta(self, eta):
        return np.exp(np.interp(np.log(eta), self.log_eta, self.lnH))

    def T_of_eta(self, eta):
        return np.exp(np.interp(np.log(eta), self.log_eta, self.lnT))

    def at_horizon_k(self, k_Mpc_inv):
        """Return dict of thermal quantities when k = aH."""
        lnk = np.log(np.asarray(k_Mpc_inv, dtype=float))
        return {
            "T_GeV": np.exp(np.interp(lnk, self._lnH_inc, self._lnT_by_k)),
            "M_H_Msun": np.exp(np.interp(lnk, self._lnH_inc, self._lnMH_by_k)),
            "w": np.interp(lnk, self._lnH_inc, self._w_by_k),
            "cs2": np.interp(lnk, self._lnH_inc, self._cs2_by_k),
            "Phi": np.interp(lnk, self._lnH_inc, self._Phi_by_k),
            "g_rho": np.interp(lnk, self._lnH_inc, self._gr_by_k),
            "g_s": np.interp(lnk, self._lnH_inc, self._gs_by_k),
        }

    def at_horizon_mass(self, M_H_Msun):
        """Return dict of thermal quantities indexed by exact horizon mass M_H [M_sun]."""
        lnM = np.log(np.asarray(M_H_Msun, dtype=float))
        return {
            "k_Mpc_inv": np.exp(np.interp(lnM, self.lnM_H_exact, self.lnH)),
            "T_GeV": np.exp(np.interp(lnM, self.lnM_H_exact, self.lnT)),
            "w": np.interp(lnM, self.lnM_H_exact, self.w),
            "cs2": np.interp(lnM, self.lnM_H_exact, self.cs2),
            "Phi": np.interp(lnM, self.lnM_H_exact, self.Phi),
            "g_rho": np.interp(lnM, self.lnM_H_exact, self.grho),
            "g_s": np.interp(lnM, self.lnM_H_exact, self.gs),
        }


if __name__ == "__main__":
    bg = QCDBackground()
    print(f"QCD background norm = {bg.norm:.10f} (QCD-SIGW ref: 1.0032620737)")
    # Compare exact M_H vs 2306.17149 Eq. (15)
    for ktest in [1e5, 1e6, 1e7, 1e8, 1e9]:
        q = bg.at_horizon_k(ktest)
        mh_fivv = 4.8e-2 * (q["g_rho"] / 106.75) ** (-0.5) * q["T_GeV"] ** (-2)
        print(f"  k={ktest:.1e} Mpc^-1: T={q['T_GeV']:.4f} GeV, g*={q['g_rho']:.2f}, "
              f"w={q['w']:.4f}, cs2={q['cs2']:.4f}, Phi={q['Phi']:.4f}, "
              f"M_H={q['M_H_Msun']:.3e} (FIVV Eq15: {mh_fivv:.3e})")
    min_w = bg.w.min()
    T_minw = bg.T[np.argmin(bg.w)]
    MH_minw = bg.M_H_exact[np.argmin(bg.w)]
    min_phi = bg.Phi.min()
    MH_minphi = bg.M_H_exact[np.argmin(bg.Phi)]
    print(f"Min w = {min_w:.4f} at T = {T_minw:.4f} GeV (M_H = {MH_minw:.3f} M_sun)")
    print(f"Min Phi = {min_phi:.4f} at M_H = {MH_minphi:.3f} M_sun")
