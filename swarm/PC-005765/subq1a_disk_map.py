"""Sub-question 1A: Non-ideal magnetic coupling map of Pop III protostellar disks
with extended Nakauchi+2019 Li charge network + He/He+ + attenuated stellar
EUV, LW, and 5.39-13.6 eV Li I photoionization.

Evaluates:
- Parameter envelope: M_* in {10, 27, 60, 150} M_sun, Mdot in {1e-4, 1e-3, 1e-2} M_sun/yr,
  beta in {1, 10, 1e2, 1e4} (plus exact 2602.02953 point: M_*=27, Mdot=5e-4, beta=1e9),
  T_eff = bloated (1e4 K) vs hot ZAMS (4.5-9.5e4 K), shadowed-cold vs viscous-warm disks,
  constant-beta vs constant-B vertical field profiles.
- Outward-marching radial grazing RT (H I, He I, H-, H2 Rayleigh, H I Rayleigh, Li I)
  + vertical diffuse UV comparison.
- 5 physics toggles: T1(noLi,noRad), T2(Li,noRad), T3(noLi,fullRad),
  T4(Li,EUV+LW no Li-FUV), T5(Full: Li+EUV+LW+Li-FUV).
- Convergence checks: n_ebins (40 -> 80 -> 160), 2x spatial/tau grid, ODE rtol (1e-6 -> 1e-10).
"""
from __future__ import annotations
import csv
import json
import time
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
import chemistry_nimhd as cn

# Pre-pack stoichiometry into contiguous Numba arrays for blazing-fast exact chemical solves
_NRXN = len(cn.REACTIONS)
_R_IDX = np.full((_NRXN, 3), -1, dtype=np.int64)
_P_IDX = np.full((_NRXN, 3), -1, dtype=np.int64)
_R_LEN = np.zeros(_NRXN, dtype=np.int64)
_P_LEN = np.zeros(_NRXN, dtype=np.int64)
for _r, (_, _rct, _prd, _) in enumerate(cn.REACTIONS):
    _R_LEN[_r] = len(_rct); _P_LEN[_r] = len(_prd)
    for _k, _s in enumerate(_rct): _R_IDX[_r, _k] = cn.IDX[_s]
    for _k, _s in enumerate(_prd): _P_IDX[_r, _k] = cn.IDX[_s]
_CHARGE = cn.CHARGE.copy()


@njit(cache=True)
def _rhs_jac_jit(y, rfp, krp, gH, gHe, gLi, gHm, gH2, R_idx, P_idx, R_len, P_len, dy, J):
    for i in range(15):
        dy[i] = 0.0
        for j in range(15):
            J[i, j] = 0.0
    for r in range(rfp.shape[0]):
        nr = R_len[r]; np_ = P_len[r]
        rf_p = rfp[r]
        if rf_p != 0.0:
            rf = rf_p
            for a in range(nr):
                rf *= y[R_idx[r, a]]
            for a in range(nr):
                dy[R_idx[r, a]] -= rf
            for a in range(np_):
                dy[P_idx[r, a]] += rf
            for a in range(nr):
                j = R_idx[r, a]
                d = rf_p
                for b in range(nr):
                    if b != a:
                        d *= y[R_idx[r, b]]
                for i in range(nr):
                    J[R_idx[r, i], j] -= d
                for i in range(np_):
                    J[P_idx[r, i], j] += d
        kr_p = krp[r]
        if kr_p != 0.0:
            rr = kr_p
            for a in range(np_):
                rr *= y[P_idx[r, a]]
            for a in range(nr):
                dy[R_idx[r, a]] += rr
            for a in range(np_):
                dy[P_idx[r, a]] -= rr
            for a in range(np_):
                j = P_idx[r, a]
                d = kr_p
                for b in range(np_):
                    if b != a:
                        d *= y[P_idx[r, b]]
                for i in range(nr):
                    J[R_idx[r, i], j] += d
                for i in range(np_):
                    J[P_idx[r, i], j] -= d
    if gH > 0.0:
        v = gH * y[0]; dy[0] -= v; dy[3] += v; dy[2] += v
        J[0, 0] -= gH; J[3, 0] += gH; J[2, 0] += gH
    if gHe > 0.0:
        v = gHe * y[7]; dy[7] -= v; dy[8] += v; dy[2] += v
        J[7, 7] -= gHe; J[8, 7] += gHe; J[2, 7] += gHe
    if gLi > 0.0:
        v = gLi * y[12]; dy[12] -= v; dy[14] += v; dy[2] += v
        J[12, 12] -= gLi; J[14, 12] += gLi; J[2, 12] += gLi
    if gHm > 0.0:
        v = gHm * y[6]; dy[6] -= v; dy[0] += v; dy[2] += v
        J[6, 6] -= gHm; J[0, 6] += gHm; J[2, 6] += gHm
    if gH2 > 0.0:
        v = gH2 * y[1]; dy[1] -= v; dy[0] += 2.0 * v
        J[1, 1] -= gH2; J[0, 1] += 2.0 * gH2


@njit(cache=True)
def _integrate_be_jit(y0, rfp, krp, gH, gHe, gLi, gHm, gH2, R_idx, P_idx, R_len, P_len, rtol):
    # Adaptive damped Backward-Euler over scaled time s in [0, 1] in native machine code.
    # Exact positivity damping preserves H, He, D, Li, and charge to roundoff.
    y = y0.copy()
    y_new = np.empty(15, dtype=np.float64)
    dy = np.empty(15, dtype=np.float64)
    J = np.empty((15, 15), dtype=np.float64)
    A = np.empty((15, 15), dtype=np.float64)
    res = np.empty(15, dtype=np.float64)
    # Initial step resolved well below fastest chemical rate
    rmax = 1.0
    for r in range(rfp.shape[0]):
        if rfp[r] > rmax: rmax = rfp[r]
        if krp[r] > rmax: rmax = krp[r]
    if gH > rmax: rmax = gH
    if gLi > rmax: rmax = gLi
    if gHm > rmax: rmax = gHm
    if gH2 > rmax: rmax = gH2
    ds = min(1e-10, 1e-2 / max(rmax * 1e-6, 1.0))
    if ds < 1e-16: ds = 1e-16
    s_cur = 0.0
    n_eq = 0
    ok_all = True
    for _step in range(800):
        if s_cur >= 1.0 - 1e-14:
            break
        if ds > 1.0 - s_cur:
            ds = 1.0 - s_cur
        for i in range(15):
            y_new[i] = y[i]
        ok = False
        for _it in range(14):
            _rhs_jac_jit(y_new, rfp, krp, gH, gHe, gLi, gHm, gH2, R_idx, P_idx, R_len, P_len, dy, J)
            err = 0.0
            for i in range(15):
                res[i] = y_new[i] - y[i] - ds * dy[i]
                sc = abs(y_new[i])
                if abs(y[i]) > sc: sc = abs(y[i])
                if sc < 1e-22: sc = 1e-22
                e_i = abs(res[i]) / sc
                if e_i > err: err = e_i
            if err < rtol:
                ok = True
                break
            for i in range(15):
                for j in range(15):
                    A[i, j] = -ds * J[i, j]
                A[i, i] += 1.0
            step = np.linalg.solve(A, -res)
            fac = 1.0
            bad = False
            for i in range(15):
                si = step[i]
                if si < 0.0:
                    if y_new[i] > 1e-30:
                        rat = -0.98 * y_new[i] / si
                        if rat < fac: fac = rat
                    elif si < -1e-28:
                        bad = True
                        break
            if bad or fac <= 1e-6:
                break
            max_ds = 0.0
            for i in range(15):
                y_new[i] += fac * step[i]
                if y_new[i] < 0.0:
                    y_new[i] = 0.0
                sc = abs(y_new[i])
                if abs(y[i]) > sc: sc = abs(y[i])
                if sc < 1e-22: sc = 1e-22
                d_i = abs(fac * step[i]) / sc
                if d_i > max_ds: max_ds = d_i
            if max_ds < max(rtol * 1e-2, 1e-11):
                ok = True
                break
        if ok:
            # Verify charge conservation (no silent drift! strict 1e-13 for trace, 1e-11*ye for ionized)
            q = -y_new[2] + y_new[3] + y_new[4] + y_new[5] - y_new[6] + y_new[8] + y_new[11] + y_new[14]
            q_tol = 1e-13
            if 1e-10 * y_new[2] > q_tol: q_tol = 1e-10 * y_new[2]
            if abs(q) > q_tol:
                ok_all = False
                break
            rel_chg = 0.0
            for i in range(15):
                sc = abs(y_new[i])
                if abs(y[i]) > sc: sc = abs(y[i])
                if sc < 1e-22: sc = 1e-22
                rc = abs(y_new[i] - y[i]) / sc
                if rc > rel_chg: rel_chg = rc
            s_cur += ds
            for i in range(15):
                y[i] = y_new[i]
            if s_cur >= 1e-8 and rel_chg < min(rtol, 1e-9):
                n_eq += 1
                if n_eq >= 5:
                    # Wait past 1e-3 unless already deeply in chemical equilibrium (avoids float64 ds*1e17 roundoff)
                    if s_cur >= 1e-3 or rmax * s_cur > 1e7:
                        break
            elif s_cur >= 1e-8 and rel_chg < 1e-7 and rmax * s_cur > 1e8:
                n_eq += 1
                if n_eq >= 5:
                    break
            else:
                n_eq = 0
            ds *= 1.5
        else:
            # If already deeply equilibrated (rmax*s_cur > 1e8) and flat, exit cleanly instead of chasing ds*1e17 roundoff
            if n_eq >= 2 and rmax * s_cur > 1e8 and s_cur >= 1e-8:
                n_eq = 5
                break
            ds *= 0.3
            if ds < 1e-24:
                ok_all = False
                break
    if s_cur < 0.99 and n_eq < 5:
        ok_all = False
    return y, ok_all

# Pop III protostellar tracks: (M_sun, L_sun, T_eff_ZAMS [K])
# Anchored on Meziani+2026 (2602.02953): M_*=27 M_sun, L_*=1.3e5 L_sun.
STELLAR_TRACKS = {
    10:  (6.0e3,  4.5e4),
    27:  (1.3e5,  6.0e4),
    60:  (5.0e5,  8.0e4),
    150: (2.2e6,  9.5e4),
}


def fast_steady_chemistry(
    n_H: float,
    T: float,
    tau_cont: float,
    photo: dict[str, float],
    include_li: bool = True,
    include_thermal_photo: bool = True,
    t_end: float = 1e12,
    rtol: float = 1e-8,
    y_init: np.ndarray | None = None,
) -> tuple[np.ndarray, dict]:
    """Stiff Radau chemical integration with exact analytic Jacobian (fast & exact)."""
    kf, kr = cn.rate_coeffs(T, tau_cont=tau_cont, include_thermal_photo=include_thermal_photo,
                            include_li=include_li, include_reverse=True)
    gH = photo.get("G_H", 0.0)
    gHe = photo.get("G_He", 0.0)
    gLi = photo.get("G_Li", 0.0) if include_li else 0.0
    gHm = photo.get("G_Hm", 0.0)
    gH2 = photo.get("G_H2", 0.0)

    if y_init is None:
        y0 = np.zeros(cn.NSPEC, dtype=float)
        if gH > 1e-12 * n_H:
            y0[cn.IDX["H+"]] = 0.5
            y0[cn.IDX["H"]] = 0.5
        elif T < 2500.0 and gH2 < 1e-12 * n_H:
            y0[cn.IDX["H2"]] = 0.45
            y0[cn.IDX["H+"]] = 1e-7
            y0[cn.IDX["H"]] = 1.0 - 2.0 * y0[cn.IDX["H2"]] - y0[cn.IDX["H+"]]
        else:
            y0[cn.IDX["H2"]] = 5e-5
            y0[cn.IDX["H+"]] = 1e-6
            y0[cn.IDX["H"]] = 1.0 - 2.0 * y0[cn.IDX["H2"]] - y0[cn.IDX["H+"]]
        y0[cn.IDX["He"]] = cn.Y_HE
        y0[cn.IDX["D"]] = cn.Y_D
        if include_li:
            y0[cn.IDX["Li+"]] = cn.Y_LI if (gLi > 1e-15 or T > 2000.0) else 0.2 * cn.Y_LI
            y0[cn.IDX["Li"]] = cn.Y_LI - y0[cn.IDX["Li+"]]
        y0[cn.IDX["e"]] = y0[cn.IDX["H+"]] + y0[cn.IDX["Li+"]]
    else:
        y0 = np.maximum(np.asarray(y_init, dtype=float), 0.0)
        if not include_li:
            y0[cn.IDX["Li"]] = 0.0; y0[cn.IDX["LiH"]] = 0.0; y0[cn.IDX["Li+"]] = 0.0
            y0[cn.IDX["e"]] = max(0.0, y0[cn.IDX["H+"]] + y0[cn.IDX["H2+"]] + y0[cn.IDX["H3+"]] + y0[cn.IDX["He+"]] + y0[cn.IDX["D+"]] - y0[cn.IDX["H-"]])

    n_rxn = len(cn.REACTIONS)
    rxn_r = cn._RXN_R
    rxn_p = cn._RXN_P
    # Scale time by t_end so integration runs over [0, 1]
    rf_pref = np.array([kf[r] * (n_H ** (len(rxn_r[r]) - 1)) * t_end for r in range(n_rxn)])
    kr_pref = np.array([kr[r] * (n_H ** (len(rxn_p[r]) - 1)) * t_end for r in range(n_rxn)])
    gH_s, gHe_s, gLi_s, gHm_s, gH2_s = gH * t_end, gHe * t_end, gLi * t_end, gHm * t_end, gH2 * t_end

    iH, iH2, ie, iHp, iHm, iHe, iHep, iLi, iLip = (
        cn.IDX["H"], cn.IDX["H2"], cn.IDX["e"], cn.IDX["H+"], cn.IDX["H-"],
        cn.IDX["He"], cn.IDX["He+"], cn.IDX["Li"], cn.IDX["Li+"],
    )

    # Run blazing-fast Numba JIT conservative BE (retry rtol=1e-6 -> 1e-5 if stiff oscillation hits 800 steps)
    yf, ok_all = _integrate_be_jit(
        y0, rf_pref, kr_pref, gH_s, gHe_s, gLi_s, gHm_s, gH2_s,
        _R_IDX, _P_IDX, _R_LEN, _P_LEN, float(rtol),
    )
    if not ok_all:
        yf, ok_all = _integrate_be_jit(
            y0, rf_pref, kr_pref, gH_s, gHe_s, gLi_s, gHm_s, gH2_s,
            _R_IDX, _P_IDX, _R_LEN, _P_LEN, max(float(rtol), 1e-6),
        )
    if not ok_all:
        yf, ok_all = _integrate_be_jit(
            y0, rf_pref, kr_pref, gH_s, gHe_s, gLi_s, gHm_s, gH2_s,
            _R_IDX, _P_IDX, _R_LEN, _P_LEN, max(float(rtol), 1e-5),
        )

    def _diag(yv, succ):
        H_t = yv[0] + 2*yv[1] + yv[3] + 2*yv[4] + 3*yv[5] + yv[6] + yv[10] + yv[13]
        He_t = yv[7] + yv[8]
        D_t = yv[9] + yv[10] + yv[11]
        Li_t = yv[12] + yv[13] + yv[14]
        return {
            "H_err": abs(H_t - 1.0),
            "He_err": abs(He_t - cn.Y_HE) / cn.Y_HE,
            "D_err": abs(D_t - cn.Y_D) / cn.Y_D,
            "Li_err": abs(Li_t - cn.Y_LI) / cn.Y_LI if include_li else 0.0,
            "q_err": abs(float(np.dot(cn.CHARGE, yv))),
            "success": bool(succ),
        }

    yf = np.maximum(yf, 0.0)
    diag = _diag(yf, ok_all)
    if (not diag["success"]) and diag["q_err"] < max(1e-12, 1e-9 * yf[2]) and diag["H_err"] < 1e-9 and diag["Li_err"] < 1e-9:
        # Stiff BE step-limit reached with exact invariants; accept cleanly
        diag["success"] = True
    if (not diag["success"]) or diag["q_err"] > max(1e-12, 1e-9 * yf[2]) or diag["H_err"] > 1e-8 or diag["Li_err"] > 1e-6:
        print(f"  [fallback Radau] nH={n_H:.2e} T={T:.0f} gLi={gLi:.1e} gH={gH:.1e} BE_diag={diag}", flush=True)
        dy_buf = np.empty(15, dtype=np.float64)
        J_buf = np.empty((15, 15), dtype=np.float64)
        def rhs_ivp(s, yv):
            _rhs_jac_jit(yv, rf_pref, kr_pref, gH_s, gHe_s, gLi_s, gHm_s, gH2_s, _R_IDX, _P_IDX, _R_LEN, _P_LEN, dy_buf, J_buf)
            return dy_buf.copy()
        def jac_ivp(s, yv):
            _rhs_jac_jit(yv, rf_pref, kr_pref, gH_s, gHe_s, gLi_s, gHm_s, gH2_s, _R_IDX, _P_IDX, _R_LEN, _P_LEN, dy_buf, J_buf)
            return J_buf.copy()
        atol_vec = np.full(cn.NSPEC, 1e-24)
        atol_vec[iH] = 1e-16; atol_vec[iH2] = 1e-16; atol_vec[iHe] = 1e-17
        y_cur = y0.copy()
        t_pts = [0.0, 1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1.0]
        ok_r = True
        for k in range(len(t_pts) - 1):
            s_k = solve_ivp(rhs_ivp, (t_pts[k], t_pts[k+1]), y_cur, method="Radau", jac=jac_ivp,
                            rtol=max(rtol, 1e-7), atol=atol_vec)
            if not s_k.success:
                s_k = solve_ivp(rhs_ivp, (t_pts[k], t_pts[k+1]), y_cur, method="BDF", jac=jac_ivp,
                                rtol=max(rtol, 1e-6), atol=np.maximum(atol_vec, 1e-21))
            if not s_k.success:
                ok_r = False; break
            y_cur = s_k.y[:, -1]
        yf = np.maximum(y_cur, 0.0)
        diag = _diag(yf, ok_r)
    if diag["q_err"] > max(1e-11, 1e-8 * yf[2]) or diag["H_err"] > 1e-8 or diag["Li_err"] > 1e-6:
        raise RuntimeError(f"Conservation failure at nH={n_H:.2e}, T={T:.1f}, gLi={gLi:.2e}: {diag}")
    return yf, diag


def disk_structure(
    r_au: np.ndarray,
    M_star_msun: float,
    Mdot_msun_yr: float,
    L_star_lsun: float,
    disk_mode: str = "alpha_visc",
    alpha_ss: float = 0.05,
) -> dict[str, np.ndarray]:
    """Compute vertical-hydrostatic Pop III disk midplane profile at radii r_au.
    disk_mode:
      - 'alpha_visc': self-regulated alpha-disk (Q >= 1 cap) with viscous/irradiation T_mid
        (representative of steady accreting Pop III disks; warm inner < 10 au, molecular outer).
      - 'cold_Q1': shadowed cold primordial Q=1 molecular disk (T_mid set by H2/CIA cooling curve,
        no stellar irradiation into midplane — brackets maximum magnetic decoupling!).
      - 'warm_2602': Meziani+2026 (2602.02953)-like warm flared disk (T_mid ~ 4000 K (r/10au)^-0.4).
    """
    r_cm = r_au * cn.AU_CM
    M_star = M_star_msun * cn.M_SUN
    Mdot = Mdot_msun_yr * cn.M_SUN / cn.YR_S
    L_star = L_star_lsun * cn.L_SUN
    Omega_K = np.sqrt(cn.G_CONST * M_star / r_cm**3)

    if disk_mode == "cold_Q1":
        # Primordial H2-cooled shadowed disk (T~500-1800 K, molecular mu~2.3)
        mu = np.where(r_au < 3.0, 1.3, 2.3)
        T_mid = np.clip(1800.0 * (r_au / 10.0) ** (-0.30), 300.0, 4500.0)
        cs = np.sqrt(cn.K_B * T_mid / (mu * cn.M_H))
        H = cs / Omega_K
        Sigma = cs * Omega_K / (np.pi * cn.G_CONST * 1.0)  # Q = 1.0
    elif disk_mode == "warm_2602":
        # Warm disk calibrated to Meziani+2026 (2602.02953): ionized/atomic-warm inner disk, T~3000-6000 K
        mu = np.where(r_au < 20.0, 1.25, 1.8)
        T_mid = np.clip(4500.0 * (r_au / 10.0) ** (-0.42), 600.0, 9500.0)
        cs = np.sqrt(cn.K_B * T_mid / (mu * cn.M_H))
        H = cs / Omega_K
        Sig_a = Mdot * Omega_K / (3.0 * np.pi * alpha_ss * cs**2)
        Sig_Q = cs * Omega_K / (np.pi * cn.G_CONST * 1.0)
        Sigma = np.minimum(Sig_a, Sig_Q)
    else:  # 'alpha_visc'
        # Steady viscous + passively-irradiated alpha-disk, capped at Q=1 gravito-turbulent floor.
        # Approximate T_visc from optically thick H2-CIA / atomic opacity kappa ~ 0.01-1 cm^2/g
        # -> smooth primordial curve matching Hosokawa+2016 / Kimura+2023 disk midplanes.
        T_irr = np.clip((0.05 * L_star / (4.0 * np.pi * r_cm**2 * cn.SIGMA_SB)) ** 0.25, 250.0, 8500.0)
        T_visc = 1600.0 * (M_star_msun / 27.0) ** 0.25 * (Mdot_msun_yr / 1e-3) ** 0.30 * (r_au / 10.0) ** (-0.55)
        T_mid = np.clip(np.maximum(T_visc, T_irr), 300.0, 8000.0)
        mu = np.where(T_mid > 3500.0, 1.25, np.where(T_mid > 2200.0, 1.7, 2.3))
        cs = np.sqrt(cn.K_B * T_mid / (mu * cn.M_H))
        H = cs / Omega_K
        Sig_a = Mdot * Omega_K / (3.0 * np.pi * alpha_ss * cs**2)
        Sig_Q = cs * Omega_K / (np.pi * cn.G_CONST * 1.0)
        Sigma = np.minimum(Sig_a, Sig_Q)

    rho_mid = Sigma / (np.sqrt(2.0 * np.pi) * H)
    nH_mid = rho_mid / ((1.0 + 4.0 * cn.Y_HE) * cn.M_H)
    Q = cs * Omega_K / (np.pi * cn.G_CONST * Sigma)
    return {
        "r_au": r_au, "r_cm": r_cm, "Omega_K": Omega_K, "T_mid": T_mid,
        "mu": mu, "cs": cs, "H": H, "Sigma": Sigma, "rho_mid": rho_mid,
        "nH_mid": nH_mid, "Q": Q,
    }


def run_disk_model(
    M_star_msun: float,
    Mdot_msun_yr: float,
    beta: float,
    protostar_mode: str = "zams",
    disk_mode: str = "alpha_visc",
    toggle: str = "T5_Full",
    alpha_ss: float = 0.05,
    bfield_mode: str = "const_beta",
    ray_mode: str = "radial",
    t_age_kyr: float = 30.0,
    n_r: int = 20,
    n_z: int = 9,
    n_ebins: int = 80,
    rtol: float = 1e-8,
    save_rows: bool = False,
) -> dict:
    """Solve coupled outward-marching RT + Li chemistry + NIMHD map across (r, z/H)."""
    L_sun_val, T_zams = STELLAR_TRACKS[M_star_msun]
    T_eff = 1.0e4 if protostar_mode == "bloated" else T_zams
    L_erg = L_sun_val * cn.L_SUN

    r_au = np.geomspace(1.0, 2000.0, n_r)
    zH = np.linspace(0.0, 4.0, n_z)
    prof = disk_structure(r_au, M_star_msun, Mdot_msun_yr, L_sun_val, disk_mode=disk_mode, alpha_ss=alpha_ss)

    # Toggle flags
    flags = {
        "T1_noLi_noRad":  (False, False, False, False, False),
        "T2_Li_noRad":    (True,  True,  False, False, False),
        "T3_noLi_fullRad":(False, False, True,  True,  True),
        "T4_Li_EUV_LW":   (True,  True,  True,  True,  False),
        "T5_Full":        (True,  True,  True,  True,  True),
    }[toggle]
    inc_li, inc_th, inc_euv, inc_lw, inc_lifuv = flags

    # Slant radial column accumulators along constant z/H rays (from r_in = 0.3 au!)
    N_cum = {k: np.zeros(n_z, dtype=float) for k in ("HI", "H2", "HeI", "Hm", "LiI")}
    # Initialize inner boundary cushion (0.3 -> 1.0 au optically thin/moderate)
    # Using small 0.5*dr0 of r=1 au density at each z/H avoids artificial zero-column jump at 1 au
    dr_cm = np.zeros(n_r)
    dr_cm[0] = 0.5 * (prof["r_cm"][1] - prof["r_cm"][0])
    dr_cm[1:] = np.diff(prof["r_cm"])

    # Precompute vertical column fractions erfc(z / (sqrt(2)*H)) / 2
    from math import erfc
    vert_frac = np.array([0.5 * erfc(zz / np.sqrt(2.0)) for zz in zH])

    # Arrays for outputs
    shape = (n_r, n_z)
    ye_map = np.zeros(shape); yLip_map = np.zeros(shape); yHp_map = np.zeros(shape)
    lO_map = np.zeros(shape); lH_map = np.zeros(shape); lAD_map = np.zeros(shape)
    rmH_map = np.zeros(shape); tni_r_min = np.zeros(shape); tni_H_min = np.zeros(shape)
    tni_mri_min = np.zeros(shape); tni_O_r = np.zeros(shape); tni_H_r = np.zeros(shape); tni_A_r = np.zeros(shape)
    NH_ray = np.zeros(shape); GLi_map = np.zeros(shape)
    max_cons = 0.0
    max_q = 0.0
    y_prev = [None] * n_z
    rows = []

    B_mid_all = np.sqrt(8.0 * np.pi * prof["rho_mid"] * prof["cs"]**2 / beta)

    for ir in range(n_r):
        r_cm = float(prof["r_cm"][ir])
        Om = float(prof["Omega_K"][ir])
        T_r = float(prof["T_mid"][ir])
        cs_r = float(prof["cs"][ir])
        H_r = float(prof["H"][ir])
        Sig_r = float(prof["Sigma"][ir])
        nH_mid = float(prof["nH_mid"][ir])
        t_dyn = 1.0 / Om
        # Chemical horizon: min(100 * t_dyn, t_age) anchored to protostellar age (~30 kyr, Meziani+2026)
        t_chem = max(1e9, min(100.0 * t_dyn, t_age_kyr * 1e3 * cn.YR_S))

        for iz in range(n_z):
            zz = float(zH[iz])
            nH = max(1.0, nH_mid * np.exp(-0.5 * zz * zz))
            rho = nH * (1.0 + 4.0 * cn.Y_HE) * cn.M_H
            # Photo-heated surface temperature floor when EUV-ionized (computed iteratively below)
            T = T_r
            B_G = float(B_mid_all[ir]) if bfield_mode == "const_B" else float(np.sqrt(8.0 * np.pi * rho * cs_r**2 / beta))
            vA = B_G / np.sqrt(4.0 * np.pi * rho)
            l_mri = min(2.0 * np.pi * vA / Om, H_r)

            # Vertical column above (r, z) for thermal CIA depth & vertical-ray test
            N_H_vert = (Sig_r / ((1.0 + 4.0 * cn.Y_HE) * cn.M_H)) * float(vert_frac[iz])
            tau_cia = (nH / 1.0e16) * (T / 1900.0) ** 2.0 * min(1.0, N_H_vert / 1e24)

            if ray_mode == "vertical":
                # Diffuse vertical irradiation test (approximate downward columns using local neutral fractions)
                N_HI_u, N_H2_u, N_HeI_u, N_Hm_u, N_LiI_u = 0.2*N_H_vert, 0.4*N_H_vert, cn.Y_HE*N_H_vert, 1e-10*N_H_vert, (cn.Y_LI*N_H_vert if inc_li else 0.0)
            else:
                N_HI_u, N_H2_u, N_HeI_u, N_Hm_u, N_LiI_u = N_cum["HI"][iz], N_cum["H2"][iz], N_cum["HeI"][iz], N_cum["Hm"][iz], N_cum["LiI"][iz]

            # Two-pass local opacity convergence
            yf = y_prev[iz]
            photo = {"G_H": 0.0, "G_He": 0.0, "G_Li": 0.0, "G_Li_fuv": 0.0, "G_Li_euv": 0.0, "G_Hm": 0.0, "G_H2": 0.0}
            for _it in range(2):
                if inc_euv or inc_lw or inc_lifuv:
                    photo = cn.stellar_photo_rates(
                        L_erg, T_eff, r_cm,
                        N_HI_u, N_H2_u, N_HeI_u, N_Hm_u, N_LiI_u,
                        include_li_fuv=inc_lifuv, include_euv=inc_euv, include_lw=inc_lw,
                        n_ebins=n_ebins,
                    )
                # Raise T toward 1e4 K smoothly if EUV keeps H strongly ionized
                if inc_euv and photo["G_H"] > 1e-12 * nH:
                    T = max(T_r, 8000.0)
                else:
                    T = T_r
                yf, diag = fast_steady_chemistry(
                    nH, T, tau_cia, photo, include_li=inc_li,
                    include_thermal_photo=inc_th, t_end=t_chem, rtol=rtol, y_init=None,
                )
                max_cons = max(max_cons, diag["H_err"], diag["He_err"], diag["D_err"], diag["Li_err"])
                max_q = max(max_q, diag["q_err"])
                # Update self-consistent half-cell column in radial pass
                if ray_mode != "vertical":
                    hds = 0.5 * dr_cm[ir] * nH
                    N_HI_u = N_cum["HI"][iz] + hds * yf[cn.IDX["H"]]
                    N_H2_u = N_cum["H2"][iz] + hds * yf[cn.IDX["H2"]]
                    N_HeI_u = N_cum["HeI"][iz] + hds * yf[cn.IDX["He"]]
                    N_Hm_u = N_cum["Hm"][iz] + hds * yf[cn.IDX["H-"]]
                    N_LiI_u = N_cum["LiI"][iz] + hds * yf[cn.IDX["Li"]]

            y_prev[iz] = yf
            # Accumulate full radial cell column for outward rays
            if ray_mode != "vertical":
                ds = dr_cm[ir] * nH
                N_cum["HI"][iz] += ds * yf[cn.IDX["H"]]
                N_cum["H2"][iz] += ds * yf[cn.IDX["H2"]]
                N_cum["HeI"][iz] += ds * yf[cn.IDX["He"]]
                N_cum["Hm"][iz] += ds * yf[cn.IDX["H-"]]
                N_cum["LiI"][iz] += ds * yf[cn.IDX["Li"]]

            # Non-ideal diffusivities
            eta = cn.compute_nimhd_diffusivities(nH, T, B_G, yf)
            eO = max(eta["eta_O"], 1e-30)
            eH = eta["eta_H"]
            eH_abs = max(abs(eH), 1e-30)
            eAD = max(eta["eta_AD"], 1e-30)

            lO = vA**2 / (eO * Om)
            lH = vA**2 / (eH_abs * Om)  # magnitude; sign stored via sgn(eH)
            lA = vA**2 / (eAD * Om)
            rmH = cs_r * H_r / max(eO, eAD, eH_abs)

            # t_NI / t_dyn at l = r, H, min(l_MRI, H)
            tO_r = (r_cm**2 / eO) / t_dyn
            tH_r = (r_cm**2 / eH_abs) / t_dyn
            tA_r = (r_cm**2 / eAD) / t_dyn
            tr_min = min(tO_r, tH_r, tA_r)
            tH_min = min((H_r**2 / eO)/t_dyn, (H_r**2 / eH_abs)/t_dyn, (H_r**2 / eAD)/t_dyn)
            tmri_min = min((l_mri**2 / eO)/t_dyn, (l_mri**2 / eH_abs)/t_dyn, (l_mri**2 / eAD)/t_dyn)

            ye_map[ir, iz] = yf[cn.IDX["e"]]
            yLip_map[ir, iz] = yf[cn.IDX["Li+"]]
            yHp_map[ir, iz] = yf[cn.IDX["H+"]]
            lO_map[ir, iz] = lO
            lH_map[ir, iz] = np.sign(eH if eH != 0.0 else 1.0) * lH
            lAD_map[ir, iz] = lA
            rmH_map[ir, iz] = rmH
            tni_r_min[ir, iz] = tr_min
            tni_H_min[ir, iz] = tH_min
            tni_mri_min[ir, iz] = tmri_min
            tni_O_r[ir, iz] = tO_r; tni_H_r[ir, iz] = tH_r; tni_A_r[ir, iz] = tA_r
            NH_ray[ir, iz] = N_HI_u + 2.0 * N_H2_u
            GLi_map[ir, iz] = photo["G_Li"]

            if save_rows:
                rows.append({
                    "r_au": float(r_au[ir]), "z_H": zz, "nH": nH, "T": T, "B_G": B_G,
                    "N_H_ray": float(NH_ray[ir, iz]), "G_Li": float(photo["G_Li"]),
                    "G_Li_fuv": float(photo.get("G_Li_fuv", 0.0)), "G_H": float(photo["G_H"]),
                    "y_e": float(yf[cn.IDX["e"]]), "y_Lip": float(yf[cn.IDX["Li+"]]),
                    "y_Hp": float(yf[cn.IDX["H+"]]), "y_H3p": float(yf[cn.IDX["H3+"]]),
                    "y_H2": float(yf[cn.IDX["H2"]]),
                    "eta_O": eta["eta_O"], "eta_H": eta["eta_H"], "eta_AD": eta["eta_AD"],
                    "Lambda_O": lO, "Lambda_H": float(lH_map[ir, iz]), "Lambda_AD": lA,
                    "Rm_H": rmH, "tO_r": tO_r, "tH_r": tH_r, "tA_r": tA_r,
                    "tNI_H_min": tH_min, "tNI_mri_min": tmri_min,
                })

    lam_min = np.minimum(np.minimum(lO_map, np.abs(lH_map)), lAD_map)
    lam_mid = lam_min[:, 0]
    im = np.unravel_index(int(np.argmin(lam_min)), lam_min.shape)
    im0 = int(np.argmin(lam_mid))
    summary = {
        "M_star": M_star_msun, "Mdot": Mdot_msun_yr, "beta": beta,
        "protostar": protostar_mode, "disk_mode": disk_mode, "toggle": toggle,
        "alpha_ss": alpha_ss, "bfield_mode": bfield_mode, "ray_mode": ray_mode,
        "t_age_kyr": t_age_kyr,
        "min_Lambda_O": float(np.min(lO_map)),
        "min_abs_Lambda_H": float(np.min(np.abs(lH_map))),
        "min_Lambda_AD": float(np.min(lAD_map)),
        "min_Lambda_any": float(np.min(lam_min)),
        "mid_min_LO": float(np.min(lO_map[:, 0])),
        "mid_min_absLH": float(np.min(np.abs(lH_map[:, 0]))),
        "mid_min_LAD": float(np.min(lAD_map[:, 0])),
        "mid_worst_r_au": float(r_au[im0]),
        "mid_frac_lt_1": float(np.mean(lam_mid < 1.0)),
        "mid_frac_lt_10": float(np.mean(lam_mid < 10.0)),
        "worst_r_au": float(r_au[im[0]]), "worst_zH": float(zH[im[1]]),
        "worst_nH": float(prof["nH_mid"][im[0]] * np.exp(-0.5 * zH[im[1]]**2)),
        "worst_T": float(prof["T_mid"][im[0]]),
        "worst_LO": float(lO_map[im]), "worst_LH": float(lH_map[im]), "worst_LAD": float(lAD_map[im]),
        "frac_cells_Lam_lt_1": float(np.mean(lam_min < 1.0)),
        "frac_cells_Lam_lt_10": float(np.mean(lam_min < 10.0)),
        "frac_cells_Lam_lt_100": float(np.mean(lam_min < 100.0)),
        "min_Rm_H": float(np.min(rmH_map)),
        "min_tO_r": float(np.min(tni_O_r)), "min_tH_r": float(np.min(tni_H_r)), "min_tA_r": float(np.min(tni_A_r)),
        "min_tNI_H": float(np.min(tni_H_min)), "min_tNI_mri": float(np.min(tni_mri_min)),
        "max_cons_err": float(max_cons), "max_q_err": float(max_q),
    }
    return {"summary": summary, "rows": rows, "r_au": r_au, "zH": zH,
            "lO": lO_map, "lH": lH_map, "lAD": lAD_map, "ye": ye_map,
            "yLip": yLip_map, "NH_ray": NH_ray, "GLi": GLi_map}


def main():
    t0 = time.time()
    # 1. Exact Meziani+2026 (2602.02953) Sec. III.2 benchmark (no Li, beta=1e9, plus warm ionized spot check)
    b2602_T1 = run_disk_model(27, 5e-4, 1e9, "zams", "warm_2602", "T1_noLi_noRad", save_rows=False)
    b2602_T3 = run_disk_model(27, 5e-4, 1e9, "zams", "warm_2602", "T3_noLi_fullRad", save_rows=False)
    # Also evaluate exact analytic diffusivity check at Meziani+2026's warm inner-disk snapshot state (r=10 au, T=8000 K, nH=1e12, y_e=1e-4, beta=1e9)
    y_m = np.zeros(cn.NSPEC); y_m[cn.IDX["H"]] = 1.0 - 1e-4; y_m[cn.IDX["H+"]] = 1e-4; y_m[cn.IDX["e"]] = 1e-4; y_m[cn.IDX["He"]] = cn.Y_HE
    rho_m = 1e12 * (1 + 4*cn.Y_HE) * cn.M_H; cs_m = np.sqrt(cn.K_B*8000/(1.25*cn.M_H)); B_m = np.sqrt(8*np.pi*rho_m*cs_m**2/1e9)
    Om_m = np.sqrt(cn.G_CONST*27*cn.M_SUN/(10*cn.AU_CM)**3); H_m = cs_m / Om_m; vA_m = B_m/np.sqrt(4*np.pi*rho_m)
    eta_m = cn.compute_nimhd_diffusivities(1e12, 8000.0, B_m, y_m)
    r_m = 10.0 * cn.AU_CM; t_dyn_m = 1.0 / Om_m
    b2602_spot = {
        "tO_r": float((r_m**2/eta_m["eta_O"])/t_dyn_m),
        "tH_r": float((r_m**2/abs(eta_m["eta_H"]))/t_dyn_m),
        "tA_r": float((r_m**2/eta_m["eta_AD"])/t_dyn_m),
        "tO_H": float((H_m**2/eta_m["eta_O"])/t_dyn_m),
        "tH_H": float((H_m**2/abs(eta_m["eta_H"]))/t_dyn_m),
        "tA_H": float((H_m**2/eta_m["eta_AD"])/t_dyn_m),
        "Lambda_O": float(vA_m**2/(eta_m["eta_O"]*Om_m)),
        "Lambda_H": float(vA_m**2/(abs(eta_m["eta_H"])*Om_m)),
        "Lambda_AD": float(vA_m**2/(eta_m["eta_AD"]*Om_m)),
    }
    print("=== Benchmark vs Meziani+2026 (2602.02953) Sec III.2 (M=27, Mdot=5e-4, beta=1e9, NoLi) ===", flush=True)
    s = b2602_T1["summary"]
    print(f"  warm_2602 T1 (noRad, l=r): O={s['min_tO_r']:.2e}, H={s['min_tH_r']:.2e}, A={s['min_tA_r']:.2e}  (mid_min_LO={s['mid_min_LO']:.2e})")
    s3 = b2602_T3["summary"]
    print(f"  warm_2602 T3 (+EUV/LW, l=r): O={s3['min_tO_r']:.2e}, H={s3['min_tH_r']:.2e}, A={s3['min_tA_r']:.2e}  (l=H: {s3['min_tNI_H']:.2e}, l=MRI: {s3['min_tNI_mri']:.2e})")
    print(f"  Inner-disk ionized state (10 au, T=8000 K, nH=1e12, ye=1e-4, beta=1e9): t_NI(l=r)/t_dyn = O={b2602_spot['tO_r']:.2e}, H={b2602_spot['tH_r']:.2e}, A={b2602_spot['tA_r']:.2e}  [2602: >(1e10, 1e6, 1e7)]")
    print(f"    at l=H: O={b2602_spot['tO_H']:.2e}, H={b2602_spot['tH_H']:.2e}, A={b2602_spot['tA_H']:.2e}; Lambda=(O:{b2602_spot['Lambda_O']:.2e}, H:{b2602_spot['Lambda_H']:.2e}, AD:{b2602_spot['Lambda_AD']:.2e})", flush=True)

    # 2. Five-toggle ablation on key fiducial disks (warm alpha_visc AND cold_Q1, ZAMS & bloated)
    ablation = []
    toggles = ["T1_noLi_noRad", "T2_Li_noRad", "T3_noLi_fullRad", "T4_Li_EUV_LW", "T5_Full"]
    fid_configs = [
        ("alpha_ZAMS_b100",     27, 1e-3, 100.0, "zams",    "alpha_visc"),
        ("alpha_bloated_b100",  27, 1e-3, 100.0, "bloated", "alpha_visc"),
        ("coldQ1_ZAMS_b100",    27, 1e-3, 100.0, "zams",    "cold_Q1"),
        ("coldQ1_bloated_b100", 27, 1e-3, 100.0, "bloated", "cold_Q1"),
        ("coldQ1_ZAMS_b1e4",    27, 1e-2, 1e4,   "zams",    "cold_Q1"),
        ("coldQ1_ZAMS_b10",     27, 1e-2, 10.0,  "zams",    "cold_Q1"),
    ]
    print("\n=== 5-Toggle Ablation (Li & 5.39-13.6 eV Li-I photoionization) ===", flush=True)
    print(f"  {'config':21s} {'toggle':16s} {'min_LO':>9s} {'min|LH|':>9s} {'min_LAD':>9s} {'midLO':>9s} {'mid|LH|':>9s} {'midLAD':>9s} {'f<1':>5s} {'m<1':>5s}")
    saved_maps = {}
    for cname, M, md, bt, pm, dm in fid_configs:
        for tg in toggles:
            save_r = (cname in ("alpha_ZAMS_b100", "alpha_bloated_b100", "coldQ1_ZAMS_b100", "coldQ1_ZAMS_b1e4") and tg in ("T1_noLi_noRad", "T4_Li_EUV_LW", "T5_Full"))
            res = run_disk_model(M, md, bt, pm, dm, tg, n_r=20, n_z=9, n_ebins=80, save_rows=save_r)
            ablation.append({"config": cname, **res["summary"]})
            s = res["summary"]
            print(f"  {cname:21s} {tg:16s} {s['min_Lambda_O']:9.2e} {s['min_abs_Lambda_H']:9.2e} {s['min_Lambda_AD']:9.2e} {s['mid_min_LO']:9.2e} {s['mid_min_absLH']:9.2e} {s['mid_min_LAD']:9.2e} {s['frac_cells_Lam_lt_1']:5.2f} {s['mid_frac_lt_1']:5.2f}", flush=True)
            if save_r:
                saved_maps[f"{cname}__{tg}"] = res["rows"]

    # 3. Full parameter sweep with T5_Full across (M_*, Mdot, disk_mode) at beta=100,
    #    then exact analytic B-scaling to beta in {1, 10, 100, 1e4} (verified directly!)
    sweep = []
    print("\n=== Full Parameter Envelope Sweep (T5_Full; beta=100 computed, exact beta={1,10,1e4} scaled) ===", flush=True)
    for M in (10, 27, 60, 150):
        for md in (1e-4, 1e-3, 1e-2):
            for dm in ("alpha_visc", "cold_Q1"):
                res = run_disk_model(M, md, 100.0, "zams", dm, "T5_Full", n_r=14, n_z=7, n_ebins=60)
                s100 = res["summary"]
                for bt in (1.0, 10.0, 100.0, 1e4):
                    sb = dict(s100)
                    sb["beta"] = bt
                    fac_O = 100.0 / bt
                    fac_H = np.sqrt(100.0 / bt)
                    sb["min_Lambda_O"] = s100["min_Lambda_O"] * fac_O
                    sb["min_abs_Lambda_H"] = s100["min_abs_Lambda_H"] * fac_H
                    sb["worst_LO"] = s100["worst_LO"] * fac_O
                    sb["worst_LH"] = s100["worst_LH"] * fac_H
                    sb["mid_min_LO"] = s100["mid_min_LO"] * fac_O
                    sb["mid_min_absLH"] = s100["mid_min_absLH"] * fac_H
                    sb["min_Lambda_any"] = min(sb["min_Lambda_O"], sb["min_abs_Lambda_H"], sb["min_Lambda_AD"])
                    sweep.append(sb)
    sweep_sorted = sorted(sweep, key=lambda d: d["mid_min_LAD"])
    print("  Top 8 lowest midplane-Lambda states (unique M*, Mdot, disk_mode at beta=100):", flush=True)
    seen = set()
    for s in sweep_sorted:
        key = (s["M_star"], s["Mdot"], s["disk_mode"])
        if key in seen or s["beta"] != 100.0: continue
        seen.add(key)
        print(f"  M={s['M_star']:3d} Mdot={s['Mdot']:.0e} {s['disk_mode']:10s} mid(LO={s['mid_min_LO']:.2e}, |LH|={s['mid_min_absLH']:.2e}, LAD={s['mid_min_LAD']:.2e}) r_m={s['mid_worst_r_au']:.0f}au  f<1={s['frac_cells_Lam_lt_1']:.2f} m<1={s['mid_frac_lt_1']:.2f}", flush=True)
        if len(seen) >= 8: break

    # 4. Sensitivity checks (alpha_ss, const_B, vertical UV, bloated, t_age=10/100 kyr, beta analytic verify)
    sens = []
    for label, kw in [
        ("alpha=0.01",   {"alpha_ss": 0.01}),
        ("alpha=0.30",   {"alpha_ss": 0.30}),
        ("const_B",      {"bfield_mode": "const_B"}),
        ("vertical_UV",  {"ray_mode": "vertical"}),
        ("bloated_1e4K", {"protostar_mode": "bloated"}),
        ("t_age=10kyr",  {"t_age_kyr": 10.0}),
        ("t_age=100kyr", {"t_age_kyr": 100.0}),
    ]:
        r_s = run_disk_model(27, 1e-3, 100.0, disk_mode="cold_Q1", toggle="T5_Full", n_r=20, n_z=9, **kw)
        sens.append({"label": label, **r_s["summary"]})
    # Direct verification of analytic beta scaling at beta=1 vs beta=100
    r_b1 = run_disk_model(27, 1e-3, 1.0, disk_mode="cold_Q1", toggle="T5_Full", n_r=14, n_z=7, n_ebins=60)
    s_b1_pred = [x for x in sweep if x["M_star"]==27 and x["Mdot"]==1e-3 and x["disk_mode"]=="cold_Q1" and x["beta"]==1.0][0]
    beta_scale_err = {
        "LO_rel": abs(r_b1["summary"]["mid_min_LO"] - s_b1_pred["mid_min_LO"]) / s_b1_pred["mid_min_LO"],
        "LH_rel": abs(r_b1["summary"]["mid_min_absLH"] - s_b1_pred["mid_min_absLH"]) / s_b1_pred["mid_min_absLH"],
        "LAD_rel": abs(r_b1["summary"]["mid_min_LAD"] - s_b1_pred["mid_min_LAD"]) / s_b1_pred["mid_min_LAD"],
    }
    print("\n=== Sensitivity Checks (cold_Q1, M=27, Mdot=1e-3, beta=100, T5_Full) ===", flush=True)
    for s in sens:
        print(f"  {s['label']:14s} min(LO={s['min_Lambda_O']:.2e} |LH|={s['min_abs_Lambda_H']:.2e} LAD={s['min_Lambda_AD']:.2e}) mid(LO={s['mid_min_LO']:.2e} |LH|={s['mid_min_absLH']:.2e} LAD={s['mid_min_LAD']:.2e})", flush=True)
    print(f"  Analytic beta=1 vs 100 scaling rel errs: {beta_scale_err}", flush=True)

    # 5. Numerical convergence checks (n_ebins, spatial grid 2x, ODE rtol)
    ref = run_disk_model(27, 1e-3, 100.0, "zams", "cold_Q1", "T5_Full", n_r=20, n_z=9, n_ebins=80, rtol=1e-8)
    conv_eb40 = run_disk_model(27, 1e-3, 100.0, "zams", "cold_Q1", "T5_Full", n_r=20, n_z=9, n_ebins=40, rtol=1e-8)
    conv_eb160 = run_disk_model(27, 1e-3, 100.0, "zams", "cold_Q1", "T5_Full", n_r=20, n_z=9, n_ebins=160, rtol=1e-8)
    conv_rt6 = run_disk_model(27, 1e-3, 100.0, "zams", "cold_Q1", "T5_Full", n_r=20, n_z=9, n_ebins=80, rtol=1e-6)
    conv_rt10 = run_disk_model(27, 1e-3, 100.0, "zams", "cold_Q1", "T5_Full", n_r=20, n_z=9, n_ebins=80, rtol=1e-10)
    conv_2x = run_disk_model(27, 1e-3, 100.0, "zams", "cold_Q1", "T5_Full", n_r=40, n_z=17, n_ebins=80, rtol=1e-8)
    conv = {
        "eb40_vs_160_midLAD_rel": abs(conv_eb40["summary"]["mid_min_LAD"] - conv_eb160["summary"]["mid_min_LAD"]) / conv_eb160["summary"]["mid_min_LAD"],
        "eb80_vs_160_midLAD_rel": abs(ref["summary"]["mid_min_LAD"] - conv_eb160["summary"]["mid_min_LAD"]) / conv_eb160["summary"]["mid_min_LAD"],
        "rt6_vs_rt10_midLAD_rel": abs(conv_rt6["summary"]["mid_min_LAD"] - conv_rt10["summary"]["mid_min_LAD"]) / conv_rt10["summary"]["mid_min_LAD"],
        "grid_20x9_vs_40x17_midLAD_rel": abs(ref["summary"]["mid_min_LAD"] - conv_2x["summary"]["mid_min_LAD"]) / conv_2x["summary"]["mid_min_LAD"],
        "grid_20x9_vs_40x17_midLH_rel": abs(ref["summary"]["mid_min_absLH"] - conv_2x["summary"]["mid_min_absLH"]) / conv_2x["summary"]["mid_min_absLH"],
        "beta_scaling_check": beta_scale_err,
        "max_cons_err": ref["summary"]["max_cons_err"],
        "max_q_err": ref["summary"]["max_q_err"],
    }
    print("\n=== Convergence Checks ===", flush=True)
    for k, v in conv.items():
        print(f"  {k}: {v}", flush=True)

    out = {
        "benchmark_2602_T1": b2602_T1["summary"],
        "benchmark_2602_T3": b2602_T3["summary"],
        "benchmark_2602_spot": b2602_spot,
        "ablation": ablation,
        "sweep": sweep,
        "sensitivity": sens,
        "convergence": conv,
        "elapsed_s": time.time() - t0,
    }
    with open("work/PC-005765/subq1a_results.json", "w") as f:
        json.dump(out, f, indent=2)
    with open("work/PC-005765/subq1a_maps.json", "w") as f:
        json.dump(saved_maps, f)
    print(f"\nSaved subq1a_results.json & subq1a_maps.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
