"""Wave-optics vs geometric-optics validity check for isolated & embedded Chang-Refsdal lenses.

Part 1 (Isolated point mass, outputs/wave_optics_check.csv):
  Exact analytical point-mass amplification factor (Nakamura 1998; Takahashi & Nakamura 2003;
  Cheung et al. 2026 arXiv:2607.21834 Eq. 12):
      F(w, y) = exp(pi w / 4 + i (w/2) (ln(w/2) - 2 t_m)) * Gamma(1 - i w/2) * 1F1(i w/2, 1; i w y^2 / 2)
  evaluated at high precision with mpmath (dps=30) in the GW231123 O4low band [20, 150] Hz.

Part 2 (Exact 2D embedded Chang-Refsdal wave optics, outputs/cr_wave_optics_check.csv):
  Evaluates the exact 2D Kirchhoff diffraction integral
      F_WO(w) = (w / (2 pi i)) int d^2x exp(i w phi(x; y)) = (w / (2 pi i)) int dA(tau) exp(i w tau)
  via elliptical polar coordinates x1 = (R/sqrt(a)) cos(theta), x2 = (R/sqrt(b)) sin(theta),
  in which phi(R, theta) = 0.5 R^2 - ln(R) - c1(theta) R - c0(theta) is strictly convex in R > 0
  for every angle theta. Validated to 3.6e-5 complex accuracy against exact mpmath 1F1 at a=b=1,
  then evaluated at the Type I coherent-saddle benchmark a/b = 0.00505, y = (0.054, y2) across
  M_Lz = 400, 718, 950 M_sun and y2 = 0.0, 0.01, 0.07 (dt_43 = 0, 0.28, 1.98 ms) to verify
  coherent saddle merging directly in first-principles embedded wave optics (including convergence
  in n_theta, dtau, and tau_span).

Part 3 (Foreground stellar-field saddle decoherence check, outputs/stellar_saddle_coherence_check.csv):
  Evaluates the dipole-subtracted differential stellar Fermat delay |dt_43| between the two
  unmagnified Type I saddles (|mu_3,4| ~ 0.5) of a 340 M_sun perturber in cluster (kappa_*=0.01)
  vs galaxy (kappa_*=0.15) Chabrier+remnant microlensing fields.
"""
from __future__ import annotations
import csv
import os
import sys
import numpy as np
import numba as nb
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import chang_refsdal as cr
import prior_odds as po

T_E_1MSUN = 4.0 * 4.92549094764e-6  # 1.970196e-5 s


def F_pm_wo(w: float, y: float) -> complex:
    if w < 1e-4:
        return 1.0 + 0j
    u = 0.5 * w
    xm = 0.5 * (y + np.sqrt(y * y + 4.0))
    tm = 0.5 * (xm - y) ** 2 - np.log(xm)
    mp.mp.dps = 30
    pref = mp.exp(mp.pi * u / 2 - 2j * u * tm) * (mp.mpf(u) ** (1j * u)) * mp.gamma(1 - 1j * u)
    val = pref * mp.hyp1f1(1j * u, 1, 1j * u * y * y)
    return complex(val)


def F_pm_go(w: float, y: float) -> complex:
    sq = np.sqrt(y * y + 4.0)
    mup = 0.5 + (y * y + 2.0) / (2.0 * y * sq)
    mum = 0.5 - (y * y + 2.0) / (2.0 * y * sq)
    dt = 0.5 * y * sq + np.log((sq + y) / (sq - y))
    return np.sqrt(abs(mup)) + np.sqrt(abs(mum)) * np.exp(1j * (w * dt - 0.5 * np.pi))


@nb.njit
def _solve_R_roots(tau, c1, c0, R_star, phi_min):
    rhs = tau + c0
    dt = tau - phi_min
    if dt < 1e-12:
        return R_star, R_star
    dR0 = np.sqrt(2.0 * dt / (1.0 + 1.0 / (R_star * R_star)))
    Rp_lin = R_star + dR0
    Rp_asy = 0.5 * (c1 + np.sqrt(c1 * c1 + 4.0 * max(0.0, 2.0 * (rhs + np.log(max(Rp_lin, 1.0))))))
    Rp = max(R_star + 1e-12, Rp_asy if dt > 1.0 else Rp_lin)
    for _ in range(18):
        f = 0.5 * Rp * Rp - np.log(Rp) - c1 * Rp - rhs
        df = Rp - 1.0 / Rp - c1
        step = f / df
        Rp_new = Rp - step
        if Rp_new <= R_star:
            Rp_new = 0.5 * (Rp + R_star)
        Rp = Rp_new
        if abs(step) < 1e-12 * max(1.0, Rp):
            break
    u_star = np.log(R_star)
    u = (u_star - dR0 / R_star) if dt < 0.5 else min(u_star - 1e-6, -rhs)
    for _ in range(18):
        eu = np.exp(u) if u > -300.0 else 0.0
        f = 0.5 * eu * eu - u - c1 * eu - rhs
        df = eu * eu - 1.0 - c1 * eu
        step = f / df
        u_new = u - step
        if u_new >= u_star:
            u_new = 0.5 * (u + u_star)
        u = u_new
        if abs(step) < 1e-12 * max(1.0, abs(u)):
            break
    Rm = np.exp(u) if u > -300.0 else 0.0
    return Rp, Rm


@nb.njit
def compute_cr_area_tau(a, b, y1, y2, tau_grid, n_theta=2048):
    """Exact area A(tau) = int_{phi(x)<=tau} d^2x for Type I Chang-Refsdal via elliptical polar (R, theta)."""
    inv_sqrt_ab = 1.0 / np.sqrt(a * b)
    dth = 2.0 * np.pi / n_theta
    c1 = np.empty(n_theta)
    c0 = np.empty(n_theta)
    Rs = np.empty(n_theta)
    pmin = np.empty(n_theta)
    sa = np.sqrt(a)
    sb = np.sqrt(b)
    for j in range(n_theta):
        th = (j + 0.5) * dth
        ct = np.cos(th)
        st = np.sin(th)
        c1j = y1 * ct / sa + y2 * st / sb
        c0j = 0.5 * np.log(ct * ct / a + st * st / b)
        Rsj = 0.5 * (c1j + np.sqrt(c1j * c1j + 4.0))
        c1[j] = c1j
        c0[j] = c0j
        Rs[j] = Rsj
        pmin[j] = 0.5 * Rsj * Rsj - np.log(Rsj) - c1j * Rsj - c0j
    nt = len(tau_grid)
    A = np.zeros(nt)
    for k in range(nt):
        tau = tau_grid[k]
        acc = 0.0
        for j in range(n_theta):
            if tau > pmin[j]:
                Rp, Rm = _solve_R_roots(tau, c1[j], c0[j], Rs[j], pmin[j])
                acc += (Rp * Rp - Rm * Rm)
        A[k] = 0.5 * inv_sqrt_ab * dth * acc
    return A


def F_cr_wo(a: float, b: float, y1: float, y2: float, ws: np.ndarray,
            tau_span: float = 120.0, dtau: float = 0.004, n_theta: int = 2048):
    """Exact 2D Chang-Refsdal diffraction amplification factor F_WO(w)."""
    _, phis, mus, mns, _, _ = cr.solve_cr(y1, y2, a, b)
    phi1 = float(phis[0])
    nt = int(np.ceil((tau_span + 1.0) / dtau))
    tau_grid = phi1 - 0.1 + np.arange(nt + 1) * dtau
    A = compute_cr_area_tau(a, b, y1, y2, tau_grid, n_theta=n_theta)
    I_inf = 2.0 * np.pi / np.sqrt(a * b)
    tau_mid = 0.5 * (tau_grid[:-1] + tau_grid[1:])
    dA = np.diff(A)
    t_start_taper = tau_grid[-1] - 0.25 * tau_span
    w_taper = np.ones_like(tau_mid)
    m_tap = tau_mid > t_start_taper
    w_taper[m_tap] = 0.5 * (1.0 + np.cos(np.pi * (tau_mid[m_tap] - t_start_taper) / (tau_grid[-1] - t_start_taper)))
    t0 = tau_grid[0]
    delta_dA = (dA - I_inf * dtau) * w_taper
    out = np.empty(len(ws), dtype=np.complex128)
    for idx, w in enumerate(ws):
        sinc_f = np.sin(0.5 * w * dtau) / (0.5 * w * dtau) if w * dtau > 1e-8 else 1.0
        val_delta = np.sum(delta_dA * np.exp(1j * w * tau_mid)) * sinc_f
        out[idx] = (1.0 / np.sqrt(a * b)) * np.exp(1j * w * t0) + (w / (2.0 * np.pi * 1j)) * val_delta
    return out, phis, mus, mns


def run_cr_wave_optics_checks(f_band: np.ndarray, wt: np.ndarray):
    """Validate 2D solver at a=b=1 vs mpmath 1F1, then verify embedded Type I coherent saddle merging."""
    # 1. Exact a=b=1 isolated PM validation
    ws_val = np.array([1.0, 2.0, 4.0, 7.0])
    F_val, phis_v, _, _ = F_cr_wo(1.0, 1.0, 0.5, 0.0, ws_val, tau_span=200.0, dtau=0.004, n_theta=1024)
    max_val_err = 0.0
    for w, fc in zip(ws_val, F_val):
        fex = F_pm_wo(float(w), 0.5)
        fc_rel = fc * np.exp(-1j * w * phis_v[0])
        err = abs(fc_rel - fex) / abs(fex)
        if err > max_val_err:
            max_val_err = float(err)
    print(f"\n=== 2D Chang-Refsdal Wave-Optics Validation (a=b=1, y=0.5 vs mpmath 1F1): max complex err = {max_val_err:.2e} ===")

    def mm_c(A, B):
        ov = abs(np.sum(wt * np.conj(A) * B)) / np.sqrt(np.sum(wt * np.abs(A)**2) * np.sum(wt * np.abs(B)**2))
        return float(max(0.0, 1.0 - ov))

    # 2. Embedded Type I Chang-Refsdal benchmark cases (including n_theta, dtau, and tau_span convergence)
    cases = [
        ('bench_y2_0p00_M718',      0.00505, 0.054, 0.00, 717.828, 2048, 0.004, 100.0),
        ('bench_y2_0p01_M718',      0.00505, 0.054, 0.01, 717.828, 2048, 0.004, 100.0),
        ('bench_y2_0p01_M718_hi',   0.00505, 0.054, 0.01, 717.828, 4096, 0.002, 100.0),
        ('bench_y2_0p01_M718_t200', 0.00505, 0.054, 0.01, 717.828, 2048, 0.004, 200.0),
        ('bench_y2_0p01_M400',      0.00505, 0.054, 0.01, 400.000, 2048, 0.004, 100.0),
        ('bench_y2_0p01_M950',      0.00505, 0.054, 0.01, 950.000, 2048, 0.004, 100.0),
        ('bench_y2_0p07_M718',      0.00505, 0.054, 0.07, 717.828, 2048, 0.004, 100.0),
        ('corner_y2_0p00_M744',     0.00335, 0.04249, 0.00, 744.085, 2048, 0.004, 100.0),
    ]
    rows = []
    print("case                    | M_Lz | w_60Hz | mu31_GO_mrg | mu31_WO_fit | mm(WO,GO4) | mm(WO,3mrg) | mm(WO,3unm) | mm(WO,2img)")
    for name, a_t, y1, y2, M_Lz, n_th, dt_g, t_sp in cases:
        ws = 2.0 * np.pi * T_E_1MSUN * M_Lz * f_band
        w60 = float(2.0 * np.pi * T_E_1MSUN * M_Lz * 60.0)
        F_wo, phis, mus, mns = F_cr_wo(a_t, 1.0, y1, y2, ws, tau_span=t_sp, dtau=dt_g, n_theta=n_th)
        amps = np.sqrt(np.abs(mus)) * np.exp(-1j * np.pi * mns)
        F_go4 = np.sum(amps[:, None] * np.exp(1j * ws[None, :] * phis[:, None]), axis=0)
        s3, s4 = float(np.sqrt(abs(mus[2]))), float(np.sqrt(abs(mus[3])))
        p3_eff = (s3 * phis[2] + s4 * phis[3]) / (s3 + s4)
        # Band-weighted coherent merged 3rd image
        ts = (phis - phis[0]) * T_E_1MSUN * M_Lz
        t3_eff = (s3 * ts[2] + s4 * ts[3]) / (s3 + s4)
        S34_rel = s3 * np.exp(2j * np.pi * f_band * (ts[2] - t3_eff)) + s4 * np.exp(2j * np.pi * f_band * (ts[3] - t3_eff))
        A3_mrg = float(np.real(np.sum(wt * S34_rel)))
        mu31_go_mrg = (A3_mrg ** 2) / abs(mus[0])
        F_go3_mrg = amps[0] * np.exp(1j * ws * phis[0]) + amps[1] * np.exp(1j * ws * phis[1]) + (-1j) * A3_mrg * np.exp(1j * ws * p3_eff)
        F_go3_unm = amps[0] * np.exp(1j * ws * phis[0]) + amps[1] * np.exp(1j * ws * phis[1]) + amps[2] * np.exp(1j * ws * phis[2])
        F_go2 = amps[0] * np.exp(1j * ws * phis[0]) + amps[1] * np.exp(1j * ws * phis[1])
        # Direct weighted linear projection of exact F_wo onto [min1, min2, merged_saddle]
        Bmat = np.vstack([np.exp(1j * ws * phis[0]), np.exp(1j * ws * phis[1]), -1j * np.exp(1j * ws * p3_eff)]).T
        coef, _, _, _ = np.linalg.lstsq(Bmat * np.sqrt(wt)[:, None], F_wo * np.sqrt(wt), rcond=None)
        mu21_wo = float(abs(coef[1] / coef[0]) ** 2)
        mu31_wo = float(abs(coef[2] / coef[0]) ** 2)
        mm_go4 = mm_c(F_wo, F_go4)
        mm_3mrg = mm_c(F_wo, F_go3_mrg)
        mm_3unm = mm_c(F_wo, F_go3_unm)
        mm_2img = mm_c(F_wo, F_go2)
        row = {
            'case': name, 'a_over_b': a_t, 'y1': y1, 'y2': y2, 'M_Lz_Msun': M_Lz,
            'n_theta': n_th, 'dtau': dt_g, 'tau_span': t_sp, 'w_60Hz': w60,
            'dt43_ms': float((ts[3] - ts[2]) * 1e3),
            'mu21_GO': float(abs(mus[1] / mus[0])), 'mu21_WO_fit': mu21_wo,
            'mu31_single_GO': float(abs(mus[2] / mus[0])),
            'mu31_merged_GO': float(mu31_go_mrg), 'mu31_merged_WO_fit': mu31_wo,
            'mm_WO_vs_GO4': mm_go4, 'mm_WO_vs_GO3_merged': mm_3mrg,
            'mm_WO_vs_GO3_unmerged': mm_3unm, 'mm_WO_vs_GO2': mm_2img,
            'dSNR2_rho22_WO_vs_3mrg': float(2.0 * 484.0 * mm_3mrg),
            'dSNR2_rho22_WO_vs_3unm': float(2.0 * 484.0 * mm_3unm),
            'validation_a1b1_max_complex_err': max_val_err,
        }
        rows.append(row)
        print(f"{name:23s} | {M_Lz:4.0f} | {w60:6.2f} | {mu31_go_mrg:11.5f} | {mu31_wo:11.5f} | {mm_go4:10.3e} | {mm_3mrg:11.3e} | {mm_3unm:11.3e} | {mm_2img:11.3e}")
    return rows


def run_stellar_saddle_coherence_check(n_trials: int = 400, seed: int = 42):
    """Test whether foreground Chabrier+remnant microlenses decohere the two Type I saddles.

    Computes both raw and dipole-subtracted (constant source-shift removed) differential Fermat
    delays |dt_43| between the two benchmark saddle positions x_3, x_4 (|mu_3,4| ~ 0.5, separated
    by ~2 theta_E) of a M_BH = 340 M_sun (M_Lz = 718 M_sun) perturber across Poisson stellar fields
    in a cluster (kappa_* = 0.01) vs a galaxy (kappa_* = 0.15) inside R_disk = 20 theta_E.
    """
    _, _, mus, _, x1s, x2s = cr.solve_cr(0.054, 0.0, 0.00505, 1.0)
    x3 = np.array([x1s[2], x2s[2]])
    x4 = np.array([x1s[3], x2s[3]])
    xm = 0.5 * (x3 + x4)
    dx_y = float(x4[1] - x3[1])

    mg = np.geomspace(0.08, 27.0, 2000)
    df_m = po.chabrier_remnant_mass_pdf(mg, 0.20, 27.0)
    dn_dlnm = df_m / mg
    cdf_n = np.cumsum(dn_dlnm)
    cdf_n /= cdf_n[-1]
    mean_m = float(np.trapezoid(mg * dn_dlnm, np.log(mg)) / np.trapezoid(dn_dlnm, np.log(mg)))
    mean_m2 = float(np.trapezoid(mg * mg * dn_dlnm, np.log(mg)) / np.trapezoid(dn_dlnm, np.log(mg)))

    rng = np.random.default_rng(seed)
    M_BH = 340.0
    M_Lz = 717.828
    t0_ms = cr.T_E_1MSUN_MS * M_Lz
    R_disk = 20.0
    rows = []
    print("\n=== Foreground Stellar-Field Saddle Decoherence Check (M_BH=340 Msun, M_Lz=718 Msun, R=20 theta_E) ===")
    for env, ks in [('cluster_kstar_0p01', 0.01), ('galaxy_kstar_0p15', 0.15)]:
        N_mean = ks * (R_disk ** 2) * (M_BH / mean_m)
        dts_raw = np.empty(n_trials)
        dts_sub = np.empty(n_trials)
        for it in range(n_trials):
            Ns = int(rng.poisson(N_mean))
            ms = np.interp(rng.random(Ns), cdf_n, mg) / M_BH
            r = R_disk * np.sqrt(rng.random(Ns))
            th = 2.0 * np.pi * rng.random(Ns)
            sx = r * np.cos(th)
            sy = r * np.sin(th)
            r3_2 = (x3[0] - sx) ** 2 + (x3[1] - sy) ** 2 + 1e-12
            r4_2 = (x4[0] - sx) ** 2 + (x4[1] - sy) ** 2 + 1e-12
            rm_2 = (xm[0] - sx) ** 2 + (xm[1] - sy) ** 2 + 1e-12
            dphi_raw = -0.5 * float(np.sum(ms * np.log(r4_2 / r3_2)))
            g_y = -float(np.sum(ms * (xm[1] - sy) / rm_2))
            dphi_sub = dphi_raw - dx_y * g_y
            dts_raw[it] = abs(dphi_raw) * t0_ms
            dts_sub[it] = abs(dphi_sub) * t0_ms
        row = {
            'environment': env, 'kappa_star': ks, 'M_BH_Msun': M_BH, 'M_Lz_Msun': M_Lz,
            'saddle_abs_mu': float(abs(mus[2])), 'R_disk_thetaE': R_disk, 'N_stars_mean': float(N_mean),
            'mean_m_Msun': mean_m, 'm_eff_m2_over_m_Msun': mean_m2 / mean_m,
            'dt43_raw_med_ms': float(np.median(dts_raw)), 'dt43_raw_p90_ms': float(np.quantile(dts_raw, 0.90)),
            'dt43_sub_med_ms': float(np.median(dts_sub)), 'dt43_sub_p90_ms': float(np.quantile(dts_sub, 0.90)),
            'frac_sub_le_2ms': float(np.mean(dts_sub <= 2.0)),
        }
        rows.append(row)
        print(f"{env:20s} | N~{N_mean:6.0f} | sub med={row['dt43_sub_med_ms']:.3f} ms, p90={row['dt43_sub_p90_ms']:.3f} ms, P(<=2ms)={row['frac_sub_le_2ms']:.3f}")
    return rows


def main():
    asd = np.loadtxt(os.path.join(HERE, 'data', 'aligo_O4low.txt'))
    f = np.linspace(20.0, 150.0, 48)
    Sn = np.interp(f, asd[:, 0], asd[:, 1]) ** 2
    h2 = (f ** (-7.0 / 3.0)) * np.where(f < 85.0, 1.0, np.exp(-((f - 85.0) / 25.0) ** 2))
    wt = h2 / Sn
    wt /= np.sum(wt)

    rows = []
    print("M_Lz [Msun] | y   | w(60Hz) | mm(WO,1)  | mm(WO,GO) | max|F|-1")
    for M_Lz in [1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]:
        for y in (0.5, 1.0, 2.0):
            ws = 2.0 * np.pi * T_E_1MSUN * M_Lz * f
            w60 = 2.0 * np.pi * T_E_1MSUN * M_Lz * 60.0
            Fwo = np.array([F_pm_wo(float(w), y) for w in ws])
            Fgo = np.array([F_pm_go(float(w), y) for w in ws])

            def mm_phase_time(A, B):
                norm = np.sqrt(np.sum(wt * np.abs(A)**2) * np.sum(wt * np.abs(B)**2))
                dts = np.linspace(-0.08, 0.08, 161)
                best = 0.0
                AB = wt * np.conj(A) * B
                for dt in dts:
                    ov = abs(np.sum(AB * np.exp(2j * np.pi * f * dt))) / max(norm, 1e-30)
                    if ov > best:
                        best = ov
                return float(max(0.0, 1.0 - best))

            mm_1 = mm_phase_time(Fwo, np.ones_like(Fwo))
            mm_g = mm_phase_time(Fwo, Fgo)
            row = {
                'M_Lz_Msun': M_Lz, 'y': y, 'w_60Hz': float(w60),
                'mm_WO_vs_unlensed': mm_1, 'mm_WO_vs_GO': mm_g,
                'max_absF_minus_1': float(np.max(np.abs(Fwo) - 1.0)),
                'mean_absF': float(np.sqrt(np.sum(wt * np.abs(Fwo)**2))),
            }
            rows.append(row)
            print(f"{M_Lz:10.0f}  | {y:3.1f} | {w60:7.3f} | {mm_1:9.5f} | {mm_g:9.5f} | {row['max_absF_minus_1']:+8.4f}")

    out_csv = os.path.join(HERE, 'outputs', 'wave_optics_check.csv')
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    with open(out_csv, 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("Wrote", out_csv)

    # Part 2: Exact 2D embedded Chang-Refsdal wave optics
    f_cr = np.linspace(20.0, 150.0, 66)
    Sn_cr = np.interp(f_cr, asd[:, 0], asd[:, 1]) ** 2
    h2_cr = (f_cr ** (-7.0 / 3.0)) * np.where(f_cr < 85.0, 1.0, np.exp(-((f_cr - 85.0) / 25.0) ** 2))
    wt_cr = h2_cr / Sn_cr
    wt_cr /= np.sum(wt_cr)
    cr_rows = run_cr_wave_optics_checks(f_cr, wt_cr)
    cr_csv = os.path.join(HERE, 'outputs', 'cr_wave_optics_check.csv')
    with open(cr_csv, 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(cr_rows[0].keys()))
        w.writeheader()
        w.writerows(cr_rows)
    print("Wrote", cr_csv)

    # Part 3: Foreground stellar-field saddle decoherence check
    sc_rows = run_stellar_saddle_coherence_check(n_trials=400, seed=42)
    sc_csv = os.path.join(HERE, 'outputs', 'stellar_saddle_coherence_check.csv')
    with open(sc_csv, 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(sc_rows[0].keys()))
        w.writeheader()
        w.writerows(sc_rows)
    print("Wrote", sc_csv)


if __name__ == '__main__':
    main()
