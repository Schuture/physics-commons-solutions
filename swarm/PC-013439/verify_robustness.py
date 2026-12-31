"""Independent robustness & verification checks for PC-013439 (recalibrated correlated Planck 2018 CMB).

Reproduces four additional verification checks beyond run_sign_switch.py:
  1. Shift-parameter compressed Planck 2018 CMB [R, l_A, wb] (Zhai & Wang 2019 Planck 2018
     TT,TE,EE+lowE+lensing covariance, as used in arXiv:2602.12347) vs primary [100*theta_*, wb, wc].
  2. Full 1657-SN Pantheon+SH0ES likelihood (77 Cepheid calibrators + full STAT+SYS covariance,
     M_B analytically marginalized) vs the 1580-SN Gaussian M_B = -19.253 +/- 0.027 likelihood.
  3. Full-grid 3D Gauss-Hermite order check (GH5 vs GH3 across the entire 2D (z_dag, log10 w) grid)
     for smooth erf on CMB_DESI_PP_RSD and CMB_DESI_PP_SH0ES_RSD.
  4. 5D covariance-whitened slice-sampling nested sampling cross-check on smooth erf (CMB_DESI_PP_RSD).
"""

from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import time
import numpy as np

from dark_sector_models import C_KM_S, MNU_DEFAULT, OMEGA_R_REL, omega_nu_of_z, z_star_hu_sugiyama
from likelihoods import FastCosmoLikelihoods
from sign_switch_models import omega_d_profile
import run_sign_switch as rss
from run_sign_switch import SignSwitchLikelihood, compute_evidence_cmb_quad, make_runner, nested_sample_slice

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

# Zhai & Wang (2019) Planck 2018 TT,TE,EE+lowE+lensing [R, l_A, wb] covariance (used in 2602.12347),
# centered at our calibrated Planck 2018 fiducial [R=1.749966, l_*=pi/0.0104110=301.75705, wb=0.02237].
ZW19_OBS = np.array([1.749966, 301.75705, 0.02237], dtype=float)
ZW19_COV = 1e-8 * np.array([
    [1598.9554,  17112.007, -36.311179],
    [17112.007, 811208.45, -494.79813],
    [-36.311179, -494.79813, 2.1242182],
], dtype=float)


class SignSwitchPP1657(SignSwitchLikelihood):
    """SignSwitchLikelihood with exact vectorized 1657-SN Pantheon+SH0ES calibrator covariance."""

    def batch_chi2_cmb_vec(self, X, model, z_dag, width, use_shoes=True, use_rsd=True, sigma_lna_s=0.0):
        X = np.atleast_2d(np.asarray(X, dtype=float))
        N = X.shape[0]
        wb, wc, h = X[:, 0], X[:, 1], X[:, 2]
        h2 = h * h
        Ob0 = wb / h2; Oc0 = wc / h2; Onu0 = (MNU_DEFAULT / 93.14) / h2; Or0 = OMEGA_R_REL / h2
        Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or0
        valid = (wb >= 0.015) & (wb <= 0.032) & (wc >= 0.03) & (wc <= 0.30) & (h >= 0.50) & (h <= 0.90) & (Ode0 > 0.05)
        out = np.full(N, 1e10)
        if not np.any(valid):
            return out
        iv = np.where(valid)[0]
        tot_u = super().batch_chi2_cmb_vec(X[iv], model, z_dag, width, use_shoes=False, use_rsd=use_rsd, sigma_lna_s=sigma_lna_s)
        wb_v, wc_v, h_v, h2_v, Ob0_v, Oc0_v, Ode0_v = wb[iv], wc[iv], h[iv], h2[iv], Ob0[iv], Oc0[iv], Ode0[iv]
        if model == 'abrupt' and z_dag < self.z_low[-1]:
            z_g = np.unique(np.concatenate([self.z_low, [z_dag - 1e-6, z_dag + 1e-6]]))
            a_g = 1.0 / (1.0 + z_g); dz_g = np.diff(z_g)
            is_u, ts_u = rss._interp_weights(self.lk_u.sn_zHD, z_g)
            is_c, ts_c = rss._interp_weights(self.lk_mb.sn_zHD, z_g)
        else:
            z_g, a_g, dz_g = self.z_low, self.a_low, self.dz_low
            is_u, ts_u = self._is_u_default, self._ts_u_default
            is_c, ts_c = self._is_mb_default, self._ts_mb_default
        od_unit, _, _ = omega_d_profile(a_g, 1.0, model=model, z_dag=z_dag, width=width)
        orn_num = (OMEGA_R_REL + omega_nu_of_z(z_g, MNU_DEFAULT)) * a_g ** (-4.0)
        E2_low = (Ob0_v + Oc0_v)[:, None] * (a_g ** -3)[None, :] + Ode0_v[:, None] * od_unit[None, :] + (1.0 / h2_v)[:, None] * orn_num[None, :]
        ok = np.all(E2_low > 1e-6, axis=1) & (tot_u < 1e9)
        E_low = np.sqrt(np.maximum(E2_low, 1e-30)); invE = 1.0 / E_low
        chi_low = np.zeros_like(E_low); chi_low[:, 1:] = np.cumsum(0.5 * (invE[:, :-1] + invE[:, 1:]) * dz_g[None, :], axis=1)
        DH0 = C_KM_S / (100.0 * h_v)
        chi_su = (1.0 - ts_u)[None, :] * chi_low[:, is_u] + ts_u[None, :] * chi_low[:, is_u + 1]
        mu_u = 5.0 * np.log10((1.0 + self.lk_u.sn_zHEL)[None, :] * DH0[:, None] * np.maximum(chi_su, 1e-30)) + 25.0
        R_u = self.lk_u.sn_mb[None, :] - mu_u
        c_snu = np.einsum('ij,ij->i', R_u @ self.lk_u.sn_M, R_u)
        chi_sc = (1.0 - ts_c)[None, :] * chi_low[:, is_c] + ts_c[None, :] * chi_low[:, is_c + 1]
        mu_c = 5.0 * np.log10((1.0 + self.lk_mb.sn_zHEL)[None, :] * DH0[:, None] * np.maximum(chi_sc, 1e-30)) + 25.0
        mu_c[:, self.lk_mb.sn_iscal] = self.lk_mb.sn_ceph[None, self.lk_mb.sn_iscal]
        R_c = self.lk_mb.sn_mb[None, :] - mu_c
        c_snc = np.einsum('ij,ij->i', R_c @ self.lk_mb.sn_M, R_c)
        out[iv] = np.where(ok, tot_u - c_snu + c_snc, 1e10)
        return out


class SignSwitchShiftZW19(SignSwitchLikelihood):
    """SignSwitchLikelihood using Planck 2018 shift parameters [R, l_A, wb] (Zhai & Wang 2019 cov)."""

    def __init__(self, lk_u, lk_mb):
        super().__init__(lk_u, lk_mb, calibrate_rs=True, cmb_mode='Plc4D_P18')
        self.obs_rlw = ZW19_OBS
        self.inv_rlw = np.linalg.inv(ZW19_COV)

    def batch_chi2_cmb_vec(self, X, model, z_dag, width, use_shoes=False, use_rsd=True, sigma_lna_s=0.0):
        X = np.atleast_2d(np.asarray(X, dtype=float))
        N = X.shape[0]
        wb, wc, h = X[:, 0], X[:, 1], X[:, 2]
        h2 = h * h; Ob0 = wb / h2; Oc0 = wc / h2; Onu0 = (MNU_DEFAULT / 93.14) / h2; Or0 = OMEGA_R_REL / h2
        Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or0
        valid = (wb >= 0.015) & (wb <= 0.032) & (wc >= 0.03) & (wc <= 0.30) & (h >= 0.50) & (h <= 0.90) & (Ode0 > 0.05)
        out = np.full(N, 1e10)
        if not np.any(valid):
            return out
        iv = np.where(valid)[0]
        tot_p18 = super().batch_chi2_cmb_vec(X[iv], model, z_dag, width, use_shoes=use_shoes, use_rsd=use_rsd, sigma_lna_s=sigma_lna_s)
        wb_v, wc_v, h_v, h2_v, Ob0_v, Oc0_v, Ode0_v = wb[iv], wc[iv], h[iv], h2[iv], Ob0[iv], Oc0[iv], Ode0[iv]
        z_star = z_star_hu_sugiyama(wb_v, wb_v + wc_v, calibrate_planck18=True)
        zc = max(z_dag + 0.5, 4.0)
        if model == 'abrupt' and z_dag < 500.0:
            z1 = z_dag * rss._TL; z2 = z_dag + (zc - z_dag) * rss._TL
            a1 = 1.0 / (1.0 + z1); a2 = 1.0 / (1.0 + z2)
            od1, _, _ = omega_d_profile(a1, 1.0, model=model, z_dag=z_dag, width=width)
            od2, _, _ = omega_d_profile(a2, 1.0, model=model, z_dag=z_dag, width=width)
            E2_1 = (Ob0_v + Oc0_v)[:, None] * (a1 ** -3)[None, :] + Ode0_v[:, None] * od1[None, :] + (1.0 / h2_v)[:, None] * ((OMEGA_R_REL + omega_nu_of_z(z1, MNU_DEFAULT)) * a1 ** -4)[None, :]
            E2_2 = (Ob0_v + Oc0_v)[:, None] * (a2 ** -3)[None, :] + Ode0_v[:, None] * od2[None, :] + (1.0 / h2_v)[:, None] * ((OMEGA_R_REL + omega_nu_of_z(z2, MNU_DEFAULT)) * a2 ** -4)[None, :]
            I_low = z_dag * np.sum(rss._WTL[None, :] / np.sqrt(np.maximum(E2_1, 1e-30)), axis=1) + (zc - z_dag) * np.sum(rss._WTL[None, :] / np.sqrt(np.maximum(E2_2, 1e-30)), axis=1)
        else:
            z1 = zc * rss._TL; a1 = 1.0 / (1.0 + z1)
            od1, _, _ = omega_d_profile(a1, 1.0, model=model, z_dag=z_dag, width=width)
            E2_1 = (Ob0_v + Oc0_v)[:, None] * (a1 ** -3)[None, :] + Ode0_v[:, None] * od1[None, :] + (1.0 / h2_v)[:, None] * ((OMEGA_R_REL + omega_nu_of_z(z1, MNU_DEFAULT)) * a1 ** -4)[None, :]
            I_low = zc * np.sum(rss._WTL[None, :] / np.sqrt(np.maximum(E2_1, 1e-30)), axis=1)
        x_lo = -np.log1p(z_star); x_hi = -math.log1p(zc)
        a_hi = np.exp(x_lo[:, None] + (x_hi - x_lo)[:, None] * rss._TH[None, :]); z_hi = 1.0 / a_hi - 1.0
        od_hi, _, _ = omega_d_profile(a_hi.ravel(), 1.0, model=model, z_dag=z_dag, width=width)
        od_hi = od_hi.reshape(a_hi.shape)
        orn_hi = (OMEGA_R_REL + omega_nu_of_z(z_hi, MNU_DEFAULT)) * a_hi ** (-4.0)
        E2_hi = (Ob0_v + Oc0_v)[:, None] * a_hi ** (-3.0) + Ode0_v[:, None] * od_hi + (1.0 / h2_v)[:, None] * orn_hi
        I_star = I_low + (x_hi - x_lo) * np.sum(rss._WTH[None, :] / (a_hi * np.sqrt(np.maximum(E2_hi, 1e-30))), axis=1)
        DH0 = C_KM_S / (100.0 * h_v)
        chi_s_mpc = DH0 * I_star
        rs_s = rss._rs_integral_batch(wb_v, wb_v + wc_v, z_star, calibrate_planck18=True)
        th100 = 100.0 * rs_s / chi_s_mpc
        rp_old = np.column_stack([th100, wb_v, wc_v]) - self.lk_u.p18_obs[None, :]
        c_old = np.einsum('ij,jk,ik->i', rp_old, self.lk_u.p18_inv, rp_old)
        wm = wb_v + wc_v + MNU_DEFAULT / 93.14
        R_sh = (np.sqrt(wm) / h_v) * I_star
        l_A = np.pi * chi_s_mpc / rs_s
        rp_new = np.column_stack([R_sh, l_A, wb_v]) - self.obs_rlw[None, :]
        c_new = np.einsum('ij,jk,ik->i', rp_new, self.inv_rlw, rp_new)
        out[iv] = np.where(tot_p18 < 1e9, tot_p18 - c_old + c_new, 1e10)
        return out


def _run_branch_a(_unused):
    lk_u = FastCosmoLikelihoods(sn_mode='pp1580_unanch')
    lk_mb = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    lk_1657 = FastCosmoLikelihoods(sn_mode='pp1657_SH0ES')

    out_pp1657 = {}
    ss16 = SignSwitchPP1657(lk_u, lk_1657, calibrate_rs=True, cmb_mode='Plc4D_P18')
    ql = compute_evidence_cmb_quad(ss16, 'lcdm', use_shoes=True, use_rsd=True, level='fine', n_gh=5)
    n_data_1657 = 13 + 1657 + 3 + 4
    out_pp1657['lcdm'] = {'logZ': float(ql['logZ']), 'chi2_grid_min': float(ql['chi2_grid_min'])}
    for m in ('abrupt', 'tanh', 'erf', 'sscdm'):
        qf = compute_evidence_cmb_quad(ss16, m, use_shoes=True, use_rsd=True, level='fine', n_gh=3, f_ref_lcdm=ql['chi2_grid_min'])
        dk = 1 if m == 'abrupt' else 2
        dc2 = float(qf['chi2_grid_min'] - ql['chi2_grid_min'])
        out_pp1657[m] = {
            'logZ': float(qf['logZ']),
            'dlogZ': float(qf['logZ'] - ql['logZ']),
            'dchi2_grid': dc2,
            'dAIC_grid': float(dc2 + 2.0 * dk),
            'dBIC_grid': float(dc2 + math.log(n_data_1657) * dk),
            'z_dag_q': qf['quantiles'][3],
        }
        print(f"  pp1657_SH0ES {m:6s}: dlnZ={out_pp1657[m]['dlogZ']:+.3f} dBIC={out_pp1657[m]['dBIC_grid']:+.2f} "
              f"z_dag={out_pp1657[m]['z_dag_q'][1]:.2f}[{out_pp1657[m]['z_dag_q'][0]:.2f},{out_pp1657[m]['z_dag_q'][2]:.2f}]", flush=True)

    out_zw19 = {}
    ss_sh = SignSwitchShiftZW19(lk_u, lk_mb)
    for use_sh, ds in [(False, 'CMB_DESI_PP_RSD'), (True, 'CMB_DESI_PP_SH0ES_RSD')]:
        out_zw19[ds] = {}
        ql = compute_evidence_cmb_quad(ss_sh, 'lcdm', use_shoes=use_sh, use_rsd=True, level='fine', n_gh=5)
        out_zw19[ds]['lcdm'] = {'logZ': float(ql['logZ']), 'chi2_grid_min': float(ql['chi2_grid_min'])}
        for m in ('abrupt', 'erf'):
            qf = compute_evidence_cmb_quad(ss_sh, m, use_shoes=use_sh, use_rsd=True, level='fine', n_gh=3, f_ref_lcdm=ql['chi2_grid_min'])
            dk = 1 if m == 'abrupt' else 2
            dc2 = float(qf['chi2_grid_min'] - ql['chi2_grid_min'])
            out_zw19[ds][m] = {
                'logZ': float(qf['logZ']),
                'dlogZ': float(qf['logZ'] - ql['logZ']),
                'dchi2_grid': dc2,
                'dAIC_grid': float(dc2 + 2.0 * dk),
                'dBIC_grid': float(dc2 + math.log(1600) * dk),
            }
            print(f"  ShiftZW19 {ds:22s} {m:6s}: dlnZ={out_zw19[ds][m]['dlogZ']:+.3f} dchi2={dc2:+.2f} dBIC={out_zw19[ds][m]['dBIC_grid']:+.2f}", flush=True)
    return {'pp1657_SH0ES': out_pp1657, 'shift_zw19': out_zw19}


def _run_branch_b(_unused):
    lk_u = FastCosmoLikelihoods(sn_mode='pp1580_unanch')
    lk_mb = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    ss = SignSwitchLikelihood(lk_u, lk_mb, calibrate_rs=True, cmb_mode='Plc4D_P18')
    res_main = json.load(open(os.path.join(OUT_DIR, 'results_pc013439.json')))

    out_gh5 = {}
    for ds, use_sh in [('CMB_DESI_PP_RSD', False), ('CMB_DESI_PP_SH0ES_RSD', True)]:
        ref_c = res_main['datasets'][ds]['lcdm']['chi2_min']
        q3 = compute_evidence_cmb_quad(ss, 'erf', use_shoes=use_sh, use_rsd=True, level='coarse', n_gh=3, f_ref_lcdm=ref_c)
        q5 = compute_evidence_cmb_quad(ss, 'erf', use_shoes=use_sh, use_rsd=True, level='coarse', n_gh=5, f_ref_lcdm=ref_c)
        out_gh5[ds] = {'logZ_gh3': float(q3['logZ']), 'logZ_gh5': float(q5['logZ']), 'diff': float(q5['logZ'] - q3['logZ'])}
        print(f"  Full-grid GH5 {ds:22s} erf: diff={out_gh5[ds]['diff']:+.2e}", flush=True)

    ll_e, bnd_e, _, _ = make_runner(ss, 'CMB_DESI_PP_RSD', 'erf', z_max=6.0, width_mode='log')
    res_e = nested_sample_slice(ll_e, bnd_e, n_live=250, tol_dlogz=0.02, n_slices=8, seed=779)
    q_ref_e = res_main['datasets']['CMB_DESI_PP_RSD']['erf']['logZ']
    q_ref_l = res_main['datasets']['CMB_DESI_PP_RSD']['lcdm']['logZ']
    ns_l = res_main['convergence']['slice_nested_sampling']['lcdm']
    out_ns_erf = {
        'n_live': res_e['n_live'], 'n_slices': 8, 'logZ': float(res_e['logZ']), 'logZ_err': float(res_e['logZ_err']),
        'chi2_min': float(res_e['chi2_min']), 'n_iter': res_e['n_iter'], 'n_evals': res_e['n_evals'],
        'diff_vs_quad': float(res_e['logZ'] - q_ref_e),
        'dlogZ_erf': float(res_e['logZ'] - ns_l['logZ']),
        'dlogZ_erf_err': float(math.hypot(res_e['logZ_err'], ns_l['logZ_err'])),
        'dlogZ_quad': float(q_ref_e - q_ref_l),
    }
    print(f"  5D slice-NS (erf): lnZ={out_ns_erf['logZ']:.4f}+/-{out_ns_erf['logZ_err']:.4f}, "
          f"dlnZ={out_ns_erf['dlogZ_erf']:+.3f}+/-{out_ns_erf['dlogZ_erf_err']:.3f} vs quad {out_ns_erf['dlogZ_quad']:+.3f}", flush=True)
    return {'full_grid_gh5_erf': out_gh5, 'slice_ns_5d_erf': out_ns_erf}


def main():
    t0 = time.time()
    print("=== Running Independent Robustness & Verification Checks (PC-013439) ===", flush=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        fa = pool.submit(_run_branch_a, None)
        fb = pool.submit(_run_branch_b, None)
        ra = fa.result()
        rb = fb.result()
    out = {**ra, **rb, 'runtime_sec': float(time.time() - t0)}
    with open(os.path.join(OUT_DIR, 'robustness_checks.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['runtime_sec']:.1f}s. Saved robustness_checks.json.", flush=True)


if __name__ == '__main__':
    main()
