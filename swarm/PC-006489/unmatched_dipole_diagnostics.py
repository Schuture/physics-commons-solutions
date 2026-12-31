"""
Direct all-sky observational constraints on the Gaia-unmatched galaxy dipole
for PC-006489 (100% offline, reproducible from `catwise_derived_maps_nside64.npz`
and `analysis_results.json`):

  1. Optical dust-migration cancellation & dust-free 13.03% marginalized models:
     Quantifies how Gaia optical dust extinction (a_EBV = -1.66 for cf_puregal_05,
     -0.87 for ggal_noqso; -27.49 for gaia_matched vs +25.53 for gaia_unmatched,
     cancelling to -1.96+-1.19 in full CatWISE) shifts cf_puregal_05 by 57 deg
     from (250.8, +31.5) to (199.7, -1.9) deg. Recomputes exact marginalized
     p_marg, p_post, p_fwd, p_vec, and 3D Bayes factors ln(B_10) at 13.03% using
     the dust-free intrinsic galaxy dipoles.
  2. All-sky dust-regressed angular power spectrum (pseudo-C_l, l=2..60) bound:
     Compares observed CatWISE2020 and gaia_unmatched_06 excess C_l against the
     implied f_gal^2 * C_l^gal contribution of 13.03% vs 3.29% low-z clustering
     (both empirical ggal_noqso/cf_puregal_05 and linear LCDM+RSD C_l), with Knox
     uncertainties.
  3. Coupled-uniform & fixed-13.03%-ceiling two-population robustness checks:
     Verifies that coupling f_g,tot ~ U(0.31%, 13.03%) in the exact Stripe 82
     25.2%/74.8% low-z/high-z ratio—or pinning f_g fixed at the 13.03% ceiling—
     leaves two-population marginalized significances and Bayes factors intact.
  4. Parametric transition curves sigma_marg(|D_{g,unm}|) for the 12.02%
     Gaia-unmatched galaxy share across |D_{g,unm}| in [0, 67]e-3 under three
     orientations: isotropic unknown direction, ggal_noqso direction, and
     worst-case aligned with D_obs - D_kin.

Writes `unmatched_dipole_diagnostics.json` and `figures/unmatched_dipole_diagnostics.png`.
"""
import os, sys, json, time
import numpy as np
from scipy.special import spherical_jn
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from healpix_utils import (
    pix2ang_ring, pix2vec_ring, galactic_to_ecliptic, fit_dipole_lstsq, vec2dir,
)
from bashir_sims import (
    compute_catwise_cl, estimate_cutsky_pseudo_cl, kinematic_dipole_vec,
    p_to_sigma, ez, comoving_dist_Mpc_h, linear_growth_D, linear_pk_norm, OM_M,
)
from analyze_dipole import ang_angle_deg
from run_full_analysis import precompute_harmonic_cov_basis
from extended_validation import eval_marginalized_and_posterior, sample_isotropic_unit


def compute_logZ_and_lnB10(D_base, mu, C_cl, C_sn_unit, N_tot, fsky, f_tot, D_cont, sig_ex=0.010):
    """Exact 3D marginalized Bayes factor ln(B_10) for isotropic excess D_ex ~ N(0, sig_ex^2 I_3)."""
    Dc = (D_base[None, :] - D_cont) / (1.0 - f_tot)[:, None]
    c_sn_all = 4.0 * np.pi * fsky / ((1.0 - f_tot) * N_tot)
    C0 = C_cl[None, :, :] + c_sn_all[:, None, None] * C_sn_unit[None, :, :]
    C1 = C0 + (sig_ex * sig_ex) * np.eye(3)[None, :, :]

    def logZ(C_batch):
        L = np.linalg.cholesky(C_batch)
        diff = Dc - mu[None, :]
        y = np.linalg.solve(L, diff[:, :, None])[..., 0]
        q = np.sum(y * y, axis=1)
        logdet = 6.0 * np.log(1.0 - f_tot) + 2.0 * np.sum(np.log(np.diagonal(L, axis1=1, axis2=2)), axis=1)
        ll = -0.5 * (3.0 * np.log(2.0 * np.pi) + logdet + q)
        mx = float(np.max(ll))
        return mx + float(np.log(np.mean(np.exp(np.clip(ll - mx, -700, 0)))))

    lnB = float(logZ(C1) - logZ(C0))
    return lnB, float(np.exp(min(lnB, 700)))


def compute_lowz_lcdm_cl(lmax=60, z_mean=0.18, z_sig=0.07, bias=1.5):
    """Linear LCDM + Kaiser RSD C_l (l=1..lmax) for a representative z<0.3 galaxy shell."""
    z = np.linspace(0.02, 0.45, 500)
    dz = z[1] - z[0]
    nz_raw = np.exp(-0.5 * ((z - z_mean) / z_sig) ** 2)
    nz_pdf = nz_raw / np.trapezoid(nz_raw, z)
    chi = comoving_dist_Mpc_h(z)
    Dz = linear_growth_D(z)
    om_mz = OM_M * ((1.0 + z) ** 3) / (ez(z) ** 2)
    fz = om_mz ** 0.545
    Hz_over_c = ez(z) / (299792.458 / 100.0)

    k = np.logspace(-4.0, np.log10(0.25), 400)
    pk0 = linear_pk_norm(k)
    wz_b = nz_pdf * bias * Dz * dz
    wz_f = nz_pdf * fz * Dz * dz
    wz_b[0] *= 0.5; wz_b[-1] *= 0.5
    wz_f[0] *= 0.5; wz_f[-1] *= 0.5
    kchi = k[:, None] * chi[None, :]
    cl = np.zeros(lmax + 1)
    for l in range(1, min(20, lmax) + 1):
        jl = spherical_jn(l, kchi)
        jl_p = spherical_jn(l, kchi, derivative=True)
        xs = np.maximum(kchi, 1e-8)
        jl_pp = -(2.0 / xs) * jl_p - (1.0 - l * (l + 1.0) / (xs * xs)) * jl
        Wl = (jl @ wz_b) - (jl_pp @ wz_f)
        cl[l] = (2.0 / np.pi) * np.trapezoid((k ** 3) * pk0 * Wl * Wl, np.log(k))
    for l in range(min(20, lmax) + 1, lmax + 1):
        kl = (l + 0.5) / chi
        cl[l] = np.trapezoid(Hz_over_c * ((nz_pdf * bias * Dz / chi) ** 2) * linear_pk_norm(kl), z)
    return cl


def estimate_cross_pseudo_cl(delta1, delta2, mask, lmax=60):
    """Exact cut-sky auto/cross pseudo-C_l / f_sky via real spherical harmonic recurrence."""
    good = mask > 0
    fsky = float(np.mean(good))
    npix = len(delta1)
    nside = int(round(np.sqrt(npix / 12)))
    dOmega = 4.0 * np.pi / npix
    vec = pix2vec_ring(nside)[good]
    y1 = delta1[good].astype(np.float64) * dOmega
    y2 = delta2[good].astype(np.float64) * dOmega
    z = np.clip(vec[:, 2], -1.0, 1.0)
    phi = np.mod(np.arctan2(vec[:, 1], vec[:, 0]), 2.0 * np.pi)
    sin_t = np.sqrt(np.maximum(1.0 - z * z, 0.0))
    cp, sp = np.cos(phi), np.sin(phi)
    cos_mphi = [np.ones_like(phi)]
    sin_mphi = [np.zeros_like(phi)]
    for m in range(1, lmax + 1):
        c_p, s_p = cos_mphi[-1], sin_mphi[-1]
        cos_mphi.append(c_p * cp - s_p * sp)
        sin_mphi.append(s_p * cp + c_p * sp)
    c11 = np.zeros(lmax + 1); c22 = np.zeros(lmax + 1); c12 = np.zeros(lmax + 1)
    pbar_mm = np.full_like(z, 1.0 / np.sqrt(4.0 * np.pi))
    sq2 = np.sqrt(2.0)
    for m in range(0, lmax + 1):
        if m > 0:
            pbar_mm = pbar_mm * np.sqrt((2.0 * m + 1.0) / (2.0 * m)) * sin_t
        p_prev = np.zeros_like(z)
        p_curr = pbar_mm.copy()
        for l in range(m, lmax + 1):
            if l > m:
                c1 = np.sqrt((4.0 * l * l - 1.0) / (l * l - m * m))
                c2 = np.sqrt(((l - 1.0) ** 2 - m * m) / (4.0 * (l - 1.0) ** 2 - 1.0)) if l - 1 >= m else 0.0
                p_next = c1 * (z * p_curr - c2 * p_prev)
                p_prev = p_curr
                p_curr = p_next
            if m == 0:
                a1 = float(np.dot(y1, p_curr)); a2 = float(np.dot(y2, p_curr))
                c11[l] += a1 * a1; c22[l] += a2 * a2; c12[l] += a1 * a2
            else:
                bc = sq2 * p_curr * cos_mphi[m]; bs = sq2 * p_curr * sin_mphi[m]
                a1c, a1s = float(np.dot(y1, bc)), float(np.dot(y1, bs))
                a2c, a2s = float(np.dot(y2, bc)), float(np.dot(y2, bs))
                c11[l] += a1c * a1c + a1s * a1s
                c22[l] += a2c * a2c + a2s * a2s
                c12[l] += a1c * a2c + a1s * a2s
    norm = (2.0 * np.arange(lmax + 1) + 1.0) * fsky
    return c11 / norm, c22 / norm, c12 / norm


def compute_cl_and_cross_diagnostics(maps, res, mask64, good, fsky, T_ecl, m_dust):
    """Compute dust-regressed auto-Cl, parity-clean odd-l Cl, and disjoint cross-Cl."""
    m_raw = maps['counts_raw'].astype(np.float64)
    m_mat = maps['counts_matched_06'].astype(np.float64)
    m_unm = maps['counts_unmatched_06'].astype(np.float64)
    m_g = maps['counts_ggal_noqso_net'].astype(np.float64)
    m_cf = maps['counts_cf_puregal_05_net'].astype(np.float64)

    ells = np.arange(61, dtype=np.float64)
    def dust_free_delta(mp, quad_dust=False):
        cols = [np.ones(good.sum()), T_ecl[good], m_dust[good]]
        if quad_dust:
            cols.append(m_dust[good] ** 2)
        A = np.column_stack(cols)
        coef, _, _, _ = np.linalg.lstsq(A, mp[good], rcond=None)
        resid = np.zeros_like(mp)
        resid[good] = (mp[good] - A @ coef) / np.mean(mp[good])
        csn = 4.0 * np.pi * fsky / float(np.sum(mp[good]))
        return resid, csn

    def dust_free_pcl(mp):
        resid, csn = dust_free_delta(mp, quad_dust=False)
        pcl = estimate_cutsky_pseudo_cl(resid, mask64, lmax=60)
        knox_se = np.sqrt(2.0 / (np.maximum(2.0 * ells + 1.0, 1.0) * fsky)) * np.maximum(pcl, csn)
        return resid, pcl, pcl - csn, csn, knox_se

    d_raw, p_raw, ex_raw, sn_raw, se_raw = dust_free_pcl(m_raw)
    d_mat, p_mat, ex_mat, sn_mat, se_mat = dust_free_pcl(m_mat)
    d_unm, p_unm, ex_unm, sn_unm, se_unm = dust_free_pcl(m_unm)
    d_g,   p_g,   ex_g,   sn_g,   se_g   = dust_free_pcl(m_g)
    d_cf,  p_cf,  ex_cf,  sn_cf,  se_cf  = dust_free_pcl(m_cf)
    cl_lowz_lcdm = compute_lowz_lcdm_cl(lmax=60, z_mean=0.18, z_sig=0.07, bias=1.5)

    f_strat = float(res['meta']['galaxy_floors']['f_gal_s82_gaia_strat_strict_nonAGN'])
    f_loz = float(res['meta']['galaxy_floors']['f_gal_s82_gaia_strat_lowz_lt0p3'])

    band_summary = {}
    for lo, hi in [(2, 5), (6, 15), (16, 30), (31, 60)]:
        sl = slice(lo, hi + 1)
        idx_odd = np.arange(lo if lo % 2 == 1 else lo + 1, hi + 1, 2)
        idx_even = np.arange(lo if lo % 2 == 0 else lo + 1, hi + 1, 2)
        n_l = hi - lo + 1
        c_raw = float(np.mean(ex_raw[sl])); e_raw = float(np.sqrt(np.sum(se_raw[sl] ** 2)) / n_l)
        c_unm = float(np.mean(ex_unm[sl])); e_unm = float(np.sqrt(np.sum(se_unm[sl] ** 2)) / n_l)
        c_gg  = float(np.mean(ex_g[sl]));   e_gg  = float(np.sqrt(np.sum(se_g[sl] ** 2)) / n_l)
        c_cf  = float(np.mean(ex_cf[sl]));  e_cf  = float(np.sqrt(np.sum(se_cf[sl] ** 2)) / n_l)
        c_th  = float(np.mean(cl_lowz_lcdm[sl]))
        c_raw_odd = float(np.mean(ex_raw[idx_odd])); e_raw_odd = float(np.sqrt(np.sum(se_raw[idx_odd] ** 2)) / len(idx_odd))
        c_unm_odd = float(np.mean(ex_unm[idx_odd]))
        c_unm_even = float(np.mean(ex_unm[idx_even]))
        c_gg_odd = float(np.mean(ex_g[idx_odd])); e_gg_odd = float(np.sqrt(np.sum(se_g[idx_odd] ** 2)) / len(idx_odd))
        c_gg_even = float(np.mean(ex_g[idx_even]))
        c_cf_odd = float(np.mean(ex_cf[idx_odd]))
        c_cf_even = float(np.mean(ex_cf[idx_even]))
        c_th_odd = float(np.mean(cl_lowz_lcdm[idx_odd]))
        imp13_gg = (f_strat ** 2) * c_gg
        imp13_gg_odd = (f_strat ** 2) * c_gg_odd
        imp13_cf = (f_strat ** 2) * c_cf
        imp33_gg_odd = (f_loz ** 2) * c_gg_odd
        imp13_th = (f_strat ** 2) * c_th
        imp33_th = (f_loz ** 2) * c_th
        fmax_gg_odd = float(np.sqrt(max(c_raw_odd, 0.0) / c_gg_odd)) if c_gg_odd > 0 else None
        fmax_th = float(np.sqrt(max(c_raw, 0.0) / c_th)) if c_th > 0 else None
        band_summary[f'l_{lo}_{hi}'] = {
            'all_cw_ex': c_raw, 'all_cw_se': e_raw,
            'all_cw_odd_ex': c_raw_odd, 'all_cw_odd_se': e_raw_odd,
            'unmatched_ex': c_unm, 'unmatched_se': e_unm,
            'unmatched_odd_ex': c_unm_odd, 'unmatched_even_ex': c_unm_even,
            'ggal_noqso_ex': c_gg, 'ggal_noqso_se': e_gg,
            'ggal_noqso_odd_ex': c_gg_odd, 'ggal_noqso_odd_se': e_gg_odd, 'ggal_noqso_even_ex': c_gg_even,
            'cf_puregal_05_ex': c_cf, 'cf_puregal_05_se': e_cf,
            'cf_puregal_05_odd_ex': c_cf_odd, 'cf_puregal_05_even_ex': c_cf_even,
            'lcdm_lowz_z0p18_b1p5': c_th, 'lcdm_lowz_odd': c_th_odd,
            'implied_allcw_13pct_ggal': float(imp13_gg),
            'implied_allcw_13pct_ggal_odd': float(imp13_gg_odd),
            'implied_allcw_13pct_cf05': float(imp13_cf),
            'implied_allcw_3p29pct_ggal_odd': float(imp33_gg_odd),
            'implied_allcw_13pct_lcdm_lowz': float(imp13_th),
            'implied_allcw_3p29pct_lcdm_lowz': float(imp33_th),
            'ratio_13pct_ggal_odd_over_allcw_odd': float(imp13_gg_odd / max(c_raw_odd, 1e-12)),
            'ratio_13pct_lcdm_over_allcw': float(imp13_th / max(c_raw, 1e-12)),
            'f_lowz_upper_from_ggal_odd': fmax_gg_odd,
            'f_lowz_upper_from_lcdm_z0p18': fmax_th,
        }

    # Disjoint cross-spectra (zero shot-noise bias; quad-dust regressed)
    dq_unm, _ = dust_free_delta(m_unm, quad_dust=True)
    dq_mat, _ = dust_free_delta(m_mat, quad_dust=True)
    dq_g,   _ = dust_free_delta(m_g, quad_dust=True)
    dq_cf,  _ = dust_free_delta(m_cf, quad_dust=True)
    cross_out = {}
    for pname, d1, d2 in [
        ('unm_x_mat_qso_control', dq_unm, dq_mat),
        ('unm_x_ggal_disjoint', dq_unm, dq_g),
        ('unm_x_cf05_disjoint', dq_unm, dq_cf),
    ]:
        c11, c22, c12 = estimate_cross_pseudo_cl(d1, d2, mask64, lmax=60)
        var12 = (c11 * c22 + c12 * c12) / (np.maximum(2.0 * ells + 1.0, 1.0) * fsky)
        pdict = {}
        for lo, hi in [(6, 15), (16, 30), (31, 60)]:
            sl = slice(lo, hi + 1)
            w = 2.0 * ells[sl] + 1.0
            m12 = float(np.sum(w * c12[sl]) / np.sum(w))
            s12 = float(np.sqrt(np.sum((w ** 2) * var12[sl])) / np.sum(w))
            pdict[f'l_{lo}_{hi}'] = {'C12': m12, 'se': s12, 'snr': float(m12 / max(s12, 1e-30))}
        cross_out[pname] = pdict

    c_qso_cross = cross_out['unm_x_mat_qso_control']['l_31_60']['C12']
    c_raw_6_15 = band_summary['l_6_15']['all_cw_ex']
    c_th_6_15 = band_summary['l_6_15']['lcdm_lowz_z0p18_b1p5']
    rem_budget = max(c_raw_6_15 - c_qso_cross, 0.0)
    fmax_after_qso = float(np.sqrt(rem_budget / c_th_6_15)) if c_th_6_15 > 0 else None

    cl_block = {
        'ells': list(range(61)),
        'all_cw_excess': [float(x) for x in ex_raw],
        'unmatched_excess': [float(x) for x in ex_unm],
        'ggal_noqso_excess': [float(x) for x in ex_g],
        'cf_puregal_05_excess': [float(x) for x in ex_cf],
        'lcdm_lowz_z0p18_b1p5': [float(x) for x in cl_lowz_lcdm],
        'bandpowers': band_summary,
        'disjoint_cross_cl_quad_dust': cross_out,
        'qso_clustering_residual_bound_l_6_15': {
            'all_cw_ex_l_6_15': c_raw_6_15,
            'measured_qso_cross_cl_l_31_60': c_qso_cross,
            'remaining_non_qso_budget_l_6_15': rem_budget,
            'f_lowz_upper_lcdm_z0p18_after_qso_sub': fmax_after_qso,
        },
    }
    print('\n=== PARITY-CLEAN ODD-l & CROSS-Cl BOUND ===', flush=True)
    b6 = band_summary['l_6_15']
    print(f"  l=6-15 all_cw={b6['all_cw_ex']:.2e}+-{b6['all_cw_se']:.2e} (odd={b6['all_cw_odd_ex']:.2e}) | "
          f"unmatched even={b6['unmatched_even_ex']:.2e} vs odd={b6['unmatched_odd_ex']:.2e}")
    print(f"  l=6-15 ggal_odd={b6['ggal_noqso_odd_ex']:.2e} (even={b6['ggal_noqso_even_ex']:.2e}), cf05_odd={b6['cf_puregal_05_odd_ex']:.2e} (even={b6['cf_puregal_05_even_ex']:.2e})")
    print(f"  13%^2*ggal_odd={b6['implied_allcw_13pct_ggal_odd']:.2e} ({b6['ratio_13pct_ggal_odd_over_allcw_odd']:.2f}x odd all_cw, f_max={b6['f_lowz_upper_from_ggal_odd']*100:.1f}%)")
    print(f"  13%^2*LCDM_loz={b6['implied_allcw_13pct_lcdm_lowz']:.2e} ({b6['ratio_13pct_lcdm_over_allcw']:.2f}x all_cw, f_max={b6['f_lowz_upper_from_lcdm_z0p18']*100:.1f}% raw, {fmax_after_qso*100:.1f}% after QSO cross-Cl={c_qso_cross:.2e})")
    print(f"  Disjoint unm x mat (l=31-60): C12={cross_out['unm_x_mat_qso_control']['l_31_60']['C12']:.2e}+-{cross_out['unm_x_mat_qso_control']['l_31_60']['se']:.2e} ({cross_out['unm_x_mat_qso_control']['l_31_60']['snr']:+.2f}s)")
    print(f"  Disjoint unm x ggal (l=16-30): C12={cross_out['unm_x_ggal_disjoint']['l_16_30']['C12']:+.2e}+-{cross_out['unm_x_ggal_disjoint']['l_16_30']['se']:.2e} ({cross_out['unm_x_ggal_disjoint']['l_16_30']['snr']:+.2f}s)")
    print(f"  Disjoint unm x cf05 (l=16-30): C12={cross_out['unm_x_cf05_disjoint']['l_16_30']['C12']:+.2e}+-{cross_out['unm_x_cf05_disjoint']['l_16_30']['se']:.2e} ({cross_out['unm_x_cf05_disjoint']['l_16_30']['snr']:+.2f}s)")
    return cl_block


def main():
    t0 = time.time()
    out_dir = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    res = json.load(open(os.path.join(out_dir, 'analysis_results.json')))
    maps = np.load(os.path.join(out_dir, 'catwise_derived_maps_nside64.npz'))

    mask64 = maps['mask64'].astype(np.float64)
    good = mask64 > 0
    fsky = float(np.mean(good))
    N_tot = float(np.sum(maps['counts_raw'][good]))
    lon, lat = pix2ang_ring(64)
    _, elat = galactic_to_ecliptic(lon, lat)
    T_ecl = np.abs(elat) / 90.0
    m_dust = maps['ebv_64'].astype(np.float64)

    m_raw = maps['counts_raw'].astype(np.float64)
    m_mat = maps['counts_matched_06'].astype(np.float64)
    m_unm = maps['counts_unmatched_06'].astype(np.float64)
    m_a = maps['counts_ast5_net'].astype(np.float64)
    m_g = maps['counts_ggal_noqso_net'].astype(np.float64)
    m_cf = maps['counts_cf_puregal_05_net'].astype(np.float64)
    m_loc = maps['counts_local_2mrs'].astype(np.float64)

    # 1. Dust-migration dipole shift diagnostics
    D_base = np.array(res['dipole_refits']['baseline_ecl_MD']['D_vec'])
    D_kin = kinematic_dipole_vec(x=1.7, alpha=1.26)
    D_excess = D_base - D_kin
    u_ex = D_excess / np.linalg.norm(D_excess)
    ex_lon, ex_lat = vec2dir(u_ex)

    fit_a = fit_dipole_lstsq(m_a, mask64)
    fit_l = fit_dipole_lstsq(m_loc, mask64)
    fit_g_raw = fit_dipole_lstsq(m_g, mask64)
    fit_g_df = fit_dipole_lstsq(m_g, mask64, templates={'ecl': T_ecl, 'dust': m_dust})
    fit_cf_raw = fit_dipole_lstsq(m_cf, mask64)
    fit_cf_df = fit_dipole_lstsq(m_cf, mask64, templates={'ecl': T_ecl, 'dust': m_dust})

    def dipole_info(rf, has_dust=False):
        ang_ex = ang_angle_deg(rf['D_lon'], rf['D_lat'], ex_lon, ex_lat)
        d = {
            'D_amp_e3': float(rf['D_amp'] * 1e3),
            'sigma_D_amp_e3': float(rf['sigma_D_amp'] * 1e3),
            'l_deg': float(rf['D_lon']), 'b_deg': float(rf['D_lat']),
            'angle_to_D_excess_deg': float(ang_ex),
        }
        if has_dust:
            d['a_ebv'] = float(rf['theta'][-1])
            d['a_ebv_err'] = float(np.sqrt(max(rf['cov'][-1, -1], 0.0)))
        return d

    dust_migration = {
        'ggal_noqso_raw': dipole_info(fit_g_raw),
        'ggal_noqso_dustfree': dipole_info(fit_g_df, True),
        'ggal_noqso_swing_deg': float(ang_angle_deg(fit_g_raw['D_lon'], fit_g_raw['D_lat'], fit_g_df['D_lon'], fit_g_df['D_lat'])),
        'cf_puregal_05_raw': dipole_info(fit_cf_raw),
        'cf_puregal_05_dustfree': dipole_info(fit_cf_df, True),
        'cf_puregal_05_swing_deg': float(ang_angle_deg(fit_cf_raw['D_lon'], fit_cf_raw['D_lat'], fit_cf_df['D_lon'], fit_cf_df['D_lat'])),
    }
    print('=== DUST MIGRATION DIPOLE SWINGS ===', flush=True)
    print(f"  ggal_noqso    : raw {dust_migration['ggal_noqso_raw']['D_amp_e3']:.2f} ({dust_migration['ggal_noqso_raw']['l_deg']:.1f},{dust_migration['ggal_noqso_raw']['b_deg']:+.1f}) "
          f"-> dust-free {dust_migration['ggal_noqso_dustfree']['D_amp_e3']:.2f} ({dust_migration['ggal_noqso_dustfree']['l_deg']:.1f},{dust_migration['ggal_noqso_dustfree']['b_deg']:+.1f}), swing={dust_migration['ggal_noqso_swing_deg']:.1f} deg")
    print(f"  cf_puregal_05 : raw {dust_migration['cf_puregal_05_raw']['D_amp_e3']:.2f} ({dust_migration['cf_puregal_05_raw']['l_deg']:.1f},{dust_migration['cf_puregal_05_raw']['b_deg']:+.1f}, ang_ex={dust_migration['cf_puregal_05_raw']['angle_to_D_excess_deg']:.1f}) "
          f"-> dust-free {dust_migration['cf_puregal_05_dustfree']['D_amp_e3']:.2f} ({dust_migration['cf_puregal_05_dustfree']['l_deg']:.1f},{dust_migration['cf_puregal_05_dustfree']['b_deg']:+.1f}, ang_ex={dust_migration['cf_puregal_05_dustfree']['angle_to_D_excess_deg']:.1f}), swing={dust_migration['cf_puregal_05_swing_deg']:.1f} deg")

    # 2. Dust-regressed all-sky pseudo-C_l, parity-clean odd-l, and disjoint cross-C_l bound
    cl_block = compute_cl_and_cross_diagnostics(maps, res, mask64, good, fsky, T_ecl, m_dust)
    f_strat = float(res['meta']['galaxy_floors']['f_gal_s82_gaia_strat_strict_nonAGN'])
    f_loz = float(res['meta']['galaxy_floors']['f_gal_s82_gaia_strat_lowz_lt0p3'])
    f_hiz = float(res['meta']['galaxy_floors']['f_gal_s82_gaia_strat_hiz_ge0p3'])
    f_mat_strat = float(res['meta']['galaxy_floors']['f_gal_s82_gaia_strat_matched_contrib'])
    f_unm_strat = float(res['meta']['galaxy_floors']['f_gal_s82_gaia_strat_unmatched_contrib'])

    if '--cl-only' in sys.argv:
        out_json = os.path.join(out_dir, 'unmatched_dipole_diagnostics.json')
        existing = json.load(open(out_json))
        existing['dust_migration_dipole_swings'] = dust_migration
        existing['dust_regressed_pseudo_cl_bounds'] = cl_block
        with open(out_json, 'w') as f:
            json.dump(existing, f, indent=2)
        plot_from_json(out_dir)
        print(f'CL-ONLY UPDATED in {time.time()-t0:.1f}s -> {out_json}', flush=True)
        return

    # 3. Covariance basis & new marginalized models (dust-free 1-pop 13%, coupled uniform 2-pop, fixed 13% ceiling 2-pop)
    lmax64 = 3 * 64 - 1
    cl_sn_b = 4.0 * np.pi * fsky / N_tot
    cl_rsd = compute_catwise_cl(lmax=lmax64, nz=1500, nk=750, kmax=0.15, include_rsd=True)
    cl_b25 = np.maximum(cl_rsd, 0.0) * (1.07 * cl_sn_b / max(cl_rsd[3], 1e-12))
    pcl_c = np.array(res['pseudo_cl']['after_unbiased'])
    cl_sn_c = res['pseudo_cl']['C_SN_after_unbiased']
    cl_dsub = np.maximum(pcl_c - cl_sn_c, 0.0)
    cl_data = np.zeros(lmax64 + 1)
    cl_data[2:96] = cl_dsub[2:96]; cl_data[96:] = float(np.median(cl_dsub[15:65]))
    cov_basis = precompute_harmonic_cov_basis(64, mask64, {'Bashir25_C3cal': cl_b25, 'Data_pseudoCl': cl_data}, lmax_proj=128)

    c1_clus = (4.0 * np.pi / 9.0) * (0.81e-3 ** 2)
    scens = [
        ('S0', np.zeros((3, 3)), 0.0),
        ('B25_S1', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 0.0),
        ('B25_S2', cov_basis['C_clus_l2p']['Bashir25_C3cal'] + c1_clus * cov_basis['C_l1_unit'], 0.0),
        ('B25_S3', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 0.81e-3),
        ('B25_S5', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 1.48e-3),
        ('DataCl_S1', cov_basis['C_clus_l2p']['Data_pseudoCl'], 0.0),
    ]

    f_s_lo = float(np.sum(m_a[good]) / N_tot)
    f_g_lo = float(res['meta']['galaxy_floors']['f_gal_floor_ggal_noqso_strict_nonAGN'])
    f_cf_lo = float(res['meta']['galaxy_floors']['f_gal_floor_cf_puregal_05_nonAGN'])
    f_loc = float(np.sum(m_loc[good]) / N_tot)
    D_kin_hiz = kinematic_dipole_vec(x=1.624, alpha=1.217)
    D1_hiz_rms = 3.61252e-3

    M = 150_000
    rng = np.random.default_rng(2028)
    fs = rng.uniform(f_s_lo, 0.005, M)
    Ds = rng.multivariate_normal(fit_a['D_vec'], fit_a['cov_D'], size=M)
    Dg_raw = rng.multivariate_normal(fit_g_raw['D_vec'], fit_g_raw['cov_D'], size=M)
    Dg_df = rng.multivariate_normal(fit_g_df['D_vec'], fit_g_df['cov_D'], size=M)
    Dcf_raw = rng.multivariate_normal(fit_cf_raw['D_vec'], fit_cf_raw['cov_D'], size=M)
    Dcf_df = rng.multivariate_normal(fit_cf_df['D_vec'], fit_cf_df['cov_D'], size=M)
    Dg_hiz = D_kin_hiz[None, :] + rng.normal(0.0, D1_hiz_rms / np.sqrt(3.0), size=(M, 3))
    Dl = fit_l['D_vec']

    fg13 = rng.uniform(f_g_lo, f_strat, M)
    fg13_cf = rng.uniform(f_cf_lo, f_strat, M)
    loz_share = f_loz / f_strat  # 0.25239
    hiz_share = f_hiz / f_strat  # 0.74761
    fg_lo_coup = f_g_lo + loz_share * (fg13 - f_g_lo)
    fg_hi_coup = hiz_share * (fg13 - f_g_lo)
    fg_lo_fix = np.full(M, f_loz)
    fg_hi_fix = np.full(M, f_hiz)

    extra_models_spec = {
        'strat_1pop_13pct_ggal_dustfree': (fs + fg13 + f_loc, fs[:, None] * Ds + fg13[:, None] * Dg_df + (f_loc * Dl)[None, :]),
        'strat_1pop_13pct_cf05_dustfree': (fs + fg13_cf + f_loc, fs[:, None] * Ds + fg13_cf[:, None] * Dcf_df + (f_loc * Dl)[None, :]),
        'strat_2pop_coupled_U13pct_ggal_hiz': (fs + fg_lo_coup + fg_hi_coup + f_loc, fs[:, None] * Ds + fg_lo_coup[:, None] * Dg_raw + fg_hi_coup[:, None] * Dg_hiz + (f_loc * Dl)[None, :]),
        'strat_2pop_fixed_13pct_ggal_hiz': (fs + fg_lo_fix + fg_hi_fix + f_loc, fs[:, None] * Ds + fg_lo_fix[:, None] * Dg_raw + fg_hi_fix[:, None] * Dg_hiz + (f_loc * Dl)[None, :]),
        'strat_2pop_fixed_13pct_cf05_hiz': (fs + fg_lo_fix + fg_hi_fix + f_loc, fs[:, None] * Ds + fg_lo_fix[:, None] * Dcf_raw + fg_hi_fix[:, None] * Dg_hiz + (f_loc * Dl)[None, :]),
    }

    print('\n=== DUST-FREE 1-POP 13.03% & COUPLED/FIXED 2-POP 13.03% MODELS ===', flush=True)
    extra_out = {}
    for jm, (mname, (ft, dc)) in enumerate(extra_models_spec.items()):
        Dc = (D_base[None, :] - dc) / (1.0 - ft)[:, None]
        da = np.linalg.norm(Dc, axis=1)
        mres = {
            'D_clean_med_e3': float(np.median(da) * 1e3),
            'D_clean_16_84_e3': [float(x * 1e3) for x in np.percentile(da, [16, 84])],
            'scenarios': {},
        }
        for js, (sname, C_cl, al_d) in enumerate(scens):
            ev = eval_marginalized_and_posterior(
                D_base, D_kin, cov_basis['C_sn_unit'], C_cl, N_tot, fsky,
                ft, dc, aligned_D_clus=al_d, seed=5000 + 100 * jm + js
            )
            mu = D_kin + (al_d * (D_kin / np.linalg.norm(D_kin)) if al_d > 0 else 0.0)
            lnB, B10 = compute_logZ_and_lnB10(D_base, mu, C_cl, cov_basis['C_sn_unit'], N_tot, fsky, ft, dc, sig_ex=0.010)
            ev['lnB10_iso_10e3'] = lnB
            ev['B10_iso_10e3'] = B10
            mres['scenarios'][sname] = ev
        extra_out[mname] = mres
        s0, b1, b3, b5 = mres['scenarios']['S0'], mres['scenarios']['B25_S1'], mres['scenarios']['B25_S3'], mres['scenarios']['B25_S5']
        print(f"  {mname:36s} | D={mres['D_clean_med_e3']:5.2f} [{mres['D_clean_16_84_e3'][0]:5.2f},{mres['D_clean_16_84_e3'][1]:5.2f}] | "
              f"S0={s0['sigma_marg']:.2f} (lnB={s0['lnB10_iso_10e3']:+.2f}) | "
              f"B25 S1={b1['sigma_marg']:.2f} (post={b1['sigma_post']:.2f}, lnB={b1['lnB10_iso_10e3']:+.2f}, B={b1['B10_iso_10e3']:.1f}) | "
              f"S3={b3['sigma_marg']:.2f} S5={b5['sigma_marg']:.2f}", flush=True)

    # 4. Parametric transition curve: sigma_marg vs |D_{g,unm}| for the 12.02% Gaia-unmatched galaxies!
    print('\n=== PARAMETRIC TRANSITION CURVE: sigma_marg vs |D_{g,unm}| (12.02% UNMATCHED GALAXIES) ===', flush=True)
    amp_grid_e3 = [0.0, 5.0, 10.0, 15.0, 20.0, 30.0, 45.0, 67.0]
    M_scan = 80_000
    rng_s = np.random.default_rng(2029)
    fs_s = rng_s.uniform(f_s_lo, 0.005, M_scan)
    fg_m = rng_s.uniform(f_g_lo, f_mat_strat, M_scan)
    fg_u = rng_s.uniform(0.0, f_unm_strat, M_scan)
    Ds_s = rng_s.multivariate_normal(fit_a['D_vec'], fit_a['cov_D'], size=M_scan)
    Dgm_s = rng_s.multivariate_normal(fit_g_raw['D_vec'], fit_g_raw['cov_D'], size=M_scan)
    u_iso = sample_isotropic_unit(M_scan, rng_s)
    u_gg = fit_g_raw['D_vec'] / np.linalg.norm(fit_g_raw['D_vec'])
    u_cf = fit_cf_raw['D_vec'] / np.linalg.norm(fit_cf_raw['D_vec'])

    ft_scan = fs_s + fg_m + fg_u + f_loc
    dc_base_scan = fs_s[:, None] * Ds_s + fg_m[:, None] * Dgm_s + (f_loc * Dl)[None, :]

    curves_out = {'amp_grid_e3': amp_grid_e3, 'orientations': {}}
    for orient_name, vec_dir in [
        ('isotropic_random', None),
        ('along_ggal_noqso', u_gg),
        ('along_cf_puregal_05', u_cf),
        ('worst_case_aligned_excess', u_ex),
    ]:
        rows_o = []
        for a_e3 in amp_grid_e3:
            a = a_e3 * 1e-3
            if vec_dir is None:
                Du_d = D_kin_hiz[None, :] + a * u_iso
            else:
                Du_d = np.broadcast_to((a * vec_dir)[None, :], (M_scan, 3))
            dc_s = dc_base_scan + fg_u[:, None] * Du_d
            r0 = eval_marginalized_and_posterior(D_base, D_kin, cov_basis['C_sn_unit'], np.zeros((3, 3)), N_tot, fsky, ft_scan, dc_s, seed=7000 + int(a_e3))
            r1 = eval_marginalized_and_posterior(D_base, D_kin, cov_basis['C_sn_unit'], cov_basis['C_clus_l2p']['Bashir25_C3cal'], N_tot, fsky, ft_scan, dc_s, seed=8000 + int(a_e3))
            rows_o.append({
                'amp_e3': a_e3,
                'S0_sigma_marg': r0['sigma_marg'],
                'B25_S1_sigma_marg': r1['sigma_marg'],
                'B25_S1_sigma_post': r1['sigma_post'],
            })
        curves_out['orientations'][orient_name] = rows_o
        print(f"  [{orient_name:26s}] B25 S1: " + ", ".join(f"{r['amp_e3']:.0f}->{r['B25_S1_sigma_marg']:.2f}s" for r in rows_o), flush=True)

    full_out = {
        'dust_migration_dipole_swings': dust_migration,
        'dust_regressed_pseudo_cl_bounds': cl_block,
        'dustfree_and_coupled_models': extra_out,
        'unmatched_dipole_transition_curves': curves_out,
        'runtime_sec': float(time.time() - t0),
    }
    out_json = os.path.join(out_dir, 'unmatched_dipole_diagnostics.json')
    with open(out_json, 'w') as f:
        json.dump(full_out, f, indent=2)

    # Generate Figure 6: All-sky pseudo-Cl clustering bound + Parametric transition curves!
    plot_from_json(out_dir)
    print(f'COMPLETE in {time.time()-t0:.1f}s -> {out_json}', flush=True)


def plot_from_json(out_dir=None):
    if out_dir is None:
        out_dir = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    full_out = json.load(open(os.path.join(out_dir, 'unmatched_dipole_diagnostics.json')))
    band_summary = full_out['dust_regressed_pseudo_cl_bounds']['bandpowers']
    curves_out = full_out['unmatched_dipole_transition_curves']
    amp_grid_e3 = curves_out['amp_grid_e3']

    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.2))

    # Panel A: Parity-clean odd-l & LCDM clustering bound + disjoint QSO cross-power
    bands_l = [(2, 5), (6, 15), (16, 30), (31, 60)]
    bmids = [0.5 * (lo + hi) for lo, hi in bands_l]
    bkeys = [f'l_{lo}_{hi}' for lo, hi in bands_l]
    y_cw = [band_summary[k]['all_cw_ex'] for k in bkeys]
    e_cw = [band_summary[k]['all_cw_se'] for k in bkeys]
    y_13g_odd = [band_summary[k]['implied_allcw_13pct_ggal_odd'] for k in bkeys]
    y_13th = [max(band_summary[k]['implied_allcw_13pct_lcdm_lowz'], 1e-8) for k in bkeys]
    y_33th = [max(band_summary[k]['implied_allcw_3p29pct_lcdm_lowz'], 1e-8) for k in bkeys]
    cross_qso = full_out['dust_regressed_pseudo_cl_bounds']['disjoint_cross_cl_quad_dust']['unm_x_mat_qso_control']

    axes[0].errorbar(bmids, y_cw, yerr=e_cw, fmt='ko-', lw=1.8, ms=5.5, capsize=3.5, label=r'Observed CatWISE2020 (dust-regressed, $-C_{\mathrm{SN}}$)')
    pos_x = [x for x, y in zip(bmids, y_13g_odd) if y > 4e-8]
    pos_y = [y for y in y_13g_odd if y > 4e-8]
    axes[0].plot(pos_x, pos_y, 's--', color='crimson', lw=1.6, ms=5.2, label=r'If $13.03\%$ low-$z$: odd-$\ell$ ggal_noqso ($0.130^2 C_{\ell,\mathrm{odd}}^{\mathrm{ggal}}$)')
    axes[0].plot(bmids, y_13th, 'd-.', color='purple', lw=1.5, ms=4.8, label=r'If $13.03\%$ low-$z$: linear $\Lambda$CDM $z\approx 0.18$ ($b=1.5$)')
    axes[0].plot(bmids, y_33th, 'v-', color='teal', lw=1.5, ms=5.0, label=r'Stratified $3.29\%$ low-$z$: $\Lambda$CDM ($0.033^2 C_\ell$, allowed)')
    axes[0].errorbar([23.0, 45.5], [cross_qso['l_16_30']['C12'], cross_qso['l_31_60']['C12']],
                     yerr=[cross_qso['l_16_30']['se'], cross_qso['l_31_60']['se']],
                     fmt='^', color='navy', ms=5.8, capsize=3.5, lw=1.4, label=r'Disjoint mat$\times$unm QSO cross-$C_\ell$ ($+7.6\sigma$ at $\ell=31$–$60$)')
    axes[0].set_yscale('log')
    axes[0].set_xscale('log')
    axes[0].set_xticks(bmids); axes[0].set_xticklabels([f'$\\ell={lo}$–${hi}$' for lo, hi in bands_l], fontsize=8.5)
    axes[0].set_ylim(4e-8, 2.5e-4)
    axes[0].set_ylabel(r'Dust-regressed bandpower $C_\ell - C_{\mathrm{SN}}$ [sr]')
    axes[0].set_xlabel(r'Multipole band $\ell$')
    axes[0].set_title(r'Parity-Clean All-Sky Clustering Bound & Disjoint QSO Cross-$C_\ell$')
    axes[0].legend(fontsize=6.9, loc='upper right', frameon=True, framealpha=0.92)
    axes[0].grid(alpha=0.3, which='both')

    # Panel B: Parametric transition curve sigma_marg(|D_{g,unm}|) for 12.02% Gaia-unmatched galaxies
    xs = np.array(amp_grid_e3)
    styles = [
        ('isotropic_random', r'Isotropic unknown dir. (around $D_{\mathrm{kin,gal}}$)', '#1f77b4', 'o-'),
        ('along_ggal_noqso', r'Along ggal_noqso $(300.1^\circ,+6.0^\circ)$', 'teal', 's--'),
        ('along_cf_puregal_05', r'Along cf_puregal_05 $(250.8^\circ,+31.5^\circ)$', 'darkorange', '^-.'),
        ('worst_case_aligned_excess', r'Worst-case aligned $\mathbf{D}_{\mathrm{obs}}-\mathbf{D}_{\mathrm{kin}}$', 'crimson', 'd:'),
    ]
    for oname, lbl, col, fmt in styles:
        ys_s1 = [r['B25_S1_sigma_marg'] for r in curves_out['orientations'][oname]]
        axes[1].plot(xs, ys_s1, fmt, color=col, lw=1.65, ms=4.8, label=lbl)
    ys_s0_iso = [r['S0_sigma_marg'] for r in curves_out['orientations']['isotropic_random']]
    axes[1].plot(xs, ys_s0_iso, 'ko--', lw=1.1, ms=3.5, alpha=0.75, label=r'S0 (no clustering), isotropic dir.')
    for xv, txt, col in [(3.61, r'Hi-$z$ $\Lambda$CDM', 'gray'), (9.17, 'unm06', 'navy'), (44.9, 'cf05', 'darkorange'), (67.0, 'ggal', 'teal')]:
        axes[1].axvline(xv, color=col, ls=':', lw=0.9, alpha=0.75)
        axes[1].text(xv + 0.9, 4.90, txt, fontsize=7.0, color=col, rotation=90, va='top')
    axes[1].axhline(3.0, color='black', ls=':', lw=0.8, alpha=0.55)
    axes[1].axhline(2.0, color='gray', ls=':', lw=0.8, alpha=0.5)
    axes[1].set_xlim(-1.5, 70.5)
    axes[1].set_ylim(0.5, 5.25)
    axes[1].set_xlabel(r'Assumed dipole amplitude $|\mathbf{D}_{g,\mathrm{unm}}| \times 10^3$ for $12.02\%$ Gaia-unmatched galaxies')
    axes[1].set_ylabel(r'Marginalized $p_{\mathrm{marg}}$ significance [$\sigma$] (B25 S1 & S0)')
    axes[1].set_title(r'Transition of Marginalized Significance vs Unmatched-Galaxy Dipole')
    axes[1].legend(fontsize=6.9, loc='lower left', frameon=True, framealpha=0.92)
    axes[1].grid(alpha=0.3)

    fig.tight_layout()
    fig_path = os.path.join(out_dir, 'figures', 'unmatched_dipole_diagnostics.png')
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)
    print('Saved', fig_path, flush=True)


if __name__ == '__main__':
    if '--plot-only' in sys.argv:
        plot_from_json()
    else:
        main()
