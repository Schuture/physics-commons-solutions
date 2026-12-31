"""
End-to-end non-Gaussian pixel-space lognormal (`FLASK`-style) mock validation
and exact statistic-free marginalized Bayes Factor analysis for PC-006489.

Runs completely offline using only the derived maps and JSONs in `submission/`:
  1. Exact cut-sky pixel-space lognormal + Poisson + kinematic + ecliptic-refit
     mocks on `mask64` (N_side=64, lmax=128):
       - Converts target clustering spectrum C_l (LCDM_RSD, Bashir25_C3cal) into
         exact Gaussian C_l^g via Gauss-Legendre Legendre transform:
           xi(mu) -> xi_g(mu) = ln(1 + xi(mu)) -> C_l^g.
       - Synthesizes full-sky Gaussian fields via exact iso-latitude ring
         spherical harmonic synthesis, transforms to strictly positive lognormal
         overdensities delta_LN = exp(g - sigma_g^2 / 2) - 1, applies the exact
         CatWISE2020 ecliptic ramp and CMB kinematic dipole, draws discrete
         Poisson counts (N_tot = 1,358,734), and compares BOTH fixed-weight and
         per-mock ecliptic-re-fitted M+D dipole covariances & tail probabilities
         against the analytic harmonic-projection engine.
  2. Direct pixel-space contaminant-injection test:
       - Injects Poisson-sampled stellar + galaxy + local contaminant count maps
         into lognormal B25_S1 quasar mocks under the fiducial prior, re-fits
         ecliptic weights per mock, and verifies the linear vector-mixture
         formula and marginalized probabilities at the map level.
  3. Exact statistic-free marginalized Bayes Factors (ln B_10) across all 8
     hierarchical contamination models (H0 x pi(theta) vs H1 x pi(theta)),
     evaluating both isotropic excess-dipole priors D_ex ~ N(0, sigma_ex^2 I)
     and collinear amplitude-scaling priors D_q = kappa * D_kin, kappa ~ U(0, 5).

Writes `submission/lognormal_and_bayes_results.json`.
"""
import os, sys, json, time
import numpy as np
from numpy.polynomial.legendre import leggauss, legval
from scipy.stats import chi2

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from healpix_utils import (
    pix2ang_ring, pix2vec_ring, galactic_to_ecliptic, fit_dipole_lstsq,
    CMB_BETA,
)
from bashir_sims import (
    compute_catwise_cl, kinematic_dipole_vec, p_to_sigma,
    sample_dipole_pvalues, estimate_cutsky_pseudo_cl,
)
from run_full_analysis import precompute_harmonic_cov_basis


def cl_to_lognormal_clg(cl_target, lmax):
    """
    Exact FLASK-style lognormal transform (Xavier, Abdalla & Joachimi 2016):
      xi(mu) = sum_{l=0}^{lmax} (2l+1)/(4pi) C_l P_l(mu)
      xi_g(mu) = ln(1 + xi(mu))
      C_l^g = 2pi int_{-1}^{1} xi_g(mu) P_l(mu) dmu
    using exact Gauss-Legendre quadrature (N_GL = 2*lmax + 16).
    """
    cl = np.zeros(lmax + 1, dtype=np.float64)
    n_copy = min(len(cl_target), lmax + 1)
    cl[:n_copy] = np.maximum(cl_target[:n_copy], 0.0)
    n_gl = 2 * lmax + 16
    mu, w = leggauss(n_gl)
    ells = np.arange(lmax + 1, dtype=np.float64)
    # Build Legendre polynomials P_l(mu) via three-term recurrence: shape (lmax+1, n_gl)
    P = np.zeros((lmax + 1, n_gl), dtype=np.float64)
    P[0] = 1.0
    if lmax >= 1:
        P[1] = mu
    for l in range(2, lmax + 1):
        P[l] = ((2 * l - 1) * mu * P[l - 1] - (l - 1) * P[l - 2]) / l
    xi = ((2.0 * ells + 1.0) / (4.0 * np.pi) * cl) @ P
    min_1pxi = float(np.min(1.0 + xi))
    if min_1pxi <= 0.0:
        raise ValueError(f'1 + xi(mu) <= 0 (min={min_1pxi}); target C_l not lognormal-realizable')
    xi_g = np.log1p(xi)
    cl_g = 2.0 * np.pi * (P @ (w * xi_g))
    cl_g_clipped = np.maximum(cl_g, 0.0)
    # Reconstruct realized lognormal C_l for exact self-check
    xi_g_rec = ((2.0 * ells + 1.0) / (4.0 * np.pi) * cl_g_clipped) @ P
    xi_ln_rec = np.expm1(xi_g_rec)
    cl_ln_rec = 2.0 * np.pi * (P @ (w * xi_ln_rec))
    sigma_g2 = float(np.sum((2.0 * ells + 1.0) / (4.0 * np.pi) * cl_g_clipped))
    sigma_d2 = float(np.sum((2.0 * ells + 1.0) / (4.0 * np.pi) * cl))
    max_rel_err = float(np.max(np.abs(cl_ln_rec[2:] - cl[2:]) / np.maximum(cl[2:], 1e-12)))
    return cl_g_clipped, sigma_g2, sigma_d2, max_rel_err


class FastCutSkySynthesizer:
    """
    Exact iso-latitude ring spherical harmonic synthesizer for masked HEALPix maps.
    Computes g(n_p) = sum_{l=0}^{lmax} [ a_{l0} Pbar_{l0}(z)
                       + sqrt(2) sum_{m=1}^{l} Pbar_{lm}(z) (Re(a_lm) cos m phi - Im(a_lm) sin m phi) ]
    (where Re(a_lm), Im(a_lm) ~ N(0, C_l / 2) for m > 0 and a_{l0} ~ N(0, C_l) for m = 0,
    guaranteeing exact isotropic variance E[g(n)^2] = sum (2l+1)/(4pi) C_l).
    Exploits HEALPix RING iso-latitude symmetry: only ~130 unique z-rings on |b|>=30 deg.
    """
    def __init__(self, nside, mask, lmax):
        self.nside = nside
        self.lmax = lmax
        self.good_idx = np.where(mask > 0)[0]
        lon_deg, lat_deg = pix2ang_ring(nside, self.good_idx)
        theta = np.deg2rad(90.0 - lat_deg)
        phi = np.deg2rad(lon_deg)
        z_pix = np.cos(theta)

        # Group unmasked pixels by unique ring latitude (exact within 1e-12)
        z_round = np.round(z_pix, 12)
        uniq_z, inv = np.unique(z_round, return_inverse=True)
        self.n_rings = len(uniq_z)
        self.n_pix = len(self.good_idx)
        self.inv = inv
        self.phi = phi

        z_r = uniq_z
        sin_r = np.sqrt(np.maximum(0.0, 1.0 - z_r * z_r))

        # Precompute Pbar_lm(z_r) for each m=0..lmax: list of arrays (n_rings, lmax - m + 1)
        self.Pbar_by_m = []
        pbar_mm = np.full_like(z_r, 1.0 / np.sqrt(4.0 * np.pi))
        for m in range(0, lmax + 1):
            if m > 0:
                pbar_mm = pbar_mm * np.sqrt((2.0 * m + 1.0) / (2.0 * m)) * sin_r
            mat = np.empty((self.n_rings, lmax - m + 1), dtype=np.float64)
            p_prev = np.zeros_like(z_r)
            p_curr = pbar_mm.copy()
            mat[:, 0] = p_curr
            for l in range(m + 1, lmax + 1):
                c1 = np.sqrt((4.0 * l * l - 1.0) / (l * l - m * m))
                c2 = np.sqrt(((l - 1.0) ** 2 - m * m) / (4.0 * (l - 1.0) ** 2 - 1.0)) if l - 1 >= m else 0.0
                p_next = c1 * (z_r * p_curr - c2 * p_prev)
                p_prev = p_curr
                p_curr = p_next
                mat[:, l - m] = p_curr
            self.Pbar_by_m.append(mat)

        # Group pixels per ring for fast azimuthal synthesis
        order = np.argsort(inv, kind='mergesort')
        self.order = order
        self.inv_order = np.empty_like(order)
        self.inv_order[order] = np.arange(self.n_pix)
        counts = np.bincount(inv, minlength=self.n_rings)
        self.ring_starts = np.concatenate([[0], np.cumsum(counts)])
        # Precompute cos(m phi) and sin(m phi) per ring: shape (m_max+1, n_pix_in_ring)
        self.ring_cos = []
        self.ring_sin = []
        ms = np.arange(1, lmax + 1, dtype=np.float64)[:, None]
        for r in range(self.n_rings):
            s0, s1 = self.ring_starts[r], self.ring_starts[r + 1]
            ph_r = phi[order[s0:s1]][None, :]
            self.ring_cos.append(np.cos(ms * ph_r))  # (lmax, n_r)
            self.ring_sin.append(np.sin(ms * ph_r))  # (lmax, n_r)

    def synthesize_batch(self, cl, batch_size, rng):
        """Synthesize `batch_size` isotropic Gaussian maps on unmasked pixels: shape (batch_size, n_pix)."""
        cl = np.asarray(cl, dtype=np.float64)
        lmax = self.lmax
        sd = np.sqrt(np.maximum(cl[:lmax + 1], 0.0))

        # Ring harmonic coefficients:
        # F0: (batch_size, n_rings)
        # Fc, Fs: (batch_size, n_rings, lmax) for m=1..lmax (already scaled by sqrt(2))
        a0 = rng.standard_normal((batch_size, lmax + 1)) * sd[None, :]
        F0 = a0 @ self.Pbar_by_m[0].T  # (B, n_rings)

        Fc = np.empty((batch_size, self.n_rings, lmax), dtype=np.float64)
        Fs = np.empty((batch_size, self.n_rings, lmax), dtype=np.float64)
        # For m >= 1: real orthonormal harmonics are Y_lm^{cos,sin} = sqrt(2) * Pbar_lm * {cos,sin}(m phi),
        # each with mode variance C_l, so (sqrt(2) * a_{lm}^{cos,sin}) ~ N(0, 2 C_l)!
        sq2 = np.sqrt(2.0)
        for m in range(1, lmax + 1):
            sd_m = sq2 * sd[m:]
            n_l = lmax - m + 1
            ar = rng.standard_normal((batch_size, n_l)) * sd_m[None, :]
            ai = rng.standard_normal((batch_size, n_l)) * sd_m[None, :]
            PmT = self.Pbar_by_m[m].T  # (n_l, n_rings)
            Fc[:, :, m - 1] = ar @ PmT
            Fs[:, :, m - 1] = ai @ PmT

        out_ord = np.empty((batch_size, self.n_pix), dtype=np.float64)
        for r in range(self.n_rings):
            s0, s1 = self.ring_starts[r], self.ring_starts[r + 1]
            # (B, lmax) @ (lmax, n_r) -> (B, n_r)
            out_ord[:, s0:s1] = (
                F0[:, r:r + 1]
                + Fc[:, r, :] @ self.ring_cos[r]
                + Fs[:, r, :] @ self.ring_sin[r]
            )
        return out_ord[:, self.inv_order]


def run_lognormal_mock_validation(maps, res, cl_rsd, cl_b25, cov_basis, n_sims=6000, lmax_sim=128):
    """
    Validate harmonic-projection covariance & tail probabilities against exact
    cut-sky pixel-space lognormal + Poisson + kinematic + ecliptic-refit mocks.
    """
    t0 = time.time()
    mask64 = maps['mask64'].astype(np.float64)
    good = mask64 > 0
    npix_good = int(np.sum(good))
    fsky = float(np.mean(good))
    counts_raw = maps['counts_raw'][good].astype(np.float64)
    N_tot = float(np.sum(counts_raw))
    w_ecl_true = maps['w_ecl'][good].astype(np.float64)

    # Pixel unit vectors & ecliptic latitudes for unmasked pixels
    vecs = pix2vec_ring(64)[good]  # (npix_good, 3)
    lon_g, lat_g = pix2ang_ring(64, np.where(good)[0])
    _, elat_g = galactic_to_ecliptic(lon_g, lat_g)
    abs_elat = np.abs(elat_g)
    pix_area_deg2 = 41252.96125 / len(mask64)

    # Precompute fast linear least-squares operators on unmasked pixels:
    # 1. Ecliptic linear regression: dens = a + b * |elat| -> E_proj = (E^T E)^{-1} E^T
    E_mat = np.column_stack([np.ones(npix_good), abs_elat])
    E_proj = np.linalg.pinv(E_mat)  # (2, npix_good)

    # 2. M+D dipole regression: y = N0 + (N0 D) . n_hat -> X_proj = (X^T X)^{-1} X^T
    X_mat = np.column_stack([np.ones(npix_good), vecs])
    X_proj = np.linalg.pinv(X_mat)  # (4, npix_good)

    # Sanity-check fast estimator reproduces baseline D_obs to machine precision
    y_data = counts_raw * w_ecl_true
    th_data = X_proj @ y_data
    D_data_fast = th_data[1:4] / th_data[0]
    D_base = np.array(res['dipole_refits']['baseline_ecl_MD']['D_vec'])
    D_clean_prim = np.array(res['dipole_refits']['sub_unbiased_pur_nonAGN_reEcl']['D_vec'])
    D_obs_amp = float(np.linalg.norm(D_base))
    D_prim_amp = float(np.linalg.norm(D_clean_prim))
    assert np.max(np.abs(D_data_fast - D_base)) < 1e-8, f'Fast M+D estimator mismatch: {np.max(np.abs(D_data_fast - D_base))}'

    # Exact baseline expected count profile (before clustering & dipole)
    D_kin = kinematic_dipole_vec(x=1.7, alpha=1.26)
    mod_kin = 1.0 + vecs @ D_kin
    # Exposure template proportional to 1 / w_ecl_true (so c * w_ecl_true is isotropic mean!)
    exp_shape = (1.0 / w_ecl_true) * mod_kin
    base_lambda = (N_tot / np.sum(exp_shape)) * exp_shape

    # Precompute synthesizer once
    synth = FastCutSkySynthesizer(64, mask64, lmax=lmax_sim)
    print(f'Built FastCutSkySynthesizer (lmax={lmax_sim}, n_rings={synth.n_rings}, n_pix={npix_good}) in {time.time()-t0:.2f}s', flush=True)

    # Data 1-point count moments (ecliptic-weighted) for physical realism check
    data_overdens = (y_data / np.mean(y_data)) - 1.0
    data_var = float(np.var(data_overdens))
    data_skew = float(np.mean(data_overdens ** 3) / (data_var ** 1.5))

    rng = np.random.default_rng(777)
    out = {
        'n_sims': int(n_sims),
        'lmax_sim': int(lmax_sim),
        'data_wecl_overdensity_var': data_var,
        'data_wecl_overdensity_skew': data_skew,
        'scenarios': {},
    }

    # Exact target spectra (S1 = l >= 2 clustering, C_0 = C_1 = 0)
    cl_zero = np.zeros(lmax_sim + 1)
    cl_rsd_s1 = np.zeros(lmax_sim + 1); cl_rsd_s1[2:] = cl_rsd[2:lmax_sim + 1]
    cl_b25_s1 = np.zeros(lmax_sim + 1); cl_b25_s1[2:] = cl_b25[2:lmax_sim + 1]

    c_sn_base = 4.0 * np.pi * fsky / N_tot
    scenarios_cfg = [
        ('S0_Poisson', cl_zero, c_sn_base * cov_basis['C_sn_unit']),
        ('LCDM_RSD_S1_Lognormal', cl_rsd_s1, c_sn_base * cov_basis['C_sn_unit'] + cov_basis['C_clus_l2p']['LCDM_RSD']),
        ('Bashir25_S1_Lognormal', cl_b25_s1, c_sn_base * cov_basis['C_sn_unit'] + cov_basis['C_clus_l2p']['Bashir25_C3cal']),
    ]

    batch = 250
    for sname, cl_targ, C_analytic in scenarios_cfg:
        ts = time.time()
        is_clus = float(np.max(cl_targ)) > 0.0
        if is_clus:
            cl_g, sig_g2, sig_d2, max_rel = cl_to_lognormal_clg(cl_targ, lmax_sim)
        else:
            cl_g, sig_g2, sig_d2, max_rel = cl_zero, 0.0, 0.0, 0.0

        D_fix = np.empty((n_sims, 3), dtype=np.float64)
        D_ref = np.empty((n_sims, 3), dtype=np.float64)
        var_samples = []
        skew_samples = []
        cl_ln_emp_acc = []

        done = 0
        while done < n_sims:
            b = min(batch, n_sims - done)
            if is_clus:
                g = synth.synthesize_batch(cl_g, b, rng)
                one_p_delta = np.exp(g - 0.5 * sig_g2)
                # Check realized variance on first batch
                if done == 0:
                    ln_var_emp = float(np.mean(np.var(one_p_delta - 1.0, axis=1)))
                    assert abs(ln_var_emp / sig_d2 - 1.0) < 0.05, f'Lognormal variance mismatch: emp={ln_var_emp} vs theory={sig_d2}'
                    # Quick pseudo-Cl check on first 40 lognormal maps (noiseless delta_LN)
                    for k in range(min(40, b)):
                        m_full = np.zeros(len(mask64), dtype=np.float64)
                        m_full[good] = one_p_delta[k] - 1.0
                        cl_ln_emp_acc.append(estimate_cutsky_pseudo_cl(m_full, mask64, lmax=30))
                lam = base_lambda[None, :] * one_p_delta
            else:
                ln_var_emp = 0.0
                lam = np.broadcast_to(base_lambda[None, :], (b, npix_good))

            c = rng.poisson(lam).astype(np.float64)

            # 1. Fixed ecliptic weights
            y_fix = c * w_ecl_true[None, :]
            th_fix = y_fix @ X_proj.T  # (b, 4)
            D_fix[done:done + b] = th_fix[:, 1:4] / th_fix[:, 0:1]

            # 2. Per-mock re-fitted ecliptic linear weights (exact Secrest+21 procedure!)
            dens = c / pix_area_deg2
            ab = dens @ E_proj.T  # (b, 2): [a_hat, b_hat]
            pred = ab[:, 0:1] + ab[:, 1:2] * abs_elat[None, :]
            w_hat = ab[:, 0:1] / pred
            y_ref = c * w_hat
            th_ref = y_ref @ X_proj.T
            D_ref[done:done + b] = th_ref[:, 1:4] / th_ref[:, 0:1]

            if done == 0:
                od = (y_ref / np.mean(y_ref, axis=1, keepdims=True)) - 1.0
                v_od = np.var(od, axis=1)
                var_samples.append(float(np.mean(v_od)))
                skew_samples.append(float(np.mean(np.mean(od ** 3, axis=1) / (v_od ** 1.5))))
            done += b

        mean_fix = np.mean(D_fix, axis=0)
        mean_ref = np.mean(D_ref, axis=0)
        cov_fix = np.cov(D_fix, rowvar=False)
        cov_ref = np.cov(D_ref, rowvar=False)

        # Diagonal std comparison (exact covariance check!)
        std_an = np.sqrt(np.diag(C_analytic))
        std_fix = np.sqrt(np.diag(cov_fix))
        std_ref = np.sqrt(np.diag(cov_ref))
        # Relative trace / RMS std ratio
        rms_ratio_fix = float(np.sqrt(np.trace(cov_fix) / np.trace(C_analytic)))
        rms_ratio_ref = float(np.sqrt(np.trace(cov_ref) / np.trace(C_analytic)))

        # Direct empirical tail counts + Gaussian-fit equivalent significance from mock cov
        amp_fix = np.linalg.norm(D_fix, axis=1)
        amp_ref = np.linalg.norm(D_ref, axis=1)
        n_exc_fix_base = int(np.sum(amp_fix >= D_obs_amp))
        n_exc_ref_base = int(np.sum(amp_ref >= D_obs_amp))
        n_exc_ref_prim = int(np.sum(amp_ref >= D_prim_amp))

        # Also evaluate exact tail p-value using the mock covariance itself (zero small-count noise!)
        pv_an = sample_dipole_pvalues(D_prim_amp, D_kin, C_analytic, n_sims=1_000_000, seed=101)
        pv_mock_fix = sample_dipole_pvalues(D_prim_amp, mean_fix, cov_fix, n_sims=1_000_000, seed=102)
        pv_mock_ref = sample_dipole_pvalues(D_prim_amp, mean_ref, cov_ref, n_sims=1_000_000, seed=103)

        # Check excess kurtosis of mock D components (non-Gaussianity test of D_1!)
        z_ref = (D_ref - mean_ref[None, :]) / std_ref[None, :]
        kurt_ref = [float(np.mean(z_ref[:, j] ** 4) - 3.0) for j in range(3)]
        skew_ref_d = [float(np.mean(z_ref[:, j] ** 3)) for j in range(3)]

        cl_check = {}
        if cl_ln_emp_acc:
            cl_emp_m = np.mean(cl_ln_emp_acc, axis=0)
            cl_check = {
                'cl_target_l3': float(cl_targ[3]),
                'cl_lognormal_emp_l3': float(cl_emp_m[3]),
                'cl_target_l10': float(cl_targ[10]),
                'cl_lognormal_emp_l10': float(cl_emp_m[10]),
                'cl_target_l25': float(cl_targ[25]),
                'cl_lognormal_emp_l25': float(cl_emp_m[25]),
                'ln_field_var_theory': float(sig_d2),
                'ln_field_var_emp': float(ln_var_emp),
            }

        out['scenarios'][sname] = {
            'lognormal_transform_max_rel_err': max_rel,
            'sigma_g2': sig_g2,
            'sigma_delta2': sig_d2,
            'mock_wecl_overdensity_var': var_samples[0],
            'mock_wecl_overdensity_skew': skew_samples[0],
            'cl_self_check': cl_check,
            'mean_bias_fix_e3': [float(x * 1e3) for x in (mean_fix - D_kin)],
            'mean_bias_refit_e3': [float(x * 1e3) for x in (mean_ref - D_kin)],
            'std_analytic_e3': [float(x * 1e3) for x in std_an],
            'std_mock_fix_e3': [float(x * 1e3) for x in std_fix],
            'std_mock_refit_e3': [float(x * 1e3) for x in std_ref],
            'rms_std_ratio_fix_over_analytic': rms_ratio_fix,
            'rms_std_ratio_refit_over_analytic': rms_ratio_ref,
            'D_refit_component_skewness': skew_ref_d,
            'D_refit_component_excess_kurtosis': kurt_ref,
            'n_exceed_baseline_fix': n_exc_fix_base,
            'n_exceed_baseline_refit': n_exc_ref_base,
            'n_exceed_primary_refit': n_exc_ref_prim,
            'p_emp_primary_refit': float(n_exc_ref_prim / n_sims),
            'sigma_analytic_primary': pv_an['sigma'],
            'sigma_mock_cov_fix_primary': pv_mock_fix['sigma'],
            'sigma_mock_cov_refit_primary': pv_mock_ref['sigma'],
            'delta_sigma_refit_minus_analytic': float(pv_mock_ref['sigma'] - pv_an['sigma']),
            'runtime_sec': float(time.time() - ts),
        }
        print(f"  [{sname:22s}] ({time.time()-ts:.1f}s) RMS ratio fix={rms_ratio_fix:.4f}, refit={rms_ratio_ref:.4f} | "
              f"D_skew={[round(x,3) for x in skew_ref_d]} kurt={[round(x,3) for x in kurt_ref]} | "
              f"sig(prim): an={pv_an['sigma']:.3f}, fix={pv_mock_fix['sigma']:.3f}, refit={pv_mock_ref['sigma']:.3f} "
              f"(n_exc={n_exc_ref_prim}/{n_sims})", flush=True)

    # 2. Direct pixel-space contaminant-injection test (N=4000 lognormal B25_S1 + Poisson contaminants + ecliptic refit)
    t_inj = time.time()
    n_inj = 4000
    cl_g_b25, sig_g2_b25, _, _ = cl_to_lognormal_clg(cl_b25_s1, lmax_sim)
    fit_a = fit_dipole_lstsq(maps['counts_ast5_net'].astype(float), mask64)
    fit_g = fit_dipole_lstsq(maps['counts_ggal_noqso_net'].astype(float), mask64)
    fit_l = fit_dipole_lstsq(maps['counts_local_2mrs'].astype(float), mask64)
    f_s_lo = float(np.sum(maps['counts_ast5_net'][good]) / N_tot)
    f_g_lo = res['meta']['galaxy_floors']['f_gal_floor_ggal_noqso_strict_nonAGN']
    f_mat_sky = float(res['census']['gaia_matched_06_nearest']['frac'])
    f_unm_sky = float(res['census']['gaia_unmatched_06_nearest']['frac'])
    gm = res['sdss_s82_calibration']['at_0p6_arcsec']['gaia_matched']
    gu = res['sdss_s82_calibration']['at_0p6_arcsec']['gaia_unmatched']
    f_g_hi = float(f_mat_sky * (gm['gal_nonAGN'] / gm['n_spec']) + f_unm_sky * (gu['gal_nonAGN'] / gu['n_spec']))
    f_loc = float(np.sum(maps['counts_local_2mrs'][good]) / N_tot)

    rng_inj = np.random.default_rng(2027)
    fs = rng_inj.uniform(f_s_lo, 0.005, n_inj)
    fg = rng_inj.uniform(f_g_lo, f_g_hi, n_inj)
    ft = fs + fg + f_loc
    Ds = rng_inj.multivariate_normal(fit_a['D_vec'], fit_a['cov_D'], size=n_inj)
    Dg = rng_inj.multivariate_normal(fit_g['D_vec'], fit_g['cov_D'], size=n_inj)
    Dl = fit_l['D_vec']
    D_cont_vec = fs[:, None] * Ds + fg[:, None] * Dg + (f_loc * Dl)[None, :]

    D_inj_refit = np.empty((n_inj, 3), dtype=np.float64)
    D_inj_q_only = np.empty((n_inj, 3), dtype=np.float64)
    # Unmodulated unit exposure (uniform per pixel) for contaminants vs CatWISE ecliptic exposure
    inv_wecl_norm = (1.0 / w_ecl_true) / np.mean(1.0 / w_ecl_true)
    n_bar = N_tot / npix_good

    done = 0
    while done < n_inj:
        b = min(batch, n_inj - done)
        sl = slice(done, done + b)
        g = synth.synthesize_batch(cl_g_b25, b, rng_inj)
        one_p_d = np.exp(g - 0.5 * sig_g2_b25)
        # Expected quasar counts: (1 - f_tot) * base_lambda * (1 + delta_LN)
        lam_q = (1.0 - ft[sl])[:, None] * base_lambda[None, :] * one_p_d
        # Expected contaminant counts (subject to same CatWISE ecliptic coverage!)
        mod_s = np.maximum(1.0 + Ds[sl] @ vecs.T, 0.01)
        mod_g = np.maximum(1.0 + Dg[sl] @ vecs.T, 0.01)
        mod_l = np.maximum(1.0 + Dl @ vecs.T, 0.01)[None, :]
        lam_c = n_bar * inv_wecl_norm[None, :] * (
            fs[sl, None] * mod_s + fg[sl, None] * mod_g + f_loc * mod_l
        )
        c_q = rng_inj.poisson(lam_q).astype(np.float64)
        c_c = rng_inj.poisson(lam_c).astype(np.float64)
        c_tot = c_q + c_c

        # Refit ecliptic linear trend on contaminated map c_tot
        dens = c_tot / pix_area_deg2
        ab = dens @ E_proj.T
        w_hat = ab[:, 0:1] / (ab[:, 0:1] + ab[:, 1:2] * abs_elat[None, :])
        th_tot = (c_tot * w_hat) @ X_proj.T
        D_inj_refit[sl] = th_tot[:, 1:4] / th_tot[:, 0:1]

        # Also recover true quasar dipole from c_q alone (for exact linearity residual check!)
        th_q = (c_q * w_ecl_true[None, :]) @ X_proj.T
        D_inj_q_only[sl] = th_q[:, 1:4] / th_q[:, 0:1]
        done += b

    # Compare pixel-space forward mixture against linear formula (1 - f_tot) D_q + D_cont
    D_lin_pred = (1.0 - ft)[:, None] * D_inj_q_only + D_cont_vec
    diff_lin = D_inj_refit - D_lin_pred
    amp_diff_rms = float(np.sqrt(np.mean((np.linalg.norm(D_inj_refit, axis=1) - np.linalg.norm(D_lin_pred, axis=1)) ** 2)))
    vec_diff_rms = float(np.sqrt(np.mean(np.sum(diff_lin ** 2, axis=1))))
    p_fwd_pix = float(np.mean(np.linalg.norm(D_inj_refit, axis=1) >= D_obs_amp))
    p_fwd_lin = float(np.mean(np.linalg.norm(D_lin_pred, axis=1) >= D_obs_amp))

    out['pixel_space_contaminant_injection_B25_S1'] = {
        'n_sims': int(n_inj),
        'amp_rms_diff_pixel_vs_linear_e3': float(amp_diff_rms * 1e3),
        'vec_rms_diff_pixel_vs_linear_e3': float(vec_diff_rms * 1e3),
        'mean_bias_pixel_minus_linear_e3': [float(x * 1e3) for x in np.mean(diff_lin, axis=0)],
        'p_fwd_pixel_lognormal_refit': p_fwd_pix,
        'sigma_fwd_pixel_lognormal_refit': p_to_sigma(p_fwd_pix),
        'p_fwd_linear_mixture_same_draws': p_fwd_lin,
        'sigma_fwd_linear_mixture_same_draws': p_to_sigma(p_fwd_lin),
        'runtime_sec': float(time.time() - t_inj),
    }
    print(f"  [Pixel Injection B25_S1] ({time.time()-t_inj:.1f}s) |D_pix - D_lin| RMS={amp_diff_rms*1e3:.3f}e-3, "
          f"p_fwd: pix={p_to_sigma(p_fwd_pix):.2f}s vs lin={p_to_sigma(p_fwd_lin):.2f}s", flush=True)
    return out


def compute_exact_bayes_factors(maps, res, ext_res, cov_basis):
    """
    Compute exact statistic-free marginalized Bayes Factors ln(B_10) = ln(Z_1 / Z_0)
    directly from the 3D observed dipole vector D_obs across all 8 hierarchical
    contamination models pi(theta):
      H_0: D_q ~ N(mu_0, C_0(N_q))
      H_1(iso, sigma_ex): D_q ~ N(mu_0, C_0(N_q) + sigma_ex^2 I_3)
      H_1(collinear): D_q = kappa * D_kin, kappa ~ Uniform(0, 5)
    """
    mask64 = maps['mask64'].astype(np.float64)
    good = mask64 > 0
    fsky = float(np.mean(good))
    N_tot = float(np.sum(maps['counts_raw'][good]))

    D_base = np.array(res['dipole_refits']['baseline_ecl_MD']['D_vec'])
    D_kin = kinematic_dipole_vec(x=1.7, alpha=1.26)
    D_kin_hizgal = kinematic_dipole_vec(x=1.624, alpha=1.217)
    D1_hiz_rms = float(ext_res['D1_hiz_gal_rms_RSD_used'])

    fit_a = fit_dipole_lstsq(maps['counts_ast5_net'].astype(float), mask64)
    fit_g = fit_dipole_lstsq(maps['counts_ggal_noqso_net'].astype(float), mask64)
    fit_cf = fit_dipole_lstsq(maps['counts_cf_puregal_05_net'].astype(float), mask64)
    fit_l = fit_dipole_lstsq(maps['counts_local_2mrs'].astype(float), mask64)
    f_s_lo = float(np.sum(maps['counts_ast5_net'][good]) / N_tot)
    f_g_lo = res['meta']['galaxy_floors']['f_gal_floor_ggal_noqso_strict_nonAGN']
    f_g_unstrat = res['meta']['galaxy_floors']['f_gal_s82_spec_strict_nonAGN']
    f_cf_lo = res['meta']['galaxy_floors']['f_gal_floor_cf_puregal_05_nonAGN']
    f_loc = float(np.sum(maps['counts_local_2mrs'][good]) / N_tot)

    f_mat_sky = float(res['census']['gaia_matched_06_nearest']['frac'])
    f_unm_sky = float(res['census']['gaia_unmatched_06_nearest']['frac'])
    gm = res['sdss_s82_calibration']['at_0p6_arcsec']['gaia_matched']
    gu = res['sdss_s82_calibration']['at_0p6_arcsec']['gaia_unmatched']
    f_g_hi = float(f_mat_sky * (gm['gal_nonAGN'] / gm['n_spec']) + f_unm_sky * (gu['gal_nonAGN'] / gu['n_spec']))
    f_g_loz_hi = float(f_mat_sky * (gm['n_puregal_z_lt_0p3'] / gm['n_spec']) + f_unm_sky * (gu['n_puregal_z_lt_0p3'] / gu['n_spec']))
    f_g_hiz_hi = float(f_g_hi - f_g_loz_hi)

    D_s_v, c_Ds = fit_a['D_vec'], fit_a['cov_D']
    D_g_v, c_Dg = fit_g['D_vec'], fit_g['cov_D']
    D_cf_v, c_Dcf = fit_cf['D_vec'], fit_cf['cov_D']
    D_l_v = fit_l['D_vec']

    M = 150_000
    rng = np.random.default_rng(2026)

    def trunc_norm(mean, sd, lo, hi, n, rng_):
        out_ = np.empty(n)
        done = 0
        while done < n:
            x = rng_.normal(mean, sd, size=max(n - done, 10000) * 2)
            x = x[(x >= lo) & (x <= hi)]
            k = min(len(x), n - done)
            out_[done:done + k] = x[:k]
            done += k
        return out_

    def sample_iso(n, rng_):
        v = rng_.standard_normal((n, 3))
        return v / np.linalg.norm(v, axis=1, keepdims=True)

    # Identical Gaia-stratified 13.03% hierarchical priors as extended_validation.py (+ legacy 6.77% anchor)
    fs = rng.uniform(f_s_lo, 0.005, M)
    fg = rng.uniform(f_g_lo, f_g_hi, M)
    Ds = rng.multivariate_normal(D_s_v, c_Ds, size=M)
    Dg = rng.multivariate_normal(D_g_v, c_Dg, size=M)
    fs_lu = np.exp(rng.uniform(np.log(f_s_lo), np.log(0.005), M))
    fg_lu = np.exp(rng.uniform(np.log(f_g_lo), np.log(f_g_hi), M))
    fs_tr = rng.triangular(f_s_lo, f_s_lo, 0.005, M)
    fg_tr = rng.triangular(f_g_lo, f_g_lo, f_g_hi, M)
    fs_tn = trunc_norm(0.00348, 0.0012, f_s_lo, 0.005, M, rng)
    fg_tn = trunc_norm(0.085, 0.030, f_g_lo, f_g_hi, M, rng)
    fg_loz = rng.uniform(f_g_lo, f_g_loz_hi, M)
    fg_hiz = rng.uniform(0.0, f_g_hiz_hi, M)
    Dg_hiz = D_kin_hizgal[None, :] + rng.normal(0.0, D1_hiz_rms / np.sqrt(3.0), size=(M, 3))
    Dg_hiz_sys20 = D_kin_hizgal[None, :] + rng.normal(0.0, 0.020 / np.sqrt(3.0), size=(M, 3))
    Ds_iso = np.linalg.norm(Ds, axis=1)[:, None] * sample_iso(M, rng)
    Dg_iso = np.linalg.norm(Dg, axis=1)[:, None] * sample_iso(M, rng)
    D_id = f_s_lo * Ds + f_g_lo * Dg + (f_loc * D_l_v)[None, :]
    fg_cf = rng.uniform(f_cf_lo, f_g_hi, M)
    fg_loz_cf = rng.uniform(f_cf_lo, f_g_loz_hi, M)
    Dcf = rng.multivariate_normal(D_cf_v, c_Dcf, size=M)
    fg_leg = rng.uniform(f_g_lo, f_g_unstrat, M)

    priors = {
        'no_contamination_baseline': (np.zeros(1), np.zeros((1, 3))),
        'strat_1pop_13pct_uniform': (fs + fg + f_loc, fs[:, None] * Ds + fg[:, None] * Dg + (f_loc * D_l_v)[None, :]),
        'strat_1pop_13pct_log_uniform': (fs_lu + fg_lu + f_loc, fs_lu[:, None] * Ds + fg_lu[:, None] * Dg + (f_loc * D_l_v)[None, :]),
        'strat_1pop_13pct_triangular': (fs_tr + fg_tr + f_loc, fs_tr[:, None] * Ds + fg_tr[:, None] * Dg + (f_loc * D_l_v)[None, :]),
        'strat_1pop_13pct_truncnorm': (fs_tn + fg_tn + f_loc, fs_tn[:, None] * Ds + fg_tn[:, None] * Dg + (f_loc * D_l_v)[None, :]),
        'strat_1pop_13pct_puremorph_cf05': (fs + fg_cf + f_loc, fs[:, None] * Ds + fg_cf[:, None] * Dcf + (f_loc * D_l_v)[None, :]),
        'strat_1pop_13pct_iso_unseen': (fs + fg + f_loc, D_id + (fs - f_s_lo)[:, None] * Ds_iso + (fg - f_g_lo)[:, None] * Dg_iso),
        'strat_2pop_13pct_ggal_hizLCDM': (fs + fg_loz + fg_hiz + f_loc, fs[:, None] * Ds + fg_loz[:, None] * Dg + fg_hiz[:, None] * Dg_hiz + (f_loc * D_l_v)[None, :]),
        'strat_2pop_13pct_cf05_hizLCDM': (fs + fg_loz_cf + fg_hiz + f_loc, fs[:, None] * Ds + fg_loz_cf[:, None] * Dcf + fg_hiz[:, None] * Dg_hiz + (f_loc * D_l_v)[None, :]),
        'strat_2pop_13pct_iso_loz_hizLCDM': (fs + fg_loz + fg_hiz + f_loc, D_id + (fs - f_s_lo)[:, None] * Ds_iso + (fg_loz - f_g_lo)[:, None] * Dg_iso + fg_hiz[:, None] * Dg_hiz),
        'strat_2pop_13pct_hiz_sys20e3_iso': (fs + fg_loz + fg_hiz + f_loc, fs[:, None] * Ds + fg_loz[:, None] * Dg + fg_hiz[:, None] * Dg_hiz_sys20 + (f_loc * D_l_v)[None, :]),
        'legacy_unstrat_6p77pct_uniform': (fs + fg_leg + f_loc, fs[:, None] * Ds + fg_leg[:, None] * Dg + (f_loc * D_l_v)[None, :]),
    }

    c1_clus = (4.0 * np.pi / 9.0) * (0.81e-3 ** 2)
    scens = [
        ('S0', np.zeros((3, 3)), 0.0),
        ('B25_S1', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 0.0),
        ('B25_S2', cov_basis['C_clus_l2p']['Bashir25_C3cal'] + c1_clus * cov_basis['C_l1_unit'], 0.0),
        ('B25_S3', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 0.81e-3),
        ('B25_S5', cov_basis['C_clus_l2p']['Bashir25_C3cal'], 1.48e-3),
        ('DataCl_S1', cov_basis['C_clus_l2p']['Data_pseudoCl'], 0.0),
    ]

    def logmeanexp(a):
        mx = float(np.max(a))
        return mx + float(np.log(np.mean(np.exp(np.clip(a - mx, -700, 0)))))

    def log_mvnorm_batch(Dc, mu_vec, C_batch, f_tot_arr):
        """Exact log p(D_obs | theta) = log N(D_obs; (1-f)mu + D_cont, (1-f)^2 C)."""
        L = np.linalg.cholesky(C_batch)
        diff = Dc - mu_vec[None, :]
        # Solve L y = diff -> chi2 = |y|^2
        y = np.linalg.solve(L, diff[:, :, None])[..., 0]
        q = np.sum(y * y, axis=1)
        logdet_C = 2.0 * np.sum(np.log(np.diagonal(L, axis1=1, axis2=2)), axis=1)
        logdet_fwd = 6.0 * np.log(1.0 - f_tot_arr) + logdet_C
        return -0.5 * (3.0 * np.log(2.0 * np.pi) + logdet_fwd + q)

    sig_ex_grid = [0.005, 0.010, 0.015, 0.020]
    kappa_grid = np.linspace(0.05, 4.95, 50)  # midpoint quadrature for kappa ~ U(0, 5)
    I3 = np.eye(3)[None, :, :]

    print('\n=== EXACT STATISTIC-FREE MARGINALIZED BAYES FACTORS ln(B_10) ===', flush=True)
    bf_out = {}
    for pname, (ft, dc) in priors.items():
        Dc = (D_base[None, :] - dc) / (1.0 - ft)[:, None]
        c_sn_all = 4.0 * np.pi * fsky / ((1.0 - ft) * N_tot)
        bf_out[pname] = {}
        for sname, C_cl, al_d in scens:
            mu = D_kin.copy()
            if al_d > 0.0:
                mu = mu + al_d * (D_kin / np.linalg.norm(D_kin))
            C0 = C_cl[None, :, :] + c_sn_all[:, None, None] * cov_basis['C_sn_unit'][None, :, :]
            logL0 = log_mvnorm_batch(Dc, mu, C0, ft)
            logZ0 = logmeanexp(logL0)

            iso_lnB = {}
            for sx in sig_ex_grid:
                C1 = C0 + (sx * sx) * I3
                logZ1 = logmeanexp(log_mvnorm_batch(Dc, mu, C1, ft))
                iso_lnB[f'sig_{int(round(sx*1e3))}e3'] = float(logZ1 - logZ0)

            # Collinear amplitude scaling H1: D_q = kappa * mu, kappa ~ U(0, 5)
            # Integrate kappa analytically for each theta via 50-point midpoint rule in log space:
            L0 = np.linalg.cholesky(C0)
            logdet_fwd = 6.0 * np.log(1.0 - ft) + 2.0 * np.sum(np.log(np.diagonal(L0, axis1=1, axis2=2)), axis=1)
            # Solve L0^{-1} Dc and L0^{-1} mu once -> quadratic in kappa!
            u_Dc = np.linalg.solve(L0, Dc[:, :, None])[..., 0]
            u_mu = np.linalg.solve(L0, np.broadcast_to(mu[None, :], Dc.shape)[:, :, None])[..., 0]
            A_q = np.sum(u_mu * u_mu, axis=1)       # (M,)
            B_q = np.sum(u_Dc * u_mu, axis=1)       # (M,)
            C_q = np.sum(u_Dc * u_Dc, axis=1)       # (M,)
            # Exact log integral over kappa in [0, 5] via vectorized 50-point midpoint rule
            q_k = C_q[:, None] - 2.0 * B_q[:, None] * kappa_grid[None, :] + A_q[:, None] * (kappa_grid[None, :] ** 2)
            logLk = -0.5 * (3.0 * np.log(2.0 * np.pi) + logdet_fwd[:, None] + q_k)
            mx_k = np.max(logLk, axis=1, keepdims=True)
            logL_col = (mx_k[:, 0] + np.log(np.mean(np.exp(np.clip(logLk - mx_k, -700, 0)), axis=1)))
            lnB_col = float(logmeanexp(logL_col) - logZ0)

            bf_out[pname][sname] = {
                'lnB10_iso': iso_lnB,
                'lnB10_iso_10e3': iso_lnB['sig_10e3'],
                'B10_iso_10e3': float(np.exp(min(iso_lnB['sig_10e3'], 700))),
                'lnB10_collinear_U0_5': lnB_col,
                'B10_collinear_U0_5': float(np.exp(min(lnB_col, 700))),
            }
        s0 = bf_out[pname]['S0']
        s1 = bf_out[pname]['B25_S1']
        s3 = bf_out[pname]['B25_S3']
        print(f"  {pname:28s} | S0: lnB(iso10)={s0['lnB10_iso_10e3']:+6.2f}, col={s0['lnB10_collinear_U0_5']:+6.2f} | "
              f"B25 S1: lnB(iso10)={s1['lnB10_iso_10e3']:+6.2f} (B={s1['B10_iso_10e3']:7.1f}), col={s1['lnB10_collinear_U0_5']:+6.2f} | "
              f"B25 S3: lnB(iso10)={s3['lnB10_iso_10e3']:+6.2f}", flush=True)

    return bf_out


def main():
    t0 = time.time()
    out_dir = os.environ.get('CW_OUT_DIR', os.path.dirname(os.path.abspath(__file__)))
    res = json.load(open(os.path.join(out_dir, 'analysis_results.json')))
    ext = json.load(open(os.path.join(out_dir, 'extended_validation_results.json')))
    maps = np.load(os.path.join(out_dir, 'catwise_derived_maps_nside64.npz'))

    mask64 = maps['mask64'].astype(np.float64)
    good = mask64 > 0
    fsky = float(np.mean(good))
    N_tot = float(np.sum(maps['counts_raw'][good]))
    lmax64 = 3 * 64 - 1
    cl_sn_b = 4.0 * np.pi * fsky / N_tot

    cl_rsd = compute_catwise_cl(lmax=lmax64, nz=1500, nk=750, kmax=0.15, include_rsd=True)
    cl_b25 = np.maximum(cl_rsd, 0.0) * (1.07 * cl_sn_b / max(cl_rsd[3], 1e-12))
    pcl_c = np.array(res['pseudo_cl']['after_unbiased'])
    cl_sn_c = res['pseudo_cl']['C_SN_after_unbiased']
    cl_dsub = np.maximum(pcl_c - cl_sn_c, 0.0)
    cl_data = np.zeros(lmax64 + 1)
    cl_data[2:96] = cl_dsub[2:96]; cl_data[96:] = float(np.median(cl_dsub[15:65]))
    cov_basis = precompute_harmonic_cov_basis(64, mask64, {'LCDM_RSD': cl_rsd, 'Bashir25_C3cal': cl_b25, 'Data_pseudoCl': cl_data}, lmax_proj=128)

    ln_val = run_lognormal_mock_validation(maps, res, cl_rsd, cl_b25, cov_basis, n_sims=6000, lmax_sim=128)
    bf_res = compute_exact_bayes_factors(maps, res, ext, cov_basis)

    full = {
        'lognormal_pixel_mock_validation': ln_val,
        'marginalized_bayes_factors': bf_res,
        'runtime_sec': float(time.time() - t0),
    }
    out_path = os.path.join(out_dir, 'lognormal_and_bayes_results.json')
    with open(out_path, 'w') as f:
        json.dump(full, f, indent=2)
    print(f'COMPLETE in {time.time()-t0:.1f}s -> {out_path}', flush=True)


if __name__ == '__main__':
    main()
