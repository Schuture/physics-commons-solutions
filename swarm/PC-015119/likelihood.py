"""Vectorized joint likelihood for DESI DR2 BAO + compressed CMB + Type Ia supernovae."""
import os
import numpy as np
import cosmology as co

# DESI DR2 CamSpec PR4 compressed CMB prior (arXiv:2503.14738, Eqs. 35-36)
CMB_DESI25_MU = np.array([0.01041, 0.02223, 0.14208], dtype=np.float64)
CMB_DESI25_COV = 1e-9 * np.array(
    [
        [0.006621, 0.12444, -1.1929],
        [0.12444, 21.344, -94.001],
        [-1.1929, -94.001, 1488.4],
    ],
    dtype=np.float64,
)
CMB_DESI25_INVCOV = np.linalg.inv(CMB_DESI25_COV)

# Planck 2018 TT,TE,EE+lowE distance priors (Chen, Huang & Wang 2019, arXiv:1808.05724, Table 1 LCDM)
# Variables: (R, l_A, omega_b)
_CHW_MU = np.array([1.7502, 301.471, 0.02236], dtype=np.float64)
_CHW_SIG = np.array([0.0046, 0.090, 0.00015], dtype=np.float64)
_CHW_CORR = np.array(
    [
        [1.00, 0.46, -0.66],
        [0.46, 1.00, -0.33],
        [-0.66, -0.33, 1.00],
    ],
    dtype=np.float64,
)
CMB_CHEN19_MU = _CHW_MU
CMB_CHEN19_COV = (_CHW_SIG[:, None] * _CHW_CORR) * _CHW_SIG[None, :]
CMB_CHEN19_INVCOV = np.linalg.inv(CMB_CHEN19_COV)


class JointLikelihood:
    """Fast vectorized DESI DR2 BAO + compressed CMB + SN likelihood.

    Parameter vector layout: theta = [wb, wbc, h, p_de...]
      - wb  = Omega_b h^2
      - wbc = (Omega_b + Omega_c) h^2
      - h   = H_0 / (100 km/s/Mpc)
      - p_de = dark-energy parameters (length d_de)
    """

    def __init__(self, data_dir, sn_name="none", cmb_mode="desi25", n_gl_low=36, n_gl_high=48, sn_G=40,
                 sum_mnu=0.06, model_spec=None, z_split=3.5):
        self.data_dir = data_dir
        self.sn_name = sn_name
        self.cmb_mode = cmb_mode
        self.n_gl_low = int(n_gl_low)
        self.n_gl_high = int(n_gl_high)
        self.sum_mnu = float(sum_mnu)
        self.z_split = float(z_split)
        self.omega_r_ur, self.omega_nu_rel, self.ay, self.wnu = co._neutrino_params(self.sum_mnu)

        # Load DESI DR2 BAO (13 points)
        rows = []
        with open(os.path.join(data_dir, "desi_dr2_mean.txt")) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split()
                rows.append((float(parts[0]), float(parts[1]), parts[2]))
        self.bao_z = np.array([r[0] for r in rows], dtype=np.float64)
        self.bao_y = np.array([r[1] for r in rows], dtype=np.float64)
        self.bao_q = [r[2] for r in rows]
        self.bao_cov = np.loadtxt(os.path.join(data_dir, "desi_dr2_cov.txt"))
        self.bao_cov = 0.5 * (self.bao_cov + self.bao_cov.T)
        self.bao_invcov = np.linalg.inv(self.bao_cov)
        self.bao_uz = np.unique(self.bao_z)
        self.bao_uz_idx = np.array([np.where(self.bao_uz == z)[0][0] for z in self.bao_z])
        self.bao_is_dv = np.array([q == "DV_over_rs" for q in self.bao_q])
        self.bao_is_dm = np.array([q == "DM_over_rs" for q in self.bao_q])
        self.bao_is_dh = np.array([q == "DH_over_rs" for q in self.bao_q])

        # Load compressed SN quadratic form
        self.has_sn = sn_name != "none"
        if self.has_sn:
            sn_file = os.path.join(data_dir, f"sn_{sn_name}_G{sn_G}.npz")
            d = np.load(sn_file)
            self.sn_z = d["z_nodes"].astype(np.float64)
            self.sn_M = d["M"].astype(np.float64)
            self.sn_v = d["v"].astype(np.float64)
            self.sn_c0 = float(d["c0"])
            self.n_sn = int(d["n_sn"])
            # Note: sn_z[0] == 0.0; we only integrate to sn_z[1:] and use analytic g(0)=5 log10(c/(100 h))
        else:
            self.sn_z = np.array([], dtype=np.float64)
            self.n_sn = 0

        # Build unified quadrature nodes for comoving distance D_M(z):
        # Segment 1: z in [0, z_max_low] with GL(n_gl_low), covers all BAO (max 2.33) and SN (max 2.28)
        # Segment 2: z in [z_max_low, z_split] with GL(16) (only for CMB)
        # Segment 3: z in [z_split, z_star_ref] with GL(n_gl_high) in variable u = sqrt(z) or ln(1+z)
        self.z_max_low = max(float(np.max(self.bao_z)), float(np.max(self.sn_z)) if self.has_sn else 0.0)
        self.z_star_ref = 1090.0  # tiny correction from z_star_ref to actual z_star computed analytically!

        # Build composite grid: exact integration from 0 to each target z in uz_low (BAO + SN)
        # Wait: even cleaner & machine-precision: use piecewise GL on [0, z_max_low] directly for ALL z via
        # spectral cumulative integration matrix? No! Use a single fixed GL grid on each target interval,
        # OR simply use Chebyshev/GL on [0, z_max_low]: 1/E(z) is analytic/smooth, so a single n_gl_low=36
        # GL grid on [0, z_max_low] gives an exact spectral integration matrix W_low of shape (len(z_targets), n_gl_low)!
        xg_l, wg_l = np.polynomial.legendre.leggauss(self.n_gl_low)
        self.z_q_low = 0.5 * self.z_max_low * (xg_l + 1.0)
        self.w_q_low = 0.5 * self.z_max_low * wg_l
        # Spectral cumulative integration: interpolate 1/E(z) from z_q_low nodes onto [0, z_t] GL nodes!
        # Wait: barycentric Lagrange matrix from n_gl_low nodes to (n_gl_low quadrature points on [0, z_t]) is exact!
        z_targets = np.concatenate([self.bao_uz, self.sn_z[1:] if self.has_sn else np.array([])])
        self.n_bao_uz = len(self.bao_uz)
        # Compute barycentric weights for Legendre nodes z_q_low
        # For Legendre nodes on [-1,1], w_j = 1 / prod_{k!=j} (x_j - x_k) (computed in log/sum stable for n<=64)
        diff = xg_l[:, None] - xg_l[None, :]
        np.fill_diagonal(diff, 1.0)
        log_abs = np.sum(np.log(np.abs(diff)), axis=1)
        signs = np.prod(np.sign(diff), axis=1)
        log_abs -= np.min(log_abs)
        bary_w = signs * np.exp(-log_abs)
        # For each target z_t, map GL nodes onto [0, z_t] and compute exact weight vector over z_q_low
        self.W_low = np.zeros((len(z_targets), self.n_gl_low), dtype=np.float64)
        for i, zt in enumerate(z_targets):
            zq = 0.5 * zt * (xg_l + 1.0)
            wq = 0.5 * zt * wg_l
            xq = 2.0 * zq / self.z_max_low - 1.0
            d_mat = xq[:, None] - xg_l[None, :]
            L = np.zeros((self.n_gl_low, self.n_gl_low), dtype=np.float64)
            ex = np.abs(d_mat) < 1e-14
            ae = ex.any(axis=1)
            L[ae] = ex[ae].astype(np.float64)
            if not np.all(ae):
                tmp = bary_w[None, :] / d_mat[~ae]
                L[~ae] = tmp / np.sum(tmp, axis=1, keepdims=True)
            self.W_low[i] = wq @ L  # exact integral weights for int_0^{z_t} f(z) dz from f(z_q_low)!

        # Mid segment [z_max_low, z_split] if z_split > z_max_low
        if self.z_split > self.z_max_low + 1e-9:
            xg_m, wg_m = np.polynomial.legendre.leggauss(16)
            self.z_q_mid = 0.5 * (self.z_split - self.z_max_low) * xg_m + 0.5 * (self.z_split + self.z_max_low)
            self.w_q_mid = 0.5 * (self.z_split - self.z_max_low) * wg_m
        else:
            self.z_q_mid = np.array([], dtype=np.float64)
            self.w_q_mid = np.array([], dtype=np.float64)

        # High segment [z_split, z_star_ref] in t = ln(1+z) (smooth!)
        t_hi0 = np.log1p(max(self.z_split, self.z_max_low))
        t_hi1 = np.log1p(self.z_star_ref)
        xg_h, wg_h = np.polynomial.legendre.leggauss(self.n_gl_high)
        t_q_hi = 0.5 * (t_hi1 - t_hi0) * xg_h + 0.5 * (t_hi1 + t_hi0)
        self.z_q_hi = np.expm1(t_q_hi)
        self.w_q_hi = 0.5 * (t_hi1 - t_hi0) * wg_h * (1.0 + self.z_q_hi)  # dz = (1+z) dt

        # Assemble master evaluation redshift array: [bao_uz, z_q_low, z_q_mid, z_q_hi]
        self.all_z = np.concatenate([self.bao_uz, self.z_q_low, self.z_q_mid, self.z_q_hi])
        self.all_a = 1.0 / (1.0 + self.all_z)
        self.s_bao = slice(0, self.n_bao_uz)
        off = self.n_bao_uz
        self.s_low = slice(off, off + len(self.z_q_low))
        off += len(self.z_q_low)
        self.s_mid = slice(off, off + len(self.z_q_mid))
        off += len(self.z_q_mid)
        self.s_hi = slice(off, off + len(self.z_q_hi))

        # Precompute (1+z)^3, (1+z)^4, massive neutrino factor at all_z
        opz = 1.0 + self.all_z
        self.opz3 = opz ** 3
        self.opz4 = opz ** 4
        if self.sum_mnu > 0.0:
            self.nu_fac = self.omega_nu_rel * (1.0 + (self.ay * self.all_a) ** 1.83) ** (1.0 / 1.83) * self.opz4
        else:
            self.nu_fac = np.zeros_like(self.all_z)
        self.r_ur_term = self.omega_r_ur * self.opz4

        # Precompute sound horizon GL nodes (normalized to t in [0, 1] for fast batching)
        self.rs_x, self.rs_wt = np.polynomial.legendre.leggauss(64)

        self.model_spec = None
        if model_spec is not None:
            self.set_model(model_spec)

    def set_model(self, model_spec):
        """Attach model_spec and precompute any numerical basis integrals at self.all_z."""
        spec = dict(model_spec)
        if spec["type"] == "2param" and spec["name"] in ("EXP", "LOGb", "SIN"):
            nm = spec["name"]
            _, I_g = co.precompute_linear_basis_integrals(
                lambda aa: co.two_param_shape(nm, aa)[None, :], self.all_z, n_gl_int=128, z_split=self.z_split
            )
            spec["I_g"] = I_g[0]
            spec["g_a"] = co.two_param_shape(nm, self.all_a)
            spec["ln_a"] = np.log(self.all_a)
        elif spec["type"] == "LinearBasis":
            # Expect spec['basis_func'](a) returning (d_de, len(a))
            if "Phi_a" not in spec or "I_a" not in spec:
                Phi_a, I_a = co.precompute_linear_basis_integrals(
                    spec["basis_func"], self.all_z, n_gl_int=96, z_split=self.z_split
                )
                spec["Phi_a"] = Phi_a
                spec["I_a"] = I_a
        self.model_spec = spec

    def _eval_lnf(self, p_de):
        spec = self.model_spec
        if spec["type"] == "2param" and "I_g" in spec:
            w0 = p_de[:, 0:1]
            wa = p_de[:, 1:2]
            return -3.0 * (1.0 + w0) * spec["ln_a"][None, :] + wa * spec["I_g"][None, :]
        _, lnf = co.de_w_and_lnf(spec, self.all_a, p_de)
        return lnf

    def _rs_batch(self, wb, wbc, z_end):
        t0 = np.log(1e-9)
        t1 = np.log(1.0 / (1.0 + z_end))
        t = 0.5 * (t1 - t0)[:, None] * self.rs_x[None, :] + 0.5 * (t1 + t0)[:, None]
        wgt = 0.5 * (t1 - t0)[:, None] * self.rs_wt[None, :]
        a = np.exp(t)
        rho_h2 = wbc[:, None] / a ** 3 + self.omega_r_ur / a ** 4
        if self.sum_mnu > 0.0:
            rho_h2 = rho_h2 + self.omega_nu_rel * (1.0 + (self.ay * a) ** 1.83) ** (1.0 / 1.83) / a ** 4
        Rb = (3.0 * wb[:, None] / (4.0 * co.OMEGA_G)) * a
        cs_over_c = 1.0 / np.sqrt(3.0 * (1.0 + Rb))
        return (co.C_KM_S / 100.0) * np.sum(wgt * cs_over_c / (a * np.sqrt(rho_h2)), axis=1)

    def chi2_batch(self, theta, return_parts=False):
        """Compute total chi^2 for a batch theta of shape (B, 3 + d_de). Invalid points get +inf."""
        theta = np.atleast_2d(np.asarray(theta, dtype=np.float64))
        B = theta.shape[0]
        wb = theta[:, 0]
        wbc = theta[:, 1]
        h = theta[:, 2]
        p_de = theta[:, 3:]

        out = np.full(B, np.inf, dtype=np.float64)
        wm = wbc + self.wnu
        w_de0 = h * h - wbc - self.omega_r_ur - self.wnu
        valid = (wb > 0.005) & (wb < 0.05) & (wbc > wb) & (wbc < 0.5) & (h > 0.2) & (h < 1.5) & (w_de0 > 0.01)
        if self.model_spec["type"] == "Pade01":
            valid &= (1.0 + p_de[:, 1] > 1e-4)
        elif self.model_spec["type"] == "Pade_gen":
            valid &= (1.0 + p_de[:, 2] > 1e-4)
        if not np.any(valid):
            return (out, None) if return_parts else out

        wb_v = wb[valid]
        wbc_v = wbc[valid]
        h_v = h[valid]
        wm_v = wm[valid]
        w_de0_v = w_de0[valid]
        p_de_v = p_de[valid]

        lnf = self._eval_lnf(p_de_v)
        # Guard against overflow / early-DE blowout (lnf > 40 => f_DE > 2e17)
        bad_lnf = np.any(np.isnan(lnf) | np.isinf(lnf) | (lnf > 40.0), axis=1)
        f_de = np.exp(np.clip(lnf, -700.0, 40.0))
        E2_100 = wbc_v[:, None] * self.opz3[None, :] + self.r_ur_term[None, :] + self.nu_fac[None, :] + w_de0_v[:, None] * f_de
        bad_e2 = bad_lnf | np.any(E2_100 <= 0.0, axis=1)
        # Also reject extreme early DE at recombination (Omega_DE(z_star) > 0.2 violates compressed CMB validity)
        ode_hi = (w_de0_v * f_de[:, -1]) / np.maximum(E2_100[:, -1], 1e-30)
        bad_e2 |= (ode_hi > 0.2)
        E_100 = np.sqrt(np.maximum(E2_100, 1e-30))
        inv_E100 = 1.0 / E_100

        c_over_100 = co.C_KM_S / 100.0
        # Low-z comoving distances D_M(z) in Mpc for bao_uz and sn_z[1:]
        int_low = inv_E100[:, self.s_low] @ self.W_low.T  # (Bv, n_bao_uz + n_sn-1)
        DM_bao = c_over_100 * int_low[:, : self.n_bao_uz]
        DH_bao = c_over_100 * inv_E100[:, self.s_bao]

        # Sound horizon at drag epoch (Aizpuru+21 z_d + direct integral)
        z_d = co.z_drag_aizpuru(wb_v, wm_v)
        r_d = self._rs_batch(wb_v, wbc_v, z_d)

        # BAO observable vector (Bv, 13)
        dm_t = DM_bao[:, self.bao_uz_idx]
        dh_t = DH_bao[:, self.bao_uz_idx]
        pred_bao = np.empty((len(wb_v), len(self.bao_z)), dtype=np.float64)
        pred_bao[:, self.bao_is_dm] = dm_t[:, self.bao_is_dm] / r_d[:, None]
        pred_bao[:, self.bao_is_dh] = dh_t[:, self.bao_is_dh] / r_d[:, None]
        z_dv = self.bao_z[self.bao_is_dv]
        pred_bao[:, self.bao_is_dv] = ((z_dv[None, :] * dm_t[:, self.bao_is_dv] ** 2 * dh_t[:, self.bao_is_dv]) ** (1.0 / 3.0)) / r_d[:, None]
        res_bao = pred_bao - self.bao_y[None, :]
        chi2_bao = np.einsum("bi,ij,bj->b", res_bao, self.bao_invcov, res_bao)

        # CMB distance to z_star (exact correction from z_star_ref=1090 to z_star)
        if self.cmb_mode == "desi25":
            z_star = co.z_star_tau1(wb_v, wm_v)
        elif self.cmb_mode == "chen19":
            z_star = co.z_star_aizpuru(wb_v, wm_v)
        else:
            raise ValueError(f"Unknown cmb_mode: {self.cmb_mode}")
        int_to_ref = inv_E100[:, self.s_low] @ self.w_q_low
        if len(self.z_q_mid) > 0:
            int_to_ref = int_to_ref + inv_E100[:, self.s_mid] @ self.w_q_mid
        int_to_ref = int_to_ref + inv_E100[:, self.s_hi] @ self.w_q_hi
        # Small midpoint correction from z_star_ref to z_star (exact to <1e-10 since |dz| < 3)
        z_m = 0.5 * (self.z_star_ref + z_star)
        a_m = 1.0 / (1.0 + z_m)
        # At z ~ 1090, w_de0 * f_de is negligible or taken at self.all_z[-1]
        E2_m = wbc_v * (1.0 + z_m) ** 3 + self.omega_r_ur * (1.0 + z_m) ** 4
        if self.sum_mnu > 0.0:
            E2_m = E2_m + self.omega_nu_rel * (1.0 + (self.ay * a_m) ** 1.83) ** (1.0 / 1.83) * (1.0 + z_m) ** 4
        E2_m = E2_m + w_de0_v * f_de[:, -1] * ((1.0 + z_m) / (1.0 + self.z_star_ref)) ** 3
        DM_star = c_over_100 * (int_to_ref + (z_star - self.z_star_ref) / np.sqrt(np.maximum(E2_m, 1e-30)))
        r_star = self._rs_batch(wb_v, wbc_v, z_star)

        if self.cmb_mode == "desi25":
            theta_star = r_star / DM_star
            vec = np.column_stack([theta_star, wb_v, wbc_v]) - CMB_DESI25_MU[None, :]
            chi2_cmb = np.einsum("bi,ij,bj->b", vec, CMB_DESI25_INVCOV, vec)
        else:
            l_A = np.pi * DM_star / r_star
            R = np.sqrt(wm_v) * DM_star / c_over_100
            vec = np.column_stack([R, l_A, wb_v]) - CMB_CHEN19_MU[None, :]
            chi2_cmb = np.einsum("bi,ij,bj->b", vec, CMB_CHEN19_INVCOV, vec)

        # SN chi^2 (exact compressed quadratic form)
        if self.has_sn:
            DM_sn = c_over_100 * int_low[:, self.n_bao_uz :]
            g0 = 5.0 * np.log10(c_over_100 / h_v)[:, None]
            g_rest = 5.0 * np.log10(DM_sn / self.sn_z[1:][None, :])
            g = np.concatenate([g0, g_rest], axis=1)
            chi2_sn = np.einsum("bi,ij,bj->b", g, self.sn_M, g) - 2.0 * (g @ self.sn_v) + self.sn_c0
        else:
            chi2_sn = np.zeros(len(wb_v), dtype=np.float64)

        tot = chi2_bao + chi2_cmb + chi2_sn
        tot[bad_e2] = np.inf
        out[valid] = tot
        if return_parts:
            return out, dict(chi2_bao=chi2_bao, chi2_cmb=chi2_cmb, chi2_sn=chi2_sn, valid=valid)
        return out
