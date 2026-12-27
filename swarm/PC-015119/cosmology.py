"""Vectorized flat-FLRW cosmology, CLASS/HYREC-2 calibrated sound horizon, and dark-energy models."""
import numpy as np

C_KM_S = 299792.458
T_CMB = 2.7255
# Exact Stefan-Boltzmann photon density parameter: omega_g = 2.47282e-5 * (T_CMB/2.7255)^4
OMEGA_G = 2.47282e-5
N_EFF = 3.044
SUM_MNU = 0.06  # eV, standard Planck/DESI baseline (1 massive eigenstate)
F_NU_RATIO = (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0)


def _neutrino_params(sum_mnu=SUM_MNU):
    if sum_mnu <= 0.0:
        return OMEGA_G * (1.0 + N_EFF * F_NU_RATIO), 0.0, 0.0, 0.0
    wnu = sum_mnu / 93.14
    n_massless = N_EFF - 1.0132
    omega_r_ur = OMEGA_G * (1.0 + n_massless * F_NU_RATIO)
    omega_nu_rel = OMEGA_G * F_NU_RATIO * 1.0132
    # Exact Komatsu et al. (2011) transition matched to omega_nu(a=1) = wnu
    kT_nu_eV = (4.0 / 11.0) ** (1.0 / 3.0) * (N_EFF / 3.0) ** 0.25 * T_CMB * 8.617333262e-5
    y1 = sum_mnu / kT_nu_eV
    a_coeff = (wnu / omega_nu_rel) / y1
    return omega_r_ur, omega_nu_rel, a_coeff * y1, wnu


OMEGA_R_UR_006, OMEGA_NU_REL_006, AY_006, WNU_006 = _neutrino_params(0.06)
OMEGA_R_UR_000, _, _, _ = _neutrino_params(0.0)


def z_drag_aizpuru(wb, wm):
    """CLASS+HYREC-2 calibrated drag redshift (Aizpuru, Arjona & Nesseris 2021, Eq. 14; 0.001% acc.)."""
    return (1.0 + 428.169 * wb ** 0.256459 * wm ** 0.616388 + 925.56 * wm ** 0.751615) / (wm ** 0.714129)


def z_star_aizpuru(wb, wm):
    """CLASS+HYREC-2 calibrated visibility-peak decoupling redshift (Aizpuru+21, Eq. 16)."""
    return (391.672 * wm ** (-0.372296) + 937.422 * wb ** (-0.97966)) / (
        wm ** (-0.0192951) * wb ** (-0.93681)
    ) + wm ** (-0.731631)


def z_star_tau1(wb, wm):
    """CAMB optical-depth tau(z_*)=1 decoupling redshift calibrated to Planck 2018 Table 2.

    Hu & Sugiyama (1996) minus 1.988 reproduces Planck 2018 TT,TE,EE+lowE+lensing (1089.92),
    TT,TE,EE+lowE (1089.95), and TT+lowE (1090.30) to |Delta z_*| <= 0.016 (<0.002% in theta_*).
    """
    g1 = 0.0783 * wb ** (-0.238) / (1.0 + 39.5 * wb ** 0.763)
    g2 = 0.560 / (1.0 + 21.1 * wb ** 1.81)
    return 1048.0 * (1.0 + 0.00124 * wb ** (-0.738)) * (1.0 + g1 * wm ** g2) - 1.988


def rd_aizpuru_mnu(wb, wm, wnu):
    """CLASS+HYREC-2 calibrated r_s(z_d) in Mpc with massive neutrinos (Aizpuru+21, Eq. 10; 0.0076% acc.)."""
    num = 0.0034917 * np.exp(-19.972694 * (0.000336186 + wnu) ** 2)
    den = 0.0000305 * wb ** 0.22752 + 0.00003142567 * wm ** 0.5453798 + 374.14994 * (wb * wm) ** 4.022356899
    return num / den


def sound_horizon_integral(wb, wbc, z_end, sum_mnu=SUM_MNU, n_gl=128):
    """Direct numerical integral of comoving sound horizon r_s(z_end) in Mpc."""
    wb = np.atleast_1d(wb)
    wbc = np.atleast_1d(wbc)
    z_end = np.atleast_1d(z_end)
    if sum_mnu > 0.0:
        omega_r_ur, omega_nu_rel, ay, _ = _neutrino_params(sum_mnu)
    else:
        omega_r_ur, omega_nu_rel, ay = OMEGA_R_UR_000, 0.0, 0.0
    t0 = np.log(1e-9)
    t1 = np.log(1.0 / (1.0 + z_end))
    x, wt = np.polynomial.legendre.leggauss(n_gl)
    t = 0.5 * (t1 - t0)[:, None] * x[None, :] + 0.5 * (t1 + t0)[:, None]
    wgt = 0.5 * (t1 - t0)[:, None] * wt[None, :]
    a = np.exp(t)
    rho_h2 = wbc[:, None] / a ** 3 + omega_r_ur / a ** 4
    if sum_mnu > 0.0:
        rho_h2 = rho_h2 + omega_nu_rel * (1.0 + (ay * a) ** 1.83) ** (1.0 / 1.83) / a ** 4
    Rb = (3.0 * wb[:, None] / (4.0 * OMEGA_G)) * a
    cs_over_c = 1.0 / np.sqrt(3.0 * (1.0 + Rb))
    return (C_KM_S / 100.0) * np.sum(wgt * cs_over_c / (a * np.sqrt(rho_h2)), axis=1)


# ---------------------------------------------------------------------------
# Dark-energy basis / parameterization definitions
# Each model exposes w(a, p_de) where a is (M,) and p_de is (B, d_de), returning (B, M).
# Also analytic f_de(z, p_de) where available, else exact GL quadrature in ln(1+z).
# ---------------------------------------------------------------------------

def _cheb_T_all(x, max_n):
    """Evaluate Chebyshev T_0(x) .. T_{max_n}(x), returning shape (max_n+1, len(x))."""
    x = np.asarray(x, dtype=np.float64)
    T = np.empty((max_n + 1,) + x.shape, dtype=np.float64)
    T[0] = 1.0
    if max_n >= 1:
        T[1] = x
    for k in range(2, max_n + 1):
        T[k] = 2.0 * x * T[k - 1] - T[k - 2]
    return T


def _natural_cubic_spline_basis(a_eval, knots):
    """Basis matrix S of shape (len(knots), len(a_eval)) so spline(a) = y @ S.

    Natural boundary conditions (second derivative = 0 at knots[0] and knots[-1]).
    For a < knots[0], clamped flat to y[0].
    """
    knots = np.asarray(knots, dtype=np.float64)
    K = len(knots)
    h = np.diff(knots)
    # Build tridiagonal system for second derivatives M_j = s''(a_j) = A @ y
    A = np.zeros((K, K), dtype=np.float64)
    R = np.zeros((K, K), dtype=np.float64)
    A[0, 0] = 1.0
    A[-1, -1] = 1.0
    for j in range(1, K - 1):
        A[j, j - 1] = h[j - 1] / 6.0
        A[j, j] = (h[j - 1] + h[j]) / 3.0
        A[j, j + 1] = h[j] / 6.0
        R[j, j - 1] = 1.0 / h[j - 1]
        R[j, j] = -(1.0 / h[j - 1] + 1.0 / h[j])
        R[j, j + 1] = 1.0 / h[j]
    M_mat = np.linalg.solve(A, R)  # (K, K): second derivs per unit y

    a_eval = np.asarray(a_eval, dtype=np.float64)
    a_c = np.clip(a_eval, knots[0], knots[-1])
    S = np.zeros((K, len(a_c)), dtype=np.float64)
    idx = np.clip(np.searchsorted(knots, a_c, side="right") - 1, 0, K - 2)
    for m, j in enumerate(idx):
        hj = h[j]
        t0 = (knots[j + 1] - a_c[m]) / hj
        t1 = (a_c[m] - knots[j]) / hj
        S[j, m] += t0
        S[j + 1, m] += t1
        S[:, m] += (hj * hj / 6.0) * ((t0 ** 3 - t0) * M_mat[j, :] + (t1 ** 3 - t1) * M_mat[j + 1, :])
    return S


def gp_kernel_matrix(x1, x2, ell, kernel="rbf"):
    r = np.abs(x1[:, None] - x2[None, :]) / ell
    if kernel == "rbf":
        return np.exp(-0.5 * r * r)
    elif kernel == "matern52":
        s5 = np.sqrt(5.0) * r
        return (1.0 + s5 + (5.0 / 3.0) * r * r) * np.exp(-s5)
    elif kernel == "matern32":
        s3 = np.sqrt(3.0) * r
        return (1.0 + s3) * np.exp(-s3)
    else:
        raise ValueError(f"Unknown kernel: {kernel}")


class GPBasis:
    """Exact Karhunen-Loeve eigenbasis for a zero-mean GP on a in [a_min, 1] (or z in [0, z_max])."""

    def __init__(self, ell, kernel="rbf", space="a", z_max=3.5, n_grid=80, var_tol=1e-4, max_rank=None):
        self.ell = float(ell)
        self.kernel = kernel
        self.space = space
        self.z_max = float(z_max)
        self.a_min = 1.0 / (1.0 + self.z_max)
        self.n_grid = int(n_grid)
        self.var_tol = float(var_tol)

        # Gauss-Legendre quadrature nodes on coordinate domain
        xg, wg = np.polynomial.legendre.leggauss(self.n_grid)
        if space == "a":
            self.u_min, self.u_max = self.a_min, 1.0
        elif space == "z":
            self.u_min, self.u_max = 0.0, self.z_max
        else:
            raise ValueError(f"Unknown space: {space}")
        self.u_grid = 0.5 * (self.u_max - self.u_min) * xg + 0.5 * (self.u_max + self.u_min)
        self.w_grid = 0.5 * (self.u_max - self.u_min) * wg
        # Symmetric Nystrom eigenproblem: sqrt(w) K sqrt(w) v = lam v
        sw = np.sqrt(self.w_grid)
        K = gp_kernel_matrix(self.u_grid, self.u_grid, self.ell, self.kernel)
        Ks = (sw[:, None] * K) * sw[None, :]
        Ks = 0.5 * (Ks + Ks.T)
        evals, evecs = np.linalg.eigh(Ks)
        idx = np.argsort(evals)[::-1]
        evals = np.maximum(evals[idx], 0.0)
        evecs = evecs[:, idx]
        total_var = float(np.sum(evals))
        cum_frac = np.cumsum(evals) / total_var
        r = int(np.searchsorted(cum_frac, 1.0 - var_tol) + 1)
        if max_rank is not None:
            r = min(r, int(max_rank))
        r = min(r, self.n_grid)
        self.rank = r
        self.evals = evals[:r]
        self.var_captured = float(np.sum(self.evals) / total_var)
        self.total_var = total_var
        # Weighted eigenvectors u_j = v_j * sqrt(w_grid) so K(u, u_grid) u_j / sqrt(lam_j) gives Nystrom eigenfunction
        self.nystrom_weights = (evecs[:, :r] * sw[:, None]) / np.sqrt(self.evals[None, :])  # (n_grid, r)

    def eval_basis(self, a_eval, highz_mode="clamp"):
        """Return Phi of shape (r, len(a_eval)) such that f(a) = sigma_f * (xi @ Phi) for xi ~ N(0, I_r)."""
        a_eval = np.asarray(a_eval, dtype=np.float64)
        if self.space == "a":
            u = np.clip(a_eval, self.a_min, 1.0)
            outside = a_eval < self.a_min
        else:
            z = 1.0 / a_eval - 1.0
            u = np.clip(z, 0.0, self.z_max)
            outside = z > self.z_max
        K_eu = gp_kernel_matrix(u, self.u_grid, self.ell, self.kernel)  # (M, n_grid)
        Phi = (K_eu @ self.nystrom_weights).T  # (r, M)
        if highz_mode == "taper_lcdm" and np.any(outside):
            # Smooth exponential taper back to w=-1 over Delta z ~ 1 (matching DESI DR2 App. C)
            z = 1.0 / a_eval - 1.0
            taper = np.where(outside, np.exp(-((z - self.z_max) / 1.0) ** 2), 1.0)
            Phi = Phi * taper[None, :]
        elif highz_mode == "zero" and np.any(outside):
            Phi[:, outside] = 0.0
        return Phi


def two_param_shape(name, a):
    """Shape function g(a) in w(a) = w0 + wa * g(a) with g(1) = 0."""
    a = np.asarray(a, dtype=np.float64)
    if name == "CPL":
        return 1.0 - a
    elif name == "BA":
        return (1.0 - a) / (a * a + (1.0 - a) ** 2)
    elif name == "JBP":
        return a * (1.0 - a)
    elif name == "EXP":
        return np.exp(1.0 - a) - 1.0
    elif name == "LOG":
        return -np.log(a)
    elif name == "LOGb":
        return -(a * np.log(1.0 + 1.0 / a) - np.log(2.0))
    elif name == "Pade1":
        return (1.0 - a) / (2.0 - a)
    elif name == "SIN":
        return -(a * np.sin(1.0 / a) - np.sin(1.0))
    else:
        raise ValueError(f"Unknown 2-param shape: {name}")


TWO_PARAM_MODELS = ["CPL", "BA", "JBP", "EXP", "LOG", "LOGb", "Pade1", "SIN"]


def de_w_and_lnf(model_spec, a_nodes, p_de):
    """Evaluate w(a_nodes) and ln f_DE(a_nodes) for a batch of DE parameter vectors p_de (B, d_de).

    model_spec is a dict with key 'type':
      - 'LCDM': d_de=0
      - 'wCDM': d_de=1, p_de=[w0]
      - '2param': 'name' in TWO_PARAM_MODELS, p_de=[w0, wa]
      - 'Pade01': p_de=[w0, wa], w(a) = w0 / (1 + wa * (1 - a))
      - 'Pade_gen': p_de=[w0, wa, b], w(a) = w0 + wa * (1 - a) / (1 + b * (1 - a))
      - 'Thawing': p_de=[w0, p] (or fixed 'p'), optional 'b' (default 0.5 for DESI DR2 Eq. 15
        algebraic thawing: 1+w(a) = (1+w0) a^p [(1+b)/(1+b a^-3)]^(1-p/3); b=0 gives simplified
        power-law variant 1+w(a) = (1+w0) a^p)
      - 'LinearBasis': 'Phi' (d_de, len(a_nodes)) and optional quadrature info for exact ln f_DE
    """
    mtype = model_spec["type"]
    B = p_de.shape[0]
    if mtype == "LCDM":
        return -np.ones((B, len(a_nodes))), np.zeros((B, len(a_nodes)))
    elif mtype == "wCDM":
        w0 = p_de[:, 0:1]
        return np.broadcast_to(w0, (B, len(a_nodes))).copy(), -3.0 * (1.0 + w0) * np.log(a_nodes)[None, :]
    elif mtype == "2param":
        nm = model_spec["name"]
        w0 = p_de[:, 0:1]
        wa = p_de[:, 1:2]
        a = a_nodes[None, :]
        w = w0 + wa * two_param_shape(nm, a)
        if nm == "CPL":
            lnf = -3.0 * (1.0 + w0 + wa) * np.log(a) - 3.0 * wa * (1.0 - a)
        elif nm == "BA":
            z = 1.0 / a - 1.0
            lnf = 3.0 * (1.0 + w0) * np.log1p(z) + 1.5 * wa * np.log1p(z * z)
        elif nm == "JBP":
            lnf = -3.0 * (1.0 + w0) * np.log(a) + 1.5 * wa * (1.0 - a) ** 2
        elif nm == "LOG":
            lnf = -3.0 * (1.0 + w0) * np.log(a) + 1.5 * wa * (np.log(a)) ** 2
        elif nm == "Pade1":
            # int_a^1 (1-a')/(a'(2-a')) da' = -0.5 ln a - 0.5 ln(2-a)
            lnf = -3.0 * (1.0 + w0) * np.log(a) - 1.5 * wa * (np.log(a) + np.log(2.0 - a))
        else:
            # Numerical via precomputed quadrature matrix Q_int (M_q, len(a_nodes))? Handled below
            lnf = None
        return w, lnf
    elif mtype == "Pade01":
        w0 = p_de[:, 0:1]
        wa = p_de[:, 1:2]
        a = a_nodes[None, :]
        w = w0 / (1.0 + wa * (1.0 - a))
        # Exact integral: 3 int_a^1 (1 + w0/(1 + wa - wa*a')) da'/a'
        # = -3 ln a + 3 w0/(1+wa) * ln((1 + wa - wa*a)/a)
        # Note: if wa = -1, pole at a=0; guard 1+wa>0 in prior!
        lnf = -3.0 * np.log(a) + (3.0 * w0 / (1.0 + wa)) * np.log((1.0 + wa * (1.0 - a)) / a)
        return w, lnf
    elif mtype == "Pade_gen":
        w0 = p_de[:, 0:1]
        wa = p_de[:, 1:2]
        b = p_de[:, 2:3]
        a = a_nodes[None, :]
        w = w0 + wa * (1.0 - a) / (1.0 + b * (1.0 - a))
        # Exact integral: int_a^1 (1-a')/(a'(1+b-b a')) da' = (1/(1+b)) * [ -ln a - ln(1 + b(1-a))/b ]
        # Wait: verify derivative w.r.t. a of F(a) = (1/(1+b)) * (-ln a - ln(1+b-ba)/b):
        # F'(a) = (1/(1+b)) * (-1/a + 1/(1+b-ba)) = (1/(1+b)) * (-(1+b-ba)+a)/(a(1+b-ba)) = -(1-a)/(a(1+b-ba))! EXACT!
        # Handle b -> 0 cleanly: ln(1 + b(1-a))/b -> (1-a) - 0.5 b (1-a)^2 + ...
        u = b * (1.0 - a)
        log_over_b = np.where(np.abs(u) > 1e-4, np.log1p(u) / np.where(np.abs(b) > 1e-12, b, 1.0),
                              (1.0 - a) * (1.0 - 0.5 * u + u * u / 3.0 - u ** 3 / 4.0))
        I = (-np.log(a) - log_over_b) / (1.0 + b)
        lnf = -3.0 * (1.0 + w0) * np.log(a) + 3.0 * wa * I
        return w, lnf
    elif mtype == "Thawing":
        w0 = p_de[:, 0:1]
        if "p_fixed" in model_spec:
            p = model_spec["p_fixed"]
        else:
            p = p_de[:, 1:2]
        b = float(model_spec.get("b", 0.5))
        a = a_nodes[None, :]
        if b > 0.0:
            # DESI DR2 Eq. (15) (arXiv:2503.14743):
            # 1 + w(a) = (1 + w0) a^p [(1 + b)/(1 + b a^-3)]^(1 - p/3)
            #          = (1 + w0) a^3 [(a^3 + b)/(1 + b)]^(p/3 - 1)  (underflow-safe)
            r = (a ** 3 + b) / (1.0 + b)
            L = np.log(r)
            w = -1.0 + (1.0 + w0) * (a ** 3) * np.exp((p / 3.0 - 1.0) * L)
            # Exact integral: 3 int_a^1 (1+w)/a' da' = 3(1+w0)(1+b)/p * [1 - r^(p/3)]
            x = (p / 3.0) * L
            if np.ndim(p) == 0:
                if abs(p) > 1e-6:
                    fac = -np.expm1(x) / p
                else:
                    fac = -(L / 3.0) * (1.0 + 0.5 * x + x * x / 6.0 + x ** 3 / 24.0)
            else:
                p_safe = np.where(np.abs(p) > 1e-12, p, 1.0)
                fac = np.where(
                    np.abs(x) > 1e-7,
                    -np.expm1(x) / p_safe,
                    -(L / 3.0) * (1.0 + 0.5 * x + x * x / 6.0 + x ** 3 / 24.0),
                )
            lnf = 3.0 * (1.0 + w0) * (1.0 + b) * fac
        else:
            # Simplified b=0 power-law variant: 1 + w(a) = (1 + w0) a^p
            ln_a = np.log(a)
            w = -1.0 + (1.0 + w0) * np.exp(p * ln_a)
            # Exact integral: 3 (1 + w0) (1 - a^p) / p
            x = p * ln_a
            if np.ndim(p) == 0:
                if abs(p) > 1e-6:
                    fac = -np.expm1(x) / p
                else:
                    fac = -ln_a * (1.0 + 0.5 * x + x * x / 6.0 + x ** 3 / 24.0)
            else:
                p_safe = np.where(np.abs(p) > 1e-12, p, 1.0)
                fac = np.where(
                    np.abs(x) > 1e-7,
                    -np.expm1(x) / p_safe,
                    -ln_a * (1.0 + 0.5 * x + x * x / 6.0 + x ** 3 / 24.0),
                )
            lnf = 3.0 * (1.0 + w0) * fac
        return w, lnf
    elif mtype == "LinearBasis":
        # Phi_a: (d_de, M_a), I_a: (d_de, M_a) where I_a[k, m] = 3 * int_{a_m}^1 phi_k(a') da'/a'
        w = -1.0 + p_de @ model_spec["Phi_a"]
        lnf = p_de @ model_spec["I_a"]
        return w, lnf
    else:
        raise ValueError(f"Unknown model type: {mtype}")


def precompute_linear_basis_integrals(basis_func, z_eval_nodes, n_gl_int=64, z_split=3.5):
    """For w(a) = -1 + sum_k c_k phi_k(a), precompute Phi_a(k, z) and I_a(k, z) = 3 int_0^z phi_k(z')/(1+z') dz'.

    Integrates piecewise on [0, z_split] and [z_split, z] using GL quadrature in ln(1+z).
    """
    z_eval_nodes = np.asarray(z_eval_nodes, dtype=np.float64)
    a_eval = 1.0 / (1.0 + z_eval_nodes)
    Phi_eval = basis_func(a_eval)  # (d, M)
    d = Phi_eval.shape[0]
    x, wt = np.polynomial.legendre.leggauss(n_gl_int)
    I_eval = np.zeros((d, len(z_eval_nodes)), dtype=np.float64)
    t_eval = np.log1p(z_eval_nodes)
    t_split = np.log1p(z_split)
    for idx, (zi, ti) in enumerate(zip(z_eval_nodes, t_eval)):
        if ti == 0.0:
            continue
        if zi <= z_split + 1e-12:
            tq = 0.5 * ti * (x + 1.0)
            wq = 0.5 * ti * wt
            aq = np.exp(-tq)
            I_eval[:, idx] = 3.0 * (basis_func(aq) @ wq)
        else:
            tq1 = 0.5 * t_split * (x + 1.0)
            wq1 = 0.5 * t_split * wt
            aq1 = np.exp(-tq1)
            val1 = 3.0 * (basis_func(aq1) @ wq1)
            tq2 = 0.5 * (ti - t_split) * (x + 1.0) + t_split
            wq2 = 0.5 * (ti - t_split) * wt
            aq2 = np.exp(-tq2)
            val2 = 3.0 * (basis_func(aq2) @ wq2)
            I_eval[:, idx] = val1 + val2
    return Phi_eval, I_eval
