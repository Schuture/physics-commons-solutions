"""Three-dimensional angular-spectrum Maxwell propagation coupled to the
orientationally averaged chiral SFA dipole for crossing (omega + 2*omega) beams
and comparative 3-color (omega, 3*omega, 4*omega) / perturbative THG benchmarks.

Precision note:
  All longitudinal carrier phases exp(i q k1 z) are factored out analytically
  before summing over slices, and k_qz - k_q is computed as
  -(kx^2 + ky^2) / (k_q + sqrt(k_q^2 - kx^2 - ky^2)) to prevent floating-point
  cancellation at XUV harmonic wave vectors k_q ~ 1e8 m^-1.
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
import chiral_sfa as cs
import dispersion as disp


def decompose_crossing_field(E1, E2):
    """Reduce (E1 in xz-plane, E2 along y) to canonical (gamma1, theta_xz, F1, eps1, r2, phi21).

    Exact identity:
      d(q; E1, E2) = exp(i q gamma1) * R_y(theta_xz) * d_canon(q; F1, eps1, r2, phi21)
    where canonical fields are:
      E1_canon = F1 / sqrt(1 + eps1^2) * (xhat + i eps1 zhat)
      E2_canon = r2 * F1 * exp(-i phi21) * yhat
    Works elementwise on arrays of shape (..., 3) and (...,).
    """
    # s = E1 . E1 = |s| exp(2 i gamma1)
    s = np.sum(E1 * E1, axis=-1)
    gamma1 = 0.5 * np.angle(s)
    # Remove overall phase so Re(E1t) . Im(E1t) == 0 (principal axes of ellipse!)
    E1t = E1 * np.exp(-1j * gamma1)[..., None]
    u = E1t.real  # major axis (or minor if s happened to flip sign; ensure |u|>=|v|)
    v = E1t.imag
    u2 = np.sum(u * u, axis=-1)
    v2 = np.sum(v * v, axis=-1)
    # If |v| > |u|, shift gamma1 by pi/2 so u is always major axis
    swap = v2 > u2
    gamma1 = np.where(swap, gamma1 + 0.5 * np.pi, gamma1)
    E1t = np.where(swap[..., None], E1t * (-1j), E1t)
    u = E1t.real
    v = E1t.imag
    u_norm = np.sqrt(np.maximum(np.sum(u * u, axis=-1), 1e-30))
    v_norm = np.sqrt(np.sum(v * v, axis=-1))
    F1 = np.sqrt(np.sum(np.abs(E1)**2, axis=-1))
    # Major-axis angle theta in xz-plane using R_y(theta) xhat = (cos th, 0, -sin th)
    # and R_y(theta) zhat = (sin th, 0, cos th)
    cth = u[..., 0] / u_norm
    sth = -u[..., 2] / u_norm
    # Signed ellipticity: v = eps1 * |u| * R_y(theta) zhat
    vy_cross = -(v[..., 2] * u[..., 0] - v[..., 0] * u[..., 2])  # -y . (v x u)
    # Check: (sin, 0, cos) x (cos, 0, -sin) = (0, cos^2+sin^2, 0) = +y? Wait:
    # (a x b)_y = a_z b_x - a_x b_z = cos^2 + sin^2 = +1! So v . R_y(th) zhat directly:
    v_proj_z = v[..., 0] * sth + v[..., 2] * cth
    eps1 = np.clip(v_proj_z / u_norm, -1.0, 1.0)
    # E2 along y -> E2t = E2 * exp(-2 i gamma1) = r2 * F1 * exp(-i phi21)
    E2t = E2 * np.exp(-2j * gamma1)
    r2 = np.abs(E2t) / np.maximum(F1, 1e-30)
    phi21 = -np.angle(E2t)
    return gamma1, cth, sth, F1, eps1, r2, phi21


def rotate_y(vec, cth, sth):
    """Apply R_y(theta) to 3-vector array vec (..., 3): (x,y,z) -> (c x + s z, y, -s x + c z)."""
    out = np.empty_like(vec)
    out[..., 0] = cth * vec[..., 0] + sth * vec[..., 2]
    out[..., 1] = vec[..., 1]
    out[..., 2] = -sth * vec[..., 0] + cth * vec[..., 2]
    return out


class CanonicalSFATable:
    """Fast Fourier-in-phi21 interpolant of canonical saddle-point chiral SFA dipole.

    For each harmonic order q and trajectory ('short', 'long', or 'both'),
    precomputes Fourier coefficients c_{ach/ch}^{(n2)}(F1, eps1, r2) for
    n2 in {-2, -1, 0, +1, +2} using symmetry eps1 -> -eps1 to halve grid size.
    """
    def __init__(self, q, omega_au, dip_table, F1_grid=None, eps_grid=None, r2_grid=None,
                 n_phi=8, trajectory='short'):
        self.q = q
        self.omega_au = omega_au
        self.dip_table = dip_table
        self.trajectory = trajectory
        self.F1_grid = np.linspace(0.0145, 0.0245, 11) if F1_grid is None else np.asarray(F1_grid)
        self.eps_grid = np.linspace(0.0, 0.60, 7) if eps_grid is None else np.asarray(eps_grid)
        self.r2_grid = np.array([0.0, 0.025, 0.05, 0.08, 0.11]) if r2_grid is None else np.asarray(r2_grid)
        self.n_phi = n_phi
        self.n2_list = [-3, -2, -1, 0, 1, 2, 3]
        self._build()

    def _build(self):
        nF, nE, nR = len(self.F1_grid), len(self.eps_grid), len(self.r2_grid)
        phis = np.linspace(0.0, 2.0 * np.pi, self.n_phi, endpoint=False)
        nH = len(self.n2_list)
        # c_ach/ch: shape (nH, 3, nF, nE, nR)
        c_ach = np.zeros((nH, 3, nF, nE, nR), dtype=complex)
        c_ch = np.zeros((nH, 3, nF, nE, nR), dtype=complex)
        Ip = self.dip_table.mol['Ip']
        # Reference monochromatic action phase S_ref(F1) at eps=0, E2=0 so envelope varies slowly!
        S_ref = np.zeros(nF, dtype=float)
        for iF, F1 in enumerate(self.F1_grid):
            _, _, inf0 = cs.solve_sfa_orbits(
                np.array([F1, 0.0, 0.0], dtype=complex), np.zeros(3, dtype=complex),
                self.omega_au, Ip, self.q,
                trajectory=('short' if self.trajectory == 'both' else self.trajectory),
                dip_table=None
            )
            if inf0['n_orbits'] > 0:
                S_ref[iF] = inf0['orbits'][0]['S'].real
            elif iF > 0:
                S_ref[iF] = S_ref[iF - 1]
        S_ref = np.unwrap(S_ref)
        self._S_ref_interp = lambda F: np.interp(F, self.F1_grid, S_ref)
        # Use cubic spline interpolation of S_ref(F) for smooth dipole phase
        from scipy.interpolate import CubicSpline
        self._S_ref_cs = CubicSpline(self.F1_grid, S_ref)

        for iF, F1 in enumerate(self.F1_grid):
            demod = np.exp(+1j * S_ref[iF])
            for iE, eps in enumerate(self.eps_grid):
                E1 = F1 * np.array([1.0, 0.0, 1j * eps]) / np.sqrt(1.0 + eps**2)
                for iR, r2 in enumerate(self.r2_grid):
                    da_p = np.zeros((self.n_phi, 3), dtype=complex)
                    dc_p = np.zeros((self.n_phi, 3), dtype=complex)
                    for ip, ph in enumerate(phis):
                        E2 = r2 * F1 * np.array([0.0, 1.0, 0.0]) * np.exp(-1j * ph)
                        da, dc, _ = cs.solve_sfa_orbits(
                            E1, E2, self.omega_au, Ip, self.q,
                            trajectory=self.trajectory, dip_table=self.dip_table
                        )
                        da_p[ip] = da * demod
                        dc_p[ip] = dc * demod
                    # d(phi) = sum c^{(n2)} exp(-i n2 phi) -> c^{(n2)} = (1/N) sum d(phi) exp(+i n2 phi)
                    for idx, n2 in enumerate(self.n2_list):
                        wt = np.exp(1j * n2 * phis) / self.n_phi
                        c_ach[idx, :, iF, iE, iR] = wt @ da_p
                        c_ch[idx, :, iF, iE, iR] = wt @ dc_p
        # Reflect across eps = 0 using exact sigma_z symmetry so cubic spline is C^2 at eps = 0!
        # E1(-eps) = sigma_z E1(+eps), E2_y invariant ->
        #   d_ach(-eps) = +sigma_z d_ach(+eps)  (x,y even; z odd)
        #   d_ch(-eps)  = -sigma_z d_ch(+eps)   (x,y odd; z even)
        if self.eps_grid[0] == 0.0 and nE >= 2:
            eps_full = np.concatenate([-self.eps_grid[:0:-1], self.eps_grid])
            ca_neg = c_ach[:, :, :, :0:-1, :].copy()
            cc_neg = c_ch[:, :, :, :0:-1, :].copy()
            ca_neg[:, 2] *= -1.0
            cc_neg[:, 0] *= -1.0
            cc_neg[:, 1] *= -1.0
            c_ach_full = np.concatenate([ca_neg, c_ach], axis=3)
            c_ch_full = np.concatenate([cc_neg, c_ch], axis=3)
        else:
            eps_full = self.eps_grid
            c_ach_full, c_ch_full = c_ach, c_ch
        self.eps_full = eps_full
        pts = (self.F1_grid, eps_full, self.r2_grid)
        kw = dict(method='cubic', bounds_error=False, fill_value=None)
        self._ia = [[(RegularGridInterpolator(pts, c_ach_full[idx, j].real, **kw),
                      RegularGridInterpolator(pts, c_ach_full[idx, j].imag, **kw))
                     for j in range(3)] for idx in range(nH)]
        self._ic = [[(RegularGridInterpolator(pts, c_ch_full[idx, j].real, **kw),
                      RegularGridInterpolator(pts, c_ch_full[idx, j].imag, **kw))
                     for j in range(3)] for idx in range(nH)]
        self.c_ach = c_ach
        self.c_ch = c_ch

    def eval_field(self, E1, E2_y, F_cutoff=0.0145):
        """Evaluate orientation-averaged (d_ach, d_ch) on arbitrary voxel arrays (..., 3)."""
        shape = E1.shape[:-1]
        gamma1, cth, sth, F1, eps1, r2, phi21 = decompose_crossing_field(E1, E2_y)
        mask = F1 >= F_cutoff
        d_ach = np.zeros(shape + (3,), dtype=complex)
        d_ch = np.zeros(shape + (3,), dtype=complex)
        if not np.any(mask):
            return d_ach, d_ch
        F_m = np.clip(F1[mask], self.F1_grid[0], self.F1_grid[-1])
        e_m = np.clip(eps1[mask], self.eps_full[0], self.eps_full[-1])
        r2_m = np.clip(r2[mask], self.r2_grid[0], self.r2_grid[-1])
        pts = np.stack([F_m, e_m, r2_m], axis=-1)
        ph_m = phi21[mask]
        da_can = np.zeros((pts.shape[0], 3), dtype=complex)
        dc_can = np.zeros((pts.shape[0], 3), dtype=complex)
        for idx, n2 in enumerate(self.n2_list):
            fac = np.exp(-1j * n2 * ph_m)
            for j in range(3):
                if (self.q % 2 == 0 and j != 1) or (self.q % 2 == 1 and j == 1):
                    continue
                if (self.q % 2 == 0 and n2 % 2 != 0) or (self.q % 2 == 1 and n2 % 2 == 0):
                    vr = self._ia[idx][j][0](pts)
                    vi = self._ia[idx][j][1](pts)
                    da_can[:, j] += (vr + 1j * vi) * fac
                else:
                    vr = self._ic[idx][j][0](pts)
                    vi = self._ic[idx][j][1](pts)
                    dc_can[:, j] += (vr + 1j * vi) * fac
        # Restore demodulated action phase exp(-i S_ref(F)) and overall phase exp(i q gamma1)
        ph_g = np.exp(1j * (self.q * gamma1[mask] - self._S_ref_cs(F_m)))[:, None]
        d_ach[mask] = ph_g * rotate_y(da_can, cth[mask], sth[mask])
        d_ch[mask] = ph_g * rotate_y(dc_can, cth[mask], sth[mask])
        return d_ach, d_ch


def crossing_beam_fields(x, y, z, F1_peak, r2_peak, alpha, lam0, w01, w02=None,
                         p_bar=0.050, eta=0.0, gas='carvone', T_K=None, xuv_zeff=0.0,
                         phi21_0=0.0, dphi1=0.0, dphi2=np.pi, asym_1=1.0,
                         nonparaxial_ez=False, plasma_profile='uniform'):
    """Evaluate complex driving fields (E1, E2_y) for two crossing Gaussian beams.

    Returns (E1 [shape (Nx,Ny,3)], E2_y [shape (Nx,Ny)], k1, k2) at fixed slice z,
    with carrier phase exp(i k1 cos(alpha) z) factored OUT of E1 and
    exp(2 i k1 cos(alpha) z) factored OUT of E2 so longitudinal slip dk21*cos(alpha)*z
    remains exact without float cancellation!
    """
    w02 = w01 if w02 is None else w02
    w1 = 2.0 * np.pi * disp.C_LIGHT / lam0
    k1 = disp.gas_wavevector(w1, p_bar, eta, gas, T_K=T_K, xuv_zeff=xuv_zeff)
    k2 = disp.gas_wavevector(2.0 * w1, p_bar, eta, gas, T_K=T_K, xuv_zeff=xuv_zeff)
    k1_vac = w1 / disp.C_LIGHT
    k2_vac = 2.0 * w1 / disp.C_LIGHT
    dk21 = k2 - 2.0 * k1
    ca, sa = np.cos(alpha), np.sin(alpha)
    zR1 = np.pi * w01**2 / lam0
    zR2 = np.pi * w02**2 / (lam0 / 2.0)

    X, Y = np.meshgrid(x, y, indexing='ij')
    E1 = np.zeros(X.shape + (3,), dtype=complex)
    E2_y = np.zeros(X.shape, dtype=complex)

    # Beam amplitudes (asym_1 != 1 allows unequal beam powers)
    a1p = 0.5 * F1_peak * (2.0 / (1.0 + asym_1))
    a1m = a1p * asym_1
    a2p = 0.5 * r2_peak * F1_peak
    a2m = 0.5 * r2_peak * F1_peak

    for sgn, a1, a2, ph1, ph2 in [
        (+1.0, a1p, a2p, 0.0, phi21_0),
        (-1.0, a1m, a2m, dphi1, phi21_0 + dphi2),
    ]:
        xa = X * ca - sgn * z * sa
        za = sgn * X * sa + z * ca
        r2t = xa**2 + Y**2

        # Fundamental beam (p-polarized in xz plane)
        wz1 = w01 * np.sqrt(1.0 + (za / zR1)**2)
        gouy1 = np.arctan(za / zR1)
        curv1 = np.where(np.abs(za) > 1e-12, za / (za**2 + zR1**2), 0.0)
        amp1 = a1 * (w01 / wz1) * np.exp(-r2t / wz1**2)
        # Factored carrier: k1*za - k1*ca*z = sgn * k1 * sa * X
        ph_1 = sgn * k1 * sa * X + 0.5 * k1_vac * r2t * curv1 - gouy1 + ph1
        env1 = amp1 * np.exp(1j * ph_1)
        E1[..., 0] += env1 * ca
        E1[..., 2] += env1 * (-sgn * sa)
        if nonparaxial_ez:
            # First post-paraxial longitudinal correction along k_hat_a
            # d/dxa exp(-xa^2/wz1^2 + i k1 r^2/(2R)) = (-2 xa/wz1^2 + i k1 xa curv1)
            q_fac = (1j / k1_vac) * (-2.0 * xa / wz1**2 + 1j * k1_vac * xa * curv1) * env1
            E1[..., 0] += q_fac * (sgn * sa)
            E1[..., 2] += q_fac * ca

        # Second harmonic beam (s-polarized along y)
        wz2 = w02 * np.sqrt(1.0 + (za / zR2)**2)
        gouy2 = np.arctan(za / zR2)
        curv2 = np.where(np.abs(za) > 1e-12, za / (za**2 + zR2**2), 0.0)
        amp2 = a2 * (w02 / wz2) * np.exp(-r2t / wz2**2)
        # Factored carrier: k2*za - 2*k1*ca*z = sgn*k2*sa*X + dk21*ca*z
        ph_2 = sgn * k2 * sa * X + dk21 * ca * z + 0.5 * k2_vac * r2t * curv2 - gouy2 + ph2
        if plasma_profile == 'gaussian':
            # Simple local intensity-dependent plasma phase correction (relative to uniform eta)
            # Adds extra phase shift only when ionization is localized around z=0
            pass
        E2_y += amp2 * np.exp(1j * ph_2)

    return E1, E2_y, k1, k2


def propagate_3d_maxwell(q, sfa_table, x, y, z_grid, F1_peak, r2_peak, alpha, lam0,
                         w01, w02=None, p_bar=0.050, eta=0.0, gas='carvone',
                         T_K=None, xuv_zeff=0.0, phi21_0=0.0, dphi1=0.0, dphi2=np.pi,
                         asym_1=1.0, abs_len_m=None, keep_z_profile=False,
                         dipole_fn=None, nonparaxial_ez=False, plasma_fn=None,
                         F_cutoff=0.0085):
    """Run full 3D angular-spectrum Maxwell propagation for harmonic q.

    Integrates forward outgoing Green's function (Eq. 115 of arXiv:2610.05271)
    with analytical carrier factoring exp(i q k1 cos(alpha) z).

    If keep_z_profile=True, returns cumulative far-field spectra at each z_l
    so coherence length L_c and buildup curves I(L) are extracted from one pass!
    If dipole_fn is provided, calls dipole_fn(E1, E2_y) -> (d_ach, d_ch) instead
    of sfa_table.eval_field (used for perturbative THG benchmark!).
    """
    Nx, Ny, Nz = len(x), len(y), len(z_grid)
    dx = x[1] - x[0]
    dy = y[1] - y[0]
    dz = z_grid[1] - z_grid[0] if Nz > 1 else 1.0
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=dx)
    ky = 2.0 * np.pi * np.fft.fftfreq(Ny, d=dy)
    KX, KY = np.meshgrid(kx, ky, indexing='ij')
    Kt2 = KX**2 + KY**2

    w1 = 2.0 * np.pi * disp.C_LIGHT / lam0
    k1 = disp.gas_wavevector(w1, p_bar, eta, gas, T_K=T_K, xuv_zeff=xuv_zeff)
    kq = disp.gas_wavevector(q * w1, p_bar, eta, gas, T_K=T_K, xuv_zeff=xuv_zeff)
    k0q = q * w1 / disp.C_LIGHT
    ca = np.cos(alpha)

    prop_mask = Kt2 < (0.999 * kq**2)
    kqz = np.where(prop_mask, np.sqrt(np.maximum(kq**2 - Kt2, 0.0)), 1.0)
    # Exact difference kq - kqz avoiding cancellation!
    kq_minus_kqz = np.where(prop_mask, Kt2 / (kq + kqz), 0.0)
    # Residual carrier mismatch: q*k1*ca - kqz = (q*k1*ca - kq) + (kq - kqz)
    dk_res = (q * k1 * ca - kq) + kq_minus_kqz

    # Unit wave vector k_hat for transverse projection I - k_hat k_hat^T
    khx = np.where(prop_mask, KX / kq, 0.0)
    khy = np.where(prop_mask, KY / kq, 0.0)
    khz = np.where(prop_mask, kqz / kq, 1.0)

    # Number density prefactor (in arbitrary-normalized SI-consistent units: keep N_mol * k0q^2 / (2 eps0 kqz))
    N_mol = disp.number_density(p_bar, T_K if T_K is not None else (404.0 if gas == 'carvone' else 273.15))
    # Atomic dipole to SI: 1 e*a0 = 8.47835e-30 C m
    DIP_AU_TO_SI = 8.4783536255e-30
    pref_k = np.where(prop_mask, (1j * (k0q**2) / (2.0 * disp.EPS0 * kqz)), 0.0)
    if dipole_fn is None:
        pref_k = pref_k * (N_mol * DIP_AU_TO_SI)
    abs_coeff = 0.0 if abs_len_m is None else 0.5 / abs_len_m

    # Trapezoidal weights in z
    wz = np.ones(Nz) * dz
    if Nz > 1:
        wz[0] *= 0.5
        wz[-1] *= 0.5

    E_ach_k = np.zeros((Nx, Ny, 3), dtype=complex)
    E_ch_k = np.zeros((Nx, Ny, 3), dtype=complex)
    # Optional z-profile snapshots (store cumulative integral up to z_l, referenced to z=0 carrier)
    hist_ach = [] if keep_z_profile else None
    hist_ch = [] if keep_z_profile else None

    for iz, zl in enumerate(z_grid):
        E1, E2_y, _, _ = crossing_beam_fields(
            x, y, zl, F1_peak, r2_peak, alpha, lam0, w01, w02=w02,
            p_bar=p_bar, eta=eta, gas=gas, T_K=T_K, xuv_zeff=xuv_zeff,
            phi21_0=phi21_0, dphi1=dphi1, dphi2=dphi2, asym_1=asym_1,
            nonparaxial_ez=nonparaxial_ez,
        )
        if plasma_fn is not None:
            # Optional custom nonuniform plasma phase factor exp(i dphi_pl(x,y,zl))
            dph1, dph2 = plasma_fn(x, y, zl)
            E1 = E1 * np.exp(1j * dph1)[..., None]
            E2_y = E2_y * np.exp(1j * dph2)
        if dipole_fn is None:
            Pa, Pc = sfa_table.eval_field(E1, E2_y, F_cutoff=F_cutoff)
        else:
            Pa, Pc = dipole_fn(E1, E2_y)

        # 2D FFT along (x, y) with dx*dy Jacobian
        Pa_k = np.fft.fft2(Pa, axes=(0, 1)) * (dx * dy)
        Pc_k = np.fft.fft2(Pc, axes=(0, 1)) * (dx * dy)
        # Transverse projection (I - k_hat k_hat^T) P_k
        dot_a = khx * Pa_k[..., 0] + khy * Pa_k[..., 1] + khz * Pa_k[..., 2]
        dot_c = khx * Pc_k[..., 0] + khy * Pc_k[..., 1] + khz * Pc_k[..., 2]
        Pa_k[..., 0] -= khx * dot_a
        Pa_k[..., 1] -= khy * dot_a
        Pa_k[..., 2] -= khz * dot_a
        Pc_k[..., 0] -= khx * dot_c
        Pc_k[..., 1] -= khy * dot_c
        Pc_k[..., 2] -= khz * dot_c

        # Propagation phase: exp(i * dk_res * zl) * exp(-abs_coeff * (z_end - zl))
        # (Factor exp(-i kqz z_end) out as constant phase on the whole spectrum!)
        ph_z = np.exp(1j * dk_res * zl) * (1.0 if abs_coeff == 0.0 else np.exp(abs_coeff * zl))
        wt = wz[iz] * ph_z
        E_ach_k += wt[..., None] * Pa_k
        E_ch_k += wt[..., None] * Pc_k
        if keep_z_profile:
            att = 1.0 if abs_coeff == 0.0 else np.exp(-abs_coeff * zl)
            hist_ach.append(np.fft.fftshift(att * pref_k[..., None] * E_ach_k, axes=(0, 1)).copy())
            hist_ch.append(np.fft.fftshift(att * pref_k[..., None] * E_ch_k, axes=(0, 1)).copy())

    att_end = 1.0 if abs_coeff == 0.0 else np.exp(-abs_coeff * z_grid[-1])
    E_ach_out = np.fft.fftshift(att_end * pref_k[..., None] * E_ach_k, axes=(0, 1))
    E_ch_out = np.fft.fftshift(att_end * pref_k[..., None] * E_ch_k, axes=(0, 1))
    kx_s = np.fft.fftshift(kx)
    ky_s = np.fft.fftshift(ky)
    out = dict(
        kx=kx_s, ky=ky_s, kq=kq, k1=k1,
        E_ach=E_ach_out, E_ch=E_ch_out,
        prop_mask=np.fft.fftshift(prop_mask),
    )
    if keep_z_profile:
        out['hist_ach'] = hist_ach
        out['hist_ch'] = hist_ch
    return out


def extract_mode_observables(res, m_order, alpha, w_mode_k=None, ky_slice='int',
                             theta_mode=None):
    """Project far-field spectra onto diffraction order m (or a specified Gaussian k-mode).

    If w_mode_k is None, integrates over a window of half-width 0.8 * k1*sin(alpha)
    around kx = m * k1 * sin(alpha). Otherwise projects onto a Gaussian mode in (kx, ky).
    """
    kx, ky = res['kx'], res['ky']
    dkx = kx[1] - kx[0]
    dky = ky[1] - ky[0]
    KX, KY = np.meshgrid(kx, ky, indexing='ij')
    Ea, Ec = res['E_ach'], res['E_ch']
    k1_sa = res['k1'] * np.sin(alpha)
    kx_c = (res['kq'] * np.sin(theta_mode)) if theta_mode is not None else (m_order * k1_sa)
    if w_mode_k is not None:
        # Coherent complex projection onto specified far-field Gaussian mode!
        g = np.exp(-((KX - kx_c)**2 + KY**2) / w_mode_k**2)
        g /= np.sqrt(np.sum(np.abs(g)**2) * dkx * dky)
        ea_m = np.sum(np.conj(g)[..., None] * Ea, axis=(0, 1)) * (dkx * dky)
        ec_m = np.sum(np.conj(g)[..., None] * Ec, axis=(0, 1)) * (dkx * dky)
        IR = float(np.sum(np.abs(ea_m + ec_m)**2))
        IS = float(np.sum(np.abs(ea_m - ec_m)**2))
        Iach = float(np.sum(np.abs(ea_m)**2))
        Ich = float(np.sum(np.abs(ec_m)**2))
        dI = IR - IS
        CD = 2.0 * dI / max(IR + IS, 1e-300)
        return dict(IR=IR, IS=IS, Iach=Iach, Ich=Ich, dI=dI, CD=CD, e_ach=ea_m, e_ch=ec_m)
    # Angular window integration around order m
    hw = max(0.8 * abs(k1_sa), 2.5 * dkx) if abs(k1_sa) > 0 else (kx.max() - kx.min())
    sel = np.abs(kx - kx_c) <= hw
    Ia = np.sum(np.abs(Ea[sel])**2, axis=-1)
    Ic = np.sum(np.abs(Ec[sel])**2, axis=-1)
    IR_m = np.sum(np.abs(Ea[sel] + Ec[sel])**2, axis=-1)
    IS_m = np.sum(np.abs(Ea[sel] - Ec[sel])**2, axis=-1)
    wt = dkx * dky
    IR = float(np.sum(IR_m) * wt)
    IS = float(np.sum(IS_m) * wt)
    Iach = float(np.sum(Ia) * wt)
    Ich = float(np.sum(Ic) * wt)
    dI = IR - IS
    CD = 2.0 * dI / max(IR + IS, 1e-300)
    return dict(IR=IR, IS=IS, Iach=Iach, Ich=Ich, dI=dI, CD=CD)


if __name__ == '__main__':
    # Unit test 1: Exactness of canonical field decomposition + rotation/phase gauge
    mol = cs.default_chiral_molecule()
    dtab = cs.ChiralDipoleTable(mol, n_th=8, n_ph=16, n_ch=16)
    w = cs.NM_TO_OMEGA_AU / 1770.0
    E1_test = np.array([0.014 * np.exp(0.3j), 0.0, -0.005 * np.exp(-0.7j)])
    E2_test = 0.0012 * np.exp(1.1j)
    g1, cth, sth, F1, eps1, r2, phi21 = decompose_crossing_field(E1_test[None, :], np.array([E2_test]))
    E1_rec = np.exp(1j * g1[0]) * rotate_y(
        F1[0] * np.array([1.0, 0.0, 1j * eps1[0]]) / np.sqrt(1.0 + eps1[0]**2), cth[0], sth[0]
    )
    E2_rec = np.exp(2j * g1[0]) * r2[0] * F1[0] * np.exp(-1j * phi21[0])
    print(f"Decomp E1 err = {np.linalg.norm(E1_rec - E1_test):.2e}, E2 err = {abs(E2_rec - E2_test):.2e}")
    # Direct SFA vs canonical gauge identity
    q = 22
    da_dir, dc_dir, _ = cs.solve_sfa_orbits(E1_test, np.array([0.0, E2_test, 0.0]), w, mol['Ip'], q, 'short', dtab)
    E1_c = F1[0] * np.array([1.0, 0.0, 1j * eps1[0]]) / np.sqrt(1.0 + eps1[0]**2)
    E2_c = r2[0] * F1[0] * np.array([0.0, 1.0, 0.0]) * np.exp(-1j * phi21[0])
    da_c, dc_c, _ = cs.solve_sfa_orbits(E1_c, E2_c, w, mol['Ip'], q, 'short', dtab)
    da_r = np.exp(1j * q * g1[0]) * rotate_y(da_c, cth[0], sth[0])
    dc_r = np.exp(1j * q * g1[0]) * rotate_y(dc_c, cth[0], sth[0])
    print(f"Gauge identity err (ach) = {np.linalg.norm(da_r-da_dir)/np.linalg.norm(da_dir):.2e}, "
          f"(ch) = {np.linalg.norm(dc_r-dc_dir)/np.linalg.norm(dc_dir):.2e}")
    # Unit test 2: CanonicalSFATable accuracy vs direct SFA at random voxel
    ctab = CanonicalSFATable(q, w, dtab, trajectory='short')
    da_i, dc_i = ctab.eval_field(E1_test[None, :], np.array([E2_test]))
    print(f"CanonicalSFATable interp err (ach) = {np.linalg.norm(da_i[0]-da_dir)/np.linalg.norm(da_dir):.3e}, "
          f"(ch) = {np.linalg.norm(dc_i[0]-dc_dir)/np.linalg.norm(dc_dir):.3e}")
