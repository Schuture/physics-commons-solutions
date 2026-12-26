"""Three-dimensional angular-spectrum Maxwell propagation coupled to the
orientationally averaged chiral SFA dipole for crossing (omega + 2*omega) beams
and comparative 3-color (omega, 3*omega, 4*omega) / perturbative THG benchmarks.

The longitudinal carrier is removed analytically. Each angular component
uses its own complex outgoing wave vector. Product integration treats the
phase and attenuation exactly for a piecewise linear source envelope.
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator, CubicSpline
from scipy.sparse.linalg import spsolve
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
    F1 = np.sqrt(np.sum(np.abs(E1)**2, axis=-1))
    # Major-axis angle theta in xz-plane using R_y(theta) xhat = (cos th, 0, -sin th)
    # and R_y(theta) zhat = (sin th, 0, cos th)
    cth = u[..., 0] / u_norm
    sth = -u[..., 2] / u_norm
    # Signed ellipticity: v = eps1 * |u| * R_y(theta) zhat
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
    |n2| <= max_order using mirror symmetries in eps1 and phi21.
    """
    def __init__(self, q, omega_au, dip_table, F1_grid=None, eps_grid=None, r2_grid=None,
                 n_phi=8, trajectory='short', max_order=3):
        self.q = q
        self.omega_au = omega_au
        self.dip_table = dip_table
        self.trajectory = trajectory
        self.F1_grid = np.linspace(0.0145, 0.0245, 11) if F1_grid is None else np.asarray(F1_grid)
        self.eps_grid = np.linspace(0.0, 0.60, 7) if eps_grid is None else np.asarray(eps_grid)
        self.r2_grid = np.array([0.0, 0.025, 0.05, 0.08, 0.11]) if r2_grid is None else np.asarray(r2_grid)
        self.n_phi = n_phi
        if n_phi % 2 or n_phi <= 2*max_order:
            raise ValueError('need an even phase count above twice the Fourier cutoff')
        self.n2_list = list(range(-max_order, max_order+1))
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
        # Use cubic spline interpolation of S_ref(F) for smooth dipole phase
        self._S_ref_cs = CubicSpline(self.F1_grid, S_ref)

        self.missing_saddle_pairs = 0
        self.saddle_samples = 0
        for iF, F1 in enumerate(self.F1_grid):
            demod = np.exp(+1j * S_ref[iF])
            for iE, eps in enumerate(self.eps_grid):
                E1 = F1 * np.array([1.0, 0.0, 1j * eps]) / np.sqrt(1.0 + eps**2)
                for iR, r2 in enumerate(self.r2_grid):
                    da_p = np.zeros((self.n_phi, 3), dtype=complex)
                    dc_p = np.zeros((self.n_phi, 3), dtype=complex)
                    # Reflection y -> -y reverses the handedness and E2 sign.
                    half = self.n_phi // 2
                    for ip, ph in enumerate(phis[:half]):
                        if ip and r2 == 0:
                            da_p[ip], dc_p[ip] = da_p[0], dc_p[0]
                            continue
                        E2 = r2 * F1 * np.array([0.0, 1.0, 0.0]) * np.exp(-1j * ph)
                        da, dc, info = cs.solve_sfa_orbits(
                            E1, E2, self.omega_au, Ip, self.q,
                            trajectory=self.trajectory, dip_table=self.dip_table
                        )
                        da_p[ip] = da * demod
                        dc_p[ip] = dc * demod
                        if 'n_orbits' in info:
                            self.saddle_samples += 1
                            self.missing_saddle_pairs += int(info['n_orbits'] != 2)
                    mirror = np.array([1., -1., 1.])
                    da_p[half:] = mirror * da_p[:half]
                    dc_p[half:] = -mirror * dc_p[:half]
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
        # Solve the spline equations directly. The default iterative absolute
        # tolerance can exceed weak chiral Fourier components.
        self.is_ach = (np.asarray(self.n2_list) + self.q) % 2 == 1
        self.components = [1] if self.q % 2 == 0 else [0, 2]
        coeffs = np.where(self.is_ach[:, None, None, None, None],
                          c_ach_full, c_ch_full)[:, self.components]
        values = np.transpose(coeffs, (2, 3, 4, 0, 1))
        self.interp = RegularGridInterpolator(pts, values, method='cubic', solver=spsolve)
        self.c_ach = c_ach
        self.c_ch = c_ch

    def eval_field(self, E1, E2_y, F_cutoff=None, taper=0.0, orders=None):
        """Dipoles within the tabulated plateau. Optionally taper the lower edge."""
        shape = E1.shape[:-1]
        gamma1, cth, sth, F1, eps1, r2, phi21 = decompose_crossing_field(E1, E2_y)
        lower = self.F1_grid[0] if F_cutoff is None else max(self.F1_grid[0], F_cutoff)
        mask = F1 >= lower
        d_ach = np.zeros(shape + (3,), dtype=complex)
        d_ch = np.zeros_like(d_ach)
        if not np.any(mask):
            return d_ach, d_ch
        fm = F1[mask]
        pts = np.stack([fm, eps1[mask], r2[mask]], axis=-1)
        coef = self.interp(pts)
        fac = np.exp(-1j * np.outer(phi21[mask], self.n2_list))
        ph_g = np.exp(1j * (self.q * gamma1[mask] - self._S_ref_cs(fm)))
        if taper > 0:
            ph_g *= np.sin(0.5*np.pi*np.minimum((fm - lower)/taper, 1.0))**2
        retain = (np.ones(len(self.n2_list), bool) if orders is None
                  else np.isin(self.n2_list, orders))
        for dest, pick in ((d_ach, self.is_ach & retain), (d_ch, ~self.is_ach & retain)):
            can = np.zeros((len(fm), 3), dtype=complex)
            can[:, self.components] = np.einsum('ij,ijk->ik', fac[:, pick], coef[:, pick])
            dest[mask] = ph_g[:, None] * rotate_y(can, cth[mask], sth[mask])
        return d_ach, d_ch


def crossing_beam_fields(x, y, z, F1_peak, r2_peak, alpha, lam0, w01, w02=None,
                         p_bar=0.050, eta=0.0, gas='carvone', T_K=None, xuv_zeff=0.0,
                         phi21_0=0.0, dphi1=0.0, dphi2=np.pi, asym_1=1.0,
                         nonparaxial_ez=False):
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
        E2_y += amp2 * np.exp(1j * ph_2)

    return E1, E2_y, k1, k2


def interval_weights(s):
    """Moments of exp(-s*t), 0 <= t <= 1, for a linearly varying source.

    Inputs s = D*h with Re D >= 0. Returns the multiplier of the incoming
    field, then weights of upstream and downstream sources, divided by h.
    Avoids exp(+mu*z) even for very large optical depths.
    """
    s = np.asarray(s, dtype=complex)
    small = np.abs(s) < 1e-3
    u = np.where(small, 1., s)
    em = np.expm1(-u)
    e = np.exp(-s)
    up = (-em - u * e) / u**2
    down = (u + em) / u**2
    v = np.where(small, s, 0.)
    up_series = 0.5 + v*(-1/3 + v*(1/8 + v*(-1/30 + v/144)))
    down_series = 0.5 + v*(-1/6 + v*(1/24 + v*(-1/120 + v/720)))
    return e, np.where(small, up_series, up), np.where(small, down_series, down)


def integrate_slices(z, sources, D, fixed_exit=False):
    """Convolve a piecewise linear envelope with a constant exponential.

    z must increase. D broadcasts over the source dimensions after z.
    Default: fixed entrance and successive exits. fixed_exit: add material
    upstream of a fixed exit, starting with the last interval. The returned
    length axis always increases from zero. A single plane returns the source.
    """
    z = np.asarray(z, float)
    if len(z) != len(sources) or len(z) == 0 or np.any(np.diff(z) <= 0):
        raise ValueError('require a nonempty increasing source grid')
    if np.any(np.real(D) < 0):
        raise ValueError('passive propagation requires Re D >= 0')
    if len(z) == 1:
        return np.array(sources, dtype=complex)
    out = np.zeros_like(sources, dtype=complex)
    last_h = -1.
    attenuation = 1.
    for j in range(1, len(z)):
        i = len(z) - 1 - j if fixed_exit else j - 1
        h = z[i+1] - z[i]
        if abs(h-last_h) > h*1e-11:
            e, wa, wb = interval_weights(h * D)
            last_h = h
        add = h * (wa * sources[i] + wb * sources[i+1])
        if fixed_exit:
            out[j] = out[j-1] + attenuation * add
            attenuation = attenuation * e
        else:
            out[j] = e * out[j-1] + add
    return out


def sample_crossing_source(q, sfa_table, x, y, z_grid, kx, F1_peak, r2_peak, alpha, lam0,
                           w01, w02=None, p_bar=0.050, eta=0.0, gas='carvone',
                           T_K=None, xuv_zeff=0.0, phi21_0=0.0, dphi1=0.0,
                           dphi2=np.pi, asym_1=1.0, F_cutoff=None, taper=0.0, orders=None):
    """Fourier-transform the microscopic polarization on selected kx and all FFT ky.

    Both spatial grids are uniform and centered with endpoint=False. The
    explicit x transform allows a fixed aperture as the real grid changes.
    Save the carrier-free Fourier source once and reuse it for all losses.
    """
    x, y, z_grid, kx = map(np.asarray, (x, y, z_grid, kx))
    dx, dy = x[1] - x[0], y[1] - y[0]
    ky = 2*np.pi*np.fft.fftfreq(len(y), d=dy)
    mat_x = np.exp(-1j * np.outer(kx, x)) * (dx * dy)
    y_origin = np.exp(-1j * ky * y[0])
    w1 = 2*np.pi*disp.C_LIGHT / lam0
    kq = disp.gas_wavevector(q*w1, p_bar, eta, gas, T_K=T_K, xuv_zeff=xuv_zeff)
    T = T_K if T_K is not None else (404. if gas == 'carvone' else 273.15)
    neutral_density = (1-eta)*disp.number_density(p_bar, T)
    dipole_au = 8.4783536255e-30
    components = [1] if q % 2 == 0 else [0, 2]
    P = np.empty((len(z_grid), len(kx), len(y), 2, len(components)), complex)
    edge_max = 0.
    for i, z in enumerate(z_grid):
        E1, E2, k1, _ = crossing_beam_fields(
            x, y, z, F1_peak, r2_peak, alpha, lam0, w01, w02=w02,
            p_bar=p_bar, eta=eta, gas=gas, T_K=T, xuv_zeff=xuv_zeff,
            phi21_0=phi21_0, dphi1=dphi1, dphi2=dphi2, asym_1=asym_1)
        a, c = sfa_table.eval_field(E1, E2, F_cutoff=F_cutoff, taper=taper, orders=orders)
        src = np.stack((a[..., components], c[..., components]), axis=2)
        edge_max = max(edge_max, np.max(abs(src[[0, -1]])), np.max(abs(src[:, [0, -1]])))
        Px = (mat_x @ src.reshape(len(x), -1)).reshape(P[i].shape)
        P[i] = np.fft.fft(Px, axis=1) * y_origin[None, :, None, None]
    P *= neutral_density * dipole_au
    return dict(z=z_grid, kx=kx, ky=ky, k1=k1, kq=kq, k0q=q*w1/disp.C_LIGHT,
                carriers=np.repeat(q*k1*np.cos(alpha), 2), P=P,
                components=components, edge_max_au=edge_max)


def propagate_3d_maxwell(src, mu_int=0., fixed_exit=False):
    """Forward vector Helmholtz Green function in a uniform absorbing gas.

    mu_int is the intensity attenuation coefficient along propagation, in
    1/m. k = kq + i*mu_int/2 includes the real neutral and plasma dispersion
    already stored in kq. Kz is the outgoing square root. The large real
    common carrier is suppressed, retaining relative phases of the pathways.
    """
    if mu_int < 0:
        raise ValueError('negative absorption')
    kx, ky, z = src['kx'], src['ky'], src['z']
    KX, KY = np.meshgrid(kx, ky, indexing='ij')
    kt2 = KX**2 + KY**2
    if np.any(kt2 >= src['kq']**2):
        raise ValueError('select propagating modes')
    k = src['kq'] + 0.5j * mu_int
    kz = np.sqrt(k*k - kt2)
    K = np.stack([KX, KY, kz], axis=-1) / k
    carriers = src['carriers']
    # D = i*(carrier - kz), rationalizing k-kz.
    D = 1j * ((carriers - k) + (kt2 / (k + kz))[..., None])
    length = z[-1] - z[::-1] if fixed_exit else z - z[0]
    exits = np.full_like(z, z[-1]) if fixed_exit else z
    amp = integrate_slices(z, src['P'], D[..., None], fixed_exit=fixed_exit)
    rel = np.exp(1j * np.outer(exits, carriers-carriers[0]))
    pref = 1j * src['k0q']**2 / (2*disp.EPS0*kz)
    amp *= rel[:, None, None, :, None] * pref[None, :, :, None, None]
    # I - K K^T is the analytic transverse projector (no complex conjugation).
    K = K[None, :, :, None, :]
    field = -K * np.sum(K[..., src['components']] * amp, axis=-1, keepdims=True)
    field[..., src['components']] += amp
    return dict(L=length, exits=exits, E_ach=field[..., 0, :],
                E_ch=field[..., 1, :], kx=kx, ky=ky, kq=src['kq'])


def observables(a, c, weights=1.):
    """Integrate intensities over independent angular bins for each length.

    a,c have shape (L,kx,ky,3) or (L,3) for a single plane-wave sample.
    Compute the weak difference without subtracting two large intensities.
    """
    axes = tuple(range(1, a.ndim-1))
    def combine(x, y):
        prod = np.real(np.sum(np.conj(x)*y, axis=-1))
        return np.sum(prod * weights, axis=axes)
    Ia, Ic, delta = combine(a, a), combine(c, c), 4 * combine(a, c)
    cd = np.divide(100*delta, Ia+Ic, out=np.zeros_like(Ia), where=Ia+Ic > 0)
    return dict(Iach=Ia, Ich=Ic, dI=delta, CD_pct=cd)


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
