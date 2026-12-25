"""Orientationally averaged chiral Strong-Field Approximation (SFA) module
for PC-005269: 3D Maxwell propagation of chiral HHG driven by locally chiral light.

Model:
  - 4-center C_1 chiral molecular model matched to fenchone ionization potential
    Ip = 8.59 eV (0.31568 a.u.), with asymmetric tetrahedral geometry R_a,
    distinct orbital weights c_a, and short-range chiral scattering potential
    V(r) = -sum_a Z_a exp(-gamma |r - R_a|^2).
  - Continuum recombination dipole d^*(k) = d_PW^*(k) + d_1B^*(k), including
    first-Born scattering off the chiral multi-center potential (on-shell exact
    K-matrix/unitarity phase; optional principal-value part for model check).
  - Exact SO(3) orientation averaging via Gauss-Legendre x trapezoidal x
    trapezoidal Euler quadrature, compressed losslessly (exact by rotational
    invariance) to scalar functions A, B (achiral) and pseudoscalar C (chiral):
      M_{R/S}(k_r, k_i) = A k_r + B k_i +/- C (k_r x k_i).
  - Full 3D two-color saddle-point Lewenstein SFA solver for an arbitrary
    elliptical omega field in the (x, z) plane plus an orthogonal y-polarized
    2*omega field, summing both half-cycles of an optical period for short
    and/or long quantum orbits.

All internal calculations in chiral_sfa.py are in atomic units (hbar = m_e = e = 1).
"""
import numpy as np
from scipy.optimize import root
from scipy.interpolate import RegularGridInterpolator

# Conversion constants
EV_TO_AU = 1.0 / 27.211386245988
AU_INTENSITY_WCM2 = 3.5094452116e16
NM_TO_OMEGA_AU = 45.563352529120  # E_au = 45.56335 / lambda_nm


def default_chiral_molecule(achiral=False):
    """Return parameters of the 4-center C_1 chiral fenchone-like model molecule."""
    if achiral:
        # Planar geometry -> strictly achiral control
        R = np.array([
            [0.0, 0.0, 0.0],
            [1.6, 0.0, 0.0],
            [0.0, 2.1, 0.0],
            [1.0, 1.2, 0.0],
        ], dtype=float)
    else:
        # Asymmetric non-coplanar tetrahedron (det[R2,R3,R4] = 9.072 bohr^3)
        R = np.array([
            [0.0, 0.0, 0.0],
            [1.6, 0.0, 0.0],
            [0.0, 2.1, 0.0],
            [0.0, 0.0, 2.7],
        ], dtype=float)
    return dict(
        Ip=8.59 * EV_TO_AU,  # fenchone experimental Ip = 8.59 eV (0.31568 a.u.)
        R=R,
        c=np.array([1.0, -0.70, 0.55, -0.45], dtype=float),
        beta=0.50,  # k-space Gaussian orbital width (bohr^2)
        Z=np.array([6.0, 2.0, 1.5, 1.0], dtype=float),
        gamma=0.80,  # r-space Gaussian potential exponent (bohr^-2)
    )


def euler_grid(n_th=10, n_ph=20, n_ch=20):
    """ZYZ Euler rotation matrices and normalized SO(3) quadrature weights."""
    ct, wt = np.polynomial.legendre.leggauss(n_th)
    st = np.sqrt(np.maximum(0.0, 1.0 - ct**2))
    ph = np.linspace(0.0, 2.0 * np.pi, n_ph, endpoint=False)
    ch = np.linspace(0.0, 2.0 * np.pi, n_ch, endpoint=False)
    # Vectorized construction
    CT, PH, CH = np.meshgrid(ct, ph, ch, indexing='ij')
    ST = np.sqrt(np.maximum(0.0, 1.0 - CT**2))
    WT = np.broadcast_to(wt[:, None, None], CT.shape)
    cp, sp = np.cos(PH), np.sin(PH)
    cg, sg = np.cos(CH), np.sin(CH)
    Rm = np.empty(CT.shape + (3, 3), dtype=float)
    Rm[..., 0, 0] = cp * CT * cg - sp * sg
    Rm[..., 0, 1] = -cp * CT * sg - sp * cg
    Rm[..., 0, 2] = cp * ST
    Rm[..., 1, 0] = sp * CT * cg + cp * sg
    Rm[..., 1, 1] = -sp * CT * sg + cp * cg
    Rm[..., 1, 2] = sp * ST
    Rm[..., 2, 0] = -ST * cg
    Rm[..., 2, 1] = ST * sg
    Rm[..., 2, 2] = CT
    weights = (WT * (2.0 * np.pi / n_ph) * (2.0 * np.pi / n_ch) / (8.0 * np.pi**2)).ravel()
    return Rm.reshape(-1, 3, 3), weights


def sphere_quad(n_th=12, n_ph=24):
    """Gauss-Legendre x trapezoidal quadrature on S^2."""
    ct, wt = np.polynomial.legendre.leggauss(n_th)
    ph = np.linspace(0.0, 2.0 * np.pi, n_ph, endpoint=False)
    CT, PH = np.meshgrid(ct, ph, indexing='ij')
    ST = np.sqrt(np.maximum(0.0, 1.0 - CT**2))
    qh = np.stack([ST * np.cos(PH), ST * np.sin(PH), CT], axis=-1).reshape(-1, 3)
    wq = np.broadcast_to(wt[:, None] * (2.0 * np.pi / n_ph), CT.shape).ravel()
    return qh, wq


def _psi0_mol(k_mol, mol, enant=1):
    """Momentum-space Dyson orbital <k | Psi_0> in molecular frame."""
    Ra = enant * mol['R']
    c = mol['c']
    beta = mol['beta']
    k2 = np.sum(k_mol**2, axis=-1, keepdims=True)
    phase = k_mol @ Ra.T
    return np.sum(c * np.exp(-beta * k2 - 1j * phase), axis=-1)


def _d_pw_conj_mol(k_mol, mol, enant=1):
    """Plane-wave recombination dipole <Psi_0 | r | k> = -i grad_k Psi_0^*(k)."""
    Ra = enant * mol['R']
    c = mol['c']
    beta = mol['beta']
    k2 = np.sum(k_mol**2, axis=-1, keepdims=True)
    phase = k_mol @ Ra.T
    w = (c * np.exp(-beta * k2 + 1j * phase))[..., None]
    vec = Ra[None, :, :] + 2j * beta * k_mol[:, None, :]
    return np.sum(w * vec, axis=1)


def _V_tilde(Q, mol, enant=1):
    """Fourier transform of multi-center Gaussian potential V(r)."""
    Ra = enant * mol['R']
    Z = mol['Z']
    gamma = mol['gamma']
    Q2 = np.sum(Q**2, axis=-1, keepdims=True)
    phase = Q @ Ra.T
    pref = (np.pi / gamma) ** 1.5
    return -pref * np.sum(Z * np.exp(-Q2 / (4.0 * gamma) - 1j * phase), axis=-1)


def _d_1B_conj_mol(k_mol, mol, enant=1, qhats=None, wqs=None,
                   include_pv=False, pv_qmax=5.0, pv_nq=20):
    """First-Born recombination dipole <Psi_0 | r | psi_k^{(-)}> in molecular frame.

    Includes the exact on-shell scattering term:
      i * k / (8 pi^2) * int dOmega_q d_PW^*(k qhat) V~(k qhat - k),
    and optionally the Cauchy principal-value radial integral:
      P int dq q^2 / (4 pi^3 (k^2 - q^2)) int dOmega_q d_PW^*(q qhat) V~(q qhat - k).
    """
    d_pw = _d_pw_conj_mol(k_mol, mol, enant)
    if qhats is None or wqs is None:
        qhats, wqs = sphere_quad(10, 20)
    kmag = np.sqrt(np.sum(k_mol**2, axis=-1))
    d_on = np.zeros_like(d_pw)
    pref_on = 1j / (8.0 * np.pi**2)
    Ra = enant * mol['R']
    c = mol['c']
    beta = mol['beta']
    Z = mol['Z']
    gamma = mol['gamma']
    v_pref = -(np.pi / gamma) ** 1.5

    # On-shell part (vectorized over k_mol)
    for j in range(len(wqs)):
        qh = qhats[j]
        wq = wqs[j]
        qv = kmag[:, None] * qh[None, :]
        ph_q = qv @ Ra.T
        w_d = (c * np.exp(-beta * (kmag[:, None] ** 2) + 1j * ph_q))[..., None]
        dq = np.sum(w_d * (Ra[None, :, :] + 2j * beta * qv[:, None, :]), axis=1)
        diff = qv - k_mol
        d2 = np.sum(diff**2, axis=-1, keepdims=True)
        Vq = v_pref * np.sum(Z * np.exp(-d2 / (4.0 * gamma) - 1j * (diff @ Ra.T)), axis=-1)
        d_on += (wq * kmag * Vq)[:, None] * dq

    d_tot = d_pw + pref_on * d_on

    if include_pv:
        # Subtracted Cauchy PV integral: for smooth f(q),
        # P int_0^Qmax f(q)/(k^2 - q^2) dq = int_0^Qmax (f(q)-f(k))/(k^2-q^2) dq + f(k)/(2k) ln|(Qmax+k)/(Qmax-k)|
        qg, wg = np.polynomial.legendre.leggauss(pv_nq)
        qs = 0.5 * pv_qmax * (qg + 1.0)
        ws = 0.5 * pv_qmax * wg
        d_pv = np.zeros_like(d_pw)
        pref_pv = 1.0 / (4.0 * np.pi**3)  # 2 / (8 pi^3) from 1/(k^2/2 - q^2/2)
        # f(k) = k^2 * int dOmega_q d_PW^*(k qhat) V~(k qhat - k) = k * d_on
        fk = kmag[:, None] * d_on
        for q_val, w_val in zip(qs, ws):
            denom = kmag**2 - q_val**2
            # Guard exact coincidence (negligible for GL nodes)
            safe = np.where(np.abs(denom) > 1e-10, denom, np.inf)
            fq = np.zeros_like(d_pw)
            for j in range(len(wqs)):
                qh = qhats[j]
                wq = wqs[j]
                qv = np.broadcast_to(q_val * qh[None, :], k_mol.shape)
                ph_q = qv @ Ra.T
                w_d = (c * np.exp(-beta * q_val**2 + 1j * ph_q))[..., None]
                dq = np.sum(w_d * (Ra[None, :, :] + 2j * beta * qv[:, None, :]), axis=1)
                diff = qv - k_mol
                d2 = np.sum(diff**2, axis=-1, keepdims=True)
                Vq = v_pref * np.sum(Z * np.exp(-d2 / (4.0 * gamma) - 1j * (diff @ Ra.T)), axis=-1)
                fq += (wq * (q_val**2) * Vq)[:, None] * dq
            d_pv += w_val * (fq - fk) / safe[:, None]
        # Analytic log tail term for f(k)
        log_term = np.where(
            kmag > 1e-10,
            np.log(np.abs((pv_qmax + kmag) / np.maximum(1e-12, pv_qmax - kmag))) / (2.0 * np.maximum(kmag, 1e-10)),
            1.0 / pv_qmax,
        )
        d_pv += fk * log_term[:, None]
        d_tot = d_tot + pref_pv * d_pv

    return d_tot


def orientation_avg_pair(k_r, k_i, mol, Rmats, weights, qhats=None, wqs=None,
                         include_pv=False, pv_qmax=5.0, pv_nq=20):
    """Direct SO(3) orientation average of d^*(k_r) * Upsilon(k_i) for R and S."""
    ki_m = Rmats.transpose(0, 2, 1) @ k_i  # (N, 3)
    kr_m = Rmats.transpose(0, 2, 1) @ k_r  # (N, 3)
    ion_fac = 0.5 * np.dot(k_i, k_i) + mol['Ip']
    out = {}
    for enant, tag in [(1, 'R'), (-1, 'S')]:
        d_m = _d_1B_conj_mol(kr_m, mol, enant, qhats=qhats, wqs=wqs,
                             include_pv=include_pv, pv_qmax=pv_qmax, pv_nq=pv_nq)
        up_m = ion_fac * _psi0_mol(ki_m, mol, enant)
        d_lab = np.einsum('nij,nj->ni', Rmats, d_m)
        out[tag] = np.sum((weights * up_m)[:, None] * d_lab, axis=0)
    return out['R'], out['S']


class ChiralDipoleTable:
    """SO(3)-exact invariant table for M_{R/S}(k_r, k_i) = A k_r + B k_i +/- C (k_r x k_i).

    Tabulates complex scalars A, B, C on (k_r, k_i, cos_theta) directly from
    Euler-angle quadrature so evaluation at any (k_r, k_i) pair is both fast
    and SO(3)-exact.
    """
    def __init__(self, mol=None, n_th=8, n_ph=16, n_ch=16,
                 q_nth=10, q_nph=20, include_pv=False,
                 kr_grid=None, ki_grid=None, ct_grid=None):
        self.mol = default_chiral_molecule() if mol is None else mol
        self.n_th, self.n_ph, self.n_ch = n_th, n_ph, n_ch
        self.include_pv = include_pv
        self.kr_grid = np.linspace(0.15, 2.25, 15) if kr_grid is None else np.asarray(kr_grid)
        self.ki_grid = np.linspace(0.05, 1.35, 13) if ki_grid is None else np.asarray(ki_grid)
        self.ct_grid = np.linspace(-0.95, 0.95, 11) if ct_grid is None else np.asarray(ct_grid)
        self._build(q_nth, q_nph)

    def _build(self, q_nth, q_nph):
        Rmats, weights = euler_grid(self.n_th, self.n_ph, self.n_ch)
        qhats, wqs = sphere_quad(q_nth, q_nph)
        nk_r, nk_i, nct = len(self.kr_grid), len(self.ki_grid), len(self.ct_grid)
        A = np.zeros((nk_r, nk_i, nct), dtype=complex)
        B = np.zeros((nk_r, nk_i, nct), dtype=complex)
        C = np.zeros((nk_r, nk_i, nct), dtype=complex)
        # Precompute d_m for each kr magnitude (k_r fixed along z-hat in lab!)
        # Using exact SO(3) invariance: put k_r = (0, 0, kr) and k_i = ki*(st, 0, ct),
        # so k_r x k_i = (0, kr * ki * st, 0) along +y!
        RT = Rmats.transpose(0, 2, 1)
        for ir, kr in enumerate(self.kr_grid):
            k_r = np.array([0.0, 0.0, kr])
            kr_m = RT @ k_r
            d_R_m = _d_1B_conj_mol(kr_m, self.mol, +1, qhats=qhats, wqs=wqs,
                                   include_pv=self.include_pv)
            d_S_m = _d_1B_conj_mol(kr_m, self.mol, -1, qhats=qhats, wqs=wqs,
                                   include_pv=self.include_pv)
            d_R_lab = np.einsum('nij,nj->ni', Rmats, d_R_m)
            d_S_lab = np.einsum('nij,nj->ni', Rmats, d_S_m)
            wd_ach = weights[:, None] * 0.5 * (d_R_lab + d_S_lab)
            wd_ch = weights[:, None] * 0.5 * (d_R_lab - d_S_lab)
            for ii, ki in enumerate(self.ki_grid):
                ion_fac = 0.5 * ki**2 + self.mol['Ip']
                for ic, ct in enumerate(self.ct_grid):
                    st = np.sqrt(1.0 - ct**2)
                    k_i = np.array([ki * st, 0.0, ki * ct])
                    ki_m = RT @ k_i
                    up_R = ion_fac * _psi0_mol(ki_m, self.mol, +1)
                    up_S = ion_fac * _psi0_mol(ki_m, self.mol, -1)
                    # M_R = sum w d_R up_R; M_S = sum w d_S up_S
                    # Fast split: up_R = up_S^* because real orbital! Verify explicitly:
                    M_R = np.sum(weights[:, None] * d_R_lab * up_R[:, None], axis=0)
                    M_S = np.sum(weights[:, None] * d_S_lab * up_S[:, None], axis=0)
                    M_ach = 0.5 * (M_R + M_S)
                    M_ch = 0.5 * (M_R - M_S)
                    # M_ach = A*(0,0,kr) + B*(ki*st, 0, ki*ct)
                    B_val = M_ach[0] / (ki * st)
                    A_val = (M_ach[2] - B_val * ki * ct) / kr
                    # M_ch = C*(0, kr*ki*st, 0)
                    C_val = M_ch[1] / (kr * ki * st)
                    A[ir, ii, ic] = A_val
                    B[ir, ii, ic] = B_val
                    C[ir, ii, ic] = C_val
        self.A_tab, self.B_tab, self.C_tab = A, B, C
        opts = dict(method='cubic', bounds_error=False, fill_value=None)
        pts = (self.kr_grid, self.ki_grid, self.ct_grid)
        self._iAr = RegularGridInterpolator(pts, A.real, **opts)
        self._iAi = RegularGridInterpolator(pts, A.imag, **opts)
        self._iBr = RegularGridInterpolator(pts, B.real, **opts)
        self._iBi = RegularGridInterpolator(pts, B.imag, **opts)
        self._iCr = RegularGridInterpolator(pts, C.real, **opts)
        self._iCi = RegularGridInterpolator(pts, C.imag, **opts)

    def eval_pair(self, k_r, k_i, enant=1):
        """Evaluate M_{R/S}(k_r, k_i) for real 3-vectors k_r, k_i."""
        kr = float(np.linalg.norm(k_r))
        ki = float(np.linalg.norm(k_i))
        kr_c = np.clip(kr, self.kr_grid[0], self.kr_grid[-1])
        ki_c = np.clip(ki, self.ki_grid[0], self.ki_grid[-1])
        ct = float(np.dot(k_r, k_i) / max(kr * ki, 1e-12))
        ct_c = np.clip(ct, self.ct_grid[0], self.ct_grid[-1])
        pt = np.array([[kr_c, ki_c, ct_c]])
        A = float(self._iAr(pt)[0]) + 1j * float(self._iAi(pt)[0])
        B = float(self._iBr(pt)[0]) + 1j * float(self._iBi(pt)[0])
        C = float(self._iCr(pt)[0]) + 1j * float(self._iCi(pt)[0])
        M_ach = A * k_r + B * k_i
        M_ch = C * np.cross(k_r, k_i)
        return M_ach, enant * M_ch


# --- Exact analytical field integrals for E(t) = Re[E1 exp(-i w t) + E2 exp(-i 2w t)] ---
def _field_funcs(E1, E2, omega):
    """Return closures for E(t), A(t), int A(t) dt, int A(t)^2 dt (analytic for complex t)."""
    E1 = np.asarray(E1, dtype=complex)
    E2 = np.asarray(E2, dtype=complex)
    E1c, E2c = np.conj(E1), np.conj(E2)
    w = omega
    # E(t) = 0.5*(E1 e^{-iwt} + E1* e^{+iwt} + E2 e^{-2iwt} + E2* e^{+2iwt})
    # A(t) = -int E dt = 0.5*(E1/(iw) e^{-iwt} - E1*/(iw) e^{+iwt} + E2/(2iw) e^{-2iwt} - E2*/(2iw) e^{+2iwt})
    c1 = E1 / (2j * w)
    c1c = -E1c / (2j * w)
    c2 = E2 / (4j * w)
    c2c = -E2c / (4j * w)
    coeffs = np.array([c1, c1c, c2, c2c])  # (4, 3)
    freqs = np.array([-w, +w, -2 * w, +2 * w])  # (4,)
    # Dot-product table for A(t)^2
    dot_mat = coeffs @ coeffs.T  # (4, 4)

    def E_of(t):
        return 0.5 * (E1 * np.exp(-1j * w * t) + E1c * np.exp(1j * w * t)
                      + E2 * np.exp(-2j * w * t) + E2c * np.exp(2j * w * t))

    def A_of(t):
        return np.sum(coeffs * np.exp(1j * freqs * t)[:, None], axis=0)

    def I_A(ts, tp):
        ex = (np.exp(1j * freqs * tp) - np.exp(1j * freqs * ts)) / (1j * freqs)
        return np.sum(coeffs * ex[:, None], axis=0)

    def I_A2(ts, tp):
        fsum = freqs[:, None] + freqs[None, :]
        exp_tp = np.exp(1j * freqs * tp)
        exp_ts = np.exp(1j * freqs * ts)
        ex_tp = exp_tp[:, None] * exp_tp[None, :]
        ex_ts = exp_ts[:, None] * exp_ts[None, :]
        mask = np.abs(fsum) > 1e-12
        term = np.where(mask, (ex_tp - ex_ts) / np.where(mask, 1j * fsum, 1.0), tp - ts)
        return np.sum(dot_mat * term)

    return E_of, A_of, I_A, I_A2


def solve_sfa_orbits(E1, E2, omega, Ip, q, trajectory='short', dip_table=None):
    """Solve 3D two-color saddle-point SFA equations over BOTH half-cycles.

    Returns (d_ach, d_ch, info) where d_R = d_ach + d_ch, d_S = d_ach - d_ch.
    Uses exact analytical continuation from the unperturbed monochromatic (eps=0, E2=0)
    saddle points so branch tracking is smooth and robust across the plateau & cutoff.
    """
    E1 = np.asarray(E1, dtype=complex)
    E2 = np.asarray(E2, dtype=complex)
    E_of, A_of, I_A, I_A2 = _field_funcs(E1, E2, omega)
    T = 2.0 * np.pi / omega

    # Choose initial seed from monochromatic linear field along Re(E1) direction
    # For linear E0 cos(wt), short orbit has tr_s ~ 0.08..0.24 T, dt_r ~ 0.25..0.62 T
    # Long orbit has tr_s ~ 0.01..0.08 T, dt_r ~ 0.68..0.96 T
    F_mag = max(float(np.linalg.norm(E1)), 1e-6)
    Up = F_mag**2 / (4.0 * omega**2)
    q_cut = (Ip + 3.17 * Up) / omega
    x_q = np.clip((q - Ip / omega) / max(q_cut - Ip / omega, 1.0), 0.02, 1.2)
    if trajectory == 'short':
        tr_s0 = (0.21 - 0.14 * min(x_q, 1.0)) * T
        dt0 = (0.28 + 0.34 * min(x_q, 1.0)) * T
    elif trajectory == 'long':
        tr_s0 = (0.01 + 0.06 * min(x_q, 1.0)) * T
        dt0 = (0.96 - 0.28 * min(x_q, 1.0)) * T
    else:
        d_as, d_cs, info_s = solve_sfa_orbits(E1, E2, omega, Ip, q, 'short', dip_table)
        d_al, d_cl, info_l = solve_sfa_orbits(E1, E2, omega, Ip, q, 'long', dip_table)
        return d_as + d_al, d_cs + d_cl, {'short': info_s, 'long': info_l}
    ti_s0 = np.arcsinh(omega * np.sqrt(2.0 * Ip) / F_mag) / omega
    ti_p0 = 0.01 * T if x_q < 0.98 else 0.08 * T

    def solve_one(ts_init, tp_init, f_A_of, f_I_A, f_I_A2, f_E_of):
        def res(x):
            ts = x[0] + 1j * x[1]
            tp = x[2] + 1j * x[3]
            dt = tp - ts
            if abs(dt) < 1e-8:
                return [1e3, 1e3, 1e3, 1e3]
            p = -f_I_A(ts, tp) / dt
            ks = p + f_A_of(ts)
            kr = p + f_A_of(tp)
            r1 = 0.5 * np.dot(ks, ks) + Ip
            r2 = 0.5 * np.dot(kr, kr) + Ip - q * omega
            return [r1.real, r1.imag, r2.real, r2.imag]

        x0 = np.array([ts_init.real, ts_init.imag, tp_init.real, tp_init.imag])
        sol = root(res, x0, method='hybr', tol=1e-12)
        if not sol.success or np.linalg.norm(sol.fun) > 1e-7:
            return None
        ts = sol.x[0] + 1j * sol.x[1]
        tp = sol.x[2] + 1j * sol.x[3]
        dt = tp - ts
        if ts.imag <= 1e-8 or dt.real <= 0.1 * T or dt.real >= 1.25 * T:
            return None
        if trajectory == 'short' and dt.real > 0.72 * T:
            return None
        if trajectory == 'long' and dt.real < 0.60 * T:
            return None
        p = -f_I_A(ts, tp) / dt
        ks = p + f_A_of(ts)
        kr = p + f_A_of(tp)
        # Action S = 0.5 * int_{ts}^{tp} (p + A)^2 dtau + Ip*(tp - ts) - q*w*tp
        S = 0.5 * (np.dot(p, p) * dt + 2.0 * np.dot(p, f_I_A(ts, tp)) + f_I_A2(ts, tp)) + Ip * dt - q * omega * tp
        if (-1j * S).real > 2.0:  # unphysical growing saddle (wrong Riemann sheet)
            return None
        # Hessian of S(ts, tp):
        # dS/dts = -0.5*ks^2 - Ip, dS/dtp = +0.5*kr^2 + Ip - q*w
        # dp/dts = (p + A(ts))/dt = ks/dt, dp/dtp = -(p + A(tp))/dt = -kr/dt
        Es = f_E_of(ts)
        Er = f_E_of(tp)
        H_ss = np.dot(ks, Es - ks / dt)
        H_sp = np.dot(ks, kr / dt)
        H_pp = np.dot(kr, -Er - kr / dt)
        detH = H_ss * H_pp - H_sp**2
        pref = (2.0 * np.pi / (1j * np.sqrt(detH + 0j))) * ((2.0 * np.pi / (1j * dt)) ** 1.5)
        if dip_table is None:
            M_ach = kr.real
            M_ch = np.zeros(3, dtype=complex)
        else:
            M_ach, M_ch = dip_table.eval_pair(kr.real, ks.real, enant=1)
        amp = pref * np.exp(-1j * S)
        return dict(ts=ts, tp=tp, p=p, ks=ks, kr=kr, S=S, detH=detH,
                    d_ach=amp * M_ach, d_ch=amp * M_ch)

    # Solve by 2-step homotopy from linear 1-color E1_lin -> full (E1, E2)
    # Wait: first find phase of major axis of E1 so seed aligns with real field peak!
    # E1(t) = Re[E1 e^{-iwt}]: find t_max maximizing |E1(t)|^2
    t_scan = np.linspace(0, 0.5 * T, 64, endpoint=False)
    e1_vals = np.array([np.sum(np.real(E1 * np.exp(-1j * omega * tt))**2) for tt in t_scan])
    t_peak = t_scan[int(np.argmax(e1_vals))]
    E1_lin_vec = np.real(E1 * np.exp(-1j * omega * t_peak))
    # Linear complex amplitude producing E1_lin_vec at t_peak
    E1_hom0 = E1_lin_vec * np.exp(1j * omega * t_peak)

    d_ach_tot = np.zeros(3, dtype=complex)
    d_ch_tot = np.zeros(3, dtype=complex)
    orbits = []
    # For linear field peaking at t_peak, ionization happens just after t_peak (and t_peak + T/2)
    for hc in (0, 1):
        ts_c = (t_peak + hc * 0.5 * T + tr_s0) + 1j * ti_s0
        tp_c = (t_peak + hc * 0.5 * T + tr_s0 + dt0) + 1j * ti_p0
        # Homotopy lam = 0 -> 0.5 -> 1.0 (if needed, finer)
        ok = True
        for lam in (0.0, 0.25, 0.5, 0.75, 1.0):
            E1_l = (1.0 - lam) * E1_hom0 + lam * E1
            E2_l = lam * E2
            fE, fA, fIA, fIA2 = _field_funcs(E1_l, E2_l, omega)
            o = solve_one(ts_c, tp_c, fA, fIA, fIA2, fE)
            if o is None:
                ok = False
                break
            ts_c, tp_c = o['ts'], o['tp']
        if ok and o is not None:
            d_ach_tot += o['d_ach']
            d_ch_tot += o['d_ch']
            orbits.append(o)

    return d_ach_tot, d_ch_tot, dict(n_orbits=len(orbits), orbits=orbits, q_cut=q_cut)


def verify_sfa_symmetries():
    """Run unit checks on chiral dipole, achiral control, and dynamical symmetries."""
    mol = default_chiral_molecule(achiral=False)
    mol_a = default_chiral_molecule(achiral=True)
    # 1) Direct SO(3) check vs ChiralDipoleTable
    Rm, wt = euler_grid(10, 20, 20)
    qh, wq = sphere_quad(10, 20)
    k_r = np.array([1.2, -0.35, 0.4])
    k_i = np.array([0.45, 0.15, -0.25])
    MR, MS = orientation_avg_pair(k_r, k_i, mol, Rm, wt, qh, wq)
    MR_a, MS_a = orientation_avg_pair(k_r, k_i, mol_a, Rm, wt, qh, wq)
    tab = ChiralDipoleTable(mol, n_th=8, n_ph=16, n_ch=16)
    M_ach_t, M_ch_t = tab.eval_pair(k_r, k_i, enant=+1)
    # 2) Dynamical symmetry check on SFA: d_R(q, phi2w+pi) == sigma_y d_S(q, phi2w)
    omega = NM_TO_OMEGA_AU / 1770.0
    F1 = 0.020
    eps = 0.25
    E1 = F1 * np.array([1.0, 0.0, 1j * eps]) / np.sqrt(1.0 + eps**2)
    E2_0 = 0.10 * F1 * np.array([0.0, 1.0, 0.0]) * np.exp(-1j * 0.37)
    E2_pi = -E2_0
    sig_y = np.array([1.0, -1.0, 1.0])
    print("=== ChiralDipoleTable & SFA Unit Checks ===")
    print(f"Direct SO(3) chiral |R-S|/2 = {np.linalg.norm(0.5*(MR-MS)):.6e}, |R+S|/2 = {np.linalg.norm(0.5*(MR+MS)):.6e}")
    print(f"Achiral planar control |R-S|/2 = {np.linalg.norm(0.5*(MR_a-MS_a)):.6e}")
    print(f"Table interp rel err (ach) = {np.linalg.norm(M_ach_t - 0.5*(MR+MS))/np.linalg.norm(0.5*(MR+MS)):.3e}")
    print(f"Table interp rel err (ch)  = {np.linalg.norm(M_ch_t - 0.5*(MR-MS))/np.linalg.norm(0.5*(MR-MS)):.3e}")
    for q in [20, 21, 22, 23]:
        da0, dc0, info0 = solve_sfa_orbits(E1, E2_0, omega, mol['Ip'], q, 'short', tab)
        dap, dcp, infop = solve_sfa_orbits(E1, E2_pi, omega, mol['Ip'], q, 'short', tab)
        dR0, dS0 = da0 + dc0, da0 - dc0
        dRp = dap + dcp
        sym_err = np.linalg.norm(dRp - sig_y * dS0) / max(np.linalg.norm(dS0), 1e-30)
        IR = float(np.sum(np.abs(dR0)**2))
        IS = float(np.sum(np.abs(dS0)**2))
        cd = 2.0 * (IR - IS) / max(IR + IS, 1e-30)
        pol_y = np.abs(dR0[1]) / max(np.linalg.norm(dR0), 1e-30)
        print(f"H{q} (n_orb={info0['n_orbits']}): |d_ach|={np.linalg.norm(da0):.3e}, |d_ch|={np.linalg.norm(dc0):.3e}, "
              f"pol_y={pol_y:.3f}, CD={100*cd:+.2f}%, sym_err={sym_err:.2e}")


if __name__ == '__main__':
    verify_sfa_symmetries()
