"""
Exact SXS RPXMB/RPDMB waveform reader + nonlinear BMS superrest frame transformation
(Lorentz boost + remnant spin alignment + exact supertranslation on Gauss-Legendre S^2 grid)
+ Bondi supermomentum & null-memory diagnostics.
"""
import ctypes, bz2, h5py, json, math, os, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import factorial

# Load compiled C fast unshuffler/XOR/diff library
_LIB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libfast_sxs.so')
_LIB = ctypes.CDLL(_LIB_PATH)
_LIB.unshuffle_u64.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_void_p, ctypes.c_size_t]
_LIB.xor_reverse_2d.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_size_t]
_LIB.diff_reverse_2d.argtypes = [ctypes.c_void_p, ctypes.c_size_t, ctypes.c_size_t]


def _unshuffle(arr, widths):
    arr = np.ascontiguousarray(arr, dtype=np.uint64)
    w = np.ascontiguousarray(widths, dtype=np.uint8)
    out = np.empty_like(arr)
    _LIB.unshuffle_u64(arr.ctypes.data, out.ctypes.data, arr.size, w.ctypes.data, w.size)
    return out


def wigner_d(l, mp, m, theta):
    c = np.cos(0.5 * theta)
    s = np.sin(0.5 * theta)
    k_min = max(0, m - mp)
    k_max = min(l + m, l - mp)
    pref = math.sqrt(factorial(l + mp) * factorial(l - mp) * factorial(l + m) * factorial(l - m))
    res = np.zeros_like(theta, dtype=np.float64)
    for k in range(k_min, k_max + 1):
        denom = factorial(l + m - k) * factorial(k) * factorial(mp - m + k) * factorial(l - mp - k)
        sign = -1.0 if ((mp - m + k) & 1) else 1.0
        res += (sign / denom) * (c ** (2*l + m - mp - 2*k)) * (s ** (mp - m + 2*k))
    return pref * res


def swsh(s, l, m, theta, phi):
    """Exact _s Y_{l m}(theta, phi) in Goldberg (1967) / Boyle / scri convention."""
    sign = -1.0 if (abs(s) & 1) else 1.0
    return sign * math.sqrt((2*l + 1) / (4.0 * math.pi)) * wigner_d(l, m, -s, theta) * np.exp(1j * m * phi)


def build_swsh_basis(s, l_max, TH, PH):
    n_modes = (l_max + 1) ** 2
    Y = np.zeros((n_modes, TH.shape[0], TH.shape[1]), dtype=np.complex128)
    for l in range(abs(s), l_max + 1):
        for m in range(-l, l + 1):
            Y[l*l + l + m] = swsh(s, l, m, TH, PH)
    return Y


def decode_sxs_raw(path):
    """Decode RPXMB or RPDMB SXS HDF5 file into (t, modes_corot_lmin0, log_frame, lmax)."""
    with h5py.File(path, 'r') as f:
        nt = int(f.attrs['n_times'])
        lmin, lmax = int(f.attrs['ell_min']), int(f.attrs['ell_max'])
        sw = np.array(f.attrs['shuffle_widths'], dtype=np.uint8)
        fmt = f.attrs['sxs_format']
        if isinstance(fmt, bytes):
            fmt = fmt.decode('utf-8')
        raw = bz2.decompress(f['data'][...])
    nm = (lmax + 1) ** 2 - lmin ** 2
    i1 = nt * 8
    i2 = i1 + nt * 16 * nm
    tu = _unshuffle(np.frombuffer(raw[:i1], dtype=np.uint64), sw)
    du = _unshuffle(np.frombuffer(raw[i1:i2], dtype=np.uint64), sw)
    lfu = _unshuffle(np.frombuffer(raw[i2:], dtype=np.uint64), sw)
    _LIB.xor_reverse_2d(tu.ctypes.data, nt, 1)
    t = tu.view(np.float64)
    du = np.ascontiguousarray(du.reshape((2 * nm, nt)).T)
    lfu = np.ascontiguousarray(lfu.reshape((3, nt)).T)
    if 'xor' in fmt:
        _LIB.xor_reverse_2d(du.ctypes.data, nt, 2 * nm)
        _LIB.xor_reverse_2d(lfu.ctypes.data, nt, 3)
    else:
        _LIB.diff_reverse_2d(du.ctypes.data, nt, 2 * nm)
        _LIB.diff_reverse_2d(lfu.ctypes.data, nt, 3)
    d = du.view(np.complex128)
    lf = lfu.view(np.float64)
    full_nm = (lmax + 1) ** 2
    out = np.zeros((nt, full_nm), dtype=np.complex128)
    out[:, lmin * lmin:] = d
    for l in range(lmin, lmax + 1):
        for m in range(1, l + 1):
            ip, im = l*l + l + m, l*l + l - m
            mp, mm = out[:, ip].copy(), out[:, im].copy()
            out[:, ip] = (mp + mm) / math.sqrt(2.0)
            out[:, im] = np.conj(mp - mm) / math.sqrt(2.0)
    return t, out, lf, lmax


def corot_to_inertial(modes, lf, lmax, ell_min_rot=0):
    """Apply exact 3D Wigner-D rotation from corotating frame (q=exp(lf)) to inertial frame (~q)."""
    nrm = np.linalg.norm(lf, axis=1)
    w = np.cos(nrm)
    sinc = np.where(nrm > 1e-12, np.sin(nrm) / np.where(nrm > 1e-12, nrm, 1.0), 1.0 - nrm*nrm/6.0)
    x, y, z = lf[:, 0]*sinc, lf[:, 1]*sinc, lf[:, 2]*sinc
    Ra, Rb = w - 1j*z, -y - 1j*x
    beta = 2.0 * np.arctan2(np.abs(Rb), np.abs(Ra))
    apg, amg = 2.0 * np.angle(Ra), 2.0 * np.angle(Rb)
    small = np.abs(Rb) < 1e-14
    ae = np.where(small, apg, 0.5*(apg + amg))
    ge = np.where(small, 0.0, 0.5*(apg - amg))
    out = np.zeros_like(modes)
    if ell_min_rot == 0:
        out[:, 0] = modes[:, 0]
    for l in range(max(1, ell_min_rot), lmax + 1):
        ms = np.arange(-l, l + 1)
        i0 = l * l
        blk = modes[:, i0:i0 + 2*l + 1]
        # Fast path when beta < 1e-10 everywhere (pure z-rotation)
        if np.max(beta) < 1e-10:
            for im, m in enumerate(ms):
                out[:, i0 + im] = blk[:, im] * np.exp(1j * m * apg)
        else:
            for im, m in enumerate(ms):
                acc = np.zeros(len(lf), dtype=np.complex128)
                for imp, mp in enumerate(ms):
                    acc += blk[:, imp] * np.exp(1j * (mp * ae + m * ge)) * wigner_d(l, mp, m, beta)
                out[:, i0 + im] = acc
    return out


def compute_boost_grid(v_vec, TH_p, PH_p):
    """
    Exact Lorentz boost aberration and spin-weight phase exp(i*lambda) mapping
    output rest-frame grid (TH_p, PH_p) -> unprimed inertial angles (TH_u, PH_u).
    v_vec is the velocity of the new (remnant rest) frame relative to the old inertial frame.
    Null 4-vector l'^mu = (1, n') transforms to unprimed frame via Lambda(+v):
      l^0 = gamma (1 + v . n'),   l = n' + ((gamma-1)/v^2 (v.n') + gamma) v
      n = l / l^0,   k(n') = 1 / [gamma (1 - v.n)] = gamma (1 + v.n') = l^0.
    """
    v = np.asarray(v_vec, dtype=np.float64)
    v2 = float(np.dot(v, v))
    nx = np.sin(TH_p) * np.cos(PH_p)
    ny = np.sin(TH_p) * np.sin(PH_p)
    nz = np.cos(TH_p)
    if v2 < 1e-24:
        return TH_p.copy(), PH_p.copy(), np.ones_like(TH_p), np.ones_like(TH_p, dtype=np.complex128)
    gam = 1.0 / math.sqrt(1.0 - v2)
    v_dot_np = v[0]*nx + v[1]*ny + v[2]*nz
    k_fac = gam * (1.0 + v_dot_np)  # = l^0 = 1 / [gamma(1 - v.n)]
    c_v = ((gam - 1.0) / v2) * v_dot_np + gam
    lx = nx + c_v * v[0]
    ly = ny + c_v * v[1]
    lz = nz + c_v * v[2]
    ux, uy, uz = lx / k_fac, ly / k_fac, lz / k_fac
    uz = np.clip(uz, -1.0, 1.0)
    TH_u = np.arccos(uz)
    PH_u = np.mod(np.arctan2(uy, ux), 2.0 * math.pi)

    # Compute exact spin-basis rotation phase exp(i*lambda):
    # Primed null tangent vector m' = (e_theta' + i e_phi') / sqrt(2)
    etx = np.cos(TH_p) * np.cos(PH_p)
    ety = np.cos(TH_p) * np.sin(PH_p)
    etz = -np.sin(TH_p)
    epx = -np.sin(PH_p)
    epy = np.cos(PH_p)
    epz = np.zeros_like(PH_p)
    mx_p = (etx + 1j * epx) / math.sqrt(2.0)
    my_p = (ety + 1j * epy) / math.sqrt(2.0)
    mz_p = (etz + 1j * epz) / math.sqrt(2.0)
    v_dot_mp = v[0]*mx_p + v[1]*my_p + v[2]*mz_p
    m0_u = gam * v_dot_mp
    cm = ((gam - 1.0) / v2) * v_dot_mp
    mx_u = mx_p + cm * v[0] - (m0_u / k_fac) * lx
    my_u = my_p + cm * v[1] - (m0_u / k_fac) * ly
    mz_u = mz_p + cm * v[2] - (m0_u / k_fac) * lz

    # Standard spherical basis at unprimed (TH_u, PH_u)
    utx = np.cos(TH_u) * np.cos(PH_u)
    uty = np.cos(TH_u) * np.sin(PH_u)
    utz = -np.sin(TH_u)
    upx = -np.sin(PH_u)
    upy = np.cos(PH_u)
    upz = np.zeros_like(PH_u)
    mx_s = (utx + 1j * upx) / math.sqrt(2.0)
    my_s = (uty + 1j * upy) / math.sqrt(2.0)
    mz_s = (utz + 1j * upz) / math.sqrt(2.0)

    exp_ilam = np.conj(mx_s)*mx_u + np.conj(my_s)*my_u + np.conj(mz_s)*mz_u
    assert np.max(np.abs(np.abs(exp_ilam) - 1.0)) < 1e-12, "Spin phase not unit modulus!"
    return TH_u, PH_u, k_fac, exp_ilam


def bondi_4momentum_from_psiM(psiM_lm):
    """
    Compute Bondi 4-momentum P^mu = (P^t, P^x, P^y, P^z) from s=0 modes of Moreschi supermomentum Psi_M:
    P^mu = -(1 / 4pi) int Psi_M (1, n_x, n_y, n_z) dOmega.
    Using exact Y_{00}, Y_{1m} overlaps:
      1 = sqrt(4pi) Y_{00}
      n_z = sqrt(4pi/3) Y_{10}
      n_x = sqrt(2pi/3) (Y_{1,-1} - Y_{1,1})
      n_y = i sqrt(2pi/3) (Y_{1,-1} + Y_{1,1})
    Since Psi_M is real, int Psi_M Y_{lm} = (-1)^m psiM_{l,-m} = conj(psiM_{l,m}).
    """
    c00 = psiM_lm[0].real
    c1m1, c10, c1p1 = psiM_lm[1], psiM_lm[2], psiM_lm[3]
    Pt = -c00 / math.sqrt(4.0 * math.pi)
    Pz = -c10.real / math.sqrt(12.0 * math.pi)
    Px = -(c1m1 - c1p1).real / math.sqrt(24.0 * math.pi)
    Py = -(-1j * (c1m1 + c1p1)).real / math.sqrt(24.0 * math.pi)
    # Wait: check sign of Py: n_y = i sqrt(2pi/3) (Y_{1,-1} + Y_{1,1}).
    # int Psi_M n_y = int (sum psiM_{1m} Y_{1m}) * i sqrt(2pi/3) (Y_{1,-1} + Y_{1,1})
    # = i sqrt(2pi/3) ( (-1)^(-1) psiM_{1,1} + (-1)^1 psiM_{1,-1} ) = -i sqrt(2pi/3) (psiM_{1,1} + psiM_{1,-1})!
    # Divide by -4pi: Py = +i / sqrt(24pi) * (psiM_{1,1} + psiM_{1,-1})
    Py = (1j * (c1p1 + c1m1)).real / math.sqrt(24.0 * math.pi)
    # Check Px: int Psi_M n_x = sqrt(2pi/3) * ( -psiM_{1,1} + psiM_{1,-1} )? Wait:
    # int Y_{1,m} Y_{1,m'} = (-1)^m delta_{m,-m'}.
    # So int Psi_M Y_{1,-1} = (-1)^1 psiM_{1,1} = -psiM_{1,1}; int Psi_M Y_{1,1} = (-1)^(-1) psiM_{1,-1} = -psiM_{1,-1}.
    # Wait: n_x = sqrt(2pi/3) (Y_{1,-1} - Y_{1,1}) => int Psi_M n_x = sqrt(2pi/3) (-psiM_{1,1} + psiM_{1,-1})!
    # Divide by -4pi: Px = (psiM_{1,1} - psiM_{1,-1}).real / sqrt(24pi)!
    Px = (c1p1 - c1m1).real / math.sqrt(24.0 * math.pi)
    return np.array([Pt, Px, Py, Pz], dtype=np.float64)


def bms_map_to_superrest(t, h_in, lmax, v_rem, u_ref_offset=200.0, n_in=None, psi2_in=None, L_grid=14):
    """
    Map inertial BondiCce modes (h_in, optionally n_in and psi2_in) into the exact BMS superrest
    frame of the remnant black hole using:
      1. Exact Lorentz boost by v_rem (putting remnant at rest, P^i -> 0)
      2. Exact nonlinear supertranslation alpha_{l>=2, m} killing late-time shear h'(u_ref) -> 0
    Returns dict with transformed h', N', Psi2', BMS diagnostics, and exact null memory h_mem_22.
    """
    N_th = L_grid + 1
    N_ph = 2 * L_grid + 1
    mu_gl, w_gl = np.polynomial.legendre.leggauss(N_th)
    th_gl = np.arccos(mu_gl)
    ph_gl = np.linspace(0.0, 2.0 * math.pi, N_ph, endpoint=False)
    dph = 2.0 * math.pi / N_ph
    TH_p, PH_p = np.meshgrid(th_gl, ph_gl, indexing='ij')
    W2D = w_gl[:, None] * dph

    # Output SWSH bases on undistorted primed grid
    Y_m2_p = build_swsh_basis(-2, lmax, TH_p, PH_p)
    Y_0_p = build_swsh_basis(0, lmax, TH_p, PH_p)
    W_Ym2_conj = (W2D[None, :, :] * np.conj(Y_m2_p)).reshape(((lmax + 1) ** 2, N_th * N_ph))
    W_Y0_conj = (W2D[None, :, :] * np.conj(Y_0_p)).reshape(((lmax + 1) ** 2, N_th * N_ph))

    # Boosted (distorted) unprimed angles + conformal factor k + spin phase exp(i*lambda)
    TH_u, PH_u, k_fac, exp_ilam = compute_boost_grid(v_rem, TH_p, PH_p)
    Y_m2_u = build_swsh_basis(-2, lmax, TH_u, PH_u)
    Y_0_u = build_swsh_basis(0, lmax, TH_u, PH_u)

    # First estimate u_peak on roughly offset-subtracted h22 to center the Lorentz boost
    # about the remnant formation time u_pk0 (so boost does NOT introduce a spurious
    # spatial translation delta_x = -u_pk0 * v_rem ~ O(5 M) away from the origin!).
    h22_rough = h_in[:, 8] - h_in[-1, 8]
    u_pk0_abs = float(t[np.argmax(np.abs(h22_rough))])
    t_c = t - u_pk0_abs  # centered time coordinate: t_c = 0 at merger peak
    u_ref_target = min(u_ref_offset, float(t_c[-1]) - 5.0)
    k_ref = int(np.searchsorted(t_c, u_ref_target))

    # Step A: Evaluate pre-BMS Bondi 4-momentum if psi2_in provided
    P_before = None
    if psi2_in is not None:
        psiM_before = psi2_in[k_ref].copy()
        for l in range(2, lmax + 1):
            fac = math.sqrt((l + 2) * (l + 1) * l * (l - 1))
            for m in range(-l, l + 1):
                psiM_before[l*l + l + m] += 0.25 * fac * h_in[k_ref, l*l + l + m]
        P_before = bondi_4momentum_from_psiM(psiM_before)

    # Step B: Evaluate boosted h(u, th_u, ph_u) * exp(-2i*lam) at u_ref to find exact supertranslation alpha!
    h_ref_grid = np.tensordot(h_in[k_ref], Y_m2_u, axes=(0, 0)) * (np.conj(exp_ilam) ** 2)
    h_ref_lm = h_ref_grid.reshape((-1,)) @ W_Ym2_conj.T
    alpha_lm = np.zeros((lmax + 1) ** 2, dtype=np.complex128)
    shift_lm = np.zeros_like(alpha_lm)
    for l in range(2, lmax + 1):
        fac = math.sqrt((l + 2) * (l + 1) * l * (l - 1))
        for m in range(-l, l + 1):
            h_e = 0.5 * (h_ref_lm[l*l + l + m] + ((-1) ** m) * np.conj(h_ref_lm[l*l + l - m]))
            alpha_lm[l*l + l + m] = h_e / fac
            shift_lm[l*l + l + m] = h_e

    alpha_grid = np.tensordot(alpha_lm, Y_0_p, axes=(0, 0)).real  # (N_th, N_ph)
    shift_grid = np.tensordot(shift_lm, Y_m2_p, axes=(0, 0))

    # Full nonlinear BMS transformation on ringdown window t_c' in [-35, +210] centered at merger!
    v2 = float(np.dot(v_rem, v_rem))
    gam = 1.0 / math.sqrt(1.0 - v2)
    u_p_all = t_c / gam
    u_lo = max(float(np.max(k_fac * (t_c[0] - alpha_grid))) + 0.2, -35.0 / gam)
    u_hi = min(float(np.min(k_fac * (t_c[-1] - alpha_grid))) - 0.2, 215.0 / gam)
    u_prime = u_p_all[(u_p_all >= u_lo) & (u_p_all <= u_hi)]

    # Restrict input slice to needed centered-time range
    u_need_lo = float(np.min(u_prime[0] / k_fac + alpha_grid)) - 1.0
    u_need_hi = float(np.max(u_prime[-1] / k_fac + alpha_grid)) + 1.0
    i_lo = max(0, int(np.searchsorted(t_c, u_need_lo)) - 2)
    i_hi = min(len(t_c), int(np.searchsorted(t_c, u_need_hi)) + 2)
    t_sub = t_c[i_lo:i_hi]

    # Transform h
    h_grid_u = np.tensordot(h_in[i_lo:i_hi], Y_m2_u, axes=(1, 0))
    h_grid_u = (h_grid_u * (np.conj(exp_ilam)[None, :, :] ** 2) - shift_grid[None, :, :]) / k_fac[None, :, :]
    hp_grid = np.empty((len(u_prime), N_th, N_ph), dtype=np.complex128)
    for i in range(N_th):
        for j in range(N_ph):
            u_eval = u_prime / k_fac[i, j] + alpha_grid[i, j]
            hp_grid[:, i, j] = CubicSpline(t_sub, h_grid_u[:, i, j])(u_eval)
    hp_lm = hp_grid.reshape((len(u_prime), -1)) @ W_Ym2_conj.T

    # Transform News N = dh/du: under BMS boost, N' = d(h')/du' = (1/k) d/du (h/k) = N / k^2 * exp(-2i*lam)
    np_lm = None
    h_mem_lm = None
    if n_in is not None:
        n_grid_u = np.tensordot(n_in[i_lo:i_hi], Y_m2_u, axes=(1, 0))
        n_grid_u = (n_grid_u * (np.conj(exp_ilam)[None, :, :] ** 2)) / (k_fac[None, :, :] ** 2)
        np_grid = np.empty((len(u_prime), N_th, N_ph), dtype=np.complex128)
        for i in range(N_th):
            for j in range(N_ph):
                u_eval = u_prime / k_fac[i, j] + alpha_grid[i, j]
                np_grid[:, i, j] = CubicSpline(t_sub, n_grid_u[:, i, j])(u_eval)
        np_lm = np_grid.reshape((len(u_prime), -1)) @ W_Ym2_conj.T

        # Compute exact null memory rate from Giesler et al. (2411.11269 Eq. 6):
        # Psi_M = Psi_2 + (1/4) hbar hdot + (1/4) eth_G^2 h,  dPsi_M/du = +(1/4) |hdot|^2
        # => hdot_mem_{lm}(u') = (|N'|^2)_{lm} / sqrt((l+2)(l+1)l(l-1))
        flux_grid = np.abs(np_grid) ** 2  # (nt', N_th, N_ph), real
        flux_lm = flux_grid.reshape((len(u_prime), -1)) @ W_Y0_conj.T
        hdot_mem_lm = np.zeros_like(hp_lm)
        for l in range(2, lmax + 1):
            fac = math.sqrt((l + 2) * (l + 1) * l * (l - 1))
            for m in range(-l, l + 1):
                hdot_mem_lm[:, l*l + l + m] = flux_lm[:, l*l + l + m] / fac
        # Integrate from u_ref backward so h_mem(u_ref) = 0 in the remnant superrest frame!
        dt_p = np.diff(u_prime)
        h_mem_lm = np.zeros_like(hp_lm)
        h_mem_lm[1:] = np.cumsum(0.5 * (hdot_mem_lm[:-1] + hdot_mem_lm[1:]) * dt_p[:, None], axis=0)
        # Shift so h_mem vanishes at the end (u_ref)
        k_ref_p = int(np.searchsorted(u_prime, (u_ref_target / gam)))
        k_ref_p = min(k_ref_p, len(u_prime) - 1)
        h_mem_lm -= h_mem_lm[k_ref_p:k_ref_p + 1]

    # Verify post-BMS Bondi 4-momentum using psi2_in at u_ref (static limit where psi3=psi4=0!)
    P_after = None
    psi2_after_22 = None
    if psi2_in is not None:
        # At late time u_ref, psi3 ~ psi4 ~ 0, so psi2'(u_ref) = psi2(u_ref, th_u, ph_u) / k^3
        # Check Moreschi supermomentum Psi_M' = Psi2' + 0.5 eth_GHP^2 h'
        psi2_grid_ref = np.tensordot(psi2_in[k_ref], Y_0_u, axes=(0, 0)) / (k_fac ** 3)
        psi2_p_ref = psi2_grid_ref.reshape((-1,)) @ W_Y0_conj.T
        k_ref_p = min(int(np.searchsorted(u_prime, u_ref_target / gam)), len(u_prime) - 1)
        psiM_after = psi2_p_ref.copy()
        for l in range(2, lmax + 1):
            fac = math.sqrt((l + 2) * (l + 1) * l * (l - 1))
            for m in range(-l, l + 1):
                psiM_after[l*l + l + m] += 0.25 * fac * hp_lm[k_ref_p, l*l + l + m]
        P_after = bondi_4momentum_from_psiM(psiM_after)
        psi2_after_22 = complex(psi2_p_ref[8])

    # Find sub-sample spline peak of |h'_{22}(u')|!
    amp22 = np.abs(hp_lm[:, 8])
    imax = int(np.argmax(amp22))
    # Refine peak with cubic spline on [imax-5, imax+5]
    j0, j1 = max(0, imax - 5), min(len(u_prime), imax + 6)
    cs_amp = CubicSpline(u_prime[j0:j1], amp22[j0:j1])
    u_fine = np.linspace(u_prime[max(0, imax - 1)], u_prime[min(len(u_prime) - 1, imax + 1)], 2001)
    u_peak_exact = float(u_fine[np.argmax(cs_amp(u_fine))])
    h22_peak_amp = float(np.max(cs_amp(u_fine)))
    u_rel = u_prime - u_peak_exact

    # Late-time residual shear check at u_rel = 180M..200M
    late_m = (u_rel >= 180.0) & (u_rel <= 205.0)
    h22_late_after = float(np.max(np.abs(hp_lm[late_m, 8]))) if np.any(late_m) else float(abs(hp_lm[-1, 8]))
    h20_late_after = float(np.max(np.abs(hp_lm[late_m, 6]))) if np.any(late_m) else float(abs(hp_lm[-1, 6]))

    diag = {
        'u_peak_raw': float(t[np.argmax(np.abs(h_in[:, 8]))]),
        'u_peak_bms': float(u_pk0_abs + u_peak_exact),
        'h22_peak_amp': h22_peak_amp,
        'h22_late_before': float(abs(h_in[k_ref, 8])),
        'h20_late_before': float(abs(h_in[k_ref, 6])),
        'h22_late_after': h22_late_after,
        'h20_late_after': h20_late_after,
        'alpha_20_abs': float(abs(alpha_lm[6])),
        'alpha_22_abs': float(abs(alpha_lm[8])),
        'alpha_max_abs': float(np.max(np.abs(alpha_grid))),
        'v_rem_input': [float(x) for x in v_rem],
        'P_before': [float(x) for x in P_before] if P_before is not None else None,
        'P_after': [float(x) for x in P_after] if P_after is not None else None,
    }
    if P_before is not None:
        diag['v_bondi_before'] = float(np.linalg.norm(P_before[1:]) / P_before[0])
        diag['M_bondi_before'] = float(math.sqrt(max(0.0, P_before[0]**2 - np.dot(P_before[1:], P_before[1:]))))
    if P_after is not None:
        diag['v_bondi_after'] = float(np.linalg.norm(P_after[1:]) / P_after[0])
        diag['M_bondi_after'] = float(math.sqrt(max(0.0, P_after[0]**2 - np.dot(P_after[1:], P_after[1:]))))

    return {
        'u': u_rel,
        'h_lm': hp_lm[:, :49],  # keep ell <= 6 (49 modes)
        'n_lm': np_lm[:, :49] if np_lm is not None else None,
        'h_mem_lm': h_mem_lm[:, :49] if h_mem_lm is not None else None,
        'diag': diag,
    }


def preprocess_all(only_sims=None):
    raw_dir = '.tmp/PC-002461/raw'
    out_dir = '.tmp/PC-002461/processed'
    os.makedirs(out_dir, exist_ok=True)
    manifest = json.load(open(os.path.join(raw_dir, 'manifest.json')))
    sum_path = os.path.join(out_dir, 'bms_summary.json')
    summary = json.load(open(sum_path)) if (only_sims is not None and os.path.exists(sum_path)) else {}

    for sim, info in manifest.items():
        if only_sims is not None and sim not in only_sims:
            continue
        t0 = time.time()
        levs = info['levs']
        lev_lo, lev_hi = levs[0], levs[-1]
        r_prim, r_sec = info['r_prim'], info['r_sec']
        # Load metadata (prefer lev_hi; fallback lev_lo if lev_lo missing)
        meta_hi = json.load(open(os.path.join(raw_dir, sim, lev_hi, 'metadata.json')))
        meta_lo_path = os.path.join(raw_dir, sim, lev_lo, 'metadata.json')
        meta_lo = json.load(open(meta_lo_path)) if os.path.exists(meta_lo_path) else meta_hi

        def get_remnant(m):
            mf = float(m['remnant_mass'])
            cf = np.array(m['remnant_dimensionless_spin'], dtype=np.float64)
            vf = np.array(m['remnant_velocity'], dtype=np.float64)
            m1 = float(m.get('reference_mass1', m.get('initial_mass1', 0.5)))
            m2 = float(m.get('reference_mass2', m.get('initial_mass2', 0.5)))
            return mf, float(np.linalg.norm(cf)), cf, vf, m1 / m2, float(m1 + m2)

        mf_hi, chif_hi, cf_vec_hi, vf_hi, q_val, mref_hi = get_remnant(meta_hi)
        mf_lo, chif_lo, cf_vec_lo, vf_lo, _, mref_lo = get_remnant(meta_lo)

        # Process 3 CCE datasets per binary:
        #   1. (lev_hi, r_prim) + News + Psi2
        #   2. (lev_lo, r_prim)
        #   3. (lev_hi, r_sec)
        def load_and_bms(lv, rad, vf, with_aux=False):
            hp = os.path.join(raw_dir, sim, lv, 'bondi_cce', f'rhOverM_BondiCce_{rad}.h5')
            t, hc, lf, lmax = decode_sxs_raw(hp)
            # Slice to [u_peak_approx - 55, u_peak_approx + 260] before 3D rotation for speed!
            ipk = int(np.argmax(np.abs(hc[:, 8] - hc[-1, 8])))
            u0 = t[ipk]
            i0 = max(0, int(np.searchsorted(t, u0 - 55.0)))
            i1 = min(len(t), int(np.searchsorted(t, u0 + 260.0)))
            sl = slice(i0, i1)
            t_s = t[sl]
            h_in = corot_to_inertial(hc[sl], lf[sl], lmax, ell_min_rot=2)
            n_in, p_in = None, None
            if with_aux:
                np_f = os.path.join(raw_dir, sim, lv, 'bondi_cce', f'r2News_BondiCce_{rad}.h5')
                pp_f = os.path.join(raw_dir, sim, lv, 'bondi_cce', f'r3Psi2OverM_BondiCce_{rad}.h5')
                tn, nc, lfn, _ = decode_sxs_raw(np_f)
                tp, pc, lfp, _ = decode_sxs_raw(pp_f)
                assert len(tn) == len(t) and len(tp) == len(t)
                n_in = corot_to_inertial(nc[sl], lfn[sl], lmax, ell_min_rot=2)
                p_in = corot_to_inertial(pc[sl], lfp[sl], lmax, ell_min_rot=0)
            return bms_map_to_superrest(t_s, h_in, lmax, vf, u_ref_offset=200.0, n_in=n_in, psi2_in=p_in)

        res_hi = load_and_bms(lev_hi, r_prim, vf_hi, with_aux=True)
        res_lo = load_and_bms(lev_lo, r_prim, vf_lo, with_aux=False)
        res_r2 = load_and_bms(lev_hi, r_sec, vf_hi, with_aux=False)

        # Save compact NPZ
        npz_path = os.path.join(out_dir, f'{sim}.npz')
        np.savez_compressed(
            npz_path,
            u_hi=res_hi['u'], h_hi=res_hi['h_lm'], n_hi=res_hi['n_lm'], h_mem_hi=res_hi['h_mem_lm'],
            u_lo=res_lo['u'], h_lo=res_lo['h_lm'],
            u_r2=res_r2['u'], h_r2=res_r2['h_lm'],
        )
        d = res_hi['diag']
        summary[sim] = {
            'q': q_val, 'M_ref': mref_hi,
            'lev_hi': lev_hi, 'lev_lo': lev_lo, 'r_prim': r_prim, 'r_sec': r_sec,
            'M_f_hi': mf_hi, 'chi_f_hi': chif_hi, 'M_f_lo': mf_lo, 'chi_f_lo': chif_lo,
            'dM_f_lev': abs(mf_hi - mf_lo), 'dchi_f_lev': abs(chif_hi - chif_lo),
            'chi1z': float(meta_hi['reference_dimensionless_spin1'][2]),
            'chi2z': float(meta_hi['reference_dimensionless_spin2'][2]),
            'bms_hi': d, 'bms_lo': res_lo['diag'], 'bms_r2': res_r2['diag'],
        }
        print(
            f"[{sim:26s}] {time.time()-t0:4.1f}s | Mf={mf_hi:.6f} (Mb={d.get('M_bondi_after',0):.6f}) "
            f"chi={chif_hi:.5f} | v_bondi: {d.get('v_bondi_before',0):.2e}->{d.get('v_bondi_after',0):.2e} | "
            f"h22_late: {d['h22_late_before']:.2e}->{d['h22_late_after']:.2e} | "
            f"h20_mem_jump: {abs(res_hi['h_mem_lm'][0,6]):.4f} vs raw {d['h20_late_before']:.4f}",
            flush=True
        )

    # Also preprocess extrapolated multi-Lev SXS:BBH:0305 (Lev2..6) and SXS:BBH:2423 (Lev1..3)
    if only_sims is None:
        for sxs_id, levs in [('SXS_BBH_0305', ['Lev2', 'Lev3', 'Lev4', 'Lev5', 'Lev6']),
                             ('SXS_BBH_2423', ['Lev1', 'Lev2', 'Lev3'])]:
            data_dict = {}
            meta_dict = {}
            for lv in levs:
                mp = os.path.join(raw_dir, sxs_id, f'{lv}_metadata.json')
                hp = os.path.join(raw_dir, sxs_id, f'{lv}_Strain_N2.h5')
                meta = json.load(open(mp))
                t, hc, lf, lmax = decode_sxs_raw(hp)
                ipk = int(np.argmax(np.abs(hc[:, 8])))
                u0 = t[ipk]
                sl = slice(max(0, int(np.searchsorted(t, u0 - 35.0))), min(len(t), int(np.searchsorted(t, u0 + 180.0))))
                t_s = t[sl]
                h_in = corot_to_inertial(hc[sl], lf[sl], lmax, ell_min_rot=2)
                # Sub-sample peak of |h22|
                amp = np.abs(h_in[:, 8])
                im = int(np.argmax(amp))
                cs = CubicSpline(t_s[max(0, im-5):min(len(t_s), im+6)], amp[max(0, im-5):min(len(t_s), im+6)])
                uf = np.linspace(t_s[max(0, im-1)], t_s[min(len(t_s)-1, im+1)], 2001)
                upk = float(uf[np.argmax(cs(uf))])
                data_dict[f'u_{lv}'] = t_s - upk
                data_dict[f'h_{lv}'] = h_in[:, :49]
                meta_dict[lv] = {
                    'M_f': float(meta['remnant_mass']),
                    'M_ref': float(meta.get('reference_mass1', meta.get('initial_mass1', 0.5))
                                   + meta.get('reference_mass2', meta.get('initial_mass2', 0.5))),
                    'chi_f': float(np.linalg.norm(meta['remnant_dimensionless_spin'])),
                    'h22_peak': float(np.max(cs(uf))),
                }
            np.savez_compressed(os.path.join(out_dir, f'{sxs_id}.npz'), **data_dict)
            summary[sxs_id] = {'levs': levs, 'meta_by_lev': meta_dict}
            print(f"[{sxs_id:26s}] preprocessed {levs} | Mf={meta_dict[levs[-1]]['M_f']:.6f}, chi={meta_dict[levs[-1]]['chi_f']:.5f}", flush=True)

    with open(os.path.join(out_dir, 'bms_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)
    print("Saved bms_summary.json and all processed NPZs!")


if __name__ == '__main__':
    import sys
    only = sys.argv[1:] if len(sys.argv) > 1 else None
    preprocess_all(only_sims=only)
