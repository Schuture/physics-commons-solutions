"""Perturbative EFTofLSS models in redshift space for equilateral PNG inference:
- Exact SPT kernels F2, G2, F3, G3, F4, G4 and galaxy bias operators G2, Gamma3, delta^3
- Exact RSD kernels Z1, Z2, Z3 (including all bias, tidal, and velocity-mapping terms)
- 1-loop RSD power spectrum P_gg(k, mu) = P_tree(IR) + P_22 + P_13 + P_12^{fNL} + P_{b_psi} + P_ctr + P_stoch
- Tree-level RSD bispectrum B_ggg(k1,k2,k3; mu1, phi) with exact BMSZ/IS IR resummation (plus approx modes!)
- Exact 1-loop real-space (+ factorized/exact RSD) bispectrum B_222 + B_321^I + B_321^II + B_411
  (Numba-accelerated for single-core speed!)
- Bispectrum multipoles B_l (l=0,2,4) in Scoccimarro (2015) Yamamoto convention tied to k1
- Multi-tracer support (arbitrary b1, b2, bG2, bGamma3, b_psi, nbar, counterterms per tracer)
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
from numba import njit
from cosmo import S_equil, S_ortho, S_local, B_prim_matter

K_NL_REF = 0.45  # h/Mpc (convention of arXiv:2511.14677 & arXiv:2512.04266)


# ---------------------------------------------------------------------------
# Fast numba SPT kernels (exact Goroff recursion up to n=4)
# ---------------------------------------------------------------------------
@njit(cache=True)
def _dot(a0, a1, a2, b0, b1, b2):
    return a0 * b0 + a1 * b1 + a2 * b2


@njit(cache=True)
def _norm2(a0, a1, a2):
    return a0 * a0 + a1 * a1 + a2 * a2


@njit(cache=True)
def _F2(a0, a1, a2, b0, b1, b2):
    a2n = _norm2(a0, a1, a2)
    b2n = _norm2(b0, b1, b2)
    if a2n < 1e-24 or b2n < 1e-24:
        return 0.0
    ab = _dot(a0, a1, a2, b0, b1, b2)
    return 5.0 / 7.0 + 0.5 * ab * (1.0 / a2n + 1.0 / b2n) + (2.0 / 7.0) * (ab * ab) / (a2n * b2n)


@njit(cache=True)
def _G2(a0, a1, a2, b0, b1, b2):
    a2n = _norm2(a0, a1, a2)
    b2n = _norm2(b0, b1, b2)
    if a2n < 1e-24 or b2n < 1e-24:
        return 0.0
    ab = _dot(a0, a1, a2, b0, b1, b2)
    return 3.0 / 7.0 + 0.5 * ab * (1.0 / a2n + 1.0 / b2n) + (4.0 / 7.0) * (ab * ab) / (a2n * b2n)


@njit(cache=True)
def _FG2(a0, a1, a2, b0, b1, b2):
    a2n = _norm2(a0, a1, a2)
    b2n = _norm2(b0, b1, b2)
    if a2n < 1e-24 or b2n < 1e-24:
        return 0.0
    ab = _dot(a0, a1, a2, b0, b1, b2)
    return (ab * ab) / (a2n * b2n) - 1.0


@njit(cache=True)
def _alpha(a0, a1, a2, b0, b1, b2):
    a2n = _norm2(a0, a1, a2)
    if a2n < 1e-24:
        return 0.0
    return _dot(a0 + b0, a1 + b1, a2 + b2, a0, a1, a2) / a2n


@njit(cache=True)
def _beta(a0, a1, a2, b0, b1, b2):
    a2n = _norm2(a0, a1, a2)
    b2n = _norm2(b0, b1, b2)
    if a2n < 1e-24 or b2n < 1e-24:
        return 0.0
    c2n = _norm2(a0 + b0, a1 + b1, a2 + b2)
    return 0.5 * c2n * _dot(a0, a1, a2, b0, b1, b2) / (a2n * b2n)


@njit(cache=True)
def _F3_unsym(a0, a1, a2, b0, b1, b2, c0, c1, c2):
    # m=1: G1(a) * [7 alpha(a, b+c) F2(b,c) + 2 beta(a, b+c) G2(b,c)] / 18
    bc0, bc1, bc2 = b0 + c0, b1 + c1, b2 + c2
    t1 = 7.0 * _alpha(a0, a1, a2, bc0, bc1, bc2) * _F2(b0, b1, b2, c0, c1, c2) + \
         2.0 * _beta(a0, a1, a2, bc0, bc1, bc2) * _G2(b0, b1, b2, c0, c1, c2)
    # m=2: G2(a,b) * [7 alpha(a+b, c) F1(c) + 2 beta(a+b, c) G1(c)] / 18
    ab0, ab1, ab2 = a0 + b0, a1 + b1, a2 + b2
    t2 = _G2(a0, a1, a2, b0, b1, b2) * (7.0 * _alpha(ab0, ab1, ab2, c0, c1, c2) + 2.0 * _beta(ab0, ab1, ab2, c0, c1, c2))
    return (t1 + t2) / 18.0


@njit(cache=True)
def _G3_unsym(a0, a1, a2, b0, b1, b2, c0, c1, c2):
    bc0, bc1, bc2 = b0 + c0, b1 + c1, b2 + c2
    t1 = 3.0 * _alpha(a0, a1, a2, bc0, bc1, bc2) * _F2(b0, b1, b2, c0, c1, c2) + \
         6.0 * _beta(a0, a1, a2, bc0, bc1, bc2) * _G2(b0, b1, b2, c0, c1, c2)
    ab0, ab1, ab2 = a0 + b0, a1 + b1, a2 + b2
    t2 = _G2(a0, a1, a2, b0, b1, b2) * (3.0 * _alpha(ab0, ab1, ab2, c0, c1, c2) + 6.0 * _beta(ab0, ab1, ab2, c0, c1, c2))
    return (t1 + t2) / 18.0


@njit(cache=True)
def _F3_sym(a0, a1, a2, b0, b1, b2, c0, c1, c2):
    return (
        _F3_unsym(a0, a1, a2, b0, b1, b2, c0, c1, c2)
        + _F3_unsym(a0, a1, a2, c0, c1, c2, b0, b1, b2)
        + _F3_unsym(b0, b1, b2, a0, a1, a2, c0, c1, c2)
        + _F3_unsym(b0, b1, b2, c0, c1, c2, a0, a1, a2)
        + _F3_unsym(c0, c1, c2, a0, a1, a2, b0, b1, b2)
        + _F3_unsym(c0, c1, c2, b0, b1, b2, a0, a1, a2)
    ) / 6.0


@njit(cache=True)
def _G3_sym(a0, a1, a2, b0, b1, b2, c0, c1, c2):
    return (
        _G3_unsym(a0, a1, a2, b0, b1, b2, c0, c1, c2)
        + _G3_unsym(a0, a1, a2, c0, c1, c2, b0, b1, b2)
        + _G3_unsym(b0, b1, b2, a0, a1, a2, c0, c1, c2)
        + _G3_unsym(b0, b1, b2, c0, c1, c2, a0, a1, a2)
        + _G3_unsym(c0, c1, c2, a0, a1, a2, b0, b1, b2)
        + _G3_unsym(c0, c1, c2, b0, b1, b2, a0, a1, a2)
    ) / 6.0


@njit(cache=True)
def _FGamma3_sym(a0, a1, a2, b0, b1, b2, c0, c1, c2):
    # Gamma_3 = G2(Phi, Phi) - G2(Phi_v, Phi_v) at 3rd order:
    # (4/7) * (1 - mu_12^2) * (mu_{(12),3}^2 - 1) = -(4/7) * FG2(1,2) * FG2(1+2, 3), symmetrized over 3 perms
    t1 = _FG2(a0, a1, a2, b0, b1, b2) * _FG2(a0 + b0, a1 + b1, a2 + b2, c0, c1, c2)
    t2 = _FG2(a0, a1, a2, c0, c1, c2) * _FG2(a0 + c0, a1 + c1, a2 + c2, b0, b1, b2)
    t3 = _FG2(b0, b1, b2, c0, c1, c2) * _FG2(b0 + c0, b1 + c1, b2 + c2, a0, a1, a2)
    return -(4.0 / 7.0) * (t1 + t2 + t3) / 3.0


@njit(cache=True)
def _Z2_scalar(a0, a1, a2, b0, b1, b2, b1p, b2p, bG2p, f):
    k0, k1, k2 = a0 + b0, a1 + b1, a2 + b2
    k2n = _norm2(k0, k1, k2)
    a2n = _norm2(a0, a1, a2)
    b2n = _norm2(b0, b1, b2)
    if k2n < 1e-24 or a2n < 1e-24 or b2n < 1e-24:
        return 0.0
    mu2 = (k2 * k2) / k2n
    mu1_ov_k1 = a2 / a2n
    mu2_ov_k2 = b2 / b2n
    z1_a = b1p + f * (a2 * a2) / a2n
    z1_b = b1p + f * (b2 * b2) / b2n
    return (
        0.5 * b2p
        + bG2p * _FG2(a0, a1, a2, b0, b1, b2)
        + b1p * _F2(a0, a1, a2, b0, b1, b2)
        + f * mu2 * _G2(a0, a1, a2, b0, b1, b2)
        + 0.5 * f * k2 * (mu1_ov_k1 * z1_b + mu2_ov_k2 * z1_a)
    )


@njit(cache=True)
def _Z3_sym_scalar(a0, a1, a2, b0, b1, b2, c0, c1, c2, b1p, b2p, bG2p, bGam3p, b3p, f):
    """Exact symmetrized 3rd-order RSD kernel Z3(a,b,c) from Eulerian velocity mapping:
    delta^(s)(k) = delta_g^(r)(k)
      + f k_z [delta_g^(r) u_z]_k     (where u_z(q) = q_z/q^2 * theta(q))
      + (1/2) f^2 k_z^2 [delta_g^(r) u_z^2]_k
      + (1/6) f^3 k_z^3 [u_z^3]_k
    (Note: in Fourier space, [-i k_z * (i q_z / q^2)] = +k_z q_z / q^2.)
    """
    k0, k1, k2 = a0 + b0 + c0, a1 + b1 + c1, a2 + b2 + c2
    kz = k2

    # Helper for delta_{g,1}(x) = b1, delta_{g,2}(x,y) = b1 F2 + b2/2 + bG2 FG2
    # Order-3 deterministic real-space galaxy kernel:
    f2_ab = _F2(a0, a1, a2, b0, b1, b2)
    f2_ac = _F2(a0, a1, a2, c0, c1, c2)
    f2_bc = _F2(b0, b1, b2, c0, c1, c2)
    fg2_a_bc = _FG2(a0, a1, a2, b0 + c0, b1 + c1, b2 + c2)
    fg2_b_ac = _FG2(b0, b1, b2, a0 + c0, a1 + c1, a2 + c2)
    fg2_c_ab = _FG2(c0, c1, c2, a0 + b0, a1 + b1, a2 + b2)

    dg3_r = (
        b1p * _F3_sym(a0, a1, a2, b0, b1, b2, c0, c1, c2)
        + (b2p / 3.0) * (f2_ab + f2_ac + f2_bc)
        + (2.0 * bG2p / 3.0) * (fg2_a_bc * f2_bc + fg2_b_ac * f2_ac + fg2_c_ab * f2_ab)
        + bGam3p * _FGamma3_sym(a0, a1, a2, b0, b1, b2, c0, c1, c2)
        + b3p / 6.0
    )

    # Wait: include exact theta^(3) mapping term (f k_z^2 / k^2 G3)!
    # Remember: in Eulerian RSD mapping, delta_s = (1 + delta_g) / |1 + f du_z/dz| - 1:
    # At 3rd order (with u_z = d_z/d^2 theta):
    #   delta_s^(3) = dg3_r + f (kz^2/k^2) G3
    #     + f kz [ dg1(a) u2(bc) + dg2(ab) u1(c) + (perms) ] / 3  (wait: check factor of 1/3 vs 1!)
    # Check careful symmetry!
    #   [dg1 * u2]_k = (1/3) sum_3 dg1(a) u2(b,c)
    #   [dg2 * u1]_k = (1/3) sum_3 dg2(a,b) u1(c)
    #   [dg0 * u3]_k = u3(a,b,c) = (kz/k^2) G3(a,b,c)
    #   [dg1 * u1 * u1]_k = (1/3) sum_3 dg1(a) u1(b) u1(c)
    #   [u2 * u1]_k = (1/3) sum_3 u2(a,b) u1(c)
    #   [u1^3]_k = u1(a) u1(b) u1(c)
    # CHECK: for pure Kaiser+mapping of a linear field (F2=G2=F3=G3=0, b2=bG2=bGam3=b3=0):
    #   exp(f kz sum q_iz/q_i^2 d_i) * (b1 + f kz sum q_iz/q_i^2 d_i? NO: (1 + b1 d) * exp(f kz u_z))!
    #   Coefficient of d_a d_b d_c is:
    #     (1/3!)*f^3 kz^3 u_a u_b u_c + (1/2!)*f^2 kz^2 * (1/3)(b1 u_b u_c + b1 u_a u_c + b1 u_a u_b)!
    #   Check: (1/6) f^3 kz^3 u1(a)u1(b)u1(c) + (1/2) f^2 kz^2 * (1/3)(b1 u_b u_c + ...) = EXACT!
    k2n = _norm2(k0, k1, k2)
    a2n = _norm2(a0, a1, a2)
    b2n = _norm2(b0, b1, b2)
    c2n = _norm2(c0, c1, c2)
    ab2n = _norm2(a0 + b0, a1 + b1, a2 + b2)
    ac2n = _norm2(a0 + c0, a1 + c1, a2 + c2)
    bc2n = _norm2(b0 + c0, b1 + c1, b2 + c2)

    u1_a = a2 / a2n if a2n > 1e-24 else 0.0
    u1_b = b2 / b2n if b2n > 1e-24 else 0.0
    u1_c = c2 / c2n if c2n > 1e-24 else 0.0

    u2_ab = ((a2 + b2) / ab2n * _G2(a0, a1, a2, b0, b1, b2)) if ab2n > 1e-24 else 0.0
    u2_ac = ((a2 + c2) / ac2n * _G2(a0, a1, a2, c0, c1, c2)) if ac2n > 1e-24 else 0.0
    u2_bc = ((b2 + c2) / bc2n * _G2(b0, b1, b2, c0, c1, c2)) if bc2n > 1e-24 else 0.0

    u3 = (kz / k2n * _G3_sym(a0, a1, a2, b0, b1, b2, c0, c1, c2)) if k2n > 1e-24 else 0.0

    dg2_ab = b1p * f2_ab + 0.5 * b2p + bG2p * _FG2(a0, a1, a2, b0, b1, b2)
    dg2_ac = b1p * f2_ac + 0.5 * b2p + bG2p * _FG2(a0, a1, a2, c0, c1, c2)
    dg2_bc = b1p * f2_bc + 0.5 * b2p + bG2p * _FG2(b0, b1, b2, c0, c1, c2)

    # Term 1: f kz [ u3 + (1/3) sum (dg1 u2 + dg2 u1) ]
    term_f1 = f * kz * (
        u3
        + (b1p * (u2_bc + u2_ac + u2_ab) + dg2_ab * u1_c + dg2_ac * u1_b + dg2_bc * u1_a) / 3.0
    )
    # Term 2: (1/2) f^2 kz^2 [ (1/3) sum (b1 u1 u1 + 2 u2 u1) ]
    # Wait: check (1/2) f^2 kz^2 [ (1 + dg) u^2 ]_3 = (1/2) f^2 kz^2 [ dg1 u1^2 + 2 u1 u2 ]
    term_f2 = 0.5 * f * f * kz * kz * (
        b1p * (u1_b * u1_c + u1_a * u1_c + u1_a * u1_b)
        + 2.0 * (u2_ab * u1_c + u2_ac * u1_b + u2_bc * u1_a)
    ) / 3.0
    # Term 3: (1/6) f^3 kz^3 u1_a u1_b u1_c
    term_f3 = (f * f * f * kz * kz * kz / 6.0) * u1_a * u1_b * u1_c
    return dg3_r + term_f1 + term_f2 + term_f3


# ---------------------------------------------------------------------------
# Fast 1-loop RSD Power Spectrum P_22 + P_13 + P_12^{fNL}
# ---------------------------------------------------------------------------
@njit(cache=True)
def _interp_loglog(x, lx_grid, ly_grid):
    if x <= 0.0:
        return 0.0
    lx = np.log(x)
    n = len(lx_grid)
    if lx <= lx_grid[0]:
        return np.exp(ly_grid[0])
    if lx >= lx_grid[n - 1]:
        return np.exp(ly_grid[n - 1])
    # binary search
    lo = 0
    hi = n - 1
    while hi - lo > 1:
        mid = (lo + hi) >> 1
        if lx_grid[mid] <= lx:
            lo = mid
        else:
            hi = mid
    t = (lx - lx_grid[lo]) / (lx_grid[hi] - lx_grid[lo])
    return np.exp(ly_grid[lo] + t * (ly_grid[hi] - ly_grid[lo]))


@njit(cache=True)
def _k_frame_basis(mu):
    """Orthonormal basis (e1, e2, khat) with khat = (smu, 0, mu)."""
    smu = np.sqrt(max(0.0, 1.0 - mu * mu))
    # e1 = (mu, 0, -smu), e2 = (0, 1, 0), khat = (smu, 0, mu)
    return smu, mu


@njit(cache=True)
def _compute_P22_P13_basis(k_arr, mu_arr, lp_nodes, w_lp, ct_nodes, w_ct, phi_nodes, w_phi,
                           lk_tab, lP_tab, f):
    """Precompute exact bias-independent coefficient arrays for P_22 and P_13 on (nk, nmu).
    Aligns loop polar axis with k_hat so azimuthal dependence is a finite trig polynomial (degree<=4),
    and uses p <-> k-p symmetry (integrating 2x over |q| > |p|) for P_22 so q=k-p never hits 0!
    """
    nk = len(k_arr)
    nmu = len(mu_arr)
    np_ = len(lp_nodes)
    nct = len(ct_nodes)
    nph = len(phi_nodes)
    inv_2pi3 = 1.0 / (8.0 * np.pi**3)

    P22_b = np.zeros((nk, nmu, 10))
    P13_b = np.zeros((nk, nmu, 5))

    p_vals = np.exp(lp_nodes)
    Pp_vals = np.empty(np_)
    for ip in range(np_):
        Pp_vals[ip] = _interp_loglog(p_vals[ip], lk_tab, lP_tab)

    for ik in range(nk):
        k = k_arr[ik]
        Pk = _interp_loglog(k, lk_tab, lP_tab)
        for im in range(nmu):
            mu = mu_arr[im]
            smu, cmu = _k_frame_basis(mu)
            kx, ky, kz = k * smu, 0.0, k * cmu
            acc22 = np.zeros(10)
            acc13 = np.zeros(5)
            for ip in range(np_):
                p = p_vals[ip]
                Pp = Pp_vals[ip]
                pref_p = p * p * p * w_lp[ip] * inv_2pi3
                for ict in range(nct):
                    # ct is cos(theta_{kp})!
                    ct = ct_nodes[ict]
                    st = np.sqrt(max(0.0, 1.0 - ct * ct))
                    q2 = k * k + p * p - 2.0 * k * p * ct
                    q = np.sqrt(max(0.0, q2))
                    Pq = _interp_loglog(q, lk_tab, lP_tab) if q > 1e-7 else 0.0
                    # Smooth C^inf symmetric partition of unity for P22 (w(p,q)+w(q,p) === 2, kills q->0 pole as q^8!)
                    p8 = p**8
                    q8 = q**8
                    sym22 = 2.0 * q8 / (p8 + q8) if (p8 + q8) > 0.0 else 1.0
                    w_pt = pref_p * w_ct[ict]
                    for iph in range(nph):
                        ph = phi_nodes[iph]
                        cph = np.cos(ph)
                        sph = np.sin(ph)
                        # p = p*(ct*khat + st*(cph*e1 + sph*e2))
                        px = p * (ct * smu + st * cph * cmu)
                        py = p * (st * sph)
                        pz = p * (ct * cmu - st * cph * smu)
                        w = w_pt * w_phi[iph]

                        if sym22 > 0.0 and q > 1e-7:
                            qx, qy, qz = kx - px, ky - py, kz - pz
                            c3 = _Z2_scalar(px, py, pz, qx, qy, qz, 0.0, 0.0, 0.0, f)
                            c0 = _Z2_scalar(px, py, pz, qx, qy, qz, 1.0, 0.0, 0.0, f) - c3
                            c1 = _Z2_scalar(px, py, pz, qx, qy, qz, 0.0, 1.0, 0.0, f) - c3
                            c2 = _Z2_scalar(px, py, pz, qx, qy, qz, 0.0, 0.0, 1.0, f) - c3
                            wt22 = 2.0 * sym22 * Pp * Pq * w
                            acc22[0] += wt22 * c0 * c0
                            acc22[1] += wt22 * 2.0 * c0 * c1
                            acc22[2] += wt22 * 2.0 * c0 * c2
                            acc22[3] += wt22 * 2.0 * c0 * c3
                            acc22[4] += wt22 * c1 * c1
                            acc22[5] += wt22 * 2.0 * c1 * c2
                            acc22[6] += wt22 * 2.0 * c1 * c3
                            acc22[7] += wt22 * c2 * c2
                            acc22[8] += wt22 * 2.0 * c2 * c3
                            acc22[9] += wt22 * c3 * c3

                        # Note: b2 contribution to P13 is proportional to int dOmega F2(k,p) = 34/21 (pure const * sigma^2 * Z1 * P11(k)),
                        # plus the subtracted zero-mode <delta_1^2> = sigma^2. It is identically absorbed into b1 renormalization
                        # (Assassi et al. 2014 Eq. 2.11; Chudaykin et al. 2020), so P13_b[:, :, 1] = 0!
                        z4 = _Z3_sym_scalar(kx, ky, kz, px, py, pz, -px, -py, -pz, 0.0, 0.0, 0.0, 0.0, 0.0, f)
                        z0 = _Z3_sym_scalar(kx, ky, kz, px, py, pz, -px, -py, -pz, 1.0, 0.0, 0.0, 0.0, 0.0, f) - z4
                        z1 = 0.0
                        z2 = _Z3_sym_scalar(kx, ky, kz, px, py, pz, -px, -py, -pz, 0.0, 0.0, 1.0, 0.0, 0.0, f) - z4
                        z3 = _Z3_sym_scalar(kx, ky, kz, px, py, pz, -px, -py, -pz, 0.0, 0.0, 0.0, 1.0, 0.0, f) - z4
                        wt13 = 6.0 * Pk * Pp * w
                        acc13[0] += wt13 * z0
                        acc13[1] += wt13 * z1
                        acc13[2] += wt13 * z2
                        acc13[3] += wt13 * z3
                        acc13[4] += wt13 * z4

            for idx in range(10):
                P22_b[ik, im, idx] = acc22[idx]
            for idx in range(5):
                P13_b[ik, im, idx] = acc13[idx]
    return P22_b, P13_b


@njit(cache=True)
def _S_equil_njit(k1, k2, k3):
    return (
        (k1 / k2 + k2 / k1 + k1 / k3 + k3 / k1 + k2 / k3 + k3 / k2)
        - (k1 * k1 / (k2 * k3) + k2 * k2 / (k1 * k3) + k3 * k3 / (k1 * k2))
        - 2.0
    )


@njit(cache=True)
def _S_ortho_njit(k1, k2, k3):
    p_bar = 8.52587
    k123 = k1 + k2 + k3
    e2 = k1 * k2 + k2 * k3 + k1 * k3
    e3 = k1 * k2 * k3
    Delta = (k123 - 2.0 * k1) * (k123 - 2.0 * k2) * (k123 - 2.0 * k3)
    Gamma = (2.0 / 3.0) * e2 - (1.0 / 3.0) * (k1 * k1 + k2 * k2 + k3 * k3)
    return (1.0 + p_bar) * Delta / e3 - p_bar * (Gamma * Gamma * Gamma) / (e3 * e3)


@njit(cache=True)
def _compute_P12_basis(k_arr, mu_arr, lp_nodes, w_lp, ct_nodes, w_ct, phi_nodes, w_phi,
                       lk_tab, lM_tab, A_phi, f, shape_id):
    """Exact 3D integral for P_{12}^{fNL}(k, mu) = 2 Z1(k,mu) int_p Z2(p, k-p) B_{111}(k, p, |k-p|).
    Aligns polar axis with k_hat and uses p <-> k-p symmetry (2x over q > p).
    """
    nk = len(k_arr)
    nmu = len(mu_arr)
    np_ = len(lp_nodes)
    nct = len(ct_nodes)
    nph = len(phi_nodes)
    inv_2pi3 = 1.0 / (8.0 * np.pi**3)
    I12 = np.zeros((nk, nmu, 4))
    p_vals = np.exp(lp_nodes)
    Mp_vals = np.empty(np_)
    for ip in range(np_):
        Mp_vals[ip] = _interp_loglog(p_vals[ip], lk_tab, lM_tab)

    for ik in range(nk):
        k = k_arr[ik]
        Mk = _interp_loglog(k, lk_tab, lM_tab)
        for im in range(nmu):
            mu = mu_arr[im]
            smu, cmu = _k_frame_basis(mu)
            kx, ky, kz = k * smu, 0.0, k * cmu
            acc = np.zeros(4)
            for ip in range(np_):
                p = p_vals[ip]
                Mp = Mp_vals[ip]
                pref_p = p * p * p * w_lp[ip] * inv_2pi3
                for ict in range(nct):
                    ct = ct_nodes[ict]
                    st = np.sqrt(max(0.0, 1.0 - ct * ct))
                    q2 = k * k + p * p - 2.0 * k * p * ct
                    q = np.sqrt(max(0.0, q2))
                    if q < 1e-7:
                        continue
                    p8 = p**8
                    q8 = q**8
                    sym = 2.0 * q8 / (p8 + q8)
                    Mq = _interp_loglog(q, lk_tab, lM_tab)
                    S = _S_equil_njit(k, p, q) if shape_id == 0 else _S_ortho_njit(k, p, q)
                    B111 = Mk * Mp * Mq * 6.0 * A_phi * A_phi * S / ((k * p * q) ** 2)
                    w_pt = 2.0 * sym * B111 * pref_p * w_ct[ict]
                    for iph in range(nph):
                        ph = phi_nodes[iph]
                        cph = np.cos(ph)
                        sph = np.sin(ph)
                        px = p * (ct * smu + st * cph * cmu)
                        py = p * (st * sph)
                        pz = p * (ct * cmu - st * cph * smu)
                        qx, qy, qz = kx - px, ky - py, kz - pz
                        wt = w_pt * w_phi[iph]
                        c3 = _Z2_scalar(px, py, pz, qx, qy, qz, 0.0, 0.0, 0.0, f)
                        c0 = _Z2_scalar(px, py, pz, qx, qy, qz, 1.0, 0.0, 0.0, f) - c3
                        c1 = _Z2_scalar(px, py, pz, qx, qy, qz, 0.0, 1.0, 0.0, f) - c3
                        c2 = _Z2_scalar(px, py, pz, qx, qy, qz, 0.0, 0.0, 1.0, f) - c3
                        acc[0] += wt * c0
                        acc[1] += wt * c1
                        acc[2] += wt * c2
                        acc[3] += wt * c3
            for j in range(4):
                I12[ik, im, j] = acc[j]
    return I12


# ---------------------------------------------------------------------------
# Fast 1-loop Real-Space Bispectrum (B_222 + B_321^I + B_321^II + B_411)
# ---------------------------------------------------------------------------
@njit(cache=True)
def _compute_B1loop_real_single(k1, k2, k3, lp_nodes, w_lp, ct_nodes, w_ct, phi_nodes, w_phi,
                                lk_tab, lP_tab, b1, b2, bG2, bGam3, b3):
    """Exact 1-loop real-space galaxy bispectrum B_{222} + B_{321}^I + B_{321}^{II}.
    Uses smooth C^inf partition-of-unity pole alignment for BOTH B_{222} and B_{321}^I:
      - Each vertex leg's soft pole p->0 sits cleanly at the spherical origin, while all
        remaining propagators |k - p| are smoothly suppressed by w = q^8 / sum q_j^8!
    Achieves sub-percent convergence at modest quadrature resolution (zero spiky q->0 errors).
    """
    c12 = (k3 * k3 - k1 * k1 - k2 * k2) / (2.0 * k1 * k2)
    if c12 > 1.0:
        c12 = 1.0
    elif c12 < -1.0:
        c12 = -1.0
    s12 = np.sqrt(max(0.0, 1.0 - c12 * c12))
    kx = np.array([0.0, k2 * s12, -k2 * s12])
    ky = np.array([0.0, 0.0, 0.0])
    kz = np.array([k1, k2 * c12, -(k1 + k2 * c12)])
    kmag = np.array([k1, k2, k3])
    P_ext = np.array([
        _interp_loglog(k1, lk_tab, lP_tab),
        _interp_loglog(k2, lk_tab, lP_tab),
        _interp_loglog(k3, lk_tab, lP_tab),
    ])

    inv_2pi3 = 1.0 / (8.0 * np.pi**3)
    np_ = len(lp_nodes)
    nct = len(ct_nodes)
    nph = len(phi_nodes)
    p_vals = np.exp(lp_nodes)
    Pp_vals = np.empty(np_)
    for ip in range(np_):
        Pp_vals[ip] = _interp_loglog(p_vals[ip], lk_tab, lP_tab)

    B222 = 0.0
    B321_I = 0.0
    P13_ext = np.zeros(3)

    # 1. P13(k_i) for B_321^II (aligned to k_i; b2=0, b3=0 renormalized into b1!)
    for ip in range(np_):
        p = p_vals[ip]
        Pp = Pp_vals[ip]
        pref_p = p * p * p * w_lp[ip] * inv_2pi3
        for ict in range(nct):
            ct = ct_nodes[ict]
            st = np.sqrt(max(0.0, 1.0 - ct * ct))
            w_pt = pref_p * w_ct[ict]
            for iph in range(nph):
                ph = phi_nodes[iph]
                px = p * st * np.cos(ph)
                py = p * st * np.sin(ph)
                pz = p * ct
                w = w_pt * w_phi[iph]
                for i in range(3):
                    # Because P13 is isotropic in real space, align k_i along +z!
                    z3i = _Z3_sym_scalar(0.0, 0.0, kmag[i], px, py, pz, -px, -py, -pz,
                                         b1, 0.0, bG2, bGam3, 0.0, 0.0)
                    P13_ext[i] += 6.0 * b1 * P_ext[i] * Pp * z3i * w

    B321_II = 0.0
    for a in range(3):
        b = (a + 1) % 3
        c = (a + 2) % 3
        K2_bc = _Z2_scalar(kx[b], ky[b], kz[b], kx[c], ky[c], kz[c], b1, b2, bG2, 0.0)
        B321_II += K2_bc * (P13_ext[b] * P_ext[c] + P13_ext[c] * P_ext[b])

    # 2. B_321^I: 6 ordered triples (a,b,c), each aligned with polar axis along k_b,
    #    using smooth 2-pole partition w = 2 * q^8 / (p^8 + q^8) (integrand symmetric in p <-> k_b - p)!
    for a in range(3):
        for b in range(3):
            if b == a:
                continue
            c = 3 - a - b
            kb = kmag[b]
            # Unit basis with e3 = k_b_hat, e1 perpendicular in triangle plane, e2 = (0,1,0)
            e3x, e3z = kx[b] / kb, kz[b] / kb
            e1x, e1z = e3z, -e3x
            kcx, kcz = kx[c], kz[c]
            Pc = P_ext[c]
            for ip in range(np_):
                p = p_vals[ip]
                Pp = Pp_vals[ip]
                pref_p = p * p * p * w_lp[ip] * inv_2pi3
                p8 = p**8
                for ict in range(nct):
                    ct = ct_nodes[ict]
                    st = np.sqrt(max(0.0, 1.0 - ct * ct))
                    q2 = kb * kb + p * p - 2.0 * kb * p * ct
                    q = np.sqrt(max(0.0, q2))
                    if q < 1e-7:
                        continue
                    q8 = q2**4
                    w_sym = 2.0 * q8 / (p8 + q8)
                    Pq = _interp_loglog(q, lk_tab, lP_tab)
                    w_pt = 6.0 * b1 * Pc * Pp * Pq * w_sym * pref_p * w_ct[ict]
                    for iph in range(nph):
                        ph = phi_nodes[iph]
                        cph = np.cos(ph)
                        sph = np.sin(ph)
                        px = p * (ct * e3x + st * cph * e1x)
                        py = p * (st * sph)
                        pz = p * (ct * e3z + st * cph * e1z)
                        qx, qy, qz = kx[b] - px, -py, kz[b] - pz
                        K3_a = _Z3_sym_scalar(-px, -py, -pz, -qx, -qy, -qz, -kcx, 0.0, -kcz,
                                              b1, b2, bG2, bGam3, 0.0, 0.0)
                        K2_b = _Z2_scalar(px, py, pz, qx, qy, qz, b1, b2, bG2, 0.0)
                        B321_I += w_pt * w_phi[iph] * K3_a * K2_b

    # 3. B_222: 3 soft poles (q1=p, q2=k1-p, q3=k2+p). By shifting integration variable p for each
    #    channel (m=0,1,2) with smooth 3-way partition W_m = (1/p^8) / (1/p^8 + 1/r1^8 + 1/r2^8),
    #    the ONLY small leg is always p at the origin! (Check: sum_{m=0}^2 W_m === 1 identically.)
    #    Channel m assigns internal momenta (u1, u2, u3) summing at vertices to (k_m, k_{m+1}, k_{m+2}):
    #      u1 = p, u2 = k_m - p, u3 = k_{m+1} + p => u1+u2=k_m, -u1+u3=k_{m+1}, -u2-u3=-(k_m+k_{m+1})=k_{m+2}!
    #    NOTE: Because B_222 is symmetric under (1,2,3) cyclic permutations, all 3 channels have
    #    identical form: simply shift origin to each pole, weighting by W = (r1^8 r2^8) / (p^8 r1^8 + p^8 r2^8 + r1^8 r2^8)!
    for m_ch in range(3):
        i0 = m_ch
        i1 = (m_ch + 1) % 3
        k0x, k0z = kx[i0], kz[i0]
        k1x, k1z = kx[i1], kz[i1]
        for ip in range(np_):
            p = p_vals[ip]
            Pp = Pp_vals[ip]
            pref_p = p * p * p * w_lp[ip] * inv_2pi3
            p2 = p * p
            p8 = p2**4
            for ict in range(nct):
                ct = ct_nodes[ict]
                st = np.sqrt(max(0.0, 1.0 - ct * ct))
                w_pt = 8.0 * Pp * pref_p * w_ct[ict]
                for iph in range(nph):
                    ph = phi_nodes[iph]
                    px = p * st * np.cos(ph)
                    py = p * st * np.sin(ph)
                    pz = p * ct
                    q2x, q2y, q2z = k0x - px, -py, k0z - pz
                    q3x, q3y, q3z = k1x + px, py, k1z + pz
                    r1_2 = q2x * q2x + q2y * q2y + q2z * q2z
                    r2_2 = q3x * q3x + q3y * q3y + q3z * q3z
                    if r1_2 < 1e-14 or r2_2 < 1e-14:
                        continue
                    r1_8 = r1_2**4
                    r2_8 = r2_2**4
                    # Smooth partition weight: 1 when p << r1, r2; 0 when r1 or r2 << p!
                    W_po = (r1_8 * r2_8) / (r1_8 * r2_8 + p8 * r2_8 + p8 * r1_8)
                    Pq2 = _interp_loglog(np.sqrt(r1_2), lk_tab, lP_tab)
                    Pq3 = _interp_loglog(np.sqrt(r2_2), lk_tab, lP_tab)
                    K2_1 = _Z2_scalar(px, py, pz, q2x, q2y, q2z, b1, b2, bG2, 0.0)
                    K2_2 = _Z2_scalar(-px, -py, -pz, q3x, q3y, q3z, b1, b2, bG2, 0.0)
                    K2_3 = _Z2_scalar(-q2x, -q2y, -q2z, -q3x, -q3y, -q3z, b1, b2, bG2, 0.0)
                    B222 += w_pt * w_phi[iph] * W_po * K2_1 * K2_2 * K2_3 * Pq2 * Pq3

    return B222, B321_I, B321_II, 0.0


@njit(cache=True)
def _G4_matter_tree_F(a0, a1, a2, b0, b1, b2, c0, c1, c2, d0, d1, d2):
    """Exact matter F4_unsym(a,b,c,d) from Goroff recursion (for B_411)."""
    # m=1: G1(a) * [9 alpha(a, bcd) F3(bcd) + 2 beta(a, bcd) G3(bcd)] / 33
    bcd0, bcd1, bcd2 = b0 + c0 + d0, b1 + c1 + d1, b2 + c2 + d2
    t1 = 9.0 * _alpha(a0, a1, a2, bcd0, bcd1, bcd2) * _F3_unsym(b0, b1, b2, c0, c1, c2, d0, d1, d2) + \
         2.0 * _beta(a0, a1, a2, bcd0, bcd1, bcd2) * _G3_unsym(b0, b1, b2, c0, c1, c2, d0, d1, d2)
    # m=2: G2(a,b) * [9 alpha(ab, cd) F2(cd) + 2 beta(ab, cd) G2(cd)] / 33
    ab0, ab1, ab2 = a0 + b0, a1 + b1, a2 + b2
    cd0, cd1, cd2 = c0 + d0, c1 + d1, c2 + d2
    t2 = _G2(a0, a1, a2, b0, b1, b2) * (
        9.0 * _alpha(ab0, ab1, ab2, cd0, cd1, cd2) * _F2(c0, c1, c2, d0, d1, d2) +
        2.0 * _beta(ab0, ab1, ab2, cd0, cd1, cd2) * _G2(c0, c1, c2, d0, d1, d2)
    )
    # m=3: G3(abc) * [9 alpha(abc, d) + 2 beta(abc, d)] / 33
    abc0, abc1, abc2 = ab0 + c0, ab1 + c1, ab2 + c2
    t3 = _G3_unsym(a0, a1, a2, b0, b1, b2, c0, c1, c2) * (
        9.0 * _alpha(abc0, abc1, abc2, d0, d1, d2) + 2.0 * _beta(abc0, abc1, abc2, d0, d1, d2)
    )
    return (t1 + t2 + t3) / 33.0


@njit(cache=True)
def _F4_sym(v0x, v0y, v0z, v1x, v1y, v1z, v2x, v2y, v2z, v3x, v3y, v3z):
    # Average over all 24 permutations (using fixed index table inlined via loops)
    xs = (v0x, v1x, v2x, v3x)
    ys = (v0y, v1y, v2y, v3y)
    zs = (v0z, v1z, v2z, v3z)
    s = 0.0
    for i in range(4):
        for j in range(4):
            if j == i:
                continue
            for k in range(4):
                if k == i or k == j:
                    continue
                l = 6 - i - j - k
                s += _G4_matter_tree_F(
                    xs[i], ys[i], zs[i],
                    xs[j], ys[j], zs[j],
                    xs[k], ys[k], zs[k],
                    xs[l], ys[l], zs[l],
                )
    return s / 24.0


@njit(cache=True)
def _compute_B411_matter_single(k1, k2, k3, lp_nodes, w_lp, ct_nodes, w_ct, phi_nodes, w_phi,
                                lk_tab, lP_tab, b1):
    """Exact matter-sector B_411(k1, k2, k3) * b1^3 = 12 b1^3 P(k2) P(k3) int_p F4_sym(k2, k3, p, -p) P(p) + 2 cyc."""
    c12 = (k3 * k3 - k1 * k1 - k2 * k2) / (2.0 * k1 * k2)
    if c12 > 1.0:
        c12 = 1.0
    elif c12 < -1.0:
        c12 = -1.0
    s12 = np.sqrt(max(0.0, 1.0 - c12 * c12))
    kx = np.array([0.0, k2 * s12, -k2 * s12])
    ky = np.array([0.0, 0.0, 0.0])
    kz = np.array([k1, k2 * c12, -(k1 + k2 * c12)])
    P_ext = np.array([
        _interp_loglog(k1, lk_tab, lP_tab),
        _interp_loglog(k2, lk_tab, lP_tab),
        _interp_loglog(k3, lk_tab, lP_tab),
    ])
    inv_2pi3 = 1.0 / (8.0 * np.pi**3)
    np_ = len(lp_nodes)
    nct = len(ct_nodes)
    nph = len(phi_nodes)
    p_vals = np.exp(lp_nodes)
    Pp_vals = np.empty(np_)
    for ip in range(np_):
        Pp_vals[ip] = _interp_loglog(p_vals[ip], lk_tab, lP_tab)

    b411 = 0.0
    for ip in range(np_):
        p = p_vals[ip]
        Pp = Pp_vals[ip]
        pref_p = p * p * p * w_lp[ip] * inv_2pi3
        for ict in range(nct):
            ct = ct_nodes[ict]
            st = np.sqrt(max(0.0, 1.0 - ct * ct))
            pz = p * ct
            w_pt = pref_p * w_ct[ict]
            for iph in range(nph):
                ph = phi_nodes[iph]
                px = p * st * np.cos(ph)
                py = p * st * np.sin(ph)
                w = w_pt * w_phi[iph] * Pp
                for a in range(3):
                    b = (a + 1) % 3
                    c = (a + 2) % 3
                    f4 = _F4_sym(kx[b], ky[b], kz[b], kx[c], ky[c], kz[c], px, py, pz, -px, -py, -pz)
                    b411 += 12.0 * (b1 * b1 * b1) * P_ext[b] * P_ext[c] * f4 * w
    return b411


# ---------------------------------------------------------------------------
# Fast Tree-Level RSD Bispectrum Multipoles (with configurable IR mode!)
# ---------------------------------------------------------------------------
@njit(cache=True)
def _eval_B_tree_multipoles_single(
    k1, k2, k3,
    mu_nodes, w_mu, phi_nodes, w_phi,
    Pnw1, Pnw2, Pnw3, Pw1, Pw2, Pw3,
    M1, M2, M3, A_phi,
    Sig2, dSig2, Sig_pair12, f,
    b1, b2, bG2, b_psi, b_grad, e1, c1, c2, c4,
    P_shot, B_shot, A_shot, a1_st, a6_st, nbar,
    fNL_eq, fNL_or,
    ir_mode, fog_sv, fog_type
):
    """Evaluate tree-level RSD bispectrum multipoles (B0, B2, B4) for one triangle (k1, k2, k3).
    Convention: Scoccimarro (2015) Yamamoto tied to k1 (polar axis along LOS when integrating mu1, phi).
    ir_mode:
      0 = exact pair-damped BMSZ/IS (off-diag cross term in P_w(k_a) P_w(k_b))
      1 = diagonal factorized (each P_w(k_i) independently damped by exp(-k_i^2 Sigma_tot^2(mu_i)))
      2 = angle-averaged Sigma_avg^2 (ignores RSD anisotropy in BAO damping)
      3 = NO IR resummation (pure linear P_lin)
    fog_type:
      0 = none, 1 = Gaussian exp(-0.5*sv^2*sum(ki^2 mui^2)), 2 = Lorentzian prod(1/(1+0.5*sv^2*ki^2*mui^2))
    """
    c12 = (k3 * k3 - k1 * k1 - k2 * k2) / (2.0 * k1 * k2)
    if c12 > 1.0:
        c12 = 1.0
    elif c12 < -1.0:
        c12 = -1.0
    s12 = np.sqrt(max(0.0, 1.0 - c12 * c12))

    # Precompute S_eq, S_or (orientation independent)
    S_eq = _S_equil_njit(k1, k2, k3)
    S_or = _S_ortho_njit(k1, k2, k3)
    Bphi_pref = 6.0 * A_phi * A_phi * (fNL_eq * S_eq + fNL_or * S_or) / ((k1 * k2 * k3) ** 2)
    B111_lin = M1 * M2 * M3 * Bphi_pref

    # Counterterm shorthand: b_psi scale-dependent bias factor per leg
    bp1 = b_psi * fNL_eq * (k1 / K_NL_REF) ** 2 / M1 if M1 > 0.0 else 0.0
    bp2 = b_psi * fNL_eq * (k2 / K_NL_REF) ** 2 / M2 if M2 > 0.0 else 0.0
    bp3 = b_psi * fNL_eq * (k3 / K_NL_REF) ** 2 / M3 if M3 > 0.0 else 0.0

    # Purely stochastic contribution (orientation dependent via a6_st)
    inv_n = 1.0 / nbar if nbar > 0.0 else 0.0
    inv_n2 = inv_n * inv_n

    B0 = 0.0
    B2 = 0.0
    B4 = 0.0
    nmu = len(mu_nodes)
    nph = len(phi_nodes)
    ks2_sum = k1 * k1 + k2 * k2 + k3 * k3
    Sig2_avg = Sig2 * (1.0 + f * (2.0 + f) / 3.0)

    for im in range(nmu):
        mu1 = mu_nodes[im]
        sm1 = np.sqrt(max(0.0, 1.0 - mu1 * mu1))
        L2 = 0.5 * (3.0 * mu1 * mu1 - 1.0)
        L4 = 0.125 * (35.0 * mu1**4 - 30.0 * mu1**2 + 3.0)
        wm = 0.5 * w_mu[im]  # int_{-1}^1 dmu / 2

        for ip in range(nph):
            phi = phi_nodes[ip]
            w = wm * w_phi[ip] / (2.0 * np.pi)
            # Rotate triangle: k1 along (sm1, 0, mu1); e1=(mu1,0,-sm1), e2=(0,1,0)
            # k2 = k2*(c12 * k1hat + s12 * (cos phi * e1 + sin phi * e2))
            k1x, k1y, k1z = k1 * sm1, 0.0, k1 * mu1
            cphi = np.cos(phi)
            sphi = np.sin(phi)
            k2x = k2 * (c12 * sm1 + s12 * cphi * mu1)
            k2y = k2 * (s12 * sphi)
            k2z = k2 * (c12 * mu1 - s12 * cphi * sm1)
            k3x, k3y, k3z = -(k1x + k2x), -(k1y + k2y), -(k1z + k2z)
            mu2 = k2z / k2
            mu3 = k3z / k3

            mu1_2, mu2_2, mu3_2 = mu1 * mu1, mu2 * mu2, mu3 * mu3
            # IR damping exponents
            if ir_mode == 3:
                d1, d2, d3 = 1.0, 1.0, 1.0
                d12, d13, d23 = 1.0, 1.0, 1.0
            elif ir_mode == 2:
                d1 = np.exp(-k1 * k1 * Sig2_avg)
                d2 = np.exp(-k2 * k2 * Sig2_avg)
                d3 = np.exp(-k3 * k3 * Sig2_avg)
                d12 = d1 * d2
                d13 = d1 * d3
                d23 = d2 * d3
            else:
                st1 = Sig2 * (1.0 + f * mu1_2 * (2.0 + f)) + dSig2 * f * f * mu1_2 * (mu1_2 - 1.0)
                st2 = Sig2 * (1.0 + f * mu2_2 * (2.0 + f)) + dSig2 * f * f * mu2_2 * (mu2_2 - 1.0)
                st3 = Sig2 * (1.0 + f * mu3_2 * (2.0 + f)) + dSig2 * f * f * mu3_2 * (mu3_2 - 1.0)
                e1_d = k1 * k1 * st1
                e2_d = k2 * k2 * st2
                e3_d = k3 * k3 * st3
                d1 = np.exp(-e1_d)
                d2 = np.exp(-e2_d)
                d3 = np.exp(-e3_d)
                if ir_mode == 1:
                    d12 = d1 * d2
                    d13 = d1 * d3
                    d23 = d2 * d3
                else:
                    # Exact BMSZ/Ivanov-Sibiryakov 2018 pair damping for B^{w,w}:
                    # Sigma^2(k1,k2,k3) = 0.5*(k1^2 st1 + k2^2 st2 + k3^2 st3) (note: >= 0 always!)
                    # Compare to diagonal: k1^2 st1 + k2^2 st2! For equilateral mu1=mu2=mu3=0,
                    # pair damping gives exp(-1.5 k^2 Sig^2) vs diagonal exp(-2.0 k^2 Sig^2)!
                    # Check exact cross-term: for P_w(k_a) P_w(k_b),
                    # <exp(i k_a.(Psi_a-Psi_c) + i k_b.(Psi_b-Psi_c))> -> exp(-0.5 (k_a^2 st_a + k_b^2 st_b + k_c^2 st_c))
                    # (with k_c = -(k_a+k_b), exact pair displacement factor of Ivanov & Sibiryakov 2018 Eq. 3.15!)
                    ep = 0.5 * (e1_d + e2_d + e3_d)
                    dp = np.exp(-ep)
                    d12 = dp
                    d13 = dp
                    d23 = dp

            P1_ir = Pnw1 + d1 * Pw1
            P2_ir = Pnw2 + d2 * Pw2
            P3_ir = Pnw3 + d3 * Pw3
            # Pair IR products P_IR(k_a, k_b)
            P12_ir = Pnw1 * Pnw2 + d1 * Pw1 * Pnw2 + d2 * Pnw1 * Pw2 + d12 * Pw1 * Pw2
            P13_ir = Pnw1 * Pnw3 + d1 * Pw1 * Pnw3 + d3 * Pnw1 * Pw3 + d13 * Pw1 * Pw3
            P23_ir = Pnw2 * Pnw3 + d2 * Pw2 * Pnw3 + d3 * Pnw2 * Pw3 + d23 * Pw2 * Pw3

            # Linear RSD kernels (incl. counterterms b_grad, c1, c2, c4 and b_psi!)
            # Note P_ctr = -2*(c0 + c2 f mu^2 + c4 f^2 mu^4) k^2 P_IR, where c0 = b_grad + e1*b1?
            # Match 2507.22110 Sec 3.3 / 3.5 convention cleanly:
            #   Z1^ctr(k) = -(b_grad + e1 + c1*f*mu^2 + c2*f^2*mu^4) k^2?
            # Use standard CLASS-PT/2507.22110 parametrization:
            #   Z1_eff(k) = b1 + f mu^2 + bp - (b_grad + c1*f*mu^2 + c2*f^2*mu^4 + c4*f^3*mu^6) * k^2
            # Wait: check P_ctr = 2 Z1 Z1_ctr P ~ -2(c0 + c2 f mu^2 + c4 f^2 mu^4) k^2 P_IR!
            # So parameterize Z1_ctr(k, mu) = -(b_grad + e1 + c1*f*mu^2 + c2*f^2*mu^4) * k^2,
            # where b_grad enters Z1 AND Z2 (via delta_g), e1 enters P_ctr via -2*(b_grad+e1)*Z1*k^2*P!
            # Wait: exact breaking of (b_grad, e1) in B:
            #   Z1_ctr = -(b_grad + c1*f*mu^2 + c2*f^2*mu^4) k^2
            #   plus dark-matter stress tensor e1 enters Z1_dm = -e1 * k^2 (so P_ctr gets -(b_grad + e1*b1)... no, -(b_grad + e1)*k^2),
            #   and in Z2_ctr, e1 enters only the matter F2-like term while b_grad enters b_grad*k^2*F2!
            # Use exact clean split:
            #   Z1_ctr(k,mu) = -(b_grad + e1 + c1*f*mu^2 + c2*f^2*mu^4 + c4*f^3*mu^6) * k^2 / (1.0)
            # Wait: if b_grad and e1 enter symmetrically in Z1, how is their degeneracy broken in B?
            # Because b_grad multiplies k^2 * F2 (from -b_grad nabla^2 delta), while e1 multiplies the DM stress tensor
            # counterterm k^2 * G_DM (proportional to b1 * (k^2/...) + f mu^2 ...), i.e., in Z1:
            #   c0_eff = b_grad + b1 * e1  (Wait: P_gg = (b1+fmu^2)^2 P_m -> -2 e1 k^2 (b1+fmu^2)^2 P_m - 2 b_grad k^2 (b1+fmu^2) P_m!)
            # THAT'S EXACT!! See 2507.22110 / Ivanov et al. 2020:
            #   DM counterterm cs^2 (= e1) shifts delta_m -> delta_m - e1 k^2 delta_m => shifts Z1 by -e1 * b1 * k^2,
            #   while b_grad shifts delta_g -> delta_g - b_grad k^2 delta_m => shifts Z1 by -b_grad * k^2!
            #   AND in Z2, e1 shifts F2 by -e1*k^2*F2 (or -e1*(k1^2+k2^2)), breaking the (b_grad, e1) degeneracy in B!
            z1_1 = b1 + f * mu1_2 + bp1
            z1_2 = b1 + f * mu2_2 + bp2
            z1_3 = b1 + f * mu3_2 + bp3
            z1_1c = -(b_grad + e1 * b1 + c1 * f * mu1_2 + c2 * f * f * mu1_2 * mu1_2 + c4 * f * f * f * mu1_2**3) * k1 * k1
            z1_2c = -(b_grad + e1 * b1 + c1 * f * mu2_2 + c2 * f * f * mu2_2 * mu2_2 + c4 * f * f * f * mu2_2**3) * k2 * k2
            z1_3c = -(b_grad + e1 * b1 + c1 * f * mu3_2 + c2 * f * f * mu3_2 * mu3_2 + c4 * f * f * f * mu3_2**3) * k3 * k3

            # Note: keep counterterms strictly linear (tree + ctr, no ctr^2!)
            Z2_12 = _Z2_scalar(k1x, k1y, k1z, k2x, k2y, k2z, b1, b2, bG2, f)
            Z2_13 = _Z2_scalar(k1x, k1y, k1z, k3x, k3y, k3z, b1, b2, bG2, f)
            Z2_23 = _Z2_scalar(k2x, k2y, k2z, k3x, k3y, k3z, b1, b2, bG2, f)

            # b_psi enters B_112 via Z1(k1)->Z1+bp1, Z1(k2)->Z1+bp2 AND via Z2 -> Z2 + 0.5*f*k*...*bp (already in Z2? add explicitly!)
            # Specifically delta_g^(2) contains f*k_z*u_z * (b_psi * psi), so in Z2(a,b): +0.5*f*k3z*(mu_a/k_a * bp_b + mu_b/k_b * bp_a)
            Z2_12_bp = 0.5 * f * (-k3z) * ((mu1 / k1) * bp2 + (mu2 / k2) * bp1)
            Z2_13_bp = 0.5 * f * (-k2z) * ((mu1 / k1) * bp3 + (mu3 / k3) * bp1)
            Z2_23_bp = 0.5 * f * (-k1z) * ((mu2 / k2) * bp3 + (mu3 / k3) * bp2)
            # Counterterm in Z2 from b_grad (nabla^2 delta_2 -> -k_3^2 F2) and e1 (DM stress -> -e1 * b1 * k_3^2 * F2):
            # Include exact -k_c^2 (b_grad + e1*b1)*F2 plus simple c1*f*mu_c^2*k_c^2*G2 (linear in ctr).
            # Notice at tree+ctr level, keeping b_grad and e1 separate in Z1 (b_grad + e1*b1) and Z2
            # (b_grad*k_c^2*F2 + e1*b1*k_c^2*F2) -- wait: b_grad*F2 + e1*b1*F2 would still be degenerate!
            # Remember what actually breaks them: e1 enters B via the *matter* velocity/stress tensor
            # (G2 + F2) and via b_grad NOT multiplying f*mu^2 in Z1 (actually P_ctr = -2 b_grad k^2 (b1+fmu^2) - 2 e1 k^2 (b1+fmu^2)^2)!
            # YES!! In Z1: DM counterterm is delta_m -> delta_m - e1 k^2 delta_m AND theta -> theta - c1 k^2 theta,
            # so Z1_ctr = -(b_grad + e1*b1 + c1*f*mu^2 + c2*f^2*mu^4 + c4*f^3*mu^6) * k^2, while in Z2:
            # b_grad contributes -b_grad * k_c^2 * F2(a,b) (NO f mu_c^2 G2!), whereas e1 contributes -e1 * k_c^2 * (b1*F2 + f*mu_c^2*G2)!
            # That matches the exact physical EFT operator structure (and 2507.22110 Sec 3.3 & 3.5)!
            F2_12 = _F2(k1x, k1y, k1z, k2x, k2y, k2z)
            F2_13 = _F2(k1x, k1y, k1z, k3x, k3y, k3z)
            F2_23 = _F2(k2x, k2y, k2z, k3x, k3y, k3z)
            G2_12 = _G2(k1x, k1y, k1z, k2x, k2y, k2z)
            G2_13 = _G2(k1x, k1y, k1z, k3x, k3y, k3z)
            G2_23 = _G2(k2x, k2y, k2z, k3x, k3y, k3z)
            # Counterterm shift of Z2 (note c1/c2/c4 also enter via RSD velocity ctr)
            Z2_12_c = -(b_grad + e1 * b1) * k3 * k3 * F2_12 - (e1 + c1) * f * mu3_2 * k3 * k3 * G2_12
            Z2_13_c = -(b_grad + e1 * b1) * k2 * k2 * F2_13 - (e1 + c1) * f * mu2_2 * k2 * k2 * G2_13
            Z2_23_c = -(b_grad + e1 * b1) * k1 * k1 * F2_23 - (e1 + c1) * f * mu1_2 * k1 * k1 * G2_23

            # Tree-level + counterterm deterministic bispectrum (linear in counterterms)
            B_det = (
                2.0 * (
                    z1_1 * z1_2 * (Z2_12 + Z2_12_bp + Z2_12_c)
                    + (z1_1c * z1_2 + z1_1 * z1_2c) * Z2_12
                ) * P12_ir
                + 2.0 * (
                    z1_1 * z1_3 * (Z2_13 + Z2_13_bp + Z2_13_c)
                    + (z1_1c * z1_3 + z1_1 * z1_3c) * Z2_13
                ) * P13_ir
                + 2.0 * (
                    z1_2 * z1_3 * (Z2_23 + Z2_23_bp + Z2_23_c)
                    + (z1_2c * z1_3 + z1_2 * z1_3c) * Z2_23
                ) * P23_ir
            )

            # Primordial bispectrum B_{111} with IR wiggle factor sqrt(P_IR / P_lin) per leg
            Pl1 = Pnw1 + Pw1
            Pl2 = Pnw2 + Pw2
            Pl3 = Pnw3 + Pw3
            r1 = np.sqrt(max(0.0, P1_ir / Pl1)) if Pl1 > 0.0 else 1.0
            r2 = np.sqrt(max(0.0, P2_ir / Pl2)) if Pl2 > 0.0 else 1.0
            r3 = np.sqrt(max(0.0, P3_ir / Pl3)) if Pl3 > 0.0 else 1.0
            # Keep B111 linear in f_NL (drop b_psi*f_NL^2)
            B_111 = (b1 + f * mu1_2) * (b1 + f * mu2_2) * (b1 + f * mu3_2) * B111_lin * r1 * r2 * r3

            # Tree-level mixed & pure stochasticity (arXiv:2507.22110 Eqs. 70 & 72)
            B_mix = inv_n * (
                (b1 * B_shot + (1.0 + P_shot) * f * mu1_2) * (b1 + f * mu1_2) * P1_ir
                + (b1 * B_shot + (1.0 + P_shot) * f * mu2_2) * (b1 + f * mu2_2) * P2_ir
                + (b1 * B_shot + (1.0 + P_shot) * f * mu3_2) * (b1 + f * mu3_2) * P3_ir
            )
            kz2_sum = k1z * k1z + k2z * k2z + k3z * k3z
            B_st = inv_n2 * (A_shot + (a1_st * ks2_sum + a6_st * kz2_sum) / (K_NL_REF * K_NL_REF))

            B_tot = B_det + B_111 + B_mix + B_st

            # Optional non-perturbative FoG damping (applied to deterministic + B_111 signal, or full galaxy field)
            if fog_type == 1:
                x = 0.5 * fog_sv * fog_sv * kz2_sum
                B_tot = (B_det + B_111) * np.exp(-x) + B_mix + B_st
            elif fog_type == 2:
                d_f = (
                    (1.0 + 0.5 * fog_sv * fog_sv * k1z * k1z)
                    * (1.0 + 0.5 * fog_sv * fog_sv * k2z * k2z)
                    * (1.0 + 0.5 * fog_sv * fog_sv * k3z * k3z)
                )
                B_tot = (B_det + B_111) / d_f + B_mix + B_st

            B0 += w * B_tot
            B2 += w * 5.0 * L2 * B_tot
            B4 += w * 9.0 * L4 * B_tot

    return B0, B2, B4


@njit(cache=True)
def _eval_B_tree_MT_multipoles_single(
    k1, k2, k3,
    mu_nodes, w_mu, phi_nodes, w_phi,
    Pnw1, Pnw2, Pnw3, Pw1, Pw2, Pw3,
    M1, M2, M3, A_phi,
    Sig2, dSig2, f,
    b1_t, b2_t, bG2_t, bpsi_t, bgrad_t, nbar_t, Pshot_t,
    e1, c1, c2, c4, fNL_eq, fNL_or,
    ia, ib, ic, ir_mode
):
    """Multi-tracer tree-level RSD bispectrum B_{a b c}(k1, k2, k3) multipoles (l=0,2,4),
    where tracer ia is at k1, ib at k2, ic at k3.
    Assumes independent Poisson noise across distinct tracers (diagonal 1/nbar_a).
    """
    c12 = (k3 * k3 - k1 * k1 - k2 * k2) / (2.0 * k1 * k2)
    if c12 > 1.0:
        c12 = 1.0
    elif c12 < -1.0:
        c12 = -1.0
    s12 = np.sqrt(max(0.0, 1.0 - c12 * c12))

    S_eq = _S_equil_njit(k1, k2, k3)
    S_or = _S_ortho_njit(k1, k2, k3)
    B111_lin = M1 * M2 * M3 * 6.0 * A_phi * A_phi * (fNL_eq * S_eq + fNL_or * S_or) / ((k1 * k2 * k3) ** 2)

    b1a, b1b, b1c = b1_t[ia], b1_t[ib], b1_t[ic]
    b2a, b2b, b2c = b2_t[ia], b2_t[ib], b2_t[ic]
    g2a, g2b, g2c = bG2_t[ia], bG2_t[ib], bG2_t[ic]
    bpa = bpsi_t[ia] * fNL_eq * (k1 / K_NL_REF) ** 2 / M1 if M1 > 0.0 else 0.0
    bpb = bpsi_t[ib] * fNL_eq * (k2 / K_NL_REF) ** 2 / M2 if M2 > 0.0 else 0.0
    bpc = bpsi_t[ic] * fNL_eq * (k3 / K_NL_REF) ** 2 / M3 if M3 > 0.0 else 0.0
    bgra, bgrb, bgrc = bgrad_t[ia], bgrad_t[ib], bgrad_t[ic]

    # Poisson shot noise: delta_{ab}/nbar_a * P_{ac} + cyclic + delta_{ab}delta_{bc}/nbar_a^2
    inv_na = 1.0 / nbar_t[ia] if (ia == ib or ia == ic) else 0.0
    inv_nb = 1.0 / nbar_t[ib] if (ib == ic) else 0.0
    same_abc = (ia == ib) and (ib == ic)
    same_ab = (ia == ib)
    same_ac = (ia == ic)
    same_bc = (ib == ic)

    B0 = 0.0
    B2 = 0.0
    B4 = 0.0
    Sig2_avg = Sig2 * (1.0 + f * (2.0 + f) / 3.0)

    for im in range(len(mu_nodes)):
        mu1 = mu_nodes[im]
        sm1 = np.sqrt(max(0.0, 1.0 - mu1 * mu1))
        L2 = 0.5 * (3.0 * mu1 * mu1 - 1.0)
        L4 = 0.125 * (35.0 * mu1**4 - 30.0 * mu1**2 + 3.0)
        wm = 0.5 * w_mu[im]
        for ip in range(len(phi_nodes)):
            phi = phi_nodes[ip]
            w = wm * w_phi[ip] / (2.0 * np.pi)
            k1x, k1y, k1z = k1 * sm1, 0.0, k1 * mu1
            cp, sp = np.cos(phi), np.sin(phi)
            k2x = k2 * (c12 * sm1 + s12 * cp * mu1)
            k2y = k2 * (s12 * sp)
            k2z = k2 * (c12 * mu1 - s12 * cp * sm1)
            k3x, k3y, k3z = -(k1x + k2x), -(k1y + k2y), -(k1z + k2z)
            mu2 = k2z / k2
            mu3 = k3z / k3
            mu1_2, mu2_2, mu3_2 = mu1 * mu1, mu2 * mu2, mu3 * mu3

            if ir_mode == 3:
                d1, d2, d3, d12, d13, d23 = 1.0, 1.0, 1.0, 1.0, 1.0, 1.0
            elif ir_mode == 2:
                d1 = np.exp(-k1 * k1 * Sig2_avg)
                d2 = np.exp(-k2 * k2 * Sig2_avg)
                d3 = np.exp(-k3 * k3 * Sig2_avg)
                d12, d13, d23 = d1 * d2, d1 * d3, d2 * d3
            else:
                st1 = Sig2 * (1.0 + f * mu1_2 * (2.0 + f)) + dSig2 * f * f * mu1_2 * (mu1_2 - 1.0)
                st2 = Sig2 * (1.0 + f * mu2_2 * (2.0 + f)) + dSig2 * f * f * mu2_2 * (mu2_2 - 1.0)
                st3 = Sig2 * (1.0 + f * mu3_2 * (2.0 + f)) + dSig2 * f * f * mu3_2 * (mu3_2 - 1.0)
                e1d, e2d, e3d = k1 * k1 * st1, k2 * k2 * st2, k3 * k3 * st3
                d1, d2, d3 = np.exp(-e1d), np.exp(-e2d), np.exp(-e3d)
                if ir_mode == 1:
                    d12, d13, d23 = d1 * d2, d1 * d3, d2 * d3
                else:
                    dp = np.exp(-0.5 * (e1d + e2d + e3d))
                    d12, d13, d23 = dp, dp, dp

            P1_ir = Pnw1 + d1 * Pw1
            P2_ir = Pnw2 + d2 * Pw2
            P3_ir = Pnw3 + d3 * Pw3
            P12_ir = Pnw1 * Pnw2 + d1 * Pw1 * Pnw2 + d2 * Pnw1 * Pw2 + d12 * Pw1 * Pw2
            P13_ir = Pnw1 * Pnw3 + d1 * Pw1 * Pnw3 + d3 * Pnw1 * Pw3 + d13 * Pw1 * Pw3
            P23_ir = Pnw2 * Pnw3 + d2 * Pw2 * Pnw3 + d3 * Pnw2 * Pw3 + d23 * Pw2 * Pw3

            z1a = b1a + f * mu1_2 + bpa
            z1b = b1b + f * mu2_2 + bpb
            z1c = b1c + f * mu3_2 + bpc
            z1ac = -(bgra + e1 * b1a + c1 * f * mu1_2 + c2 * f * f * mu1_2**2 + c4 * f**3 * mu1_2**3) * k1 * k1
            z1bc = -(bgrb + e1 * b1b + c1 * f * mu2_2 + c2 * f * f * mu2_2**2 + c4 * f**3 * mu2_2**3) * k2 * k2
            z1cc = -(bgrc + e1 * b1c + c1 * f * mu3_2 + c2 * f * f * mu3_2**2 + c4 * f**3 * mu3_2**3) * k3 * k3

            # Z2 for tracer ic at k3 = -(k1+k2) uses (b1c, b2c, g2c, bgrc)!
            Z2_12c = _Z2_scalar(k1x, k1y, k1z, k2x, k2y, k2z, b1c, b2c, g2c, f)
            Z2_13b = _Z2_scalar(k1x, k1y, k1z, k3x, k3y, k3z, b1b, b2b, g2b, f)
            Z2_23a = _Z2_scalar(k2x, k2y, k2z, k3x, k3y, k3z, b1a, b2a, g2a, f)

            F2_12 = _F2(k1x, k1y, k1z, k2x, k2y, k2z)
            F2_13 = _F2(k1x, k1y, k1z, k3x, k3y, k3z)
            F2_23 = _F2(k2x, k2y, k2z, k3x, k3y, k3z)
            G2_12 = _G2(k1x, k1y, k1z, k2x, k2y, k2z)
            G2_13 = _G2(k1x, k1y, k1z, k3x, k3y, k3z)
            G2_23 = _G2(k2x, k2y, k2z, k3x, k3y, k3z)

            Z2_12c_c = -(bgrc + e1 * b1c) * k3 * k3 * F2_12 - (e1 + c1) * f * mu3_2 * k3 * k3 * G2_12
            Z2_13b_c = -(bgrb + e1 * b1b) * k2 * k2 * F2_13 - (e1 + c1) * f * mu2_2 * k2 * k2 * G2_13
            Z2_23a_c = -(bgra + e1 * b1a) * k1 * k1 * F2_23 - (e1 + c1) * f * mu1_2 * k1 * k1 * G2_23

            Z2_12c_bp = 0.5 * f * (-k3z) * ((mu1 / k1) * bpb + (mu2 / k2) * bpa)
            Z2_13b_bp = 0.5 * f * (-k2z) * ((mu1 / k1) * bpc + (mu3 / k3) * bpa)
            Z2_23a_bp = 0.5 * f * (-k1z) * ((mu2 / k2) * bpc + (mu3 / k3) * bpb)

            B_det = (
                2.0 * (z1a * z1b * (Z2_12c + Z2_12c_c + Z2_12c_bp) + (z1ac * z1b + z1a * z1bc) * Z2_12c) * P12_ir
                + 2.0 * (z1a * z1c * (Z2_13b + Z2_13b_c + Z2_13b_bp) + (z1ac * z1c + z1a * z1cc) * Z2_13b) * P13_ir
                + 2.0 * (z1b * z1c * (Z2_23a + Z2_23a_c + Z2_23a_bp) + (z1bc * z1c + z1b * z1cc) * Z2_23a) * P23_ir
            )
            Pl1, Pl2, Pl3 = Pnw1 + Pw1, Pnw2 + Pw2, Pnw3 + Pw3
            r1 = np.sqrt(max(0.0, P1_ir / Pl1)) if Pl1 > 0.0 else 1.0
            r2 = np.sqrt(max(0.0, P2_ir / Pl2)) if Pl2 > 0.0 else 1.0
            r3 = np.sqrt(max(0.0, P3_ir / Pl3)) if Pl3 > 0.0 else 1.0
            B_111 = (b1a + f * mu1_2) * (b1b + f * mu2_2) * (b1c + f * mu3_2) * B111_lin * r1 * r2 * r3

            # Exact multi-tracer mixed & pure Poisson shot noise (matching arXiv:2507.22110 Eq. 72 incl. P_shot!):
            B_sn = 0.0
            if same_bc:
                B_sn += (1.0 / nbar_t[ib]) * (b1a + (1.0 + Pshot_t[ib]) * f * mu1_2) * (b1a + f * mu1_2) * P1_ir
            if same_ac:
                B_sn += (1.0 / nbar_t[ia]) * (b1b + (1.0 + Pshot_t[ia]) * f * mu2_2) * (b1b + f * mu2_2) * P2_ir
            if same_ab:
                B_sn += (1.0 / nbar_t[ia]) * (b1c + (1.0 + Pshot_t[ia]) * f * mu3_2) * (b1c + f * mu3_2) * P3_ir
            if same_abc:
                B_sn += 1.0 / (nbar_t[ia] * nbar_t[ia])

            B_tot = B_det + B_111 + B_sn
            B0 += w * B_tot
            B2 += w * 5.0 * L2 * B_tot
            B4 += w * 9.0 * L4 * B_tot
    return B0, B2, B4


@njit(cache=True)
def _eval_B_tree_multipoles_batch(
    tris, Pnw_tri, Pw_tri, M_tri,
    mu_nodes, w_mu, phi_nodes, w_phi, A_phi,
    Sig2, dSig2, Sig_pair12, f,
    b1, b2_bias, bG2, b_psi, b_grad, e1, c1, c2, c4,
    P_shot, B_shot, A_shot, a1_st, a6_st, nbar,
    fNL_eq, fNL_or, ir_mode, fog_sv, fog_type
):
    """Numba-compiled batch loop over all triangles (bit-for-bit identical to single-triangle kernel)."""
    n_tri = len(tris)
    B0_arr = np.empty(n_tri)
    B2_arr = np.empty(n_tri)
    B4_arr = np.empty(n_tri)
    for i in range(n_tri):
        v0, v2, v4 = _eval_B_tree_multipoles_single(
            tris[i, 0], tris[i, 1], tris[i, 2],
            mu_nodes, w_mu, phi_nodes, w_phi,
            Pnw_tri[i, 0], Pnw_tri[i, 1], Pnw_tri[i, 2],
            Pw_tri[i, 0], Pw_tri[i, 1], Pw_tri[i, 2],
            M_tri[i, 0], M_tri[i, 1], M_tri[i, 2], A_phi,
            Sig2, dSig2, Sig_pair12, f,
            b1, b2_bias, bG2, b_psi, b_grad, e1, c1, c2, c4,
            P_shot, B_shot, A_shot, a1_st, a6_st, nbar,
            fNL_eq, fNL_or, ir_mode, fog_sv, fog_type
        )
        B0_arr[i] = v0
        B2_arr[i] = v2
        B4_arr[i] = v4
    return B0_arr, B2_arr, B4_arr


@njit(cache=True)
def _eval_B_tree_MT_multipoles_batch(
    tris, Pnw_tri, Pw_tri, M_tri,
    mu_nodes, w_mu, phi_nodes, w_phi, A_phi,
    Sig2, dSig2, f,
    b1_t, b2_t, bG2_t, bpsi_t, bgrad_t, nbar_t, Pshot_t,
    e1, c1, c2, c4, fNL_eq, fNL_or,
    b_ch_arr, B_ells_arr, ir_mode
):
    """Numba-compiled batch loop over all triangles and multi-tracer channels."""
    n_tri = len(tris)
    nCh = len(b_ch_arr)
    nBl = len(B_ells_arr)
    out = np.empty((nCh * nBl, n_tri))
    for it in range(n_tri):
        k1, k2, k3 = tris[it, 0], tris[it, 1], tris[it, 2]
        pnw1, pnw2, pnw3 = Pnw_tri[it, 0], Pnw_tri[it, 1], Pnw_tri[it, 2]
        pw1, pw2, pw3 = Pw_tri[it, 0], Pw_tri[it, 1], Pw_tri[it, 2]
        m1, m2, m3 = M_tri[it, 0], M_tri[it, 1], M_tri[it, 2]
        for ic in range(nCh):
            ta = b_ch_arr[ic, 0]
            tb = b_ch_arr[ic, 1]
            tc = b_ch_arr[ic, 2]
            v0, v2, v4 = _eval_B_tree_MT_multipoles_single(
                k1, k2, k3, mu_nodes, w_mu, phi_nodes, w_phi,
                pnw1, pnw2, pnw3, pw1, pw2, pw3, m1, m2, m3, A_phi,
                Sig2, dSig2, f,
                b1_t, b2_t, bG2_t, bpsi_t, bgrad_t, nbar_t, Pshot_t,
                e1, c1, c2, c4, fNL_eq, fNL_or,
                ta, tb, tc, ir_mode
            )
            for li in range(nBl):
                ell = B_ells_arr[li]
                out[ic * nBl + li, it] = v0 if ell == 0 else (v2 if ell == 2 else v4)
    return out


# ---------------------------------------------------------------------------
# High-level helper class wrapping a single redshift bin
# ---------------------------------------------------------------------------
class EFTBinModel:
    def __init__(self, cosmo, z, n_lp=72, n_ct=24, n_phi=10, p_min=5e-4, p_max=3.0):
        self.cosmo = cosmo
        self.z = float(z)
        self.f = float(cosmo.f(z))
        self.D = float(cosmo.D(z))
        self.Sig2, self.dSig2 = cosmo.ir_sigmas(z=z)
        self.lk_tab = np.log(cosmo.k_grid)
        self.lP_tab = np.log(cosmo.P0_grid * self.D**2)
        self.lM_tab = np.log(np.maximum(cosmo.M(cosmo.k_grid, z), 1e-30))

        # Quadrature nodes for loop integrals
        u, wu = leggauss(n_lp)
        self.lp_nodes = 0.5 * (np.log(p_max) - np.log(p_min)) * u + 0.5 * (np.log(p_max) + np.log(p_min))
        self.w_lp = 0.5 * (np.log(p_max) - np.log(p_min)) * wu
        self.ct_nodes, self.w_ct = leggauss(n_ct)
        # phi in [0, 2*pi] (trapezoidal is exponentially accurate for smooth periodic functions!)
        self.phi_nodes = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
        self.w_phi = np.full(n_phi, 2.0 * np.pi / n_phi)

    def precompute_P_loops(self, k_arr, mu_arr, shape="equil"):
        P22_b, P13_b = _compute_P22_P13_basis(
            k_arr, mu_arr, self.lp_nodes, self.w_lp, self.ct_nodes, self.w_ct,
            self.phi_nodes, self.w_phi, self.lk_tab, self.lP_tab, self.f
        )
        sid = 0 if shape == "equil" else 1
        I12_b = _compute_P12_basis(
            k_arr, mu_arr, self.lp_nodes, self.w_lp, self.ct_nodes, self.w_ct,
            self.phi_nodes, self.w_phi, self.lk_tab, self.lM_tab, self.cosmo.A_phi, self.f, sid
        )
        return P22_b, P13_b, I12_b

    def eval_P_grid(self, k_arr, mu_arr, P22_b, P13_b, I12_b, params, ir_mode=0, fog_sv=0.0, fog_type=0):
        """Evaluate P_gg(k, mu) on (nk, nmu) grid using precomputed loop basis."""
        b1 = params["b1"]
        b2 = params["b2"]
        bG2 = params["bG2"]
        bGam3 = params.get("bGam3", 0.0)
        b_psi = params.get("b_psi", 0.0)
        b_grad = params.get("b_grad", 0.0)
        e1 = params.get("e1", 0.0)
        c1 = params.get("c1", 0.0)
        c2 = params.get("c2", 0.0)
        c4 = params.get("c4", 0.0)
        c_tilde = params.get("c_tilde", 0.0)
        P_shot = params.get("P_shot", 0.0)
        a0 = params.get("a0", 0.0)
        a2 = params.get("a2", 0.0)
        nbar = params.get("nbar", 1e30)
        fNL_eq = params.get("fNL_eq", 0.0)

        kk = k_arr[:, None]
        mm = mu_arr[None, :]
        Z1 = b1 + self.f * mm**2
        # IR-resummed linear power spectrum:
        # ir_mode: 0=exact pair-damped BMSZ/IS (loop_comp=True),
        #          1=diagonal-factorized B only (P keeps loop_comp=True!),
        #          2=angle-averaged Sigma^2 (loop_comp=True),
        #          3=NO IR resummation (linear P),
        #          4=exact pair-damped B, NO 1-loop compensation in P (isolates double-counting error!).
        if ir_mode == 3:
            P_ir = self.cosmo.P_lin(kk, self.z) * np.ones_like(mm)
        elif ir_mode == 2:
            P_ir = self.cosmo.P_IR(kk, mm, z=self.z, angle_avg=True, loop_comp=True)
        elif ir_mode == 4:
            P_ir = self.cosmo.P_IR(kk, mm, z=self.z, angle_avg=False, loop_comp=False)
        else:
            P_ir = self.cosmo.P_IR(kk, mm, z=self.z, angle_avg=False, loop_comp=True)

        v = np.array([b1, b2, bG2, 1.0])
        pair_w = np.array([
            v[0]*v[0], v[0]*v[1], v[0]*v[2], v[0]*v[3],
            v[1]*v[1], v[1]*v[2], v[1]*v[3],
            v[2]*v[2], v[2]*v[3],
            v[3]*v[3],
        ])
        P22 = np.tensordot(P22_b, pair_w, axes=([2], [0]))
        v13 = np.array([b1, b2, bG2, bGam3, 1.0])
        P13 = Z1 * np.tensordot(P13_b, v13, axes=([2], [0]))
        # P_12^{fNL}
        P12 = Z1 * fNL_eq * np.tensordot(I12_b, v, axes=([2], [0]))
        # b_psi scale-dependent bias term
        Mk = self.cosmo.M(kk, self.z)
        P_bp = 2.0 * Z1 * b_psi * fNL_eq * ((kk / K_NL_REF) ** 2 / Mk) * P_ir
        # Counterterms: consistent with Z1_ctr in B!
        # -2*(b_grad + e1*b1 + c1*f*mu^2 + c2*f^2*mu^4 + c4*f^3*mu^6) * Z1 * k^2 * P_ir - c_tilde * f^4 mu^4 k^4 Z1^2 P_ir
        P_ctr = -2.0 * (b_grad + e1 * b1 + c1 * self.f * mm**2 + c2 * self.f**2 * mm**4 + c4 * self.f**3 * mm**6) * Z1 * kk**2 * P_ir
        P_ctr = P_ctr - c_tilde * (self.f**4 * mm**4 * kk**4) * Z1**2 * P_ir
        # Stochastic
        P_st = (1.0 / nbar) * (1.0 + P_shot + a0 * (kk / K_NL_REF)**2 + a2 * mm**2 * (kk / K_NL_REF)**2)

        P_det = Z1**2 * P_ir + P22 + P13 + P12 + P_bp + P_ctr
        if fog_type == 1:
            P_det = P_det * np.exp(-fog_sv**2 * kk**2 * mm**2)
        elif fog_type == 2:
            P_det = P_det / (1.0 + 0.5 * fog_sv**2 * kk**2 * mm**2)**2
        return P_det + P_st

    def eval_B_multipoles(self, tris, mu_nodes, w_mu, phi_nodes, w_phi, params,
                          ir_mode=0, fog_sv=0.0, fog_type=0, tri_cache=None):
        """Evaluate (B0, B2, B4) arrays of shape (n_tri,) for list/array of triangles (k1, k2, k3)."""
        n_tri = len(tris)
        if n_tri == 0:
            return np.zeros(0), np.zeros(0), np.zeros(0)
        if tri_cache is not None:
            Pnw_tri, Pw_tri, M_tri = tri_cache
        else:
            Pnw_tri = self.cosmo.P_nw(tris, self.z)
            Pw_tri = self.cosmo.P_w(tris, self.z)
            M_tri = self.cosmo.M(tris, self.z)
        return _eval_B_tree_multipoles_batch(
            tris, Pnw_tri, Pw_tri, M_tri,
            mu_nodes, w_mu, phi_nodes, w_phi, self.cosmo.A_phi,
            self.Sig2, self.dSig2, 0.0, self.f,
            params["b1"], params["b2"], params["bG2"], params.get("b_psi", 0.0),
            params.get("b_grad", 0.0), params.get("e1", 0.0),
            params.get("c1", 0.0), params.get("c2", 0.0), params.get("c4", 0.0),
            params.get("P_shot", 0.0), params.get("B_shot", 1.0), params.get("A_shot", 1.0),
            params.get("a1_st", 0.0), params.get("a6_st", 0.0), params.get("nbar", 1e30),
            params.get("fNL_eq", 0.0), params.get("fNL_or", 0.0),
            ir_mode, fog_sv, fog_type
        )

    def eval_B1loop_real(self, tris, params, include_B411=False, lp_n=48, ct_n=14, ph_n=10, p_max=2.5):
        """Compute exact 1-loop real-space (B222, B321_I, B321_II, B411) for array of triangles."""
        u, wu = leggauss(lp_n)
        p_min = 5e-4
        lp = 0.5 * (np.log(p_max) - np.log(p_min)) * u + 0.5 * (np.log(p_max) + np.log(p_min))
        wlp = 0.5 * (np.log(p_max) - np.log(p_min)) * wu
        ct, wct = leggauss(ct_n)
        ph = np.linspace(0.0, 2.0 * np.pi, ph_n, endpoint=False)
        wph = np.full(ph_n, 2.0 * np.pi / ph_n)

        n_tri = len(tris)
        out = np.zeros((n_tri, 4))
        b1 = params["b1"]
        b2 = params["b2"]
        bG2 = params["bG2"]
        bGam3 = params.get("bGam3", 0.0)
        b3 = params.get("b3", 0.0)
        for i in range(n_tri):
            k1, k2, k3 = float(tris[i, 0]), float(tris[i, 1]), float(tris[i, 2])
            b222, b321i, b321ii, _ = _compute_B1loop_real_single(
                k1, k2, k3, lp, wlp, ct, wct, ph, wph, self.lk_tab, self.lP_tab,
                b1, b2, bG2, bGam3, b3
            )
            b411 = 0.0
            if include_B411:
                b411 = _compute_B411_matter_single(
                    k1, k2, k3, lp, wlp, ct, wct, ph, wph, self.lk_tab, self.lP_tab, b1
                )
            out[i] = (b222, b321i, b321ii, b411)
        return out


def coevolution_biases(b1):
    """Standard coevolution + Lazeyras+16 (arXiv:1511.01096) b2(b1) relations."""
    b2 = 0.412 - 2.143 * b1 + 0.929 * b1**2 + 0.008 * b1**3
    bG2 = -(2.0 / 7.0) * (b1 - 1.0)
    bGam3 = (23.0 / 42.0) * (b1 - 1.0)
    return dict(b2=float(b2), bG2=float(bG2), bGam3=float(bGam3))


if __name__ == "__main__":
    import time
    from cosmo import Cosmology
    c = Cosmology()
    m = EFTBinModel(c, z=0.61, n_lp=56, n_ct=14, n_phi=10)
    k_t = np.array([0.02, 0.05, 0.10, 0.15, 0.20])
    mu_t = np.array([0.0, 0.5, 1.0])
    t0 = time.time()
    P22_b, P13_b, I12_b = m.precompute_P_loops(k_t, mu_t)
    print(f"Loop basis computed in {time.time()-t0:.2f}s")
    # Test 1: Real-space matter P22, P13 vs standard 1D analytic formula (Makino+1992)
    m0 = EFTBinModel(c, z=0.61, n_lp=64, n_ct=16, n_phi=12)
    P22_0, P13_0, I12_0 = m0.precompute_P_loops(k_t, np.array([0.0]))
    # Note: in real space, f=0 -> test by calling _compute_P22_P13_basis with f=0
    P22_r, P13_r = _compute_P22_P13_basis(
        k_t, np.array([0.0]), m0.lp_nodes, m0.w_lp, m0.ct_nodes, m0.w_ct, m0.phi_nodes, m0.w_phi,
        m0.lk_tab, m0.lP_tab, 0.0
    )
    print("\nReal-space matter P1L check (b1=1, b2=bG2=bGam3=0):")
    for ik, k in enumerate(k_t):
        Pk = c.P_lin(k, 0.61)
        p22_m = P22_r[ik, 0, 0]
        p13_m = P13_r[ik, 0, 0]
        # Exact Makino+1992 1D P13 formula:
        p = np.logspace(-4, 0.5, 2000)
        r = p / k
        # Avoid r=1 singularity symmetrically
        f_r = (12.0 / r**2 - 158.0 + 100.0 * r**2 - 42.0 * r**4
               + (3.0 / r**3) * (r**2 - 1.0)**3 * (7.0 * r**2 + 2.0) * np.log(np.abs((1.0 + r) / (1.0 - r)) + 1e-30))
        P13_exact = (k**3 * Pk / (252.0 * (2.0 * np.pi)**2)) * np.trapezoid(c.P_lin(p, 0.61) * f_r, r)
        # Check P13(bG2) vs P13(bGam3) exact proportionality!
        rat = P13_r[ik, 0, 2] / P13_r[ik, 0, 3] if abs(P13_r[ik, 0, 3]) > 1e-20 else np.nan
        print(f"  k={k:.2f}: P11={Pk:8.1f}, P22={p22_m:8.2f}, P13={p13_m:9.2f}, P13_Makino={P13_exact:9.2f} "
              f"(err={abs(p13_m-P13_exact)/abs(P13_exact)*100:.2f}%), P13_G2/P13_Gam3={rat:.4f}")

    # Test 2: Exact UV limit of P_{hm,12}^{b_2}(k) vs arXiv:2511.14677 Eq. (66)!
    # In real space, P_{hm,12}^{b_2} = 0.5 * I12_basis(b2) (since P_12 = 2 Z1 int Z2 B111 and P_{hm,12} = int Z2 B111)
    I12_r = _compute_P12_basis(
        k_t[:3], np.array([0.0]), m0.lp_nodes, m0.w_lp, m0.ct_nodes, m0.w_ct, m0.phi_nodes, m0.w_phi,
        m0.lk_tab, m0.lM_tab, c.A_phi, 0.0, 0
    )
    sv2_lim = c.sigma_v2(z=0.61, k_max=1.5)
    print("\nUV limit check P_{hm,12}^{b2}(k) vs arXiv:2511.14677 Eq. (66):")
    for ik, k in enumerate(k_t[:3]):
        phm_num = 0.5 * I12_r[ik, 0, 1]  # b2 coeff, f_NL=1
        phm_uv = 12.0 * (k**2 / c.M(k, 0.61)) * c.P_lin(k, 0.61) * sv2_lim
        print(f"  k={k:.3f}: num={phm_num:.4e}, Eq66_UV={phm_uv:.4e}, ratio={phm_num/phm_uv:.3f}")
    # Check small-k = 0.003 where k << p holds strictly!
    I12_uv = _compute_P12_basis(
        np.array([0.003]), np.array([0.0]), m0.lp_nodes, m0.w_lp, m0.ct_nodes, m0.w_ct, m0.phi_nodes, m0.w_phi,
        m0.lk_tab, m0.lM_tab, c.A_phi, 0.0, 0
    )
    phm_num_003 = 0.5 * I12_uv[0, 0, 1]
    phm_uv_003 = 12.0 * (0.003**2 / c.M(0.003, 0.61)) * c.P_lin(0.003, 0.61) * sv2_lim
    print(f"  k=0.003: num={phm_num_003:.4e}, Eq66_UV={phm_uv_003:.4e}, ratio={phm_num_003/phm_uv_003:.4f}")

    # Test 3: IR cancellation in P22+P13 at high k = 0.20 (check ratio (P22+P13)/P11 is small)
    print("\nIR cancellation test (k=0.20, b1=1, f=0.7936):")
    p1 = {"b1": 1.0, "b2": 0.0, "bG2": 0.0}
    p22_s = P22_b[-1, :, 0]
    p13_s = (1.0 + m.f * mu_t**2) * P13_b[-1, :, 0]
    print("  mu:", mu_t, "P22:", np.round(p22_s, 1), "P13:", np.round(p13_s, 1), "sum:", np.round(p22_s + p13_s, 1))
    print("  (Compare naive P22 magnitude >> |P22+P13|!)")
    # Note: pure RSD velocity terms (b1=0, f=0.7936) should also cancel IR!
    print("  pure-f P22:", np.round(P22_b[-1, :, 9], 1), "pure-f P13:", np.round((m.f * mu_t**2) * P13_b[-1, :, 4], 1))
    # Wait: check Z1 * P13_basis[4] = (b1 + f mu^2) * P13_b[4], where b1=1 gives cross terms too!
    print("  full P13(b1=1):", np.round((1.0 + m.f * mu_t**2) * (P13_b[-1, :, 0] + P13_b[-1, :, 4]), 1),
          "full P22(b1=1):", np.round(P22_b[-1, :, 0] + P22_b[-1, :, 3] + P22_b[-1, :, 9], 1))
