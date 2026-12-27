#!/usr/bin/env python3
"""Pairing solvers for quarter-metal rhombohedral n-layer graphene (PC-013944):
- Tier 1: Circular-FS frequency-dependent phonon LGE (exact 2512.23790 Eq. 9)
  both WITHOUT and WITH normal-state Eliashberg renormalization Z(omega_n),
  using FFT Toeplitz+Hankel matvec to reach low Tc/Omega_0 cleanly.
- Tier 2: Realistic 2n x 2n SWMc trigonally-warped Fermi contour(s),
  Bloch form factors F_{k,k'} = <u_k|u_{k'}> in a C3-covariant gauge,
  symmetrized pair dispersion xi_bar = (xi(k)+xi(-k))/2 and trigonal-warping
  pair-breaking mismatch delta_k = (xi(k)-xi(-k))/2, C3 irrep projection (m=0,+1,-1),
  static digamma BCS equation + even-frequency projected dynamical phonon LGE.
- Tier 3: Finite-momentum Q != 0 pair-breaking check.
- Tier 4: Static RPA-screened Coulomb (Kohn-Luttinger) cross-check
  with full Bloch form factors (V_q = 2*pi*e^2/(eps*q) * tanh(q*d_M)).
"""
import math
import numpy as np
from scipy.special import i0e, digamma
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigsh

from benchmarks_2512 import V_L_over_g, solve_lambda_c_even, N_for_cutoff
from swmc_hartree import build_H_batch, band_observables, HBAR_VS, G0_PH


# ---------------------------------------------------------------------------
# Tier 1: Circular-FS phonon LGE with optional Eliashberg Z(omega_n)
# ---------------------------------------------------------------------------

def V_nor_over_g(w_arr, x, n_zeta=128):
    """Normal-state form-factor-dressed acoustic phonon kernel:
    (1/2pi) int d(zeta) [(1-cos z)/(1-cos z + w^2)] * exp(-x*(1-cos z)).
    At w=0: exact exp(-x) I_0(x) = i0e(x).
    """
    w_arr = np.asarray(w_arr, dtype=np.float64)
    out = np.empty_like(w_arr)
    zero = w_arr == 0.0
    out[zero] = i0e(x)
    if np.any(~zero):
        # Gauss-Chebyshev / uniform trapezoidal on [0, pi] (even integrand!)
        # Cluster near 0 when x is large for high accuracy
        nz_w = w_arr[~zero]
        n_q = max(n_zeta, int(32 * math.sqrt(x + 1.0)))
        u = np.linspace(0.0, 1.0, n_q, endpoint=False) + 0.5 / n_q
        zeta = math.pi * u  # midpoint rule on [0, pi] is exponentially accurate for periodic smooth
        c = 1.0 - np.cos(zeta)  # (n_q,)
        wt = np.exp(-x * c) / n_q
        w2 = nz_w[:, None] ** 2
        val = np.sum((c[None, :] / (c[None, :] + w2)) * wt[None, :], axis=1)
        out[~zero] = val
    return out


def compute_Z_even(T_over_O0, x, lam, N_total, exclude_static=False):
    """Compute Z(wn_i) for positive Matsubara frequencies wn_i = (2i+1)*pi*T/Omega_0."""
    Nh = N_total // 2
    idx = np.arange(Nh, dtype=np.float64)
    wn = (2.0 * idx + 1.0) * math.pi * T_over_O0
    w_diff = (2.0 * np.arange(Nh, dtype=np.float64)) * math.pi * T_over_O0
    w_sum = (2.0 * np.arange(2 * Nh - 1, dtype=np.float64) + 2.0) * math.pi * T_over_O0
    vn_diff = V_nor_over_g(w_diff, x)
    vn_sum = V_nor_over_g(w_sum, x)
    if exclude_static:
        vn_diff = vn_diff.copy()
        vn_diff[0] = 0.0

    # S_i = sum_{j=0}^{Nh-1} (vn_diff[|i-j|] - vn_sum[i+j]) via FFT Toeplitz/Hankel
    Lfft = 1 << int(math.ceil(math.log2(2 * Nh)))
    c_toep = np.zeros(Lfft)
    c_toep[:Nh] = vn_diff
    c_toep[Lfft - Nh + 1:] = vn_diff[Nh - 1:0:-1]
    c_hank = np.zeros(Lfft)
    c_hank[:Nh] = vn_sum[Nh - 1:2 * Nh - 1]
    c_hank[Lfft - Nh + 1:] = vn_sum[:Nh - 1]
    ones = np.zeros(Lfft)
    ones[:Nh] = 1.0
    fft_ones = np.fft.rfft(ones)
    s_t = np.fft.irfft(np.fft.rfft(c_toep) * fft_ones, n=Lfft)[:Nh]
    s_h = np.fft.irfft(np.fft.rfft(c_hank) * fft_ones, n=Lfft)[:Nh]
    Z = 1.0 + (lam * math.pi * T_over_O0 / wn) * (s_t - s_h)
    return Z, wn


def solve_Tc_tier1(L, x, lam, with_Z=False, exclude_static_Z=False,
                   T_min=1e-5, T_max=0.3, Lambda_over_O0=5.5, N_cap=24000):
    """Solve Tc/Omega_0 for fixed (L, x=B*kF^2, lam=g*rho0).
    Returns None if Tc < T_min*Omega_0.
    """
    def max_eval_minus_1(logT):
        T = math.exp(logT)
        N = min(N_for_cutoff(T, Lambda_over_O0), N_cap)
        if not with_Z:
            lam_c, _ = solve_lambda_c_even(L, T, x, N)
            return lam / lam_c - 1.0
        Nh = N // 2
        Z, wn = compute_Z_even(T, x, lam, N, exclude_static=exclude_static_Z)
        w_diff = (2.0 * np.arange(Nh, dtype=np.float64)) * math.pi * T
        w_sum = (2.0 * np.arange(2 * Nh - 1, dtype=np.float64) + 2.0) * math.pi * T
        v_diff = V_L_over_g(L, w_diff, x)
        v_sum = V_L_over_g(L, w_sum, x)
        pref = math.pi * T / (Z * wn)
        sp = np.sqrt(pref)
        if Nh <= 1000:
            ii = np.arange(Nh)[:, None]
            jj = np.arange(Nh)[None, :]
            K = v_diff[np.abs(ii - jj)] + v_sum[ii + jj]
            Ms = (sp[:, None] * K) * sp[None, :]
            mu = float(np.linalg.eigvalsh(Ms)[-1])
        else:
            Lfft = 1 << int(math.ceil(math.log2(2 * Nh)))
            c_t = np.zeros(Lfft); c_t[:Nh] = v_diff; c_t[Lfft - Nh + 1:] = v_diff[Nh - 1:0:-1]
            c_h = np.zeros(Lfft); c_h[:Nh] = v_sum[Nh - 1:2 * Nh - 1]; c_h[Lfft - Nh + 1:] = v_sum[:Nh - 1]
            ft = np.fft.rfft(c_t); fh = np.fft.rfft(c_h)
            def mv(z):
                y = sp * z
                yp = np.zeros(Lfft); yp[:Nh] = y
                rt = np.fft.irfft(ft * np.fft.rfft(yp), n=Lfft)[:Nh]
                yr = np.zeros(Lfft); yr[:Nh] = y[::-1]
                rh = np.fft.irfft(fh * np.fft.rfft(yr), n=Lfft)[:Nh]
                return sp * (rt + rh)
            op = LinearOperator((Nh, Nh), matvec=mv, dtype=np.float64)
            mu = float(np.max(eigsh(op, k=1, which="LA", tol=1e-7, maxiter=400, return_eigenvectors=False)))
        return lam * mu - 1.0

    # Check if T_min gives superconductivity
    # Avoid N_cap clipping distorting Lambda at ultra-low T: verify T_min >= 5.5/(pi*N_cap/2)
    f_lo = max_eval_minus_1(math.log(T_min))
    if f_lo < 0.0:
        return None
    f_hi = max_eval_minus_1(math.log(T_max))
    if f_hi > 0.0:
        return T_max
    sol = brentq(max_eval_minus_1, math.log(T_min), math.log(T_max), xtol=1e-3, rtol=1e-3)
    return math.exp(sol)


# ---------------------------------------------------------------------------
# Tier 2 & 3: Realistic symmetrized Fermi contour(s), exact Bloch form factors,
# trigonal-warping pair breaking, C3 projection, static + dynamical LGE
# ---------------------------------------------------------------------------

def _eval_band_polar(rs, ths, n, u_layers, Q=(0.0, 0.0), band_idx=None, tau=-1.0,
                     include_g2=True, include_g3=True, include_g4=True, include_delta=True):
    """Evaluate E(k+Q/2) and E(-k+Q/2) on polar grid (nr, nth)."""
    if band_idx is None:
        band_idx = n
    RR, TT = np.meshgrid(rs, ths, indexing="ij")
    kx = (RR * np.cos(TT)).ravel()
    ky = (RR * np.sin(TT)).ravel()
    qx, qy = 0.5 * Q[0], 0.5 * Q[1]
    Hp = build_H_batch(kx + qx, ky + qy, n, u_layers, tau, include_g2, include_g3, include_g4, include_delta)
    Hm = build_H_batch(-kx + qx, -ky + qy, n, u_layers, tau, include_g2, include_g3, include_g4, include_delta)
    ep = np.linalg.eigvalsh(Hp)[:, band_idx].reshape(len(rs), len(ths))
    em = np.linalg.eigvalsh(Hm)[:, band_idx].reshape(len(rs), len(ths))
    return ep, em


def single_particle_fs_obs(n, u_layers, mu_eV, n_th=60, r_max=0.68, n_r=300, tau=-1.0,
                           include_g2=True, include_g3=True, include_g4=True, include_delta=True):
    """Compute TRUE single-particle Fermi-surface observables on E(k) = mu_eV (using C3 symmetry)."""
    ths = np.linspace(0.0, 2.0 * math.pi / 3.0, n_th, endpoint=False)
    dth = (2.0 * math.pi / 3.0) / n_th
    rs = np.linspace(0.002, r_max, n_r)
    dr = rs[1] - rs[0]
    RR, TT = np.meshgrid(rs, ths, indexing="ij")
    kx = (RR * np.cos(TT)).ravel()
    ky = (RR * np.sin(TT)).ravel()
    E = np.linalg.eigvalsh(build_H_batch(kx, ky, n, u_layers, tau, include_g2, include_g3, include_g4, include_delta))[:, n]
    E = E.reshape(len(rs), len(ths)) - mu_eV

    pts_kx, pts_ky, pts_r, pts_w = [], [], [], []
    counts = []
    for j in range(n_th):
        col = E[:, j]
        cross = np.where((col[:-1] * col[1:]) <= 0.0)[0]
        clean = [ic for ic in cross if col[ic] != col[ic + 1]]
        counts.append(len(clean))
        for ic in clean:
            t = -col[ic] / (col[ic + 1] - col[ic])
            rf = rs[ic] + t * dr
            d_r = (col[ic + 1] - col[ic]) / dr
            if abs(d_r) < 1e-7:
                continue
            pts_kx.append(rf * math.cos(ths[j]))
            pts_ky.append(rf * math.sin(ths[j]))
            pts_r.append(rf)
            pts_w.append(3.0 * rf * dth / (abs(d_r) * (2.0 * math.pi) ** 2))
    if not pts_kx:
        return {"rho0": 0.0, "avg_Bk2": 0.0, "avg_Trg_B": 1.0, "avg_vF_vs": 0.0, "avg_sbot": 0.0, "sp_topo": "empty"}
    kx_a, ky_a, r_a, wk_a = map(np.array, (pts_kx, pts_ky, pts_r, pts_w))
    _, Om, Trg, vx, vy, _, sbot, _ = band_observables(kx_a, ky_a, n, u_layers, n, tau, include_g2, include_g3, include_g4, include_delta)
    rho0 = float(np.sum(wk_a))
    wt = wk_a / rho0
    max_c, min_c = max(counts), min(counts)
    topo = "single" if (max_c == 1 and min_c == 1) else ("annular" if (max_c == 2 and min_c == 2) else "multi/pocket")
    return {
        "rho0": rho0,
        "avg_Bk2": float(np.sum(wt * Om * r_a * r_a)),
        "avg_Trg_B": float(np.sum(wt * Trg) / max(np.sum(wt * Om), 1e-12)),
        "avg_vF_vs": float(np.sum(wt * np.hypot(vx, vy) * 1e3) / HBAR_VS),
        "avg_sbot": float(np.sum(wt * sbot)),
        "max_r": float(np.max(r_a)), "min_r": float(np.min(r_a)),
        "sp_topo": topo,
    }


def extract_symmetrized_fs(n, u_layers, mu_eV, n_th=72, r_max=0.65, n_r=320, Q=(0.0, 0.0),
                           tau=-1.0, include_g2=True, include_g3=True, include_g4=True,
                           include_delta=True, theta_shift=0.):
    """Extract all crossings of xi_bar(k;Q) = 0.5*(E(k+Q/2)+E(-k+Q/2)) - mu_eV = 0 along rays.
    Guarantees inversion-paired points (k, -k) when n_th is even, and C3-orbit structure when n_th % 6 == 0.
    Returns dict with arrays: kx, ky, th, r, wk_dos, delta_eV, u_plus, u_minus, pair_idx, n_cross_per_th, topology.
    """
    assert n_th % 6 == 0, "n_th must be a multiple of 6 for exact C3 and inversion pairing"
    ths = np.linspace(0.0, 2.0 * math.pi, n_th, endpoint=False)
    dth = 2.0 * math.pi / n_th
    # Optional fractional offset in units of one angular step, only used
    # in the independent quadrature sensitivity test.
    if theta_shift:
        ths += theta_shift * dth
    rs = np.linspace(0.002, r_max, n_r)
    dr = rs[1] - rs[0]

    # Only these columns are read in the two loops below. At Q=0 the
    # symmetrized dispersion is invariant under C3 and inversion. At
    # nonzero Q only inversion is used. Keep the original angle array
    # for the reconstructed momenta and the very same radial stencil.
    rays = ths[:n_th // (6 if Q == (0.0, 0.0) and include_g3 is not None else 2)]
    ep, em = _eval_band_polar(rs, rays, n, u_layers, Q, n, tau, include_g2, include_g3, include_g4, include_delta)
    xi_bar = 0.5 * (ep + em) - mu_eV
    delta = 0.5 * (ep - em)

    # Identify all crossings for each angle (using first n_th//2 angles and mirroring to preserve exact k <-> -k!)
    pts_kx, pts_ky, pts_th, pts_r, pts_w, pts_d, pts_cid = [], [], [], [], [], [], []
    half = n_th // 2
    cross_counts = []
    # To make C3 orbits exact, process only the first n_th//6 angles in [0, pi/3),
    # then generate all 6 images via rotation by j*pi/3 (C3 + inversion)!
    sixth = n_th // 6
    if Q == (0.0, 0.0) and include_g3 is not None:
        # C3 exact; inversion pairs th and th+pi (same xi_bar!). So orbits of 6: th + m*(2pi/3), +pi.
        for j in range(sixth):
            # th_base = ths[j] in [0, pi/3) -> check both ths[j] and ths[j]+pi? Wait: xi_bar(th+pi) == xi_bar(th)!
            # So crossings at th, th+2pi/3, th+4pi/3, th+pi, th+5pi/3, th+pi/3 are ALL identical!
            # Wait: let's check! If xi_bar(th) is C3-symmetric AND inversion-symmetric, it has C6 symmetry!
            # Because C3 (rotation 2pi/3) + I (rotation pi) generates C6 (rotation pi/3)!
            col_xb = xi_bar[:, j]
            cross = np.where((col_xb[:-1] * col_xb[1:]) <= 0.0)[0]
            # filter out tangential duplicate hits
            clean = []
            for ic in cross:
                if col_xb[ic] == col_xb[ic + 1]:
                    continue
                if clean and ic == clean[-1] + 1 and abs(col_xb[ic]) < 1e-12:
                    continue
                clean.append(ic)
            cross_counts.append(len(clean))
            for cid, ic in enumerate(clean):
                t = -col_xb[ic] / (col_xb[ic + 1] - col_xb[ic])
                rf = rs[ic] + t * dr
                d_r = (col_xb[ic + 1] - col_xb[ic]) / dr
                # Linear interp delta at crossing
                dl_j = delta[ic, j] + t * (delta[ic + 1, j] - delta[ic, j])
                #Wait: |grad xi_bar| = sqrt(d_r^2 + (d_th/r)^2), and d^2k delta(xi_bar) = (r/|d_r|) dth!
                # Check: exact polar Jacobian is r dr dth delta(xi_bar) = (r / |d xi_bar / dr|) dth!
                # (Handles tilted contours automatically!)
                if abs(d_r) < 1e-7:
                    continue
                w = rf * dth / (abs(d_r) * (2.0 * math.pi) ** 2)
                for s6 in range(6):
                    jj = (j + s6 * sixth) % n_th
                    ang = ths[jj]
                    # delta(k) flips sign under inversion (odd s6)!
                    sgn = 1.0 if (s6 % 2 == 0) else -1.0
                    pts_kx.append(rf * math.cos(ang))
                    pts_ky.append(rf * math.sin(ang))
                    pts_th.append(ang)
                    pts_r.append(rf)
                    pts_w.append(w)
                    pts_d.append(sgn * dl_j)
                    pts_cid.append((cid, j, s6))
    else:
        # General Q != 0: process all n_th//2 inversion pairs directly
        for j in range(half):
            col_xb = xi_bar[:, j]
            cross = np.where((col_xb[:-1] * col_xb[1:]) <= 0.0)[0]
            clean = [ic for ic in cross if col_xb[ic] != col_xb[ic + 1]]
            cross_counts.append(len(clean))
            for cid, ic in enumerate(clean):
                t = -col_xb[ic] / (col_xb[ic + 1] - col_xb[ic])
                rf = rs[ic] + t * dr
                d_r = (col_xb[ic + 1] - col_xb[ic]) / dr
                if abs(d_r) < 1e-7:
                    continue
                dl_j = delta[ic, j] + t * (delta[ic + 1, j] - delta[ic, j])
                w = rf * dth / (abs(d_r) * (2.0 * math.pi) ** 2)
                for s2, jj in [(0, j), (1, j + half)]:
                    ang = ths[jj]
                    sgn = 1.0 if s2 == 0 else -1.0
                    pts_kx.append(rf * math.cos(ang))
                    pts_ky.append(rf * math.sin(ang))
                    pts_th.append(ang)
                    pts_r.append(rf)
                    pts_w.append(w)
                    pts_d.append(sgn * dl_j)
                    pts_cid.append((cid, j, s2))

    if not pts_kx:
        return {"n_pts": 0, "topology": "empty", "rho_pair": 0.0}

    kx = np.array(pts_kx); ky = np.array(pts_ky)
    wk = np.array(pts_w); dl = np.array(pts_d)
    r_arr = np.array(pts_r); th_arr = np.array(pts_th)

    # Check if there are multiple contours (e.g. annular = 2, flower/3-pocket > 1)
    max_c = max(cross_counts)
    min_c = min(cross_counts)
    if max_c == 1 and min_c == 1:
        topo = "single"
    elif max_c == 2 and min_c == 2:
        topo = "annular"
    elif max_c >= 3 or (max_c != min_c):
        topo = "multi/flower"
    else:
        topo = f"c{min_c}-{max_c}"

    # Build exact inversion map pair_idx (index of -k) and C3 map c3_idx (index of C3 k)
    N = len(kx)
    # Match via coordinates (fast, O(N^2) with N<=600)
    coords = np.stack([kx, ky], axis=1)
    dist_inv = np.linalg.norm(coords[:, None, :] + coords[None, :, :], axis=2)
    pair_idx = np.argmin(dist_inv, axis=1)
    assert np.max(dist_inv[np.arange(N), pair_idx]) < 1e-8, "Inversion pairing failed"

    c3_idx = None
    if Q == (0.0, 0.0):
        ca, sa = math.cos(2.0 * math.pi / 3.0), math.sin(2.0 * math.pi / 3.0)
        rot = np.stack([ca * kx - sa * ky, sa * kx + ca * ky], axis=1)
        dist_c3 = np.linalg.norm(rot[:, None, :] - coords[None, :, :], axis=2)
        c3_idx = np.argmin(dist_c3, axis=1)
        assert np.max(dist_c3[np.arange(N), c3_idx]) < 1e-8, "C3 pairing failed"

    # Build exact C3 representation matrix D_C3 for tau=-1 (D_C3 H(k) D_C3^dag = H(C3 k), D_C3^3 = I)
    w_c3 = np.exp(1j * 2.0 * math.pi / 3.0)
    dc3_diag = np.array([w_c3 ** (-l) if s == 0 else w_c3 ** (-l - 1)
                         for l in range(n) for s in (0, 1)], dtype=np.complex128)

    # Compute Bloch eigenvectors + Berry curvature + Tr g at k+Q/2 and -k+Q/2
    qx, qy = 0.5 * Q[0], 0.5 * Q[1]
    if Q == (0.0, 0.0):
        # Enforce EXACT C3-covariant gauge: compute base points (s6 in {0, 1}) and apply D_C3^(s6//2)!
        # Recall in our loop above, s6 = 0,1,2,3,4,5 corresponds to angles th + s6*pi/3:
        #   s6=0 (th), s6=2 (th+2pi/3=C3*0), s6=4 (th+4pi/3=C3^2*0)  [even orbit]
        #   s6=1 (th+pi/3=C3^2*(th+pi)), s6=3 (th+pi), s6=5 (th+5pi/3=C3*(th+pi)) [odd orbit]
        # Wait: check angle math! (th + pi) + 2pi/3 = th + 5pi/3 (s6=5); (th+pi) + 4pi/3 = th + pi/3 (s6=1).
        # Compute ALL points first, then overwrite every C3-orbit image with D_C3^m * u_base!
        _, Om_p, Trg_p, vx_p, vy_p, u_p, sbot_p, _ = band_observables(
            kx, ky, n, u_layers, n, tau, include_g2, include_g3, include_g4, include_delta
        )
        # Enforce C3-covariant gauge on u_p by picking one representative per C3 orbit (s6==0 for even, s6==3 for odd)
        u_cov = np.empty_like(u_p)
        visited = np.zeros(N, dtype=bool)
        for i in range(N):
            if not visited[i]:
                i1 = int(c3_idx[i])
                i2 = int(c3_idx[i1])
                u0 = u_p[i]
                u_cov[i] = u0
                u_cov[i1] = dc3_diag * u0
                u_cov[i2] = (dc3_diag * dc3_diag) * u0
                visited[i] = visited[i1] = visited[i2] = True
        # Also verify D_C3 u_cov[i] matches H(C3 k_i) eigenvector (overlap ~ 1)!
        u_p = u_cov
        u_m = u_p[pair_idx]
    else:
        _, Om_p, Trg_p, vx_p, vy_p, u_p, sbot_p, _ = band_observables(
            kx + qx, ky + qy, n, u_layers, n, tau, include_g2, include_g3, include_g4, include_delta
        )
        _, _, _, _, _, u_m, _, _ = band_observables(
            -kx + qx, -ky + qy, n, u_layers, n, tau, include_g2, include_g3, include_g4, include_delta
        )

    # Exact rho_pair = sum wk, plus DOS-weighted averages on the symmetrized contour
    rho_pair = float(np.sum(wk))
    wt = wk / rho_pair
    avg_Bk2 = float(np.sum(wt * Om_p * r_arr * r_arr))
    avg_Trg_B = float(np.sum(wt * Trg_p) / max(np.sum(wt * Om_p), 1e-12))
    vabs = np.hypot(vx_p, vy_p) * 1e3  # meV * nm
    avg_vF_vs = float(np.sum(wt * vabs) / HBAR_VS)
    avg_delta_meV = float(np.sum(wt * np.abs(dl)) * 1e3)
    max_delta_meV = float(np.max(np.abs(dl)) * 1e3)
    avg_sbot = float(np.sum(wt * sbot_p))

    return {
        "n_pts": N, "topology": topo, "rho_pair": rho_pair,
        "kx": kx, "ky": ky, "th": th_arr, "r": r_arr, "wk": wk, "delta_eV": dl,
        "u_p": u_p, "u_m": u_m, "pair_idx": pair_idx, "c3_idx": c3_idx,
        "avg_Bk2": avg_Bk2, "avg_Trg_B": avg_Trg_B, "avg_vF_vs": avg_vF_vs,
        "avg_delta_meV": avg_delta_meV, "max_delta_meV": max_delta_meV,
        "avg_sbot": avg_sbot, "max_r": float(np.max(r_arr)), "min_r": float(np.min(r_arr)),
    }


def _c3_project_matrix(A, c3_idx, m):
    """Project N x N matrix A (satisfying C3 symmetry) onto C3 irrep m in {0, +1, -1}."""
    N = A.shape[0]
    visited = np.zeros(N, dtype=bool)
    orbits = []
    for i in range(N):
        if not visited[i]:
            j = int(c3_idx[i])
            k = int(c3_idx[j])
            orbits.append((i, j, k))
            visited[i] = visited[j] = visited[k] = True
    M = len(orbits)
    P = np.zeros((N, M), dtype=np.complex128)
    ph = np.exp(1j * (2.0 * math.pi / 3.0) * m)  # so Delta(C3 k) = exp(+i 2pi m / 3) Delta(k): m=+1 is L=+1 (p_+), m=-1 is L=-1 (p_-)
    inv_s3 = 1.0 / math.sqrt(3.0)
    for col, (i, j, k) in enumerate(orbits):
        P[i, col] = inv_s3
        P[j, col] = inv_s3 * ph
        P[k, col] = inv_s3 * ph * ph
    return P.conj().T @ A @ P, P


def static_bcs_realistic(fs, g_eV_nm2, T_min=1e-7, T_max=0.05, Lambda_ph_eV=None, ideal_lll=False):
    """Solve static BCS LGE on realistic FS with exact Bloch form factors & trigonal-warping pair breaking:
    Delta_i = sum_j [g * P_ij^asym] * wk_j * chi_j(T, Lambda_ph) * Delta_j
    where chi_j = Re[digamma(1/2 + (Lambda_ph + i*delta_j)/(2*pi*T)) - digamma(1/2 + i*delta_j/(2*pi*T))].
    Also returns static dimensionless eigenvalues lam_m^(0) (setting chi_j = 1) per C3 irrep!
    """
    if fs["n_pts"] == 0:
        return None
    kx, ky, wk, dl = fs["kx"], fs["ky"], fs["wk"], fs["delta_eV"]
    pidx = fs["pair_idx"]
    if ideal_lll:
        B_avg = fs["avg_Bk2"] / max(float(np.mean(fs["r"] ** 2)), 1e-6)
        dx = kx[:, None] - kx[None, :]
        dy = ky[:, None] - ky[None, :]
        cross = kx[:, None] * ky[None, :] - ky[:, None] * kx[None, :]
        F = np.exp(-0.25 * B_avg * (dx * dx + dy * dy) - 0.5j * B_avg * cross)
        P = F * F[pidx[:, None], pidx[None, :]]
    else:
        Fp = fs["u_p"].conj() @ fs["u_p"].T
        Fm = fs["u_m"].conj() @ fs["u_m"].T
        P = Fp * Fm
    # Antisymmetrize in j -> -j so strictly odd-parity subspace (at Q=0; valid for Q!=0 too since pairs k,-k)
    Pa = 0.5 * (P - P[:, pidx])
    # Check Hermiticity: for exact gauge at Q=0, Pa is Hermitian!
    K0 = g_eV_nm2 * Pa  # >0 is attractive

    if Lambda_ph_eV is None:
        kF_eq = float(np.sqrt(np.mean(fs["r"] ** 2)))
        Lambda_ph_eV = math.sqrt(2.0) * (HBAR_VS * 1e-3) * kF_eq  # Omega_0 in eV

    # Static dimensionless matrix (ignoring delta_k)
    sw = np.sqrt(wk)
    M0 = (sw[:, None] * K0) * sw[None, :]
    M0 = 0.5 * (M0 + M0.conj().T)
    res = {"Lambda_ph_meV": Lambda_ph_eV * 1e3, "irreps": {}}

    if fs["c3_idx"] is not None:
        for m in (0, 1, -1):
            Mm, _ = _c3_project_matrix(M0, fs["c3_idx"], m)
            lam0 = float(np.linalg.eigvalsh(0.5 * (Mm + Mm.conj().T))[-1])
            res["irreps"][str(m)] = {"lambda0": lam0}
    else:
        lam0 = float(np.linalg.eigvalsh(M0)[-1])
        res["irreps"]["all"] = {"lambda0": lam0}

    # Exact static Tc with trigonal-warping pair-breaking digamma susceptibility
    # Note: K0 * diag(wk * chi(T)) is similar to diag(sqrt(wk*chi)) * K0 * diag(sqrt(wk*chi)) (Hermitian since chi>0!)
    def max_ev(logT):
        T = math.exp(logT)
        chi = np.real(
            digamma(0.5 + (Lambda_ph_eV + 1j * dl) / (2.0 * math.pi * T))
            - digamma(0.5 + 1j * dl / (2.0 * math.pi * T))
        )
        chi = np.maximum(chi, 0.0)
        sc = np.sqrt(wk * chi)
        MT = (sc[:, None] * K0) * sc[None, :]
        MT = 0.5 * (MT + MT.conj().T)
        return float(np.linalg.eigvalsh(MT)[-1]) - 1.0

    # Per-irrep Tc if C3 exists
    best_Tc = 0.0
    best_m = None
    if fs["c3_idx"] is not None:
        for m in (0, 1, -1):
            # project K0 * wk once? Since chi is C3-invariant, project diag(sqrt(wk*chi)) * K0 * diag(sqrt(wk*chi))!
            def ev_m(logT, mm=m):
                T = math.exp(logT)
                chi = np.maximum(np.real(
                    digamma(0.5 + (Lambda_ph_eV + 1j * dl) / (2.0 * math.pi * T))
                    - digamma(0.5 + 1j * dl / (2.0 * math.pi * T))
                ), 0.0)
                sc = np.sqrt(wk * chi)
                MT = (sc[:, None] * K0) * sc[None, :]
                Mm, _ = _c3_project_matrix(MT, fs["c3_idx"], mm)
                return float(np.linalg.eigvalsh(0.5 * (Mm + Mm.conj().T))[-1]) - 1.0
            f_lo = ev_m(math.log(T_min))
            if f_lo < 0.0:
                tc = 0.0
            elif ev_m(math.log(T_max)) > 0.0:
                tc = T_max
            else:
                tc = math.exp(brentq(ev_m, math.log(T_min), math.log(T_max), xtol=1e-3, rtol=1e-3))
            res["irreps"][str(m)]["Tc_meV"] = tc * 1e3
            res["irreps"][str(m)]["ev_at_Tmin"] = f_lo + 1.0
            if tc > best_Tc:
                best_Tc = tc
                best_m = str(m)
    else:
        f_lo = max_ev(math.log(T_min))
        if f_lo < 0.0:
            best_Tc = 0.0
        elif max_ev(math.log(T_max)) > 0.0:
            best_Tc = T_max
        else:
            best_Tc = math.exp(brentq(max_ev, math.log(T_min), math.log(T_max), xtol=1e-3, rtol=1e-3))
        best_m = "all"
        res["irreps"]["all"]["Tc_meV"] = best_Tc * 1e3
        res["irreps"]["all"]["ev_at_Tmin"] = f_lo + 1.0

    res["Tc_best_meV"] = best_Tc * 1e3
    res["Tc_best_mK"] = best_Tc * 1.160451812e7
    res["best_irrep"] = best_m
    return res


def dynamical_phonon_lge_realistic(fs, g_eV_nm2, T_eV, m_irrep=None, Lambda_over_O0=5.5,
                                   with_Z=False, n_omega_cap=300, use_exact_delta=True):
    """Solve full (k, omega_n) dynamical acoustic-phonon LGE on realistic FS!
    Returns the leading eigenvalue. Unity is the linearized instability criterion.
    Uses C3 projection (reduces k-dim 3x) and even-frequency parity (reduces omega-dim 2x).
    """
    kx, ky, wk, dl = fs["kx"], fs["ky"], fs["wk"], fs["delta_eV"]
    pidx = fs["pair_idx"]
    N = fs["n_pts"]
    vs_hbar_eV = HBAR_VS * 1e-3
    qx = kx[:, None] - kx[None, :]
    qy = ky[:, None] - ky[None, :]
    q2 = qx * qx + qy * qy
    w_ph2 = (vs_hbar_eV ** 2) * q2  # omega_q^2 in eV^2

    Fp = fs["u_p"].conj() @ fs["u_p"].T
    Fm = fs["u_m"].conj() @ fs["u_m"].T
    P_dir = Fp * Fm
    P_exc = Fp[:, pidx] * Fm[:, pidx]
    w_ph2_exc = w_ph2[:, pidx]

    kF_eq = float(np.sqrt(np.mean(fs["r"] ** 2)))
    O0 = math.sqrt(2.0) * vs_hbar_eV * kF_eq
    Lambda = Lambda_over_O0 * O0

    Nh = min(max(int(math.ceil(Lambda / (2.0 * math.pi * T_eV))), 20), n_omega_cap)
    wn = (2.0 * np.arange(Nh, dtype=np.float64) + 1.0) * math.pi * T_eV  # positive Matsubara (eV)

    # Normal-state Z_j(wn) if requested
    if with_Z:
        absF2 = np.abs(Fp) ** 2
        Z = np.ones((Nh, N), dtype=np.float64)
        # Precompute V_nor(nu) for unique |i-j| and i+j
        nu_d = (2.0 * np.arange(Nh, dtype=np.float64)) * math.pi * T_eV
        nu_s = (2.0 * np.arange(2 * Nh - 1, dtype=np.float64) + 2.0) * math.pi * T_eV
        # Evaluate vn(nu, i) = sum_j wk_j * g * w_ph2[i,j]/(w_ph2[i,j]+nu^2) * |F[i,j]|^2
        def vn_table(nus):
            out = np.zeros((len(nus), N), dtype=np.float64)
            w_eff = (g_eV_nm2 * absF2) * wk[None, :]
            for idx_n, nu in enumerate(nus):
                if nu == 0.0:
                    kern = np.where(w_ph2 > 0.0, 1.0, 1.0)
                else:
                    kern = w_ph2 / (w_ph2 + nu * nu)
                out[idx_n] = w_eff @ np.ones(N) if nu == 0.0 else np.sum(w_eff * kern, axis=1)
            return out
        vnt_d = vn_table(nu_d)
        vnt_s = vn_table(nu_s)
        for i in range(Nh):
            s = np.zeros(N)
            for j in range(Nh):
                s += vnt_d[abs(i - j)] - vnt_s[i + j]
            Z[i] = 1.0 + (math.pi * T_eV / wn[i]) * s
    else:
        Z = np.ones((Nh, N), dtype=np.float64)

    # Cooper weight per (omega_n, k): Re[pi*T / (Z*wn + i*delta)]
    if use_exact_delta:
        chi_wk = math.pi * T_eV * (Z * wn[:, None]) / ((Z * wn[:, None]) ** 2 + dl[None, :] ** 2) * wk[None, :]
    else:
        chi_wk = math.pi * T_eV / (Z * wn[:, None]) * wk[None, :]

    # C3 reduction: project pairing matrices at each unique bosonic frequency nu onto irrep m!
    # V_tilde(nu) = 0.5 * g * (V(nu)*P_dir - V_exc(nu)*P_exc)
    use_c3 = (m_irrep is not None) and (fs["c3_idx"] is not None)
    if use_c3:
        _, P_c3 = _c3_project_matrix(np.zeros((N, N)), fs["c3_idx"], m_irrep)
        M = P_c3.shape[1]
        # chi_wk is C3-invariant -> P_c3^H diag(chi_wk) P_c3 = diag(chi_rep)
        chi_m = np.zeros((Nh, M), dtype=np.float64)
        for col in range(M):
            rep = int(np.argmax(np.abs(P_c3[:, col])))
            chi_m[:, col] = chi_wk[:, rep]
    else:
        M = N
        P_c3 = None
        chi_m = chi_wk

    def build_V_block(nu):
        if nu == 0.0:
            V = 0.5 * g_eV_nm2 * (P_dir - P_exc)
        else:
            nu2 = nu * nu
            kd = np.where(w_ph2 > 0.0, w_ph2 / (w_ph2 + nu2), 0.0)
            ke = np.where(w_ph2_exc > 0.0, w_ph2_exc / (w_ph2_exc + nu2), 0.0)
            V = 0.5 * g_eV_nm2 * (kd * P_dir - ke * P_exc)
        if use_c3:
            V = P_c3.conj().T @ V @ P_c3
        return 0.5 * (V + V.conj().T)

    nu_d = (2.0 * np.arange(Nh, dtype=np.float64)) * math.pi * T_eV
    nu_s = (2.0 * np.arange(2 * Nh - 1, dtype=np.float64) + 2.0) * math.pi * T_eV
    Vd = np.stack([build_V_block(nu) for nu in nu_d], axis=0)  # (Nh, M, M)
    Vs = np.stack([build_V_block(nu) for nu in nu_s], axis=0)  # (2*Nh-1, M, M)

    # Hermitian similarity transform: S = sqrt(chi_m) -> apply S * (Vd+Vs) * S via FFT over frequency!
    S = np.sqrt(np.maximum(chi_m, 0.0))  # (Nh, M)
    dim = Nh * M
    Lfft = 1 << int(math.ceil(math.log2(2 * Nh)))
    # Precompute FFT of Vd and Vs along axis 0
    ct = np.zeros((Lfft, M, M), dtype=np.complex128)
    ct[:Nh] = Vd
    ct[Lfft - Nh + 1:] = Vd[Nh - 1:0:-1]
    fft_t = np.fft.fft(ct, axis=0)

    ch = np.zeros((Lfft, M, M), dtype=np.complex128)
    ch[:Nh] = Vs[Nh - 1:2 * Nh - 1]
    ch[Lfft - Nh + 1:] = Vs[:Nh - 1]
    fft_h = np.fft.fft(ch, axis=0)

    def matvec(z):
        Y = (S * z.reshape(Nh, M))  # (Nh, M)
        Yp = np.zeros((Lfft, M), dtype=np.complex128)
        Yp[:Nh] = Y
        fy = np.fft.fft(Yp, axis=0)
        rt = np.fft.ifft(np.einsum("fij,fj->fi", fft_t, fy), axis=0)[:Nh]
        Yr = np.zeros((Lfft, M), dtype=np.complex128)
        Yr[:Nh] = Y[::-1]
        fyr = np.fft.fft(Yr, axis=0)
        rh = np.fft.ifft(np.einsum("fij,fj->fi", fft_h, fyr), axis=0)[:Nh]
        return (S * (rt + rh)).ravel()

    op = LinearOperator((dim, dim), matvec=matvec, dtype=np.complex128)
    vals = eigsh(op, k=1, which="LA", tol=1e-6, maxiter=250, return_eigenvectors=False)
    return float(vals[0]), {"Nh": Nh, "M": M, "Lambda_actual_over_O0": float(wn[-1] / O0), "O0_meV": O0 * 1e3}


# ---------------------------------------------------------------------------
# Tier 4: Static RPA-screened Coulomb (Kohn-Luttinger) cross-check
# ---------------------------------------------------------------------------

def rpa_kl_static(fs, n_layers, u_layers, mu_eV, eps=5.0, d_M=30.0,
                  n_rin=28, n_rout=10, n_th=18, tau=-1.0,
                  include_g2=True, include_g3=True, include_g4=True, include_delta=True):
    """Static RPA-screened Coulomb pairing eigenvalue lambda_KL (attractive > 0) per C3 irrep.
    Uses single-flavor static Lindhard bubble Pi(0, q) with full Bloch form factors (intraband active band).
    Note: V_q = 2*pi*e^2/(eps*q) * tanh(q*d_M), with e^2/(4*pi*eps0) = 1.439964 eV*nm -> 2*pi*e^2 = 9.04756 eV*nm.
    """
    from swmc_hartree import make_polar_kgrid
    kx, ky, wk = fs["kx"], fs["ky"], fs["wk"]
    pidx = fs["pair_idx"]
    N = fs["n_pts"]
    e2_2pi = 2.0 * math.pi * 1.4399645  # eV * nm (in CGS-equivalent 2*pi*e^2/(4*pi*eps0))

    # Build static polarization grid for active band around EF (0 < k < 0.75 nm^-1)
    kpx, kpy, wkp = make_polar_kgrid(0.55, n_rin, 0.80, n_rout, n_th, c3_reduce=False)
    Hp = build_H_batch(kpx, kpy, n_layers, u_layers, tau, include_g2, include_g3, include_g4, include_delta)
    ev_p, ec_p = np.linalg.eigh(Hp)
    ek_p = ev_p[:, n_layers] - mu_eV
    uk_p = ec_p[:, :, n_layers]
    T_pol = 0.0005  # 0.5 meV smoothing for Lindhard numerical stability
    fk_p = 1.0 / (np.exp(np.clip(ek_p / T_pol, -60.0, 60.0)) + 1.0)
    # Also compute q-list needed on FS: all unique pairs (kx_i - kx_j, ky_i - ky_j) -> exploit batching
    # For speed, compute Pi(q) on a polar q-grid (r_q up to 2*max_r + 0.05) and interpolate!
    qmax = 2.0 * fs["max_r"] + 0.05
    qrs = np.linspace(0.0, qmax, 18)
    # Compute C3-symmetric radial Pi(q) (average over 3 angles or evaluate exact on (qr, qth))
    # For single-flavor active band, compute exact Pi on (qr, 6 angles in [0, pi/3] with C6 invariance since Pi(q)=Pi(-q) and C3!)
    qths = np.linspace(0.0, math.pi / 3.0, 6, endpoint=False)
    # Precompute reference FS-shell points for efficiency (keep states with |ek_p| < 0.08 eV)
    act = np.abs(ek_p) < 0.10
    kpx_a, kpy_a, wkp_a, ek_a, fk_a, uk_a = kpx[act], kpy[act], wkp[act], ek_p[act], fk_p[act], uk_p[act]

    # Exact q=0 limit: Pi(0,0) = rho_0 (using exact FS rho_pair!)
    Pi_grid = np.zeros((len(qrs), len(qths)), dtype=np.float64)
    Pi_grid[0, :] = fs["rho_pair"]
    for ir in range(1, len(qrs)):
        qr = qrs[ir]
        for it, qt in enumerate(qths):
            qx, qy = qr * math.cos(qt), qr * math.sin(qt)
            Hq = build_H_batch(kpx_a + qx, kpy_a + qy, n_layers, u_layers, tau, include_g2, include_g3, include_g4, include_delta)
            ev_q, ec_q = np.linalg.eigh(Hq)
            ek_q = ev_q[:, n_layers] - mu_eV
            uk_q = ec_q[:, :, n_layers]
            fk_q = 1.0 / (np.exp(np.clip(ek_q / T_pol, -60.0, 60.0)) + 1.0)
            ov2 = np.abs(np.sum(uk_a.conj() * uk_q, axis=1)) ** 2
            de = ek_q - ek_a
            df = fk_a - fk_q
            # Guard de -> 0 using -df/dE
            small = np.abs(de) < 1e-6
            ratio = np.empty_like(de)
            ratio[~small] = df[~small] / de[~small]
            ratio[small] = fk_a[small] * (1.0 - fk_a[small]) / T_pol
            Pi_grid[ir, it] = float(np.sum(wkp_a * ov2 * ratio))

    # Interpolate Pi(q) for all FS pairs (kx_i - kx_j, ky_i - ky_j)
    dqx = kx[:, None] - kx[None, :]
    dqy = ky[:, None] - ky[None, :]
    qabs = np.hypot(dqx, dqy)
    qang = np.mod(np.arctan2(dqy, dqx), math.pi / 3.0)
    # Bilinear interpolation (periodic in qang mod pi/3)
    drq = qrs[1] - qrs[0]
    dqt = math.pi / 3.0 / len(qths)
    fr = np.clip(qabs / drq, 0.0, len(qrs) - 1.00001)
    ir0 = fr.astype(np.int64); tr = fr - ir0
    ft = qang / dqt
    it0 = np.floor(ft).astype(np.int64) % len(qths)
    it1 = (it0 + 1) % len(qths)
    tt = ft - np.floor(ft)
    Pi_mat = ((1 - tr) * (1 - tt) * Pi_grid[ir0, it0] + tr * (1 - tt) * Pi_grid[ir0 + 1, it0]
              + (1 - tr) * tt * Pi_grid[ir0, it1] + tr * tt * Pi_grid[ir0 + 1, it1])

    # Bare gated Coulomb V_q
    Vq = np.where(qabs > 1e-9, e2_2pi / (eps * np.maximum(qabs, 1e-9)) * np.tanh(qabs * d_M), e2_2pi * d_M / eps)
    W = Vq / (1.0 + Vq * np.maximum(Pi_mat, 0.0))

    # Pairing kernel in convention V_pair > 0 attractive => -W * F_p * F_m!
    Fp = fs["u_p"].conj() @ fs["u_p"].T
    Fm = fs["u_m"].conj() @ fs["u_m"].T
    P = Fp * Fm
    K_kl = -0.5 * (W * P - W[:, pidx] * P[:, pidx])
    sw = np.sqrt(wk)
    M0 = (sw[:, None] * K_kl) * sw[None, :]
    M0 = 0.5 * (M0 + M0.conj().T)

    out = {"Pi0": float(Pi_grid[0, 0]), "Pi_2kF_avg": float(np.mean(Pi_grid[-1])), "irreps": {}}
    if fs["c3_idx"] is not None:
        for m in (0, 1, -1):
            Mm, _ = _c3_project_matrix(M0, fs["c3_idx"], m)
            lam = float(np.linalg.eigvalsh(0.5 * (Mm + Mm.conj().T))[-1])
            out["irreps"][str(m)] = lam
        best_m = max(out["irreps"], key=lambda k: out["irreps"][k])
        out["lambda_best"] = out["irreps"][best_m]
        out["best_irrep"] = best_m
    else:
        lam = float(np.linalg.eigvalsh(M0)[-1])
        out["irreps"]["all"] = lam
        out["lambda_best"] = lam
        out["best_irrep"] = "all"
    return out
