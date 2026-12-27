#!/usr/bin/env python3
"""Vectorized 2n x 2n rhombohedral graphene SWMc continuum model with:
- Exact analytic velocity matrices H_x, H_y
- Exact gauge-invariant Kubo Berry curvature Omega_xy(k) & quantum metric Tr g(k)
- Self-consistent layer-resolved dual-gate Hartree screening (4-flavor valence-band
  background + 1-flavor quarter-metal doped carriers n_e)
- Optional ablation flags: include_g2, include_g3 (trigonal warping), include_g4, include_delta
- Chiral one-surface trial-state geometry

Conventions (matching Ghazaryan et al. PRB 107, 104502 [arXiv:2211.02492] and
Chou et al. PRL 137, 026001 [arXiv:2512.23790] Fig. S2):
  a = 0.246 nm, g0 = 3.1, g1 = 0.38, g2 = -0.015, g3 = -0.29, g4 = -0.141, delta = 0.0105 eV
  tau = -1, u_l >= u_{l+1} (positive D0 drives active conduction-band electrons to layer l = 0 [A_1], gives B(k) > 0; opposite valence surface is l = n-1)
  d_il = 0.335 nm, e / eps0 = 18.095128 V nm
"""
import math
import numpy as np

# Physical & SWMc constants
A_GRAPHENE = 0.246  # nm
GAMMA0 = 3.1        # eV
GAMMA1 = 0.38       # eV
GAMMA2 = -0.015     # eV
GAMMA3 = -0.29      # eV
GAMMA4 = -0.141     # eV
DELTA_ONSITE = 0.0105  # eV
D_IL = 0.335        # nm (interlayer distance)
E_OVER_EPS0 = 18.095128246  # V * nm (e / epsilon_0 in SI converted to V*nm^2 / nm = V*nm)
HBAR_VS = 13.16423913  # meV * nm (v_s = 2e6 cm/s)
G0_PH = 0.474       # eV * nm^2 (from arXiv:2512.23790)


def build_velocity_matrices(n, tau=-1.0, include_g3=True, include_g4=True):
    v0 = math.sqrt(3.0) / 2.0 * A_GRAPHENE * GAMMA0
    v3 = math.sqrt(3.0) / 2.0 * A_GRAPHENE * GAMMA3 if include_g3 else 0.0
    v4 = math.sqrt(3.0) / 2.0 * A_GRAPHENE * GAMMA4 if include_g4 else 0.0
    Hx = np.zeros((2 * n, 2 * n), dtype=np.complex128)
    Hy = np.zeros((2 * n, 2 * n), dtype=np.complex128)
    for l in range(n):
        Hx[2 * l, 2 * l + 1] = v0 * tau
        Hx[2 * l + 1, 2 * l] = v0 * tau
        Hy[2 * l, 2 * l + 1] = -1j * v0
        Hy[2 * l + 1, 2 * l] = 1j * v0
        if l < n - 1:
            Hx[2 * l, 2 * (l + 1)] = v4 * tau
            Hx[2 * l, 2 * (l + 1) + 1] = v3 * tau
            Hx[2 * l + 1, 2 * (l + 1) + 1] = v4 * tau
            Hx[2 * (l + 1):2 * (l + 1) + 2, 2 * l:2 * l + 2] = Hx[2 * l:2 * l + 2, 2 * (l + 1):2 * (l + 1) + 2].conj().T
            Hy[2 * l, 2 * (l + 1)] = -1j * v4
            Hy[2 * l, 2 * (l + 1) + 1] = 1j * v3
            Hy[2 * l + 1, 2 * (l + 1) + 1] = -1j * v4
            Hy[2 * (l + 1):2 * (l + 1) + 2, 2 * l:2 * l + 2] = Hy[2 * l:2 * l + 2, 2 * (l + 1):2 * (l + 1) + 2].conj().T
    return Hx, Hy


def build_H_batch(kx, ky, n, u_layers, tau=-1.0,
                  include_g2=True, include_g3=True, include_g4=True, include_delta=True):
    """Build (M, 2n, 2n) Hermitian SWMc Hamiltonians for flattened arrays kx, ky (nm^-1)."""
    kx = np.asarray(kx, dtype=np.float64).ravel()
    ky = np.asarray(ky, dtype=np.float64).ravel()
    M = kx.shape[0]
    v0 = math.sqrt(3.0) / 2.0 * A_GRAPHENE * GAMMA0
    v3 = math.sqrt(3.0) / 2.0 * A_GRAPHENE * GAMMA3 if include_g3 else 0.0
    v4 = math.sqrt(3.0) / 2.0 * A_GRAPHENE * GAMMA4 if include_g4 else 0.0
    g2 = GAMMA2 if include_g2 else 0.0
    dl = DELTA_ONSITE if include_delta else 0.0

    pi = tau * kx + 1j * ky
    pic = np.conj(pi)
    H = np.zeros((M, 2 * n, 2 * n), dtype=np.complex128)
    for l in range(n):
        ul = float(u_layers[l])
        H[:, 2 * l, 2 * l] = ul + (0.0 if l == 0 else dl)
        H[:, 2 * l + 1, 2 * l + 1] = ul + (0.0 if l == n - 1 else dl)
        H[:, 2 * l, 2 * l + 1] = v0 * pic
        H[:, 2 * l + 1, 2 * l] = v0 * pi
        if l < n - 1:
            H[:, 2 * l, 2 * (l + 1)] = v4 * pic
            H[:, 2 * l, 2 * (l + 1) + 1] = v3 * pi
            H[:, 2 * l + 1, 2 * (l + 1)] = GAMMA1
            H[:, 2 * l + 1, 2 * (l + 1) + 1] = v4 * pic
            H[:, 2 * (l + 1), 2 * l] = v4 * pi
            H[:, 2 * (l + 1) + 1, 2 * l] = v3 * pic
            H[:, 2 * (l + 1), 2 * l + 1] = GAMMA1
            H[:, 2 * (l + 1) + 1, 2 * l + 1] = v4 * pi
        if l < n - 2 and g2 != 0.0:
            H[:, 2 * l, 2 * (l + 2) + 1] = 0.5 * g2
            H[:, 2 * (l + 2) + 1, 2 * l] = 0.5 * g2
    return H


def linear_u(n, Vz_eV):
    """Linear layer potential u_l = Vz * ((n-1)/2 - l), so u_0 - u_{n-1} = (n-1)*Vz."""
    ls = np.arange(n, dtype=np.float64)
    return Vz_eV * ((n - 1) / 2.0 - ls)


def band_observables(kx, ky, n, u_layers, band_idx=None, tau=-1.0,
                     include_g2=True, include_g3=True, include_g4=True, include_delta=True):
    """Return E, Omega_xy, Tr_g, vx, vy, u_vec, surf_bot, surf_top for active band (default lowest CB = n)."""
    if band_idx is None:
        band_idx = n
    H = build_H_batch(kx, ky, n, u_layers, tau, include_g2, include_g3, include_g4, include_delta)
    evals, evecs = np.linalg.eigh(H)
    Hx, Hy = build_velocity_matrices(n, tau, include_g3, include_g4)
    ec = evals[:, band_idx]
    u = evecs[:, :, band_idx]  # (M, 2n)
    Hxu = u @ Hx.T
    Hyu = u @ Hy.T
    vx_all = np.einsum("mij,mi->mj", evecs.conj(), Hxu)
    vy_all = np.einsum("mij,mi->mj", evecs.conj(), Hyu)
    vx = vx_all[:, band_idx].real
    vy = vy_all[:, band_idx].real
    dE = ec[:, None] - evals
    # Guard accidental degeneracy
    dE[:, band_idx] = np.inf
    tiny = np.abs(dE) < 1e-10
    dE[tiny] = np.inf
    Om = -2.0 * np.imag(np.sum(np.conj(vx_all) * vy_all / (dE * dE), axis=1))
    Trg = np.sum((np.abs(vx_all) ** 2 + np.abs(vy_all) ** 2) / (dE * dE), axis=1)
    p = np.abs(u) ** 2
    surf_top = p[:, 0] + p[:, 1]
    surf_bot = p[:, 2 * (n - 1)] + p[:, 2 * (n - 1) + 1]
    return ec, Om, Trg, vx, vy, u, surf_bot, surf_top


def make_polar_kgrid(k_inner=0.65, n_rin=65, k_cut=1.6, n_rout=25, n_th=24, c3_reduce=True, fold_angles=False):
    """Polar quadrature grid exploiting C3 symmetry (theta in [0, 2pi/3) with factor 3).
    Returns kx, ky, wk where wk satisfies sum_k wk * 1 = area / (2pi)^2 in nm^-2.
    """
    # Inner region [0, k_inner] Gauss-Legendre, outer region [k_inner, k_cut] Gauss-Legendre
    x1, w1 = np.polynomial.legendre.leggauss(n_rin)
    r1 = 0.5 * k_inner * (x1 + 1.0)
    wr1 = 0.5 * k_inner * w1
    x2, w2 = np.polynomial.legendre.leggauss(n_rout)
    r2 = k_inner + 0.5 * (k_cut - k_inner) * (x2 + 1.0)
    wr2 = 0.5 * (k_cut - k_inner) * w2
    rs = np.concatenate([r1, r2])
    wrs = np.concatenate([wr1, wr2])

    period = (2.0 * math.pi / 3.0) if c3_reduce else (2.0 * math.pi)
    mult = 3.0 if c3_reduce else 1.0
    th = np.linspace(0.0, period, n_th, endpoint=False) + 0.5 * period / n_th
    dth = period / n_th
    # Optional speedup for repeated field runs only. H(kx,-ky)=H(kx,ky)*
    # and C3 leave energies and layer probabilities unchanged. The second
    # half of this midpoint grid is a reflected copy of the first half.
    if fold_angles:
        if n_th % 2:
            raise ValueError("fold_angles requires an even number of angular nodes")
        th = th[:n_th // 2]
        mult *= 2

    RR, TT = np.meshgrid(rs, th, indexing="ij")
    WR, _ = np.meshgrid(wrs, th, indexing="ij")
    kx = (RR * np.cos(TT)).ravel()
    ky = (RR * np.sin(TT)).ravel()
    wk = (mult * RR * WR * dth / (2.0 * math.pi) ** 2).ravel()
    return kx, ky, wk


def layer_densities_from_u(n, u_layers, kx, ky, wk, n_e_nm2, T_eV=0.0005,
                           tau=-1.0, include_g2=True, include_g3=True, include_g4=True, include_delta=True):
    """Compute layer electron density n_m (nm^-2) relative to neutrality filling 1/2 per state:
    1 flavor doped to +n_e (QM), 3 flavors held at charge neutrality (0).
    Uses fast closed-form or bisection Fermi-Dirac chemical potentials.
    """
    H = build_H_batch(kx, ky, n, u_layers, tau, include_g2, include_g3, include_g4, include_delta)
    evals, evecs = np.linalg.eigh(H)  # (M, 2n), (M, 2n, 2n)
    # Layer weights: shape (M, 2n, n)
    p = np.abs(evecs) ** 2
    lw = p[:, 0::2, :] + p[:, 1::2, :]  # (M, n, 2n)

    def find_mu(target_ne):
        # target_ne = sum_{k, alpha} wk * (f(E - mu) - 0.5)
        e_min, e_max = float(evals[:, max(0, n - 2)].min()) - 0.05, float(evals[:, min(2 * n - 1, n + 1)].max()) + 0.05
        # Neutrality baseline: filled valence bands (0..n-1) give sum wk * (n - n) = 0
        # Evaluate excess above n filled bands:
        def excess(mu):
            x = np.clip((evals - mu) / T_eV, -60.0, 60.0)
            f = 1.0 / (np.exp(x) + 1.0)
            return float(np.sum(wk[:, None] * (f - 0.5))) - target_ne

        lo, hi = e_min, e_max
        while excess(lo) > 0:
            lo -= 0.1
        while excess(hi) < 0:
            hi += 0.1
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if excess(mid) > 0:
                hi = mid
            else:
                lo = mid
            if hi - lo < 1e-8:
                break
        return 0.5 * (lo + hi)

    mu_qm = find_mu(n_e_nm2)
    mu_cn = find_mu(0.0)
    f_qm = 1.0 / (np.exp(np.clip((evals - mu_qm) / T_eV, -60.0, 60.0)) + 1.0)
    f_cn = 1.0 / (np.exp(np.clip((evals - mu_cn) / T_eV, -60.0, 60.0)) + 1.0)
    # Total per-layer excess relative to uniform 0.5 per orbital (4 flavors => -2.0)
    occ = f_qm + 3.0 * f_cn - 2.0  # (M, 2n)
    # n_m = sum_{k, a} wk * occ_{k,a} * lw_{k, m, a}
    n_m = np.einsum("m,ma,mia->i", wk, occ, lw)
    cb_min = float(evals[:, n].min())
    vb_max = float(evals[:, n - 1].max())
    return n_m, mu_qm, mu_cn, cb_min, vb_max


def solve_hartree(n, D0_V_nm, n_e_nm2, eps_r=4.0, T_eV=0.001, k_cut=1.6,
                  n_rin=45, n_rout=18, n_th=18, max_iter=80, tol=1e-5, mix=0.25,
                  include_g2=True, include_g3=True, include_g4=True, include_delta=True,
                  fold_angles=False):
    """Self-consistent layer-resolved dual-gate Hartree potential u_l (eV) with zero mean.
    D0_V_nm = D / eps0 > 0 drives electrons to layer n-1 (so u_0 > u_{n-1}).
    Subtracts the D0=0, n_e=0 intrinsic background density n_m^(0).
    """
    kx, ky, wk = make_polar_kgrid(0.65, n_rin, k_cut, n_rout, n_th, c3_reduce=True,
                                 fold_angles=fold_angles)
    # Reference background at D0=0, n_e=0 (symmetric by inversion -> average u and reversed u)
    u0 = np.zeros(n, dtype=np.float64)
    n0, _, _, _, _ = layer_densities_from_u(n, u0, kx, ky, wk, 0.0, T_eV,
                                            include_g2=include_g2, include_g3=include_g3,
                                            include_g4=include_g4, include_delta=include_delta)
    n0 = 0.5 * (n0 + n0[::-1])

    def u_from_dn(dn):
        u = np.zeros(n, dtype=np.float64)
        for l in range(n - 1):
            # Signed electric field between layer l and l+1 in V/nm
            # Negative D0 pushes electrons to l=n-1 (u_{l+1} - u_l < 0).
            # Accumulated electrons on layers > l give positive field opposing -D0.
            charge_diff = float(np.sum(dn[l + 1:]) - np.sum(dn[:l + 1]))
            E_V_nm = (-D0_V_nm + 0.5 * E_OVER_EPS0 * charge_diff) / eps_r
            u[l + 1] = u[l] + D_IL * E_V_nm
        u -= np.mean(u)
        return u

    # Initial guess: damped linear potential
    u = linear_u(n, D_IL * D0_V_nm / (eps_r * (1.0 + 0.15 * n)))
    res = np.inf
    mu_qm = mu_cn = cb_min = vb_max = 0.0
    dn = np.zeros(n)
    alpha = mix
    # Simple Anderson(m=4) acceleration for 3-5x faster convergence at large n
    hist_u, hist_f = [], []
    for it in range(max_iter):
        nm, mu_qm, mu_cn, cb_min, vb_max = layer_densities_from_u(
            n, u, kx, ky, wk, n_e_nm2, T_eV,
            include_g2=include_g2, include_g3=include_g3,
            include_g4=include_g4, include_delta=include_delta
        )
        dn = nm - n0
        u_new = u_from_dn(dn)
        f = u_new - u
        res = float(np.max(np.abs(f)))
        if res < tol:
            u = u_new
            break
        hist_u.append(u.copy())
        hist_f.append(f.copy())
        if len(hist_u) > 5:
            hist_u.pop(0)
            hist_f.pop(0)
        if len(hist_u) >= 2:
            k = len(hist_u) - 1
            dF = np.column_stack([hist_f[j + 1] - hist_f[j] for j in range(k)])
            dU = np.column_stack([hist_u[j + 1] - hist_u[j] for j in range(k)])
            try:
                coeff, *_ = np.linalg.lstsq(dF, hist_f[-1], rcond=1e-10)
                u_aa = hist_u[-1] - dU @ coeff + alpha * (hist_f[-1] - dF @ coeff)
                if np.max(np.abs(u_aa - u)) < 0.15:
                    u = u_aa
                else:
                    u = u + alpha * f
            except Exception:
                u = u + alpha * f
        else:
            u = u + alpha * f
        u -= np.mean(u)
    # Indirect gap on the sampled grid. Keep the legacy JSON key below.
    # This screen does not test stability of the imposed flavor polarization.
    gap_dir = cb_min - vb_max
    V_drop_eV = float(u[0] - u[-1])
    V_eff_per_layer_meV = V_drop_eV / max(n - 1, 1) * 1e3
    return {
        "u_eV": u,
        "dn_nm2": dn,
        "mu_qm_eV": float(mu_qm),
        "mu_cn_eV": float(mu_cn),
        "cb_min_eV": float(cb_min),
        "vb_max_eV": float(vb_max),
        "direct_gap_meV": float(gap_dir * 1e3),
        "ef_minus_vb_meV": float((mu_qm - vb_max) * 1e3),
        "V_outer_meV": float(V_drop_eV * 1e3),
        "V_avg_per_layer_meV": float(V_eff_per_layer_meV),
        "V_surf_meV": float((u[-2] - u[-1]) * 1e3),  # opposite valence-side surface drop (active CB top surface is u[0]-u[1])
        "converged": bool(res < tol),
        "residual_eV": float(res),
        "iters": it + 1,
    }


def chiral_analytic_Bk2(n, r):
    """Geometry of the normalized one-surface ansatz (r*exp(-i phi))^l.

    This truncated trial state need not be an eigenvector for a finite
    stack. For n=None use the normalizable, semi-infinite branch r<1.
    """
    u = np.asarray(r, dtype=float)**2
    if n is None:
        if np.any(u >= 1.):
            raise ValueError("The semi-infinite state requires r<1")
        return 2. * u / (1. - u)**2
    if n < 1:
        raise ValueError("Expected a positive layer number")
    layers = np.arange(n)
    # Scale by the largest term to avoid overflow. The value at r=1
    # follows directly from uniform weights, without differentiation.
    log_w = np.log(np.maximum(u[..., None], 1.e-300)) * layers
    w = np.exp(log_w - log_w.max(axis=-1, keepdims=True))
    w /= w.sum(axis=-1, keepdims=True)
    mean = (w * layers).sum(axis=-1, keepdims=True)
    var = (w * (layers - mean)**2).sum(axis=-1)
    return np.where(u == 0, 0., 2. * var)


if __name__ == "__main__":
    import time
    t0 = time.time()
    print("=== Hartree calibration test: n=4, 5, 6, 8, 12 ===")
    for n, D0, ne12 in [(4, 0.8, 0.52), (5, 0.8, 0.70), (6, 0.8, 0.80), (8, 0.8, 0.80), (12, 0.8, 0.80)]:
        for eps_r in ([4.0, 2.5, 1.0] if n == 4 else [4.0]):
            res = solve_hartree(n, D0, ne12 * 0.01, eps_r=eps_r, T_eV=0.001, n_rin=36, n_rout=14, n_th=12, tol=1e-5)
            print(f"n={n:2d} D0={D0} eps_r={eps_r} ne={ne12}e12: V_avg={res['V_avg_per_layer_meV']:5.2f} meV, "
                  f"V_surf={res['V_surf_meV']:5.2f} meV, V_outer={res['V_outer_meV']:6.1f} meV, "
                  f"gap={res['direct_gap_meV']:6.1f} meV, EF-VB={res['ef_minus_vb_meV']:6.1f} meV, "
                  f"conv={res['converged']} ({res['iters']} it, res={res['residual_eV']:.1e})")
            if n in (6, 8, 12):
                print("   u_l (meV):", np.round(res["u_eV"] * 1e3, 1))
                print("   dn_l/ne  :", np.round(res["dn_nm2"] / (ne12 * 0.01), 3))
    print(f"Done in {time.time() - t0:.1f}s")
