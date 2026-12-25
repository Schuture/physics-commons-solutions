#!/usr/bin/env python3
"""
Fast, exact, Li-factorized 2D periodic RCWA (Fourier Modal Method) solver
with Redheffer S-matrix propagation, complex-frequency analytic continuation
for QNM pole extraction, and comprehensive validation suite.

Geometry:
  Periodic in x with period p; invariant in y; stratified in z in [0, h];
  superstrate and substrate are air (n = 1).
  Each layer l has thickness d_l and piecewise-constant permittivity eps(x)
  defined by breakpoints 0 = x_0 < x_1 < ... < x_S = p and values eps_0..eps_{S-1},
  OR an array of eps values on a uniform x-grid (for continuous/graded layers).

Conventions:
  Units: c = 1, vacuum center wavelength lam0 = 1 => omega = 2*pi*f, f = 1 at lam0.
  Time dependence: exp(-i*omega*t).
  Forward wave in air: exp(+i*kz*z), vacuum transmission across h: t = exp(+i*omega*h).
  Group delay: tau = dphi/domega (units of lam0/c), excess DBP = (tau_av - h)*Delta_omega (rad).
"""
import numpy as np
from scipy.linalg import eig, lu_factor, lu_solve


def toeplitz_from_piecewise(breaks, vals, M):
    """
    Exact Fourier-Toeplitz matrix E[m, n] = eps_hat[m - n] for m, n in [-M, M]
    of a piecewise-constant p-periodic function with intervals [breaks[s], breaks[s+1]]
    and breaks[0] = 0, breaks[-1] = p.
    """
    p = breaks[-1] - breaks[0]
    qs = np.arange(-2 * M, 2 * M + 1)
    c = np.zeros(len(qs), dtype=np.complex128)
    b = np.asarray(breaks, dtype=np.float64)
    v = np.asarray(vals, dtype=np.complex128)
    widths = b[1:] - b[:-1]
    c[2 * M] = np.sum(v * widths) / p
    nz = qs != 0
    qn = qs[nz]
    # int_{a}^{b} exp(-i*2*pi*q*x/p) dx / p = (exp(-i*2*pi*q*a/p) - exp(-i*2*pi*q*b/p)) / (i*2*pi*q)
    # Using vectorized outer product
    xa = b[:-1] / p
    xb = b[1:] / p
    fac = (np.exp(-1j * 2.0 * np.pi * qn[:, None] * xa[None, :]) -
           np.exp(-1j * 2.0 * np.pi * qn[:, None] * xb[None, :])) / (1j * 2.0 * np.pi * qn[:, None])
    c[nz] = fac @ v
    idx = np.arange(2 * M + 1)
    return c[idx[:, None] - idx[None, :] + 2 * M]


def toeplitz_from_grid(vals, M):
    """Fourier-Toeplitz matrix from uniform grid samples of eps(x) on [0, p)."""
    vals = np.asarray(vals, dtype=np.complex128)
    N = len(vals)
    fft = np.fft.fft(vals) / N
    idx = np.arange(2 * M + 1)
    diff = idx[:, None] - idx[None, :]
    return fft[diff % N]


def sqrt_branch_phys(z, k0_real_thresh=None):
    """
    Select square root branch lambda with Im(lambda) >= 0; if Im(lambda) == 0, Re(lambda) >= 0.
    For complex omega (QNM poles in Im(omega) < 0), use sqrt_branch_qnm instead.
    """
    z_arr = np.asarray(z, dtype=np.complex128)
    is_scalar = z_arr.ndim == 0
    lam = np.sqrt(z_arr)
    flip = (lam.imag < -1e-14) | ((np.abs(lam.imag) <= 1e-14) & (lam.real < 0))
    lam = np.where(flip, -lam, lam)
    return complex(lam) if is_scalar else lam


def sqrt_branch_air_qnm(omega, kx):
    """
    Analytic continuation of kz0/omega = sqrt(1 - (kx/omega)^2) for QNM search in Im(omega) < 0.
    For propagating channels (|kx| < Re(omega)): keep Re(kz0) > 0 (outgoing radiation into Im(w)<0!).
    For evanescent channels (|kx| > Re(omega)): keep Im(kz0) > 0 (decaying!).
    """
    kz = np.sqrt((omega**2 - kx**2).astype(np.complex128))
    # Decide propagating vs evanescent by Re(omega) vs |kx|
    prop = np.abs(kx) < omega.real
    flip = np.where(prop, kz.real < 0, kz.imag < 0)
    kz[flip] = -kz[flip]
    return kz


def redheffer_star(A, B):
    """Redheffer star product of two 2x2-block S-matrices."""
    N = A[0].shape[0]
    I = np.eye(N, dtype=np.complex128)
    S11a, S12a, S21a, S22a = A
    S11b, S12b, S21b, S22b = B
    D = np.linalg.solve(I - S11b @ S22a, I)
    F = np.linalg.solve(I - S22a @ S11b, I)
    S11 = S11a + S12a @ D @ S11b @ S21a
    S12 = S12a @ D @ S12b
    S21 = S21b @ F @ S21a
    S22 = S22b + S21b @ F @ S22a @ S12b
    return (S11, S12, S21, S22)


def layer_smatrix(E, A_inv_or_none, d, kx, omega, pol, v0, qnm_mode=False):
    """
    Compute exact S-matrix of a single layer of thickness d in air reference frame.
    For TE: A_inv_or_none is unused (pass None).
    For TM: A_inv_or_none is A = toeplitz(1/eps) (Li's inverse rule uses A^{-1}).
    """
    N = len(kx)
    I = np.eye(N, dtype=np.complex128)
    Kx_n = kx / omega
    if pol == "TE":
        P = I
        Q = E - np.diag(Kx_n**2)
        PQ = Q
    elif pol == "TM":
        A = A_inv_or_none
        P = np.linalg.solve(A, I)
        Einv_K = np.linalg.solve(E, np.diag(Kx_n))
        Q = I - np.diag(Kx_n) @ Einv_K
        PQ = P @ Q
    else:
        raise ValueError(f"Unknown pol {pol}")

    evals, W = eig(PQ)
    # In RCWA with e^{-i*omega*t}, propagation is exp(+i*omega*lam*z).
    # For real omega > 0, pick Im(lam) >= 0 (or Re(lam) >= 0 if real).
    # For complex omega (QNM, Im(omega) < 0), pick Im(omega*lam) >= 0 for large |evals| (evanescent)
    # and match sign carefully for small ones.
    if not qnm_mode:
        lam = sqrt_branch_phys(evals)
    else:
        lam_k = np.sqrt((omega**2 * evals).astype(np.complex128))
        # ensure evanescent decay Im(lam_k) >= 0 (for real(lam_k^2) < 0), else Re(lam_k) >= 0
        flip = (lam_k.imag < 0) & (np.abs(lam_k.imag) >= np.abs(lam_k.real))
        lam_k[flip] = -lam_k[flip]
        lam = lam_k / omega

    V = (Q @ W) / lam[None, :]
    # Reference medium is air: W0 = I, V0 = diag(v0)
    v0_inv = 1.0 / v0
    V0inv_V = v0_inv[:, None] * V
    Al = W + V0inv_V
    Bl = W - V0inv_V
    x = np.exp(1j * omega * lam * d)
    # Avoid underflow/overflow warnings; in physical mode |x| <= 1 always.
    # Exact non-commuting formula:
    #   S11 = (B - A X A^{-1} B X)(A - B X A^{-1} B X)^{-1}
    #   S21 = (A - B A^{-1} B) X (A - B X A^{-1} B X)^{-1}
    # Compute right-hand inverses cleanly via solve on transposes:
    # Let M = A - B X A^{-1} B X, T1 = B - A X A^{-1} B X, T2 = (A - B A^{-1} B) X
    Ainv_B = np.linalg.solve(Al, Bl)
    Ainv_B_X = Ainv_B * x[None, :]
    X_Ainv_B_X = x[:, None] * Ainv_B_X
    M = Al - Bl @ X_Ainv_B_X
    T1 = Bl - Al @ X_Ainv_B_X
    T2 = (Al - Bl @ Ainv_B) * x[None, :]
    # Solve S11 @ M = T1 => M^T @ S11^T = T1^T
    lu, piv = lu_factor(M.T)
    S11 = lu_solve((lu, piv), T1.T).T
    S21 = lu_solve((lu, piv), T2.T).T
    return (S11, S21, S21, S11)


def solve_rcwa(layers, p, M, omega, pol="TE", kx0=0.0, qnm_mode=False, return_full=False):
    """
    Solve 2D periodic dielectric stack.
    layers: list of dicts, each either:
      {"d": thickness, "breaks": [...], "eps": [...]}  (piecewise constant on [0, p])
      {"d": thickness, "eps_grid": array}              (uniform grid samples on [0, p))
      {"d": thickness, "E": E_mat, "A": A_mat}         (precomputed Toeplitz matrices)
    Returns (r0, t0) for specular order m=0 (or full S-matrix if return_full=True).
    """
    m = np.arange(-M, M + 1)
    kx = kx0 + m * (2.0 * np.pi / p)
    if qnm_mode:
        kz0 = sqrt_branch_air_qnm(omega, kx)
    else:
        kz0 = sqrt_branch_phys(omega**2 - kx**2)
    v0 = kz0 / omega
    N = 2 * M + 1
    Z = np.zeros((N, N), dtype=np.complex128)
    I = np.eye(N, dtype=np.complex128)
    S = (Z, I, I, Z)

    for lay in layers:
        d = lay["d"]
        if d <= 0:
            continue
        if "E" in lay:
            E = lay["E"]
            A = lay.get("A", None)
        elif "breaks" in lay:
            E = toeplitz_from_piecewise(lay["breaks"], lay["eps"], M)
            A = toeplitz_from_piecewise(lay["breaks"], [1.0 / e for e in lay["eps"]], M) if pol == "TM" else None
        else:
            eg = np.asarray(lay["eps_grid"], dtype=np.complex128)
            E = toeplitz_from_grid(eg, M)
            A = toeplitz_from_grid(1.0 / eg, M) if pol == "TM" else None
        Sl = layer_smatrix(E, A, d, kx, omega, pol, v0, qnm_mode=qnm_mode)
        S = redheffer_star(S, Sl)

    if return_full:
        return S, kx, kz0
    return S[0][M, M], S[2][M, M]


def precompute_layers(layers, M, pol="TE"):
    """Precompute Toeplitz matrices E (and A for TM) so frequency sweeps are fast."""
    out = []
    for lay in layers:
        d = lay["d"]
        if "E" in lay:
            out.append({"d": d, "E": lay["E"], "A": lay.get("A", None)})
        elif "breaks" in lay:
            E = toeplitz_from_piecewise(lay["breaks"], lay["eps"], M)
            A = toeplitz_from_piecewise(lay["breaks"], [1.0 / e for e in lay["eps"]], M) if pol == "TM" else None
            out.append({"d": d, "E": E, "A": A})
        else:
            eg = np.asarray(lay["eps_grid"], dtype=np.complex128)
            E = toeplitz_from_grid(eg, M)
            A = toeplitz_from_grid(1.0 / eg, M) if pol == "TM" else None
            out.append({"d": d, "E": E, "A": A})
    return out


def sweep_spectrum(layers, p, M, omegas, pol="TE", kx0=0.0):
    """Sweep real omegas, returning r1, t, r2, power balance, phase, group delay."""
    pc = precompute_layers(layers, M, pol=pol)
    n = len(omegas)
    r1 = np.empty(n, dtype=np.complex128)
    t = np.empty(n, dtype=np.complex128)
    r2 = np.empty(n, dtype=np.complex128)
    t_bwd = np.empty(n, dtype=np.complex128)
    pbal = np.empty(n, dtype=np.float64)
    pbal_diff = np.empty(n, dtype=np.float64)
    for i, w in enumerate(omegas):
        S, kx, kz0 = solve_rcwa(pc, p, M, w, pol=pol, kx0=kx0, return_full=True)
        r1[i] = S[0][M, M]
        t[i] = S[2][M, M]
        r2[i] = S[3][M, M]
        t_bwd[i] = S[1][M, M]
        prop = kz0.real > 1e-12
        wt = kz0[prop].real / kz0[M].real
        P_r = np.sum(wt * np.abs(S[0][prop, M])**2)
        P_t = np.sum(wt * np.abs(S[2][prop, M])**2)
        pbal[i] = P_r + P_t
        pbal_diff[i] = pbal[i] - (np.abs(r1[i])**2 + np.abs(t[i])**2)
    phi = np.unwrap(np.angle(t))
    tau = np.gradient(phi, omegas, edge_order=2)
    return {
        "omegas": omegas, "r1": r1, "t": t, "r2": r2, "t_bwd": t_bwd,
        "T": np.abs(t)**2, "R": np.abs(r1)**2, "phi": phi, "tau": tau,
        "power_balance": pbal, "diffraction_power": pbal_diff,
    }


def evaluate_band_metrics(spec, h, T_min=0.80, rho=0.10):
    """
    Find the longest continuous sub-band [w1, w2] in spec where:
      min T >= T_min  and  max |tau - tau_av| <= rho * tau_av
    where tau_av = (phi(w2) - phi(w1)) / (w2 - w1) is the exact integral average!
    Returns best dict maximizing (tau_av - h) * (w2 - w1).
    """
    ws = spec["omegas"]
    T = spec["T"]
    phi = spec["phi"]
    tau = spec["tau"]
    n = len(ws)
    best = {"dbp_ex": 0.0, "i1": 0, "i2": 0, "w1": 0.0, "w2": 0.0, "tau_av": 0.0, "T_min": 0.0, "ripple": 0.0}
    # Scan contiguous segments with T >= T_min (two-pointer or O(n^2) on subsegments)
    ok = T >= T_min
    i = 0
    while i < n:
        if not ok[i]:
            i += 1
            continue
        j = i
        while j < n and ok[j]:
            j += 1
        # segment [i, j-1] has T >= T_min everywhere
        # Check sub-intervals using prefix min/max? Step coarsely then refine!
        seg_len = j - i
        if seg_len >= 5:
            # First quick check on stride
            stride = max(1, seg_len // 120)
            idxs = np.arange(i, j, stride)
            if idxs[-1] != j - 1:
                idxs = np.append(idxs, j - 1)
            for a_k in range(len(idxs) - 1):
                a = idxs[a_k]
                t_hi = tau[a]
                t_lo = tau[a]
                for b_k in range(a_k + 1, len(idxs)):
                    b = idxs[b_k]
                    seg = tau[a:b + 1]
                    t_hi = float(np.max(seg))
                    t_lo = float(np.min(seg))
                    if t_lo <= 0 or t_hi / t_lo > (1.0 + rho) / (1.0 - rho) * 1.02:
                        break
                    tav = (phi[b] - phi[a]) / (ws[b] - ws[a])
                    if tav <= h:
                        continue
                    rip = max(abs(t_hi - tav), abs(t_lo - tav)) / tav
                    if rip <= rho:
                        dbp = (tav - h) * (ws[b] - ws[a])
                        if dbp > best["dbp_ex"]:
                            best = {
                                "dbp_ex": float(dbp), "i1": int(a), "i2": int(b),
                                "w1": float(ws[a]), "w2": float(ws[b]),
                                "dw": float(ws[b] - ws[a]),
                                "tau_av": float(tav),
                                "tau_av_ex": float(tav - h),
                                "T_min": float(np.min(T[a:b + 1])),
                                "ripple": float(rip),
                                "dphi": float(phi[b] - phi[a]),
                                "tau_min": t_lo, "tau_max": t_hi,
                            }
        i = j
    return best


def exact_uniform_slab(n, h, omega, pol="TE", kx0=0.0):
    """Exact analytic Fresnel/Fabry-Perot S11, S21 for uniform slab of index n, thickness h."""
    kz0 = sqrt_branch_phys(omega**2 - kx0**2)
    kz1 = sqrt_branch_phys((n * omega)**2 - kx0**2)
    if pol == "TE":
        r0 = (kz0 - kz1) / (kz0 + kz1)
    else:
        r0 = (n**2 * kz0 - kz1) / (n**2 * kz0 + kz1)
    x = np.exp(1j * kz1 * h)
    den = 1.0 - (r0**2) * (x**2)
    r = r0 * (1.0 - x**2) / den
    t = (1.0 - r0**2) * x / den
    return r, t


def run_validation():
    """Validate RCWA against exact analytic Fresnel, Bragg stack, unitarity, reciprocity, WS identity."""
    print("=== RCWA2D Validation Suite ===")
    # 1. Uniform slab (TE & TM, normal & oblique)
    for pol in ["TE", "TM"]:
        for kx0 in [0.0, 0.35 * 2 * np.pi]:
            n = 3.5; h = 0.73; p = 0.61; w = 2 * np.pi * 1.07
            lay = [{"d": h, "breaks": [0.0, p / 3, p], "eps": [n**2, n**2]}]
            r_num, t_num = solve_rcwa(lay, p, M=5, omega=w, pol=pol, kx0=kx0)
            r_ex, t_ex = exact_uniform_slab(n, h, w, pol=pol, kx0=kx0)
            err = max(abs(r_num - r_ex), abs(t_num - t_ex))
            print(f"  Uniform slab ({pol}, kx0={kx0:.3f}): max|err| = {err:.3e}")
            assert err < 1e-12

    # 2. 1D multilayer Bragg stack (TE & TM, oblique) vs exact TMM
    def tmm_stack(ds, ns, w, pol, kx0):
        Mtot = np.eye(2, dtype=np.complex128)
        kz0 = np.sqrt(w**2 - kx0**2 + 0j)
        def Y(n):
            kz = np.sqrt((n * w)**2 - kx0**2 + 0j)
            return kz / w if pol == "TE" else (n**2) * w / kz
        # Use S-matrix in 1D scalar
        r0_prev = 0.0
        # Build scalar S-matrix layer by layer in air reference
        s11, s12, s21, s22 = 0j, 1+0j, 1+0j, 0j
        for d, n in zip(ds, ns):
            kz = np.sqrt((n * w)**2 - kx0**2 + 0j)
            if pol == "TE":
                r0 = (kz0 - kz) / (kz0 + kz)
            else:
                r0 = (n**2 * kz0 - kz) / (n**2 * kz0 + kz)
            x = np.exp(1j * kz * d)
            den = 1 - r0**2 * x**2
            l11 = r0 * (1 - x**2) / den
            l21 = (1 - r0**2) * x / den
            D = 1.0 / (1.0 - l11 * s22)
            s11, s12, s21, s22 = (s11 + s12 * D * l11 * s21, s12 * D * l21,
                                  l21 * D * s21, l11 + l21 * D * s22 * l21)
        return s11, s21

    ds = [0.11, 0.19, 0.13, 0.22]
    ns = [3.5, 1.0, 2.4, 3.5]
    p = 0.65; w = 2 * np.pi * 0.93; kx0 = 0.25 * 2 * np.pi
    lays = [{"d": d, "breaks": [0.0, 0.5 * p, p], "eps": [n**2, n**2]} for d, n in zip(ds, ns)]
    for pol in ["TE", "TM"]:
        rn, tn = solve_rcwa(lays, p, M=4, omega=w, pol=pol, kx0=kx0)
        re, te = tmm_stack(ds, ns, w, pol, kx0)
        err = max(abs(rn - re), abs(tn - te))
        print(f"  4-layer 1D stack ({pol}, oblique): max|err| = {err:.3e}")
        assert err < 1e-12

    # 3. Asymmetric 2D patterned grating: unitarity, reciprocity, exact det(S) = -exp(2i*phi_t) identity!
    p = 0.62
    lays_2d = [
        {"d": 0.30, "breaks": [0.0, 0.17 * p, 0.41 * p, 0.72 * p, p], "eps": [1.0, 3.5**2, 1.0, 3.5**2]},
        {"d": 0.25, "breaks": [0.0, 0.12 * p, 0.55 * p, 0.80 * p, p], "eps": [3.5**2, 1.0, 3.5**2, 1.0]},
    ]
    ws = np.linspace(2 * np.pi * 0.85, 2 * np.pi * 1.15, 301)
    for pol in ["TE", "TM"]:
        spec = sweep_spectrum(lays_2d, p, M=12, omegas=ws, pol=pol)
        max_ub = np.max(np.abs(spec["power_balance"] - 1.0))
        max_diff = np.max(np.abs(spec["diffraction_power"]))
        max_rec = np.max(np.abs(spec["t"] - spec["t_bwd"]))
        # Exact identity: det(S) = r1*r2 - t^2 = -exp(2i*phi_t)
        detS = spec["r1"] * spec["r2"] - spec["t"]**2
        phi_det = np.unwrap(np.angle(-detS))
        tau_ws = 0.5 * np.gradient(phi_det, ws, edge_order=2)
        mask = spec["T"] > 0.1
        max_tau_err = np.max(np.abs(spec["tau"][mask] - tau_ws[mask]))
        max_det_err = np.max(np.abs(np.abs(detS) - 1.0))
        print(f"  2D asym grating ({pol}, M=12): |P-1|={max_ub:.2e}, |diff|={max_diff:.2e}, "
              f"|t-t_bwd|={max_rec:.2e}, ||detS|-1|={max_det_err:.2e}, max|tau-tau_WS/2|={max_tau_err:.2e}")
        assert max_ub < 1e-9 and max_rec < 1e-9 and max_tau_err < 1e-3

    # 4. Convergence test on 2D grating (TE and TM)
    w_test = 2 * np.pi * 1.02
    print("  Convergence test on 2-layer asymmetric 2D grating at f=1.02:")
    for pol in ["TE", "TM"]:
        r_ref, t_ref = solve_rcwa(lays_2d, p, M=45, omega=w_test, pol=pol)
        errs = []
        for M in [5, 10, 15, 20, 30, 40]:
            rn, tn = solve_rcwa(lays_2d, p, M=M, omega=w_test, pol=pol)
            errs.append(f"M={M}:{abs(tn - t_ref):.2e}")
        print(f"    {pol}: " + ", ".join(errs))

    print("ALL VALIDATION TESTS PASSED.")


if __name__ == "__main__":
    run_validation()
