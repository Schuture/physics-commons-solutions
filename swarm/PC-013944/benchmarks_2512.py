#!/usr/bin/env python3
"""Reproduce arXiv:2512.23790 (PRL 137, 026001) benchmarks:
- Table I (L=1, B=0 convergence vs N at T/Omega_0 = 1e-3, 5e-4, 1e-4)
- Fig. 1 (L=1,3,5, B=0 at Tc/Omega_0 = 1e-3)
- Fig. 2 (Tc vs lambda_tilde = lambda/20.7 for L=1, B=0)
- Fig. 3 (L=1, B*kF^2 = 0, 0.2, 0.4, 0.6 at Tc/Omega_0 = 1e-3)
- Fig. 4 (Tc/Omega_0 vs B*kF^2 in [0, 6] for L=1, 3, 5 at lambda=1)
- Fig. S2 (continuum k.p B*k^2 contour averages for n=4, 5, 6)
Uses exact even-frequency parity reduction + FFT Toeplitz/Hankel matvec for large N.
"""
import json, math, os, time
import numpy as np
from scipy.special import gammaln
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.optimize import brentq


def b_coeff(m, x):
    """b_m(x) = x^m / m! * exp(-x) for m>=0, x>=0; 0 for m<0."""
    m = np.asarray(m, dtype=np.int64)
    out = np.zeros(m.shape, dtype=np.float64)
    mask = m >= 0
    if x == 0.0:
        out[m == 0] = 1.0
    elif x > 0.0:
        mm = m[mask].astype(np.float64)
        out[mask] = np.exp(mm * math.log(x) - x - gammaln(mm + 1.0))
    else:
        raise ValueError("x must be >= 0")
    return out


def R_func(m, w):
    """R_m(w) = w^2 * (A - sqrt(A^2-1))^|m| / sqrt(A^2-1), A = 1 + w^2.
    Uses numerically stable 1/(A + sqrt(A^2-1)) for large w.
    """
    w = np.asarray(w, dtype=np.float64)
    w2 = w * w
    out = np.zeros_like(w)
    nz = w2 > 0.0
    if not np.any(nz):
        return out
    ww = w2[nz]
    sq = np.sqrt(ww * (ww + 2.0))  # sqrt((1+w^2)^2 - 1) = sqrt(w^4 + 2 w^2)
    base = 1.0 / (1.0 + ww + sq)   # exact = A - sqrt(A^2 - 1)
    absm = abs(int(m))
    if absm == 0:
        out[nz] = ww / sq
    else:
        out[nz] = (ww / sq) * np.power(base, absm)
    return out


def V_L_over_g(L, w, x, m_pad=40):
    """Compute V_L(nu_n; k_F, B)/g on normalized frequency grid w = nu_n / Omega_0."""
    w = np.asarray(w, dtype=np.float64)
    if x == 0.0:
        return (1.0 if L == 0 else 0.0) - R_func(L, w)
    m_max = max(int(x + 8.0 * math.sqrt(x + 1.0) + m_pad), abs(L) + 20)
    ms = np.arange(0, m_max + 1, dtype=np.int64)
    bs = b_coeff(ms, x)
    # Keep only significant weights
    nz = bs > 1e-16
    ms = ms[nz]
    bs = bs[nz]
    val = np.full_like(w, float(b_coeff(L, x)))
    for m, bm in zip(ms, bs):
        val -= bm * R_func(L - int(m), w)
    return val


def solve_lambda_c_even(L, T_over_O0, x, N_total):
    """Solve M Delta = (1/lambda) Delta for largest positive real eigenvalue mu_max.
    Even frequency parity: Delta(-omega_n) = Delta(omega_n), N_total even -> M_half = N_total//2.
    For M_half <= 2000 uses dense eigvals; otherwise FFT Toeplitz+Hankel LinearOperator + eigs.
    """
    assert N_total % 2 == 0
    Nh = N_total // 2
    idx = np.arange(Nh, dtype=np.float64)
    wn = (2.0 * idx + 1.0) * math.pi * T_over_O0  # positive Matsubara frequencies / Omega_0

    # V(wn_i - wn_j) depends only on |i - j| = 0 .. Nh-1
    w_diff = (2.0 * np.arange(Nh, dtype=np.float64)) * math.pi * T_over_O0
    v_diff = V_L_over_g(L, w_diff, x)
    # V(wn_i + wn_j) depends only on i + j = 0 .. 2*Nh-2 -> freq = (2*(i+j)+2)*pi*T
    w_sum = (2.0 * np.arange(2 * Nh - 1, dtype=np.float64) + 2.0) * math.pi * T_over_O0
    v_sum = V_L_over_g(L, w_sum, x)

    pref = math.pi * T_over_O0 / wn  # weight multiplying Delta(wn_j)

    if Nh <= 1200:
        ii = np.arange(Nh)[:, None]
        jj = np.arange(Nh)[None, :]
        K = v_diff[np.abs(ii - jj)] + v_sum[ii + jj]
        # Similarity transform to symmetric? K itself is REAL SYMMETRIC!
        # Let S = sqrt(pref), then M = K @ diag(pref) has SAME eigenvalues as S * K * S!
        # OH! K is real symmetric and pref > 0, so ALL eigenvalues are GUARANTEED REAL!
        sp = np.sqrt(pref)
        Ms = (sp[:, None] * K) * sp[None, :]
        mu = float(np.linalg.eigvalsh(Ms)[-1])
        return 1.0 / mu, mu

    # FFT Toeplitz + Hankel matvec for symmetric similarity-transformed matrix Ms
    # (K @ y)_i = sum_j (v_diff[|i-j|] + v_sum[i+j]) y_j
    Lfft = 1 << int(math.ceil(math.log2(2 * Nh)))
    c_toep = np.zeros(Lfft, dtype=np.float64)
    c_toep[:Nh] = v_diff
    c_toep[Lfft - Nh + 1:] = v_diff[Nh - 1:0:-1]
    fft_toep = np.fft.rfft(c_toep)

    # Hankel: sum_j v_sum[i+j] y_j = sum_k v_sum[i + (Nh-1-k)] y_rev[k] (Toeplitz!)
    c_hank = np.zeros(Lfft, dtype=np.float64)
    # idx offset: for k = 0..2*Nh-2, put v_sum[k] so index (Nh-1) corresponds to i=0,k=0 -> i+Nh-1-k = Nh-1
    c_hank[:Nh] = v_sum[Nh - 1:2 * Nh - 1]
    c_hank[Lfft - Nh + 1:] = v_sum[:Nh - 1]
    fft_hank = np.fft.rfft(c_hank)

    sp = np.sqrt(pref)

    def matvec(z):
        y = sp * z
        ypad = np.zeros(Lfft, dtype=np.float64)
        ypad[:Nh] = y
        res_t = np.fft.irfft(fft_toep * np.fft.rfft(ypad), n=Lfft)[:Nh]
        yrpad = np.zeros(Lfft, dtype=np.float64)
        yrpad[:Nh] = y[::-1]
        res_h = np.fft.irfft(fft_hank * np.fft.rfft(yrpad), n=Lfft)[:Nh]
        return sp * (res_t + res_h)

    op = LinearOperator((Nh, Nh), matvec=matvec, dtype=np.float64)
    vals = eigsh(op, k=1, which="LA", tol=1e-9, maxiter=500, return_eigenvectors=False)
    mu = float(np.max(vals.real))
    return 1.0 / mu, mu


def N_for_cutoff(T_over_O0, Lambda_over_O0=6.0):
    """Choose even N so Lambda = pi*T*(N-1) >= Lambda_over_O0 * Omega_0."""
    n = int(math.ceil(Lambda_over_O0 / (math.pi * T_over_O0) + 1.0))
    if n % 2 == 1:
        n += 1
    return max(n, 200)


def solve_Tc(L, x, lam, T_min=1e-5, T_max=0.5, Lambda_over_O0=6.0):
    """Find Tc/Omega_0 such that lambda_c(T) == lam."""
    def f(logT):
        T = math.exp(logT)
        N = N_for_cutoff(T, Lambda_over_O0)
        lam_c, _ = solve_lambda_c_even(L, T, x, N)
        return lam_c - lam

    f_lo = f(math.log(T_min))
    if f_lo > 0:
        return None
    f_hi = f(math.log(T_max))
    if f_hi < 0:
        return T_max
    sol = brentq(f, math.log(T_min), math.log(T_max), xtol=1e-4, rtol=1e-4)
    return math.exp(sol)


def verify_S1_swmc():
    """Compare with Fig. S2 of 2512.23790: B*k_F^2 for n=4, 5, 6."""
    a = 0.246
    g0, g1, g2, g3, g4, delta = 3.1, 0.38, -0.015, -0.29, -0.141, 0.0105
    v0, v3, v4 = [math.sqrt(3) / 2.0 * a * g for g in (g0, g3, g4)]
    tau = -1.0  # matches Fig. S2 positive B > 0 and indentation at +k_x

    def compute_grid(n, Vz_meV, kmax=0.55, Nk=241):
        Vz = Vz_meV * 1e-3
        ks = np.linspace(-kmax, kmax, Nk)
        KX, KY = np.meshgrid(ks, ks, indexing="ij")
        pi = tau * KX + 1j * KY
        pic = np.conj(pi)
        M = Nk * Nk
        H = np.zeros((M, 2 * n, 2 * n), dtype=np.complex128)
        Hx = np.zeros((2 * n, 2 * n), dtype=np.complex128)
        Hy = np.zeros((2 * n, 2 * n), dtype=np.complex128)
        for l in range(n):
            ul = Vz * ((n - 1) / 2.0 - l)
            H[:, 2 * l, 2 * l] = ul + (0.0 if l == 0 else delta)
            H[:, 2 * l + 1, 2 * l + 1] = ul + (0.0 if l == n - 1 else delta)
            H[:, 2 * l, 2 * l + 1] = v0 * pic.ravel()
            H[:, 2 * l + 1, 2 * l] = v0 * pi.ravel()
            Hx[2 * l, 2 * l + 1] = v0 * tau
            Hx[2 * l + 1, 2 * l] = v0 * tau
            Hy[2 * l, 2 * l + 1] = -1j * v0
            Hy[2 * l + 1, 2 * l] = 1j * v0
            if l < n - 1:
                H[:, 2 * l, 2 * (l + 1)] = v4 * pic.ravel()
                H[:, 2 * l, 2 * (l + 1) + 1] = v3 * pi.ravel()
                H[:, 2 * l + 1, 2 * (l + 1)] = g1
                H[:, 2 * l + 1, 2 * (l + 1) + 1] = v4 * pic.ravel()
                H[:, 2 * (l + 1), 2 * l] = v4 * pi.ravel()
                H[:, 2 * (l + 1) + 1, 2 * l] = v3 * pic.ravel()
                H[:, 2 * (l + 1), 2 * l + 1] = g1
                H[:, 2 * (l + 1) + 1, 2 * l + 1] = v4 * pi.ravel()
                Hx[2 * l, 2 * (l + 1)] = v4 * tau
                Hx[2 * l, 2 * (l + 1) + 1] = v3 * tau
                Hx[2 * l + 1, 2 * (l + 1) + 1] = v4 * tau
                Hx[2 * (l + 1):2 * (l + 1) + 2, 2 * l:2 * l + 2] = Hx[2 * l:2 * l + 2, 2 * (l + 1):2 * (l + 1) + 2].conj().T
                Hy[2 * l, 2 * (l + 1)] = -1j * v4
                Hy[2 * l, 2 * (l + 1) + 1] = 1j * v3
                Hy[2 * l + 1, 2 * (l + 1) + 1] = -1j * v4
                Hy[2 * (l + 1):2 * (l + 1) + 2, 2 * l:2 * l + 2] = Hy[2 * l:2 * l + 2, 2 * (l + 1):2 * (l + 1) + 2].conj().T
            if l < n - 2:
                H[:, 2 * l, 2 * (l + 2) + 1] = 0.5 * g2
                H[:, 2 * (l + 2) + 1, 2 * l] = 0.5 * g2
        evals, evecs = np.linalg.eigh(H)
        ec = evals[:, n]
        u = evecs[:, :, n]  # (M, 2n)
        Hxu = u @ Hx.T
        Hyu = u @ Hy.T
        vx = np.einsum("mij,mi->mj", evecs.conj(), Hxu)
        vy = np.einsum("mij,mi->mj", evecs.conj(), Hyu)
        # Mask out band n
        dE = ec[:, None] - evals
        dE[:, n] = np.inf
        Om = -2.0 * np.imag(np.sum(np.conj(vx) * vy / (dE * dE), axis=1))
        Trg = np.sum((np.abs(vx) ** 2 + np.abs(vy) ** 2) / (dE * dE), axis=1)
        return ks, ec.reshape(Nk, Nk), Om.reshape(Nk, Nk), Trg.reshape(Nk, Nk), (KX * KX + KY * KY)

    results = {}
    for n, Vz_meV, ne_12, ref_B in [(4, 43.0, 0.52, 0.47), (5, 37.0, 0.70, 1.14), (6, 30.0, 0.80, 1.50)]:
        ks, E, B, Trg, K2 = compute_grid(n, Vz_meV, kmax=0.55, Nk=201)
        dk = ks[1] - ks[0]
        ne = ne_12 * 0.01  # nm^-2
        n_states = int(round(ne * (2.0 * math.pi / dk) ** 2))
        EF = float(np.sort(E.ravel())[n_states - 1])
        # Accurate broadened DOS and FS averages using Gaussian width sigma = 0.25 meV
        # Check narrow contour window via marching/radial crossings
        def contour_avg(n_theta=360):
            thetas = np.linspace(0, 2 * math.pi, n_theta, endpoint=False)
            dth = 2 * math.pi / n_theta
            kfs, bs, trgs, vrs, vabs = [], [], [], [], []
            # Build H along rays
            rs = np.linspace(0.005, 0.52, 600)
            dr = rs[1] - rs[0]
            for th in thetas:
                ct, st = math.cos(th), math.sin(th)
                kxs, kys = rs * ct, rs * st
                pi = tau * kxs + 1j * kys
                pic = np.conj(pi)
                M = len(rs)
                H = np.zeros((M, 2 * n, 2 * n), dtype=np.complex128)
                for l in range(n):
                    ul = (Vz_meV * 1e-3) * ((n - 1) / 2.0 - l)
                    H[:, 2 * l, 2 * l] = ul + (0.0 if l == 0 else delta)
                    H[:, 2 * l + 1, 2 * l + 1] = ul + (0.0 if l == n - 1 else delta)
                    H[:, 2 * l, 2 * l + 1] = v0 * pic
                    H[:, 2 * l + 1, 2 * l] = v0 * pi
                    if l < n - 1:
                        H[:, 2 * l, 2 * (l + 1)] = v4 * pic
                        H[:, 2 * l, 2 * (l + 1) + 1] = v3 * pi
                        H[:, 2 * l + 1, 2 * (l + 1)] = g1
                        H[:, 2 * l + 1, 2 * (l + 1) + 1] = v4 * pic
                        H[:, 2 * (l + 1), 2 * l] = v4 * pi
                        H[:, 2 * (l + 1) + 1, 2 * l] = v3 * pic
                        H[:, 2 * (l + 1), 2 * l + 1] = g1
                        H[:, 2 * (l + 1) + 1, 2 * l + 1] = v4 * pi
                    if l < n - 2:
                        H[:, 2 * l, 2 * (l + 2) + 1] = 0.5 * g2
                        H[:, 2 * (l + 2) + 1, 2 * l] = 0.5 * g2
                ev = np.linalg.eigvalsh(H)[:, n]
                diff = ev - EF
                cross = np.where((diff[:-1] <= 0) & (diff[1:] > 0))[0]
                if len(cross) == 0:
                    continue
                ic = cross[-1]
                t = -diff[ic] / (diff[ic + 1] - diff[ic])
                kf = rs[ic] + t * dr
                # Interpolate B, Trg from grid
                ix = (kf * ct - ks[0]) / dk
                iy = (kf * st - ks[0]) / dk
                i0, j0 = int(ix), int(iy)
                fx, fy = ix - i0, iy - j0
                b_val = ((1 - fx) * (1 - fy) * B[i0, j0] + fx * (1 - fy) * B[i0 + 1, j0]
                         + (1 - fx) * fy * B[i0, j0 + 1] + fx * fy * B[i0 + 1, j0 + 1])
                g_val = ((1 - fx) * (1 - fy) * Trg[i0, j0] + fx * (1 - fy) * Trg[i0 + 1, j0]
                         + (1 - fx) * fy * Trg[i0, j0 + 1] + fx * fy * Trg[i0 + 1, j0 + 1])
                # Radial velocity from diff
                vr = (diff[ic + 1] - diff[ic]) / dr
                kfs.append(kf); bs.append(b_val); trgs.append(g_val); vrs.append(vr)
            kfs = np.array(kfs); bs = np.array(bs); trgs = np.array(trgs); vrs = np.array(vrs)
            # For polar integral: d^2k delta(E-EF) = k dk dth delta(E-EF) = (k/|vr|) dth!
            wt_dos = kfs / np.abs(vrs)
            rho0 = np.sum(wt_dos) * dth / (2.0 * math.pi) ** 2
            dos_Bk2 = np.sum(wt_dos * bs * kfs ** 2) / np.sum(wt_dos)
            unw_Bk2 = np.mean(bs * kfs ** 2)
            # Also circle-equivalent k_F = sqrt(4*pi*ne)
            kF_eq = math.sqrt(4.0 * math.pi * ne)
            dos_BkFeq2 = np.sum(wt_dos * bs) / np.sum(wt_dos) * kF_eq ** 2
            dos_ratio = np.sum(wt_dos * trgs) / np.sum(wt_dos * bs)
            return rho0, dos_Bk2, unw_Bk2, dos_BkFeq2, dos_ratio

        rho0, dos_Bk2, unw_Bk2, dos_BkFeq2, dos_ratio = contour_avg(180)
        # Also grid shell with thin width 0.1 meV
        sh = np.abs(E - EF) < 2e-4
        grid_Bk2 = float(np.mean(B[sh] * K2[sh])) if sh.sum() > 0 else float("nan")
        results[str(n)] = {
            "Vz_meV": Vz_meV, "ne_1e12": ne_12, "EF_meV": EF * 1e3, "rho0_eV_nm2": float(rho0),
            "dos_Bk2": float(dos_Bk2), "unw_Bk2": float(unw_Bk2), "dos_BkFeq2": float(dos_BkFeq2),
            "grid_shell_Bk2": grid_Bk2, "max_Bk2": float(np.max(B * K2)), "Trg_over_B": float(dos_ratio),
            "ref_2512_BkF2": ref_B, "B0": float(B[100, 100]),
        }
        print(f"Fig S2 n={n}: rho0={rho0:.2f} eV^-1 nm^-2, DOS-wt Bk^2={dos_Bk2:.3f}, unw Bk^2={unw_Bk2:.3f}, "
              f"grid-shell={grid_Bk2:.3f}, max(Bk^2)={np.max(B*K2):.2f}, Trg/B={dos_ratio:.3f} (ref={ref_B})")
    return results


def main():
    t0 = time.time()
    out = {}

    # 1. Table I
    print("=== Table I (L=1, B=0) ===")
    tab = {}
    cases = [
        (1e-3, [800, 1600, 2400, 3200, 4000], [3.25304, 3.24390, 3.24324, 3.24310, 3.24306]),
        (5e-4, [2000, 4000, 6000, 8000], [2.93708, 2.93299, 2.93269, 2.93263]),
        (1e-4, [8000, 16000, 24000, 32000], [2.43802, 2.42887, 2.42824, 2.42811]),
    ]
    for T, Ns, refs in cases:
        tab[f"{T:.4g}"] = []
        for N, ref in zip(Ns, refs):
            lam_c, _ = solve_lambda_c_even(1, T, 0.0, N)
            err = abs(lam_c - ref)
            Lam = math.pi * T * (N - 1)
            tab[f"{T:.4g}"].append({"N": N, "Lambda_O0": round(Lam, 3), "lambda": lam_c, "ref": ref, "abs_err": err})
            print(f"  T={T:.4g} N={N:5d} Lam/O0={Lam:5.2f} lambda={lam_c:.5f} (ref={ref:.5f}, diff={err:.2e})")
    # Preserve the historical JSON key for Table I in the preprint supplement.
    out["table_S1"] = tab

    # 2. Fig 1 (L=1,3,5, B=0, Tc=1e-3)
    print("\n=== Fig. 1 (B=0, Tc=1e-3 Omega_0) ===")
    fig1 = {}
    for L, ref in [(1, 3.2431), (3, 11.0439), (5, 20.3124)]:
        lam_c, _ = solve_lambda_c_even(L, 1e-3, 0.0, 4000)
        fig1[str(L)] = {"lambda": lam_c, "ref": ref, "abs_err": abs(lam_c - ref)}
        print(f"  L={L}: lambda={lam_c:.5f} (ref={ref:.4f}, diff={abs(lam_c-ref):.2e})")
    out["fig1"] = fig1

    # 3. Fig 3 (L=1, Tc=1e-3, BkF^2 = 0, 0.2, 0.4, 0.6)
    print("\n=== Fig. 3 (L=1, Tc=1e-3 Omega_0) ===")
    fig3 = {}
    for x, ref in [(0.0, 3.2431), (0.2, 1.3468), (0.4, 0.7591), (0.6, 0.5888)]:
        lam_c, _ = solve_lambda_c_even(1, 1e-3, x, 4000)
        fig3[str(x)] = {"lambda": lam_c, "ref": ref, "abs_err": abs(lam_c - ref)}
        print(f"  BkF^2={x}: lambda={lam_c:.5f} (ref={ref:.4f}, diff={abs(lam_c-ref):.2e})")
    out["fig3"] = fig3

    # 4. Fig 2 BCS scaling slope (L=1, B=0)
    print("\n=== Fig. 2 (L=1, B=0 scaling) ===")
    Ts = [1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2]
    lams = []
    for T in Ts:
        lam_c, _ = solve_lambda_c_even(1, T, 0.0, N_for_cutoff(T, 6.0))
        lams.append(lam_c)
    inv_lam = 1.0 / np.array(lams[:4])
    lnT = np.log(Ts[:4])
    slope, intercept = np.polyfit(inv_lam, lnT, 1)
    # ln T = const - 20.7 / lambda -> slope ~ -20.7!
    print(f"  T in [1e-4..3e-3]: slope d(ln T)/d(1/lam) = {slope:.2f} (ref ≈ -20.7)")
    out["fig2"] = {"T": Ts, "lambda": lams, "fitted_factor": float(-slope)}

    # 5. Fig 4 (lambda=1, L=1,3,5 vs BkF^2)
    print("\n=== Fig. 4 (lambda=1, Tc/Omega_0 vs BkF^2) ===")
    fig4 = {}
    for L, xs in [(1, [0.4, 0.8, 1.0, 1.5, 2.0, 2.4, 2.5, 2.6, 3.0]),
                  (3, [1.8, 2.4, 2.5, 2.6, 3.0, 3.6, 4.2, 4.4, 4.5, 4.6]),
                  (5, [3.8, 4.4, 4.5, 4.6, 5.0, 5.6, 6.0])]:
        vals = {}
        for x in xs:
            tc = solve_Tc(L, x, 1.0, T_min=5e-5, T_max=0.2, Lambda_over_O0=5.5)
            vals[str(x)] = tc
        fig4[str(L)] = vals
        summary = ", ".join(f"{x}:{vals[str(x)]:.2e}" if vals[str(x)] else f"{x}:None" for x in xs)
        print(f"  L={L}: {summary}")
    out["fig4"] = fig4

    # 6. Fig S2
    print("\n=== Fig. S2 (SWMc continuum k.p) ===")
    # Preserve the historical key. The Fermi contours are Fig. S2 in v2.
    out["fig_S1"] = verify_S1_swmc()

    with open(os.path.join(os.path.dirname(__file__), "benchmarks_2512.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved benchmarks_2512.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
