"""Phase A validation: reproduce arXiv:2512.23790 Table S1, Fig. 1, Fig. 3, Fig. 4, Fig. S1.

Also verifies:
  1. Sign convention of <u_k|u_k'><u_{-k}|u_{-k'}> vs ideal LLL form factor Eq. (3).
  2. Exact chiral-limit B_N(k) k^2 formula vs numerical Kubo curvature.
  3. Gauge invariance of pairing eigenvalues under random k-dependent phase rotations.
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import json
import numpy as np
from scipy.special import gammaln

from swmc_model import (
    NE_UNIT,
    SWMcParams,
    chiral_analytic_bk2,
    chiral_inf_bk2,
    eig_and_geometry,
    find_fermi_contours_polar,
    find_mu_for_density_fast,
    linear_layer_potentials,
)


def b_m_array(x: float, m_max: int) -> np.ndarray:
    """b_m(x) = x^m / m! * exp(-x) for m = 0..m_max, stable for large x."""
    if x == 0.0:
        out = np.zeros(m_max + 1, dtype=np.float64)
        out[0] = 1.0
        return out
    ms = np.arange(m_max + 1, dtype=np.float64)
    log_b = ms * np.log(x) - gammaln(ms + 1.0) - x
    return np.exp(log_b)


def R_m_func(m: int, varpi: np.ndarray) -> np.ndarray:
    """R_m(varpi) from arXiv:2512.23790 Eq. (8)."""
    w2 = varpi * varpi
    A = 1.0 + w2
    rad = np.sqrt(np.maximum(A * A - 1.0, 0.0))
    # For small varpi, A^2 - 1 = 2 w2 + w2^2 -> rad = |varpi| * sqrt(2 + w2)
    rad = np.abs(varpi) * np.sqrt(2.0 + w2)
    # A - rad = 1 / (A + rad) avoids catastrophic cancellation at large |varpi|
    base = 1.0 / (A + rad)
    am = abs(m)
    out = np.zeros_like(varpi, dtype=np.float64)
    nz = np.abs(varpi) > 0.0
    out[nz] = (w2[nz] / rad[nz]) * (base[nz] ** am)
    return out


def V_L_over_g(L: int, varpi: np.ndarray, bk2: float) -> np.ndarray:
    """V_L(nu_n) / g from arXiv:2512.23790 Eq. (6)."""
    varpi = np.asarray(varpi, dtype=np.float64)
    if bk2 == 0.0:
        bL = 1.0 if L == 0 else 0.0
        return bL - R_m_func(L, varpi)
    m_max = max(40, int(bk2 + 10.0 * np.sqrt(bk2 + 1.0)) + abs(L) + 10)
    bm = b_m_array(bk2, m_max)
    bL = bm[L] if 0 <= L <= m_max else 0.0
    # Compute base = 1/(A+rad) once and sum over m efficiently
    w2 = varpi * varpi
    A = 1.0 + w2
    rad = np.abs(varpi) * np.sqrt(2.0 + w2)
    base = 1.0 / (A + rad)
    pref = np.where(np.abs(varpi) > 0.0, w2 / np.maximum(rad, 1e-300), 0.0)
    # sum_{m=0}^{m_max} b_m * base^{|L - m|}
    s = np.zeros_like(varpi, dtype=np.float64)
    for m in range(m_max + 1):
        if bm[m] < 1e-18:
            continue
        s += bm[m] * (base ** abs(L - m))
    return bL - pref * s


def solve_ideal_lge_lambda(L: int, T_over_O0: float, N_total: int, bk2: float) -> tuple[float, np.ndarray]:
    """Solve arXiv:2512.23790 SM Eq. (S18) using exact even-frequency symmetry.

    N_total is even total number of Matsubara frequencies: omega_n = (2k+1) pi T,
    k = -N/2 .. N/2 - 1. For even-frequency pairing Delta(-omega_n) = Delta(omega_n),
    let nh = N_total // 2 positive frequencies omega_j = (2j+1) pi T (j = 0..nh-1).
    Then:
      sum_{w'} V_L(w - w')/|w'| Delta(w') = sum_{w'>0} [V_L(w - w') + V_L(w + w')]/w' Delta(w').
    Note: V_L(varpi) is even in varpi!
    Matrix size is nh x nh (4x less memory, 8x faster than full N x N!).
    """
    assert N_total % 2 == 0
    nh = N_total // 2
    idx = np.arange(nh, dtype=np.float64)
    w_pos = (2.0 * idx + 1.0) * np.pi * T_over_O0  # in units of Omega_0
    # Distinct frequency differences and sums are integer multiples of 2 pi T:
    # (w_i - w_j) = 2*(i-j)*pi*T, |i-j| in 0..nh-1
    # (w_i + w_j) = 2*(i+j+1)*pi*T, i+j+1 in 1..2*nh-1
    k_grid = np.arange(2 * nh, dtype=np.float64)
    varpi_grid = 2.0 * k_grid * np.pi * T_over_O0
    v_tab = V_L_over_g(L, varpi_grid, bk2)

    ii = np.arange(nh)[:, None]
    jj = np.arange(nh)[None, :]
    M = (np.pi * T_over_O0) * (v_tab[np.abs(ii - jj)] + v_tab[ii + jj + 1]) / w_pos[None, :]
    # Symmetrize via similarity transform D^{1/2} M D^{-1/2} where D_j = 1 / w_pos[j]
    # Because v_tab(|i-j|) + v_tab(i+j+1) is real symmetric, all eigenvalues are real!
    inv_sqrt_w = 1.0 / np.sqrt(w_pos)
    Ms = M * (w_pos[None, :] ** 0.5) * inv_sqrt_w[:, None]
    # Check: Ms_{ij} = (pi T) (v_diff + v_sum) / sqrt(w_i w_j)
    if nh <= 1200:
        evals, evecs = np.linalg.eigh(Ms)
        mu_max = float(evals[-1])
        vec = evecs[:, -1] * (w_pos ** 0.5)
    else:
        # Power iteration with Rayleigh quotient for large nh (e.g. N=16000, 32000)
        # Note: for B=0, spectrum has negative eigenvalues too; shift or use eigsh
        from scipy.sparse.linalg import eigsh
        evals, evecs = eigsh(Ms, k=1, which="LA", tol=1e-9, maxiter=5000)
        mu_max = float(evals[0])
        vec = evecs[:, 0] * (w_pos ** 0.5)
    if vec[0] < 0:
        vec = -vec
    vec = vec / vec[0]
    lam_c = 1.0 / mu_max
    return lam_c, vec


def solve_ideal_Tc(L: int, bk2: float, lam: float = 1.0, cutoff_ratio: float = 5.5,
                   T_lo: float = 5e-5, T_hi: float = 0.2) -> float:
    """Find T_c / Omega_0 such that lambda_c(T_c) == lam via log-T bisection."""
    def f(logT: float) -> float:
        T = float(np.exp(logT))
        N = max(40, int(np.ceil(cutoff_ratio / (np.pi * T))) * 2 + 2)
        N = min(N, 8000)  # cutoff >= 5 Omega_0 down to T ~ 2e-3; enough for Tc > 1e-4? Wait:
        # For T = 1e-4, Lambda = pi * T * N = 5 => N = 16000 (nh = 8000). Use eigsh with matrix-free matvec!
        lam_c, _ = solve_ideal_lge_lambda(L, T, N, bk2)
        return lam_c - lam

    # Fast check using Toeplitz+Hankel FFT matvec for small T!
    def lam_c_fast(T: float) -> float:
        N = max(40, int(np.ceil(cutoff_ratio / (np.pi * T))) * 2 + 2)
        nh = N // 2
        if nh <= 800:
            return solve_ideal_lge_lambda(L, T, N, bk2)[0]
        from scipy.sparse.linalg import LinearOperator, eigsh
        idx = np.arange(nh, dtype=np.float64)
        w_pos = (2.0 * idx + 1.0) * np.pi * T
        inv_sqrt_w = 1.0 / np.sqrt(w_pos)
        v_tab = V_L_over_g(L, 2.0 * np.arange(2 * nh, dtype=np.float64) * np.pi * T, bk2)
        # Toeplitz T_{ij} = v_tab[|i-j|] embedded in circulant of size M >= 2*nh
        m_fft = 1 << (2 * nh - 1).bit_length()
        c_toep = np.zeros(m_fft, dtype=np.float64)
        c_toep[:nh] = v_tab[:nh]
        c_toep[m_fft - nh + 1:] = v_tab[1:nh][::-1]
        ft_toep = np.fft.rfft(c_toep)
        # Hankel H_{ij} = v_tab[i+j+1] = (flip(v_tab[1:2*nh]) convolved with x)[...]
        # Compute via standard FFT: reverse x -> y_k = x_{nh-1-k}, then sum_j v_{i+j+1} x_j = sum_k v_{nh+i-k} y_k
        c_hank = np.zeros(m_fft, dtype=np.float64)
        c_hank[:2 * nh - 1] = v_tab[1:2 * nh]
        ft_hank = np.fft.rfft(c_hank)

        def matvec(x: np.ndarray) -> np.ndarray:
            y = x * inv_sqrt_w
            t_out = np.fft.irfft(ft_toep * np.fft.rfft(y, m_fft), m_fft)[:nh]
            h_out = np.fft.irfft(ft_hank * np.fft.rfft(y[::-1], m_fft), m_fft)[nh - 1:2 * nh - 1]
            return (np.pi * T) * inv_sqrt_w * (t_out + h_out)

        op = LinearOperator((nh, nh), matvec=matvec, dtype=np.float64)
        evals = eigsh(op, k=1, which="LA", tol=1e-7, return_eigenvectors=False, maxiter=2000)
        return 1.0 / float(evals[0])

    # Bracket
    a, b = np.log(T_lo), np.log(T_hi)
    fa = lam_c_fast(np.exp(a)) - lam
    fb = lam_c_fast(np.exp(b)) - lam
    if fa > 0:
        return 0.0  # Tc < T_lo
    if fb < 0:
        return np.exp(b)
    for _ in range(28):
        m = 0.5 * (a + b)
        fm = lam_c_fast(np.exp(m)) - lam
        if fm < 0:
            a, fa = m, fm
        else:
            b, fb = m, fm
        if (b - a) < 1e-3:
            break
    return float(np.exp(0.5 * (a + b)))


def main():
    results = {}

    print("=== 1. Reproduce Table S1 (L=1, B=0) ===")
    tab_s1_ref = [
        (1e-3, 800, 3.25304),
        (1e-3, 1600, 3.24390),
        (1e-3, 2400, 3.24324),
        (1e-3, 3200, 3.24310),
        (1e-3, 4000, 3.24306),
        (5e-4, 2000, 2.93708),
        (5e-4, 4000, 2.93299),
        (1e-4, 8000, 2.43802),
    ]
    s1_out = []
    for T, N, ref in tab_s1_ref:
        if N <= 2400:
            lam_c, _ = solve_ideal_lge_lambda(1, T, N, 0.0)
        else:
            # Verify using fast FFT-Toeplitz/Hankel solver
            nh = N // 2
            from scipy.sparse.linalg import LinearOperator, eigsh
            w_pos = (2.0 * np.arange(nh, dtype=np.float64) + 1.0) * np.pi * T
            isw = 1.0 / np.sqrt(w_pos)
            vt = V_L_over_g(1, 2.0 * np.arange(2 * nh, dtype=np.float64) * np.pi * T, 0.0)
            m_fft = 1 << (2 * nh - 1).bit_length()
            c_t = np.zeros(m_fft); c_t[:nh] = vt[:nh]; c_t[m_fft - nh + 1:] = vt[1:nh][::-1]
            c_h = np.zeros(m_fft); c_h[:2 * nh - 1] = vt[1:2 * nh]
            ft_t, ft_h = np.fft.rfft(c_t), np.fft.rfft(c_h)
            op = LinearOperator((nh, nh), matvec=lambda x: (np.pi * T) * isw * (
                np.fft.irfft(ft_t * np.fft.rfft(x * isw, m_fft), m_fft)[:nh] +
                np.fft.irfft(ft_h * np.fft.rfft((x * isw)[::-1], m_fft), m_fft)[nh - 1:2 * nh - 1]
            ), dtype=np.float64)
            lam_c = 1.0 / float(eigsh(op, k=1, which="LA", tol=1e-9, return_eigenvectors=False)[0])
        diff = lam_c - ref
        print(f"  T={T:.0e}, N={N:4d}: got={lam_c:.5f}, ref={ref:.5f}, diff={diff:+.5f}")
        s1_out.append({"T": T, "N": N, "got": lam_c, "ref": ref, "diff": diff})
    results["table_s1"] = s1_out

    print("\n=== 2. Reproduce Fig. 1 (B=0, T=1e-3, N=4000, L=1,3,5) ===")
    fig1_ref = [(1, 3.2431), (3, 11.0439), (5, 20.3124)]
    fig1_out = []
    for L, ref in fig1_ref:
        nh = 2000
        T = 1e-3
        from scipy.sparse.linalg import LinearOperator, eigsh
        w_pos = (2.0 * np.arange(nh, dtype=np.float64) + 1.0) * np.pi * T
        isw = 1.0 / np.sqrt(w_pos)
        vt = V_L_over_g(L, 2.0 * np.arange(2 * nh, dtype=np.float64) * np.pi * T, 0.0)
        m_fft = 1 << (2 * nh - 1).bit_length()
        c_t = np.zeros(m_fft); c_t[:nh] = vt[:nh]; c_t[m_fft - nh + 1:] = vt[1:nh][::-1]
        c_h = np.zeros(m_fft); c_h[:2 * nh - 1] = vt[1:2 * nh]
        ft_t, ft_h = np.fft.rfft(c_t), np.fft.rfft(c_h)
        op = LinearOperator((nh, nh), matvec=lambda x: (np.pi * T) * isw * (
            np.fft.irfft(ft_t * np.fft.rfft(x * isw, m_fft), m_fft)[:nh] +
            np.fft.irfft(ft_h * np.fft.rfft((x * isw)[::-1], m_fft), m_fft)[nh - 1:2 * nh - 1]
        ), dtype=np.float64)
        lam_c = 1.0 / float(eigsh(op, k=1, which="LA", tol=1e-9, return_eigenvectors=False)[0])
        print(f"  L={L}: got={lam_c:.4f}, ref={ref:.4f}, diff={lam_c-ref:+.4f}")
        fig1_out.append({"L": L, "got": lam_c, "ref": ref})
    results["fig1"] = fig1_out

    print("\n=== 3. Reproduce Fig. 3 (L=1, T=1e-3, N=4000, BkF^2=0,0.2,0.4,0.6) ===")
    fig3_ref = [(0.0, 3.2431), (0.2, 1.3468), (0.4, 0.7591), (0.6, 0.5888)]
    fig3_out = []
    for bk2, ref in fig3_ref:
        nh = 2000; T = 1e-3
        from scipy.sparse.linalg import LinearOperator, eigsh
        w_pos = (2.0 * np.arange(nh, dtype=np.float64) + 1.0) * np.pi * T
        isw = 1.0 / np.sqrt(w_pos)
        vt = V_L_over_g(1, 2.0 * np.arange(2 * nh, dtype=np.float64) * np.pi * T, bk2)
        m_fft = 1 << (2 * nh - 1).bit_length()
        c_t = np.zeros(m_fft); c_t[:nh] = vt[:nh]; c_t[m_fft - nh + 1:] = vt[1:nh][::-1]
        c_h = np.zeros(m_fft); c_h[:2 * nh - 1] = vt[1:2 * nh]
        ft_t, ft_h = np.fft.rfft(c_t), np.fft.rfft(c_h)
        op = LinearOperator((nh, nh), matvec=lambda x: (np.pi * T) * isw * (
            np.fft.irfft(ft_t * np.fft.rfft(x * isw, m_fft), m_fft)[:nh] +
            np.fft.irfft(ft_h * np.fft.rfft((x * isw)[::-1], m_fft), m_fft)[nh - 1:2 * nh - 1]
        ), dtype=np.float64)
        lam_c = 1.0 / float(eigsh(op, k=1, which="LA", tol=1e-9, return_eigenvectors=False)[0])
        print(f"  BkF^2={bk2:.1f}: got={lam_c:.4f}, ref={ref:.4f}, diff={lam_c-ref:+.4f}")
        fig3_out.append({"bk2": bk2, "got": lam_c, "ref": ref})
    results["fig3"] = fig3_out

    print("\n=== 4. Reproduce Fig. 4 (lambda=1, L=1,3,5 vs BkF^2) ===")
    fig4_out = []
    bk2_grid = [0.6, 1.0, 2.0, 2.4, 2.5, 2.6, 3.0, 4.0, 4.4, 4.5, 4.6, 5.0, 6.0]
    for bk2 in bk2_grid:
        row = {"bk2": bk2}
        for L in (1, 3, 5):
            tc = solve_ideal_Tc(L, bk2, lam=1.0, cutoff_ratio=5.5, T_lo=8e-5, T_hi=0.1)
            row[f"Tc_L{L}"] = tc
        winner = max((1, 3, 5), key=lambda L: row[f"Tc_L{L}"])
        row["winner"] = winner
        print(f"  BkF^2={bk2:3.1f}: L1={row['Tc_L1']:.2e}, L3={row['Tc_L3']:.2e}, L5={row['Tc_L5']:.2e} -> winner L={winner}")
        fig4_out.append(row)
    results["fig4"] = fig4_out

    print("\n=== 5. Reproduce Fig. S1 (SWMc B*kF^2 for n=4,5,6) ===")
    s1_cases = [
        (4, 0.043, 0.52, 0.47),
        (5, 0.037, 0.70, 1.14),
        (6, 0.030, 0.80, 1.50),
    ]
    figs1_out = []
    for n, vz, ne, ref in s1_cases:
        # Test both +Vz and -Vz with tau=+1
        u = linear_layer_potentials(n, vz)
        mu_info = find_mu_for_density_fast(n, u, ne, tau=1, nk=161)
        fs = find_fermi_contours_polar(n, u, mu_info["mu"], n_theta=180, tau=1)
        if fs["topo"] == "single":
            c = fs["contours"][0]
            bk2 = c["geom"]["omega_xy"] * (c["kF"] ** 2)
            abs_bk2 = np.abs(bk2)
            mean_bk2_ang = float(np.mean(bk2))
            mean_bk2_dos = float(np.sum(bk2 * c["dos_weight"]) / np.sum(c["dos_weight"]))
            # Check exact form-factor phase sign!
            u_k = c["geom"]["u"]
            # Pick two angles theta_i, theta_j with theta_i - theta_j = pi/6
            i0, j0 = 15, 0  # dtheta = 30 deg
            ov = np.vdot(u_k[i0], u_k[j0]) * np.vdot(u_k[(i0 + 90) % 180], u_k[(j0 + 90) % 180])
            # Also check <u_k|u_k'> with opposite sign convention
            # Expected for ideal +B: <u_k|u_k'><u_{-k}|u_{-k'}> ~ exp(+i B kF^2 sin(theta_k - theta_k'))
            sin_diff = np.sin(c["theta"][i0] - c["theta"][j0])
            ph = float(np.angle(ov))
            # Check mean projection onto e^{+i theta} vs e^{-i theta} (static BCS attraction matrix)
            # K_{ij} = <u_i|u_j> <u_{-i}|u_{-j}>
            F = np.conj(u_k) @ u_k.T  # F[i,j] = <u_i|u_j>
            N_th = len(u_k)
            F_minus = np.roll(np.roll(F, N_th // 2, axis=0), N_th // 2, axis=1)
            K = F * F_minus
            # Note: K[i,j] is gauge-dependent under u_i -> e^{i alpha_i} u_i, wait:
            # F_minus[i,j] = <u_{-i}|u_{-j}> -> transforms as e^{-i alpha_{-i} + i alpha_{-j}}
            # So pair wavefunction Delta_i transforms as e^{-i (alpha_i + alpha_{-i})} Delta_i,
            # leaving eigenvalues of K (antisymmetrized) strictly gauge invariant!
            K_anti = 0.5 * (K - np.roll(K, N_th // 2, axis=1))
            # Check gauge invariance of eigenvalues:
            rng = np.random.default_rng(42)
            rnd_ph = np.exp(1j * rng.uniform(0, 2 * np.pi, N_th))
            u_g = u_k * rnd_ph[:, None]
            Fg = np.conj(u_g) @ u_g.T
            Kg = Fg * np.roll(np.roll(Fg, N_th // 2, axis=0), N_th // 2, axis=1)
            Kg_anti = 0.5 * (Kg - np.roll(Kg, N_th // 2, axis=1))
            # Eigenvalues for odd-parity subspace (v_{-i} = -v_i)
            ev1 = np.sort(np.linalg.eigvals(K_anti).real)[::-1][:5]
            ev2 = np.sort(np.linalg.eigvals(Kg_anti).real)[::-1][:5]
            gauge_err = float(np.max(np.abs(ev1 - ev2)))
            # Compute angular weights of leading eigenvector in smooth periodic gauge
            from swmc_model import smooth_periodic_gauge
            u_s, phi_B = smooth_periodic_gauge(u_k)
            Fs = np.conj(u_s) @ u_s.T
            Ks = Fs * np.roll(np.roll(Fs, N_th // 2, axis=0), N_th // 2, axis=1)
            Ks_anti = 0.5 * (Ks - np.roll(Ks, N_th // 2, axis=1))
            ev_s, ec_s = np.linalg.eig(Ks_anti)
            top_idx = int(np.argmax(ev_s.real))
            vec_top = ec_s[:, top_idx]
            # FFT angular decomposition: Delta(theta) = sum_L c_L exp(i L theta)
            cL = np.fft.fft(vec_top) / N_th
            freqs = np.fft.fftfreq(N_th, d=1.0 / N_th).astype(int)
            # Dominant L
            order = np.argsort(np.abs(cL))[::-1][:4]
            dom = [(int(freqs[k]), float(np.abs(cL[k]) ** 2 / np.sum(np.abs(cL) ** 2))) for k in order]
            # Also check average of signed omega_xy * kF^2:
            print(f"  n={n} (Vz=+{vz*1e3:.0f} meV, ne={ne:.2f}e12): topo={fs['topo']}, "
                  f"<omega_xy*kF^2>_ang={mean_bk2_ang:+.3f}, <omega_xy*kF^2>_dos={mean_bk2_dos:+.3f}, "
                  f"ref={ref:.2f}, DOS={c['dos_eV_nm2']:.2f} eV^-1nm^-2, "
                  f"phi_B/pi={phi_B/np.pi:+.3f}, gauge_err={gauge_err:.1e}, "
                  f"K_top={ev_s[top_idx].real:.4f}, dom_L={dom[:3]}")
            figs1_out.append({
                "n": n, "vz_mev": vz * 1e3, "ne_1e12": ne, "ref": ref,
                "bk2_ang": mean_bk2_ang, "bk2_dos": mean_bk2_dos,
                "dos_eV_nm2": c["dos_eV_nm2"], "phi_B_over_pi": phi_B / np.pi,
                "gauge_err": gauge_err, "dom_L": dom,
                "mean_tr_g_over_omega": float(np.mean(c["geom"]["tr_g"] / np.maximum(np.abs(c["geom"]["omega_xy"]), 1e-12))),
                "w_top_mean": float(np.mean(c["geom"]["w_top"])),
                "w_bot_mean": float(np.mean(c["geom"]["w_bot"])),
            })
        else:
            print(f"  n={n}: topo={fs['topo']} (unexpected!)")
    results["fig_s1"] = figs1_out

    print("\n=== 6. Verify exact chiral-limit analytic B_N(k) k^2 vs numerical Kubo ===")
    p_chiral = SWMcParams(gamma2=0.0, gamma3=0.0, gamma4=0.0, delta=0.0)
    chiral_out = []
    for n in (4, 6, 8, 12, 20):
        u = linear_layer_potentials(n, 0.0005)  # tiny gap to isolate A_1 surface state
        for r in (0.4, 0.6, 0.8):
            k = r * p_chiral.k_star
            g = eig_and_geometry(n, np.array([k]), np.array([0.0]), u, tau=1, params=p_chiral)
            bk2_num = float(g["omega_xy"][0] * k * k)
            bk2_ana = float(chiral_analytic_bk2(n, np.array([r]))[0])
            bk2_inf = float(chiral_inf_bk2(np.array([r])))
            err = abs(abs(bk2_num) - bk2_ana)
            print(f"  n={n:2d}, r={r:.1f}: num={bk2_num:+.5f}, ana={bk2_ana:.5f}, err={err:.2e}, inf={bk2_inf:.5f}, tr_g/|Omega|={float(g['tr_g'][0]/abs(g['omega_xy'][0])):.5f}")
            chiral_out.append({"n": n, "r": r, "num": bk2_num, "ana": bk2_ana, "inf": bk2_inf, "err": err})
    results["chiral_check"] = chiral_out

    # Save exact orientation/sign note for Vz > 0 vs Vz < 0 at tau = +1:
    u_neg = linear_layer_potentials(4, -0.043)
    mu_neg = find_mu_for_density_fast(4, u_neg, 0.52, tau=1, nk=161)
    fs_neg = find_fermi_contours_polar(4, u_neg, mu_neg["mu"], n_theta=120, tau=1)
    c_neg = fs_neg["contours"][0]
    u_k = c_neg["geom"]["u"]; N_th = len(u_k)
    u_s, phi_Bn = smooth_periodic_gauge(u_k)
    Fs = np.conj(u_s) @ u_s.T
    Ks = Fs * np.roll(np.roll(Fs, N_th // 2, axis=0), N_th // 2, axis=1)
    Ks_anti = 0.5 * (Ks - np.roll(Ks, N_th // 2, axis=1))
    ev_s, ec_s = np.linalg.eig(Ks_anti)
    ti = int(np.argmax(ev_s.real))
    cL = np.fft.fft(ec_s[:, ti]) / N_th
    fr = np.fft.fftfreq(N_th, d=1.0 / N_th).astype(int)
    dom_neg = [(int(fr[k]), float(np.abs(cL[k]) ** 2 / np.sum(np.abs(cL) ** 2))) for k in np.argsort(np.abs(cL))[::-1][:3]]
    print(f"\n=== 7. Sign flip check (n=4, Vz=-43 meV, tau=+1) ===")
    print(f"  <omega_xy*kF^2>_ang={float(np.mean(c_neg['geom']['omega_xy']*c_neg['kF']**2)):+.3f}, dom_L={dom_neg}")

    # Also test tau=-1, Vz=+43 meV
    u_pos = linear_layer_potentials(4, 0.043)
    mu_tm = find_mu_for_density_fast(4, u_pos, 0.52, tau=-1, nk=161)
    fs_tm = find_fermi_contours_polar(4, u_pos, mu_tm["mu"], n_theta=120, tau=-1)
    c_tm = fs_tm["contours"][0]
    u_s, _ = smooth_periodic_gauge(c_tm["geom"]["u"])
    N_th = len(u_s)
    Fs = np.conj(u_s) @ u_s.T
    Ks = Fs * np.roll(np.roll(Fs, N_th // 2, axis=0), N_th // 2, axis=1)
    Ks_anti = 0.5 * (Ks - np.roll(Ks, N_th // 2, axis=1))
    ev_s, ec_s = np.linalg.eig(Ks_anti)
    ti = int(np.argmax(ev_s.real))
    cL = np.fft.fft(ec_s[:, ti]) / N_th
    fr = np.fft.fftfreq(N_th, d=1.0 / N_th).astype(int)
    dom_tm = [(int(fr[k]), float(np.abs(cL[k]) ** 2 / np.sum(np.abs(cL) ** 2))) for k in np.argsort(np.abs(cL))[::-1][:3]]
    print(f"=== 8. Valley flip check (n=4, Vz=+43 meV, tau=-1) ===")
    print(f"  <omega_xy*kF^2>_ang={float(np.mean(c_tm['geom']['omega_xy']*c_tm['kF']**2)):+.3f}, dom_L={dom_tm}")

    with open("validation_2512_23790.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved validation_2512_23790.json")


if __name__ == "__main__":
    main()
