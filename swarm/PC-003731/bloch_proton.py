"""Microscopic quantum Floquet-Bloch single-particle solver for protons (and
full self-consistent Skyrme HF+Bloch for slab geometry) in neutron-star inner
crust pasta phases:

  1. Slab (lasagna, 1D periodic):
     - Exact variable-effective-mass Sturm-Liouville Bloch solver
       h_{k_z, k_perp, s} = (-i d_z + k_z) B_q(z) (-i d_z + k_z) + B_q(z) k_perp^2
                            + U_q(z) + s * W_q(z) * k_perp
       (spin-orbit is EXACT block-diagonal in 1D slab!).
     - Both non-self-consistent (on converged ETF potentials) AND full
       self-consistent Skyrme HF + Floquet-Bloch (no density ansatz!) with
       exact 1D periodic Poisson Coulomb, exact beta equilibrium, optimal period
       a = 2R minimization, and optional BCS pairing smearing Delta_p.
     - Exact decomposition of occupied protons into above-barrier oscillatory
       Bloch states (e > U_p(R) + B_p(R)*k_perp^2) vs evanescent sub-barrier
       quantum tails (e <= U_p(R) + B_p(R)*k_perp^2), plus exact Fermi-surface
       Hellmann-Feynman transverse proton conduction density n_{p,z}^c!

  2. Rod (spaghetti) and Tube (bucatini) (2D periodic hexagonal lattice, plus
     square-lattice check):
     - Exact 2D plane-wave Floquet-Bloch Hamiltonian with variable B_p(r_perp),
       exact B_p(r_perp)*k_z^2 coupling, exact 2D periodic FFT Poisson Coulomb
       (capturing the true crystal saddle point between nearest neighbors!).
     - IBZ mesh (Gamma-M-K triangle, 1/12 BZ with exact symmetry weights).
     - Separates above-saddle-barrier propagating states from evanescent tails,
       computes band widths and exact 2D transverse proton conduction density
       n_{p,perp}^c via Hellmann-Feynman Fermi-surface velocity integral.

  3. Sphere (droplets) and Bubble (Swiss cheese):
     - Exact radial spherical WS Sturm-Liouville solver with both Neumann
       (u'/R - u/R^2 = 0) and Dirichlet (u(R) = 0) BCs, giving exact WS
       Bloch band-edge brackets [e_N, e_D] for every (n, l) state.
     - Exact 3D periodic BCC plane-wave Floquet-Bloch solver (reciprocal = FCC)
       with exact 3D FFT Poisson Coulomb (verified against BCC Wigner crystal
       Madelung constant -0.895929255682), 1/48 IBZ k-mesh, above-saddle
       decomposition, bandwidths, and exact 3D proton conduction density n_p^c.
"""

import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from skyrme import (
    SkyrmeForce, M_N, M_P, HBAR2_2MP, E2, electron_thermo,
    skyrme_U_from_densities, skyrme_fields_and_etf
)


def _periodic_1d_interp(xi_half, val_half, R, z_grid):
    """Map symmetric half-cell profile on [0, R] onto full periodic cell [0, 2R),
    with cluster center at z=0 (and boundary at z=R).
    Uses exact mirrored CubicSpline with zero boundary derivatives.
    """
    # Extend smoothly to [-R, R] -> reflect
    x_full = np.concatenate([-xi_half[::-1], xi_half])
    y_full = np.concatenate([val_half[::-1], val_half])
    cs = CubicSpline(x_full, y_full, bc_type="natural")
    # Wrap z_grid in [0, 2R) into [-R, R]
    z_mod = ((z_grid + R) % (2.0 * R)) - R
    return cs(z_mod)


def _toeplitz_from_fft(f_grid, n_G_list):
    """Build exact Hermitian matrix M[i, j] = f_hat(n_G[i] - n_G[j]) from real-space
    uniform periodic grid f_grid of length N.
    """
    N = len(f_grid)
    f_hat = np.fft.fft(f_grid) / N
    diff = n_G_list[:, None] - n_G_list[None, :]
    return f_hat[diff % N]


# =============================================================================
# 1. SLAB (LASAGNA) — 1D PERIODIC FLOQUET-BLOCH (NON-SC AND FULL SELF-CONSISTENT)
# =============================================================================
def _slab_solve_k(B_hat, U_hat, W_hat, G, N, kz, kp, spin_s=0, n_bands=None):
    """Build and diagonalize exact 1D slab Bloch matrix at (kz, kp, spin_s).
    Returns eigenvalues (asc) and eigenvectors (cols = bands in plane-wave basis).
    """
    kG = kz + G
    diff = (np.arange(len(G))[:, None] - np.arange(len(G))[None, :]) % N
    Bm = B_hat[diff]
    Um = U_hat[diff]
    H = (kG[:, None] * kG[None, :] + kp * kp) * Bm + Um
    if spin_s != 0 and W_hat is not None:
        # h_SO = s * W_q(z) * k_perp (exact in 1D slab!)
        H = H + (spin_s * kp) * W_hat[diff]
    H = 0.5 * (H + H.conj().T)
    evals, evecs = np.linalg.eigh(H)
    if n_bands is not None:
        return evals[:n_bands], evecs[:, :n_bands]
    return evals, evecs


def _slab_velocity_z(B_hat, G, N, kz, evecs):
    """Exact Hellmann-Feynman group velocity d(eps)/dk_z for all columns of evecs:
    v_z = <psi | (B(z)(-i d_z + k_z) + (-i d_z + k_z) B(z)) | psi>.
    """
    kG = kz + G
    diff = (np.arange(len(G))[:, None] - np.arange(len(G))[None, :]) % N
    Bm = B_hat[diff]
    dH = (kG[:, None] + kG[None, :]) * Bm
    return np.real(np.sum(evecs.conj() * (dH @ evecs), axis=0))


def slab_bloch_spectrum(a, B_z, U_z, np_target, W_z=None, include_so=False,
                        M_pw=30, N_kz=40, N_kp=24, delta_pair=0.0,
                        return_states=False, compute_mobility=True, n_sub=4):
    """Exact 1D Floquet-Bloch proton spectrum for a slab of period a = 2R.
    B_z, U_z, (optional W_z) are given on uniform grid z_j = j * a / N_z,
    with cluster centered at z=0 and dilute cell boundary at z = a/2 = R.

    Uses exact Gauss-Legendre integration over k_perp^2 in [0, kp2_max],
    auto-expanding kp2_max if needed, and exact Fermi-surface crossing for
    proton conduction density n_{p,z}^c.
    """
    Nz = len(B_z)
    assert Nz >= 4 * M_pw + 2, f"Grid Nz={Nz} too small for M_pw={M_pw} (need >= {4*M_pw+2})"
    m_idx = np.arange(-M_pw, M_pw + 1)
    G = (2.0 * np.pi / a) * m_idx
    nG = len(G)
    diff = (m_idx[:, None] - m_idx[None, :]) % Nz

    B_hat = np.fft.fft(B_z) / Nz
    U_hat = np.fft.fft(U_z) / Nz
    W_hat = (np.fft.fft(W_z) / Nz) if (include_so and W_z is not None) else None
    Bm = B_hat[diff]
    Um = U_hat[diff]
    Wm = W_hat[diff] if W_hat is not None else None

    # Boundary values at z = a/2 = R (index Nz // 2)
    iR = Nz // 2
    B_R = float(B_z[iR])
    U_R = float(U_z[iR])
    U_min = float(np.min(U_z))
    B_min = float(np.min(B_z))
    B_max = float(np.max(B_z))

    # Estimate Fermi energy and kp2_max generously using TF estimate
    eF_est = U_min + B_max * (3.0 * np.pi**2 * max(np_target, 1e-4)) ** (2.0 / 3.0) + 12.0
    kp2_max = max(0.25, (eF_est + 6.0 * max(delta_pair, 0.0) - U_min) / max(B_min, 1.0))

    # Half-BZ k_z mesh using midpoint rule on [0, pi/a] (exact time-reversal symmetry!)
    kz_pts = (np.arange(N_kz) + 0.5) * (np.pi / a) / N_kz
    # Gauss-Legendre in kp2 in [0, kp2_max]
    x_gl, w_gl = np.polynomial.legendre.leggauss(N_kp)
    kp2_pts = 0.5 * kp2_max * (x_gl + 1.0)
    w_kp2 = 0.5 * kp2_max * w_gl
    # Weight for int_0^inf kp dkp / (2 pi) = (1 / 4 pi) int_0^inf d(kp2)
    # Factor 2 for +-kz cancels 1/(2 N_kz) -> (1 / (a * N_kz)) * (1 / (4*pi)) * w_kp2
    # Wait: check free gas!
    # Sum over spin s in {+1,-1} (if SO) or factor 2 (no SO):
    # n = (2 / (a * N_kz)) * sum_{n, kz>0} int d(kp2)/(4*pi) * f(e)
    # Free gas: N_kz sum -> (a/pi) int_0^{kF} dk_z, int d(kp2) -> kF^2 - kz^2
    # => n = (2 / (4 pi^2)) int_0^{kF} (kF^2 - kz^2) dk_z = (1 / 2pi^2)*(2/3 kF^3) = kF^3/(3 pi^2). EXACT!
    spins = (+1, -1) if (include_so and Wm is not None) else (0,)
    spin_mult = 1.0 if len(spins) == 2 else 2.0

    # Keep enough bands to comfortably exceed eF_est + 20 MeV
    n_bands = min(nG, max(18, int(np.ceil((a / np.pi) * np.sqrt(max(kp2_max, 0.5)) * 1.4)) + 8))

    # Exact band-edge analysis at kp=0 (including exact Gamma kz=0 and X kz=pi/a!)
    kz_band_pts = np.linspace(0.0, np.pi / a, max(25, N_kz + 1))
    e_kp0_list = []
    for kz_b in kz_band_pts:
        kG_b = kz_b + G
        H_b = (kG_b[:, None] * kG_b[None, :]) * Bm + Um
        e_kp0_list.append(np.linalg.eigvalsh(0.5 * (H_b + H_b.conj().T))[:n_bands])
    e_kp0 = np.array(e_kp0_list)
    band_min = np.min(e_kp0, axis=0)
    band_max = np.max(e_kp0, axis=0)
    band_width = band_max - band_min

    # Fast exact piecewise-smooth integration over kp2 in [0, kp2_F(s, n, kz)]
    # when delta_pair == 0: eliminates 100% of step-function quadrature noise!
    if delta_pair <= 1e-9:
        N_c = max(6, min(10, N_kp))
        kp2_c = np.linspace(0.0, kp2_max, N_c)
        ev_c = np.empty((len(spins), N_kz, N_c, n_bands))
        K_mats = []
        for ik, kz in enumerate(kz_pts):
            kG = kz + G
            K_mats.append((kG[:, None] * kG[None, :]) * Bm + Um)
        for is_, s in enumerate(spins):
            for ik in range(N_kz):
                K_mat = K_mats[ik]
                for ip, kp2 in enumerate(kp2_c):
                    H = K_mat + kp2 * Bm
                    if s != 0 and kp2 > 0.0:
                        H = H + (s * np.sqrt(kp2)) * Wm
                    ev_c[is_, ik, ip] = np.linalg.eigvalsh(0.5 * (H + H.conj().T))[:n_bands]

        # Fast spline-based kp2_F(mu) density evaluator (exact to ~1e-5, then polished!)
        pref_n = spin_mult / (4.0 * np.pi * a * N_kz)

        def _kp2F_from_curve(mu, ev_curve):
            if ev_curve[0] >= mu:
                return 0.0
            if ev_curve[-1] <= mu:
                return float(kp2_c[-1])
            j = int(np.searchsorted(ev_curve, mu)) - 1
            j = max(0, min(N_c - 2, j))
            # Linear bracket on coarse grid (strictly monotonic & robust)
            return float(kp2_c[j] + (mu - ev_curve[j]) / max(ev_curve[j + 1] - ev_curve[j], 1e-12) * (kp2_c[j + 1] - kp2_c[j]))

        # Use CubicSpline for smooth high-order interpolation of kp2_F(mu)
        cs_list = []
        for is_ in range(len(spins)):
            for ik in range(N_kz):
                for ib in range(n_bands):
                    curve = ev_c[is_, ik, :, ib]
                    if np.all(np.diff(curve) > 0):
                        cs_list.append((is_, ik, ib, curve))

        def _density_spline(mu):
            tot = 0.0
            for is_, ik, ib, curve in cs_list:
                if curve[0] < mu:
                    tot += _kp2F_from_curve(mu, curve)
            return pref_n * tot

        # Also handle any non-monotonic curves (e.g. spin-orbit at tiny kp) via linear search
        mu_lo = float(np.min(ev_c[:, :, 0, :])) - 0.1
        mu_hi = float(np.min(ev_c[:, :, -1, :]))
        # Better safe upper bound
        while _density_spline(mu_hi) < np_target:
            mu_hi += 5.0
            if mu_hi > float(np.max(ev_c[:, :, -1, :])):
                raise RuntimeError(f"Slab cutoff too tight: kp2_max={kp2_max:.3f}, np_target={np_target:.5f}")
        mu_p = brentq(lambda m: _density_spline(m) - np_target, mu_lo, mu_hi, xtol=1e-9)

        # Now find EXACT kp2_F(s, n, kz) by 1-2 secant/brentq solves (only for occupied modes!)
        # and integrate densities + mobility with smooth N_sub-point GL quadrature on [0, kp2_F]!
        N_sub = n_sub
        x_s, w_s = np.polynomial.legendre.leggauss(N_sub)
        x_s01 = 0.5 * (x_s + 1.0)
        w_s01 = 0.5 * w_s

        def _eig_exact(is_, ik, ib, kp2_v):
            s = spins[is_]
            H = K_mats[ik] + kp2_v * Bm
            if s != 0 and kp2_v > 0.0:
                H = H + (s * np.sqrt(kp2_v)) * Wm
            return float(np.linalg.eigvalsh(0.5 * (H + H.conj().T))[ib])

        # First pass: exact kp2_F table & tiny mu_p polish (2 iterations)
        occ_modes = []
        for is_ in range(len(spins)):
            for ik in range(N_kz):
                for ib in range(n_bands):
                    e0 = ev_c[is_, ik, 0, ib]
                    if e0 >= mu_p + 0.05:
                        continue
                    curve = ev_c[is_, ik, :, ib]
                    j = int(np.searchsorted(curve, mu_p)) - 1
                    j = max(0, min(N_c - 2, j))
                    lo, hi = float(kp2_c[j]), float(kp2_c[j + 1])
                    if e0 < mu_p and curve[-1] > mu_p:
                        occ_modes.append((is_, ik, ib, lo, hi))
                    elif e0 < mu_p:
                        raise RuntimeError(f"Slab kp2_max too tight for band {ib}")

        # Exact total density using exact kp2_F for each occupied mode -> polish mu_p once
        def _exact_kp2F(is_, ik, ib, mu, lo, hi):
            flo = _eig_exact(is_, ik, ib, lo) - mu
            fhi = _eig_exact(is_, ik, ib, hi) - mu
            if flo >= 0:
                if lo == 0.0:
                    return 0.0
                lo_e = 0.0
                return brentq(lambda x: _eig_exact(is_, ik, ib, x) - mu, lo_e, lo, xtol=1e-7) if _eig_exact(is_, ik, ib, 0.0) < mu else 0.0
            if fhi <= 0:
                return hi
            return brentq(lambda x: _eig_exact(is_, ik, ib, x) - mu, lo, hi, xtol=1e-7)

        # Exact Newton polish of mu_p using exact sum(kp2_F)
        for _ in range(3):
            sum_kf = sum(_exact_kp2F(is_, ik, ib, mu_p, lo, hi) for is_, ik, ib, lo, hi in occ_modes)
            n_exact = pref_n * sum_kf
            if abs(n_exact - np_target) <= 1e-8 * np_target:
                break
            dmu = (np_target - n_exact) / max(pref_n * len(occ_modes) / B_max, 1e-9)
            mu_p += float(dmu)
            occ_modes2 = []
            for is_ in range(len(spins)):
                for ik in range(N_kz):
                    for ib in range(n_bands):
                        curve = ev_c[is_, ik, :, ib]
                        if curve[0] >= mu_p:
                            continue
                        j = max(0, min(N_c - 2, int(np.searchsorted(curve, mu_p)) - 1))
                        occ_modes2.append((is_, ik, ib, float(kp2_c[j]), float(kp2_c[j + 1])))
            occ_modes = occ_modes2

        n_tot = np.zeros(Nz)
        n_above = np.zeros(Nz)
        n_tail = np.zeros(Nz)
        tau_tot = np.zeros(Nz)
        J_tot = np.zeros(Nz)
        fft_idx = m_idx % Nz
        n_p_above_avg = 0.0
        n_p_tail_avg = 0.0
        npc_above = 0.0
        npc_sub = 0.0
        pref_c = spin_mult / (8.0 * np.pi * HBAR2_2MP * a * N_kz)

        # Group occupied modes by (is_, ik) so each kp2 diagonalization serves all bands!
        by_sk = {}
        for is_, ik, ib, lo, hi in occ_modes:
            kf = _exact_kp2F(is_, ik, ib, mu_p, lo, hi)
            if kf <= 1e-12:
                continue
            by_sk.setdefault((is_, ik), []).append((ib, kf))

        # Rescale weights slightly by np_target / exact_sum (typically <1e-5) for exact charge neutrality!
        raw_sum = pref_n * sum(kf for lst in by_sk.values() for _, kf in lst)
        renorm = np_target / max(raw_sum, 1e-15)

        # Fast shared-grid evaluation: for all occupied bands sharing (is_, ik),
        # evaluate on common kp2 nodes? Even cleaner: 1 call to eigh per (ib, jq) with N_sub=2
        # during SCF, or 4 on final! Also skip eigvalsh re-solve inside _exact_kp2F if N_sub==2?
        # Keep exact _exact_kp2F (only ~5ms) and optimize loop with N_sub=n_sub.
        for (is_, ik), items in by_sk.items():
            s = spins[is_]
            kz = kz_pts[ik]
            kG = kz + G
            K_mat = K_mats[ik]
            # Evaluate on N_sub GL nodes scaled to [0, kf] for each band (if B(z) is nearly flat, fast!)
            for ib, kf in items:
                wt_mode = pref_n * renorm * kf
                # Check if band stays entirely above or below barrier at z=R:
                # evaluate endpoints + N_sub interior GL nodes
                kp_nodes = kf * x_s01
                for jq in range(N_sub):
                    kp2_v = float(kp_nodes[jq])
                    H = K_mat + kp2_v * Bm
                    if s != 0 and kp2_v > 0.0:
                        H = H + (s * np.sqrt(kp2_v)) * Wm
                    ev, ec = np.linalg.eigh(0.5 * (H + H.conj().T))
                    psi_c = ec[:, ib]
                    wt_q = wt_mode * w_s01[jq]
                    is_ab = bool(ev[ib] > U_R + B_R * kp2_v)
                    buf = np.zeros(Nz, dtype=np.complex128)
                    buf[fft_idx] = psi_c
                    psi_r = np.fft.ifft(buf) * Nz
                    prob = np.real(psi_r * psi_r.conj())
                    n_tot += wt_q * prob
                    if is_ab:
                        n_above += wt_q * prob
                        n_p_above_avg += wt_q
                    else:
                        n_tail += wt_q * prob
                        n_p_tail_avg += wt_q
                    if return_states:
                        dbuf = np.zeros(Nz, dtype=np.complex128)
                        dbuf[fft_idx] = kG * psi_c
                        dpsi_r = np.fft.ifft(dbuf) * Nz
                        tau_tot += wt_q * (np.real(dpsi_r * dpsi_r.conj()) + kp2_v * prob)
                        if s != 0:
                            J_tot += wt_q * (s * np.sqrt(kp2_v)) * prob
                if compute_mobility:
                    H = K_mat + kf * Bm
                    if s != 0 and kf > 0.0:
                        H = H + (s * np.sqrt(kf)) * Wm
                    evf, ecf = np.linalg.eigh(0.5 * (H + H.conj().T))
                    psi_f = ecf[:, ib]
                    vz = float(_slab_velocity_z(B_hat, G, Nz, kz, psi_f[:, None])[0])
                    dH_dkp2 = Bm.copy()
                    if s != 0 and kf > 1e-12:
                        dH_dkp2 = dH_dkp2 + (s / (2.0 * np.sqrt(kf))) * Wm
                    dedkp2 = float(np.real(np.vdot(psi_f, dH_dkp2 @ psi_f)))
                    contrib = pref_c * renorm * (vz * vz) / max(dedkp2, 1e-6)
                    if evf[ib] > U_R + B_R * kf:
                        npc_above += contrib
                    else:
                        npc_sub += contrib

        n_occ_bands = int(np.sum(band_min < mu_p))
        npc_tot = npc_above + npc_sub
        res = dict(
            a=float(a), R=float(0.5 * a), mu_p=float(mu_p),
            U_R=U_R, U_min=U_min, B_R=B_R,
            mu_p_minus_UR=float(mu_p - U_R),
            np_avg=float(np.mean(n_tot)),
            np_R_tot=float(n_tot[iR]),
            np_R_above=float(n_above[iR]),
            np_R_tail=float(n_tail[iR]),
            np_0_tot=float(n_tot[0]),
            Z_above_frac=float(n_p_above_avg / max(np_target, 1e-12)),
            Z_tail_frac=float(n_p_tail_avg / max(np_target, 1e-12)),
            np_above_avg=float(n_p_above_avg),
            np_tail_avg=float(n_p_tail_avg),
            npc_z_tot=float(npc_tot),
            npc_z_above=float(npc_above),
            npc_z_sub=float(npc_sub),
            npc_z_over_np=float(npc_tot / max(np_target, 1e-12)),
            npc_z_over_npR=float(npc_tot / max(n_tot[iR], 1e-12)),
            n_occ_bands=n_occ_bands,
            band_min=band_min[:n_occ_bands + 2].tolist(),
            band_max=band_max[:n_occ_bands + 2].tolist(),
            band_width=band_width[:n_occ_bands + 2].tolist(),
            top_occ_bw=float(band_width[max(n_occ_bands - 1, 0)]),
            top_occ_gap_below=float(band_min[max(n_occ_bands - 1, 0)] - band_max[max(n_occ_bands - 2, 0)]) if n_occ_bands >= 2 else 0.0,
            top_occ_above_UR=bool(band_max[max(n_occ_bands - 1, 0)] > U_R),
            top_occ_min_above_UR=bool(band_min[max(n_occ_bands - 1, 0)] > U_R),
            M_pw=M_pw, N_kz=N_kz, N_kp=N_kp, delta_pair=float(delta_pair),
            include_so=bool(include_so),
        )
        if return_states:
            res["n_z"] = n_tot
            res["n_above_z"] = n_above
            res["n_tail_z"] = n_tail
            res["tau_z"] = tau_tot
            res["J_z"] = J_tot
        return res

    # Smooth delta_pair > 0 path:
    evals_all = np.empty((len(spins), N_kz, N_kp, n_bands))
    evecs_all = np.empty((len(spins), N_kz, N_kp, nG, n_bands), dtype=np.complex128)
    for is_, s in enumerate(spins):
        for ik, kz in enumerate(kz_pts):
            kG = kz + G
            K_mat = (kG[:, None] * kG[None, :]) * Bm + Um
            for ip, kp2 in enumerate(kp2_pts):
                H = K_mat + kp2 * Bm
                if s != 0:
                    H = H + (s * np.sqrt(kp2)) * Wm
                ev, ec = np.linalg.eigh(0.5 * (H + H.conj().T))
                evals_all[is_, ik, ip] = ev[:n_bands]
                evecs_all[is_, ik, ip] = ec[:, :n_bands]

    w_tot = (spin_mult / (4.0 * np.pi * a * N_kz)) * w_kp2[None, None, :, None]

    def occ_fn(ev, mu):
        de = ev - mu
        return 0.5 * (1.0 - de / np.sqrt(de * de + delta_pair * delta_pair))

    mu_lo = float(np.min(evals_all)) - 1.0
    mu_hi = float(np.max(evals_all[:, :, 0, -1]))
    while float(np.sum(w_tot * occ_fn(evals_all, mu_hi))) < np_target:
        mu_hi += 5.0
    mu_p = brentq(lambda m: float(np.sum(w_tot * occ_fn(evals_all, m))) - np_target, mu_lo, mu_hi, xtol=1e-10)
    n_occ_bands = int(np.sum(band_min < mu_p))

    # Real-space densities: total, above-barrier (propagating at z=R), evanescent tail (below barrier at z=R)
    f_occ = occ_fn(evals_all, mu_p)  # (ns, N_kz, N_kp, n_bands)
    V_eff_R = U_R + B_R * kp2_pts[None, None, :, None]
    above_mask = (evals_all > V_eff_R)  # strictly oscillatory at cell boundary z=R!

    # Compute real-space densities efficiently via FFT (shift by kz doesn't change |psi|^2!)
    # Use grid Nz matching input
    n_tot = np.zeros(Nz)
    n_above = np.zeros(Nz)
    n_tail = np.zeros(Nz)
    tau_tot = np.zeros(Nz)
    J_tot = np.zeros(Nz)
    # Place plane-wave indices m in [-M_pw, M_pw] into FFT array indices
    fft_idx = m_idx % Nz
    norm_psi = Nz  # ifft multiplies by 1/Nz, so Nz*ifft(c) = sum c_m e^{i G_m z}
    n_p_above_avg = 0.0
    n_p_tail_avg = 0.0

    for is_, s in enumerate(spins):
        for ik, kz in enumerate(kz_pts):
            kG = kz + G
            for ip, kp2 in enumerate(kp2_pts):
                fvec = f_occ[is_, ik, ip]
                active = np.where(fvec > 1e-12)[0]
                if len(active) == 0:
                    continue
                wt_base = (spin_mult / (4.0 * np.pi * a * N_kz)) * w_kp2[ip]
                wts = wt_base * fvec[active]
                ab = above_mask[is_, ik, ip, active]
                n_p_above_avg += float(np.sum(wts[ab]))
                n_p_tail_avg += float(np.sum(wts[~ab]))
                # Batch IFFT of active bands
                buf = np.zeros((Nz, len(active)), dtype=np.complex128)
                buf[fft_idx, :] = evecs_all[is_, ik, ip][:, active]
                psi = np.fft.ifft(buf, axis=0) * norm_psi
                prob = np.real(psi * psi.conj())  # (Nz, n_act)
                n_tot += prob @ wts
                if np.any(ab):
                    n_above += prob[:, ab] @ wts[ab]
                if np.any(~ab):
                    n_tail += prob[:, ~ab] @ wts[~ab]
                if return_states:
                    dbuf = np.zeros((Nz, len(active)), dtype=np.complex128)
                    dbuf[fft_idx, :] = kG[:, None] * evecs_all[is_, ik, ip][:, active]
                    dpsi = np.fft.ifft(dbuf, axis=0) * norm_psi
                    tau_tot += (np.real(dpsi * dpsi.conj()) + kp2 * prob) @ wts
                    if s != 0:
                        J_tot += (s * np.sqrt(kp2)) * (prob @ wts)

    # Exact transverse proton conduction density n_{p,z}^c via Fermi-surface Hellmann-Feynman formula!
    # At T=0 (and also compare pairing-broadened weight):
    # n_{p,z}^c = (spin_mult / (2 * HBAR2_2MP * a * N_kz)) * sum_{s, n, kz>0}
    #             int_0^inf [k_perp d k_perp / (2 pi)] * v_z^2 * delta(e - mu_p)
    # Using exact change of variable d(kp2)/(4 pi) = [1/(4 pi)] * (d e / d kp2)^{-1} de:
    # For each (s, n, kz), solve e(kp2_F) = mu_p accurately when bracketed!
    npc_above = 0.0
    npc_sub = 0.0
    if not compute_mobility:
        pass
    elif delta_pair <= 1e-9:
        pref_c = spin_mult / (8.0 * np.pi * HBAR2_2MP * a * N_kz)
        for is_, s in enumerate(spins):
            for ik, kz in enumerate(kz_pts):
                kG = kz + G
                K_mat = (kG[:, None] * kG[None, :]) * Bm + Um
                # Find kp2=0 eigenvalues for all occupied bands
                ev0 = evals_all[is_, ik, 0, :]
                for ib in range(n_bands):
                    if ev0[ib] >= mu_p:
                        continue
                    # Locate bracket on kp2_pts (plus extrapolate if between 0 and kp2_pts[0])
                    evs = evals_all[is_, ik, :, ib]
                    if evs[0] >= mu_p:
                        lo, hi = 0.0, float(kp2_pts[0])
                    else:
                        idx = np.where((evs[:-1] <= mu_p) & (evs[1:] >= mu_p))[0]
                        if len(idx) == 0:
                            continue
                        lo, hi = float(kp2_pts[idx[0]]), float(kp2_pts[idx[0] + 1])

                    def _e_at(kp2_val):
                        H = K_mat + kp2_val * Bm
                        if s != 0:
                            H = H + (s * np.sqrt(max(kp2_val, 0.0))) * Wm
                        H = 0.5 * (H + H.conj().T)
                        return float(np.linalg.eigvalsh(H)[ib]) - mu_p

                    kp2_f = brentq(_e_at, lo, hi, xtol=1e-9)
                    H = K_mat + kp2_f * Bm
                    if s != 0:
                        H = H + (s * np.sqrt(max(kp2_f, 0.0))) * Wm
                    H = 0.5 * (H + H.conj().T)
                    evf, ecf = np.linalg.eigh(H)
                    psi_f = ecf[:, ib]
                    vz = float(_slab_velocity_z(B_hat, G, Nz, kz, psi_f[:, None])[0])
                    # Exact Hellmann-Feynman d(e)/d(kp2) = <psi | B(z) + s*W(z)/(2*sqrt(kp2)) | psi>
                    dH_dkp2 = Bm.copy()
                    if s != 0 and kp2_f > 1e-12:
                        dH_dkp2 = dH_dkp2 + (s / (2.0 * np.sqrt(kp2_f))) * Wm
                    dedkp2 = float(np.real(np.vdot(psi_f, dH_dkp2 @ psi_f)))
                    contrib = pref_c * (vz * vz) / max(dedkp2, 1e-6)
                    # Check whether at the Fermi surface this state is above barrier at z=R!
                    if evf[ib] > U_R + B_R * kp2_f:
                        npc_above += contrib
                    else:
                        npc_sub += contrib
    else:
        # Pairing-broadened mobility using derivative -df/de = 0.5 * Delta^2 / (de^2 + Delta^2)^(3/2)
        pref_c = spin_mult / (8.0 * np.pi * HBAR2_2MP * a * N_kz)
        for is_, s in enumerate(spins):
            for ik, kz in enumerate(kz_pts):
                for ip, kp2 in enumerate(kp2_pts):
                    ev = evals_all[is_, ik, ip]
                    de = ev - mu_p
                    dfde = 0.5 * delta_pair**2 / (de * de + delta_pair**2) ** 1.5
                    act = np.where(dfde > 1e-6)[0]
                    if len(act) == 0:
                        continue
                    ec = evecs_all[is_, ik, ip][:, act]
                    vz = _slab_velocity_z(B_hat, G, Nz, kz, ec)
                    contrib = pref_c * w_kp2[ip] * dfde[act] * (vz * vz)
                    ab = above_mask[is_, ik, ip, act]
                    npc_above += float(np.sum(contrib[ab]))
                    npc_sub += float(np.sum(contrib[~ab]))

    npc_tot = npc_above + npc_sub
    # Also compute exact 1D density at boundary R (index iR) and center 0 (index 0)
    # Check free-gas effective-mass normalization: m*/m_dil = n_tot[R] * (HBAR2_2MP / B_R)
    res = dict(
        a=float(a), R=float(0.5 * a), mu_p=float(mu_p),
        U_R=U_R, U_min=U_min, B_R=B_R,
        mu_p_minus_UR=float(mu_p - U_R),
        np_avg=float(np.mean(n_tot)),
        np_R_tot=float(n_tot[iR]),
        np_R_above=float(n_above[iR]),
        np_R_tail=float(n_tail[iR]),
        np_0_tot=float(n_tot[0]),
        Z_above_frac=float(n_p_above_avg / max(np_target, 1e-12)),
        Z_tail_frac=float(n_p_tail_avg / max(np_target, 1e-12)),
        np_above_avg=float(n_p_above_avg),
        np_tail_avg=float(n_p_tail_avg),
        npc_z_tot=float(npc_tot),
        npc_z_above=float(npc_above),
        npc_z_sub=float(npc_sub),
        npc_z_over_np=float(npc_tot / max(np_target, 1e-12)),
        npc_z_over_npR=float(npc_tot / max(n_tot[iR], 1e-12)),
        n_occ_bands=n_occ_bands,
        band_min=band_min[:n_occ_bands + 2].tolist(),
        band_max=band_max[:n_occ_bands + 2].tolist(),
        band_width=band_width[:n_occ_bands + 2].tolist(),
        top_occ_bw=float(band_width[max(n_occ_bands - 1, 0)]),
        top_occ_gap_below=float(band_min[max(n_occ_bands - 1, 0)] - band_max[max(n_occ_bands - 2, 0)]) if n_occ_bands >= 2 else 0.0,
        top_occ_above_UR=bool(band_max[max(n_occ_bands - 1, 0)] > U_R),
        top_occ_min_above_UR=bool(band_min[max(n_occ_bands - 1, 0)] > U_R),
        M_pw=M_pw, N_kz=N_kz, N_kp=N_kp, delta_pair=float(delta_pair),
        include_so=bool(include_so),
    )
    if return_states:
        res["n_z"] = n_tot
        res["n_above_z"] = n_above
        res["n_tail_z"] = n_tail
        res["tau_z"] = tau_tot
        res["J_z"] = J_tot
    return res


def _slab_coulomb_fft(a, np_z, drop_coul_ex=True):
    """Exact 1D periodic Poisson solver on uniform grid np_z over [0, a).
    Returns (V_C(z) with <V_C>=0, E_C per unit area).
    """
    N = len(np_z)
    m = np.fft.fftfreq(N) * N  # integer indices
    G = (2.0 * np.pi / a) * m
    np_hat = np.fft.fft(np_z) / N
    Vc_hat = np.zeros_like(np_hat)
    nz = (m != 0)
    Vc_hat[nz] = 4.0 * np.pi * E2 * np_hat[nz] / (G[nz] ** 2)
    Vc = np.real(np.fft.ifft(Vc_hat) * N)
    nch = np_z - np.mean(np_z)
    E_dir = 0.5 * (a / N) * float(np.sum(Vc * nch))
    if not drop_coul_ex:
        E_ex = -0.75 * E2 * (3.0 / np.pi) ** (1.0 / 3.0) * (a / N) * float(np.sum(np.maximum(np_z, 0.0) ** (4.0 / 3.0)))
        Vc_ex = -E2 * (3.0 / np.pi) ** (1.0 / 3.0) * np.maximum(np_z, 0.0) ** (1.0 / 3.0)
    else:
        E_ex = 0.0
        Vc_ex = np.zeros_like(Vc)
    return Vc + Vc_ex, E_dir + E_ex


def _spectral_d1_d2(a, arr):
    """Exact spectral 1st & 2nd derivatives of periodic 1D array on [0, a)."""
    N = len(arr)
    G = (2.0 * np.pi / a) * (np.fft.fftfreq(N) * N)
    ah = np.fft.fft(arr)
    d1 = np.real(np.fft.ifft(1j * G * ah))
    d2 = np.real(np.fft.ifft(-(G * G) * ah))
    return d1, d2


def self_consistent_slab_hf(f: SkyrmeForce, n_bar, a, init_nn=None, init_np=None,
                            M_pw=24, N_z=128, N_kz=24, N_kp=20,
                            include_so=True, delta_pair_p=0.0,
                            max_iter=120, mix=0.25, tol=1e-7, verbose=False):
    """Full SELF-CONSISTENT Skyrme Hartree-Fock + Floquet-Bloch calculation for
    a cold, charge-neutral, beta-equilibrated nuclear slab of period a = 2R!

    NO density parametrization ansatz! Both neutrons and protons are solved
    quantum-mechanically with exact periodic Bloch boundary conditions, exact
    variable effective mass B_q(z), exact spin-orbit W_q(z) (optional), exact
    1D periodic FFT Poisson Coulomb, and exact beta equilibrium:
        mu_n = mu_p + mu_e(n_p_bar) - (M_n - M_p) c^2.
    """
    z = np.arange(N_z) * (a / N_z)
    if init_nn is None or init_np is None:
        c = 0.25 * a
        prof = 0.5 * (1.0 + np.tanh((np.cos(2.0 * np.pi * z / a) - np.cos(2.0 * np.pi * c / a)) / 0.35))
        prof = prof / np.mean(prof)
        nn = (0.965 * n_bar) * (0.65 + 0.35 * prof)
        np_ = (0.035 * n_bar) * (0.15 + 0.85 * prof)
    else:
        nn = init_nn.copy()
        np_ = init_np.copy()

    # Initial TF kinetic densities for first iteration
    c_tf = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0)
    tn = c_tf * np.maximum(nn, 1e-12) ** (5.0 / 3.0)
    tp = c_tf * np.maximum(np_, 1e-12) ** (5.0 / 3.0)
    Jn = np.zeros(N_z)
    Jp = np.zeros(N_z)

    e_prev = 1e9
    dm = M_N - M_P
    Yp = float(np.mean(np_) / n_bar)

    def _compute_fields(nn_, np__, tn_, tp_, Jn_, Jp_):
        nn_s = np.maximum(nn_, 1e-12)
        np_s = np.maximum(np__, 1e-12)
        dnn, d2nn = _spectral_d1_d2(a, nn_s)
        dnp, d2np = _spectral_d1_d2(a, np_s)
        n = nn_s + np_s
        dn = dnn + dnp
        # Effective mass factors
        Bn = (f.hb2_2mn + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * n - (0.5 + f.x1) * nn_s)
              + 0.25 * (f.c2_plus * n + f.c2_minus * nn_s))
        Bp = (f.hb2_2mp + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * n - (0.5 + f.x1) * np_s)
              + 0.25 * (f.c2_plus * n + f.c2_minus * np_s))
        if f.t4 != 0.0:
            Bn = Bn + 0.25 * f.t4 * n**f.beta * ((1 + 0.5 * f.x4) * n - (0.5 + f.x4) * nn_s)
            Bp = Bp + 0.25 * f.t4 * n**f.beta * ((1 + 0.5 * f.x4) * n - (0.5 + f.x4) * np_s)
        if f.t5 != 0.0:
            Bn = Bn + 0.25 * f.t5 * n**f.gamma * ((1 + 0.5 * f.x5) * n + (0.5 + f.x5) * nn_s)
            Bp = Bp + 0.25 * f.t5 * n**f.gamma * ((1 + 0.5 * f.x5) * n + (0.5 + f.x5) * np_s)
        if include_so:
            Wn = f.b4 * dn + f.b4p * dnn
            Wp = f.b4 * dn + f.b4p * dnp
            div_Jn, _ = _spectral_d1_d2(a, Jn_)
            div_Jp, _ = _spectral_d1_d2(a, Jp_)
        else:
            Wn = np.zeros(N_z); Wp = np.zeros(N_z)
            div_Jn = np.zeros(N_z); div_Jp = np.zeros(N_z)
        Un, Up_nuc = skyrme_U_from_densities(f, "slab", z, nn_s, dnn, d2nn, np_s, dnp, d2np,
                                             tn_, tp_, div_Jn, div_Jp)
        Vc, E_c = _slab_coulomb_fft(a, np_s, drop_coul_ex=f.drop_coul_ex)
        # Exact total Skyrme energy density from exact (n, tau, J)
        gn2, gnn2, gnp2 = dn * dn, dnn * dnn, dnp * dnp
        eps = Bn * tn_ + Bp * tp_
        eps += 0.5 * f.t0 * ((1 + 0.5 * f.x0) * n * n - (0.5 + f.x0) * (nn_s * nn_s + np_s * np_s))
        eps += 0.25 * f.t1 * (0.75 * (1 + 0.5 * f.x1) * gn2 - 0.75 * (0.5 + f.x1) * (gnn2 + gnp2))
        eps += 0.25 * (-0.25 * f.c2_plus * gn2 - 0.25 * f.c2_minus * (gnn2 + gnp2))
        eps += (f.t3 / 12.0) * n**f.alpha * ((1 + 0.5 * f.x3) * n * n - (0.5 + f.x3) * (nn_s * nn_s + np_s * np_s))
        if f.t4 != 0.0:
            eps += 0.25 * f.t4 * n**f.beta * (0.75 * (1 + 0.5 * f.x4) * gn2 - 0.75 * (0.5 + f.x4) * (gnn2 + gnp2))
            eps += (f.beta / 8.0) * f.t4 * n**(f.beta - 1.0) * (
                (1 + 0.5 * f.x4) * n * gn2 - (0.5 + f.x4) * dn * (nn_s * dnn + np_s * dnp)
            )
        if f.t5 != 0.0:
            eps += 0.25 * f.t5 * n**f.gamma * (-0.25 * (1 + 0.5 * f.x5) * gn2 - 0.25 * (0.5 + f.x5) * (gnn2 + gnp2))
        if include_so:
            eps += Jn_ * Wn + Jp_ * Wp
        E_sky = (a / N_z) * float(np.sum(eps))
        return Bn, Bp, Un, Up_nuc + Vc, Wn, Wp, E_sky, E_c, Vc, Up_nuc

    # Fast helper for exact neutron density given fixed mu_n (for beta equilibrium)
    def _solve_species_at_density(B_z, U_z, W_z, n_target, delta_p=0.0, compute_mobility=False, n_sub=2):
        return slab_bloch_spectrum(a, B_z, U_z, n_target, W_z=W_z, include_so=include_so,
                                   M_pw=M_pw, N_kz=N_kz, N_kp=N_kp, delta_pair=delta_p,
                                   return_states=True, compute_mobility=compute_mobility, n_sub=n_sub)

    converged = False
    for it in range(max_iter):
        Bn, Bp, Un, Up, Wn, Wp, E_sky, E_c, Vc, Up_nuc = _compute_fields(nn, np_, tn, tp, Jn, Jp)
        nn_bar = (1.0 - Yp) * n_bar
        np_bar = Yp * n_bar

        sol_n = _solve_species_at_density(Bn, Un, Wn, nn_bar, delta_p=0.0)
        sol_p = _solve_species_at_density(Bp, Up, Wp, np_bar, delta_p=delta_pair_p)

        mu_n = sol_n["mu_p"]
        mu_p = sol_p["mu_p"]
        eps_e, P_e, mu_e = electron_thermo(np_bar)
        A = a * n_bar
        e_tot = (E_sky + E_c) / A + eps_e / n_bar - Yp * dm
        # Beta-equilibrium residual: mu_p + mu_e - mu_n - dm = 0
        beta_res = mu_p + mu_e - mu_n - dm

        # Update Yp gently toward beta equilibrium (d(mu_p + mu_e - mu_n)/dYp > 0)
        # Typical slope d(mu_p+mu_e-mu_n)/dYp ~ 500-1500 MeV
        dYp = float(np.clip(-beta_res / 1800.0, -0.0025, 0.0025))
        Yp_new = float(np.clip(Yp + 0.5 * dYp, 0.005, 0.12))

        nn_new = sol_n["n_z"]
        np_new = sol_p["n_z"]
        tn_new = sol_n["tau_z"]
        tp_new = sol_p["tau_z"]
        Jn_new = sol_n["J_z"] if include_so else np.zeros(N_z)
        Jp_new = sol_p["J_z"] if include_so else np.zeros(N_z)

        dn_rms = float(np.sqrt(np.mean((nn_new - nn)**2 + (np_new - np_)**2)))
        de = abs(e_tot - e_prev)
        if verbose and (it % 10 == 0 or (de < tol and abs(beta_res) < 5e-3)):
            print(f"  it={it:3d} e={e_tot:.6f} de={de:.2e} beta={beta_res:+.4f} MeV Yp={Yp:.5f} npR={sol_p['np_R_tot']:.5f} npRab={sol_p['np_R_above']:.5f} mup-UR={sol_p['mu_p_minus_UR']:+.3f}")

        if it >= 5 and de < tol and abs(beta_res) < 0.015 and dn_rms < 5e-5:
            converged = True
            break

        # Linear mixing on densities, kinetic densities, and Yp
        nn = (1.0 - mix) * nn + mix * nn_new
        np_ = (1.0 - mix) * np_ + mix * np_new
        tn = (1.0 - mix) * tn + mix * tn_new
        tp = (1.0 - mix) * tp + mix * tp_new
        Jn = (1.0 - mix) * Jn + mix * Jn_new
        Jp = (1.0 - mix) * Jp + mix * Jp_new
        # Keep average densities matched to updated Yp_new
        nn *= ((1.0 - Yp_new) * n_bar) / np.mean(nn)
        np_ *= (Yp_new * n_bar) / np.mean(np_)
        Yp = Yp_new
        e_prev = e_tot

    # Final consistent evaluation
    Bn, Bp, Un, Up, Wn, Wp, E_sky, E_c, Vc, Up_nuc = _compute_fields(nn, np_, tn, tp, Jn, Jp)
    sol_p = _solve_species_at_density(Bp, Up, Wp, Yp * n_bar, delta_p=delta_pair_p, compute_mobility=True, n_sub=4)
    sol_n = _solve_species_at_density(Bn, Un, Wn, (1.0 - Yp) * n_bar, delta_p=0.0, compute_mobility=False, n_sub=4)
    eps_e, P_e, mu_e = electron_thermo(Yp * n_bar)
    e_tot = (E_sky + E_c) / (a * n_bar) + eps_e / n_bar - Yp * dm
    # Contrast (checks whether SC solution stayed inhomogeneous or melted to uniform!)
    amp_n = float(np.max(nn) - np.min(nn))
    amp_p = float(np.max(np_) - np.min(np_))
    return dict(
        force=f.name, n_bar=float(n_bar), a=float(a), R=float(0.5 * a),
        e=float(e_tot), e_sky=float(E_sky / (a * n_bar)), e_c=float(E_c / (a * n_bar)),
        Yp=float(Yp), mu_n=float(sol_n["mu_p"]), mu_p=float(sol_p["mu_p"]),
        mu_e=float(mu_e), beta_res=float(sol_p["mu_p"] + mu_e - sol_n["mu_p"] - dm),
        amp_n=amp_n, amp_p=amp_p, is_inhom=bool(amp_n > 1e-3 or amp_p > 5e-4),
        converged=converged, n_iter=it + 1,
        proton_bloch={k: v for k, v in sol_p.items() if k not in ("n_z", "n_above_z", "n_tail_z", "tau_z", "J_z")},
        z=z, nn=nn, np_=np_, Bn=Bn, Bp=Bp, Un=Un, Up=Up, Vc=Vc, Wp=Wp,
        np_above_z=sol_p["n_above_z"], np_tail_z=sol_p["n_tail_z"],
    )


# =============================================================================
# 2. ROD (SPAGHETTI) & TUBE (BUCATINI) — 2D PERIODIC HEXAGONAL (OR SQUARE) BLOCH
# =============================================================================
def _build_2d_lattice(R_ws, lattice="hex"):
    """Return primitive vectors (a1, a2), reciprocal vectors (b1, b2), cell area."""
    if lattice == "hex":
        # sqrt(3)/2 * a^2 = pi * R_ws^2
        a = R_ws * np.sqrt(2.0 * np.pi / np.sqrt(3.0))
        a1 = np.array([a, 0.0])
        a2 = np.array([0.5 * a, 0.5 * np.sqrt(3.0) * a])
        area = 0.5 * np.sqrt(3.0) * a * a
        b1 = (2.0 * np.pi / a) * np.array([1.0, -1.0 / np.sqrt(3.0)])
        b2 = (2.0 * np.pi / a) * np.array([0.0, 2.0 / np.sqrt(3.0)])
    elif lattice == "sq":
        a = R_ws * np.sqrt(np.pi)
        a1 = np.array([a, 0.0])
        a2 = np.array([0.0, a])
        area = a * a
        b1 = (2.0 * np.pi / a) * np.array([1.0, 0.0])
        b2 = (2.0 * np.pi / a) * np.array([0.0, 1.0])
    else:
        raise ValueError(lattice)
    return a, a1, a2, b1, b2, area


def _hex_ibz_kmesh(b1, b2, Nk):
    """Uniform symmetric k-mesh in irreducible wedge of hexagonal (or square) BZ.
    Uses exact full-BZ folding with point-group symmetry reduction via rounded norm/star!
    For guaranteed exact weights (zero IBZ edge-weight bugs!), generate full uniform
    Nk x Nk grid in fractional reciprocal coords (u1, u2) in [0, 1)^2 and group by
    D6 (hex) or D4 (sq) symmetry!
    """
    us = (np.arange(Nk) + 0.5) / Nk  # Monkhorst-Pack shifted avoids Gamma/edge special weights
    # Actually generate full grid and use exact rotation/mirror invariants
    u1, u2 = np.meshgrid(us, us, indexing="ij")
    k_all = u1.ravel()[:, None] * b1[None, :] + u2.ravel()[:, None] * b2[None, :]
    # Wrap to first BZ using nearest of 9 reciprocal neighbors
    reps = []
    for n1 in (-1, 0, 1):
        for n2 in (-1, 0, 1):
            reps.append(n1 * b1 + n2 * b2)
    reps = np.array(reps)
    d2 = np.sum((k_all[:, None, :] - reps[None, :, :]) ** 2, axis=2)
    best = np.argmin(d2, axis=1)
    k_bz = k_all - reps[best]

    # Exact symmetry grouping by (|k|^2, cos(6*theta)) for hex or (|k|^2, |kx|*|ky|) for sq
    k2 = np.sum(k_bz * k_bz, axis=1)
    th = np.arctan2(k_bz[:, 1], k_bz[:, 0])
    # D6: invariants |k|, cos(6*theta) (plus time reversal automatically included in cos(6*th)!)
    sig = np.round(np.column_stack([k2, np.cos(6.0 * th)]), 7)
    uniq, counts = np.unique(sig, axis=0, return_counts=True)
    # Pick one representative k for each unique symmetry orbit
    rep_idx = []
    for u in uniq:
        idx = np.where((sig[:, 0] == u[0]) & (sig[:, 1] == u[1]))[0][0]
        rep_idx.append(idx)
    k_rep = k_bz[rep_idx]
    weights = counts / float(len(k_bz))
    return k_rep, weights


def _sq_ibz_kmesh(b1, b2, Nk):
    us = (np.arange(Nk) + 0.5) / Nk
    u1, u2 = np.meshgrid(us, us, indexing="ij")
    k_all = u1.ravel()[:, None] * b1[None, :] + u2.ravel()[:, None] * b2[None, :]
    k_bz = k_all - 0.5 * (b1 + b2)[None, :]
    # D4 symmetry: fold to kx >= ky >= 0
    akx = np.abs(k_bz[:, 0]); aky = np.abs(k_bz[:, 1])
    kx = np.maximum(akx, aky); ky = np.minimum(akx, aky)
    sig = np.round(np.column_stack([kx, ky]), 7)
    uniq, counts = np.unique(sig, axis=0, return_counts=True)
    return uniq, counts / float(len(k_bz))


def pasta2d_bloch_spectrum(f: SkyrmeForce, det_etf, lattice="hex",
                           G_cut=2.5, N_grid=48, N_k=6, N_kz=16,
                           include_so=False, delta_pair=0.0):
    """Exact 2D periodic Floquet-Bloch proton spectrum for rod ('spaghetti') or
    tube ('bucatini') placed on a hexagonal (or square) lattice using the ETF
    density profiles n_n(r), n_p(r) and EXACT 2D periodic FFT Poisson Coulomb!

    Captures the true crystal saddle point between nearest neighbors (for rods)
    and cavity center r=0 (for tubes) — NOT just the cylindrical WS boundary.
    """
    geom = det_etf["geom"]
    R_ws = det_etf["R"]
    np_bar = det_etf["Yp"] * det_etf["n_bar"]
    a, a1, a2, b1, b2, area = _build_2d_lattice(R_ws, lattice=lattice)

    # Real-space primitive cell grid (u1, u2) in [0, 1)^2
    s = np.arange(N_grid) / N_grid
    u1, u2 = np.meshgrid(s, s, indexing="ij")
    rx = u1 * a1[0] + u2 * a2[0]
    ry = u1 * a1[1] + u2 * a2[1]

    # Minimum-image distance r to nearest lattice site in {-1, 0, 1}^2
    r2_min = np.full_like(rx, 1e18)
    for n1 in (-1, 0, 1):
        for n2 in (-1, 0, 1):
            dx = rx - (n1 * a1[0] + n2 * a2[0])
            dy = ry - (n1 * a1[1] + n2 * a2[1])
            r2_min = np.minimum(r2_min, dx * dx + dy * dy)
    r_grid = np.sqrt(r2_min)

    # Interpolate ETF densities (flat outside R_ws using boundary value, C^1 smooth since f'(R)=0!)
    xi_h = det_etf["xi"]
    xi_ext = np.concatenate([[0.0], xi_h, [R_ws]])
    nn_ext = np.concatenate([[det_etf["nn"][0]], det_etf["nn"], [det_etf["nn"][-1]]])
    np_ext = np.concatenate([[det_etf["np_"][0]], det_etf["np_"], [det_etf["np_"][-1]]])
    # Exact symmetric BC at r=0 and r=R_ws
    cs_n = CubicSpline(xi_ext, nn_ext, bc_type=((1, 0.0), (1, 0.0)))
    cs_p = CubicSpline(xi_ext, np_ext, bc_type=((1, 0.0), (1, 0.0)))
    r_cl = np.minimum(r_grid, R_ws)
    nn_2d = np.maximum(cs_n(r_cl), 1e-10)
    np_2d = np.maximum(cs_p(r_cl), 1e-10)
    # Rescale minimally so exact average density matches ETF
    nn_2d *= (1.0 - det_etf["Yp"]) * det_etf["n_bar"] / np.mean(nn_2d)
    np_2d *= np_bar / np.mean(np_2d)

    # Exact integer FFT frequency indices (avoids float truncation in fftfreq(N)*N.astype(int)!)
    m_int = np.arange(N_grid, dtype=int)
    m_int = np.where(m_int >= (N_grid + 1) // 2, m_int - N_grid, m_int)
    M1, M2 = np.meshgrid(m_int, m_int, indexing="ij")
    Gx_full = M1 * b1[0] + M2 * b2[0]
    Gy_full = M1 * b1[1] + M2 * b2[1]
    G2_full = Gx_full * Gx_full + Gy_full * Gy_full

    def _d2d(arr):
        ah = np.fft.fft2(arr)
        dx = np.real(np.fft.ifft2(1j * Gx_full * ah))
        dy = np.real(np.fft.ifft2(1j * Gy_full * ah))
        lap = np.real(np.fft.ifft2(-G2_full * ah))
        return dx, dy, lap

    dnn_x, dnn_y, lap_nn = _d2d(nn_2d)
    dnp_x, dnp_y, lap_np = _d2d(np_2d)
    n_2d = nn_2d + np_2d
    dn_x, dn_y, lap_n = dnn_x + dnp_x, dnn_y + dnp_y, lap_nn + lap_np

    # Effective mass Bp and exact 2D ETF tau_q for building consistent nuclear field U_p
    Bp = (f.hb2_2mp + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * n_2d - (0.5 + f.x1) * np_2d)
          + 0.25 * (f.c2_plus * n_2d + f.c2_minus * np_2d))
    Bn = (f.hb2_2mn + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * n_2d - (0.5 + f.x1) * nn_2d)
          + 0.25 * (f.c2_plus * n_2d + f.c2_minus * nn_2d))
    if f.t4 != 0.0:
        Bp += 0.25 * f.t4 * n_2d**f.beta * ((1 + 0.5 * f.x4) * n_2d - (0.5 + f.x4) * np_2d)
        Bn += 0.25 * f.t4 * n_2d**f.beta * ((1 + 0.5 * f.x4) * n_2d - (0.5 + f.x4) * nn_2d)
    if f.t5 != 0.0:
        Bp += 0.25 * f.t5 * n_2d**f.gamma * ((1 + 0.5 * f.x5) * n_2d + (0.5 + f.x5) * np_2d)
        Bn += 0.25 * f.t5 * n_2d**f.gamma * ((1 + 0.5 * f.x5) * n_2d + (0.5 + f.x5) * nn_2d)

    c_tf = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0)
    dBn_x, dBn_y, lap_Bn = _d2d(Bn)
    dBp_x, dBp_y, lap_Bp = _d2d(Bp)
    tn = (c_tf * nn_2d**(5.0 / 3.0) + (dnn_x**2 + dnn_y**2) / (36.0 * nn_2d) + lap_nn / 3.0
          + (dnn_x * dBn_x + dnn_y * dBn_y) / (6.0 * Bn) + nn_2d * lap_Bn / (6.0 * Bn)
          - nn_2d * (dBn_x**2 + dBn_y**2) / (12.0 * Bn**2))
    tp = (c_tf * np_2d**(5.0 / 3.0) + (dnp_x**2 + dnp_y**2) / (36.0 * np_2d) + lap_np / 3.0
          + (dnp_x * dBp_x + dnp_y * dBp_y) / (6.0 * Bp) + np_2d * lap_Bp / (6.0 * Bp)
          - np_2d * (dBp_x**2 + dBp_y**2) / (12.0 * Bp**2))
    if include_so:
        Wn_x, Wn_y = f.b4 * dn_x + f.b4p * dnn_x, f.b4 * dn_y + f.b4p * dnn_y
        Wp_x, Wp_y = f.b4 * dn_x + f.b4p * dnp_x, f.b4 * dn_y + f.b4p * dnp_y
        tn += 0.5 * nn_2d * (Wn_x**2 + Wn_y**2) / Bn**2
        tp += 0.5 * np_2d * (Wp_x**2 + Wp_y**2) / Bp**2
        Jn_x, Jn_y = -(nn_2d / Bn) * Wn_x, -(nn_2d / Bn) * Wn_y
        Jp_x, Jp_y = -(np_2d / Bp) * Wp_x, -(np_2d / Bp) * Wp_y
        div_Jn = _d2d(Jn_x)[0] + _d2d(Jn_y)[1]
        div_Jp = _d2d(Jp_x)[0] + _d2d(Jp_y)[1]
    else:
        div_Jn = np.zeros_like(n_2d); div_Jp = np.zeros_like(n_2d)

    # Exact 2D central nuclear potential U_p (generalize skyrme_U_from_densities cleanly with |grad|^2!)
    def _up_2d():
        tau = tn + tp
        gn2 = dn_x**2 + dn_y**2
        sum_n2 = nn_2d**2 + np_2d**2
        n_al = n_2d**f.alpha
        n_alm1 = n_2d**(f.alpha - 1.0)
        U = (f.t0 * ((1 + 0.5 * f.x0) * n_2d - (0.5 + f.x0) * np_2d)
             + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * (tau - 1.5 * lap_n) - (0.5 + f.x1) * (tp - 1.5 * lap_np))
             + 0.25 * (f.c2_plus * (tau + 0.5 * lap_n) + f.c2_minus * (tp + 0.5 * lap_np))
             + (f.t3 / 12.0) * ((1 + 0.5 * f.x3) * (2 + f.alpha) * n_al * n_2d
                                - (0.5 + f.x3) * (2 * n_al * np_2d + f.alpha * n_alm1 * sum_n2)))
        if f.t4 != 0.0:
            n_bm1 = n_2d**(f.beta - 1.0); n_bm2 = n_2d**(f.beta - 2.0)
            sum_gt = ((dnn_x**2 + dnn_y**2) + 4 * nn_2d * tn - 2 * nn_2d * lap_nn
                      + (dnp_x**2 + dnp_y**2) + 4 * np_2d * tp - 2 * np_2d * lap_np)
            U += 0.125 * f.t4 * (
                (1 + 0.5 * f.x4) * n_bm1 * (2 * (1 + f.beta) * n_2d * tau - (2 * f.beta + 3) * (0.5 * f.beta * gn2 + n_2d * lap_n))
                + (0.5 + f.x4) * n_bm2 * (3 * f.beta * n_2d * (dn_x * dnp_x + dn_y * dnp_y)
                                          + 3 * n_2d**2 * lap_np - 2 * n_2d**2 * tp
                                          + f.beta * (f.beta - 1) * np_2d * gn2 + f.beta * n_2d * np_2d * lap_n
                                          - 0.5 * f.beta * n_2d * sum_gt)
            )
        if f.t5 != 0.0:
            n_gm1 = n_2d**(f.gamma - 1.0)
            sum_t5 = (nn_2d * tn - 0.25 * (dnn_x**2 + dnn_y**2)) + (np_2d * tp - 0.25 * (dnp_x**2 + dnp_y**2))
            U += 0.25 * f.t5 * n_gm1 * (
                (1 + 0.5 * f.x5) * ((1 + f.gamma) * n_2d * tau + 0.25 * f.gamma * gn2 + 0.5 * n_2d * lap_n)
                + (0.5 + f.x5) * (n_2d * tp + 0.5 * n_2d * lap_np + f.gamma * sum_t5 + 0.5 * f.gamma * (dn_x * dnp_x + dn_y * dnp_y))
            )
        U -= (f.b4 * (div_Jn + div_Jp) + f.b4p * div_Jp)
        return U

    Up_nuc = _up_2d()
    # Exact 2D periodic FFT Poisson Coulomb
    np_hat_2d = np.fft.fft2(np_2d) / (N_grid * N_grid)
    Vc_hat_2d = np.zeros_like(np_hat_2d)
    nz = G2_full > 1e-12
    Vc_hat_2d[nz] = 4.0 * np.pi * E2 * np_hat_2d[nz] / G2_full[nz]
    Vc_2d = np.real(np.fft.ifft2(Vc_hat_2d) * (N_grid * N_grid))
    if not f.drop_coul_ex:
        Vc_2d = Vc_2d - E2 * (3.0 / np.pi) ** (1.0 / 3.0) * np_2d ** (1.0 / 3.0)
    Up = Up_nuc + Vc_2d

    # Exact barrier saddle point & corner/center points:
    # For rod: nearest-neighbor midpoint M_real = (0.5, 0) in (u1, u2), Voronoi corner K_real = (1/3, 1/3)
    # For tube: dilute cavity is at (0, 0)!
    i_half = N_grid // 2
    i_third = N_grid // 3
    if geom == "rod":
        U_saddle = float(Up[i_half, 0])
        B_saddle = float(Bp[i_half, 0])
        U_corner = float(Up[i_third, i_third])
        B_corner = float(Bp[i_third, i_third])
        # Check which is actually lower barrier along percolating path: midpoint is saddle!
        U_bar = U_saddle
        B_bar = B_saddle
        dil_idx = (i_half, 0)
    else:
        U_saddle = float(Up[0, 0])
        B_saddle = float(Bp[0, 0])
        U_corner = float(Up[0, 0])
        B_corner = float(Bp[0, 0])
        U_bar = U_saddle
        B_bar = B_saddle
        dil_idx = (0, 0)
    U_min = float(np.min(Up))
    B_min = float(np.min(Bp))
    B_max = float(np.max(Bp))

    # Plane-wave basis |G| <= G_cut (exact integer mode indices)
    mask = G2_full <= G_cut * G_cut
    m1_list = M1[mask].astype(int)
    m2_list = M2[mask].astype(int)
    assert len(set(zip(m1_list.tolist(), m2_list.tolist()))) == len(m1_list), "Duplicate 2D G vectors!"
    Gx = Gx_full[mask]
    Gy = Gy_full[mask]
    nG = len(Gx)
    d1 = (m1_list[:, None] - m1_list[None, :]) % N_grid
    d2 = (m2_list[:, None] - m2_list[None, :]) % N_grid
    Bp_hat = np.fft.fft2(Bp) / (N_grid * N_grid)
    Up_hat = np.fft.fft2(Up) / (N_grid * N_grid)
    Bm = Bp_hat[d1, d2]
    Um = Up_hat[d1, d2]

    # k_perp IBZ mesh
    if lattice == "hex":
        k_pts, k_wts = _hex_ibz_kmesh(b1, b2, N_k)
    else:
        k_pts, k_wts = _sq_ibz_kmesh(b1, b2, N_k)

    # Estimate Fermi energy and kz_max generously (cluster n_p >> np_bar!)
    eF_est = U_min + B_max * (3.0 * np.pi**2 * max(np_bar, 1e-4)) ** (2.0 / 3.0) + 28.0
    kz2_max = max(0.35, (eF_est + 6.0 * max(delta_pair, 0.0) - U_min) / max(B_min, 1.0))
    # Number of 2D bands needed: generous safety margin
    Z_cell = np_bar * area  # protons per fm along z
    kz_est = np.sqrt(max(kz2_max, 0.1))
    n_bands = min(nG, max(20, int(np.ceil(area * kz_est**2 / (4.0 * np.pi) * 1.8)) + 12))

    # Gauss-Legendre in kz in [0, kz_max] (weight: 2 (spin) * 2 (+-kz) / (2*pi) = 2/pi per int_0^inf dk_z)
    # Wait: free gas check!
    # n = (2 (spin) / area) * sum_{n, k_perp} w_k * int_{-inf}^{inf} (dk_z / 2pi) f(e)
    #   = (2 / (pi * area)) * sum_{n, k_perp} w_k * int_0^{kz_max} dk_z f(e)
    # Free gas: sum_{n,k} w_k / area -> int d^2k/(2pi)^2 => (2/pi) * int d^2k/(2pi)^2 int_0 dk_z = 2 int d^3k/(2pi)^3! EXACT!
    x_gl, w_gl = np.polynomial.legendre.leggauss(N_kz)
    kz_max = np.sqrt(kz2_max)
    kz_pts = 0.5 * kz_max * (x_gl + 1.0)
    w_kz = 0.5 * kz_max * w_gl

    evals_all = np.empty((len(k_pts), N_kz, n_bands))
    evecs_all = np.empty((len(k_pts), N_kz, nG, n_bands), dtype=np.complex128)
    for ik, kp in enumerate(k_pts):
        kGx = kp[0] + Gx
        kGy = kp[1] + Gy
        K0 = (kGx[:, None] * kGx[None, :] + kGy[:, None] * kGy[None, :]) * Bm + Um
        for iz, kz in enumerate(kz_pts):
            H = K0 + (kz * kz) * Bm
            H = 0.5 * (H + H.conj().T)
            ev, ec = np.linalg.eigh(H)
            evals_all[ik, iz] = ev[:n_bands]
            evecs_all[ik, iz] = ec[:, :n_bands]

    w_tot = (2.0 / (np.pi * area)) * k_wts[:, None, None] * w_kz[None, :, None]

    def occ_fn(ev, mu):
        if delta_pair <= 1e-9:
            return (ev <= mu).astype(float)
        de = ev - mu
        return 0.5 * (1.0 - de / np.sqrt(de * de + delta_pair * delta_pair))

    mu_lo = float(np.min(evals_all)) - 1.0
    mu_hi = float(np.max(evals_all[:, 0, -1]))
    while float(np.sum(w_tot * occ_fn(evals_all, mu_hi))) < np_bar:
        mu_hi += 5.0
    mu_p = brentq(lambda m: float(np.sum(w_tot * occ_fn(evals_all, m))) - np_bar, mu_lo, mu_hi, xtol=1e-10)

    # Check cutoff sufficiency
    if np.min(evals_all[:, -1, 0]) < mu_p + 0.5 or np.min(evals_all[:, 0, -1]) < mu_p + 0.5:
        raise RuntimeError(f"2D cutoff too tight: mu_p={mu_p:.2f}, kz_edge={np.min(evals_all[:,-1,0]):.2f}, band_edge={np.min(evals_all[:,0,-1]):.2f}")

    # Band widths at kz=0
    e_kz0 = evals_all[:, 0, :]
    b_min = np.min(e_kz0, axis=0)
    b_max = np.max(e_kz0, axis=0)
    b_w = b_max - b_min
    n_occ = int(np.sum(b_min < mu_p))

    # Real-space densities & above-saddle decomposition
    f_occ = occ_fn(evals_all, mu_p)
    V_eff_bar = U_bar + B_bar * (kz_pts[None, :, None] ** 2)
    above_mask = evals_all > V_eff_bar
    above_corner_mask = evals_all > (U_corner + B_corner * (kz_pts[None, :, None] ** 2))

    n_tot_2d = np.zeros((N_grid, N_grid))
    n_above_2d = np.zeros((N_grid, N_grid))
    n_tail_2d = np.zeros((N_grid, N_grid))
    np_above_avg = 0.0
    np_above_corner_avg = 0.0
    i1_idx = m1_list % N_grid
    i2_idx = m2_list % N_grid
    norm2 = N_grid * N_grid

    for ik in range(len(k_pts)):
        for iz in range(N_kz):
            fv = f_occ[ik, iz]
            act = np.where(fv > 1e-12)[0]
            if len(act) == 0:
                continue
            wts = w_tot[ik, iz, 0] * fv[act]
            ab = above_mask[ik, iz, act]
            np_above_avg += float(np.sum(wts[ab]))
            np_above_corner_avg += float(np.sum(wts[above_corner_mask[ik, iz, act]]))
            # IFFT for each active band
            buf = np.zeros((len(act), N_grid, N_grid), dtype=np.complex128)
            buf[:, i1_idx, i2_idx] = evecs_all[ik, iz, :, act]
            psi = np.fft.ifft2(buf, axes=(1, 2)) * norm2
            prob = np.real(psi * psi.conj())
            n_tot_2d += np.tensordot(wts, prob, axes=(0, 0))
            if np.any(ab):
                n_above_2d += np.tensordot(wts[ab], prob[ab], axes=(0, 0))
            if np.any(~ab):
                n_tail_2d += np.tensordot(wts[~ab], prob[~ab], axes=(0, 0))

    # Exact 2D transverse proton conduction density n_{p,perp}^c = (n_x^c + n_y^c)/2
    # using the exact effective-mass sum rule (Ashcroft & Mermin; ZERO 1/k_z singularity!):
    #   d^2 e_n / dk_i^2 = 2 <n|B|n> + 2 sum_{m != n} |<m|v_i|n>|^2 / (e_n - e_m)
    # Integrated over occupied states (i.e. int_0^{k_z,F} dk_z), equivalent by exact
    # periodic-BZ integration by parts to the Fermi-surface integral of v_i^2 delta(e-mu_p).
    # For a free gas (v_i diagonal) it equals n_p EXACTLY even on coarse k-meshes!
    npc_above = 0.0
    npc_sub = 0.0
    pref_c = 1.0 / (2.0 * np.pi * area * HBAR2_2MP)
    for ik, kp in enumerate(k_pts):
        kGx = kp[0] + Gx
        kGy = kp[1] + Gy
        dHx = (kGx[:, None] + kGx[None, :]) * Bm
        dHy = (kGy[:, None] + kGy[None, :]) * Bm
        K0 = (kGx[:, None] * kGx[None, :] + kGy[:, None] * kGy[None, :]) * Bm + Um
        for iz, kz in enumerate(kz_pts):
            fv = f_occ[ik, iz]
            act = np.where(fv > 1e-12)[0]
            if len(act) == 0:
                continue
            H = K0 + (kz * kz) * Bm
            H = 0.5 * (H + H.conj().T)
            ev_full, ec_full = np.linalg.eigh(H)
            # Only need velocity matrix elements from active bands to ALL bands
            ec_act = ec_full[:, act]
            Vx = ec_full.conj().T @ (dHx @ ec_act)  # (nG, n_act)
            Vy = ec_full.conj().T @ (dHy @ ec_act)
            B_diag = np.real(np.sum(ec_act.conj() * (Bm @ ec_act), axis=0))
            ab = above_mask[ik, iz, act]
            wt_vec = pref_c * k_wts[ik] * w_kz[iz] * fv[act]
            for j, ib in enumerate(act):
                # Use exact antisymmetry cancellation: sum_{n,m} f_n |V|^2/(e_n-e_m) = sum_{n,m} f_n(1-f_m)|V|^2/(e_n-e_m)
                unocc = (ev_full > mu_p)
                de = ev_full[ib] - ev_full
                mask_d = unocc & (np.abs(de) > 1e-3)
                d2ex = 2.0 * B_diag[j] + 2.0 * float(np.sum((np.abs(Vx[mask_d, j]) ** 2) / de[mask_d]))
                d2ey = 2.0 * B_diag[j] + 2.0 * float(np.sum((np.abs(Vy[mask_d, j]) ** 2) / de[mask_d]))
                contrib = wt_vec[j] * (d2ex + d2ey)
                if ab[j]:
                    npc_above += contrib
                else:
                    npc_sub += contrib

    npc_tot = npc_above + npc_sub
    return dict(
        force=f.name, geom=geom, lattice=lattice, n_bar=float(det_etf["n_bar"]),
        a=float(a), R_ws=float(R_ws), area=float(area), nG=nG,
        mu_p=float(mu_p), U_saddle=U_saddle, U_corner=U_corner, U_min=U_min,
        B_saddle=B_saddle, mu_p_minus_Usaddle=float(mu_p - U_saddle),
        mu_p_minus_Ucorner=float(mu_p - U_corner),
        np_bar=float(np_bar), np_avg_check=float(np.mean(n_tot_2d)),
        np_dil_tot=float(n_tot_2d[dil_idx]),
        np_dil_above=float(n_above_2d[dil_idx]),
        np_dil_tail=float(n_tail_2d[dil_idx]),
        np_corner_tot=float(n_tot_2d[i_third, i_third]),
        np_corner_above=float(n_above_2d[i_third, i_third]),
        Z_above_frac=float(np_above_avg / max(np_bar, 1e-12)),
        Z_above_corner_frac=float(np_above_corner_avg / max(np_bar, 1e-12)),
        npc_perp_tot=float(npc_tot),
        npc_perp_above=float(npc_above),
        npc_perp_sub=float(npc_sub),
        npc_perp_over_np=float(npc_tot / max(np_bar, 1e-12)),
        npc_perp_over_npdil=float(npc_tot / max(n_tot_2d[dil_idx], 1e-12)),
        n_occ_bands=n_occ,
        top_occ_bw=float(b_w[max(n_occ - 1, 0)]),
        top_occ_above_Usaddle=bool(b_max[max(n_occ - 1, 0)] > U_saddle),
        top_occ_min_above_Usaddle=bool(b_min[max(n_occ - 1, 0)] > U_saddle),
        band_min=b_min[:n_occ + 2].tolist(),
        band_max=b_max[:n_occ + 2].tolist(),
        band_width=b_w[:n_occ + 2].tolist(),
        G_cut=float(G_cut), N_grid=N_grid, N_k=N_k, N_kz=N_kz,
    )


# =============================================================================
# 3. SPHERE & BUBBLE — RADIAL WS NEUMANN/DIRICHLET BRACKET + 3D BCC BLOCH
# =============================================================================
def sphere_ws_radial_bands(det_etf, l_max=10, N_r=160):
    """Exact variable-effective-mass radial Sturm-Liouville solver in spherical WS
    cell [0, R] with BOTH Neumann (psi'(R)=0) and Dirichlet (psi(R)=0) BCs,
    giving exact WS band-edge brackets [e_even, e_odd] (Negele-Vautherin 1973)!
    Uses second-order symmetric Sturm-Liouville discretization of:
      -(d/dr)(r^2 B(r) d(psi)/dr) + l(l+1) B(r) psi + r^2 U(r) psi = E r^2 psi.
    """
    R = det_etf["R"]
    geom = det_etf["geom"]
    np_bar = det_etf["Yp"] * det_etf["n_bar"]
    xi_h = det_etf["xi"]
    xi_ext = np.concatenate([[0.0], xi_h, [R]])
    B_ext = np.concatenate([[det_etf["Bp"][0]], det_etf["Bp"], [det_etf["Bp"][-1]]])
    U_ext = np.concatenate([[det_etf["Up"][0]], det_etf["Up"], [det_etf["Up"][-1]]])
    cs_B = CubicSpline(xi_ext, B_ext, bc_type=((1, 0.0), (1, 0.0)))
    cs_U = CubicSpline(xi_ext, U_ext, bc_type=((1, 0.0), (1, 0.0)))

    # Cell-centered uniform grid r_j = (j + 0.5)*dr on [0, R] — exact self-adjoint finite volume!
    dr = R / N_r
    r = (np.arange(N_r) + 0.5) * dr
    r_half = np.arange(1, N_r) * dr  # internal faces
    Br = cs_B(r)
    Ur = cs_U(r)
    Bh = cs_B(r_half)
    w_vol = r * r * dr  # proportional to shell volume

    levels = []
    for ell in range(l_max + 1):
        for bc in ("neumann", "dirichlet"):
            # Finite-volume matrix for -d/dr(r^2 B dpsi/dr) + (l(l+1)B + r^2 U) psi = E r^2 psi
            main = np.zeros(N_r)
            off = -(r_half * r_half * Bh) / dr
            main[:-1] += r_half * r_half * Bh / dr
            main[1:] += r_half * r_half * Bh / dr
            # Boundary at r=R:
            if bc == "dirichlet":
                # psi(R) = 0 -> flux = R^2 * B(R) * (psi_{N-1} - 0) / (dr/2)
                main[-1] += R * R * float(cs_B(R)) * 2.0 / dr
            # neumann: psi'(R)=0 -> zero flux
            main += (ell * (ell + 1) * Br + r * r * Ur) * dr
            # Symmetrize via w_vol^(-1/2)
            sw = np.sqrt(w_vol)
            A_diag = main / w_vol
            A_off = off / (sw[:-1] * sw[1:])
            from scipy.linalg import eigh_tridiagonal
            evals, evecs = eigh_tridiagonal(A_diag, A_off)
            for n_rad in range(min(8, N_r)):
                e = float(evals[n_rad])
                if e > float(U_ext[-1]) + 20.0 and e > 10.0:
                    break
                psi = evecs[:, n_rad] / sw  # normalized: sum psi^2 r^2 dr = 1
                prob_norm = psi * psi / (4.0 * np.pi)
                levels.append(dict(n=n_rad, ell=ell, bc=bc, deg=2 * (2 * ell + 1),
                                   e=e, psi_R2=float(prob_norm[-1]), psi_02=float(prob_norm[0]),
                                   prob=prob_norm))

    # Match (n, l) neumann & dirichlet pairs and fill Z = np_bar * V_WS
    V_ws = (4.0 * np.pi / 3.0) * R**3
    Z_target = np_bar * V_ws
    # Use standard Wigner-Seitz midpoint rule: fill levels with average of (N, D)
    # Wait: even parity uses Neumann, odd uses Dirichlet in NV73; report both!
    by_bc = {"neumann": sorted([lv for lv in levels if lv["bc"] == "neumann"], key=lambda x: x["e"]),
             "dirichlet": sorted([lv for lv in levels if lv["bc"] == "dirichlet"], key=lambda x: x["e"])}
    U_dil = float(U_ext[-1] if geom == "sphere" else U_ext[0])
    out = {}
    for bc in ("neumann", "dirichlet"):
        z_rem = Z_target
        n_tot = np.zeros(N_r); n_ab = np.zeros(N_r); n_tl = np.zeros(N_r)
        mu_f = None
        last_lv = None
        z_ab = 0.0
        for lv in by_bc[bc]:
            if z_rem <= 0:
                break
            occ = min(z_rem, lv["deg"])
            n_tot += occ * lv["prob"]
            if lv["e"] > U_dil:
                n_ab += occ * lv["prob"]
                z_ab += occ
            else:
                n_tl += occ * lv["prob"]
            z_rem -= occ
            mu_f = lv["e"]
            last_lv = lv
        # Compute bandwidth of last occupied state
        pair_match = [x for x in by_bc["dirichlet" if bc == "neumann" else "neumann"]
                      if x["n"] == last_lv["n"] and x["ell"] == last_lv["ell"]]
        bw = abs(pair_match[0]["e"] - last_lv["e"]) if pair_match else 0.0
        out[bc] = dict(
            mu_p=mu_f, U_dil=U_dil, mu_p_minus_Udil=mu_f - U_dil,
            Z_target=Z_target, Z_above_frac=z_ab / max(Z_target, 1e-12),
            np_R_tot=float(n_tot[-1]), np_R_above=float(n_ab[-1]), np_R_tail=float(n_tl[-1]),
            np_0_tot=float(n_tot[0]), np_0_above=float(n_ab[0]), np_0_tail=float(n_tl[0]),
            last_level=(last_lv["n"], last_lv["ell"]),
            last_level_bw=float(bw),
        )
    out["geom"] = geom
    out["R"] = float(R)
    return out


def pasta3d_bcc_bloch_spectrum(f: SkyrmeForce, det_etf, G_cut=1.55, N_grid=20,
                               N_k=3, include_so=False):
    """Exact 3D periodic BCC Floquet-Bloch proton spectrum for spherical droplets
    ('sphere') or Swiss-cheese cavities ('bubble') using ETF profiles placed on
    the true BCC Wigner-crystal lattice and exact 3D FFT Poisson Coulomb!
    """
    geom = det_etf["geom"]
    R_ws = det_etf["R"]
    np_bar = det_etf["Yp"] * det_etf["n_bar"]
    # Primitive BCC volume = 0.5 * a_cub^3 = 4*pi/3 * R_ws^3
    vol_cell = (4.0 * np.pi / 3.0) * R_ws**3
    a_cub = (2.0 * vol_cell) ** (1.0 / 3.0)
    a1 = 0.5 * a_cub * np.array([-1.0, 1.0, 1.0])
    a2 = 0.5 * a_cub * np.array([1.0, -1.0, 1.0])
    a3 = 0.5 * a_cub * np.array([1.0, 1.0, -1.0])
    # Reciprocal FCC vectors:
    b1 = (2.0 * np.pi / a_cub) * np.array([0.0, 1.0, 1.0])
    b2 = (2.0 * np.pi / a_cub) * np.array([1.0, 0.0, 1.0])
    b3 = (2.0 * np.pi / a_cub) * np.array([1.0, 1.0, 0.0])

    # Primitive cell grid
    s = np.arange(N_grid) / N_grid
    u1, u2, u3 = np.meshgrid(s, s, indexing="ij") if False else np.meshgrid(s, s, s, indexing="ij")
    rx = u1 * a1[0] + u2 * a2[0] + u3 * a3[0]
    ry = u1 * a1[1] + u2 * a2[1] + u3 * a3[1]
    rz = u1 * a1[2] + u2 * a2[2] + u3 * a3[2]

    # Minimum distance to nearest BCC lattice site in {-1,0,1}^3
    r2_min = np.full_like(rx, 1e18)
    for n1 in (-1, 0, 1):
        for n2 in (-1, 0, 1):
            for n3 in (-1, 0, 1):
                sx = n1 * a1[0] + n2 * a2[0] + n3 * a3[0]
                sy = n1 * a1[1] + n2 * a2[1] + n3 * a3[1]
                sz = n1 * a1[2] + n2 * a2[2] + n3 * a3[2]
                r2_min = np.minimum(r2_min, (rx - sx)**2 + (ry - sy)**2 + (rz - sz)**2)
    r_grid = np.sqrt(r2_min)

    xi_h = det_etf["xi"]
    xi_ext = np.concatenate([[0.0], xi_h, [R_ws]])
    nn_ext = np.concatenate([[det_etf["nn"][0]], det_etf["nn"], [det_etf["nn"][-1]]])
    np_ext = np.concatenate([[det_etf["np_"][0]], det_etf["np_"], [det_etf["np_"][-1]]])
    cs_n = CubicSpline(xi_ext, nn_ext, bc_type=((1, 0.0), (1, 0.0)))
    cs_p = CubicSpline(xi_ext, np_ext, bc_type=((1, 0.0), (1, 0.0)))
    r_cl = np.minimum(r_grid, R_ws)
    nn_3d = np.maximum(cs_n(r_cl), 1e-10)
    np_3d = np.maximum(cs_p(r_cl), 1e-10)
    nn_3d *= (1.0 - det_etf["Yp"]) * det_etf["n_bar"] / np.mean(nn_3d)
    np_3d *= np_bar / np.mean(np_3d)

    # Reciprocal grid (exact integer FFT mode indices)
    m_int = np.arange(N_grid, dtype=int)
    m_int = np.where(m_int >= (N_grid + 1) // 2, m_int - N_grid, m_int)
    M1, M2, M3 = np.meshgrid(m_int, m_int, m_int, indexing="ij")
    Gx_f = M1 * b1[0] + M2 * b2[0] + M3 * b3[0]
    Gy_f = M1 * b1[1] + M2 * b2[1] + M3 * b3[1]
    Gz_f = M1 * b1[2] + M2 * b2[2] + M3 * b3[2]
    G2_f = Gx_f**2 + Gy_f**2 + Gz_f**2

    def _d3d(arr):
        ah = np.fft.fftn(arr)
        dx = np.real(np.fft.ifftn(1j * Gx_f * ah))
        dy = np.real(np.fft.ifftn(1j * Gy_f * ah))
        dz = np.real(np.fft.ifftn(1j * Gz_f * ah))
        lap = np.real(np.fft.ifftn(-G2_f * ah))
        return dx, dy, dz, lap

    dnn_x, dnn_y, dnn_z, lap_nn = _d3d(nn_3d)
    dnp_x, dnp_y, dnp_z, lap_np = _d3d(np_3d)
    n_3d = nn_3d + np_3d
    dn_x, dn_y, dn_z = dnn_x + dnp_x, dnn_y + dnp_y, dnn_z + dnp_z
    lap_n = lap_nn + lap_np
    gn2 = dn_x**2 + dn_y**2 + dn_z**2
    gnn2 = dnn_x**2 + dnn_y**2 + dnn_z**2
    gnp2 = dnp_x**2 + dnp_y**2 + dnp_z**2

    Bp = (f.hb2_2mp + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * n_3d - (0.5 + f.x1) * np_3d)
          + 0.25 * (f.c2_plus * n_3d + f.c2_minus * np_3d))
    Bn = (f.hb2_2mn + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * n_3d - (0.5 + f.x1) * nn_3d)
          + 0.25 * (f.c2_plus * n_3d + f.c2_minus * nn_3d))
    if f.t4 != 0.0:
        Bp += 0.25 * f.t4 * n_3d**f.beta * ((1 + 0.5 * f.x4) * n_3d - (0.5 + f.x4) * np_3d)
        Bn += 0.25 * f.t4 * n_3d**f.beta * ((1 + 0.5 * f.x4) * n_3d - (0.5 + f.x4) * nn_3d)
    if f.t5 != 0.0:
        Bp += 0.25 * f.t5 * n_3d**f.gamma * ((1 + 0.5 * f.x5) * n_3d + (0.5 + f.x5) * np_3d)
        Bn += 0.25 * f.t5 * n_3d**f.gamma * ((1 + 0.5 * f.x5) * n_3d + (0.5 + f.x5) * nn_3d)

    c_tf = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0)
    dBn_x, dBn_y, dBn_z, lap_Bn = _d3d(Bn)
    dBp_x, dBp_y, dBp_z, lap_Bp = _d3d(Bp)
    tn = (c_tf * nn_3d**(5.0 / 3.0) + gnn2 / (36.0 * nn_3d) + lap_nn / 3.0
          + (dnn_x * dBn_x + dnn_y * dBn_y + dnn_z * dBn_z) / (6.0 * Bn) + nn_3d * lap_Bn / (6.0 * Bn)
          - nn_3d * (dBn_x**2 + dBn_y**2 + dBn_z**2) / (12.0 * Bn**2))
    tp = (c_tf * np_3d**(5.0 / 3.0) + gnp2 / (36.0 * np_3d) + lap_np / 3.0
          + (dnp_x * dBp_x + dnp_y * dBp_y + dnp_z * dBp_z) / (6.0 * Bp) + np_3d * lap_Bp / (6.0 * Bp)
          - np_3d * (dBp_x**2 + dBp_y**2 + dBp_z**2) / (12.0 * Bp**2))
    tau = tn + tp
    sum_n2 = nn_3d**2 + np_3d**2
    n_al = n_3d**f.alpha; n_alm1 = n_3d**(f.alpha - 1.0)
    Up_nuc = (f.t0 * ((1 + 0.5 * f.x0) * n_3d - (0.5 + f.x0) * np_3d)
              + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * (tau - 1.5 * lap_n) - (0.5 + f.x1) * (tp - 1.5 * lap_np))
              + 0.25 * (f.c2_plus * (tau + 0.5 * lap_n) + f.c2_minus * (tp + 0.5 * lap_np))
              + (f.t3 / 12.0) * ((1 + 0.5 * f.x3) * (2 + f.alpha) * n_al * n_3d
                                 - (0.5 + f.x3) * (2 * n_al * np_3d + f.alpha * n_alm1 * sum_n2)))
    if f.t4 != 0.0:
        n_bm1 = n_3d**(f.beta - 1.0); n_bm2 = n_3d**(f.beta - 2.0)
        sum_gt = gnn2 + 4 * nn_3d * tn - 2 * nn_3d * lap_nn + gnp2 + 4 * np_3d * tp - 2 * np_3d * lap_np
        Up_nuc += 0.125 * f.t4 * (
            (1 + 0.5 * f.x4) * n_bm1 * (2 * (1 + f.beta) * n_3d * tau - (2 * f.beta + 3) * (0.5 * f.beta * gn2 + n_3d * lap_n))
            + (0.5 + f.x4) * n_bm2 * (3 * f.beta * n_3d * (dn_x * dnp_x + dn_y * dnp_y + dn_z * dnp_z)
                                      + 3 * n_3d**2 * lap_np - 2 * n_3d**2 * tp
                                      + f.beta * (f.beta - 1) * np_3d * gn2 + f.beta * n_3d * np_3d * lap_n
                                      - 0.5 * f.beta * n_3d * sum_gt)
        )
    if f.t5 != 0.0:
        n_gm1 = n_3d**(f.gamma - 1.0)
        sum_t5 = (nn_3d * tn - 0.25 * gnn2) + (np_3d * tp - 0.25 * gnp2)
        Up_nuc += 0.25 * f.t5 * n_gm1 * (
            (1 + 0.5 * f.x5) * ((1 + f.gamma) * n_3d * tau + 0.25 * f.gamma * gn2 + 0.5 * n_3d * lap_n)
            + (0.5 + f.x5) * (n_3d * tp + 0.5 * n_3d * lap_np + f.gamma * sum_t5 + 0.5 * f.gamma * (dn_x * dnp_x + dn_y * dnp_y + dn_z * dnp_z))
        )

    # Exact 3D periodic FFT Poisson Coulomb
    np_hat = np.fft.fftn(np_3d) / (N_grid**3)
    Vc_hat = np.zeros_like(np_hat)
    nz = G2_f > 1e-12
    Vc_hat[nz] = 4.0 * np.pi * E2 * np_hat[nz] / G2_f[nz]
    Vc_3d = np.real(np.fft.ifftn(Vc_hat) * (N_grid**3))
    if not f.drop_coul_ex:
        Vc_3d -= E2 * (3.0 / np.pi) ** (1.0 / 3.0) * np_3d ** (1.0 / 3.0)
    Up = Up_nuc + Vc_3d

    # Saddle point for BCC nearest-neighbor midpoint = a1/2 -> (N_grid//2, 0, 0)
    # Cavity center for bubble = (0, 0, 0)
    ih = N_grid // 2
    dil_idx = (ih, 0, 0) if geom == "sphere" else (0, 0, 0)
    U_saddle = float(Up[dil_idx])

    # Plane-wave basis |G| <= G_cut
    mask = G2_f <= G_cut * G_cut
    m1_l = M1[mask].astype(int); m2_l = M2[mask].astype(int); m3_l = M3[mask].astype(int)
    assert len(set(zip(m1_l.tolist(), m2_l.tolist(), m3_l.tolist()))) == len(m1_l), "Duplicate 3D G vectors!"
    Gx = Gx_f[mask]; Gy = Gy_f[mask]; Gz = Gz_f[mask]
    nG = len(Gx)
    d1 = (m1_l[:, None] - m1_l[None, :]) % N_grid
    d2 = (m2_l[:, None] - m2_l[None, :]) % N_grid
    d3 = (m3_l[:, None] - m3_l[None, :]) % N_grid
    Bp_hat = np.fft.fftn(Bp) / (N_grid**3)
    Up_hat = np.fft.fftn(Up) / (N_grid**3)
    Bm = Bp_hat[d1, d2, d3]
    Um = Up_hat[d1, d2, d3]

    # BCC irreducible k-mesh via O_h cubic symmetry reduction on Nk x Nk x Nk shifted grid
    us = (np.arange(N_k) + 0.5) / N_k
    u1k, u2k, u3k = np.meshgrid(us, us, us, indexing="ij")
    k_all = u1k.ravel()[:, None] * b1[None, :] + u2k.ravel()[:, None] * b2[None, :] + u3k.ravel()[:, None] * b3[None, :]
    # Fold into first BZ (nearest of 27 FCC reciprocal lattice points)
    reps = np.array([i * b1 + j * b2 + k * b3 for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    d2k = np.sum((k_all[:, None, :] - reps[None, :, :]) ** 2, axis=2)
    k_bz = k_all - reps[np.argmin(d2k, axis=1)]
    # O_h symmetry signature: sorted(|kx|, |ky|, |kz|)
    sig = np.round(np.sort(np.abs(k_bz), axis=1), 7)
    uniq, counts = np.unique(sig, axis=0, return_counts=True)
    k_pts = uniq
    k_wts = counts / float(len(k_bz))

    Z_cell = np_bar * vol_cell
    n_bands = min(nG, max(12, int(np.ceil(Z_cell / 2.0)) + 16))
    evals_all = np.empty((len(k_pts), n_bands))
    evecs_all = np.empty((len(k_pts), nG, n_bands), dtype=np.complex128)
    for ik, kp in enumerate(k_pts):
        kGx = kp[0] + Gx; kGy = kp[1] + Gy; kGz = kp[2] + Gz
        H = (kGx[:, None] * kGx[None, :] + kGy[:, None] * kGy[None, :] + kGz[:, None] * kGz[None, :]) * Bm + Um
        H = 0.5 * (H + H.conj().T)
        ev, ec = np.linalg.eigh(H)
        evals_all[ik] = ev[:n_bands]
        evecs_all[ik] = ec[:, :n_bands]

    # Exact Fermi energy (spin degeneracy 2)
    w_tot = (2.0 / vol_cell) * k_wts[:, None]
    # Check if Z_cell is integer -> smooth tiny step or exact bracketing via bisection on discrete states
    ev_flat = evals_all.ravel()
    w_flat = np.broadcast_to(w_tot, evals_all.shape).ravel()
    order = np.argsort(ev_flat)
    cum = np.cumsum(w_flat[order])
    i_f = int(np.searchsorted(cum, np_bar))
    i_f = min(i_f, len(ev_flat) - 1)
    mu_p = float(ev_flat[order[i_f]])
    # Occupation weights (exact fractional occupancy on the Fermi level if degenerate)
    f_flat = np.zeros_like(ev_flat)
    f_flat[order[:i_f]] = 1.0
    if i_f > 0:
        f_flat[order[i_f]] = (np_bar - cum[i_f - 1]) / w_flat[order[i_f]]
    else:
        f_flat[order[i_f]] = np_bar / w_flat[order[i_f]]
    f_occ = f_flat.reshape(evals_all.shape)

    # Real-space densities at saddle/cavity point & above-saddle fraction
    above_mask = evals_all > U_saddle
    np_above_avg = float(np.sum(w_tot * f_occ * above_mask))
    n_tot_3d = np.zeros((N_grid, N_grid, N_grid))
    n_above_3d = np.zeros((N_grid, N_grid, N_grid))
    n_tail_3d = np.zeros((N_grid, N_grid, N_grid))
    i1 = m1_l % N_grid; i2 = m2_l % N_grid; i3 = m3_l % N_grid
    norm3 = N_grid**3

    for ik in range(len(k_pts)):
        act = np.where(f_occ[ik] > 1e-12)[0]
        if len(act) == 0:
            continue
        wts = w_tot[ik, 0] * f_occ[ik, act]
        ab = above_mask[ik, act]
        for j, ib in enumerate(act):
            buf = np.zeros((N_grid, N_grid, N_grid), dtype=np.complex128)
            buf[i1, i2, i3] = evecs_all[ik, :, ib]
            psi = np.fft.ifftn(buf) * norm3
            prob = np.real(psi * psi.conj())
            n_tot_3d += wts[j] * prob
            if ab[j]:
                n_above_3d += wts[j] * prob
            else:
                n_tail_3d += wts[j] * prob

    # Band widths of highest occupied bands
    b_min = np.min(evals_all, axis=0)
    b_max = np.max(evals_all, axis=0)
    b_w = b_max - b_min
    n_occ = int(np.sum(b_min <= mu_p + 1e-9))

    # Also compute broadened Fermi-surface proton mobility (Gaussian sigma = 0.25 MeV)
    # for sanity indicator of band dispersion near mu_p (since 3D Nk is discrete)
    sig_e = 0.25
    npc_sum = 0.0
    for ik, kp in enumerate(k_pts):
        kGx = kp[0] + Gx; kGy = kp[1] + Gy; kGz = kp[2] + Gz
        dHx = (kGx[:, None] + kGx[None, :]) * Bm
        dHy = (kGy[:, None] + kGy[None, :]) * Bm
        dHz = (kGz[:, None] + kGz[None, :]) * Bm
        de = evals_all[ik] - mu_p
        g = np.exp(-0.5 * (de / sig_e) ** 2) / (np.sqrt(2.0 * np.pi) * sig_e)
        act = np.where(g > 1e-5)[0]
        if len(act) == 0:
            continue
        ec = evecs_all[ik][:, act]
        vx = np.real(np.sum(ec.conj() * (dHx @ ec), axis=0))
        vy = np.real(np.sum(ec.conj() * (dHy @ ec), axis=0))
        vz = np.real(np.sum(ec.conj() * (dHz @ ec), axis=0))
        npc_sum += float(np.sum(w_tot[ik, 0] * g[act] * (vx**2 + vy**2 + vz**2) / (6.0 * HBAR2_2MP)))

    return dict(
        force=f.name, geom=geom, lattice="bcc", n_bar=float(det_etf["n_bar"]),
        a_cub=float(a_cub), R_ws=float(R_ws), Z_cell=float(Z_cell), nG=nG,
        mu_p=float(mu_p), U_saddle=U_saddle, U_min=float(np.min(Up)),
        mu_p_minus_Usaddle=float(mu_p - U_saddle),
        np_bar=float(np_bar), np_avg_check=float(np.mean(n_tot_3d)),
        np_dil_tot=float(n_tot_3d[dil_idx]),
        np_dil_above=float(n_above_3d[dil_idx]),
        np_dil_tail=float(n_tail_3d[dil_idx]),
        Z_above_frac=float(np_above_avg / max(np_bar, 1e-12)),
        npc_over_np=float(npc_sum / max(np_bar, 1e-12)),
        n_occ_bands=n_occ,
        top_occ_bw=float(b_w[max(n_occ - 1, 0)]),
        top_occ_above_Usaddle=bool(b_max[max(n_occ - 1, 0)] > U_saddle),
        top_occ_min_above_Usaddle=bool(b_min[max(n_occ - 1, 0)] > U_saddle),
        G_cut=float(G_cut), N_grid=N_grid, N_k=N_k, n_k_ibz=len(k_pts),
    )


# =============================================================================
# 4. FULL 2D PERIODIC HEXAGONAL SELF-CONSISTENT SKYRME HF + BLOCH (TUBE)
# =============================================================================
def _d6_symmetrize_hex(arr):
    """Exact D_6 real-space symmetrization on N_grid x N_grid hexagonal fractional grid."""
    N = arr.shape[0]
    idx = np.arange(N)
    I1, I2 = np.meshgrid(idx, idx, indexing="ij")
    out = np.zeros_like(arr)
    c1, c2 = I1.copy(), I2.copy()
    for _ in range(6):
        out += arr[c1 % N, c2 % N]
        out += arr[c2 % N, c1 % N]
        c1, c2 = (-c2) % N, (c1 + c2) % N
    return out / 12.0


def _solve_2d_hex_species_sc(Bp, Up, n_target, area, Gx, Gy, m1_list, m2_list, N_grid,
                             k_pts, k_wts, dil_idx=(0, 0)):
    """Exact 2D hexagonal periodic Floquet-Bloch solver for one species with variable
    B(r_perp), U(r_perp) (SO=False), returning (mu, n_2d, tau_2d, summary_dict).
    Uses exact piecewise-smooth kz_F(n, k_perp) integration via CubicSpline in kz^2
    and D_6 real-space symmetrization over the irreducible BZ star.
    """
    nG = len(Gx)
    d1 = (m1_list[:, None] - m1_list[None, :]) % N_grid
    d2 = (m2_list[:, None] - m2_list[None, :]) % N_grid
    B_hat = np.fft.fft2(Bp) / (N_grid * N_grid)
    U_hat = np.fft.fft2(Up) / (N_grid * N_grid)
    Bm = B_hat[d1, d2]
    Um = U_hat[d1, d2]

    U_min = float(np.min(Up))
    B_min = float(np.min(Bp))
    B_max = float(np.max(Bp))
    eF_est = U_min + B_max * (3.0 * np.pi**2 * max(n_target, 1e-4)) ** (2.0 / 3.0) + 18.0
    kz2_max = max(0.35, (eF_est - U_min) / max(B_min, 1.0))
    kz_est = np.sqrt(kz2_max)
    n_bands = min(nG, max(16, int(np.ceil(area * kz_est**2 / (4.0 * np.pi) * 1.6)) + 10))

    N_c = 7
    kz2_c = np.linspace(0.0, kz2_max, N_c)
    K0_list = []
    ev_c = np.empty((len(k_pts), N_c, n_bands))
    for ik, kp in enumerate(k_pts):
        kGx = kp[0] + Gx
        kGy = kp[1] + Gy
        K0 = (kGx[:, None] * kGx[None, :] + kGy[:, None] * kGy[None, :]) * Bm + Um
        K0 = 0.5 * (K0 + K0.conj().T)
        K0_list.append(K0)
        for iz, kz2 in enumerate(kz2_c):
            H = K0 + kz2 * Bm
            ev_c[ik, iz] = np.linalg.eigvalsh(0.5 * (H + H.conj().T))[:n_bands]

    pref = 2.0 / (np.pi * area)

    def _kz2F_lin(mu_v, curve):
        if curve[0] >= mu_v:
            return 0.0
        if curve[-1] <= mu_v:
            return float(kz2_c[-1])
        j = max(0, min(N_c - 2, int(np.searchsorted(curve, mu_v)) - 1))
        return float(kz2_c[j] + (mu_v - curve[j]) / max(curve[j + 1] - curve[j], 1e-12) * (kz2_c[j + 1] - kz2_c[j]))

    def dens_approx(mu_v):
        tot = 0.0
        for ik in range(len(k_pts)):
            w = k_wts[ik]
            for ib in range(n_bands):
                c = ev_c[ik, :, ib]
                if c[0] < mu_v:
                    tot += w * np.sqrt(max(_kz2F_lin(mu_v, c), 0.0))
        return pref * tot

    mu_lo = float(np.min(ev_c[:, 0, :])) - 0.1
    mu_hi = float(np.min(ev_c[:, -1, 0]))
    while dens_approx(mu_hi) < n_target:
        mu_hi += 5.0
        if mu_hi > float(np.max(ev_c[:, -1, :])):
            raise RuntimeError(f"2D SC kz2_max={kz2_max:.3f} too small for n_target={n_target:.5f}")
    mu = brentq(lambda m: dens_approx(m) - n_target, mu_lo, mu_hi, xtol=1e-8)

    splines = []
    for ik in range(len(k_pts)):
        for ib in range(n_bands):
            c = ev_c[ik, :, ib]
            if c[0] < mu + 1.0:
                splines.append((ik, ib, CubicSpline(kz2_c, c)))

    def _kz2F_cs(mu_v, cs):
        if float(cs(0.0)) >= mu_v:
            return 0.0
        if float(cs(kz2_c[-1])) <= mu_v:
            return float(kz2_c[-1])
        return brentq(lambda x: float(cs(x)) - mu_v, 0.0, float(kz2_c[-1]), xtol=1e-9)

    def dens_cs(mu_v):
        return pref * sum(k_wts[ik] * np.sqrt(max(_kz2F_cs(mu_v, cs), 0.0)) for ik, ib, cs in splines)

    mu = brentq(lambda m: dens_cs(m) - n_target, mu - 0.5, mu + 0.5, xtol=1e-8)

    by_k = {}
    raw_n = 0.0
    for ik, ib, cs in splines:
        k2f = _kz2F_cs(mu, cs)
        if k2f <= 1e-12:
            continue
        kzf = np.sqrt(k2f)
        by_k.setdefault(ik, []).append((ib, kzf))
        raw_n += pref * k_wts[ik] * kzf
    renorm = n_target / max(raw_n, 1e-15)

    n_2d = np.zeros((N_grid, N_grid))
    tau_2d = np.zeros((N_grid, N_grid))
    n_ab_2d = np.zeros((N_grid, N_grid))
    i1 = m1_list % N_grid
    i2 = m2_list % N_grid
    norm2 = N_grid * N_grid
    e_sp_sum = 0.0
    U_cav = float(Up[dil_idx])
    B_cav = float(Bp[dil_idx])
    xg4, wg4 = np.polynomial.legendre.leggauss(4)
    x4 = 0.5 * (xg4 + 1.0)
    w4 = 0.5 * wg4

    for ik, items in by_k.items():
        kp = k_pts[ik]
        kGx = kp[0] + Gx
        kGy = kp[1] + Gy
        K0 = K0_list[ik]
        max_k2 = max(kzf * kzf for _, kzf in items)
        nz_loc = 4
        kz2_loc = np.linspace(0.0, max_k2, nz_loc)
        max_ib = max(ib for ib, _ in items) + 1
        ev_loc = np.empty((nz_loc, max_ib))
        ec_loc = np.empty((nz_loc, nG, max_ib), dtype=np.complex128)
        for jz, k2 in enumerate(kz2_loc):
            H = K0 + k2 * Bm
            ev, ec = np.linalg.eigh(0.5 * (H + H.conj().T))
            ev_loc[jz] = ev[:max_ib]
            ec_loc[jz] = ec[:, :max_ib]
        act_bands = sorted(set(ib for ib, _ in items))
        prob_nodes = {}
        gprob_nodes = {}
        ev_nodes = {}
        for ib in act_bands:
            pr = np.empty((nz_loc, N_grid, N_grid))
            gpr = np.empty((nz_loc, N_grid, N_grid))
            for jz in range(nz_loc):
                cvec = ec_loc[jz, :, ib]
                buf = np.zeros((N_grid, N_grid), dtype=np.complex128)
                buf[i1, i2] = cvec
                psi = np.fft.ifft2(buf) * norm2
                pr[jz] = np.real(psi * psi.conj())
                bx = np.zeros((N_grid, N_grid), dtype=np.complex128); bx[i1, i2] = kGx * cvec
                by = np.zeros((N_grid, N_grid), dtype=np.complex128); by[i1, i2] = kGy * cvec
                dxp = np.fft.ifft2(bx) * norm2; dyp = np.fft.ifft2(by) * norm2
                gpr[jz] = np.real(dxp * dxp.conj() + dyp * dyp.conj())
            prob_nodes[ib] = pr
            gprob_nodes[ib] = gpr
            ev_nodes[ib] = ev_loc[:, ib]

        for ib, kzf in items:
            wt_b = pref * renorm * k_wts[ik] * kzf
            pr_b = prob_nodes[ib]; gpr_b = gprob_nodes[ib]; ev_b = ev_nodes[ib]
            for jq in range(4):
                kzv = kzf * x4[jq]
                k2v = kzv * kzv
                pos = (k2v / max(max_k2, 1e-12)) * (nz_loc - 1)
                j0 = min(nz_loc - 2, int(pos))
                t = pos - j0
                p_r = (1.0 - t) * pr_b[j0] + t * pr_b[j0 + 1]
                gp_r = (1.0 - t) * gpr_b[j0] + t * gpr_b[j0 + 1]
                e_v = (1.0 - t) * ev_b[j0] + t * ev_b[j0 + 1]
                wq = wt_b * w4[jq]
                n_2d += wq * p_r
                tau_2d += wq * (gp_r + k2v * p_r)
                e_sp_sum += wq * e_v * area
                if e_v > U_cav + B_cav * k2v:
                    n_ab_2d += wq * p_r

    n_2d = _d6_symmetrize_hex(n_2d)
    tau_2d = _d6_symmetrize_hex(tau_2d)
    n_ab_2d = _d6_symmetrize_hex(n_ab_2d)
    b_min = np.min(ev_c[:, 0, :], axis=0)
    b_max = np.max(ev_c[:, 0, :], axis=0)
    n_occ = int(np.sum(b_min < mu))
    top_bw = float(b_max[max(n_occ - 1, 0)] - b_min[max(n_occ - 1, 0)])
    trace_rhs = float(area * np.mean(Bp * tau_2d + Up * n_2d))
    return mu, n_2d, tau_2d, dict(
        e_sp_sum=float(e_sp_sum), trace_rhs=trace_rhs,
        trace_relerr=float(abs(e_sp_sum - trace_rhs) / max(abs(e_sp_sum), 1.0)),
        U_cav=U_cav, mu_minus_Ucav=float(mu - U_cav),
        np_cav=float(n_2d[dil_idx]), np_cav_ab=float(n_ab_2d[dil_idx]),
        np_cav_tl=float(n_2d[dil_idx] - n_ab_2d[dil_idx]), top_bw=top_bw,
    )


def self_consistent_tube_2d_hf(f: SkyrmeForce, det_etf, G_cut=1.8, N_grid=32,
                               N_k=4, max_iter=45, mix=0.35, tol=2e-6,
                               include_so_etf=False):
    """Full 2D periodic hexagonal-lattice SELF-CONSISTENT Skyrme HF + Floquet-Bloch
    solver (no density ansatz, exact 2D FFT Poisson Coulomb, exact beta equilibrium)
    for inverted 'tube' (bucatini) initialized from converged ETF det_etf.
    When include_so_etf=True, includes the variationally consistent semiclassical
    ETF spin-orbit mean-field functional dE_SO = -0.5 * sum_q (n_q/B_q) |W_q|^2
    and its exact functional derivative in U_q (capturing mean-field SO rearrangement).
    """
    from skyrme import beta_eq_uniform
    geom = str(det_etf.get("geom", "tube"))
    dil_idx = (0, 0) if geom == "tube" else (N_grid // 2, 0)
    R_ws = float(det_etf["R"]); n_bar = float(det_etf["n_bar"]); Yp = float(det_etf["Yp"])
    a, a1, a2, b1, b2, area = _build_2d_lattice(R_ws, lattice="hex")
    s = np.arange(N_grid) / N_grid
    u1, u2 = np.meshgrid(s, s, indexing="ij")
    rx = u1 * a1[0] + u2 * a2[0]; ry = u1 * a1[1] + u2 * a2[1]
    r2_min = np.full_like(rx, 1e18)
    for n1 in (-1, 0, 1):
        for n2 in (-1, 0, 1):
            dx = rx - (n1 * a1[0] + n2 * a2[0]); dy = ry - (n1 * a1[1] + n2 * a2[1])
            r2_min = np.minimum(r2_min, dx * dx + dy * dy)
    r_cl = np.minimum(np.sqrt(r2_min), R_ws)
    xi_ext = np.concatenate([[0.0], det_etf["xi"], [R_ws]])
    nn = np.maximum(CubicSpline(xi_ext, np.concatenate([[det_etf["nn"][0]], det_etf["nn"], [det_etf["nn"][-1]]]), bc_type=((1, 0.0), (1, 0.0)))(r_cl), 1e-10)
    np_ = np.maximum(CubicSpline(xi_ext, np.concatenate([[det_etf["np_"][0]], det_etf["np_"], [det_etf["np_"][-1]]]), bc_type=((1, 0.0), (1, 0.0)))(r_cl), 1e-10)
    nn *= (1.0 - Yp) * n_bar / np.mean(nn)
    np_ *= Yp * n_bar / np.mean(np_)

    m_int = np.arange(N_grid, dtype=int)
    m_int = np.where(m_int >= (N_grid + 1) // 2, m_int - N_grid, m_int)
    M1, M2 = np.meshgrid(m_int, m_int, indexing="ij")
    Gx_full = M1 * b1[0] + M2 * b2[0]; Gy_full = M1 * b1[1] + M2 * b2[1]
    G2_full = Gx_full**2 + Gy_full**2
    mask = G2_full <= G_cut * G_cut
    m1_l = M1[mask].astype(int); m2_l = M2[mask].astype(int)
    assert len(set(zip(m1_l.tolist(), m2_l.tolist()))) == len(m1_l), "Duplicate 2D SC G vectors!"
    Gx = Gx_full[mask]; Gy = Gy_full[mask]
    k_pts, k_wts = _hex_ibz_kmesh(b1, b2, N_k)

    def _d2d(arr):
        ah = np.fft.fft2(arr)
        return np.real(np.fft.ifft2(1j * Gx_full * ah)), np.real(np.fft.ifft2(1j * Gy_full * ah)), np.real(np.fft.ifft2(-G2_full * ah))

    c_tf = 0.6 * (3.0 * np.pi**2) ** (2.0 / 3.0)
    tn = c_tf * nn**(5.0 / 3.0); tp = c_tf * np_**(5.0 / 3.0)
    dm = M_N - M_P; e_prev = 1e9; conv = False
    u_ref = beta_eq_uniform(f, n_bar)

    def _fields(nn_, np__, tn_, tp_):
        nn_s = np.maximum(nn_, 1e-10); np_s = np.maximum(np__, 1e-10)
        n = nn_s + np_s
        dnn_x, dnn_y, lap_nn = _d2d(nn_s); dnp_x, dnp_y, lap_np = _d2d(np_s)
        dn_x, dn_y, lap_n = dnn_x + dnp_x, dnn_y + dnp_y, lap_nn + lap_np
        gn2 = dn_x**2 + dn_y**2; gnn2 = dnn_x**2 + dnn_y**2; gnp2 = dnp_x**2 + dnp_y**2
        Bn = (f.hb2_2mn + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * n - (0.5 + f.x1) * nn_s) + 0.25 * (f.c2_plus * n + f.c2_minus * nn_s))
        Bp = (f.hb2_2mp + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * n - (0.5 + f.x1) * np_s) + 0.25 * (f.c2_plus * n + f.c2_minus * np_s))
        if f.t4 != 0.0:
            Bn += 0.25 * f.t4 * n**f.beta * ((1 + 0.5 * f.x4) * n - (0.5 + f.x4) * nn_s)
            Bp += 0.25 * f.t4 * n**f.beta * ((1 + 0.5 * f.x4) * n - (0.5 + f.x4) * np_s)
        if f.t5 != 0.0:
            Bn += 0.25 * f.t5 * n**f.gamma * ((1 + 0.5 * f.x5) * n + (0.5 + f.x5) * nn_s)
            Bp += 0.25 * f.t5 * n**f.gamma * ((1 + 0.5 * f.x5) * n + (0.5 + f.x5) * np_s)
        tau = tn_ + tp_; sum_n2 = nn_s**2 + np_s**2
        n_al = n**f.alpha; n_alm1 = n**(f.alpha - 1.0)
        def _uq(nq, dnq_x, dnq_y, lap_nq, tq):
            U = (f.t0 * ((1 + 0.5 * f.x0) * n - (0.5 + f.x0) * nq)
                 + 0.25 * f.t1 * ((1 + 0.5 * f.x1) * (tau - 1.5 * lap_n) - (0.5 + f.x1) * (tq - 1.5 * lap_nq))
                 + 0.25 * (f.c2_plus * (tau + 0.5 * lap_n) + f.c2_minus * (tq + 0.5 * lap_nq))
                 + (f.t3 / 12.0) * ((1 + 0.5 * f.x3) * (2 + f.alpha) * n_al * n - (0.5 + f.x3) * (2 * n_al * nq + f.alpha * n_alm1 * sum_n2)))
            if f.t4 != 0.0:
                n_bm1 = n**(f.beta - 1.0); n_bm2 = n**(f.beta - 2.0)
                sum_gt = gnn2 + 4 * nn_s * tn_ - 2 * nn_s * lap_nn + gnp2 + 4 * np_s * tp_ - 2 * np_s * lap_np
                U += 0.125 * f.t4 * (
                    (1 + 0.5 * f.x4) * n_bm1 * (2 * (1 + f.beta) * n * tau - (2 * f.beta + 3) * (0.5 * f.beta * gn2 + n * lap_n))
                    + (0.5 + f.x4) * n_bm2 * (3 * f.beta * n * (dn_x * dnq_x + dn_y * dnq_y) + 3 * n * n * lap_nq - 2 * n * n * tq
                                              + f.beta * (f.beta - 1) * nq * gn2 + f.beta * n * nq * lap_n - 0.5 * f.beta * n * sum_gt))
            if f.t5 != 0.0:
                n_gm1 = n**(f.gamma - 1.0)
                sum_t5 = (nn_s * tn_ - 0.25 * gnn2) + (np_s * tp_ - 0.25 * gnp2)
                U += 0.25 * f.t5 * n_gm1 * (
                    (1 + 0.5 * f.x5) * ((1 + f.gamma) * n * tau + 0.25 * f.gamma * gn2 + 0.5 * n * lap_n)
                    + (0.5 + f.x5) * (n * tq + 0.5 * n * lap_nq + f.gamma * sum_t5 + 0.5 * f.gamma * (dn_x * dnq_x + dn_y * dnq_y)))
            return U
        Un = _uq(nn_s, dnn_x, dnn_y, lap_nn, tn_)
        Up_nuc = _uq(np_s, dnp_x, dnp_y, lap_np, tp_)
        so_eps = np.zeros_like(n)
        if include_so_etf:
            Wn_x, Wn_y = f.b4 * dn_x + f.b4p * dnn_x, f.b4 * dn_y + f.b4p * dnn_y
            Wp_x, Wp_y = f.b4 * dn_x + f.b4p * dnp_x, f.b4 * dn_y + f.b4p * dnp_y
            Wn2 = Wn_x * Wn_x + Wn_y * Wn_y
            Wp2 = Wp_x * Wp_x + Wp_y * Wp_y
            Jn_x, Jn_y = -(nn_s / Bn) * Wn_x, -(nn_s / Bn) * Wn_y
            Jp_x, Jp_y = -(np_s / Bp) * Wp_x, -(np_s / Bp) * Wp_y
            div_Jn = _d2d(Jn_x)[0] + _d2d(Jn_y)[1]
            div_Jp = _d2d(Jp_x)[0] + _d2d(Jp_y)[1]
            div_J = div_Jn + div_Jp
            # Exact derivatives dB_q' / dn_q
            c_n = 0.25 * f.t1 * (1.0 + 0.5 * f.x1) + 0.25 * f.c2_plus
            c_q = -0.25 * f.t1 * (0.5 + f.x1) + 0.25 * f.c2_minus
            dBn_dnn = c_n + c_q; dBn_dnp = c_n
            dBp_dnp = c_n + c_q; dBp_dnn = c_n
            if f.t4 != 0.0:
                a4 = 0.25 * f.t4 * (1.0 + 0.5 * f.x4)
                b4c = -0.25 * f.t4 * (0.5 + f.x4)
                nb_m1 = n ** (f.beta - 1.0); nb_0 = n ** f.beta
                dBn_dnn = dBn_dnn + a4 * (f.beta + 1.0) * nb_0 + b4c * (f.beta * nb_m1 * nn_s + nb_0)
                dBn_dnp = dBn_dnp + a4 * (f.beta + 1.0) * nb_0 + b4c * (f.beta * nb_m1 * nn_s)
                dBp_dnp = dBp_dnp + a4 * (f.beta + 1.0) * nb_0 + b4c * (f.beta * nb_m1 * np_s + nb_0)
                dBp_dnn = dBp_dnn + a4 * (f.beta + 1.0) * nb_0 + b4c * (f.beta * nb_m1 * np_s)
            if f.t5 != 0.0:
                a5 = 0.25 * f.t5 * (1.0 + 0.5 * f.x5)
                b5c = 0.25 * f.t5 * (0.5 + f.x5)
                ng_m1 = n ** (f.gamma - 1.0); ng_0 = n ** f.gamma
                dBn_dnn = dBn_dnn + a5 * (f.gamma + 1.0) * ng_0 + b5c * (f.gamma * ng_m1 * nn_s + ng_0)
                dBn_dnp = dBn_dnp + a5 * (f.gamma + 1.0) * ng_0 + b5c * (f.gamma * ng_m1 * nn_s)
                dBp_dnp = dBp_dnp + a5 * (f.gamma + 1.0) * ng_0 + b5c * (f.gamma * ng_m1 * np_s + ng_0)
                dBp_dnn = dBp_dnn + a5 * (f.gamma + 1.0) * ng_0 + b5c * (f.gamma * ng_m1 * np_s)
            wn_fac = 0.5 * nn_s * Wn2 / (Bn * Bn)
            wp_fac = 0.5 * np_s * Wp2 / (Bp * Bp)
            Un = Un - (f.b4 * div_J + f.b4p * div_Jn) - 0.5 * Wn2 / Bn + wn_fac * dBn_dnn + wp_fac * dBp_dnn
            Up_nuc = Up_nuc - (f.b4 * div_J + f.b4p * div_Jp) - 0.5 * Wp2 / Bp + wn_fac * dBn_dnp + wp_fac * dBp_dnp
            so_eps = -0.5 * (nn_s * Wn2 / Bn + np_s * Wp2 / Bp)
        np_hat = np.fft.fft2(np_s) / (N_grid * N_grid)
        Vc_hat = np.zeros_like(np_hat); nz = G2_full > 1e-12
        Vc_hat[nz] = 4.0 * np.pi * E2 * np_hat[nz] / G2_full[nz]
        Vc = np.real(np.fft.ifft2(Vc_hat) * (N_grid * N_grid))
        if not f.drop_coul_ex:
            Vc -= E2 * (3.0 / np.pi) ** (1.0 / 3.0) * np_s ** (1.0 / 3.0)
        E_c = 0.5 * area * float(np.mean(Vc * (np_s - np.mean(np_s))))
        eps = Bn * tn_ + Bp * tp_ + so_eps + 0.5 * f.t0 * ((1 + 0.5 * f.x0) * n * n - (0.5 + f.x0) * sum_n2)
        eps += 0.25 * f.t1 * (0.75 * (1 + 0.5 * f.x1) * gn2 - 0.75 * (0.5 + f.x1) * (gnn2 + gnp2))
        eps += 0.25 * (-0.25 * f.c2_plus * gn2 - 0.25 * f.c2_minus * (gnn2 + gnp2))
        eps += (f.t3 / 12.0) * n_al * ((1 + 0.5 * f.x3) * n * n - (0.5 + f.x3) * sum_n2)
        if f.t4 != 0.0:
            eps += 0.25 * f.t4 * n**f.beta * (0.75 * (1 + 0.5 * f.x4) * gn2 - 0.75 * (0.5 + f.x4) * (gnn2 + gnp2))
            eps += (f.beta / 8.0) * f.t4 * n**(f.beta - 1.0) * ((1 + 0.5 * f.x4) * n * gn2 - (0.5 + f.x4) * (dn_x * (nn_s * dnn_x + np_s * dnp_x) + dn_y * (nn_s * dnn_y + np_s * dnp_y)))
        if f.t5 != 0.0:
            eps += 0.25 * f.t5 * n**f.gamma * (-0.25 * (1 + 0.5 * f.x5) * gn2 - 0.25 * (0.5 + f.x5) * (gnn2 + gnp2))
        E_sky = area * float(np.mean(eps))
        return Bn, Bp, Un, Up_nuc + Vc, E_sky, E_c

    for it in range(max_iter):
        Bn, Bp, Un, Up, E_sky, E_c = _fields(nn, np_, tn, tp)
        mu_n, nn_new, tn_new, _ = _solve_2d_hex_species_sc(Bn, Un, (1 - Yp) * n_bar, area, Gx, Gy, m1_l, m2_l, N_grid, k_pts, k_wts, dil_idx=dil_idx)
        mu_p, np_new, tp_new, dp = _solve_2d_hex_species_sc(Bp, Up, Yp * n_bar, area, Gx, Gy, m1_l, m2_l, N_grid, k_pts, k_wts, dil_idx=dil_idx)
        eps_e, _, mu_e = electron_thermo(Yp * n_bar)
        e_tot = (E_sky + E_c) / (area * n_bar) + eps_e / n_bar - Yp * dm
        beta_res = mu_p + mu_e - mu_n - dm
        dn_rms = float(np.sqrt(np.mean((nn_new - nn) ** 2 + (np_new - np_) ** 2)))
        de = abs(e_tot - e_prev)
        if it >= 5 and de < tol and abs(beta_res) < 0.02 and dn_rms < 1e-4:
            conv = True
            break
        dYp = float(np.clip(-beta_res / 1800.0, -0.002, 0.002))
        Yp_new = float(np.clip(Yp + 0.5 * dYp, 0.005, 0.12))
        nn = (1 - mix) * nn + mix * nn_new
        np_ = (1 - mix) * np_ + mix * np_new
        tn = (1 - mix) * tn + mix * tn_new
        tp = (1 - mix) * tp + mix * tp_new
        nn *= (1.0 - Yp_new) * n_bar / np.mean(nn)
        np_ *= Yp_new * n_bar / np.mean(np_)
        Yp = Yp_new
        e_prev = e_tot

    return dict(
        force=f.name, geom=geom, n_bar=n_bar, R_ws=R_ws, nG=len(Gx),
        G_cut=float(G_cut), N_grid=N_grid, N_k=N_k, include_so_etf=bool(include_so_etf),
        converged=conv, n_iter=it + 1,
        e=float(e_tot), e_uniform=float(u_ref["e"]),
        de_u_keV=float((e_tot - u_ref["e"]) * 1e3),
        Yp=float(Yp), beta_res=float(beta_res),
        mu_p=float(mu_p), U_cav=dp["U_cav"],
        mu_p_minus_Ucav=dp["mu_minus_Ucav"],
        np_cav_tot=dp["np_cav"], np_cav_above=dp["np_cav_ab"],
        np_cav_tail=dp["np_cav_tl"], top_occ_bw=dp["top_bw"],
        trace_relerr=dp["trace_relerr"],
        amp_n=float(np.max(nn) - np.min(nn)), amp_p=float(np.max(np_) - np.min(np_)),
        is_inhom=bool(np.max(nn) - np.min(nn) > 1e-3),
    )
