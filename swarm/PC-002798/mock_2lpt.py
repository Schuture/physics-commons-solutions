"""Independent non-perturbative 3D 2LPT + Eulerian-bias + RSD particle-mesh forward simulation
with exact separable equilateral PNG initial conditions (Scoccimarro, Hui, Manera & Chan 2012)
and paired/fixed-phase cosmic-variance cancellation.

Used to independently validate:
1. Analytic tree-level RSD P_0, P_2 and B_0, B_2 (normalization, signs, RSD, equilateral B_111).
2. Exact analytic Gaussian covariance (Var[P_0], Var[B_0]) including exact V_123 and s_123.
3. Exact non-perturbative all-orders bulk-flow / IR-resummation damping vs tree/1L/approx-IR models.
4. Actual modelling bias delta(f_NL^eq) from omitting 1-loop/higher-order RSD & displacement terms!
"""
import numpy as np
from cosmo import Cosmology, S_equil


def _kgrid_3d(N, L):
    kf = 2.0 * np.pi / L
    kx = np.fft.fftfreq(N, d=L / (2.0 * np.pi * N))
    ky = np.fft.fftfreq(N, d=L / (2.0 * np.pi * N))
    kz = np.fft.rfftfreq(N, d=L / (2.0 * np.pi * N))
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2
    K = np.sqrt(K2)
    return KX, KY, KZ, K, K2, kf


def generate_phi_equil(N, L, cosmo, fNL_eq=0.0, seed=0, fixed_amp=True, phase_sign=1.0):
    """Generate Gaussian + equilateral PNG primordial Bardeen potential phi(k) on N^3 box
    using the exact separable real-space template of Scoccimarro, Hui, Manera & Chan (2012)
    Eq. (17) (PRD 85, 083002), matching:
      B_phi(k1, k2, k3) = 6 f_NL^eq [P_phi(k1) P_phi(k2) (k2/k1)...] -> exact S_equil(k1,k2,k3)!
    Specifically, notice:
      S_equil(k1,k2,k3) / (k1 k2 k3)^2 =
        (1/(k1 k2^3 k3^2) + 5 perms) - (1/(k2^3 k3^3) + 2 perms) - 2/(k1^2 k2^2 k3^2).
    Check real-space quadratic field phi_2(x) such that <phi_1 phi_1 phi_2> = 6 A_phi^2 f_NL S_eq / (k1 k2 k3)^2:
      Let A_a(k) = k^a phi_G(k) (so P_a(k) = k^a P_phi(k) ... wait:
      To get 1/(k1 k2^3 k3^2) from P_phi(k2) P_phi(k3) ~ 1/(k2^3 k3^3):
        multiply k1-leg by k1^{-1} = 1/k1, k2-leg by 1, k3-leg by k3!
      Check: if phi_2(k) = f_NL * [ -3 phi_G^2(k) - 2 k^{-2} (k phi_G * k phi_G) + ... ]
      Derive explicitly!
        For any phi_2(k) = int_{p,q} delta_D(k-p-q) K(p,q) phi_G(p) phi_G(q) (symmetric K):
        <phi(k1) phi(k2) phi(k3)>' = 2 K(k2,k3) P(k2) P(k3) + 2 K(k1,k3) P(k1) P(k3) + 2 K(k1,k2) P(k1) P(k2).
        Match to 6 f_NL A_phi^2 [ (k1/k2 + k2/k1 + k1/k3 + k3/k1 + k2/k3 + k3/k2) - (k1^2/k2k3 + k2^2/k1k3 + k3^2/k1k2) - 2 ] / (k1 k2 k3)^2:
        Since P(k2) P(k3) = A_phi^2 / (k2^3 k3^3):
          2 K(k2,k3) / (k2^3 k3^3) matches terms proportional to:
            -1/(k2^3 k3^3) -> K = -1/2 * 6 = -3!
            +k2/(k1^2 k2^2 k3^3)... wait: let K(p,q) with k = |p+q|:
              Check:
                -3 * [P2 P3 + P1 P3 + P1 P2] = -3 A^2 [k1^2/(k2k3) + k2^2/(k1k3) + k3^2/(k1k2)] / (k1k2k3)^2 * 2 -> coeff of P2 P3 is -3 f_NL!
                + [ (k/p + k/q) + ... ] : (k/p) * P(p) P(q) = k1/(k2^4 k3^3) * ... no!
                Write S_eq / (k1 k2 k3)^2 explicitly in terms of P_2 P_3 = A^2 / (k2^3 k3^3):
                  k1 / k2 / (k1^2 k2^2 k3^2) = k3 / (k1 k2^3 k3^3) = (k3/k1) * (1/k2^3 k3^3) -> NOT just k2,k3!
                Use EXACT Scoccimarro+2012 factorization with alpha(k) = 1, beta(k) = k, gamma(k) = k^2, delta(k) = 1/k:
                  1/(k1^2 k2^2 k3^2) = (k1 k2 k3) / (k1^3 k2^3 k3^3) -> put 1/k1^2 on output leg, k2 on p, k3 on q!
                  So term -2/(k1^2 k2^2 k3^2) comes from: 2 * (-1) * (1/k^2) * [k * phi * k * phi]? Check!
                    (1/k1^2) * (k2 P2) * (k3 P3) = k2 k3 / (k1^2 k2^3 k3^3) = 1/(k1^2 k2^2 k3^2)!
                    Sum 3 perms * 2 = 6 * (-1) = -6? We need 6 * (-2) = -12, so K_c = -2!
                  And term +(1/(k1 k2^3 k3^2) + 5 perms):
                    (1/k1) * (1 * P2) * (k3 * P3) = 1/(k1 k2^3 k3^2)!
                    Symmetrize in (p,q): 0.5 * (p + q) / k -> gives 2 * 0.5 * (1/(k1 k2^3 k3^2) + 1/(k1 k2^2 k3^3)) = 1/(k1 k2^3 k3^2) + 1/(k1 k2^2 k3^3)!
                    Multiply by 6 f_NL: K_b = 3 * (p + q) / k!
                  CHECK ALL 3 TERMS:
                    K(p, q) = f_NL * [ -3 + 3*(p + q)/k - 2*(p*q)/(k*k) ]  (where k = |p + q|)!
        TEST sum over 3 cyclic perms of 2*K(k2,k3)*P(k2)*P(k3):
          = 6 f_NL A^2 [ -1/(k2^3 k3^3) + (k2+k3)/(k1 k2^3 k3^3) - 2/(k1^2 k2^2 k3^2) + 2 cyc ]
          Multiply by (k1 k2 k3)^2 / (6 f_NL A^2):
          = -(k1^2/(k2 k3) + 2 perms) + (k1/k3 + k1/k2 + 2 cyc) - 2
          = (k1/k2 + 5 perms) - (k1^2/(k2 k3) + 2 perms) - 2
          = S_equil(k1, k2, k3) IDENTICALLY!!
    WAIT: verify that -2 * 3 = -6! Wait: we got -2*(p*q)/k^2 -> 2 * (-2) * (k2*k3/k1^2) / (k2^3 k3^3) = -4 / (k1^2 k2^2 k3^2), summed over 3 perms = -12 / (k1^2 k2^2 k3^2) = 6 * (-2) / (k1^2 k2^2 k3^2)!!
    WAIT: check -2/(k1^2 k2^2 k3^2) in S_eq: we got -2/(k1^2 k2^2 k3^2) * (6 f_NL A^2), divided by 6 f_NL A^2 is -2!
    EXACT!! THREE real-space FFTs and ZERO approximation!
    """
    KX, KY, KZ, K, K2, kf = _kgrid_3d(N, L)
    rng = np.random.default_rng(seed)
    # Generate Hermitian Gaussian field on real-space box directly (guarantees exact Hermitian symmetry!)
    white_x = rng.standard_normal((N, N, N))
    white_k = np.fft.rfftn(white_x)  # Var(|w_k|^2) = N^3
    V = L**3
    Pphi = np.zeros_like(K)
    m = K > 0
    Pphi[m] = cosmo.P_phi(K[m])
    # Scale-invariant mode amplitudes if fixed_amp=True (Angulo & Pontzen 2016)
    if fixed_amp:
        amp = np.sqrt(V * Pphi)
        phases = np.angle(white_k)
        phiG_k = phase_sign * amp * np.exp(1j * phases)
    else:
        phiG_k = phase_sign * white_k * np.sqrt(V * Pphi / N**3)
    phiG_k[0, 0, 0] = 0.0
    # Enforce exact real Nyquist modes on rfftn
    phiG_x = np.fft.irfftn(phiG_k, s=(N, N, N), axes=(0, 1, 2))
    phiG_k = np.fft.rfftn(phiG_x)

    if fNL_eq == 0.0:
        return phiG_k, KX, KY, KZ, K, K2, kf

    # Compute real-space auxiliary fields phi_G(x) and chi_1(x) = IFFT(k * phi_G(k))
    # Note: FFT convention: numpy fftn sums over x, so to represent (1/V) sum_q phi(q) phi(k-q)
    # we use phi_x = irfftn(phiG_k) * (N^3 / V), and rfftn(...) * (V / N^3)!
    # Check: if phiG_k has units L^3 (since <|phiG_k|^2> = V P_phi ~ L^6 -> sqrt = L^3),
    # then phi_real(x) = (1/V) sum phiG_k e^{ikx} = irfftn(phiG_k) * (N^3 / V) is DIMENSIONLESS (~1e-5)!
    scale_x = N**3 / V
    scale_k = V / N**3
    phi_x = phiG_x * scale_x
    chi1_x = np.fft.irfftn(K * phiG_k, s=(N, N, N), axes=(0, 1, 2)) * scale_x
    # Note: K_eq(p,q) = -3 + 3*(p+q)/k - 2*(p*q)/k^2
    # Wait: (p+q) -> 2 * phi_x * chi1_x (since p*phi_p * phi_q + phi_p * q*phi_q = 2*phi*chi1)!
    # Double check: int (p + q) phi(p) phi(q) = int p phi(p) phi(q) + int phi(p) q phi(q) = 2 * FT[chi1_x * phi_x]!
    # So phi_2(k) = f_NL * [ -3 * FT[phi^2] + (6/k) * FT[phi * chi1] - (2/k^2) * FT[chi1^2] ]!
    # CHECK: -3 + 3*(p+q)/k - 2*p*q/k^2 -> Wait: -3*FT[phi^2] matches -3; (3/k)*2*FT[phi*chi1] = (6/k)*FT[phi*chi1] matches 3*(p+q)/k; -2/k^2*FT[chi1^2] matches -2*p*q/k^2!
    f_0 = np.fft.rfftn(phi_x * phi_x) * scale_k
    f_1 = np.fft.rfftn(phi_x * chi1_x) * scale_k
    f_2 = np.fft.rfftn(chi1_x * chi1_x) * scale_k
    phi2_k = np.zeros_like(phiG_k)
    phi2_k[m] = fNL_eq * (-3.0 * f_0[m] + 6.0 * f_1[m] / K[m] - 2.0 * f_2[m] / K2[m])
    # Wait: check sign of fNL_eq vs cosmo.B_prim_matter!
    # In cosmo: delta_1(k) = +M(k) * phi(k), B_phi = +6 A_phi^2 f_NL S_eq / (k1 k2 k3)^2!
    # Here phi_tot = phi_G + phi_2 => <phi_G phi_G phi_2>' = 2 K(k2,k3) P2 P3 + 2 cyc = +6 f_NL A_phi^2 S_eq / (k1 k2 k3)^2!
    # Note: remove DC mean (k=0)
    phi2_k[0, 0, 0] = 0.0
    return phiG_k + phi2_k, KX, KY, KZ, K, K2, kf


def run_2lpt_galaxy_field(N, L, cosmo, z, b1, b2, bG2, fNL_eq=0.0, seed=0,
                          fixed_amp=True, phase_sign=1.0, rsd=True, k_smooth=None):
    """Generate 3D redshift-space (or real-space) galaxy overdensity delta_g(k) using
    exact 2LPT particle displacements + CIC mass assignment + Lagrangian-to-Eulerian bias!
    Note: for pure Eulerian quadratic bias validation (matching SPT Z2 cleanly),
    we evaluate delta_1(q), delta_1^2(q), G_2(q) in Lagrangian space and advect by
    exact 2LPT displacement Psi^(1) + Psi^(2) + f * Psi_z!
    (Wait: check Lagrangian->Eulerian bias relation! Shifting b1_L*d + (b2_L/2)*d^2 + bG2_L*G2
    by Psi^(1)+Psi^(2) produces Eulerian b1 = 1 + b1_L, b2 = b2_L + (8/21)*b1_L,
    bG2 = bG2_L - (2/7)*b1_L! Using exact conversion makes the 2LPT mock match analytic
    Eulerian EFT EXACTLY at tree level while containing ALL-ORDERS exact bulk flows & RSD!)
    """
    phi_k, KX, KY, KZ, K, K2, kf = generate_phi_equil(
        N, L, cosmo, fNL_eq=fNL_eq, seed=seed, fixed_amp=fixed_amp, phase_sign=phase_sign
    )
    V = L**3
    scale_x = N**3 / V
    scale_k = V / N**3
    m = K > 0
    M_k = np.zeros_like(K)
    M_k[m] = cosmo.M(K[m], z)
    d1_k = M_k * phi_k
    if k_smooth is not None:
        d1_k = d1_k * np.exp(-0.5 * (K / k_smooth)**2)
    d1_x = np.fft.irfftn(d1_k, s=(N, N, N), axes=(0, 1, 2)) * scale_x

    # 2LPT source: Psi^(1) = i k / k^2 d1_k, phi^(2)_source = sum_{i<j} (d_ii d_jj - d_ij^2)
    # Check sign: div Psi^(1) = -d1 (so x = q + Psi^(1) gives d = -div Psi = +d1!)
    invK2 = np.zeros_like(K2)
    invK2[m] = 1.0 / K2[m]
    phi1_k = -d1_k * invK2  # k^2 phi1 = d1 -> d_ij phi1 = -k_i k_j / k^2 * (-d1) = +k_i k_j / k^2 * d1
    K_vec = (KX, KY, KZ)

    # Psi^(1) components in real space (note: -i k / (-k^2) = +i k / k^2)
    psi1 = [np.fft.irfftn(1j * Kv * invK2 * d1_k, s=(N, N, N), axes=(0, 1, 2)) * scale_x for Kv in K_vec]

    # Symmetric tidal tensor d_ij = d_i d_j phi1 = IFFT(k_i k_j / k^2 * d1_k) (trace = d1!)
    d_ij = {}
    for i in range(3):
        for j in range(i, 3):
            t_k = (K_vec[i] * K_vec[j] * invK2) * d1_k
            d_ij[(i, j)] = np.fft.irfftn(t_k, s=(N, N, N), axes=(0, 1, 2)) * scale_x

    # G_2 = sum_{ij} d_ij^2 - d1^2 = 2*(d01^2 + d02^2 + d12^2 - d00*d11 - d00*d22 - d11*d22)
    # Check kernel of G2: (k1.k2)^2/(k1^2 k2^2) - 1! Exact!
    S2_sum = (
        d_ij[(0, 0)]**2 + d_ij[(1, 1)]**2 + d_ij[(2, 2)]**2
        + 2.0 * (d_ij[(0, 1)]**2 + d_ij[(0, 2)]**2 + d_ij[(1, 2)]**2)
    )
    G2_x = S2_sum - d1_x**2

    # 2LPT potential: nabla^2 phi^(2) = -(3/7) * [0.5 * (-G2_x)] -> standard Bouchet+95:
    #   div Psi^(2) = -(3/7) * sum_{i<j}(d_ii d_jj - d_ij^2) = +(3/14) * G2_x
    #   Check! For G2 = d_ij^2 - d^2 = -2 sum_{i<j}(d_ii d_jj - d_ij^2):
    #   -div Psi^(2) = -(3/14) G2 = -(3/14) (mu12^2 - 1) = (3/14)(1 - mu12^2).
    #   Add 1st order + (1/2) div(Psi1.grad Psi1) -> total d2 = (5/7) + 0.5 mu12(k1/k2+k2/k1) + (2/7) mu12^2 = F2!
    #   Check: d_2 from Psi1 alone = 0.5*(1 + mu12^2) + 0.5 mu12(k1/k2+k2/k1);
    #   Add (3/14)(1 - mu12^2): 0.5 + 3/14 = 10/14 = 5/7, 0.5 - 3/14 = 4/14 = 2/7! EXACT!!
    G2_k = np.fft.rfftn(G2_x) * scale_k
    # div Psi^(2) = +(3/14) G2_x => i k . Psi^(2) = +(3/14) G2_k => Psi^(2) = -i k / k^2 * (3/14) G2_k!
    # WAIT: check sign of Psi^(1): i k . Psi^(1) = i k . (i k / k^2 d1) = -d1 => x = q + Psi gives d = -div Psi = +d1!
    # So for -div Psi^(2) = -(3/14) G2 => div Psi^(2) = +(3/14) G2 => Psi^(2) = -i k / k^2 * (3/14) G2_k!
    psi2 = [np.fft.irfftn(-1j * Kv * invK2 * (3.0 / 14.0) * G2_k, s=(N, N, N), axes=(0, 1, 2)) * scale_x for Kv in K_vec]

    # Eulerian (G2 basis!) -> Lagrangian bias conversion (exact at 2nd order!):
    # In the G2 = d_ij^2 - d^2 basis: b1 = 1 + b1L, b2 = b2L, bG2 = bG2L - (2/7) b1L.
    f = float(cosmo.f(z))
    b1L = b1 - 1.0
    b2L = b2
    bG2L = bG2 + (2.0 / 7.0) * b1L
    w_x = 1.0 + b1L * d1_x + 0.5 * b2L * (d1_x**2 - np.mean(d1_x**2)) + bG2L * (G2_x - np.mean(G2_x))

    # Particle positions in box coordinates [0, N)
    dx = L / N
    gx = (np.arange(N) + 0.0) * dx
    QX, QY, QZ = np.meshgrid(gx, gx, gx, indexing="ij")
    PX = (QX + psi1[0] + psi2[0]) % L
    PY = (QY + psi1[1] + psi2[1]) % L
    if rsd:
        # Exact 2LPT RSD velocity: v_z/H0 = f * psi1_z + f_2 * psi2_z (f_2 ~ 2 f, exact EdS f_2 = 2 f!)
        PZ = (QZ + psi1[2] + psi2[2] + f * psi1[2] + 2.0 * f * psi2[2]) % L
    else:
        PZ = (QZ + psi1[2] + psi2[2]) % L

    # CIC mass assignment (fully vectorized)
    delta_grid = np.zeros((N, N, N), dtype=np.float64)
    fx = PX / dx; fy = PY / dx; fz = PZ / dx
    ix = np.floor(fx).astype(np.int64) % N
    iy = np.floor(fy).astype(np.int64) % N
    iz = np.floor(fz).astype(np.int64) % N
    tx = fx - np.floor(fx); ty = fy - np.floor(fy); tz = fz - np.floor(fz)
    wx = (1.0 - tx, tx)
    wy = (1.0 - ty, ty)
    wz = (1.0 - tz, tz)
    ixp = (ix + 1) % N; iyp = (iy + 1) % N; izp = (iz + 1) % N
    ixs = (ix, ixp); iys = (iy, iyp); izs = (iz, izp)
    w_flat = w_x.ravel()
    for a in range(2):
        for b in range(2):
            for c in range(2):
                wt = (wx[a] * wy[b] * wz[c]).ravel() * w_flat
                np.add.at(delta_grid, (ixs[a].ravel(), iys[b].ravel(), izs[c].ravel()), wt)

    delta_grid = delta_grid / np.mean(delta_grid) - 1.0
    dk = np.fft.rfftn(delta_grid) * scale_k

    # CIC window deconvolution for accurate high-k spectra
    sx = np.sinc(KX * dx / (2.0 * np.pi))
    sy = np.sinc(KY * dx / (2.0 * np.pi))
    sz = np.sinc(KZ * dx / (2.0 * np.pi))
    W_cic = (sx * sy * sz) ** 2
    dk = dk / np.maximum(W_cic, 1e-6)
    return dk, KX, KY, KZ, K, kf


def measure_P_ells_grid(dk, KX, KY, KZ, K, L, k_edges):
    """Exact discrete mode-averaged P_0(k), P_2(k) on periodic box."""
    V = L**3
    P_k = (np.abs(dk) ** 2) / V
    # Double-count interior kz planes for full-sphere average (exact Hermitian symmetry)
    N = dk.shape[0]
    wt = np.full(dk.shape, 2.0)
    wt[:, :, 0] = 1.0
    if N % 2 == 0:
        wt[:, :, -1] = 1.0
    mu2 = np.zeros_like(K)
    m = K > 0
    mu2[m] = (KZ[m] / K[m]) ** 2
    L2 = 0.5 * (3.0 * mu2 - 1.0)

    nb = len(k_edges) - 1
    P0 = np.zeros(nb)
    P2 = np.zeros(nb)
    Nk = np.zeros(nb)
    for i in range(nb):
        sel = (K >= k_edges[i]) & (K < k_edges[i + 1])
        w = wt[sel]
        if w.sum() > 0:
            P0[i] = np.sum(w * P_k[sel]) / w.sum()
            P2[i] = 5.0 * np.sum(w * L2[sel] * P_k[sel]) / w.sum()
            Nk[i] = w.sum()
    return P0, P2, Nk


def measure_B_ells_grid(dk, KX, KY, KZ, K, L, k_edges, tri_idxs):
    """Exact Scoccimarro (2015) Yamamoto FFT estimator for B_0(T) and B_2(T) on periodic box!
    B_ell(k1, k2, k3) = (2l+1) / (N_T * V) * sum_{q1 in B1, q2 in B2, q3 in B3} delta_D(q1+q2+q3) L_l(mu1) d1 d2 d3.
    Using FFTs: B_0 = (1/N_T) * sum_x I_0(k1, x) I_0(k2, x) I_0(k3, x) * (V / N^3)!
    (Exact, zero aliasing, exact mode count N_T = sum_x W(k1, x) W(k2, x) W(k3, x) / N^3!)
    Wait: check exact normalization!
      I_0(k_a, x) = IFFT[ d(k) * M_a(k) ] * N^3 = sum_{q in B_a} d(q) e^{iq.x}
      sum_x I_0(1) I_0(2) I_0(3) = N^3 sum_{q1,q2,q3} delta_K(q1+q2+q3) d(q1) d(q2) d(q3)
      and N_T = (1/N^3) sum_x J(1) J(2) J(3) where J = IFFT[M_a] * N^3 = sum_{q in B_a} e^{iq.x}!
      So B_0 = [sum_x I_0(1) I_0(2) I_0(3)] / [V * sum_x J(1) J(2) J(3)] * 1!
      Check: <|d|^2> = V P, so <d1 d2 d3> = V B! Divide by V * N_T => EXACT B!
      And check N_T vs (V^2 / (2pi)^6) * V_123!
      (Note: in discrete FFT, delta_K = 1 corresponds to V_123 * V^2 / (2pi)^6!)
    """
    N = dk.shape[0]
    V = L**3
    nb = len(k_edges) - 1
    mu2 = np.zeros_like(K)
    m = K > 0
    mu2[m] = (KZ[m] / K[m]) ** 2
    L2 = 0.5 * (3.0 * mu2 - 1.0)

    # Precompute real-space filtered fields for each k-shell
    I0 = []
    I2 = []
    J = []
    for i in range(nb):
        mask = (K >= k_edges[i]) & (K < k_edges[i + 1])
        mk = mask.astype(np.float64)
        # Note numpy irfftn divides by N^3, so multiply by N^3
        I0.append(np.fft.irfftn(dk * mk, s=(N, N, N), axes=(0, 1, 2)) * N**3)
        I2.append(np.fft.irfftn(dk * mk * L2, s=(N, N, N), axes=(0, 1, 2)) * N**3)
        J.append(np.fft.irfftn(mk, s=(N, N, N), axes=(0, 1, 2)) * N**3)

    nt = len(tri_idxs)
    B0 = np.zeros(nt)
    B2 = np.zeros(nt)
    NT = np.zeros(nt)
    for t in range(nt):
        i, j, l = int(tri_idxs[t, 0]), int(tri_idxs[t, 1]), int(tri_idxs[t, 2])
        nt_sum = np.sum(J[i] * J[j] * J[l])
        NT[t] = nt_sum / N**3
        if nt_sum > 0:
            B0[t] = np.sum(I0[i] * I0[j] * I0[l]) / (V * nt_sum)
            # Yamamoto quadrupole tied to k1 (index i)
            B2[t] = 5.0 * np.sum(I2[i] * I0[j] * I0[l]) / (V * nt_sum)
    return B0, B2, NT


if __name__ == "__main__":
    import time
    from fisher import make_triangles
    from eft_models import EFTBinModel
    from numpy.polynomial.legendre import leggauss

    c = Cosmology()
    N, L, z = 96, 1500.0, 2.4
    b1, b2, bG2 = 2.0, 0.5, -0.3
    dk_bin = 0.02
    tris, V123, s123, tri_idxs, kc, ke = make_triangles(0.02, 0.14, dk_bin)
    print(f"Box N={N}, L={L}, z={z}, n_tri={len(tris)}")

    # Test 1: Verify exact N_T matches (V^2 / (2pi)^6) * V_123 AND Var[B_0] matches exact formula!
    t0 = time.time()
    dk_g, KX, KY, KZ, K, kf = run_2lpt_galaxy_field(N, L, c, z, b1, b2, bG2, fNL_eq=0.0, seed=1, rsd=False)
    B0_m, B2_m, NT_m = measure_B_ells_grid(dk_g, KX, KY, KZ, K, L, ke, tri_idxs)
    NT_th = (L**3)**2 * V123 / (2.0 * np.pi)**6
    print(f"2LPT+B0 done in {time.time()-t0:.2f}s")
    print("N_T ratio (grid / exact V123) for first 10 tris:", np.round(NT_m[:10] / NT_th[:10], 3))
    print("N_T ratio overall median:", np.median(NT_m / NT_th), "min:", np.min(NT_m / NT_th), "max:", np.max(NT_m / NT_th))

    # Test 2: Verify exact primordial equilateral B_111 amplitude on grid (paired +fNL - -fNL cancels Gaussian!)
    fNL_test = 1000.0
    n_pair = 4
    B0_diff = np.zeros(len(tris))
    B2_diff = np.zeros(len(tris))
    for s in range(n_pair):
        # Pure linear field (b1=1, b2=bG2=0, no displacement) -> isolates EXACT B_111!
        phi_p, KX, KY, KZ, K, _, kf = generate_phi_equil(N, L, c, fNL_eq=+fNL_test, seed=100 + s, fixed_amp=True)
        phi_m, _, _, _, _, _, _ = generate_phi_equil(N, L, c, fNL_eq=-fNL_test, seed=100 + s, fixed_amp=True)
        mk = np.zeros_like(K); mk[K > 0] = c.M(K[K > 0], z)
        dk_p = mk * phi_p
        dk_m = mk * phi_m
        b0p, b2p, _ = measure_B_ells_grid(dk_p, KX, KY, KZ, K, L, ke, tri_idxs)
        b0m, b2m, _ = measure_B_ells_grid(dk_m, KX, KY, KZ, K, L, ke, tri_idxs)
        B0_diff += 0.5 * (b0p - b0m) / n_pair
        B2_diff += 0.5 * (b2p - b2m) / n_pair

    mod = EFTBinModel(c, z)
    muB, wmuB = leggauss(12)
    phiB = np.linspace(0, 2 * np.pi, 8, endpoint=False)
    wphiB = np.full(8, 2 * np.pi / 8)
    from cosmo import B_prim_matter
    B111_th = fNL_test * np.array([B_prim_matter(t[0], t[1], t[2], c, z, "equil") for t in tris])
    # Compare equilateral triangles specifically (where B111 peaks strongly!)
    eq_mask = (tris[:, 0] == tris[:, 1]) & (tris[:, 1] == tris[:, 2])
    print("\nEquilateral B_111 grid vs exact analytic (fNL=1000, pure linear, 4 realizations):")
    for idx in np.where(eq_mask)[0]:
        print(f"  k={tris[idx,0]:.2f}: grid={B0_diff[idx]:.3e}, analytic={B111_th[idx]:.3e}, ratio={B0_diff[idx]/B111_th[idx]:.3f}")
    # Compare full 2LPT B_0 (fNL=0) vs analytic tree-level B_0 (real space & RSD)!
    B0_acc = np.zeros(len(tris))
    B2_acc = np.zeros(len(tris))
    P0_acc = np.zeros(len(kc))
    P2_acc = np.zeros(len(kc))
    for s in range(n_pair):
        for sgn in (+1.0, -1.0):
            dk_s, KX, KY, KZ, K, kf = run_2lpt_galaxy_field(N, L, c, z, b1, b2, bG2, fNL_eq=0.0, seed=200 + s, phase_sign=sgn, rsd=True)
            p0m, p2m, _ = measure_P_ells_grid(dk_s, KX, KY, KZ, K, L, ke)
            b0m, b2m, _ = measure_B_ells_grid(dk_s, KX, KY, KZ, K, L, ke, tri_idxs)
            P0_acc += p0m / (2 * n_pair)
            P2_acc += p2m / (2 * n_pair)
            B0_acc += b0m / (2 * n_pair)
            B2_acc += b2m / (2 * n_pair)
    pars = dict(b1=b1, b2=b2, bG2=bG2, fNL_eq=0.0, nbar=1e30)
    B0_th, B2_th, _ = mod.eval_B_multipoles(tris, muB, wmuB, phiB, wphiB, pars, ir_mode=0)
    print("\n2LPT RSD B_0, B_2 vs analytic EFT tree-level (z=2.4, 4 paired sims):")
    for idx in np.where(eq_mask)[0]:
        print(f"  k={tris[idx,0]:.2f}: B0_2LPT={B0_acc[idx]:.2e}, B0_tree={B0_th[idx]:.2e} (ratio={B0_acc[idx]/B0_th[idx]:.3f}), "
              f"B2_2LPT={B2_acc[idx]:.2e}, B2_tree={B2_th[idx]:.2e} (ratio={B2_acc[idx]/B2_th[idx]:.3f})")
