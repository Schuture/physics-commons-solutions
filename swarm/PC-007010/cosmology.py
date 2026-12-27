"""Shared cosmology, periodic grid construction (1D and 3D), and exact PNG score functions.

Conventions
-----------
- Cosmology matching arXiv:2606.18227: Omega_m = 0.3, Omega_Lambda = 0.7,
  Omega_b = 0.048, h = 0.7, n_s = 0.967, sigma_8 = 0.81 (BBKS + Sugiyama 1995 transfer).
- Unitary DFT on N_cell grid points:
    delta(m) = (1/sqrt(N_cell)) sum_x exp(-i k_m . x) delta(x),
    delta(x) = (1/sqrt(N_cell)) sum_m exp(+i k_m . x) delta(m).
  Parseval: sum_x |delta(x)|^2 = sum_m |delta(m)|^2.
- Zero mode (m = 0) excluded from both initial field delta and observed tracer delta_g.
- Nonlinearity parameter:
    eta = sqrt(Var(b2 * (delta^2 - <delta^2>)) / Var(b1 * delta))
        = sqrt(2) * |b2| * sigma_delta / |b1|.
  The deeply nonlinear regime (where quadratic term dominates linear term) is eta >= 1.
"""
import math
import numpy as np


def bbks_transfer(k_hmpc, Omega_m=0.3, Omega_b=0.048, h=0.7):
    """BBKS transfer function with Sugiyama (1995) baryon shape parameter."""
    Gamma = Omega_m * h * math.exp(-Omega_b - math.sqrt(2.0 * h) * Omega_b / Omega_m)
    q = np.maximum(np.asarray(k_hmpc, dtype=np.float64) / Gamma, 1e-30)
    return (
        np.log(1.0 + 2.34 * q)
        / (2.34 * q)
        * (1.0 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** (-0.25)
    )


def M_transfer(k_hmpc, Omega_m=0.3):
    """Poisson-equation factor M(k) relating linear density delta(k) = M(k) Phi(k) at z=0."""
    H0_c = 1.0 / 2997.92458  # h/Mpc
    k = np.asarray(k_hmpc, dtype=np.float64)
    return (2.0 * k**2 * bbks_transfer(k, Omega_m=Omega_m)) / (3.0 * Omega_m * H0_c**2)


def _tophat_W(x):
    x = np.asarray(x, dtype=np.float64)
    return np.where(x < 1e-3, 1.0 - x**2 / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / (x**3))


def P_phi_3d(k_hmpc, A_s=2.1e-9, k_p=0.05 / 0.7, n_s=0.967):
    """Primordial potential power spectrum P_Phi(k) in (Mpc/h)^3 (matter-domination 3/5 factor)."""
    k = np.maximum(np.asarray(k_hmpc, dtype=np.float64), 1e-30)
    return (3.0 / 5.0) ** 2 * 2.0 * np.pi**2 * A_s / (k**3) * (k / k_p) ** (n_s - 1.0)


def _sigma8_norm():
    kg = np.logspace(-4, 2, 4000)
    dlnk = math.log(kg[1] / kg[0])
    pu = (M_transfer(kg) ** 2) * P_phi_3d(kg)
    sig8_sq = float(np.sum(kg**3 * pu / (2.0 * np.pi**2) * _tophat_W(kg * 8.0) ** 2) * dlnk)
    return (0.81**2) / sig8_sq


_SIG8_SCALE = _sigma8_norm()


def P_lin_3d(k_hmpc):
    """Linear matter power spectrum at z=0 normalized to sigma_8 = 0.81, in (Mpc/h)^3."""
    return _SIG8_SCALE * (M_transfer(k_hmpc) ** 2) * P_phi_3d(k_hmpc)


def sigma_delta_3d(k_max, k_min=0.00314):
    """Continuous 3D linear rms fluctuation integrated over [k_min, k_max] in h/Mpc."""
    kg = np.logspace(math.log10(k_min), math.log10(k_max), 2000)
    dlnk = math.log(kg[1] / kg[0])
    var = float(np.sum(kg**3 * P_lin_3d(kg) / (2.0 * np.pi**2)) * dlnk)
    return math.sqrt(var)


def build_grid_model(dim, N_side, k_max=0.40, L=None, sigma_delta_target=None,
                     k_cut=None, spectrum="lcdm"):
    """Build a 1D or 3D periodic grid model with colored linear power spectrum.

    For dim=1: N_cell = N_side, modes k_m = m * k_f with m in [-(N//2), ..., N//2],
        k_f = k_max / (N_side // 2) if L is None else 2*pi/L.
        Mode variance matches 3D d(sigma^2)/dk = k^2 P_L(k)/(2*pi^2) * k_f (or white if spectrum='white').
    For dim=3: N_cell = N_side**3, box side L = pi * N_side / k_max (Nyquist = k_max) if L is None.
        Mode variance = (N_cell / L^3) * P_L(k). If k_cut is set, sharp-k filter sets modes with k > k_cut to 0.
    If sigma_delta_target is given, v_full is rescaled so sqrt(sum(v_full)) = sigma_delta_target
    (preserving the exact LambdaCDM spectral shape P(k) and transfer ratio M(k)).
    """
    assert dim in (1, 3)
    if dim == 1:
        N = N_side
        k_f = (k_max / (N // 2)) if L is None else (2.0 * np.pi / L)
        L = 2.0 * np.pi / k_f
        shape = (N,)
        m_arr = np.fft.fftfreq(N, d=1.0 / N)
        k_mag = np.abs(m_arr) * k_f
        nz = k_mag > 0
        if k_cut is not None:
            nz = nz & (k_mag <= k_cut + 1e-12)
        v_full = np.zeros(N, dtype=np.float64)
        M_full = np.zeros(N, dtype=np.float64)
        if spectrum == "white":
            v_full[nz] = 1.0
            M_full[nz] = 1.0
        elif spectrum == "lcdm":
            v_full[nz] = N * (k_mag[nz] ** 2 * P_lin_3d(k_mag[nz]) / (2.0 * np.pi**2)) * k_f
            M_full[nz] = M_transfer(k_mag[nz])
        else:
            raise ValueError(spectrum)
        # Orthonormal real-space covariance C = F^H diag(v) F
        idx = np.arange(N)
        F = np.exp(-2j * np.pi * np.outer(idx, idx) / N) / math.sqrt(N)
    else:
        N = N_side**3
        if L is None:
            # Set Nyquist frequency pi * N_side / L = k_max
            L = math.pi * N_side / k_max
        k_f = 2.0 * np.pi / L
        shape = (N_side, N_side, N_side)
        m1 = np.fft.fftfreq(N_side, d=1.0 / N_side)
        mx, my, mz = np.meshgrid(m1, m1, m1, indexing="ij")
        k_mag = k_f * np.sqrt(mx**2 + my**2 + mz**2)
        nz = k_mag > 0
        if k_cut is not None:
            nz = nz & (k_mag <= k_cut + 1e-12)
        v_full = np.zeros(shape, dtype=np.float64)
        M_full = np.zeros(shape, dtype=np.float64)
        if spectrum == "white":
            v_full[nz] = 1.0
            M_full[nz] = 1.0
        elif spectrum == "lcdm":
            v_full[nz] = (N / (L**3)) * P_lin_3d(k_mag[nz])
            M_full[nz] = M_transfer(k_mag[nz])
        else:
            raise ValueError(spectrum)
        # Build explicit real-space covariance for small grids (N <= 216)
        v_flat = v_full.ravel()
        F = None
        if N <= 512:
            # Real-space coords x_i in {0..N_side-1}
            coords = np.stack(np.meshgrid(np.arange(N_side), np.arange(N_side),
                                          np.arange(N_side), indexing="ij"), axis=-1).reshape(N, 3)
            m_coords = np.stack([mx, my, mz], axis=-1).reshape(N, 3)
            phase = (2.0 * np.pi / N_side) * (m_coords @ coords.T)
            F = np.exp(-1j * phase) / math.sqrt(N)

    if sigma_delta_target is not None:
        cur_var = float(np.mean(v_full))
        scale = (sigma_delta_target**2) / cur_var
        v_full = v_full * scale
    else:
        scale = 1.0

    # Primordial potential variance v_phi = v / M(k)^2
    vphi_full = np.zeros_like(v_full)
    pos = v_full > 0
    vphi_full[pos] = v_full[pos] / (M_full[pos] ** 2)

    # Real-space covariance C, precision Pinv, and whitened basis L_mat (N, d_dim)
    v_flat = v_full.ravel()
    if F is not None:
        C = ((F.conj().T * v_flat[None, :]) @ F).real
        inv_v = np.where(v_flat > 0, 1.0 / np.where(v_flat > 0, v_flat, 1.0), 0.0)
        Pinv = ((F.conj().T * inv_v[None, :]) @ F).real
        evals, evecs = np.linalg.eigh(C)
        keep = evals > 1e-14 * float(np.max(evals))
        B = evecs[:, keep]
        lam = evals[keep]
        L_mat = B * np.sqrt(lam)[None, :]
    else:
        C = Pinv = B = lam = L_mat = None

    # Precompute unique k-shells (excluding k=0)
    k_flat = k_mag.ravel()
    active = (v_flat > 0)
    k_vals = np.unique(np.round(k_flat[active], 10))
    # Dimensionless ratio of k_max/k_f
    return {
        "dim": dim,
        "N_side": N_side,
        "N": N,
        "shape": shape,
        "L": float(L),
        "k_f": float(k_f),
        "k_max": float(np.max(k_flat[active])),
        "k_mag": k_mag,
        "k_vals": k_vals,
        "v_full": v_full,
        "vphi_full": vphi_full,
        "M_full": M_full,
        "active": active,
        "sigma_d": math.sqrt(float(np.mean(v_full))),
        "scale": float(scale),
        "C": C,
        "Pinv": Pinv,
        "B": B,
        "lam": lam,
        "L_mat": L_mat,
        "d_dim": int(B.shape[1]) if B is not None else int(np.sum(active)),
        "spectrum": spectrum,
    }


def _fft_n(x, model):
    if model["dim"] == 1:
        return np.fft.fft(x, axis=-1) / math.sqrt(model["N"])
    x_nd = x.reshape(x.shape[:-1] + model["shape"])
    return np.fft.fftn(x_nd, axes=(-3, -2, -1)) / math.sqrt(model["N"])


def _ifft_n(xk, model):
    if model["dim"] == 1:
        return np.fft.ifft(xk, axis=-1).real * math.sqrt(model["N"])
    out = np.fft.ifftn(xk, axes=(-3, -2, -1)).real * math.sqrt(model["N"])
    return out.reshape(xk.shape[:-3] + (model["N"],))


def png_score_fft(delta_x, model, shape="local"):
    """Exact prior score d ln P(delta | f_NL) / d f_NL |_{f_NL=0} via O(N log N) unitary FFT.

    Accepts delta_x of shape (..., N). Verified to ~1e-15 against brute-force triple sum.
    Templates (normalized identically at equilateral triangles k1=k2=k3):
      - local:       B_Phi = 2 [P1 P2 + P2 P3 + P3 P1]
      - equilateral: B_Phi = 6 [-P1 P2 - P2 P3 - P3 P1 - 2(P1 P2 P3)^(2/3) + (P1^(1/3) P2^(2/3) P3 + 5 perms)]
    Note: for white spectrum, M=1, vphi=v, and both reduce to identical contact skewness.
    """
    vphi = model["vphi_full"]
    M = model["M_full"]
    dk = _fft_n(delta_x, model)
    inv_M = np.where(M > 0, 1.0 / np.where(M > 0, M, 1.0), 0.0)
    phik = dk * inv_M
    inv_v = np.where(vphi > 0, 1.0 / np.where(vphi > 0, vphi, 1.0), 0.0)
    phi_x = _ifft_n(phik, model)
    c1_x = _ifft_n(phik * inv_v, model)
    if shape == "local":
        return np.sum(phi_x**2 * c1_x, axis=-1)
    elif shape == "equilateral":
        inv_v13 = np.where(vphi > 0, np.where(vphi > 0, vphi, 1.0) ** (-1.0 / 3.0), 0.0)
        inv_v23 = inv_v13**2
        p13_x = _ifft_n(phik * inv_v13, model)
        p23_x = _ifft_n(phik * inv_v23, model)
        return np.sum(
            -3.0 * phi_x**2 * c1_x - 2.0 * p13_x**3 + 6.0 * phi_x * p13_x * p23_x,
            axis=-1,
        )
    else:
        raise ValueError(f"Unknown PNG shape: {shape}")


def phi_from_delta(delta_x, model):
    """Return primordial potential field Phi(x) = F^{-1}[delta(k)/M(k)] (shape (..., N))."""
    M = model["M_full"]
    dk = _fft_n(delta_x, model)
    inv_M = np.where(M > 0, 1.0 / np.where(M > 0, M, 1.0), 0.0)
    return _ifft_n(dk * inv_M, model)


def delta_quad_png(delta_x, model, shape="local"):
    """Exact O(f_NL) quadratic IC perturbation d^(2)(delta) = M * Q_shape(Phi) with zero k=0 mode.

    Satisfies the exact algebraic identity:
      sum_k delta^*(k) d^(2)(k) / v(k) == png_score_fft(delta_x, model, shape)
    and Tr(DQ(Phi)) == 0 (because Phi(k=0)=0 and Q(k=0)=0), so the map
      delta(f_NL) = delta + f_NL * delta_quad_png(delta, model, shape)
    matches the Edgeworth PNG density identically at O(f_NL) for both local and equilateral templates.
    Enables exact common-random-numbers (CRN) pathwise derivatives wrt f_NL.
    """
    vphi = model["vphi_full"]
    M = model["M_full"]
    dk = _fft_n(delta_x, model)
    inv_M = np.where(M > 0, 1.0 / np.where(M > 0, M, 1.0), 0.0)
    phik = dk * inv_M
    phi_x = _ifft_n(phik, model)
    if shape == "local":
        q_k = _fft_n(phi_x**2, model)
    elif shape == "equilateral":
        pos = vphi > 0
        v_safe = np.where(pos, vphi, 1.0)
        v13 = np.where(pos, v_safe ** (1.0 / 3.0), 0.0)
        v23 = v13**2
        inv_v13 = np.where(pos, v_safe ** (-1.0 / 3.0), 0.0)
        p_m13 = _ifft_n(phik * inv_v13, model)
        q_k = (
            -3.0 * _fft_n(phi_x**2, model)
            - 2.0 * v23 * _fft_n(p_m13**2, model)
            + 6.0 * v13 * _fft_n(phi_x * p_m13, model)
        )
    else:
        raise ValueError(f"Unknown PNG shape: {shape}")
    q_k = np.where(model["v_full"] > 0, q_k, 0.0)
    return _ifft_n(q_k * M, model)


def initial_fnl_fisher(model, shape="local"):
    """Exact primordial (initial-field) Fisher information F_ff^{init} = (1/6) sum_{k1+k2+k3=0} B_t^2/(P1 P2 P3).
    Sets the Data Processing Inequality upper bound on F_ff^{FL} (when b_phi = 0)."""
    vphi = model["vphi_full"].ravel()
    N_side = model["N_side"]
    dim = model["dim"]
    if dim == 1:
        N = N_side
        if N > 64:
            return None
        s = 0.0
        for m1 in range(1, N):
            p1 = vphi[m1]
            if p1 <= 0:
                continue
            for m2 in range(1, N):
                p2 = vphi[m2]
                if p2 <= 0:
                    continue
                m3 = (-m1 - m2) % N
                p3 = vphi[m3]
                if p3 <= 0:
                    continue
                if shape == "local":
                    bt = 2.0 * (p1 * p2 + p2 * p3 + p3 * p1)
                else:
                    bt = 6.0 * (
                        -p1 * p2 - p2 * p3 - p3 * p1
                        - 2.0 * (p1 * p2 * p3) ** (2.0 / 3.0)
                        + (
                            p1 ** (1 / 3) * p2 ** (2 / 3) * p3
                            + p1 ** (2 / 3) * p2 ** (1 / 3) * p3
                            + p2 ** (1 / 3) * p3 ** (2 / 3) * p1
                            + p2 ** (2 / 3) * p3 ** (1 / 3) * p1
                            + p3 ** (1 / 3) * p1 ** (2 / 3) * p2
                            + p3 ** (2 / 3) * p1 ** (1 / 3) * p2
                        )
                    )
                s += (bt * bt) / (p1 * p2 * p3)
        return s / (6.0 * N)
    else:
        # Exact via Monte Carlo on pure Gaussian? No, exact triple sum on 3D N_side <= 6 (N <= 216 -> 216^2 = 46656 pairs!)
        N = model["N"]
        if N > 216:
            return None
        coords = np.stack(
            np.meshgrid(np.arange(N_side), np.arange(N_side), np.arange(N_side), indexing="ij"),
            axis=-1,
        ).reshape(N, 3)
        # Index mapping from (mx,my,mz) mod N_side -> flat index
        def idx_of(c):
            return (c[..., 0] % N_side) * (N_side**2) + (c[..., 1] % N_side) * N_side + (c[..., 2] % N_side)
        nz_idx = np.where(vphi > 0)[0]
        c_nz = coords[nz_idx]
        p_nz = vphi[nz_idx]
        m3_idx = idx_of(-(c_nz[:, None, :] + c_nz[None, :, :]))
        p3 = vphi[m3_idx]
        mask = p3 > 0
        p1 = np.broadcast_to(p_nz[:, None], p3.shape)[mask]
        p2 = np.broadcast_to(p_nz[None, :], p3.shape)[mask]
        p3m = p3[mask]
        if shape == "local":
            bt = 2.0 * (p1 * p2 + p2 * p3m + p3m * p1)
        else:
            bt = 6.0 * (
                -p1 * p2 - p2 * p3m - p3m * p1
                - 2.0 * (p1 * p2 * p3m) ** (2.0 / 3.0)
                + (
                    p1 ** (1 / 3) * p2 ** (2 / 3) * p3m
                    + p1 ** (2 / 3) * p2 ** (1 / 3) * p3m
                    + p2 ** (1 / 3) * p3m ** (2 / 3) * p1
                    + p2 ** (2 / 3) * p3m ** (1 / 3) * p1
                    + p3m ** (1 / 3) * p1 ** (2 / 3) * p2
                    + p3m ** (2 / 3) * p1 ** (1 / 3) * p2
                )
            )
        return float(np.sum((bt * bt) / (p1 * p2 * p3m))) / (6.0 * N)
