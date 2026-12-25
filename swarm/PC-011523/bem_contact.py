"""Periodic FFT-BEM elastic contact solver (Polonsky-Keer 1999 CG) and
self-affine fractal rough surface generator for PC-011523.

All conventions:
- Periodic domain [0, L)^2 discretized on N x N grid, dx = L / N.
- Surface height z(x, y) is positive toward the opposing solid (peaks have z > 0).
- Normal surface displacement u(x, y) is positive into the elastic half-space.
- Local gap g(x, y) = g0 + u(x, y) - z(x, y) >= 0, pressure p(x, y) >= 0,
  complementarity p * g = 0, mean pressure <p> = p0.
- Exact periodic Boussinesq kernel in Fourier space: u_hat(q) = (2 / (E_star * q)) * p_hat(q)
  for q > 0, and 0 for q = 0.
"""

from __future__ import annotations

import numpy as np


def wavevectors(N: int, L: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (qx, qy, q) grids matching numpy.fft.rfft2 layout."""
    freqs_y = 2.0 * np.pi * np.fft.fftfreq(N, d=L / N)
    freqs_x = 2.0 * np.pi * np.fft.rfftfreq(N, d=L / N)
    qx, qy = np.meshgrid(freqs_x, freqs_y)
    q = np.sqrt(qx * qx + qy * qy)
    return qx, qy, q


def elastic_kernel_rfft(N: int, L: float, E_star: float) -> np.ndarray:
    """Periodic elastic half-space influence kernel in rfft2 space."""
    _, _, q = wavevectors(N, L)
    K = np.zeros_like(q)
    mask = q > 0.0
    K[mask] = 2.0 / (E_star * q[mask])
    return K


def apply_kernel_rfft(field: np.ndarray, K: np.ndarray) -> np.ndarray:
    """Convolve a real 2D field with a real symmetric rfft2 kernel."""
    return np.fft.irfft2(np.fft.rfft2(field) * K, s=field.shape)


def solve_contact_fft_bem(
    z: np.ndarray,
    L: float,
    E_star: float,
    p0: float,
    *,
    tol_gap: float = 1e-10,
    tol_force: float = 1e-10,
    max_iter: int = 2000,
    p_init: np.ndarray | None = None,
) -> dict:
    """Solve unilateral frictionless elastic contact via Polonsky-Keer (1999) CG.

    Returns dict with keys:
        p, g, u, mask, area_frac, g0, iters, gap_err, force_err, p_mean_contact
    """
    N = z.shape[0]
    assert z.shape == (N, N), "Surface z must be square N x N."
    if p0 <= 0.0:
        raise ValueError("Mean pressure p0 must be positive.")

    K = elastic_kernel_rfft(N, L, E_star)
    z0 = z - np.mean(z)
    h_scale = float(np.std(z0))
    if h_scale == 0.0:
        p = np.full_like(z0, p0)
        return {
            "p": p,
            "g": np.zeros_like(z0),
            "u": np.zeros_like(z0),
            "mask": np.ones_like(z0, dtype=bool),
            "area_frac": 1.0,
            "g0": 0.0,
            "iters": 0,
            "gap_err": 0.0,
            "force_err": 0.0,
            "p_mean_contact": float(p0),
        }

    if p_init is None:
        p = np.full_like(z0, p0, dtype=np.float64)
    else:
        p = np.maximum(p_init.astype(np.float64, copy=True), 0.0)
        pm = np.mean(p)
        p = p * (p0 / pm) if pm > 0.0 else np.full_like(z0, p0)

    t = np.zeros_like(p)
    G_prev = 1.0
    delta_flag = 0
    iters = 0
    g = np.zeros_like(p)
    u = np.zeros_like(p)
    g0 = 0.0
    gap_err = np.inf
    force_err = np.inf

    for it in range(1, max_iter + 1):
        iters = it
        u = apply_kernel_rfft(p, K)
        g_raw = u - z0
        I_c = p > 0.0
        if not np.any(I_c):
            p[:] = p0
            continue
        # Shift so mean gap on active contact nodes is zero
        g0 = -float(np.mean(g_raw[I_c]))
        g = g_raw + g0

        # Active-set residual restricted to I_c
        g_c = g[I_c]
        G_k = float(np.dot(g_c, g_c))

        # Check convergence criteria:
        # 1) Active nodes have zero gap: rms(g[I_c]) / h_scale < tol_gap
        # 2) Inactive nodes have non-negative gap: max(-g[~I_c]) / h_scale < tol_gap
        # 3) Load balance: |<p> - p0| / p0 < tol_force
        rms_gc = float(np.sqrt(G_k / np.count_nonzero(I_c))) / h_scale
        min_go = float(np.min(g[~I_c])) / h_scale if np.any(~I_c) else 0.0
        viol_o = max(0.0, -min_go)
        gap_err = max(rms_gc, viol_o)
        force_err = abs(float(np.mean(p)) - p0) / p0
        if gap_err < tol_gap and force_err < tol_force:
            break

        # Polonsky-Keer overlap set I_ol: inactive nodes with negative gap
        I_ol = (~I_c) & (g < 0.0)
        if np.any(I_ol):
            delta_flag = 0
            # Reset conjugate direction when new nodes enter contact
            t.fill(0.0)
            t[I_c] = g[I_c]
        else:
            if delta_flag == 1:
                beta = 0.0
            else:
                beta = G_k / G_prev if G_prev > 0.0 else 0.0
            t[~I_c] = 0.0
            t[I_c] = g[I_c] + beta * t[I_c]

        G_prev = G_k

        # Compute optimal step tau along descent direction t
        r = apply_kernel_rfft(t, K)
        if np.any(I_c):
            r_c = r[I_c]
            r_c = r_c - np.mean(r_c)
            denom = float(np.dot(r_c, r_c))
            num = float(np.dot(g[I_c], r_c))
            if denom > 0.0:
                tau = num / denom
            else:
                tau = 0.0
        else:
            tau = 0.0

        # Ensure step makes progress (fallback to positive step if numerical cancellation)
        if not np.isfinite(tau) or tau <= 0.0:
            # Steepest descent on active set
            t.fill(0.0)
            t[I_c] = g[I_c]
            r = apply_kernel_rfft(t, K)
            r_c = r[I_c] - np.mean(r[I_c])
            denom = float(np.dot(r_c, r_c))
            tau = float(np.dot(g[I_c], r_c)) / denom if denom > 0.0 else 0.0

        # Keep track of old contact set to detect newly opened nodes
        p_new = p - tau * t
        # Handle Polonsky-Keer overlap step when I_ol non-empty: push back via
        # direct negative-gap step on overlap nodes scaled to preserve stability
        neg_mask = p_new < 0.0
        if np.any(neg_mask):
            p_new[neg_mask] = 0.0
            delta_flag = 1
        else:
            delta_flag = 0

        if np.any(I_ol):
            # Include overlap nodes using steepest-descent nudge proportional to |g|
            p_ol_cand = -g[I_ol] * (E_star * (np.pi / L))
            # Scale overlap pressure safely by comparing against typical step
            p_scale = max(float(np.mean(p_new[p_new > 0.0])) if np.any(p_new > 0.0) else p0, p0)
            p_ol_cand = np.minimum(p_ol_cand, 2.0 * p_scale)
            p_new[I_ol] = p_ol_cand

        # Enforce exact load balance via uniform scaling (keeps active set & p >= 0)
        p_mean = float(np.mean(p_new))
        if p_mean > 0.0:
            p_new *= p0 / p_mean
        else:
            p_new[:] = p0
        p = p_new

    mask = p > 0.0
    # Final exact gap consistent with final p
    u = apply_kernel_rfft(p, K)
    g_raw = u - z0
    if np.any(mask):
        g0 = -float(np.mean(g_raw[mask]))
    g = g_raw + g0
    rms_gc = float(np.sqrt(np.mean(g[mask] ** 2))) / h_scale if np.any(mask) else 0.0
    viol_o = max(0.0, -float(np.min(g[~mask])) / h_scale) if np.any(~mask) else 0.0
    gap_err = max(rms_gc, viol_o)
    force_err = abs(float(np.mean(p)) - p0) / p0
    area_frac = float(np.mean(mask))
    return {
        "p": p,
        "g": g,
        "u": u,
        "mask": mask,
        "area_frac": area_frac,
        "g0": g0,
        "iters": iters,
        "gap_err": gap_err,
        "force_err": force_err,
        "p_mean_contact": float(np.mean(p[mask])) if np.any(mask) else 0.0,
    }


def solve_contact_dense_bem(
    z: np.ndarray,
    L: float,
    E_star: float,
    p0: float,
    *,
    tol: float = 1e-10,
    max_iter: int = 200,
) -> np.ndarray:
    """Independent dense-matrix active-set elastic contact solver (for small N cross-check).

    Constructs the exact N^2 x N^2 periodic elastic compliance matrix directly
    by summing Fourier modes (without FFT) and solves the KKT linear system
    on each active set until complementarity holds.
    """
    N = z.shape[0]
    n_pts = N * N
    dx = L / N
    coords = np.arange(N) * dx
    X, Y = np.meshgrid(coords, coords)
    x = X.ravel()
    y = Y.ravel()
    z_vec = (z - np.mean(z)).ravel()

    # Build discrete periodic kernel via explicit cosine sum on (kx, ky)
    k_vals = np.fft.fftfreq(N, d=dx) * 2.0 * np.pi
    KX, KY = np.meshgrid(k_vals, k_vals)
    Q = np.sqrt(KX * KX + KY * KY)
    K_hat = np.zeros_like(Q)
    K_hat[Q > 0.0] = 2.0 / (E_star * Q[Q > 0.0])

    # Compute real-space kernel K_real[i, j] = (1/N^2) sum_{q} K_hat(q) cos(qx*i*dx + qy*j*dx)
    # Using shift-invariance: K_real depends only on (di, dj) mod N
    K_shift = np.fft.ifft2(K_hat).real  # exact DFT definition matching rfft2
    idx_x = np.arange(N)
    IX, IY = np.meshgrid(idx_x, idx_x)
    ix = IX.ravel()
    iy = IY.ravel()
    di = (ix[:, None] - ix[None, :]) % N
    dj = (iy[:, None] - iy[None, :]) % N
    A = K_shift[dj, di]  # matrix mapping p -> u

    active = np.ones(n_pts, dtype=bool)
    p = np.full(n_pts, p0)
    for _ in range(max_iter):
        idx = np.flatnonzero(active)
        m = idx.size
        # Saddle-point system: [A_cc, 1; 1^T, 0] [p_c; g0] = [z_c; n_pts * p0]
        M = np.zeros((m + 1, m + 1), dtype=np.float64)
        M[:m, :m] = A[np.ix_(idx, idx)]
        M[:m, m] = 1.0
        M[m, :m] = 1.0
        rhs = np.zeros(m + 1, dtype=np.float64)
        rhs[:m] = z_vec[idx]
        rhs[m] = n_pts * p0
        sol = np.linalg.solve(M, rhs)
        p_c = sol[:m]
        g0 = sol[m]

        if np.min(p_c) < -tol * p0:
            # Drop all strictly negative pressure points (or most negative for stability)
            p_full = np.zeros(n_pts)
            p_full[idx] = p_c
            drop = idx[p_c < -tol * p0]
            # Drop batch safely (at most half at once if large)
            if drop.size > max(1, m // 4):
                order = np.argsort(p_c)
                drop = idx[order[: max(1, m // 4)]]
            active[drop] = False
            continue

        p = np.zeros(n_pts)
        p[idx] = np.maximum(p_c, 0.0)
        g = A @ p + g0 - z_vec
        viol = (~active) & (g < -tol * np.std(z_vec))
        if not np.any(viol):
            return p.reshape((N, N))
        # Activate violating points
        active[viol] = True

    raise RuntimeError("Dense active-set BEM did not converge within max_iter.")


def generate_self_affine_surface(
    N: int,
    L: float,
    H: float,
    *,
    q_low_idx: int = 1,
    q_roll_idx: int = 4,
    q_high_idx: int = 64,
    target_hrms_slope: float = 0.05,
    seed: int = 0,
    z_fixed_modes: dict | None = None,
) -> tuple[np.ndarray, dict]:
    """Generate a periodic 2D isotropic self-affine fractal surface.

    PSD:
      C(q) = C0                          for q_low <= q < q_roll
      C(q) = C0 * (q / q_roll)^(-2(1+H)) for q_roll <= q <= q_high
      C(q) = 0                           otherwise

    If target_hrms_slope is provided, rescale z so that exact discrete RMS slope
    sqrt(<|grad z|^2>) equals target_hrms_slope (computed in Fourier space so
    it is identical to parseval grad norm).
    """
    rng = np.random.default_rng(seed)
    qx, qy, q = wavevectors(N, L)
    dq = 2.0 * np.pi / L
    q_low = q_low_idx * dq
    q_roll = q_roll_idx * dq
    q_high = q_high_idx * dq

    psd = np.zeros_like(q)
    band_low = (q >= q_low) & (q < q_roll)
    band_high = (q >= q_roll) & (q <= q_high)
    psd[band_low] = 1.0
    psd[band_high] = (q[band_high] / q_roll) ** (-2.0 * (1.0 + H))

    # Generate Hermitian-symmetric Gaussian spectrum in full fft2 so different
    # mesh sizes N sharing the same physical cutoff q_high can use IDENTICAL
    # complex mode amplitudes (true mesh refinement of the SAME surface!).
    amp = np.sqrt(psd)
    if z_fixed_modes is not None:
        # Use shared random complex amplitudes indexed by integer (iy_signed, ix_pos)
        phase_real = np.zeros_like(q)
        phase_imag = np.zeros_like(q)
        freqs_y = np.rint(np.fft.fftfreq(N, d=1.0 / N)).astype(int)
        freqs_x = np.rint(np.fft.rfftfreq(N, d=1.0 / N)).astype(int)
        for iy_i, ky in enumerate(freqs_y):
            for ix_i, kx in enumerate(freqs_x):
                key = (int(ky), int(kx))
                if key in z_fixed_modes:
                    cr, ci = z_fixed_modes[key]
                    phase_real[iy_i, ix_i] = cr
                    phase_imag[iy_i, ix_i] = ci
        z_hat = amp * (phase_real + 1j * phase_imag)
    else:
        cr = rng.standard_normal(q.shape)
        ci = rng.standard_normal(q.shape)
        z_hat = amp * (cr + 1j * ci)

    # Enforce exact Hermitian symmetry on kx=0 and Nyquist column if even N
    z_hat[0, 0] = 0.0
    if N % 2 == 0:
        z_hat[N // 2, 0] = np.real(z_hat[N // 2, 0])
        z_hat[0, N // 2] = np.real(z_hat[0, N // 2])
        z_hat[N // 2, N // 2] = np.real(z_hat[N // 2, N // 2])
        # Conjugate mirror along kx = 0 and kx = N/2
        for iy in range(1, N // 2):
            z_hat[N - iy, 0] = np.conj(z_hat[iy, 0])
            z_hat[N - iy, N // 2] = np.conj(z_hat[iy, N // 2])
    else:
        for iy in range(1, (N + 1) // 2):
            z_hat[N - iy, 0] = np.conj(z_hat[iy, 0])

    # Scale to match target RMS slope independent of N (exact Parseval normalization)
    z = np.fft.irfft2(z_hat, s=(N, N)) * (N * N)
    gz_x = np.fft.irfft2(1j * qx * np.fft.rfft2(z), s=(N, N))
    gz_y = np.fft.irfft2(1j * qy * np.fft.rfft2(z), s=(N, N))
    h_prime = float(np.sqrt(np.mean(gz_x * gz_x + gz_y * gz_y)))
    if h_prime > 0.0:
        z *= target_hrms_slope / h_prime

    # Also compute exact RMS height and RMS curvature
    z_hat_f = np.fft.rfft2(z)
    lap_z = np.fft.irfft2(-(q * q) * z_hat_f, s=(N, N))
    meta = {
        "N": N,
        "L": L,
        "H": H,
        "q_low_idx": q_low_idx,
        "q_roll_idx": q_roll_idx,
        "q_high_idx": q_high_idx,
        "h_rms": float(np.std(z)),
        "h_prime_rms": float(
            np.sqrt(
                np.mean(
                    np.fft.irfft2(1j * qx * z_hat_f, s=(N, N)) ** 2
                    + np.fft.irfft2(1j * qy * z_hat_f, s=(N, N)) ** 2
                )
            )
        ),
        "lap_rms": float(np.sqrt(np.mean(lap_z * lap_z))),
        "seed": seed,
    }
    return z, meta


def generate_correlated_random_field(
    N: int,
    L: float,
    xi: float,
    *,
    seed: int = 0,
    kind: str = "gaussian",
    binary_f: float = 0.5,
) -> np.ndarray:
    """Generate a zero-mean, unit-variance 2D periodic random field with correlation length xi.

    kind:
      - 'gaussian': Gaussian spectrum exp(-q^2 * xi^2 / 4), normalized to mean=0, std=1.
      - 'binary': thresholded Gaussian field with exact fraction binary_f equal to +1
                  (rest -1), returned unnormalized (+1/-1 indicators).
    """
    rng = np.random.default_rng(seed)
    _, _, q = wavevectors(N, L)
    filt = np.exp(-0.125 * (q * xi) ** 2)
    if xi <= 0.0:
        filt = np.ones_like(q)
    raw = np.fft.irfft2(np.fft.rfft2(rng.standard_normal((N, N))) * filt, s=(N, N))
    raw -= np.mean(raw)
    std = float(np.std(raw))
    if std > 0.0:
        raw /= std
    if kind == "gaussian":
        return raw
    if kind == "binary":
        # Exact quantile threshold so fraction binary_f of pixels are +1
        k_pos = int(round(binary_f * raw.size))
        k_pos = max(0, min(raw.size, k_pos))
        out = np.full(raw.shape, -1.0, dtype=np.float64)
        if k_pos > 0:
            flat_idx = np.argpartition(raw.ravel(), -k_pos)[-k_pos:]
            out.ravel()[flat_idx] = 1.0
        return out
    raise ValueError(f"Unknown field kind: {kind}")


def generate_master_modes(q_high_max: int, seed: int = 0) -> dict:
    """Pre-generate complex Gaussian amplitudes keyed by integer wavevector (ky, kx)
    so the exact same continuous surface can be evaluated at N=128, 256, 512, 1024.
    """
    rng = np.random.default_rng(seed)
    modes = {}
    for ky in range(-q_high_max, q_high_max + 1):
        for kx in range(0, q_high_max + 1):
            if ky * ky + kx * kx <= q_high_max * q_high_max and not (ky == 0 and kx == 0):
                if kx == 0 and ky < 0:
                    continue
                cr = float(rng.standard_normal())
                ci = float(rng.standard_normal())
                modes[(ky, kx)] = (cr, ci)
                if kx == 0:
                    modes[(-ky, 0)] = (cr, -ci)
    return modes


def westergaard_exact(x: np.ndarray, L: float, E_star: float, h0: float, p0: float) -> tuple[np.ndarray, float]:
    """Exact 1D periodic Westergaard contact pressure for z(x) = h0 * cos(2*pi*x/L).

    Returns (p_exact(x), half_contact_width a).
    """
    p_star = np.pi * E_star * h0 / L
    if p0 >= p_star:
        return p0 + p_star * np.cos(2.0 * np.pi * x / L), L / 2.0
    sin2_a = p0 / p_star
    a = (L / np.pi) * np.arcsin(np.sqrt(sin2_a))
    # Wrap x to [-L/2, L/2)
    xw = (x + 0.5 * L) % L - 0.5 * L
    s = np.sin(np.pi * xw / L)
    c = np.cos(np.pi * xw / L)
    inside = np.maximum(sin2_a - s * s, 0.0)
    p_ex = np.where(np.abs(xw) < a, (2.0 * p0 / sin2_a) * c * np.sqrt(inside), 0.0)
    return p_ex, float(a)
