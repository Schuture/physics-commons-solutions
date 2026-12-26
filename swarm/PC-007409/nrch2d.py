"""2D and 1D Brauns-Marchetti nonreciprocal Cahn-Hilliard (NRCH) pseudospectral ETDRK2 solver.

Equations (BM rescaled units: D11=-1, kappa=1, cubic coeff=1):
    d_t phi = laplacian(D11*phi + phi^3 - kappa*laplacian(phi) + D_tilde*psi)
    d_t psi = laplacian(-D_tilde*phi + D22*psi)
Note: for anti-reciprocal coupling D_tilde < 0, D12 = D_tilde, D21 = -D_tilde,
so D12*D21 = -D_tilde^2 < 0 and GMS theta = D12*D21 / D22^2 = -D_tilde^2 / D22^2.
For reciprocal coupling D_tilde > 0, use reciprocal=True (D12 = D21 = D_tilde).
"""
import numpy as np
from scipy.fft import rfft2, irfft2, rfft, irfft, fftfreq, rfftfreq


def _mat2_exp_phi(A11, A12, A21, A22):
    """Exact 2x2 exp(A), phi1(A), phi2(A) for arrays of shape (...).

    Handles defective (exceptional-point) and near-zero matrices without
    loss of precision using Taylor series when |A|_inf < 0.5 and closed-form
    Cayley-Hamilton + exact inverse otherwise.
    """
    shape = A11.shape
    # exp(A) via traceless split A = m I + B, B^2 = delta I
    m = 0.5 * (A11 + A22)
    b11 = 0.5 * (A11 - A22)
    b22 = -b11
    b12 = A12
    b21 = A21
    delta = b11 * b11 + b12 * b21

    c = np.empty(shape, dtype=np.float64)
    s = np.empty(shape, dtype=np.float64)
    pos = delta > 1e-8
    neg = delta < -1e-8
    mid = ~(pos | neg)
    if np.any(pos):
        r = np.sqrt(delta[pos])
        c[pos] = np.cosh(r)
        s[pos] = np.sinh(r) / r
    if np.any(neg):
        r = np.sqrt(-delta[neg])
        c[neg] = np.cos(r)
        s[neg] = np.sin(r) / r
    if np.any(mid):
        d = delta[mid]
        c[mid] = 1.0 + d * (0.5 + d * (1.0 / 24.0 + d / 720.0))
        s[mid] = 1.0 + d * (1.0 / 6.0 + d * (1.0 / 120.0 + d / 5040.0))

    # Clamp overflow only where m + sqrt(max(delta,0)) is huge (shouldn't happen for D11=-1, kappa=1, q^4)
    em = np.exp(np.clip(m, -700.0, 50.0))
    # For very negative m and positive delta, compute exp(m +- r) safely
    big_pos = pos & (m < -50.0)
    if np.any(big_pos):
        r = np.sqrt(delta[big_pos])
        ep = np.exp(np.clip(m[big_pos] + r, -700.0, 50.0))
        en = np.exp(np.clip(m[big_pos] - r, -700.0, 50.0))
        E11_bp = 0.5 * (ep + en) + 0.5 * (ep - en) * b11[big_pos] / r
        E12_bp = 0.5 * (ep - en) * b12[big_pos] / r
        E21_bp = 0.5 * (ep - en) * b21[big_pos] / r
        E22_bp = 0.5 * (ep + en) + 0.5 * (ep - en) * b22[big_pos] / r
    E11 = em * (c + s * b11)
    E12 = em * (s * b12)
    E21 = em * (s * b21)
    E22 = em * (c + s * b22)
    if np.any(big_pos):
        E11[big_pos] = E11_bp
        E12[big_pos] = E12_bp
        E21[big_pos] = E21_bp
        E22[big_pos] = E22_bp

    # phi1, phi2: need only first column (since N = (N1, 0)^T)
    p1_11 = np.empty(shape, dtype=np.float64)
    p1_21 = np.empty(shape, dtype=np.float64)
    p2_11 = np.empty(shape, dtype=np.float64)
    p2_21 = np.empty(shape, dtype=np.float64)

    det = A11 * A22 - A12 * A21
    anorm = np.maximum(np.abs(A11) + np.abs(A12), np.abs(A21) + np.abs(A22))
    # Use Taylor where matrix norm is small OR det is tiny relative to norm^2
    use_taylor = (anorm < 0.5) | (np.abs(det) < 1e-6 * np.maximum(anorm * anorm, 1.0))
    use_inv = ~use_taylor

    if np.any(use_inv):
        a11, a12, a21, a22 = A11[use_inv], A12[use_inv], A21[use_inv], A22[use_inv]
        id_ = 1.0 / det[use_inv]
        i11, i12, i21, i22 = a22 * id_, -a12 * id_, -a21 * id_, a11 * id_
        d11 = E11[use_inv] - 1.0
        d21 = E21[use_inv]
        # phi1 = A^{-1} (E - I), col 1
        q1_11 = i11 * d11 + i12 * d21
        q1_21 = i21 * d11 + i22 * d21
        p1_11[use_inv] = q1_11
        p1_21[use_inv] = q1_21
        # phi2 = A^{-1} (phi1 - I), col 1
        r11 = q1_11 - 1.0
        r21 = q1_21
        p2_11[use_inv] = i11 * r11 + i12 * r21
        p2_21[use_inv] = i21 * r11 + i22 * r21

    if np.any(use_taylor):
        a11, a12, a21, a22 = A11[use_taylor], A12[use_taylor], A21[use_taylor], A22[use_taylor]
        # For large anorm with small det (unlikely except q=0 or singular mode), fall back to 12-substep scaling?
        # Wait: at q where det(A)=0 with q>0, that's a real crossing of zero eigenvalue; compute via expm on 2x2 using scipy?
        # Instead handle small anorm via Taylor, and large anorm with small det via contour/quadrature!
        small = anorm[use_taylor] < 0.5
        t_idx = np.where(use_taylor)
        # Compute Taylor for small
        idx_s = tuple(x[small] for x in t_idx)
        idx_l = tuple(x[~small] for x in t_idx)
        if np.any(small):
            sa11, sa12, sa21, sa22 = a11[small], a12[small], a21[small], a22[small]
            # col 1 of A^k
            v1 = np.ones_like(sa11)
            v2 = np.zeros_like(sa11)
            s1_1 = np.ones_like(sa11)
            s1_2 = np.zeros_like(sa11)
            s2_1 = 0.5 * np.ones_like(sa11)
            s2_2 = np.zeros_like(sa11)
            f1 = 1.0
            f2 = 2.0
            for k in range(1, 15):
                nv1 = sa11 * v1 + sa12 * v2
                nv2 = sa21 * v1 + sa22 * v2
                v1, v2 = nv1, nv2
                f1 *= (k + 1)
                f2 *= (k + 2)
                s1_1 += v1 / f1
                s1_2 += v2 / f1
                s2_1 += v1 / f2
                s2_2 += v2 / f2
            p1_11[idx_s] = s1_1
            p1_21[idx_s] = s1_2
            p2_11[idx_s] = s2_1
            p2_21[idx_s] = s2_2
        if np.any(~small):
            # 16-point Gauss-Legendre quadrature for phi1 = int_0^1 exp(t A) dt, phi2 = int_0^1 (1-t) exp(t A) dt
            nodes, weights = np.polynomial.legendre.leggauss(16)
            ts = 0.5 * (nodes + 1.0)
            ws = 0.5 * weights
            la11, la12, la21, la22 = a11[~small], a12[~small], a21[~small], a22[~small]
            s1_1 = np.zeros_like(la11)
            s1_2 = np.zeros_like(la11)
            s2_1 = np.zeros_like(la11)
            s2_2 = np.zeros_like(la11)
            for t, w in zip(ts, ws):
                m_ = 0.5 * t * (la11 + la22)
                b11_ = 0.5 * t * (la11 - la22)
                b12_ = t * la12
                b21_ = t * la21
                d_ = b11_ * b11_ + b12_ * b21_
                c_ = np.where(d_ >= 0, np.cosh(np.sqrt(np.maximum(d_, 0))), np.cos(np.sqrt(np.maximum(-d_, 0))))
                s_ = np.where(
                    np.abs(d_) < 1e-8,
                    1.0 + d_ / 6.0,
                    np.where(d_ >= 0, np.sinh(np.sqrt(np.maximum(d_, 0))) / np.sqrt(np.maximum(d_, 1e-30)),
                             np.sin(np.sqrt(np.maximum(-d_, 0))) / np.sqrt(np.maximum(-d_, 1e-30)))
                )
                em_ = np.exp(np.clip(m_, -700.0, 50.0))
                e11_ = em_ * (c_ + s_ * b11_)
                e21_ = em_ * (s_ * b21_)
                s1_1 += w * e11_
                s1_2 += w * e21_
                s2_1 += w * (1.0 - t) * e11_
                s2_2 += w * (1.0 - t) * e21_
            p1_11[idx_l] = s1_1
            p1_21[idx_l] = s1_2
            p2_11[idx_l] = s2_1
            p2_21[idx_l] = s2_2

    return E11, E12, E21, E22, p1_11, p1_21, p2_11, p2_21


def linear_dispersion(q, D22, D_tilde, D11=-1.0, kappa=1.0, reciprocal=False):
    """Exact linear eigenvalues of BM NRCH around homogeneous phi0=0 (or phi0!=0 via D11_eff=D11+3*phi0^2)."""
    D12 = D_tilde
    D21 = D_tilde if reciprocal else -D_tilde
    q2 = q * q
    a11 = -q2 * (D11 + kappa * q2)
    a12 = -q2 * D12
    a21 = -q2 * D21
    a22 = -q2 * D22
    tr = a11 + a22
    disc = (a11 - a22) ** 2 + 4.0 * a12 * a21
    sq = np.sqrt(np.asarray(disc, dtype=np.complex128))
    return 0.5 * (tr + sq), 0.5 * (tr - sq)


class NRCH2D:
    def __init__(self, Nx, Ny, Lx, Ly, D22, D_tilde, dt, D11=-1.0, kappa=1.0,
                 reciprocal=False, dealias="2/3", stab=2.0, workers=1):
        self.Nx, self.Ny = Nx, Ny
        self.Lx, self.Ly = Lx, Ly
        self.dx, self.dy = Lx / Nx, Ly / Ny
        self.D11, self.kappa = D11, kappa
        self.D22, self.D_tilde = D22, D_tilde
        self.D12 = D_tilde
        self.D21 = D_tilde if reciprocal else -D_tilde
        self.dt = dt
        self.stab = stab
        self.workers = workers

        kx = 2.0 * np.pi * fftfreq(Nx, d=self.dx)
        ky = 2.0 * np.pi * rfftfreq(Ny, d=self.dy)
        KX, KY = np.meshgrid(kx, ky, indexing="ij")
        self.q2 = KX * KX + KY * KY
        self.KX, self.KY = KX, KY

        if dealias == "2/3":
            cutx = (Nx // 3) * (2.0 * np.pi / Lx)
            cuty = (Ny // 3) * (2.0 * np.pi / Ly)
            self.mask = (np.abs(KX) <= cutx) & (np.abs(KY) <= cuty)
        elif dealias == "1/2":
            cutx = (Nx // 4) * (2.0 * np.pi / Lx)
            cuty = (Ny // 4) * (2.0 * np.pi / Ly)
            self.mask = (np.abs(KX) <= cutx) & (np.abs(KY) <= cuty)
        elif dealias == "none":
            self.mask = np.ones_like(self.q2, dtype=bool)
        else:
            raise ValueError(f"Unknown dealias: {dealias}")

        self.set_dt(dt)

    def set_dt(self, dt):
        self.dt = dt
        q2 = self.q2
        A11 = -dt * q2 * (self.D11 + self.stab + self.kappa * q2)
        A12 = -dt * q2 * self.D12
        A21 = -dt * q2 * self.D21
        A22 = -dt * q2 * self.D22
        E11, E12, E21, E22, p1_11, p1_21, p2_11, p2_21 = _mat2_exp_phi(A11, A12, A21, A22)
        self.E11, self.E12, self.E21, self.E22 = E11, E12, E21, E22
        # Pre-multiply nonlinear operator factor -dt * q2 * mask into phi1, phi2
        fac = -dt * q2 * self.mask
        self.N1_1 = fac * p1_11
        self.N1_2 = fac * p1_21
        self.N2_1 = fac * p2_11
        self.N2_2 = fac * p2_21

    def step_hat(self, phi_h, psi_h):
        phi = irfft2(phi_h, s=(self.Nx, self.Ny), workers=self.workers)
        n1_h = rfft2(phi * phi * phi - self.stab * phi, workers=self.workers)

        phi_s = self.E11 * phi_h + self.E12 * psi_h + self.N1_1 * n1_h
        psi_s = self.E21 * phi_h + self.E22 * psi_h + self.N1_2 * n1_h

        phi_sr = irfft2(phi_s, s=(self.Nx, self.Ny), workers=self.workers)
        n2_h = rfft2(phi_sr * phi_sr * phi_sr - self.stab * phi_sr, workers=self.workers)
        dn_h = n2_h - n1_h

        phi_new = phi_s + self.N2_1 * dn_h
        psi_new = psi_s + self.N2_2 * dn_h
        return phi_new, psi_new

    def run(self, phi0, psi0, nsteps, callback=None, callback_every=0):
        phi_h = rfft2(phi0, workers=self.workers)
        psi_h = rfft2(psi0, workers=self.workers)
        for step in range(1, nsteps + 1):
            phi_h, psi_h = self.step_hat(phi_h, psi_h)
            if callback is not None and callback_every > 0 and (step % callback_every == 0):
                callback(step, step * self.dt,
                         irfft2(phi_h, s=(self.Nx, self.Ny), workers=self.workers),
                         irfft2(psi_h, s=(self.Nx, self.Ny), workers=self.workers))
        phi = irfft2(phi_h, s=(self.Nx, self.Ny), workers=self.workers)
        psi = irfft2(psi_h, s=(self.Nx, self.Ny), workers=self.workers)
        return phi, psi


class NRCH2D_IMEX:
    """Independent 2nd-order semi-implicit (CN for stiff linear + AB2/RK2 for rest) check solver."""
    def __init__(self, Nx, Ny, Lx, Ly, D22, D_tilde, dt, D11=-1.0, kappa=1.0, reciprocal=False):
        self.Nx, self.Ny = Nx, Ny
        self.Lx, self.Ly = Lx, Ly
        self.dx, self.dy = Lx / Nx, Ly / Ny
        self.D11, self.kappa, self.D22 = D11, kappa, D22
        self.D12 = D_tilde
        self.D21 = D_tilde if reciprocal else -D_tilde
        self.dt = dt
        kx = 2.0 * np.pi * fftfreq(Nx, d=self.dx)
        ky = 2.0 * np.pi * rfftfreq(Ny, d=self.dy)
        KX, KY = np.meshgrid(kx, ky, indexing="ij")
        self.q2 = KX * KX + KY * KY
        cutx = (Nx // 3) * (2.0 * np.pi / Lx)
        cuty = (Ny // 3) * (2.0 * np.pi / Ly)
        self.mask = (np.abs(KX) <= cutx) & (np.abs(KY) <= cuty)
        # Treat full linear 2x2 matrix implicitly via Crank-Nicolson (I - dt/2 L)^{-1} (I + dt/2 L)
        h2 = 0.5 * dt
        L11 = -self.q2 * (D11 + kappa * self.q2)
        L12 = -self.q2 * self.D12
        L21 = -self.q2 * self.D21
        L22 = -self.q2 * D22
        m11 = 1.0 - h2 * L11
        m12 = -h2 * L12
        m21 = -h2 * L21
        m22 = 1.0 - h2 * L22
        idet = 1.0 / (m11 * m22 - m12 * m21)
        self.im11, self.im12, self.im21, self.im22 = m22 * idet, -m12 * idet, -m21 * idet, m11 * idet
        self.p11, self.p12, self.p21, self.p22 = 1.0 + h2 * L11, h2 * L12, h2 * L21, 1.0 + h2 * L22
        self.nfac = -dt * self.q2 * self.mask

    def run(self, phi0, psi0, nsteps):
        phi_h = rfft2(phi0)
        psi_h = rfft2(psi0)
        prev_nh = None
        for step in range(nsteps):
            phi = irfft2(phi_h, s=(self.Nx, self.Ny))
            nh = rfft2(phi * phi * phi)
            if prev_nh is None:
                n_eff = nh
            else:
                n_eff = 1.5 * nh - 0.5 * prev_nh
            rhs1 = self.p11 * phi_h + self.p12 * psi_h + self.nfac * n_eff
            rhs2 = self.p21 * phi_h + self.p22 * psi_h
            phi_h = self.im11 * rhs1 + self.im12 * rhs2
            psi_h = self.im21 * rhs1 + self.im22 * rhs2
            prev_nh = nh
        return irfft2(phi_h, s=(self.Nx, self.Ny)), irfft2(psi_h, s=(self.Nx, self.Ny))


def gms_wave_speed(D22, D_tilde, lam):
    """Exact GMS (arXiv:2509.21706) Eq. (3.7)-(3.8a) sharp-interface traveling wave speed."""
    theta = -(D_tilde ** 2) / (D22 ** 2)
    if theta >= -1.0:
        return 0.0
    # Solve xi + theta * tanh(xi) = 0 for xi > 0
    lo, hi = 1e-12, abs(theta) + 1.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if mid + theta * np.tanh(mid) < 0:
            lo = mid
        else:
            hi = mid
    xi = 0.5 * (lo + hi)
    return 4.0 * D22 * xi / lam


def bm_wave_speed(D22, D_tilde, lam):
    """BM (arXiv:2306.08868) Eq. (12) / GMS Eq. (3.8b) local-dispersion wave speed."""
    if abs(D_tilde) <= D22:
        return 0.0
    return (2.0 * np.pi * abs(D_tilde) / lam) * np.sqrt(1.0 - (D22 / D_tilde) ** 2)


def measure_tw_speed_x(phi, phi_prev, dt, Lx):
    """BM Eq. (19) velocity estimator along x (averaged over y)."""
    dphi_dt = (phi - phi_prev) / dt
    phi_mid = 0.5 * (phi + phi_prev)
    Nx = phi.shape[0]
    kx = 2.0 * np.pi * fftfreq(Nx, d=Lx / Nx)[:, None]
    dphi_dx = np.fft.ifft(1j * kx * np.fft.fft(phi_mid, axis=0), axis=0).real
    num = np.sum(dphi_dx * dphi_dt)
    den = np.sum(dphi_dx * dphi_dx)
    return -num / den if den > 1e-16 else 0.0
