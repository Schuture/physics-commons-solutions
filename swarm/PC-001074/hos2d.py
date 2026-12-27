"""West et al. (1987) Higher-Order Spectral (HOS) solver for 1D/2D deep-water gravity waves.

Solves the Zakharov-Craig-Sulem free-surface Euler equations in nondimensional units (g=1)
with consistent perturbation order M >= 1, exact FFT dealiasing via zero-padding,
Integrating-Factor RK4 (IF-RK4) in canonical normal variables a_k, and optional
Dommermuth (2000) temporal relaxation r(t) = 1 - exp(-(t/Ta)^n).
"""
from __future__ import annotations
import math
import numpy as np
from scipy.fft import rfft2, irfft2


def _fast_smooth_size(n: int) -> int:
    """Smallest integer >= n of the form 2^a * 3^b * 5^c (even)."""
    best = 1 << int(math.ceil(math.log2(max(2, n))))
    p2 = 2
    while p2 < best * 2:
        p3 = 1
        while p2 * p3 < best * 2:
            p5 = 1
            while p2 * p3 * p5 < n:
                p5 *= 5
            cand = p2 * p3 * p5
            if cand >= n and cand < best:
                best = cand
            p3 *= 3
        p2 *= 2
    return best


class HOS2D:
    """Exact West et al. (1987) deep-water HOS solver on periodic (Lx, Ly) domain."""

    def __init__(
        self,
        Lx: float,
        Ly: float,
        Nx: int,
        Ny: int,
        M: int = 3,
        k_pad_factor: float | None = None,
        k_filter_cut: float | None = None,
        filter_order: int = 8,
        g: float = 1.0,
        workers: int = 1,
    ):
        assert M >= 1
        self.Lx = float(Lx)
        self.Ly = float(Ly)
        self.Nx = int(Nx)
        self.Ny = int(Ny)
        self.M = int(M)
        self.g = float(g)
        self.workers = int(workers)
        self.is_1d = (self.Ny == 1)

        # Base grid wavenumbers (active modes)
        self.kx = np.fft.rfftfreq(self.Nx, d=self.Lx / self.Nx) * 2.0 * np.pi
        self.ky = np.fft.fftfreq(self.Ny, d=self.Ly / self.Ny) * 2.0 * np.pi if not self.is_1d else np.array([0.0])
        self.KX, self.KY = np.meshgrid(self.kx, self.ky)
        self.K = np.sqrt(self.KX ** 2 + self.KY ** 2)
        self.omega = np.sqrt(self.g * self.K)

        # Exact dealiasing padded grid: for products of total degree M+1 (order M RHS has
        # nonlinear terms up to degree M, and Hamiltonian has degree M+1), need N_p >= ((M+1)/2)*N
        # Wait: exact dealiasing of degree-M product when active modes span [-Nx/2, Nx/2]
        # requires N_p >= (M+1)*(Nx/2) + 1.
        if M == 1:
            self.Nx_p = self.Nx
            self.Ny_p = self.Ny
        else:
            pf = 0.5 * (M + 1) if k_pad_factor is None else float(k_pad_factor)
            # Active modes satisfy |ix| <= (Nx-1)//2 (Nyquist is zeroed in base_mask),
            # so exact dealiasing of degree-M products requires N_p >= (M+1)*k_max_idx + 1.
            kx_idx_max = (self.Nx - 1) // 2
            ky_idx_max = (self.Ny - 1) // 2 if not self.is_1d else 0
            self.Nx_p = _fast_smooth_size(int(math.ceil(2.0 * pf * kx_idx_max)) + 1)
            self.Ny_p = 1 if self.is_1d else _fast_smooth_size(int(math.ceil(2.0 * pf * ky_idx_max)) + 1)

        # Padded grid wavenumbers
        self.kx_p = np.fft.rfftfreq(self.Nx_p, d=self.Lx / self.Nx_p) * 2.0 * np.pi
        self.ky_p = np.fft.fftfreq(self.Ny_p, d=self.Ly / self.Ny_p) * 2.0 * np.pi if not self.is_1d else np.array([0.0])
        self.KX_p, self.KY_p = np.meshgrid(self.kx_p, self.ky_p)
        self.K_p = np.sqrt(self.KX_p ** 2 + self.KY_p ** 2)

        # Precompute K_p^j powers (for j = 0..M) for fast vertical derivative evaluation
        self.Kp_pow = [np.ones_like(self.K_p)]
        for j in range(1, self.M + 1):
            self.Kp_pow.append(self.Kp_pow[-1] * self.K_p)
        self.inv_fact = [1.0 / math.factorial(j) for j in range(self.M + 1)]

        # Active-mode spectral mask on base grid (also zero Nyquist planes for exact real symmetry)
        self.base_mask = np.ones((self.Ny, self.Nx // 2 + 1), dtype=bool)
        if self.Nx % 2 == 0:
            self.base_mask[:, -1] = False
        if not self.is_1d and self.Ny % 2 == 0:
            self.base_mask[self.Ny // 2, :] = False
        self.base_mask[0, 0] = False  # zero mean mode

        # Optional smooth hyper-low-pass spectral filter on base grid (e.g., to suppress unresolved ripples)
        if k_filter_cut is not None:
            self.filt = np.exp(-((self.K / float(k_filter_cut)) ** (2 * filter_order)))
            self.filt[~self.base_mask] = 0.0
        else:
            self.filt = None

        # Precompute positive/negative ky slice indices for exact zero-padding & unpadding
        self.hx = self.Nx // 2 + 1
        self.hy_pos = (self.Ny + 1) // 2
        self.hy_neg = self.Ny - self.hy_pos
        self.scale_fwd = (self.Nx_p * self.Ny_p) / float(self.Nx * self.Ny)
        self.scale_inv = 1.0 / self.scale_fwd

        # Cache linear propagator coefficients keyed by dt
        self._lin_cache: dict[float, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        # Precompute full-grid masked factors for vectorized lin_prop
        self._fac_ep = np.zeros_like(self.omega)
        self._fac_pe = np.zeros_like(self.omega)
        nz_b = self.base_mask
        self._fac_ep[nz_b] = self.K[nz_b] / self.omega[nz_b]
        self._fac_pe[nz_b] = self.g / self.omega[nz_b]
        # Precompute i*KX_p and i*KY_p
        self._iKX_p = 1j * self.KX_p
        self._iKY_p = 1j * self.KY_p

        # Normal-variable conversion weights (for K > 0)
        self.c_eta = np.zeros_like(self.omega)
        self.c_phi = np.zeros_like(self.omega)
        nz = self.K > 0
        self.c_eta[nz] = np.sqrt(self.g / (2.0 * self.omega[nz]))
        self.c_phi[nz] = np.sqrt(self.omega[nz] / (2.0 * self.g))

    def _fft(self, f: np.ndarray) -> np.ndarray:
        return rfft2(f, workers=self.workers)

    def _ifft(self, fh: np.ndarray) -> np.ndarray:
        return irfft2(fh, s=(self.Ny_p, self.Nx_p), workers=self.workers)

    def _pad_to_p(self, fh_base: np.ndarray) -> np.ndarray:
        """Zero-pad base rfft2 spectrum to padded rfft2 grid (preserving physical amplitude)."""
        if self.Nx_p == self.Nx and self.Ny_p == self.Ny:
            return fh_base
        out = np.zeros((self.Ny_p, self.Nx_p // 2 + 1), dtype=np.complex128)
        if self.is_1d:
            out[0, :self.hx] = fh_base[0, :self.hx] * self.scale_fwd
        else:
            out[:self.hy_pos, :self.hx] = fh_base[:self.hy_pos, :self.hx] * self.scale_fwd
            if self.hy_neg > 0:
                out[self.Ny_p - self.hy_neg:, :self.hx] = fh_base[self.hy_pos:, :self.hx] * self.scale_fwd
        return out

    def _restrict_to_base(self, fh_p: np.ndarray) -> np.ndarray:
        """Truncate padded rfft2 spectrum back to base grid (exact projection)."""
        if self.Nx_p == self.Nx and self.Ny_p == self.Ny:
            out = fh_p.copy()
        else:
            out = np.zeros((self.Ny, self.hx), dtype=np.complex128)
            if self.is_1d:
                out[0, :self.hx] = fh_p[0, :self.hx] * self.scale_inv
            else:
                out[:self.hy_pos, :self.hx] = fh_p[:self.hy_pos, :self.hx] * self.scale_inv
                if self.hy_neg > 0:
                    out[self.hy_pos:, :self.hx] = fh_p[self.Ny_p - self.hy_neg:, :self.hx] * self.scale_inv
        out[~self.base_mask] = 0.0
        return out

    def eta_phi_to_a(self, eta_h: np.ndarray, phi_h: np.ndarray) -> np.ndarray:
        a = self.c_eta * eta_h + 1j * self.c_phi * phi_h
        a[~self.base_mask] = 0.0
        return a

    def a_to_eta_phi(self, a: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        eta_h = np.zeros_like(a)
        phi_h = np.zeros_like(a)
        nz = self.base_mask
        eta_h[nz] = a[nz].real / self.c_eta[nz]
        phi_h[nz] = a[nz].imag / self.c_phi[nz]
        # Wait! rfft2 of real field is NOT real in Fourier space!
        # Must use a_k and a_{-k}^*! Let's do this cleanly via (eta_h, phi_h) directly!
        raise NotImplementedError("Use state=(eta_h, phi_h) in rfft2 representation directly!")

    def _compute_W_components(
        self, eta_p: np.ndarray, phi_hp: np.ndarray, defer_top_linear: bool = False
    ) -> tuple[list[np.ndarray], np.ndarray | None]:
        """Compute W^{(1)}, ..., W^{(M)} on padded physical grid (West et al. 1987).

        Caches vertical derivatives d_z^j Phi^{(r)}|_{z=0} so no irfft2 is repeated.
        If defer_top_linear=True, the j=0 term of W^{(M)} (i.e. |k| Phi^{(M)}) is returned
        in Fourier space rather than inverse-transformed, saving an additional irfft2 when
        W^{(M)} is only added linearly to N_eta (true for all M >= 2).
        """
        M = self.M
        phi_m_h = [phi_hp]  # index r-1 holds \hat{Phi}^{(r)}(k, z=0)
        eta_pow = [np.ones_like(eta_p)]
        for j in range(1, M):
            eta_pow.append(eta_pow[-1] * eta_p * (1.0 / j))

        # Cache of physical-space vertical derivatives dz_cache[(r, j)] = ifft(K_p^j * phi_m_h[r-1])
        dz_cache: dict[tuple[int, int], np.ndarray] = {}

        def get_dz(r: int, j: int) -> np.ndarray:
            key = (r, j)
            arr = dz_cache.get(key)
            if arr is None:
                arr = self._ifft(self.Kp_pow[j] * phi_m_h[r - 1])
                dz_cache[key] = arr
            return arr

        # Recursively find Phi^{(m)}(x, y, 0) for m = 2..M
        for m in range(2, M + 1):
            acc = np.zeros_like(eta_p)
            for j in range(1, m):
                r = m - j
                acc -= eta_pow[j] * get_dz(r, j)
            phi_m_h.append(self._fft(acc))

        # Compute W^{(m)} = sum_{j=0}^{m-1} (eta^j / j!) * d_z^{j+1} Phi^{(m-j)}|_{z=0}
        W_list = []
        top_linear_h = None
        for m in range(1, M + 1):
            if defer_top_linear and m == M:
                top_linear_h = self.Kp_pow[1] * phi_m_h[M - 1]
                wm = np.zeros_like(eta_p)
                for j in range(1, m):
                    r = m - j
                    wm += eta_pow[j] * get_dz(r, j + 1)
                W_list.append(wm)
            else:
                wm = get_dz(m, 1).copy()
                for j in range(1, m):
                    r = m - j
                    wm += eta_pow[j] * get_dz(r, j + 1)
                W_list.append(wm)
        return W_list, top_linear_h

    def nonlinear_rhs(
        self, eta_h: np.ndarray, phi_h: np.ndarray, relax: float = 1.0
    ) -> tuple[np.ndarray, np.ndarray]:
        """Return the nonlinear parts (N_eta_h, N_phi_h) on base rfft2 grid.

        Total equations:
          d(eta)/dt = |D| phi_s + N_eta
          d(phi_s)/dt = -g eta + N_phi
        where N_eta, N_phi are O(eps^2 .. eps^M) consistent with West et al. (1987).
        """
        if self.M == 1 or relax == 0.0:
            z = np.zeros_like(eta_h)
            return z, z

        eta_hp = self._pad_to_p(eta_h)
        phi_hp = self._pad_to_p(phi_h)
        eta_p = self._ifft(eta_hp)
        eta_x = self._ifft(self._iKX_p * eta_hp)
        phi_x = self._ifft(self._iKX_p * phi_hp)
        if not self.is_1d:
            eta_y = self._ifft(self._iKY_p * eta_hp)
            phi_y = self._ifft(self._iKY_p * phi_hp)
            grad_eta2 = eta_x * eta_x + eta_y * eta_y
            grad_phi2 = phi_x * phi_x + phi_y * phi_y
            grad_eta_dot_phi = eta_x * phi_x + eta_y * phi_y
        else:
            grad_eta2 = eta_x * eta_x
            grad_phi2 = phi_x * phi_x
            grad_eta_dot_phi = eta_x * phi_x

        W, top_lin_h = self._compute_W_components(eta_p, phi_hp, defer_top_linear=True)

        # Kinematic nonlinear RHS (degrees 2..M):
        # sum_{m=2}^M W^{(m)} - grad(eta).grad(phi_s) + |grad(eta)|^2 * sum_{m=1}^{M-2} W^{(m)}
        N_eta = -grad_eta_dot_phi
        for m in range(2, self.M + 1):
            N_eta = N_eta + W[m - 1]
        if self.M >= 3:
            w_sub = W[0].copy()
            for m in range(2, self.M - 1):
                w_sub += W[m - 1]
            N_eta = N_eta + grad_eta2 * w_sub

        # Dynamic nonlinear RHS (degrees 2..M):
        # -0.5 |grad(phi_s)|^2 + 0.5 * sum_{m=1}^{M-1} sum_{j=1}^{M-m} W^{(m)} W^{(j)}
        #   + 0.5 * |grad(eta)|^2 * sum_{m=1}^{M-3} sum_{j=1}^{M-2-m} W^{(m)} W^{(j)}
        # Note: W^{(M)} never appears in N_phi (indices run up to M-1), so deferring its linear
        # term top_lin_h to Fourier space is exact for every M >= 2!
        N_phi = -0.5 * grad_phi2
        w2_acc = np.zeros_like(eta_p)
        for m in range(1, self.M):
            for j in range(1, self.M - m + 1):
                w2_acc += W[m - 1] * W[j - 1]
        N_phi = N_phi + 0.5 * w2_acc
        if self.M >= 4:
            w2_sub = np.zeros_like(eta_p)
            for m in range(1, self.M - 2):
                for j in range(1, self.M - 2 - m + 1):
                    w2_sub += W[m - 1] * W[j - 1]
            N_phi = N_phi + 0.5 * grad_eta2 * w2_sub

        N_eta_hp = self._fft(N_eta)
        if top_lin_h is not None:
            N_eta_hp = N_eta_hp + top_lin_h
        N_eta_h = self._restrict_to_base(N_eta_hp)
        N_phi_h = self._restrict_to_base(self._fft(N_phi))
        if relax != 1.0:
            N_eta_h *= relax
            N_phi_h *= relax
        return N_eta_h, N_phi_h

    def lin_prop(self, eta_h: np.ndarray, phi_h: np.ndarray, dt: float) -> tuple[np.ndarray, np.ndarray]:
        """Exact linear propagation exp(L * dt) on (eta_h, phi_h) for deep water."""
        dt_f = float(dt)
        cached = self._lin_cache.get(dt_f)
        if cached is None:
            wt = self.omega * dt_f
            c = np.cos(wt)
            s = np.sin(wt)
            c[~self.base_mask] = 0.0
            s[~self.base_mask] = 0.0
            cached = (c, self._fac_ep * s, self._fac_pe * s)
            self._lin_cache[dt_f] = cached
        c, ep_s, pe_s = cached
        e_out = c * eta_h + ep_s * phi_h
        p_out = -pe_s * eta_h + c * phi_h
        return e_out, p_out

    def step_ifrk4(
        self,
        eta_h: np.ndarray,
        phi_h: np.ndarray,
        t: float,
        dt: float,
        Ta: float = 0.0,
        n_relax: int = 4,
    ) -> tuple[np.ndarray, np.ndarray]:
        """One Integrating-Factor RK4 (Lawson RK4) step with exact linear dispersion."""
        def r_fac(tt: float) -> float:
            if Ta <= 0.0:
                return 1.0
            u = tt / Ta
            if u > 3.5:
                return 1.0
            return 1.0 - math.exp(-(u ** n_relax))

        h = dt
        # Stage 1
        k1e, k1p = self.nonlinear_rhs(eta_h, phi_h, r_fac(t))
        # Stage 2
        e2, p2 = self.lin_prop(eta_h + 0.5 * h * k1e, phi_h + 0.5 * h * k1p, 0.5 * h)
        k2e, k2p = self.nonlinear_rhs(e2, p2, r_fac(t + 0.5 * h))
        # Stage 3
        e_half, p_half = self.lin_prop(eta_h, phi_h, 0.5 * h)
        e3 = e_half + 0.5 * h * k2e
        p3 = p_half + 0.5 * h * k2p
        k3e, k3p = self.nonlinear_rhs(e3, p3, r_fac(t + 0.5 * h))
        # Stage 4
        e4, p4 = self.lin_prop(e_half + h * k3e, p_half + h * k3p, 0.5 * h)
        k4e, k4p = self.nonlinear_rhs(e4, p4, r_fac(t + h))
        # Combine: e(t+h) = E(h) u + (h/6)[ E(h) k1 + 2 E(h/2)(k2 + k3) + k4 ]
        eh_e, eh_p = self.lin_prop(eta_h + (h / 6.0) * k1e, phi_h + (h / 6.0) * k1p, h)
        em_e, em_p = self.lin_prop((h / 3.0) * (k2e + k3e), (h / 3.0) * (k2p + k3p), 0.5 * h)
        e_new = eh_e + em_e + (h / 6.0) * k4e
        p_new = eh_p + em_p + (h / 6.0) * k4p
        if self.filt is not None:
            e_new *= self.filt
            p_new *= self.filt
        e_new[~self.base_mask] = 0.0
        p_new[~self.base_mask] = 0.0
        return e_new, p_new

    def energy_momentum(self, eta_h: np.ndarray, phi_h: np.ndarray) -> tuple[float, float, float]:
        """Compute HOS-order-M Hamiltonian energy H_M and horizontal momentum (Px, Py) per unit area."""
        dx_dy = 1.0 / (self.Nx_p * self.Ny_p)
        eta_hp = self._pad_to_p(eta_h)
        phi_hp = self._pad_to_p(phi_h)
        eta_p = self._ifft(eta_hp)
        phi_p = self._ifft(phi_hp)
        if self.M == 1:
            W1 = self._ifft(self.K_p * phi_hp)
            H = 0.5 * float(np.sum(self.g * eta_p * eta_p + phi_p * W1)) * dx_dy
        else:
            W, _ = self._compute_W_components(eta_p, phi_hp, defer_top_linear=False)
            eta_x = self._ifft(1j * self.KX_p * eta_hp)
            phi_x = self._ifft(1j * self.KX_p * phi_hp)
            if not self.is_1d:
                eta_y = self._ifft(1j * self.KY_p * eta_hp)
                phi_y = self._ifft(1j * self.KY_p * phi_hp)
                grad_eta2 = eta_x * eta_x + eta_y * eta_y
                grad_eta_dot_phi = eta_x * phi_x + eta_y * phi_y
            else:
                grad_eta2 = eta_x * eta_x
                grad_eta_dot_phi = eta_x * phi_x
            # G_0 + ... + G_{M-1} phi_s = sum_{m=1}^M W^{(m)} - grad eta.grad phi + |grad eta|^2 sum_{m=1}^{M-2} W^{(m)}
            G_phi = W[0].copy()
            for m in range(2, self.M + 1):
                G_phi += W[m - 1]
            G_phi -= grad_eta_dot_phi
            if self.M >= 3:
                ws = W[0].copy()
                for m in range(2, self.M - 1):
                    ws += W[m - 1]
                G_phi += grad_eta2 * ws
            # Note: West et al. order-M kinetic energy uses exact order-(M+1) expansion in (eta, phi_s)
            H = 0.5 * float(np.sum(self.g * eta_p * eta_p + phi_p * G_phi)) * dx_dy

        # Momentum P = int eta * grad(phi_s) dx dy / (Lx Ly)
        eta_x_b = irfft2(1j * self.KX * eta_h, s=(self.Ny, self.Nx), workers=self.workers)
        phi_b = irfft2(phi_h, s=(self.Ny, self.Nx), workers=self.workers)
        Px = -float(np.mean(phi_b * eta_x_b))  # = +mean(eta * phi_x)
        if not self.is_1d:
            eta_y_b = irfft2(1j * self.KY * eta_h, s=(self.Ny, self.Nx), workers=self.workers)
            Py = -float(np.mean(phi_b * eta_y_b))
        else:
            Py = 0.0
        return H, Px, Py

    def to_physical(self, field_h: np.ndarray) -> np.ndarray:
        """Inverse rfft2 to base physical grid (Ny, Nx)."""
        return irfft2(field_h, s=(self.Ny, self.Nx), workers=self.workers)

    def from_physical(self, field: np.ndarray) -> np.ndarray:
        """Forward rfft2 from base physical grid (Ny, Nx)."""
        out = rfft2(field, workers=self.workers)
        out[~self.base_mask] = 0.0
        return out


def init_random_linear_state(
    hos: HOS2D, S_full: np.ndarray, rng: np.random.Generator, rayleigh_amp: bool = True
) -> tuple[np.ndarray, np.ndarray]:
    """Initialize linear free-wave (eta_h, phi_h) on base rfft2 grid from full-plane S_full(ky, kx).

    For each wavevector k with variance S_full[iy, ix]:
      eta(x, y, 0) = sum_k c_k cos(k.x + ph_k),  c_k = sqrt(2 * S_full) (deterministic)
        or Rayleigh amplitude sqrt(2 * S_full * E), E ~ Exp(1) (true Gaussian random field!).
      phi_s(x, y, 0) = sum_k (g/omega_k) c_k sin(k.x + ph_k).
    Wait: since wavevector k and -k are distinct propagation directions (+x vs -x),
    BOTH must be included independently when constructing rfft2!
    """
    Ny, Nx = hos.Ny, hos.Nx
    hx = hos.hx
    eta_h = np.zeros((Ny, hx), dtype=np.complex128)
    phi_h = np.zeros((Ny, hx), dtype=np.complex128)

    # Loop over active non-zero modes in full FFT ordering (ky, kx)
    iys, ixs = np.nonzero(S_full > 0.0)
    if len(iys) == 0:
        return eta_h, phi_h
    S_nz = S_full[iys, ixs]
    if rayleigh_amp:
        # True Gaussian field: a_k = sqrt(2 * S_nz * Exp(1)) * exp(i * U(0, 2pi))
        amp = np.sqrt(2.0 * S_nz * rng.exponential(1.0, size=len(S_nz)))
    else:
        # Random-phase model: deterministic amplitude sqrt(2 * S_nz)
        amp = np.sqrt(2.0 * S_nz)
    phases = rng.uniform(0.0, 2.0 * np.pi, size=len(S_nz))
    # Complex wave amplitude for eta(x) = Re sum_j amp_j exp(i (k_j.x + ph_j))
    # = sum_j (amp_j/2) e^{i ph_j} e^{i k_j.x} + c.c.
    # For phi_s(x) (forward propagating along +k_j, phase theta = k_j.x - w t + ph_j):
    # eta_t = -i w (amp_j/2) e^{i ph_j} e^{i k_j.x} + c.c. = |k_j| phi_s => phi_j_coef = -i (g/w_j) (amp_j/2) e^{i ph_j}
    # Check: eta = a cos(kx - wt) -> phi_s = (g/w) a sin(kx - wt) = Re[-i (g/w) a e^{i(kx-wt)}] -> YES!
    kx_full = np.fft.fftfreq(Nx, d=hos.Lx / Nx) * 2.0 * np.pi
    ky_full = np.fft.fftfreq(Ny, d=hos.Ly / Ny) * 2.0 * np.pi if not hos.is_1d else np.array([0.0])
    scale = float(Nx * Ny)
    c_e = 0.5 * amp * np.exp(1j * phases) * scale

    for j in range(len(iys)):
        iy, ix = int(iys[j]), int(ixs[j])
        km = math.hypot(kx_full[ix], ky_full[iy])
        if km == 0.0:
            continue
        w = math.sqrt(hos.g * km)
        ce = c_e[j]
        cp = -1j * (hos.g / w) * ce
        # Add mode +k if in rfft2 half-plane
        if ix < hx:
            eta_h[iy, ix] += ce
            phi_h[iy, ix] += cp
        # Add conjugate at -k if in rfft2 half-plane (note: for ix == 0, both +k and -k are in rfft2!)
        iy_m = (-iy) % Ny
        ix_m = (-ix) % Nx
        if ix_m < hx:
            eta_h[iy_m, ix_m] += np.conj(ce)
            phi_h[iy_m, ix_m] += np.conj(cp)

    eta_h[~hos.base_mask] = 0.0
    phi_h[~hos.base_mask] = 0.0
    return eta_h, phi_h


def init_modes_list(
    hos: HOS2D, S_full: np.ndarray, rng: np.random.Generator, rayleigh_amp: bool = True
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return active-mode list (kx, ky, complex_A_eta) matching init_random_linear_state identically!

    eta^{(1)}(x, y, t) = sum_j Re[ A_j exp(i (kx_j x + ky_j y - omega_j t)) ].
    """
    Ny, Nx = hos.Ny, hos.Nx
    iys, ixs = np.nonzero(S_full > 0.0)
    kx_full = np.fft.fftfreq(Nx, d=hos.Lx / Nx) * 2.0 * np.pi
    ky_full = np.fft.fftfreq(Ny, d=hos.Ly / Ny) * 2.0 * np.pi if not hos.is_1d else np.array([0.0])
    # Filter to match hos.base_mask (drop Nyquist planes!)
    keep = []
    for j in range(len(iys)):
        iy, ix = int(iys[j]), int(ixs[j])
        if Nx % 2 == 0 and ix == Nx // 2:
            continue
        if (not hos.is_1d) and Ny % 2 == 0 and iy == Ny // 2:
            continue
        if ix == 0 and iy == 0:
            continue
        keep.append(j)
    keep = np.array(keep, dtype=np.int64)
    iys = iys[keep]
    ixs = ixs[keep]
    S_nz = S_full[iys, ixs]
    if rayleigh_amp:
        amp = np.sqrt(2.0 * S_nz * rng.exponential(1.0, size=len(S_nz)))
    else:
        amp = np.sqrt(2.0 * S_nz)
    phases = rng.uniform(0.0, 2.0 * np.pi, size=len(S_nz))
    A = amp * np.exp(1j * phases)
    kx_m = kx_full[ixs]
    ky_m = ky_full[iys]
    return ixs, iys, kx_m, ky_m, A


def modes_to_eta_phi_h(
    hos: HOS2D, ixs: np.ndarray, iys: np.ndarray, kx_m: np.ndarray, ky_m: np.ndarray, A: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Convert exact mode list (ixs, iys, A) into (eta_h, phi_h) on hos base rfft2 grid."""
    Ny, Nx, hx = hos.Ny, hos.Nx, hos.hx
    eta_h = np.zeros((Ny, hx), dtype=np.complex128)
    phi_h = np.zeros((Ny, hx), dtype=np.complex128)
    scale = float(Nx * Ny)
    for j in range(len(A)):
        ix, iy = int(ixs[j]), int(iys[j])
        km = math.hypot(kx_m[j], ky_m[j])
        w = math.sqrt(hos.g * km)
        ce = 0.5 * A[j] * scale
        cp = -1j * (hos.g / w) * ce
        if ix < hx:
            eta_h[iy, ix] += ce
            phi_h[iy, ix] += cp
        iy_m = (-iy) % Ny
        ix_m = (-ix) % Nx
        if ix_m < hx:
            eta_h[iy_m, ix_m] += np.conj(ce)
            phi_h[iy_m, ix_m] += np.conj(cp)
    eta_h[~hos.base_mask] = 0.0
    phi_h[~hos.base_mask] = 0.0
    return eta_h, phi_h
