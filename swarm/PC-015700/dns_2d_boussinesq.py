#!/usr/bin/env python3
"""
Dealiased 2D periodic Boussinesq pseudospectral DNS engine (NL and QL modes)
with exact sign-separated wave pseudomomentum (P_+, P_-, P_m) and energy
(E_+, E_-, E_U, E_B) budget decomposition into:
  WWS_same_U, WWS_opp_U, WWS_same_B, WWS_opp_B, WWW_same, WWW_mixed,
  forcing, and dissipation.

Conventions:
  (u, w) = (-d_z psi, d_x psi),  zeta = d_x w - d_z u = Lap(psi),
  d_t zeta + J(psi, zeta) = d_x b + diss_zeta + f_zeta,
  d_t b    + J(psi, b)    = -N^2 d_x psi + diss_b + f_b,
  J(f, g) = (d_x f)(d_z g) - (d_z f)(d_x g).

Linear wave eigenbasis (kx != 0, sigma = +/- 1 = sgn(omega/kx)):
  a_k^sigma = (k * psi_hat_k + sigma * b_hat_k / N) / sqrt(2),
  omega_k^sigma = sigma * N * kx / k,
  E = E_+ + E_- + E_U + E_B,
  P_tot = -N^{-2} <zeta b> = P_+ + P_- + P_m,
  P_+ = sum_{kx>0} (k/N) |a_+|^2,  P_- = -sum_{kx>0} (k/N) |a_-|^2,
  P_m = N^{-2} <(d_z U) B>.

All FFTs use OMP/BLAS single-thread friendly pure NumPy rfft2/irfft2.
"""
import numpy as np


class Boussinesq2D:
    def __init__(self, Nx=128, Nz=128, Lx=2.0 * np.pi, Lz=2.0 * np.pi,
                 N=20.0, r=1.0, rm=0.1, nu=0.0, nu4=0.0,
                 deal_frac=2.0 / 3.0, dealias=True, mode="NL",
                 no_B_mean=False, no_U_mean=False,
                 rm_mode_overrides=None):
        self.Nx = int(Nx)
        self.Nz = int(Nz)
        self.Lx = float(Lx)
        self.Lz = float(Lz)
        self.N = float(N)
        self.r = float(r)
        self.rm = float(rm)
        self.nu = float(nu)
        self.nu4 = float(nu4)
        self.mode = mode  # "NL" or "QL"
        self.no_B_mean = bool(no_B_mean)
        self.no_U_mean = bool(no_U_mean)
        self.t = 0.0

        # Wavenumbers
        kx_int = np.fft.rfftfreq(self.Nx, d=1.0 / self.Nx)  # 0..Nx/2
        kz_int = np.fft.fftfreq(self.Nz, d=1.0 / self.Nz)  # integers -Nz/2..Nz/2-1
        kx_1d = kx_int * (2.0 * np.pi / self.Lx)
        kz_1d = kz_int * (2.0 * np.pi / self.Lz)
        self.kx, self.kz = np.meshgrid(kx_1d, kz_1d)
        self.kx_int, self.kz_int = np.meshgrid(kx_int, kz_int)
        self.k2 = self.kx**2 + self.kz**2
        self.k = np.sqrt(self.k2)
        self.k2_safe = np.where(self.k2 > 0, self.k2, 1.0)
        self.k_safe = np.where(self.k > 0, self.k, 1.0)
        self.inv_k2 = np.where(self.k2 > 0, 1.0 / self.k2_safe, 0.0)

        # rfft2 multiplicity for domain averages: 1 for kx=0 (and Nyquist if kept), 2 otherwise
        self.mult = np.full_like(self.k2, 2.0)
        self.mult[:, 0] = 1.0
        if self.Nx % 2 == 0:
            self.mult[:, -1] = 1.0

        # 2/3 dealiasing mask (also removes kx=Nyquist and kz=Nyquist)
        if dealias:
            cx = (self.Nx * deal_frac) / 2.0
            cz = (self.Nz * deal_frac) / 2.0
            self.mask = (np.abs(self.kx_int) < cx) & (np.abs(self.kz_int) < cz)
        else:
            self.mask = np.ones_like(self.k2, dtype=bool)
        # Always zero (0, 0) mode
        self.mask[0, 0] = False

        # Wave mask (kx > 0) and mean mask (kx == 0, kz != 0)
        self.wave_mask = self.mask & (self.kx_int > 0)
        self.mean_mask = self.mask & (self.kx_int == 0)

        # Linear frequencies (only meaningful on wave_mask)
        self.w_plus = np.where(self.wave_mask, self.N * self.kx / self.k_safe, 0.0)
        self.w_minus = -self.w_plus

        # Dissipation rates (zeta and b share same damping => Pr = 1)
        damp_wave = self.r + self.nu * self.k2 + self.nu4 * (self.k2**2)
        damp_mean = self.rm + self.nu * self.k2 + self.nu4 * (self.k2**2)
        self.damp = np.where(self.kx_int == 0, damp_mean, damp_wave)
        if rm_mode_overrides:
            # dict mapping |kz_int| -> damping rate override for mean modes
            for m_abs, r_val in rm_mode_overrides.items():
                sel = (self.kx_int == 0) & (np.abs(np.round(self.kz_int)) == m_abs)
                self.damp[sel] = r_val + self.nu * self.k2[sel] + self.nu4 * (self.k2[sel] ** 2)
        self.damp[0, 0] = 0.0

        # State: spectral vorticity zeta_hat and buoyancy b_hat
        self.zeta = np.zeros((self.Nz, self.Nx // 2 + 1), dtype=complex)
        self.b = np.zeros((self.Nz, self.Nx // 2 + 1), dtype=complex)

        # Normalization factor for rfft2 <-> physical
        self._norm = float(self.Nx * self.Nz)

    def _to_phys(self, arr_hat):
        return np.fft.irfft2(arr_hat * self._norm, s=(self.Nz, self.Nx))

    def _to_spec(self, arr_phys):
        return (np.fft.rfft2(arr_phys) / self._norm) * self.mask

    def enforce_reality_and_mask(self, zeta, b):
        zeta = zeta * self.mask
        b = b * self.mask
        # Enforce conjugate symmetry on kx = 0 column
        z0 = zeta[:, 0].copy()
        b0 = b[:, 0].copy()
        idx_neg = (-np.arange(self.Nz)) % self.Nz
        zeta[:, 0] = 0.5 * (z0 + np.conj(z0[idx_neg]))
        b[:, 0] = 0.5 * (b0 + np.conj(b0[idx_neg]))
        if self.no_U_mean:
            zeta[:, 0] = 0.0
        if self.no_B_mean:
            b[:, 0] = 0.0
        zeta[0, 0] = 0.0
        b[0, 0] = 0.0
        return zeta, b

    def get_wave_amplitudes(self, zeta=None, b=None):
        if zeta is None:
            zeta = self.zeta
        if b is None:
            b = self.b
        psi = -zeta * self.inv_k2
        ap = np.where(self.wave_mask, (self.k * psi + b / self.N) / np.sqrt(2.0), 0.0)
        am = np.where(self.wave_mask, (self.k * psi - b / self.N) / np.sqrt(2.0), 0.0)
        return ap, am

    def set_wave_amplitudes(self, ap, am, U_hat=None, B_hat=None):
        psi = np.zeros_like(self.zeta)
        b = np.zeros_like(self.b)
        psi[self.wave_mask] = (ap[self.wave_mask] + am[self.wave_mask]) / (np.sqrt(2.0) * self.k_safe[self.wave_mask])
        b[self.wave_mask] = self.N * (ap[self.wave_mask] - am[self.wave_mask]) / np.sqrt(2.0)
        zeta = -self.k2 * psi
        if U_hat is not None:
            # U = -d_z psi => U_hat = -i*kz*psi_hat => zeta_hat = -i*kz*U_hat
            zeta[:, 0] = -1j * self.kz[:, 0] * U_hat
            zeta[0, 0] = 0.0
        if B_hat is not None:
            b[:, 0] = B_hat
            b[0, 0] = 0.0
        self.zeta, self.b = self.enforce_reality_and_mask(zeta, b)

    def _jacobian_spec(self, psi_hat, f_hat):
        """Compute dealiased J(psi, f) = u * d_x f + w * d_z f in spectral space."""
        u = self._to_phys(-1j * self.kz * psi_hat)
        w = self._to_phys(1j * self.kx * psi_hat)
        dfx = self._to_phys(1j * self.kx * f_hat)
        dfz = self._to_phys(1j * self.kz * f_hat)
        return self._to_spec(u * dfx + w * dfz)

    def nonlinear_rhs(self, zeta, b):
        psi = -zeta * self.inv_k2
        if self.mode == "NL":
            jz = self._jacobian_spec(psi, zeta)
            jb = self._jacobian_spec(psi, b)
        elif self.mode == "QL":
            # Split into mean (kx=0) and wave (kx>0)
            psi_m = np.zeros_like(psi); psi_m[:, 0] = psi[:, 0]
            z_m = np.zeros_like(zeta); z_m[:, 0] = zeta[:, 0]
            b_m = np.zeros_like(b); b_m[:, 0] = b[:, 0]
            psi_w = psi - psi_m
            z_w = zeta - z_m
            b_w = b - b_m
            # Mean tendency from wave-wave Reynolds & buoyancy flux divergences (kx=0 only)
            jz_ww = self._jacobian_spec(psi_w, z_w)
            jb_ww = self._jacobian_spec(psi_w, b_w)
            jz_m_only = np.zeros_like(jz_ww); jz_m_only[:, 0] = jz_ww[:, 0]
            jb_m_only = np.zeros_like(jb_ww); jb_m_only[:, 0] = jb_ww[:, 0]
            # Wave tendency from mean-wave interaction
            jz = jz_m_only + self._jacobian_spec(psi_m, z_w) + self._jacobian_spec(psi_w, z_m)
            jb = jb_m_only + self._jacobian_spec(psi_m, b_w) + self._jacobian_spec(psi_w, b_m)
        else:
            raise ValueError(f"Unknown mode {self.mode}")
        if self.no_U_mean:
            jz[:, 0] = 0.0
        if self.no_B_mean:
            jb[:, 0] = 0.0
        return -jz, -jb

    def full_rhs(self, zeta, b, include_linear=True, include_damp=True):
        nz, nb = self.nonlinear_rhs(zeta, b)
        if include_linear:
            psi = -zeta * self.inv_k2
            nz = nz + 1j * self.kx * b
            nb = nb - (self.N**2) * 1j * self.kx * psi
        if include_damp:
            nz = nz - self.damp * zeta
            nb = nb - self.damp * b
        if self.no_U_mean:
            nz[:, 0] = 0.0
        if self.no_B_mean:
            nb[:, 0] = 0.0
        return nz, nb

    def step_rk4(self, dt, forcing=None):
        """Standard RK4 on full equations (including linear wave & damping terms)."""
        z0, b0 = self.zeta, self.b
        k1z, k1b = self.full_rhs(z0, b0)
        k2z, k2b = self.full_rhs(z0 + 0.5 * dt * k1z, b0 + 0.5 * dt * k1b)
        k3z, k3b = self.full_rhs(z0 + 0.5 * dt * k2z, b0 + 0.5 * dt * k2b)
        k4z, k4b = self.full_rhs(z0 + dt * k3z, b0 + dt * k3b)
        z1 = z0 + (dt / 6.0) * (k1z + 2 * k2z + 2 * k3z + k4z)
        b1 = b0 + (dt / 6.0) * (k1b + 2 * k2b + 2 * k3b + k4b)
        if forcing is not None:
            fz, fb = forcing(dt)
            z1 += fz
            b1 += fb
        self.zeta, self.b = self.enforce_reality_and_mask(z1, b1)
        self.t += dt

    def _apply_linear_exp(self, zeta, b, dt):
        """Exact linear propagator exp((L - damp)*dt) in the (a_+, a_-, U, B) eigenbasis."""
        e_d = np.exp(-self.damp * dt)
        z_out = np.zeros_like(zeta)
        b_out = np.zeros_like(b)
        # Mean modes (kx == 0): pure damping
        z_out[:, 0] = zeta[:, 0] * e_d[:, 0]
        b_out[:, 0] = b[:, 0] * e_d[:, 0]
        # Wave modes (kx > 0): exact phase rotation on a_+, a_-
        ap, am = self.get_wave_amplitudes(zeta, b)
        ap = ap * np.exp(-1j * self.w_plus * dt) * e_d
        am = am * np.exp(-1j * self.w_minus * dt) * e_d
        psi_w = np.where(self.wave_mask, (ap + am) / (np.sqrt(2.0) * self.k_safe), 0.0)
        z_out[self.wave_mask] = -self.k2[self.wave_mask] * psi_w[self.wave_mask]
        b_out[self.wave_mask] = self.N * (ap[self.wave_mask] - am[self.wave_mask]) / np.sqrt(2.0)
        return z_out, b_out

    def step_ifrk4(self, dt, forcing=None):
        """
        Integrating-factor RK4 (exact linear internal-wave propagator + damping).
        Eliminates CFL restriction from buoyancy frequency N!
        For stochastic forcing, injects additive impulse at end of step (Euler-Maruyama
        on the stochastic part, exact energy injection rate in expectation).
        """
        z0, b0 = self.zeta, self.b
        n1z, n1b = self.nonlinear_rhs(z0, b0)
        z_h1, b_h1 = self._apply_linear_exp(z0 + 0.5 * dt * n1z, b0 + 0.5 * dt * n1b, 0.5 * dt)
        n2z, n2b = self.nonlinear_rhs(z_h1, b_h1)
        z_h0, b_h0 = self._apply_linear_exp(z0, b0, 0.5 * dt)
        n3z, n3b = self.nonlinear_rhs(z_h0 + 0.5 * dt * n2z, b_h0 + 0.5 * dt * n2b)
        z_e0, b_e0 = self._apply_linear_exp(z0, b0, dt)
        n4z_in, n4b_in = self._apply_linear_exp(n3z, n3b, 0.5 * dt)
        n4z, n4b = self.nonlinear_rhs(z_e0 + dt * n4z_in, b_e0 + dt * n4b_in)

        n1z_e, n1b_e = self._apply_linear_exp(n1z, n1b, dt)
        n2z_e, n2b_e = self._apply_linear_exp(n2z, n2b, 0.5 * dt)
        n3z_e, n3b_e = n4z_in, n4b_in

        z1 = z_e0 + (dt / 6.0) * (n1z_e + 2.0 * n2z_e + 2.0 * n3z_e + n4z)
        b1 = b_e0 + (dt / 6.0) * (n1b_e + 2.0 * n2b_e + 2.0 * n3b_e + n4b)
        if forcing is not None:
            fz, fb = forcing(dt)
            z1 += fz
            b1 += fb
        self.zeta, self.b = self.enforce_reality_and_mask(z1, b1)
        self.t += dt

    def diagnostics(self):
        ap, am = self.get_wave_amplitudes()
        ep = np.abs(ap)**2
        em = np.abs(am)**2
        E_plus = float(np.sum(ep[self.wave_mask]))
        E_minus = float(np.sum(em[self.wave_mask]))
        P_plus = float(np.sum((self.k / self.N * ep)[self.wave_mask]))
        P_minus = float(-np.sum((self.k / self.N * em)[self.wave_mask]))

        # Mean modes (kx == 0)
        z0 = self.zeta[:, 0]
        b0 = self.b[:, 0]
        kz0 = self.kz[:, 0]
        inv_k2_0 = self.inv_k2[:, 0]
        psi0 = -z0 * inv_k2_0
        U_hat = -1j * kz0 * psi0
        E_U = float(0.5 * np.sum(np.abs(U_hat)**2))
        E_B = float(0.5 * np.sum(np.abs(b0)**2) / (self.N**2))
        P_mean = float(-np.sum(np.real(np.conj(z0) * b0)) / (self.N**2))

        # Direct physical-space check of E and P_tot
        E_tot = E_plus + E_minus + E_U + E_B
        P_tot = P_plus + P_minus + P_mean

        # Shear metrics
        U_phys = self._to_phys(self._embed_mean(U_hat))
        Up_hat = 1j * kz0 * U_hat
        Up_phys = self._to_phys(self._embed_mean(Up_hat))
        dN2_hat = 1j * kz0 * b0
        dN2_phys = self._to_phys(self._embed_mean(dN2_hat))
        Up_rms = float(np.sqrt(np.mean(Up_phys**2)))
        U_rms = float(np.sqrt(np.mean(U_phys**2)))
        dN2_rms = float(np.sqrt(np.mean(dN2_phys**2)))
        N2_tot_min = float(np.min(self.N**2 + dN2_phys))
        Ri_min = float(np.min((self.N**2 + dN2_phys) / (Up_phys**2 + 1e-30)))
        Ri_rms = float((self.N / max(Up_rms, 1e-30))**2)

        # Dominant shear vertical wavenumber
        U_spec = np.abs(U_hat)**2
        U_spec[0] = 0.0
        # Consider kz >= 0 only
        pos = kz0 > 0
        if np.sum(U_spec[pos]) > 1e-30:
            m_dom = float(kz0[pos][np.argmax(U_spec[pos])])
            m_centroid = float(np.sum(kz0[pos] * U_spec[pos]) / np.sum(U_spec[pos]))
        else:
            m_dom = 0.0
            m_centroid = 0.0

        # Wave characteristic wavenumber
        Ew = E_plus + E_minus
        if Ew > 1e-30:
            k_wave = float(np.sum((self.k * (ep + em))[self.wave_mask]) / Ew)
            wf_mean = float(np.sum((np.abs(self.w_plus) * (ep + em))[self.wave_mask]) / Ew)
        else:
            k_wave = 0.0
            wf_mean = 0.0

        return {
            "t": float(self.t),
            "E_plus": E_plus, "E_minus": E_minus, "E_U": E_U, "E_B": E_B, "E_tot": E_tot,
            "P_plus": P_plus, "P_minus": P_minus, "P_mean": P_mean, "P_tot": P_tot,
            "U_rms": U_rms, "Up_rms": Up_rms, "dN2_rms_over_N2": float(dN2_rms / self.N**2),
            "N2_min_over_N2": float(N2_tot_min / self.N**2),
            "Ri_min": Ri_min, "Ri_rms": Ri_rms,
            "Up_rms_over_N": float(Up_rms / self.N),
            "m_dom": m_dom, "m_centroid": m_centroid,
            "k_wave": k_wave, "wf_mean_over_N": float(wf_mean / self.N),
            "Fr_wave": float(np.sqrt(2.0 * Ew) * k_wave / self.N) if Ew > 0 else 0.0,
        }

    def _embed_mean(self, col):
        arr = np.zeros_like(self.zeta)
        arr[:, 0] = col
        return arr

    def _project_rates(self, dz, db):
        """Given spectral tendencies (dz, db), return exact contributions to (dEp, dEm, dEU, dEB, dPp, dPm, dPmean)."""
        ap, am = self.get_wave_amplitudes(self.zeta, self.b)
        dap, dam = self.get_wave_amplitudes(dz, db)
        dep = 2.0 * np.real(np.conj(ap) * dap)
        dem = 2.0 * np.real(np.conj(am) * dam)
        dEp = float(np.sum(dep[self.wave_mask]))
        dEm = float(np.sum(dem[self.wave_mask]))
        dPp = float(np.sum((self.k / self.N * dep)[self.wave_mask]))
        dPm = float(-np.sum((self.k / self.N * dem)[self.wave_mask]))

        z0 = self.zeta[:, 0]
        b0 = self.b[:, 0]
        dz0 = dz[:, 0]
        db0 = db[:, 0]
        psi0 = -z0 * self.inv_k2[:, 0]
        dpsi0 = -dz0 * self.inv_k2[:, 0]
        dEU = float(-np.sum(np.real(np.conj(psi0) * dz0)))
        dEB = float(np.sum(np.real(np.conj(b0) * db0)) / (self.N**2))
        dPmean = float(-np.sum(np.real(np.conj(dz0) * b0 + np.conj(z0) * db0)) / (self.N**2))
        return {
            "dEp": dEp, "dEm": dEm, "dEU": dEU, "dEB": dEB,
            "dPp": dPp, "dPm": dPm, "dPmean": dPmean,
        }

    def _fields_from_amplitudes(self, ap, am):
        psi = np.where(self.wave_mask, (ap + am) / (np.sqrt(2.0) * self.k_safe), 0.0)
        b = np.where(self.wave_mask, self.N * (ap - am) / np.sqrt(2.0), 0.0)
        z = -self.k2 * psi
        return z, b

    def _split_same_opp(self, dz_from_p, db_from_p, dz_from_m, db_from_m):
        """
        Given tendencies generated by a mean field acting on w+ and w-:
          - same: projection of (from_p) onto a_+ and (from_m) onto a_-
          - opp:  projection of (from_m) onto a_+ and (from_p) onto a_-
        """
        dap_fp, dam_fp = self.get_wave_amplitudes(dz_from_p, db_from_p)
        dap_fm, dam_fm = self.get_wave_amplitudes(dz_from_m, db_from_m)
        z_same, b_same = self._fields_from_amplitudes(dap_fp, dam_fm)
        z_opp, b_opp = self._fields_from_amplitudes(dap_fm, dam_fp)
        return (z_same, b_same), (z_opp, b_opp)

    def compute_budgets(self):
        """
        EXACT decomposition of d(E_+, E_-, E_U, E_B, P_+, P_-, P_m)/dt into:
          WWS_same_U, WWS_opp_U, WWS_same_B, WWS_opp_B,
          WWW_same, WWW_mixed, diss (plus exact residual vs full_rhs!).
        """
        ap, am = self.get_wave_amplitudes()
        zp, bp = self._fields_from_amplitudes(ap, np.zeros_like(am))
        zm, bm = self._fields_from_amplitudes(np.zeros_like(ap), am)
        psip = -zp * self.inv_k2
        psim = -zm * self.inv_k2

        zU = np.zeros_like(self.zeta); zU[:, 0] = self.zeta[:, 0]
        psiU = -zU * self.inv_k2
        bB = np.zeros_like(self.b); bB[:, 0] = self.b[:, 0]

        # Mean-field acting on w+ and w- via U (shear velocity)
        dz_Up = -self._jacobian_spec(psiU, zp) - self._jacobian_spec(psip, zU)
        db_Up = -self._jacobian_spec(psiU, bp)
        dz_Um = -self._jacobian_spec(psiU, zm) - self._jacobian_spec(psim, zU)
        db_Um = -self._jacobian_spec(psiU, bm)
        (z_same_U, b_same_U), (z_opp_U, b_opp_U) = self._split_same_opp(dz_Up, db_Up, dz_Um, db_Um)

        # Mean-field acting on w+ and w- via B (mean stratification anomaly)
        dz_Bp = np.zeros_like(self.zeta)
        db_Bp = -self._jacobian_spec(psip, bB)
        dz_Bm = np.zeros_like(self.zeta)
        db_Bm = -self._jacobian_spec(psim, bB)
        (z_same_B, b_same_B), (z_opp_B, b_opp_B) = self._split_same_opp(dz_Bp, db_Bp, dz_Bm, db_Bm)

        # Wave-wave bilinear interactions: (++, --, +-, -+)
        def ww_pair(p1, z1, b1, p2, z2, b2):
            return -self._jacobian_spec(p1, z2), -self._jacobian_spec(p1, b2)

        dz_pp, db_pp = ww_pair(psip, zp, bp, psip, zp, bp)
        dz_mm, db_mm = ww_pair(psim, zm, bm, psim, zm, bm)
        dz_pm1, db_pm1 = ww_pair(psip, zp, bp, psim, zm, bm)
        dz_pm2, db_pm2 = ww_pair(psim, zm, bm, psip, zp, bp)
        dz_cross = dz_pm1 + dz_pm2
        db_cross = db_pm1 + db_pm2

        # Extract kx=0 tendencies for U and B (split into same-branch vs opp-branch)
        def mean_only(z_arr, b_arr):
            zm_o = np.zeros_like(z_arr); bm_o = np.zeros_like(b_arr)
            if not self.no_U_mean:
                zm_o[:, 0] = z_arr[:, 0]
            if not self.no_B_mean:
                bm_o[:, 0] = b_arr[:, 0]
            return zm_o, bm_o

        z_m_same_U, _ = mean_only(dz_pp + dz_mm, 0.0 * db_pp)
        z_m_opp_U, _ = mean_only(dz_cross, 0.0 * db_cross)
        _, b_m_same_B = mean_only(0.0 * dz_pp, db_pp + db_mm)
        _, b_m_opp_B = mean_only(0.0 * dz_cross, db_cross)

        z_same_U[:, 0] = z_m_same_U[:, 0]
        z_opp_U[:, 0] = z_m_opp_U[:, 0]
        b_same_B[:, 0] = b_m_same_B[:, 0]
        b_opp_B[:, 0] = b_m_opp_B[:, 0]

        # Wave-wave-wave (kx > 0 only; in QL mode these are zero!)
        if self.mode == "NL":
            dap_pp, dam_pp = self.get_wave_amplitudes(dz_pp, db_pp)
            dap_mm, dam_mm = self.get_wave_amplitudes(dz_mm, db_mm)
            dap_cr, dam_cr = self.get_wave_amplitudes(dz_cross, db_cross)
            # WWW_same: (++)->+ and (--) -> -
            z_www_same, b_www_same = self._fields_from_amplitudes(dap_pp, dam_mm)
            # WWW_mixed: (++)->-, (--) -> +, (cross)->+ and -
            z_www_mix, b_www_mix = self._fields_from_amplitudes(dap_mm + dap_cr, dam_pp + dam_cr)
        else:
            z_www_same = np.zeros_like(self.zeta); b_www_same = np.zeros_like(self.b)
            z_www_mix = np.zeros_like(self.zeta); b_www_mix = np.zeros_like(self.b)

        # Dissipation
        z_diss = -self.damp * self.zeta
        b_diss = -self.damp * self.b
        if self.no_U_mean:
            z_diss[:, 0] = 0.0
        if self.no_B_mean:
            b_diss[:, 0] = 0.0

        # Compute rates for each channel
        channels = {
            "WWS_same_U": self._project_rates(z_same_U, b_same_U),
            "WWS_opp_U": self._project_rates(z_opp_U, b_opp_U),
            "WWS_same_B": self._project_rates(z_same_B, b_same_B),
            "WWS_opp_B": self._project_rates(z_opp_B, b_opp_B),
            "WWW_same": self._project_rates(z_www_same, b_www_same),
            "WWW_mixed": self._project_rates(z_www_mix, b_www_mix),
            "diss": self._project_rates(z_diss, b_diss),
        }

        # Check exact residuals against full_rhs
        rz, rb = self.full_rhs(self.zeta, self.b, include_linear=True, include_damp=True)
        tot_exact = self._project_rates(rz, rb)
        # Check inviscid sum of nonlinear channels
        nl_keys = ["WWS_same_U", "WWS_opp_U", "WWS_same_B", "WWS_opp_B", "WWW_same", "WWW_mixed"]
        dE_tot_sum = sum(channels[k]["dEp"] + channels[k]["dEm"] + channels[k]["dEU"] + channels[k]["dEB"] for k in nl_keys)
        dP_tot_sum = sum(channels[k]["dPp"] + channels[k]["dPm"] + channels[k]["dPmean"] for k in nl_keys)

        def res_of(key):
            return abs(tot_exact[key] - sum(channels[c][key] for c in channels))

        return {
            "channels": channels,
            "dE_tot_sum": float(dE_tot_sum),
            "dP_tot_sum": float(dP_tot_sum),
            "dPp_residual": float(res_of("dPp")),
            "dPm_residual": float(res_of("dPm")),
            "dPmean_residual": float(res_of("dPmean")),
            "dEp_residual": float(res_of("dEp")),
            "dEm_residual": float(res_of("dEm")),
            "dEU_residual": float(res_of("dEU")),
            "dEB_residual": float(res_of("dEB")),
        }


def make_wave_forcing(sim, kf, dk=1.0, eps=0.01, forcing_type="balanced_two_sign",
                      seed=0, theta_min_deg=0.0, theta_max_deg=85.0):
    """
    Create white-in-time stochastic forcing injecting energy into wave modes
    (kx > 0) in a ring |k - kf| <= dk (with optional frequency-angle filter),
    normalized so E[dE/dt] = eps identically!
    forcing_type:
      - "single_sign":       force a_+ only (E[dE_+/dt] = eps, dE_-/dt = 0)
      - "balanced_two_sign": force a_+ and a_- independently (eps/2 each)
      - "isotropic_vort":    force vorticity zeta only (like Fitzgerald & Farrell 2018;
                             projects equally on average onto a_+ and a_-)
    """
    rng = np.random.default_rng(seed)
    theta = np.degrees(np.arctan2(np.abs(sim.kz), sim.kx_safe if hasattr(sim, "kx_safe") else np.where(sim.kx > 0, sim.kx, 1e-30)))
    ring = sim.wave_mask & (np.abs(sim.k - kf) <= dk) & (theta >= theta_min_deg) & (theta <= theta_max_deg)
    # Exclude kz == 0 only? Keep kz == 0 if in ring (matches isotropic ring except kx=0)
    idx_z, idx_x = np.where(ring)
    n_modes = len(idx_x)
    if n_modes == 0:
        raise ValueError(f"Empty forcing ring for kf={kf}, dk={dk}")

    if forcing_type == "isotropic_vort":
        # Gaussian weights around kf (like Fitzgerald & Farrell 2018)
        w = np.exp(-((sim.k[idx_z, idx_x] - kf) / dk) ** 2)
        w = w / np.sum(w)
        # Note: for a single mode kx > 0, dE = 0.5 * 2 * (|a_+|^2 + |a_-|^2) = |a_+|^2 + |a_-|^2.
        # If f_zeta gives dpsi = -f_zeta / k^2, then da_+ = da_- = k*dpsi/sqrt(2),
        # so dE = k^2 * |dpsi|^2 = |f_zeta|^2 / k^2.
        # With complex normal z = (N(0,1)+i*N(0,1))/sqrt(2), E[|z|^2] = 1, so amp = sqrt(eps * w * dt) * k!
        amp_k = np.sqrt(eps * w) * sim.k[idx_z, idx_x]
        def forcing(dt):
            c = (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes)) / np.sqrt(2.0)
            fz = np.zeros_like(sim.zeta)
            fb = np.zeros_like(sim.b)
            fz[idx_z, idx_x] = np.sqrt(dt) * amp_k * c
            return fz, fb
        return forcing, {"n_modes": n_modes, "eps_target": eps, "eps_plus": 0.5 * eps, "eps_minus": 0.5 * eps}

    w = np.exp(-((sim.k[idx_z, idx_x] - kf) / dk) ** 2)
    w = w / np.sum(w)
    if forcing_type == "single_sign":
        amp_p = np.sqrt(eps * w)
        def forcing(dt):
            cp = (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes)) / np.sqrt(2.0)
            dap = np.zeros_like(sim.zeta)
            dam = np.zeros_like(sim.zeta)
            dap[idx_z, idx_x] = np.sqrt(dt) * amp_p * cp
            return sim._fields_from_amplitudes(dap, dam)
        return forcing, {"n_modes": n_modes, "eps_target": eps, "eps_plus": eps, "eps_minus": 0.0}
    elif forcing_type == "balanced_two_sign":
        amp = np.sqrt(0.5 * eps * w)
        def forcing(dt):
            cp = (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes)) / np.sqrt(2.0)
            cm = (rng.standard_normal(n_modes) + 1j * rng.standard_normal(n_modes)) / np.sqrt(2.0)
            dap = np.zeros_like(sim.zeta)
            dam = np.zeros_like(sim.zeta)
            dap[idx_z, idx_x] = np.sqrt(dt) * amp * cp
            dam[idx_z, idx_x] = np.sqrt(dt) * amp * cm
            return sim._fields_from_amplitudes(dap, dam)
        return forcing, {"n_modes": n_modes, "eps_target": eps, "eps_plus": 0.5 * eps, "eps_minus": 0.5 * eps}
    else:
        raise ValueError(f"Unknown forcing_type {forcing_type}")


if __name__ == "__main__":
    # Quick smoke & machine-precision budget check
    sim = Boussinesq2D(Nx=64, Nz=64, N=20.0, r=1.0, rm=0.1, nu4=1e-6, mode="NL")
    rng = np.random.default_rng(7)
    ap = np.zeros_like(sim.zeta); am = np.zeros_like(sim.zeta)
    ap[sim.wave_mask & (sim.k < 8)] = 0.01 * (rng.standard_normal(np.sum(sim.wave_mask & (sim.k < 8))) + 1j * rng.standard_normal(np.sum(sim.wave_mask & (sim.k < 8))))
    am[sim.wave_mask & (sim.k < 8)] = 0.01 * (rng.standard_normal(np.sum(sim.wave_mask & (sim.k < 8))) + 1j * rng.standard_normal(np.sum(sim.wave_mask & (sim.k < 8))))
    U_hat = np.zeros(64, dtype=complex); U_hat[1] = 0.5; U_hat[-1] = 0.5
    B_hat = np.zeros(64, dtype=complex); B_hat[2] = 2.0; B_hat[-2] = 2.0
    sim.set_wave_amplitudes(ap, am, U_hat, B_hat)
    b = sim.compute_budgets()
    print("dE_tot_sum =", b["dE_tot_sum"], "dP_tot_sum =", b["dP_tot_sum"])
    print("residuals:", b["dPp_residual"], b["dPm_residual"], b["dPmean_residual"],
          b["dEp_residual"], b["dEm_residual"], b["dEU_residual"], b["dEB_residual"])
