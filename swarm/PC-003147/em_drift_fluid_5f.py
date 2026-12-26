#!/usr/bin/env python3
"""
Energy-conserving 2D double-periodic sheared-slab 5-field electromagnetic
drift-fluid / 8-moment Grad-Braginskii spectral DNS and linear eigenmode solver.

Fields evolved:
  Omega = lap(phi)   (vorticity / polarization charge)
  psi                (parallel vector potential, j_par = -lap(psi), b_x = +hat_beta * d_y psi)
  n                  (electron density perturbation)
  Te                 (electron temperature perturbation)
  q_par              (parallel electron heat-flux perturbation; 8-moment Grad closure!)

Exact dimensionless gyroBohm equations (x, y in rho_s; t in L_perp / c_s; z in q R_0):
  B0y(x)      = s0 * sin(k0 * x),      k0 = 2*pi / Lx   (rational surfaces at x = 0, Lx/2)
  grad_par(f) = B0y(x) * d_y f - hat_beta * [psi, f],   [f, g] = d_x f d_y g - d_y f d_x g
  b_x         = +hat_beta * d_y psi
  grad_par(n_tot)  = grad_par(n)  - kn  * b_x
  grad_par(Te_tot) = grad_par(Te) - kTe * b_x

  (1) d_t Omega + [phi, Omega] = grad_par(j_par) - kB * d_y(n + Te) + visc_w + eq_shear_w
  (2) hat_beta * d_t psi + hat_mu * (d_t j_par + [phi, j_par])
        = grad_par(n + Te - phi) - (kn + kTe)*b_x - (r11*j_par + r12*q_par) + visc_psi
  (3) d_t n + [phi, n] + kn * d_y phi
        = grad_par(j_par) + kB * d_y(phi - n - Te) + visc_n
  (4) (3/2)*(d_t Te + [phi, Te] + kTe * d_y phi)
        = grad_par(j_par - q_par) + kB * d_y(phi - n - Te) + visc_T
  (5) mq * (d_t q_par + [phi, q_par])
        = -grad_par(Te) + kTe*b_x - (r12*j_par + r22*q_par) + visc_q

Positive-definite 2x2 Braginskii (Z=1) Onsager friction matrix R = [[r11, r12], [r12, r22]]:
  r22 = hat_mu * nu / 3.16
  r12 = aT * r22                          (aT = 0.71 physical Z=1 thermal force)
  r11 = (0.51 + aT^2 / 3.16) * hat_mu * nu
  det(R) = (0.51 / 3.16) * hat_mu^2 * nu^2 > 0  ==> strict H-theorem!
  Steady limit (d_t q_par = 0, k_par = 0): recovers exact Braginskii eta = 0.51*hat_mu*nu,
  thermal force alpha_T = 0.71, and Spitzer chi_par = 3.16 / (hat_mu*nu).
  Finite heat-flux inertia mq = mq_fac * hat_mu (8-moment Grad: mq_fac = 2.5) captures
  the Hassam (1980) / Gladd-Drake-Liu-Chang (1980) time-dependent thermal-force MTM!

Exact free-energy conservation identity (VE = 0, turn-offs off):
  E = 0.5 * <|grad phi|^2 + hat_beta*|grad psi|^2 + hat_mu*j_par^2 + n^2 + 1.5*Te^2 + mq*q_par^2>
  dE/dt = kn*(Gam_es + Gam_em) + kTe*(Qe_es + Qe_em_cond + Qe_em_conv) - D_coll - D_hyp
where:
  vx = -d_y phi,  bx = +hat_beta * d_y psi
  Gam_es = <vx * n>,        Gam_em = -<bx * j_par>
  Qe_es  = 1.5*<vx * Te>,   Qe_em_cond = <bx * q_par>,   Qe_em_conv = -<bx * j_par>
"""
import numpy as np
from dataclasses import dataclass
from typing import Dict


@dataclass
class Params5F:
    Nx: int = 96
    Ny: int = 48
    Lx: float = 16.0 * np.pi
    Ly: float = 16.0 * np.pi
    hat_beta: float = 2.0      # (beta_e / 2) * (q R_0 / L_perp)^2
    hat_mu: float = 0.05       # (m_e / m_i) * (q R_0 / L_perp)^2
    nu: float = 6.0            # normalized electron-ion collision rate
    aT: float = 0.71           # Braginskii Z=1 thermal-force coefficient
    mq_fac: float = 2.5        # 8-moment Grad parallel heat-flux inertia mq/hat_mu
    s0: float = 0.5            # peak normalized shear field B0y = s0*sin(k0*x)
    kn: float = 0.5            # L_perp / L_n
    kTe: float = 5.0           # L_perp / L_Te
    kB: float = 0.0            # curvature drive (0 => pure MTM; >0 => KBM/interchange)
    VE: float = 0.0            # periodic equilibrium ExB shear vE0 = VE*sin(k0*x)
    # Physical 2nd-order perpendicular viscosity/diffusivity (-D2 * k^2) + 4th-order hyperdiffusion (-nu4 * k^4)
    D2: float = 0.0
    D2_psi: float = 0.0
    nu4: float = 5e-4
    nu4_psi: float = 5e-4
    # Optional large-scale drag on zonal vorticity to check ZF damping
    drag_zf: float = 0.0
    # Turn-off experiments (zero k_y=0 modes)
    turnoff_zf_phi: bool = False
    turnoff_zf_psi: bool = False
    turnoff_zf_n: bool = False
    turnoff_zf_Te: bool = False
    turnoff_zf_q: bool = False
    # Optional pure electrostatic run (psi=q_par=0? No, keep q_par for ES parallel conduction, zero psi)
    electrostatic: bool = False


class EMDriftFluid5F:
    def __init__(self, p: Params5F):
        self.p = p
        self.r22 = p.hat_mu * p.nu / 3.16
        self.r12 = p.aT * self.r22
        self.r11 = (0.51 + p.aT**2 / 3.16) * p.hat_mu * p.nu
        self.mq = p.mq_fac * p.hat_mu
        self.k0 = 2.0 * np.pi / p.Lx
        Nx, Ny = p.Nx, p.Ny
        self.x = np.linspace(0, p.Lx, Nx, endpoint=False)
        self.y = np.linspace(0, p.Ly, Ny, endpoint=False)
        self.kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=p.Lx / Nx)[:, None]
        self.ky = 2.0 * np.pi * np.fft.rfftfreq(Ny, d=p.Ly / Ny)[None, :]
        self.k2 = self.kx**2 + self.ky**2
        self.k4 = self.k2**2
        self.inv_k2 = np.zeros_like(self.k2)
        nz = self.k2 > 0
        self.inv_k2[nz] = 1.0 / self.k2[nz]
        self.ohm_denom = p.hat_beta + p.hat_mu * self.k2
        self.inv_ohm = np.zeros_like(self.k2)
        if not p.electrostatic:
            self.inv_ohm[nz] = 1.0 / self.ohm_denom[nz]
        # 2/3 dealiasing mask
        kxmax = (Nx // 3) * (2.0 * np.pi / p.Lx)
        kymax = (Ny // 3) * (2.0 * np.pi / p.Ly)
        self.dealias = ((np.abs(self.kx) <= kxmax + 1e-12) & (self.ky <= kymax + 1e-12)).astype(float)
        self.ikx = 1j * self.kx
        self.iky = 1j * self.ky
        self.B0y = p.s0 * np.sin(self.k0 * self.x)[:, None]
        self.vE0 = p.VE * np.sin(self.k0 * self.x)[:, None]
        self.d2vE0 = -(self.k0**2) * self.vE0
        # Precompute Parseval weights
        self.pnorm = 1.0 / (Nx * Ny)**2
        self.pwt = np.full(self.ky.shape, 2.0)
        self.pwt[0, 0] = 1.0
        if Ny % 2 == 0:
            self.pwt[0, -1] = 1.0

    def _ir(self, fh):
        return np.fft.irfft2(fh * self.dealias, s=(self.p.Nx, self.p.Ny))

    def _r(self, f):
        return np.fft.rfft2(f) * self.dealias

    def _br_from_r(self, fx, fy, gx, gy):
        return self._r(fx * gy - fy * gx)

    def apply_turnoffs(self, st):
        p = self.p
        w, ps, nn, tt, qq = st
        if p.turnoff_zf_phi:
            w = w.copy(); w[:, 0] = 0.0
        if p.turnoff_zf_psi:
            ps = ps.copy(); ps[:, 0] = 0.0
        if p.turnoff_zf_n:
            nn = nn.copy(); nn[:, 0] = 0.0
        if p.turnoff_zf_Te:
            tt = tt.copy(); tt[:, 0] = 0.0
        if p.turnoff_zf_q:
            qq = qq.copy(); qq[:, 0] = 0.0
        w[0, 0] = 0.0
        ps[0, 0] = 0.0
        return np.array([w, ps, nn, tt, qq])

    def rhs(self, st):
        p = self.p
        w_h, psi_h, n_h, T_h, q_h = st
        phi_h = -self.inv_k2 * w_h
        if p.electrostatic:
            psi_h = np.zeros_like(w_h)
            j_h = np.zeros_like(w_h)
        else:
            j_h = self.k2 * psi_h

        # Compute gradients once per field (big speedup over calling _bracket_r separately!)
        phi_x = self._ir(self.ikx * phi_h)
        phi_y = self._ir(self.iky * phi_h)
        w_x = self._ir(self.ikx * w_h)
        w_y = self._ir(self.iky * w_h)
        n_x = self._ir(self.ikx * n_h)
        n_y = self._ir(self.iky * n_h)
        T_x = self._ir(self.ikx * T_h)
        T_y = self._ir(self.iky * T_h)
        q_x = self._ir(self.ikx * q_h)
        q_y = self._ir(self.iky * q_h)

        # Equilibrium ExB shear advection in real space
        vE = self.vE0 if p.VE != 0.0 else 0.0
        br_phi_w_r = phi_x * w_y - phi_y * w_x
        br_phi_n_r = phi_x * n_y - phi_y * n_x
        br_phi_T_r = phi_x * T_y - phi_y * T_x
        br_phi_q_r = phi_x * q_y - phi_y * q_x
        if p.VE != 0.0:
            br_phi_w_r = br_phi_w_r + vE * w_y - self.d2vE0 * phi_y
            br_phi_n_r = br_phi_n_r + vE * n_y
            br_phi_T_r = br_phi_T_r + vE * T_y
            br_phi_q_r = br_phi_q_r + vE * q_y

        if p.electrostatic:
            gp_j_r = 0.0
            gp_q_r = self.B0y * q_y
            gp_T_r = self.B0y * T_y
            gp_ohm_r = self.B0y * (n_y + T_y - phi_y)
            br_phi_j_r = 0.0
            bx_r = 0.0
        else:
            psi_x = self._ir(self.ikx * psi_h)
            psi_y = self._ir(self.iky * psi_h)
            j_x = self._ir(self.ikx * j_h)
            j_y = self._ir(self.iky * j_h)
            hb = p.hat_beta
            bx_r = hb * psi_y
            gp_j_r = self.B0y * j_y - hb * (psi_x * j_y - psi_y * j_x)
            gp_q_r = self.B0y * q_y - hb * (psi_x * q_y - psi_y * q_x)
            gp_T_r = self.B0y * T_y - hb * (psi_x * T_y - psi_y * T_x)
            gp_n_r = self.B0y * n_y - hb * (psi_x * n_y - psi_y * n_x)
            gp_phi_r = self.B0y * phi_y - hb * (psi_x * phi_y - psi_y * phi_x)
            gp_ohm_r = gp_n_r + gp_T_r - gp_phi_r
            br_phi_j_r = phi_x * j_y - phi_y * j_x
            if p.VE != 0.0:
                br_phi_j_r = br_phi_j_r + vE * j_y

        # (1) Vorticity
        dw_h = self._r(-br_phi_w_r + gp_j_r) - p.kB * self.iky * (n_h + T_h) - (p.D2 * self.k2 + p.nu4 * self.k4) * w_h
        if p.drag_zf > 0.0:
            dw_h[:, 0] -= p.drag_zf * w_h[:, 0]

        # (2) Ohm's law
        if p.electrostatic:
            dpsi_h = np.zeros_like(psi_h)
        else:
            rhs_ohm_r = -p.hat_mu * br_phi_j_r + gp_ohm_r - (p.kn + p.kTe) * bx_r
            if p.VE != 0.0:
                rhs_ohm_r = rhs_ohm_r - p.hat_beta * vE * psi_y
            rhs_ohm_h = self._r(rhs_ohm_r) - self.r11 * j_h - self.r12 * q_h - (p.D2_psi * self.k2 + p.nu4_psi * self.k4) * self.ohm_denom * psi_h
            dpsi_h = self.inv_ohm * rhs_ohm_h

        # (3) Continuity
        dn_h = self._r(-br_phi_n_r + gp_j_r) - p.kn * self.iky * phi_h + p.kB * self.iky * (phi_h - n_h - T_h) - (p.D2 * self.k2 + p.nu4 * self.k4) * n_h

        # (4) Electron temperature
        dT_h = (
            self._r(-br_phi_T_r + (2.0 / 3.0) * (gp_j_r - gp_q_r))
            - p.kTe * self.iky * phi_h
            + (2.0 / 3.0) * p.kB * self.iky * (phi_h - n_h - T_h)
            - (p.D2 * self.k2 + p.nu4 * self.k4) * T_h
        )

        # (5) Parallel electron heat flux
        if self.mq > 0.0:
            rhs_q_r = -self.mq * br_phi_q_r - gp_T_r + p.kTe * bx_r
            dq_h = (self._r(rhs_q_r) - self.r12 * j_h - self.r22 * q_h - (p.D2 * self.k2 + p.nu4 * self.k4) * self.mq * q_h) / self.mq
        else:
            dq_h = np.zeros_like(q_h)

        out = np.array([dw_h, dpsi_h, dn_h, dT_h, dq_h]) * self.dealias
        return self.apply_turnoffs(out)

    def energy_and_power(self, st) -> Dict[str, float]:
        """Exact Parseval free energy, collisional dissipation, hyperdiffusion dissipation."""
        p = self.p
        w_h, psi_h, n_h, T_h, q_h = st
        phi_h = -self.inv_k2 * w_h
        j_h = self.k2 * psi_h if not p.electrostatic else np.zeros_like(psi_h)
        wt = self.pwt * self.pnorm
        E_kin = 0.5 * np.sum(wt * self.k2 * np.abs(phi_h)**2)
        E_mag = 0.5 * p.hat_beta * np.sum(wt * self.k2 * np.abs(psi_h)**2) if not p.electrostatic else 0.0
        E_ine = 0.5 * p.hat_mu * np.sum(wt * np.abs(j_h)**2) if not p.electrostatic else 0.0
        E_n   = 0.5 * np.sum(wt * np.abs(n_h)**2)
        E_T   = 0.75 * np.sum(wt * np.abs(T_h)**2)
        E_q   = 0.5 * self.mq * np.sum(wt * np.abs(q_h)**2)
        E_zf_kin = 0.5 * self.pnorm * np.sum(self.k2[:, 0] * np.abs(phi_h[:, 0])**2)
        E_zf_mag = 0.5 * p.hat_beta * self.pnorm * np.sum(self.k2[:, 0] * np.abs(psi_h[:, 0])**2) if not p.electrostatic else 0.0
        E_zf_T   = 0.75 * self.pnorm * np.sum(np.abs(T_h[:, 0])**2)
        # Exact collisional dissipation D_coll = <r11*j^2 + 2*r12*j*q + r22*q^2> >= 0
        D_coll = np.sum(wt * (self.r11 * np.abs(j_h)**2 + 2.0 * self.r12 * (j_h * np.conj(q_h)).real + self.r22 * np.abs(q_h)**2))
        # Exact viscous/diffusive + hyperdiffusion dissipation
        d_op = p.D2 * self.k2 + p.nu4 * self.k4
        d_op_psi = p.D2_psi * self.k2 + p.nu4_psi * self.k4
        D_hyp = (
            np.sum(wt * d_op * self.k2 * np.abs(phi_h)**2)
            + (np.sum(wt * d_op_psi * self.ohm_denom * self.k2 * np.abs(psi_h)**2) if not p.electrostatic else 0.0)
            + np.sum(wt * d_op * np.abs(n_h)**2)
            + 1.5 * np.sum(wt * d_op * np.abs(T_h)**2)
            + self.mq * np.sum(wt * d_op * np.abs(q_h)**2)
        )
        if p.drag_zf > 0.0:
            D_hyp += p.drag_zf * self.pnorm * np.sum(self.k2[:, 0] * np.abs(phi_h[:, 0])**2)
        return {
            'E_tot': float(E_kin + E_mag + E_ine + E_n + E_T + E_q),
            'E_kin': float(E_kin), 'E_mag': float(E_mag), 'E_ine': float(E_ine),
            'E_n': float(E_n), 'E_T': float(E_T), 'E_q': float(E_q),
            'E_zf_kin': float(E_zf_kin), 'E_zf_mag': float(E_zf_mag), 'E_zf_T': float(E_zf_T),
            'D_coll': float(D_coll), 'D_hyp': float(D_hyp),
        }

    def diagnostics(self, st) -> Dict[str, float]:
        p = self.p
        w_h, psi_h, n_h, T_h, q_h = st
        phi_h = -self.inv_k2 * w_h
        j_h = self.k2 * psi_h if not p.electrostatic else np.zeros_like(psi_h)
        # Turbulent (k_y != 0) parts
        def turb(a):
            b = a.copy(); b[:, 0] = 0.0; return b
        phi_t, psi_t, j_t, n_t, T_t, q_t, w_t = map(turb, (phi_h, psi_h, j_h, n_h, T_h, q_h, w_h))
        vx = -self._ir(self.iky * phi_t)
        bx = p.hat_beta * self._ir(self.iky * psi_t) if not p.electrostatic else np.zeros_like(vx)
        Te = self._ir(T_t)
        ne = self._ir(n_t)
        qr = self._ir(q_t)
        jr = self._ir(j_t)

        Gam_es = float(np.mean(vx * ne))
        Qe_es  = float(1.5 * np.mean(vx * Te))
        if p.electrostatic:
            Gam_em = Qe_em_cond = Qe_em_conv = 0.0
        else:
            Gam_em     = float(-np.mean(bx * jr))
            Qe_em_cond = float(np.mean(bx * qr))
            Qe_em_conv = float(-np.mean(bx * jr))
        Qe_em = Qe_em_cond + Qe_em_conv

        # Exact zonal-flow Reynolds & Maxwell energy transfers (into k_y = 0 phi_0):
        # 0.5*d_t<(d_x phi_0)^2> = <phi_0 * (-[phi_t, w_t] - hat_beta*[psi_t, j_t])>
        # Check sign: gp_j = ... - hb*[psi, j], so Maxwell stress on Omega is -hb*[psi, j]
        phi0_h = np.zeros_like(phi_h); phi0_h[:, 0] = phi_h[:, 0]
        phi0 = self._ir(phi0_h)
        rey_r = -(self._ir(self.ikx * phi_t) * self._ir(self.iky * w_t) - self._ir(self.iky * phi_t) * self._ir(self.ikx * w_t))
        T_rey = float(np.mean(phi0 * rey_r))
        rey_zonal_rms = float(np.sqrt(np.mean(np.mean(rey_r, axis=1)**2)))
        if p.electrostatic:
            T_max = 0.0; max_zonal_rms = 0.0
        else:
            max_r = -p.hat_beta * (self._ir(self.ikx * psi_t) * self._ir(self.iky * j_t) - self._ir(self.iky * psi_t) * self._ir(self.ikx * j_t))
            T_max = float(np.mean(phi0 * max_r))
            max_zonal_rms = float(np.sqrt(np.mean(np.mean(max_r, axis=1)**2)))

        # Parity indicators at rational surfaces x = 0, Lx/2
        phi_r = self._ir(phi_t); psi_r = self._ir(psi_t)
        ir = np.array([0, p.Nx // 2])
        phi_rms = float(np.sqrt(np.mean(phi_r**2)))
        psi_rms = float(np.sqrt(np.mean(psi_r**2)))
        phi_rat = float(np.sqrt(np.mean(phi_r[ir, :]**2))) / max(phi_rms, 1e-30)
        psi_rat = float(np.sqrt(np.mean(psi_r[ir, :]**2))) / max(psi_rms, 1e-30)
        # Zonal Te flattening ratio: rms(d_x Te_0) / kTe
        T0_h = np.zeros_like(T_h); T0_h[:, 0] = T_h[:, 0]
        dT0 = self._ir(self.ikx * T0_h)
        flat_T = float(np.sqrt(np.mean(dT0**2)) / max(p.kTe, 1e-12))

        ep = self.energy_and_power(st)
        P_drive = p.kn * (Gam_es + Gam_em) + p.kTe * (Qe_es + Qe_em)
        # Spectral centroid of Qe_es and Qe_em in ky
        wt_ky = self.pwt[0, 1:] * self.pnorm
        ky_arr = self.ky[0, 1:]
        Qe_es_ky = 1.5 * wt_ky * np.sum(((-self.iky[:, 1:] * phi_t[:, 1:]) * np.conj(T_t[:, 1:])).real, axis=0)
        Qe_em_ky = wt_ky * p.hat_beta * np.sum((((self.iky[:, 1:] * psi_t[:, 1:]) * np.conj(q_t[:, 1:] - j_t[:, 1:])).real), axis=0) if not p.electrostatic else np.zeros_like(ky_arr)
        ky_es_mean = float(np.sum(ky_arr * np.maximum(Qe_es_ky, 0)) / max(np.sum(np.maximum(Qe_es_ky, 0)), 1e-30))
        ky_em_mean = float(np.sum(ky_arr * np.maximum(Qe_em_ky, 0)) / max(np.sum(np.maximum(Qe_em_ky, 0)), 1e-30))
        return {
            'Qe_es': Qe_es, 'Qe_em': Qe_em, 'Qe_em_cond': Qe_em_cond, 'Qe_em_conv': Qe_em_conv,
            'Qe_tot': Qe_es + Qe_em,
            'Gam_es': Gam_es, 'Gam_em': Gam_em, 'Gam_tot': Gam_es + Gam_em,
            'P_drive': float(P_drive),
            'T_rey': T_rey, 'T_max': T_max,
            'r_MR_rms': max_zonal_rms / max(rey_zonal_rms, 1e-30),
            'r_MR_trans': abs(T_max) / max(abs(T_rey), 1e-30),
            'phi_rms': phi_rms, 'psi_rms': psi_rms, 'bx_rms': float(np.sqrt(np.mean(bx**2))),
            'phi_rat': phi_rat, 'psi_rat': psi_rat,
            'flat_T': flat_T,
            'ky_es_mean': ky_es_mean, 'ky_em_mean': ky_em_mean,
            **ep,
        }

    def step_rk4(self, st, dt: float):
        k1 = self.rhs(st)
        k2 = self.rhs(st + 0.5 * dt * k1)
        k3 = self.rhs(st + 0.5 * dt * k2)
        k4 = self.rhs(st + dt * k3)
        return self.apply_turnoffs(st + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4))

    def max_vel(self, st) -> float:
        w_h, psi_h, _, _, _ = st
        phi_h = -self.inv_k2 * w_h
        vx = -self._ir(self.iky * phi_h)
        vy = self._ir(self.ikx * phi_h) + self.vE0
        umax = float(np.max(np.abs(vx)) + np.max(np.abs(vy)))
        if not self.p.electrostatic:
            bx = self.p.hat_beta * self._ir(self.iky * psi_h)
            by = -self.p.hat_beta * self._ir(self.ikx * psi_h) + self.B0y
            # Alfven-scaled magnetic advection speed (v_A ~ 1/sqrt(hat_beta) or thermal v_T ~ 1/sqrt(mq))
            v_th = 1.0 / np.sqrt(max(self.mq, 1e-4))
            bmax = float(np.max(np.abs(bx)) + np.max(np.abs(by)))
            umax = max(umax, v_th * bmax)
        return max(umax, 1e-6)

    def run_steady(self, t_end: float = 50.0, t_avg: float = 25.0, dt_max: float = 0.02, cfl: float = 0.3,
                   seed: int = 1, amp: float = 1e-2, diag_interval: float = 0.5, verbose: bool = False,
                   dt_floor: float = 1e-3, max_steps: int = 18000, wall_limit_s: float = 90.0) -> Dict:
        """Integrate to t_end with adaptive CFL RK4 and return time-averaged stats + block SE."""
        import time as _time
        _t0 = _time.time()
        p = self.p
        rng = np.random.default_rng(seed)
        st = np.zeros((5, p.Nx, p.Ny // 2 + 1), dtype=complex)
        for f in range(5):
            fh = np.fft.rfft2(rng.normal(size=(p.Nx, p.Ny)) * amp)
            fh *= ((self.k2 > 0) & (self.k2 <= 1.5))
            st[f] = fh
        st = self.apply_turnoffs(st)
        dx = p.Lx / p.Nx; dy = p.Ly / p.Ny; hmin = min(dx, dy)
        t = 0.0; next_diag = diag_interval; steps = 0; dt_min_seen = dt_max
        # Linear diffusive stability bound for RK4 (|lam|*dt <= 2.5)
        kxmax = (p.Nx // 3) * (2.0 * np.pi / p.Lx)
        kymax = (p.Ny // 3) * (2.0 * np.pi / p.Ly)
        k2max = kxmax**2 + kymax**2
        lam_diff = max(p.D2 * k2max + p.nu4 * k2max**2, p.D2_psi * k2max + p.nu4_psi * k2max**2, self.r11 / max(p.hat_mu, 1e-6), self.r22 / max(self.mq, 1e-6))
        dt_diff = 2.0 / max(lam_diff, 1e-6)
        dt_cap = min(dt_max, dt_diff)
        ts = []
        while t < t_end - 1e-12:
            if steps >= max_steps or (_time.time() - _t0) > wall_limit_s:
                return {'converged': False, 'reason': 'step_or_wall_limit', 't_stop': float(t), 'steps': steps, 'dt_min': float(dt_min_seen)}
            if steps % 5 == 0:
                um = self.max_vel(st)
                dt_cfl = cfl * hmin / um
                if dt_cfl < dt_floor:
                    return {'converged': False, 'reason': 'cfl_collapse', 't_stop': float(t), 'steps': steps, 'dt_min': float(dt_cfl), 'umax': float(um)}
                dt = min(dt_cap, dt_cfl)
                dt_min_seen = min(dt_min_seen, dt)
            if t + dt > t_end:
                dt = t_end - t
            st = self.step_rk4(st, dt)
            t += dt; steps += 1
            if not np.all(np.isfinite(st)):
                return {'converged': False, 'reason': 'nan_blowup', 't_stop': float(t), 'steps': steps}
            if t >= next_diag - 1e-12 or t >= t_end - 1e-12:
                d = self.diagnostics(st)
                d['t'] = float(t)
                ts.append(d)
                if d['E_tot'] > 1e6:
                    return {'converged': False, 'reason': 'energy_runaway', 't_stop': float(t), 'steps': steps, 'E_tot': float(d['E_tot'])}
                if verbose and len(ts) % max(1, int(round(t_end / (diag_interval * 6)))) == 0:
                    print(f"    t={t:5.1f} dt={dt:.4f} E={d['E_tot']:7.2f} Qe_es={d['Qe_es']:+6.2f} Qe_em={d['Qe_em']:+6.2f} rMR={d['r_MR_rms']:.2f} flat={d['flat_T']:.2f}", flush=True)
                next_diag += diag_interval
        # Compute averages over last t_avg window, split into 4 blocks for SE & half1/half2 stationarity check
        avg_rows = [r for r in ts if r['t'] >= t_end - t_avg - 1e-9]
        keys = ['Qe_es','Qe_em','Qe_em_cond','Qe_em_conv','Qe_tot','Gam_es','Gam_em','Gam_tot','P_drive','D_coll','D_hyp',
                'E_tot','E_kin','E_mag','E_n','E_T','E_q','E_zf_kin','E_zf_mag','E_zf_T',
                'T_rey','T_max','r_MR_rms','r_MR_trans','phi_rms','psi_rms','bx_rms','phi_rat','psi_rat','flat_T','ky_es_mean','ky_em_mean']
        stats = {}
        n_avg = len(avg_rows)
        n_blk = 4
        for k in keys:
            vals = np.array([r[k] for r in avg_rows])
            stats[k] = float(np.mean(vals))
            if n_avg >= n_blk * 2:
                bs = np.array_split(vals, n_blk)
                bmeans = np.array([np.mean(b) for b in bs])
                stats[k + '_se'] = float(np.std(bmeans, ddof=1) / np.sqrt(n_blk))
                mid = n_avg // 2
                stats[k + '_h1'] = float(np.mean(vals[:mid]))
                stats[k + '_h2'] = float(np.mean(vals[mid:]))
            else:
                stats[k + '_se'] = float(np.std(vals, ddof=1) / np.sqrt(max(n_avg, 1))) if n_avg > 1 else 0.0
        # Global power-balance closure error over steady window: |(P_drive - D_coll - D_hyp)| / P_drive
        p_mean = stats['P_drive']
        d_mean = stats['D_coll'] + stats['D_hyp']
        stats['power_bal_rel'] = float((p_mean - d_mean) / max(abs(p_mean), 1e-12))
        stats['zf_kin_frac'] = float(stats['E_zf_kin'] / max(stats['E_tot'], 1e-12))
        stats['zf_mag_frac'] = float(stats['E_zf_mag'] / max(stats['E_tot'], 1e-12))
        stats['flutter_frac'] = float(stats['Qe_em'] / max(abs(stats['Qe_tot']), 1e-12))
        return {'converged': True, 'steps': steps, 'dt_min': float(dt_min_seen), 'n_avg': n_avg, 'stats': stats, 'trace_tail': [{'t': r['t'], 'E_tot': r['E_tot'], 'Qe_es': r['Qe_es'], 'Qe_em': r['Qe_em']} for r in ts[-40:]]}

    def linear_eigenmodes(self, ky_val: float, n_harmonics: int = 20, top_k: int = 4) -> Dict:
        """Exact linear matrix eigenproblem in Fourier harmonics m in [-M, M] (k_x = m*k0)."""
        p = self.p
        M = n_harmonics
        ms = np.arange(-M, M + 1)
        N = len(ms)
        kxs = ms * self.k0
        k2s = kxs**2 + ky_val**2
        B0 = np.zeros((N, N), dtype=complex)
        V0 = np.zeros((N, N), dtype=complex)
        for i in range(N):
            if i - 1 >= 0:
                B0[i, i - 1] = 0.5 * p.s0 * ky_val
                V0[i, i - 1] = 0.5 * p.VE * ky_val
            if i + 1 < N:
                B0[i, i + 1] = -0.5 * p.s0 * ky_val
                V0[i, i + 1] = -0.5 * p.VE * ky_val
        I = np.eye(N); K2 = np.diag(k2s); K4 = np.diag(k2s**2)
        ohm = np.diag(p.hat_beta + p.hat_mu * k2s)
        B = np.zeros((5*N, 5*N), dtype=complex)
        A = np.zeros((5*N, 5*N), dtype=complex)
        op, os_, on, oT, oq = 0, N, 2*N, 3*N, 4*N
        # (0) -K2 dt phi = B0*K2*psi - i*ky*kB*(n+Te) + (D2*K2 + nu4*K4)*K2*phi + V0*K2*phi - k0^2*V0*phi
        D_lin = p.D2 * K2 + p.nu4 * K4
        D_lin_psi = p.D2_psi * K2 + p.nu4_psi * K4
        B[op:os_, op:os_] = -K2
        A[op:os_, op:os_] = (D_lin @ K2) + V0 @ K2 - (self.k0**2) * V0
        if not p.electrostatic:
            A[op:os_, os_:on] = B0 @ K2
        A[op:os_, on:oT] = -1j * ky_val * p.kB * I
        A[op:os_, oT:oq] = -1j * ky_val * p.kB * I
        # (1) ohm dt psi = B0*(n+Te-phi) - i*ky*hb*(kn+kTe)*psi - r11*K2*psi - r12*q - D_lin_psi*ohm*psi - hm*V0*K2*psi - hb*V0*psi
        if p.electrostatic:
            B[os_:on, os_:on] = I; A[os_:on, os_:on] = -50.0 * I
        else:
            B[os_:on, os_:on] = ohm
            A[os_:on, op:os_] = -B0
            A[os_:on, os_:on] = -1j * ky_val * p.hat_beta * (p.kn + p.kTe) * I - self.r11 * K2 - (D_lin_psi @ ohm) - p.hat_mu * (V0 @ K2) - p.hat_beta * V0
            A[os_:on, on:oT] = B0
            A[os_:on, oT:oq] = B0
            A[os_:on, oq:5*N] = -self.r12 * I
        # (2) dt n
        B[on:oT, on:oT] = I
        A[on:oT, op:os_] = -1j * ky_val * (p.kn - p.kB) * I
        if not p.electrostatic:
            A[on:oT, os_:on] = B0 @ K2
        A[on:oT, on:oT] = -1j * ky_val * p.kB * I - D_lin - V0
        A[on:oT, oT:oq] = -1j * ky_val * p.kB * I
        # (3) 1.5 dt Te
        B[oT:oq, oT:oq] = 1.5 * I
        A[oT:oq, op:os_] = -1j * ky_val * (1.5 * p.kTe - p.kB) * I
        if not p.electrostatic:
            A[oT:oq, os_:on] = B0 @ K2
        A[oT:oq, on:oT] = -1j * ky_val * p.kB * I
        A[oT:oq, oT:oq] = -1j * ky_val * p.kB * I - 1.5 * D_lin - 1.5 * V0
        A[oT:oq, oq:5*N] = -B0
        # (4) mq dt q = -B0*Te + i*ky*hb*kTe*psi - r12*K2*psi - r22*q - mq*D_lin*q - mq*V0*q
        B[oq:5*N, oq:5*N] = self.mq * I
        A[oq:5*N, oT:oq] = -B0
        if not p.electrostatic:
            A[oq:5*N, os_:on] = 1j * ky_val * p.hat_beta * p.kTe * I - self.r12 * K2
        A[oq:5*N, oq:5*N] = -self.r22 * I - self.mq * D_lin - self.mq * V0

        ev, vec = np.linalg.eig(np.linalg.solve(B, A))
        order = np.argsort(-ev.real)
        xs = np.linspace(0, p.Lx, 128, endpoint=False)
        E = np.exp(1j * np.outer(xs, kxs))
        modes = []
        for idx in order[:top_k]:
            v = vec[:, idx]
            ph, ps, nn, tt, qq = v[op:os_], v[os_:on], v[on:oT], v[oT:oq], v[oq:5*N]
            phi_x = E @ ph; psi_x = E @ ps
            p0 = max(abs(phi_x[0]), abs(phi_x[64])) / max(np.max(np.abs(phi_x)), 1e-30)
            s0r = max(abs(psi_x[0]), abs(psi_x[64])) / max(np.max(np.abs(psi_x)), 1e-30)
            nphi2 = max(float(np.sum(np.abs(ph)**2)), 1e-30)
            npsi2 = max(float(np.sum(np.abs(ps)**2)), 1e-30)
            # Normalized QL weights per unit <|phi|^2> and per unit <|bx|^2>
            bx_hat = 1j * ky_val * p.hat_beta * ps
            nbx2 = max(float(np.sum(np.abs(bx_hat)**2)), 1e-30)
            w_Qe_es_phi = 1.5 * ky_val * float(np.sum((ph * np.conj(tt)).imag)) / nphi2
            w_Gam_es_phi = ky_val * float(np.sum((ph * np.conj(nn)).imag)) / nphi2
            w_Qe_em_bx = float(np.sum((bx_hat * np.conj(qq - k2s * ps)).real)) / nbx2
            w_Qe_em_phi = float(np.sum((bx_hat * np.conj(qq - k2s * ps)).real)) / nphi2
            k2_phi = float(np.sum(k2s * np.abs(ph)**2)) / nphi2
            k2_psi = float(np.sum(k2s * np.abs(ps)**2)) / npsi2
            mtype = 'MTM' if (s0r > 1.5 * p0 and np.sqrt(nbx2 / nphi2) > 0.5) else 'KBM'
            modes.append({
                'gamma': float(ev[idx].real), 'omega': float(-ev[idx].imag),
                'mode_type': mtype, 'phi_rat': float(p0), 'psi_rat': float(s0r),
                'bx_over_phi': float(np.sqrt(nbx2 / nphi2)),
                'w_Qe_es_phi': w_Qe_es_phi, 'w_Gam_es_phi': w_Gam_es_phi,
                'w_Qe_em_bx': w_Qe_em_bx, 'w_Qe_em_phi': w_Qe_em_phi,
                'k2_phi': k2_phi, 'k2_psi': k2_psi,
            })
        return {'ky': ky_val, 'modes': modes}
