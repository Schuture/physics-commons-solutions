#!/usr/bin/env python3
"""
PC-005921 Part 2: Illustrative 2D & 3D Pseudospectral Nonlinear Simulations of
Sub-Ion Reduced Fluid Equations with Electron Inertia (KREHM and Cold-Electron
Compressible EMHD with delta-B_parallel Electron Inertia).

Governing exact free-energy- and generalized-helicity-conserving reduced system:
  (1 / rho_eff^2) [ d_t (Phi_tilde - alpha_beta d_e^2 nabla_perp^2 Phi_tilde)
                    - alpha_beta d_e^2 {Phi_tilde, nabla_perp^2 Phi_tilde} ]
      + {Psi, nabla_perp^2 Psi} + v_A d_z nabla_perp^2 Psi
      = -D_Phi (Phi_tilde - alpha_beta d_e^2 nabla_perp^2 Phi_tilde) / rho_eff^2
  d_t (Psi - d_e^2 nabla_perp^2 Psi) + {Phi_tilde, Psi} - c_in d_e^2 {Phi_tilde, nabla_perp^2 Psi}
      = v_A d_z Phi_tilde - D_Psi Psi

where alpha_beta = rho_eff^2 / d_i^2 = (beta_i + beta_e) / (2 + beta_i + beta_e) in [0, 1].
- alpha_beta = 0, c_in = 1/(1+tau^{-1}): ultra-low-beta KREHM limit.
- alpha_beta in (0, 1], c_in = 1: cold-electron (beta_e << alpha_beta^(1/2) Lambda)
  compressible finite-beta_i EMHD system retaining delta-B_parallel electron inertia.

Exact nonlinear inviscid invariants (verified to < 1e-12 in Validation Suite):
  W_ext = (1/2) < Phi_tilde^2 / rho_eff^2 + (alpha_beta d_e^2 / rho_eff^2) |nabla_perp Phi_tilde|^2
                  + |nabla_perp Psi|^2 + d_e^2 |nabla_perp^2 Psi|^2 >
  H_ext = < (Phi_tilde - alpha_beta d_e^2 nabla_perp^2 Phi_tilde) * (Psi - d_e^2 nabla_perp^2 Psi) >
          (exact for any c_in when alpha_beta = 0, and for c_in = 1 when alpha_beta > 0).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 part2_nonlinear_turbulence.py
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 part2_nonlinear_turbulence.py --fast
"""

import os
import sys
import json
import time
import argparse
import numpy as np
import torch
from scipy import ndimage

N_THREADS = int(os.environ.get("OMP_NUM_THREADS", "2"))
torch.set_num_threads(N_THREADS)


# ---------------------------------------------------------------------------
# 1. Double-Precision Batched-FFT Pseudospectral 2D & 3D Solver (IF-RK4)
# ---------------------------------------------------------------------------
class SubIonERMHD:
    def __init__(
        self,
        Nx,
        Ny,
        Nz=1,
        Lx=2.0 * np.pi,
        Ly=2.0 * np.pi,
        Lz=2.0 * np.pi,
        rho_eff=1.0,
        de=0.04,
        tau=1.0,
        alpha_beta=0.0,
        c_in=None,
        vA=1.0,
        nu_hyper=0.0,
        p_hyper=4,
        nu_H=0.0,
        alpha_H=2,
        nu_z=0.0,
        p_z=2,
        eq_inertia=True,
        freeze_eq_mode=False,
    ):
        self.Nx = int(Nx)
        self.Ny = int(Ny)
        self.Nz = int(Nz)
        self.is_3d = self.Nz > 1
        self.Lx = float(Lx)
        self.Ly = float(Ly)
        self.Lz = float(Lz)
        self.rho_eff = float(rho_eff)
        self.rho_eff_sq = float(rho_eff) ** 2
        self.de = float(de)
        self.de2 = float(de) ** 2
        self.tau = float(tau)
        self.alpha_beta = float(alpha_beta)
        self.ab_de2 = self.alpha_beta * self.de2
        if not eq_inertia:
            self.c_in = 0.0
        elif c_in is not None:
            self.c_in = float(c_in)
        else:
            self.c_in = 1.0 / (1.0 + 1.0 / tau)
        self.vA = float(vA)
        self.nu_hyper = float(nu_hyper)
        self.p_hyper = int(p_hyper)
        self.nu_H = float(nu_H)
        self.alpha_H = int(alpha_H)
        self.nu_z = float(nu_z)
        self.p_z = int(p_z)

        kx_1d = 2.0 * np.pi * torch.fft.fftfreq(self.Nx, d=self.Lx / self.Nx, dtype=torch.float64)
        if self.is_3d:
            ky_1d = 2.0 * np.pi * torch.fft.fftfreq(self.Ny, d=self.Ly / self.Ny, dtype=torch.float64)
            kz_1d = 2.0 * np.pi * torch.fft.rfftfreq(self.Nz, d=self.Lz / self.Nz, dtype=torch.float64)
            self.kx = kx_1d[:, None, None]
            self.ky = ky_1d[None, :, None]
            self.kz = kz_1d[None, None, :]
            self.kp2 = self.kx**2 + self.ky**2
            kx_cut = (2.0 * np.pi / self.Lx) * (self.Nx / 3.0)
            ky_cut = (2.0 * np.pi / self.Ly) * (self.Ny / 3.0)
            kz_cut = (2.0 * np.pi / self.Lz) * (self.Nz / 3.0)
            self.mask = (
                (torch.abs(self.kx) < kx_cut)
                & (torch.abs(self.ky) < ky_cut)
                & (torch.abs(self.kz) < kz_cut)
            ).to(torch.float64)
            self.n_real = self.Nx * self.Ny * self.Nz
            w = torch.full(kz_1d.shape, 2.0, dtype=torch.float64)
            w[0] = 1.0
            if self.Nz % 2 == 0:
                w[-1] = 1.0
            self.w = w[None, None, :] / (self.n_real**2)
            self.fft_dims = (-3, -2, -1)
            self.fft_s = (self.Nx, self.Ny, self.Nz)
        else:
            ky_1d = 2.0 * np.pi * torch.fft.rfftfreq(self.Ny, d=self.Ly / self.Ny, dtype=torch.float64)
            self.kx = kx_1d[:, None]
            self.ky = ky_1d[None, :]
            self.kz = None
            self.kp2 = self.kx**2 + self.ky**2
            kx_cut = (2.0 * np.pi / self.Lx) * (self.Nx / 3.0)
            ky_cut = (2.0 * np.pi / self.Ly) * (self.Ny / 3.0)
            self.mask = ((torch.abs(self.kx) < kx_cut) & (torch.abs(self.ky) < ky_cut)).to(torch.float64)
            self.n_real = self.Nx * self.Ny
            w = torch.full(ky_1d.shape, 2.0, dtype=torch.float64)
            w[0] = 1.0
            if self.Ny % 2 == 0:
                w[-1] = 1.0
            self.w = w[None, :] / (self.n_real**2)
            self.fft_dims = (-2, -1)
            self.fft_s = (self.Nx, self.Ny)

        self.kp = torch.sqrt(self.kp2)
        self.ikx = 1j * self.kx
        self.iky = 1j * self.ky
        self.ikz = (1j * self.kz) if self.is_3d else None
        self.one_p = 1.0 + self.de2 * self.kp2
        self.inv_one_p = 1.0 / self.one_p
        self.one_p_phi = 1.0 + self.ab_de2 * self.kp2
        self.inv_one_p_phi = 1.0 / self.one_p_phi

        D_perp = self.nu_hyper * (self.kp2**self.p_hyper)
        D_z = (self.nu_z * ((self.kz**2) ** self.p_z)) if self.is_3d else 0.0
        self.D_phie = D_perp + D_z
        self.D_psie = (D_perp + self.nu_H * (self.kp2**self.alpha_H)) * self.inv_one_p + D_z
        if freeze_eq_mode and not self.is_3d:
            self.D_psie[1, 0] = 0.0
            self.D_psie[-1, 0] = 0.0

    def rfft(self, a):
        return torch.fft.rfftn(a, dim=self.fft_dims)

    def irfft(self, a):
        return torch.fft.irfftn(a, s=self.fft_s, dim=self.fft_dims)

    def rhs(self, phie_k, psie_k):
        phi_k = phie_k * self.inv_one_p_phi
        psi_k = psie_k * self.inv_one_p
        j_k = -self.kp2 * psi_k

        if self.ab_de2 != 0.0:
            wphi_k = -self.kp2 * phi_k
            g = torch.fft.irfftn(
                torch.stack(
                    [
                        self.ikx * psi_k,
                        self.iky * psi_k,
                        self.ikx * j_k,
                        self.iky * j_k,
                        self.ikx * phi_k,
                        self.iky * phi_k,
                        self.ikx * wphi_k,
                        self.iky * wphi_k,
                    ],
                    dim=0,
                ),
                s=self.fft_s,
                dim=self.fft_dims,
            )
            pb1 = g[0] * g[3] - g[1] * g[2]
            pb_phi_in = g[4] * g[7] - g[5] * g[6]  # {Phi, nabla^2 Phi}
            if self.c_in != 0.0 and self.de2 != 0.0:
                cd = self.c_in * self.de2
                pb2 = g[4] * (g[1] - cd * g[3]) - g[5] * (g[0] - cd * g[2])
            else:
                pb2 = g[4] * g[1] - g[5] * g[0]
            # Combine pb1 - (ab_de2 / rho_eff_sq) * pb_phi_in into one rfft!
            pb_phi_tot = pb1 - (self.ab_de2 / self.rho_eff_sq) * pb_phi_in
        else:
            g = torch.fft.irfftn(
                torch.stack(
                    [
                        self.ikx * psi_k,
                        self.iky * psi_k,
                        self.ikx * j_k,
                        self.iky * j_k,
                        self.ikx * phi_k,
                        self.iky * phi_k,
                    ],
                    dim=0,
                ),
                s=self.fft_s,
                dim=self.fft_dims,
            )
            pb_phi_tot = g[0] * g[3] - g[1] * g[2]
            if self.c_in != 0.0 and self.de2 != 0.0:
                cd = self.c_in * self.de2
                pb2 = g[4] * (g[1] - cd * g[3]) - g[5] * (g[0] - cd * g[2])
            else:
                pb2 = g[4] * g[1] - g[5] * g[0]

        pbs = torch.fft.rfftn(torch.stack([pb_phi_tot, pb2], dim=0), dim=self.fft_dims) * self.mask
        if self.is_3d:
            rhs_phie = -self.rho_eff_sq * (pbs[0] + self.vA * self.ikz * j_k)
            rhs_psie = -pbs[1] + self.vA * self.ikz * phi_k
        else:
            rhs_phie = -self.rho_eff_sq * pbs[0]
            rhs_psie = -pbs[1]
        return rhs_phie * self.mask, rhs_psie * self.mask

    def step_ifrk4(self, phie_k, psie_k, dt):
        Ep_h = torch.exp(-0.5 * dt * self.D_phie)
        Es_h = torch.exp(-0.5 * dt * self.D_psie)
        Ep_f = Ep_h * Ep_h
        Es_f = Es_h * Es_h

        k1p, k1s = self.rhs(phie_k, psie_k)
        k2p, k2s = self.rhs((phie_k + 0.5 * dt * k1p) * Ep_h, (psie_k + 0.5 * dt * k1s) * Es_h)
        k3p, k3s = self.rhs(phie_k * Ep_h + 0.5 * dt * k2p, psie_k * Es_h + 0.5 * dt * k2s)
        k4p, k4s = self.rhs(phie_k * Ep_f + dt * k3p * Ep_h, psie_k * Es_f + dt * k3s * Es_h)

        pn = (phie_k * Ep_f + (dt / 6.0) * (k1p * Ep_f + 2.0 * (k2p + k3p) * Ep_h + k4p)) * self.mask
        sn = (psie_k * Es_f + (dt / 6.0) * (k1s * Es_f + 2.0 * (k2s + k3s) * Es_h + k4s)) * self.mask
        return pn, sn

    def cfl_dt(self, phie_k, psie_k, cfl=1.35):
        phi_k = phie_k * self.inv_one_p_phi
        psi_k = psie_k * self.inv_one_p
        g = torch.fft.irfftn(
            torch.stack([self.iky * psi_k, -self.ikx * psi_k, self.iky * phi_k, -self.ikx * phi_k], dim=0),
            s=self.fft_s,
            dim=self.fft_dims,
        )
        b_max = float(torch.max(torch.hypot(g[0], g[1])))
        u_max = float(torch.max(torch.hypot(g[2], g[3])))
        k_cut = (2.0 * np.pi / self.Lx) * (self.Nx / 3.0)
        if self.nu_hyper > 0.0:
            k_damp = (1200.0 / self.nu_hyper) ** (1.0 / (2.0 * self.p_hyper))
            k_eff = min(k_cut, max(k_damp, 64.0))
        else:
            k_eff = k_cut
        w_kaw = k_eff * self.rho_eff / np.sqrt((1.0 + (k_eff * self.de) ** 2) * (1.0 + self.ab_de2 * (k_eff**2)))
        w_max = max(k_eff * u_max, k_eff * b_max * w_kaw, 1.0)
        if self.is_3d:
            kz_eff = (2.0 * np.pi / self.Lz) * (self.Nz / 3.0)
            w_max = max(w_max, kz_eff * self.vA * w_kaw)
        return float(cfl / w_max)

    def invariants(self, phie_k, psie_k):
        phi_k = phie_k * self.inv_one_p_phi
        psi_k = psie_k * self.inv_one_p
        W_phi = 0.5 * float(torch.sum(self.w * (torch.abs(phi_k) ** 2)) / self.rho_eff_sq)
        W_ep = 0.5 * float(torch.sum(self.w * (self.ab_de2 / self.rho_eff_sq) * self.kp2 * (torch.abs(phi_k) ** 2)))
        W_B = 0.5 * float(torch.sum(self.w * self.kp2 * (torch.abs(psi_k) ** 2)))
        W_e = 0.5 * float(torch.sum(self.w * self.de2 * (self.kp2**2) * (torch.abs(psi_k) ** 2)))
        H = float(torch.sum(self.w * torch.real(torch.conj(phie_k) * psie_k)))
        J_rms = float(torch.sqrt(torch.sum(self.w * (self.kp2**2) * (torch.abs(psi_k) ** 2))))
        j2_w = self.w * (self.kp2**2) * (torch.abs(psi_k) ** 2)
        kx2_j = float(torch.sum((self.kx**2) * j2_w))
        ky2_j = float(torch.sum((self.ky**2) * j2_w))
        A_spec = float(np.sqrt(max(kx2_j, 1e-30) / max(ky2_j, 1e-30)))
        return {
            "W": W_phi + W_ep + W_B + W_e,
            "W_phi": W_phi,
            "W_e_perp": W_ep,
            "W_phi_tot": W_phi + W_ep,
            "W_B": W_B,
            "W_e": W_e,
            "H": H,
            "J_rms": J_rms,
            "A_spec": A_spec,
        }

    def diagnostics(self, phie_k, psie_k, k_sheet=6):
        phi_k = phie_k * self.inv_one_p_phi
        psi_k = psie_k * self.inv_one_p
        j_k = -self.kp2 * psi_k

        if self.ab_de2 != 0.0:
            wphi_k = -self.kp2 * phi_k
            g = torch.fft.irfftn(
                torch.stack(
                    [
                        self.ikx * psi_k,
                        self.iky * psi_k,
                        self.ikx * j_k,
                        self.iky * j_k,
                        self.ikx * phi_k,
                        self.iky * phi_k,
                        self.ikx * wphi_k,
                        self.iky * wphi_k,
                    ],
                    dim=0,
                ),
                s=self.fft_s,
                dim=self.fft_dims,
            )
            pb1 = g[0] * g[3] - g[1] * g[2]
            pb_phi_in = g[4] * g[7] - g[5] * g[6]
            pb_phi_tot = pb1 - (self.ab_de2 / self.rho_eff_sq) * pb_phi_in
        else:
            g = torch.fft.irfftn(
                torch.stack(
                    [
                        self.ikx * psi_k,
                        self.iky * psi_k,
                        self.ikx * j_k,
                        self.iky * j_k,
                        self.ikx * phi_k,
                        self.iky * phi_k,
                    ],
                    dim=0,
                ),
                s=self.fft_s,
                dim=self.fft_dims,
            )
            pb_phi_tot = g[0] * g[3] - g[1] * g[2]

        if self.c_in != 0.0 and self.de2 != 0.0:
            cd = self.c_in * self.de2
            pb2 = g[4] * (g[1] - cd * g[3]) - g[5] * (g[0] - cd * g[2])
        else:
            pb2 = g[4] * g[1] - g[5] * g[0]

        pbs = torch.fft.rfftn(torch.stack([pb_phi_tot, pb2], dim=0), dim=self.fft_dims) * self.mask

        t_phi_m = self.w * torch.real(torch.conj(phi_k) * pbs[0])
        t_B_m = self.w * torch.real(torch.conj(-j_k) * pbs[1])
        t_tot_m = t_phi_m + t_B_m
        t_H_m = self.w * torch.real(
            torch.conj(psie_k) * (self.rho_eff_sq * pbs[0]) + torch.conj(phie_k) * pbs[1]
        )
        zero_sum_err = float(
            torch.abs(torch.sum(t_tot_m)) / max(float(torch.sum(torch.abs(t_tot_m))), 1e-30)
        )

        eB_m = 0.5 * self.w * self.kp2 * (torch.abs(psi_k) ** 2)
        ePhi_m = 0.5 * self.w * (torch.abs(phi_k) ** 2) * self.one_p_phi / self.rho_eff_sq
        eE_m = 0.5 * self.w * self.de2 * (self.kp2**2) * (torch.abs(psi_k) ** 2)

        if self.is_3d:
            eB_2d = torch.sum(eB_m, dim=2).numpy()
            ePhi_2d = torch.sum(ePhi_m, dim=2).numpy()
            eE_2d = torch.sum(eE_m, dim=2).numpy()
            t_tot_2d = torch.sum(t_tot_m, dim=2).numpy()
            t_B_2d = torch.sum(t_B_m, dim=2).numpy()
            t_phi_2d = torch.sum(t_phi_m, dim=2).numpy()
            t_H_2d = torch.sum(t_H_m, dim=2).numpy()
            kz2_eB_2d = torch.sum((self.kz**2) * eB_m, dim=2).numpy()
            kp_2d = self.kp[:, :, 0].numpy()
            kp2_2d = self.kp2[:, :, 0].numpy()
        else:
            eB_2d = eB_m.numpy()
            ePhi_2d = ePhi_m.numpy()
            eE_2d = eE_m.numpy()
            t_tot_2d = t_tot_m.numpy()
            t_B_2d = t_B_m.numpy()
            t_phi_2d = t_phi_m.numpy()
            t_H_2d = t_H_m.numpy()
            kp_2d = self.kp.numpy()
            kp2_2d = self.kp2.numpy()

        k_max_int = int(min(self.Nx, self.Ny) // 3)
        k_bins = np.arange(1, k_max_int + 1)
        k_idx = np.rint(kp_2d).astype(np.int32)
        valid = (k_idx >= 1) & (k_idx <= k_max_int)
        ki = k_idx[valid]

        E_B = np.bincount(ki, weights=eB_2d[valid], minlength=k_max_int + 1)[1:]
        E_Phi = np.bincount(ki, weights=ePhi_2d[valid], minlength=k_max_int + 1)[1:]
        E_e = np.bincount(ki, weights=eE_2d[valid], minlength=k_max_int + 1)[1:]
        Pi_tot = np.cumsum(np.bincount(ki, weights=t_tot_2d[valid], minlength=k_max_int + 1)[1:])
        Pi_B = np.cumsum(np.bincount(ki, weights=t_B_2d[valid], minlength=k_max_int + 1)[1:])
        Pi_Phi = np.cumsum(np.bincount(ki, weights=t_phi_2d[valid], minlength=k_max_int + 1)[1:])
        Pi_H = np.cumsum(np.bincount(ki, weights=t_H_2d[valid], minlength=k_max_int + 1)[1:])

        K_grid = [K for K in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0, 48.0] if K < k_max_int * 0.85]
        aluie = []
        for K in K_grid:
            ell = np.pi / K
            G2 = np.exp(-kp2_2d * (ell**2) / 12.0)
            aluie.append({
                "K": float(K), "ell": float(ell),
                "Pi_Gauss": float(np.sum(G2 * t_tot_2d)),
                "Pi_Gauss_B": float(np.sum(G2 * t_B_2d)),
            })

        J_full = self.irfft(j_k).numpy()
        J_m2 = float(np.mean(J_full**2))
        K_J_full = float(np.mean(J_full**4) / max(J_m2**2, 1e-30))
        f_gt2s_full = float(np.mean(np.abs(J_full) > 2.0 * np.sqrt(max(J_m2, 1e-30))))
        scale_interm = []
        for Kc in [4.0, 8.0, 16.0, 32.0, 48.0]:
            if Kc * 1.4 > k_max_int:
                continue
            bp = ((self.kp >= Kc / np.sqrt(2.0)) & (self.kp <= Kc * np.sqrt(2.0))).to(torch.float64)
            J_bp = self.irfft(j_k * bp).numpy()
            m2 = float(np.mean(J_bp**2))
            if m2 > 1e-30:
                kurt = float(np.mean(J_bp**4) / (m2 * m2))
                f2s = float(np.mean(np.abs(J_bp) > 2.0 * np.sqrt(m2)))
                scale_interm.append({
                    "Kc": float(Kc), "ell": float(np.pi / Kc),
                    "K_J": kurt, "f_eff_3_over_KJ": 3.0 / kurt, "f_gt2sigma": f2s,
                })

        J_2d = J_full[:, :, 0] if self.is_3d else J_full
        j_peak_ratio = float(np.max(np.abs(J_2d)) / max(np.sqrt(np.mean(J_2d**2)), 1e-30))
        th_use = 1.8 if j_peak_ratio >= 2.0 else 1.2
        geom = extract_sheet_geometry(J_2d, self.Lx, self.Ly, thresh_sigma=th_use)

        m_fwd = k_bins >= k_sheet
        m_inv = k_bins < k_sheet
        pi_fwd = float(np.max(Pi_tot[m_fwd])) if np.any(m_fwd) else 0.0
        pi_inv = float(max(0.0, -np.min(Pi_tot[m_inv]))) if np.any(m_inv) else 0.0
        pi_B_inv = float(max(0.0, -np.min(Pi_B[m_inv]))) if np.any(m_inv) else 0.0
        k_fwd_pk = float(k_bins[m_fwd][np.argmax(Pi_tot[m_fwd])]) if np.any(m_fwd) else 0.0
        k_inv_pk = float(k_bins[m_inv][np.argmin(Pi_tot[m_inv])]) if np.any(m_inv) else 0.0
        duality = {
            "Pi_fwd_max": pi_fwd, "k_fwd_peak": k_fwd_pk,
            "Pi_inv_max": pi_inv, "Pi_B_inv_max": pi_B_inv, "k_inv_peak": k_inv_pk,
            "F_inv_ratio": float(pi_inv / max(pi_fwd, 1e-30)),
        }

        out = {
            "invariants": self.invariants(phie_k, psie_k),
            "flux_zero_sum_err": zero_sum_err,
            "flux_duality": duality,
            "K_J_full": K_J_full,
            "f_eff_full": 3.0 / max(K_J_full, 1e-12),
            "f_gt2sigma_full": f_gt2s_full,
            "sheet_geometry": geom,
            "scale_intermittency": scale_interm,
            "aluie_gauss_flux": aluie,
            "spectra": {
                "k": k_bins.tolist(),
                "E_B": E_B.tolist(),
                "E_Phi": E_Phi.tolist(),
                "E_e": E_e.tolist(),
                "Pi_tot": Pi_tot.tolist(),
                "Pi_B": Pi_B.tolist(),
                "Pi_Phi": Pi_Phi.tolist(),
                "Pi_H": Pi_H.tolist(),
            },
        }
        if self.is_3d:
            num_kz2 = np.bincount(ki, weights=kz2_eB_2d[valid], minlength=k_max_int + 1)[1:]
            kz_rms = np.sqrt(np.maximum(num_kz2, 0.0) / np.maximum(E_B, 1e-30))
            out["anisotropy_3d"] = {"k": k_bins.tolist(), "kz_rms": kz_rms.tolist()}
        return out


def extract_sheet_geometry(J_2d, Lx, Ly, thresh_sigma=1.8):
    Nx, Ny = J_2d.shape
    dx = Lx / Nx
    dy = Ly / Ny
    J_rms = float(np.sqrt(np.mean(J_2d**2)))
    if J_rms < 1e-30:
        return {"n_sheets": 0, "mean_aspect": 1.0, "weighted_aspect": 1.0, "mean_thickness": 0.0}
    mask = np.abs(J_2d) > thresh_sigma * J_rms
    labeled, n_feat = ndimage.label(mask)
    if n_feat == 0:
        return {"n_sheets": 0, "mean_aspect": 1.0, "weighted_aspect": 1.0, "mean_thickness": 0.0}

    aspects, thicknesses, weights = [], [], []
    for lab in range(1, n_feat + 1):
        ix, iy = np.where(labeled == lab)
        if len(ix) < 10:
            continue
        x = ix * dx
        y = iy * dy
        wt = J_2d[ix, iy] ** 2
        wsum = float(np.sum(wt))
        cx = np.arctan2(np.sum(wt * np.sin(2.0 * np.pi * x / Lx)), np.sum(wt * np.cos(2.0 * np.pi * x / Lx))) * Lx / (2.0 * np.pi)
        cy = np.arctan2(np.sum(wt * np.sin(2.0 * np.pi * y / Ly)), np.sum(wt * np.cos(2.0 * np.pi * y / Ly))) * Ly / (2.0 * np.pi)
        rx = ((x - cx + 0.5 * Lx) % Lx) - 0.5 * Lx
        ry = ((y - cy + 0.5 * Ly) % Ly) - 0.5 * Ly
        cxx = float(np.sum(wt * rx * rx) / wsum) + (dx**2) / 12.0
        cyy = float(np.sum(wt * ry * ry) / wsum) + (dy**2) / 12.0
        cxy = float(np.sum(wt * rx * ry) / wsum)
        tr = cxx + cyy
        det = max(cxx * cyy - cxy * cxy, 1e-24)
        disc = np.sqrt(max(tr * tr - 4.0 * det, 0.0))
        lam1 = 0.5 * (tr + disc)
        lam2 = max(0.5 * (tr - disc), (min(dx, dy) ** 2) / 12.0)
        aspects.append(float(np.sqrt(lam1 / lam2)))
        thicknesses.append(float(2.0 * np.sqrt(lam2)))
        weights.append(wsum)

    if not aspects:
        return {"n_sheets": 0, "mean_aspect": 1.0, "weighted_aspect": 1.0, "mean_thickness": 0.0}
    aspects = np.array(aspects)
    thicknesses = np.array(thicknesses)
    weights = np.array(weights)
    return {
        "n_sheets": int(len(aspects)),
        "mean_aspect": float(np.mean(aspects)),
        "median_aspect": float(np.median(aspects)),
        "weighted_aspect": float(np.sum(weights * aspects) / np.sum(weights)),
        "mean_thickness": float(np.sum(weights * thicknesses) / np.sum(weights)),
    }


def fit_slope(k_arr, E_arr, k_lo, k_hi):
    k = np.asarray(k_arr, dtype=float)
    E = np.asarray(E_arr, dtype=float)
    m = (k >= k_lo) & (k <= k_hi) & (E > 0)
    if np.sum(m) < 4:
        return None
    return float(np.polyfit(np.log(k[m]), np.log(E[m]), 1)[0])


# ---------------------------------------------------------------------------
# 2. Controlled Initial Conditions (2D & 3D, Exact Mode-Matched across Grids)
# ---------------------------------------------------------------------------
def make_2d_ic(sim, mode="iso", k_sheet=6.0, W_B_target=0.5, seed=42, seed_amp=0.10):
    rng = np.random.default_rng(seed)
    N = sim.Nx
    X = np.linspace(0.0, sim.Lx, N, endpoint=False)[:, None]
    Y = np.linspace(0.0, sim.Ly, N, endpoint=False)[None, :]

    M_lat = 12
    ph1_lat = rng.uniform(0.0, 2.0 * np.pi, size=(2 * M_lat + 1, M_lat + 1))
    ph2_lat = rng.uniform(0.0, 2.0 * np.pi, size=(2 * M_lat + 1, M_lat + 1))

    def build_lowk_field(k_lo, k_hi, weight_fn, ph_lat):
        fk = np.zeros((N, N // 2 + 1), dtype=np.complex128)
        for ix in range(-M_lat, M_lat + 1):
            for iy in range(0, M_lat + 1):
                km = np.hypot(ix, iy)
                if km < k_lo or km > k_hi:
                    continue
                fk[ix % N, iy] = weight_fn(km) * np.exp(1j * ph_lat[ix + M_lat, iy])
        fr = torch.fft.irfft2(torch.from_numpy(fk), s=(N, N))
        return torch.fft.rfft2(fr) * sim.mask

    if mode == "iso":
        psi_k = build_lowk_field(4.0, 8.0, lambda km: np.exp(-0.5 * ((km - k_sheet) / 1.5) ** 2) / max(km, 1.0), ph1_lat)
        phi_k = build_lowk_field(4.0, 8.0, lambda km: np.exp(-0.5 * ((km - k_sheet) / 1.5) ** 2), ph2_lat)
        wb = float(0.5 * torch.sum(sim.w * sim.kp2 * (torch.abs(psi_k) ** 2)))
        wp = float(0.5 * torch.sum(sim.w * (torch.abs(phi_k) ** 2)) / sim.rho_eff_sq)
        psi_k = psi_k * np.sqrt(W_B_target / wb)
        phi_k = phi_k * np.sqrt(W_B_target / wp)
    else:
        if mode == "short":
            psi_sh = np.sin(k_sheet * X) * np.sin(3.0 * Y)
        elif mode == "mod":
            psi_sh = np.sin(k_sheet * X) * (0.45 + 0.55 * np.sin(1.0 * Y))
        elif mode == "full":
            psi_sh = np.sin(k_sheet * X) + 0.0 * Y
        else:
            raise ValueError(mode)
        psi_k_sh = torch.fft.rfft2(torch.from_numpy(psi_sh)) * sim.mask
        psi_sd = build_lowk_field(1.0, 6.5, lambda km: 1.0 / max(km, 1.0), ph1_lat)
        phi_sd = build_lowk_field(1.0, 6.5, lambda km: 1.0, ph2_lat)
        wb_sh = float(0.5 * torch.sum(sim.w * sim.kp2 * (torch.abs(psi_k_sh) ** 2)))
        wb_sd = float(0.5 * torch.sum(sim.w * sim.kp2 * (torch.abs(psi_sd) ** 2)))
        wp_sd = float(0.5 * torch.sum(sim.w * (torch.abs(phi_sd) ** 2)) / sim.rho_eff_sq)
        psi_k = psi_k_sh * np.sqrt(W_B_target / wb_sh) + psi_sd * np.sqrt((seed_amp**2) * W_B_target / wb_sd)
        phi_k = phi_sd * np.sqrt((seed_amp**2) * W_B_target / wp_sd)
        sc = np.sqrt(W_B_target / float(0.5 * torch.sum(sim.w * sim.kp2 * (torch.abs(psi_k) ** 2))))
        psi_k = psi_k * sc
        phi_k = phi_k * sc

    return (phi_k * sim.one_p_phi) * sim.mask, (psi_k * sim.one_p) * sim.mask


def make_3d_ic(sim, aligned=False, k_sheet=4.0, W_B_target=0.5, seed=101, seed_amp=0.10):
    rng = np.random.default_rng(seed)
    Nx, Ny, Nz = sim.Nx, sim.Ny, sim.Nz
    X = np.linspace(0.0, sim.Lx, Nx, endpoint=False)[:, None, None]
    Z = np.linspace(0.0, sim.Lz, Nz, endpoint=False)[None, None, :]

    Mx, My, Mz = 7, 7, 4
    ph1_lat = rng.uniform(0.0, 2.0 * np.pi, size=(2 * Mx + 1, 2 * My + 1, Mz + 1))
    ph2_lat = rng.uniform(0.0, 2.0 * np.pi, size=(2 * Mx + 1, 2 * My + 1, Mz + 1))

    def build_lowk_3d(kp_lo, kp_hi, kz_lo, kz_hi, wfn, ph_lat):
        fk = np.zeros((Nx, Ny, Nz // 2 + 1), dtype=np.complex128)
        for ix in range(-Mx, Mx + 1):
            for iy in range(-My, My + 1):
                kp = np.hypot(ix, iy)
                if kp < kp_lo or kp > kp_hi:
                    continue
                for iz in range(kz_lo, kz_hi + 1):
                    fk[ix % Nx, iy % Ny, iz] = wfn(kp) * np.exp(1j * ph_lat[ix + Mx, iy + My, iz])
        fr = torch.fft.irfftn(torch.from_numpy(fk), s=(Nx, Ny, Nz))
        return torch.fft.rfftn(fr) * sim.mask

    if not aligned:
        psi_k = build_lowk_3d(2.5, 5.5, 1, 2, lambda km: 1.0 / max(km, 1.0), ph1_lat)
        phi_k = build_lowk_3d(2.5, 5.5, 1, 2, lambda km: 1.0, ph2_lat)
        wb = float(0.5 * torch.sum(sim.w * sim.kp2 * (torch.abs(psi_k) ** 2)))
        wp = float(0.5 * torch.sum(sim.w * (torch.abs(phi_k) ** 2)) / sim.rho_eff_sq)
        psi_k = psi_k * np.sqrt(W_B_target / wb)
        phi_k = phi_k * np.sqrt(W_B_target / wp)
    else:
        psi_sh = np.broadcast_to(np.sin(k_sheet * X) * (0.75 + 0.65 * np.cos(Z)), (Nx, Ny, Nz)).copy()
        psi_k_sh = torch.fft.rfftn(torch.from_numpy(psi_sh)) * sim.mask
        psi_sd = build_lowk_3d(1.0, 5.5, 0, 2, lambda km: 1.0 / max(km, 1.0), ph1_lat)
        phi_sd = build_lowk_3d(1.0, 5.5, 0, 2, lambda km: 1.0, ph2_lat)
        wb_sh = float(0.5 * torch.sum(sim.w * sim.kp2 * (torch.abs(psi_k_sh) ** 2)))
        wb_sd = float(0.5 * torch.sum(sim.w * sim.kp2 * (torch.abs(psi_sd) ** 2)))
        wp_sd = float(0.5 * torch.sum(sim.w * (torch.abs(phi_sd) ** 2)) / sim.rho_eff_sq)
        psi_k = psi_k_sh * np.sqrt(W_B_target / wb_sh) + psi_sd * np.sqrt((seed_amp**2) * W_B_target / wb_sd)
        phi_k = phi_sd * np.sqrt((seed_amp**2) * W_B_target / wp_sd)
        sc = np.sqrt(W_B_target / float(0.5 * torch.sum(sim.w * sim.kp2 * (torch.abs(psi_k) ** 2))))
        psi_k = psi_k * sc
        phi_k = phi_k * sc

    return (phi_k * sim.one_p_phi) * sim.mask, (psi_k * sim.one_p) * sim.mask


# ---------------------------------------------------------------------------
# 3. Mandatory Validation Suite (V1, V2, V3 — both KREHM and Extended EMHD!)
# ---------------------------------------------------------------------------
def run_validation_suite(part1_benchmarks):
    val = {}

    # V1: 3D linear dispersion across alpha_beta in {0.0 (KREHM), 0.5, 1.0 (EMHD/whistler)}
    v1 = []
    kx_t, ky_t, kz_t = 3.0, 4.0, 2.0
    kp_t = np.hypot(kx_t, ky_t)
    de_t = 0.15
    for label, ab, rho_eff in [("KREHM_ab0", 0.0, 1.0), ("Ext_ab05", 0.5, 0.70710678), ("EMHD_ab1", 1.0, 1.0)]:
        w_exact = kz_t * kp_t * rho_eff / np.sqrt((1.0 + (kp_t * de_t) ** 2) * (1.0 + ab * (kp_t * de_t) ** 2))
        sim = SubIonERMHD(16, 16, 16, rho_eff=rho_eff, de=de_t, alpha_beta=ab, c_in=1.0, vA=1.0, nu_hyper=0.0)
        X = np.linspace(0, sim.Lx, 16, endpoint=False)[:, None, None]
        Y = np.linspace(0, sim.Ly, 16, endpoint=False)[None, :, None]
        Z = np.linspace(0, sim.Lz, 16, endpoint=False)[None, None, :]
        amp = 1e-7
        phi_0 = -(w_exact / kz_t) * (1.0 + (kp_t * de_t) ** 2) * amp * np.cos(kx_t * X + ky_t * Y + kz_t * Z)
        psi_0 = amp * np.cos(kx_t * X + ky_t * Y + kz_t * Z)
        phie_k = sim.rfft(torch.from_numpy(phi_0)) * sim.one_p_phi
        psie_k = sim.rfft(torch.from_numpy(psi_0)) * sim.one_p
        psie_init_mode = complex(psie_k[3, 4, 2].item())
        dt = (2.0 * np.pi / w_exact) / 200.0
        for _ in range(200):
            phie_k, psie_k = sim.step_ifrk4(phie_k, psie_k, dt)
        rel_err = abs(complex(psie_k[3, 4, 2].item()) - psie_init_mode) / abs(psie_init_mode)
        inv = sim.invariants(phie_k, psie_k)
        v1.append({
            "case": label, "alpha_beta": ab, "rho_eff": rho_eff, "omega_exact": w_exact,
            "one_period_complex_rel_err": float(rel_err),
            "equipartition_Wphitot_over_WBWe": float(inv["W_phi_tot"] / (inv["W_B"] + inv["W_e"])),
        })
    val["V1_3d_linear_dispersion"] = v1

    # V2: Inviscid nonlinear conservation of W_ext, H_ext, and zero-sum flux in 2D & 3D (KREHM & EMHD)
    v2 = {}
    for label, dims, ab, cin in [
        ("2D_64x64_KREHM_ab0", (64, 64, 1), 0.0, 0.5),
        ("3D_32x32x16_KREHM_ab0", (32, 32, 16), 0.0, 0.5),
        ("2D_64x64_EMHD_ab05", (64, 64, 1), 0.5, 1.0),
        ("3D_32x32x16_EMHD_ab05", (32, 32, 16), 0.5, 1.0),
    ]:
        Nx, Ny, Nz = dims
        sim = SubIonERMHD(Nx, Ny, Nz, rho_eff=0.7071, de=0.12, alpha_beta=ab, c_in=cin, vA=1.0, nu_hyper=0.0, eq_inertia=True)
        if Nz == 1:
            phie_k, psie_k = make_2d_ic(sim, mode="iso", k_sheet=5.0, W_B_target=0.2, seed=7)
        else:
            phie_k, psie_k = make_3d_ic(sim, aligned=False, k_sheet=4.0, W_B_target=0.1, seed=7)
        phie_k = phie_k + 0.4 * sim.rho_eff * sim.kp * (psie_k * sim.inv_one_p) * sim.one_p_phi
        inv0 = sim.invariants(phie_k, psie_k)
        for _ in range(120):
            phie_k, psie_k = sim.step_ifrk4(phie_k, psie_k, 4e-4)
        inv1 = sim.invariants(phie_k, psie_k)
        d = sim.diagnostics(phie_k, psie_k, k_sheet=4)
        v2[label] = {
            "alpha_beta": ab, "c_in": cin,
            "W0": inv0["W"], "W1": inv1["W"], "rel_dW": abs(inv1["W"] - inv0["W"]) / inv0["W"],
            "H0": inv0["H"], "H1": inv1["H"], "rel_dH": abs(inv1["H"] - inv0["H"]) / abs(inv0["H"]),
            "flux_zero_sum_err": d["flux_zero_sum_err"],
        }
    val["V2_inviscid_nonlinear_conservation"] = v2

    # V3: Single-sheet 2D linear tearing growth rate vs Part 1 eigenvalues (KREHM, hyper-res, and EMHD ab=0.5, 1.0)
    bench_map = {}
    for row in part1_benchmarks:
        if row["type"] == "electron_inertia" and abs(row["de"] - 0.15) < 1e-9 and abs(row["ky"] - 0.5) < 1e-9:
            bench_map[f"ab_{row['alpha_beta']:.1f}"] = row
        if row["type"] == "hyper_resistive_alpha2" and abs(row["nu_H"] - 1e-3) < 1e-12 and abs(row["ky"] - 0.5) < 1e-9:
            bench_map["nuH1e3_ky05"] = row

    v3 = []
    for case_name, ab, de_c, nu_c, eq_in, cin, g_ref, T_end, dt_c, frac_lo in [
        ("KREHM_ab0_no_eqin", 0.0, 0.15, 0.0, False, 0.0, bench_map["ab_0.0"]["gamma_cheb_no_eqin"], 24.0, 0.014, 0.55),
        ("KREHM_ab0_eqin_c05", 0.0, 0.15, 0.0, True, 0.5, bench_map["ab_0.0"]["gamma_cheb_eqin_c05"], 24.0, 0.014, 0.55),
        ("hyper_nuH=1e-3", 0.0, 0.0, 1e-3, False, 0.0, bench_map["nuH1e3_ky05"]["gamma_tridiag"], 24.0, 0.006, 0.55),
        ("Ext_ab05_eqin_c10", 0.5, 0.15, 0.0, True, 1.0, bench_map["ab_0.5"]["gamma_cheb_eqin_c10"], 72.0, 0.025, 0.72),
        ("EMHD_ab10_eqin_c10", 1.0, 0.15, 0.0, True, 1.0, bench_map["ab_1.0"]["gamma_cheb_eqin_c10"], 82.0, 0.025, 0.72),
    ]:
        sim = SubIonERMHD(
            192, 8, 1, Lx=2.0 * np.pi, Ly=4.0 * np.pi,
            rho_eff=1.0, de=de_c, alpha_beta=ab, c_in=cin, nu_hyper=0.0, nu_H=nu_c, alpha_H=2,
            eq_inertia=eq_in, freeze_eq_mode=(nu_c > 0),
        )
        X = np.linspace(0, sim.Lx, 192, endpoint=False)[:, None]
        Y = np.linspace(0, sim.Ly, 8, endpoint=False)[None, :]
        amp0 = 1e-9 if ab > 0.0 else 1e-7
        psi_0 = np.cos(X) + amp0 * np.cos(0.5 * Y)
        phie_k = torch.zeros((192, 5), dtype=torch.complex128)
        psie_k = sim.rfft(torch.from_numpy(psi_0)) * sim.one_p * sim.mask
        n_steps = int(round(T_end / dt_c))
        t_hist, a_hist = [], []
        for st in range(1, n_steps + 1):
            phie_k, psie_k = sim.step_ifrk4(phie_k, psie_k, dt_c)
            if st % 25 == 0:
                psi_cur = psie_k * sim.inv_one_p
                amp_m = float(torch.sqrt(torch.sum(torch.abs(psi_cur[:, 1]) ** 2)))
                t_hist.append(st * dt_c)
                a_hist.append(amp_m)
        t_arr = np.array(t_hist)
        a_arr = np.array(a_hist)
        m_lin = (t_arr >= frac_lo * T_end) & (a_arr < 1e-2 * np.sqrt(sim.n_real)) & (a_arr > 0)
        g_num = float(np.polyfit(t_arr[m_lin], np.log(a_arr[m_lin]), 1)[0])
        v3.append({
            "case": case_name, "alpha_beta": ab, "gamma_part1_ref": g_ref, "gamma_part2_nlcode": g_num,
            "rel_err": abs(g_num - g_ref) / g_ref,
        })
    val["V3_single_sheet_tearing_benchmark"] = v3
    return val


# ---------------------------------------------------------------------------
# 4. Illustrative 2D & 3D Turbulence Experiment Runners
# ---------------------------------------------------------------------------
def run_2d_case(
    label,
    N=256,
    mode="iso",
    de=0.04,
    rho_eff=1.0,
    tau=1.0,
    alpha_beta=0.0,
    c_in=None,
    nu_H=0.0,
    nu_hyper=None,
    k_sheet=6.0,
    T_end=0.42,
    cfl=1.35,
    seed=42,
):
    t0 = time.time()
    if nu_hyper is None:
        nu_hyper = 20.0 / ((192.0 / 3.0) ** 8)
    sim = SubIonERMHD(
        N, N, 1, rho_eff=rho_eff, de=de, tau=tau, alpha_beta=alpha_beta, c_in=c_in,
        nu_hyper=nu_hyper, p_hyper=4, nu_H=nu_H, alpha_H=2, eq_inertia=True,
    )
    phie_k, psie_k = make_2d_ic(sim, mode=mode, k_sheet=k_sheet, W_B_target=0.5, seed=seed, seed_amp=0.10)
    d0 = sim.diagnostics(phie_k, psie_k, k_sheet=int(k_sheet))

    def snap_summary(t_val, d):
        return {
            "t": round(float(t_val), 5),
            "W": d["invariants"]["W"],
            "W_B": d["invariants"]["W_B"],
            "W_phi": d["invariants"]["W_phi"],
            "W_phi_tot": d["invariants"]["W_phi_tot"],
            "W_e": d["invariants"]["W_e"],
            "J_rms": d["invariants"]["J_rms"],
            "A_spec": d["invariants"]["A_spec"],
            "K_J": d["K_J_full"],
            "weighted_aspect": d["sheet_geometry"]["weighted_aspect"],
            **d["flux_duality"],
        }

    history = [snap_summary(0.0, d0)]
    t = 0.0
    step = 0
    n_samples = 10
    next_s = T_end / n_samples
    t_disrupt = None
    dt = min(sim.cfl_dt(phie_k, psie_k, cfl=cfl), 0.0025 / max(rho_eff, 0.25))

    d_peak_J = d0
    t_peak_J = 0.0
    best_J = -1.0
    d_peak_inv = d0
    t_peak_inv = 0.0
    best_inv = -1.0
    d_peak_fwd = d0
    t_peak_fwd = 0.0
    best_fwd = -1.0

    while t < T_end - 1e-12:
        if step % 20 == 0:
            dt = min(sim.cfl_dt(phie_k, psie_k, cfl=cfl), 0.0025 / max(rho_eff, 0.25))
        if t + dt > T_end:
            dt = T_end - t
        phie_k, psie_k = sim.step_ifrk4(phie_k, psie_k, dt)
        t += dt
        step += 1
        if t_disrupt is None and step % 5 == 0:
            inv_chk = sim.invariants(phie_k, psie_k)
            if inv_chk["W_phi_tot"] / max(inv_chk["W_B"], 1e-30) >= 0.15:
                t_disrupt = float(t)
        if t >= next_s - 1e-12 or t >= T_end - 1e-12:
            d = sim.diagnostics(phie_k, psie_k, k_sheet=int(k_sheet))
            history.append(snap_summary(t, d))
            inv = d["invariants"]
            fd = d["flux_duality"]
            if t_disrupt is None and inv["W_phi_tot"] / max(inv["W_B"], 1e-30) >= 0.15:
                t_disrupt = float(t)
            if t >= 0.20 * T_end and inv["J_rms"] > best_J:
                best_J = inv["J_rms"]
                d_peak_J = d
                t_peak_J = float(t)
            if fd["Pi_fwd_max"] > best_fwd:
                best_fwd = fd["Pi_fwd_max"]
                d_peak_fwd = d
                t_peak_fwd = float(t)
            if fd["Pi_inv_max"] > best_inv:
                best_inv = fd["Pi_inv_max"]
                d_peak_inv = d
                t_peak_inv = float(t)
            next_s += T_end / n_samples

    d_final = sim.diagnostics(phie_k, psie_k, k_sheet=int(k_sheet))
    k_lo_fit = int(k_sheet + 2)
    k_hi_fit = int(min(max(20, round(0.95 / max(de, 0.03))), N // 6))
    slope_peak_J = fit_slope(d_peak_J["spectra"]["k"], d_peak_J["spectra"]["E_B"], k_lo_fit, k_hi_fit)
    slope_final = fit_slope(d_final["spectra"]["k"], d_final["spectra"]["E_B"], k_lo_fit, k_hi_fit)

    def slim_diag(d):
        return {
            "invariants": d["invariants"],
            "flux_duality": d["flux_duality"],
            "K_J_full": d["K_J_full"],
            "f_eff_full": d["f_eff_full"],
            "f_gt2sigma_full": d["f_gt2sigma_full"],
            "sheet_geometry": d["sheet_geometry"],
            "scale_intermittency": d["scale_intermittency"],
            "aluie_gauss_flux": d["aluie_gauss_flux"],
            "spectra": d["spectra"],
        }

    return {
        "label": label,
        "params": {
            "N": N, "mode": mode, "de": de, "rho_eff": rho_eff, "tau": tau,
            "alpha_beta": alpha_beta, "c_in": sim.c_in,
            "nu_H": nu_H, "nu_hyper": nu_hyper, "k_sheet": k_sheet, "T_end": T_end, "n_steps": step,
        },
        "runtime_s": round(time.time() - t0, 2),
        "t_disrupt_Wphi_015": t_disrupt,
        "t_peak_J": t_peak_J,
        "t_peak_fwd": t_peak_fwd,
        "t_peak_inv": t_peak_inv,
        "A_spec_init": d0["invariants"]["A_spec"],
        "A_spec_final": d_final["invariants"]["A_spec"],
        "pca_aspect_init": d0["sheet_geometry"]["weighted_aspect"],
        "pca_aspect_peak_J": d_peak_J["sheet_geometry"]["weighted_aspect"],
        "pca_aspect_final": d_final["sheet_geometry"]["weighted_aspect"],
        "fit_range_k": [k_lo_fit, k_hi_fit],
        "E_B_slope_peak_J": slope_peak_J,
        "E_B_slope_final": slope_final,
        "flux_duality_peak_fwd": d_peak_fwd["flux_duality"],
        "flux_duality_peak_inv": d_peak_inv["flux_duality"],
        "flux_duality_peak_J": d_peak_J["flux_duality"],
        "flux_duality_final": d_final["flux_duality"],
        "peak_J_diag": slim_diag(d_peak_J),
        "peak_inv_diag": slim_diag(d_peak_inv),
        "final_diag": slim_diag(d_final),
        "history": history,
    }


def run_3d_case(label, Nxy=64, Nz=32, aligned=False, de=0.07, rho_eff=0.7071, alpha_beta=0.0, vA=1.0, T_end=0.65, cfl=1.30):
    t0 = time.time()
    nu_hyper = 20.0 / ((64.0 / 3.0) ** 8)
    nu_z = 4.0 / ((32.0 / 3.0) ** 4)
    sim = SubIonERMHD(
        Nxy, Nxy, Nz, rho_eff=rho_eff, de=de, tau=1.0, alpha_beta=alpha_beta, vA=vA,
        nu_hyper=nu_hyper, p_hyper=4, nu_z=nu_z, p_z=2, eq_inertia=True,
    )
    phie_k, psie_k = make_3d_ic(sim, aligned=aligned, k_sheet=4.0, W_B_target=0.5, seed=101, seed_amp=0.10)
    d0 = sim.diagnostics(phie_k, psie_k, k_sheet=4)

    def snap3(t_val, d):
        return {
            "t": round(float(t_val), 5),
            "W": d["invariants"]["W"], "W_B": d["invariants"]["W_B"], "W_phi": d["invariants"]["W_phi"],
            "J_rms": d["invariants"]["J_rms"], "A_spec": d["invariants"]["A_spec"],
            "K_J": d["K_J_full"], "weighted_aspect": d["sheet_geometry"]["weighted_aspect"],
            **d["flux_duality"],
        }

    history = [snap3(0.0, d0)]
    t = 0.0
    step = 0
    next_s = T_end / 8.0
    dt = min(sim.cfl_dt(phie_k, psie_k, cfl=cfl), 0.003)
    d_peak_J = d0
    d_peak_inv = d0
    d_peak_fwd = d0
    best_J = -1.0
    best_inv = -1.0
    best_fwd = -1.0
    t_disrupt = None

    while t < T_end - 1e-12:
        if step % 20 == 0:
            dt = min(sim.cfl_dt(phie_k, psie_k, cfl=cfl), 0.003)
        if t + dt > T_end:
            dt = T_end - t
        phie_k, psie_k = sim.step_ifrk4(phie_k, psie_k, dt)
        t += dt
        step += 1
        if t_disrupt is None and step % 5 == 0:
            inv_chk = sim.invariants(phie_k, psie_k)
            if inv_chk["W_phi_tot"] / max(inv_chk["W_B"], 1e-30) >= 0.15:
                t_disrupt = float(t)
        if t >= next_s - 1e-12 or t >= T_end - 1e-12:
            d = sim.diagnostics(phie_k, psie_k, k_sheet=4)
            history.append(snap3(t, d))
            inv = d["invariants"]
            fd = d["flux_duality"]
            if t_disrupt is None and inv["W_phi_tot"] / max(inv["W_B"], 1e-30) >= 0.15:
                t_disrupt = float(t)
            if t >= 0.20 * T_end and inv["J_rms"] > best_J:
                best_J = inv["J_rms"]
                d_peak_J = d
            if fd["Pi_fwd_max"] > best_fwd:
                best_fwd = fd["Pi_fwd_max"]
                d_peak_fwd = d
            if fd["Pi_inv_max"] > best_inv:
                best_inv = fd["Pi_inv_max"]
                d_peak_inv = d
            next_s += T_end / 8.0

    d_final = sim.diagnostics(phie_k, psie_k, k_sheet=4)
    return {
        "label": label,
        "params": {
            "Nxy": Nxy, "Nz": Nz, "aligned": aligned, "de": de, "rho_eff": rho_eff,
            "alpha_beta": alpha_beta, "vA": vA, "T_end": T_end, "n_steps": step,
        },
        "runtime_s": round(time.time() - t0, 2),
        "t_disrupt_Wphi_015": t_disrupt,
        "A_spec_init": d0["invariants"]["A_spec"],
        "A_spec_final": d_final["invariants"]["A_spec"],
        "pca_aspect_init": d0["sheet_geometry"]["weighted_aspect"],
        "pca_aspect_final": d_final["sheet_geometry"]["weighted_aspect"],
        "flux_duality_peak_fwd": d_peak_fwd["flux_duality"],
        "flux_duality_peak_inv": d_peak_inv["flux_duality"],
        "flux_duality_final": d_final["flux_duality"],
        "peak_J_diag": d_peak_J,
        "peak_inv_diag": d_peak_inv,
        "final_diag": d_final,
        "history": history,
    }


# ---------------------------------------------------------------------------
# 5. Main Execution
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fast", action="store_true", help="Fast verification mode (skips 160^2, 384^2 & 96^2x48 extensions)")
    args = parser.parse_args()

    t_all = time.time()
    out_dir = os.environ.get(
        "PC005921_RESULTS_DIR",
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"),
    )
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "part1_results.json")) as f:
        part1 = json.load(f)

    results = {"mode": "fast" if args.fast else "full"}

    print("[1/5] Validation Suite (V1 3D KREHM/EMHD dispersion, V2 2D/3D Inviscid W/H, V3 Single-Sheet Tearing)...")
    val = run_validation_suite(part1["part2_validation_benchmarks"])
    results["validation"] = val
    for r in val["V1_3d_linear_dispersion"]:
        print(f"      V1 {r['case']:12s} (ab={r['alpha_beta']:.1f}): wave_err={r['one_period_complex_rel_err']:.2e}, equip={r['equipartition_Wphitot_over_WBWe']:.10f}")
    for k, r in val["V2_inviscid_nonlinear_conservation"].items():
        print(f"      V2 {k:22s}: rel_dW={r['rel_dW']:.2e}, rel_dH={r['rel_dH']:.2e}, zero_sum={r['flux_zero_sum_err']:.2e}")
    for r in val["V3_single_sheet_tearing_benchmark"]:
        print(f"      V3 {r['case']:20s}: ref={r['gamma_part1_ref']:.6f}, nl={r['gamma_part2_nlcode']:.6f}, rel_err={r['rel_err']:.2e}")

    nu_conv = 20.0 / ((160.0 / 3.0) ** 8)

    print("[2/5] Exp A (Illustrative 2D KREHM, ab=0): Entry Aspect-Ratio Scan & 4-Level Grid Convergence (160^2 -> 384^2)...")
    exp_a = {}
    conv_grids = [192, 256] if args.fast else [160, 192, 256, 384]
    for mode, tag, T_e in [("iso", "A1", 0.20), ("full", "A16", 0.40)]:
        for N_g in conv_grids:
            key = f"{tag}_N{N_g}"
            r = run_2d_case(key, N=N_g, mode=mode, de=0.04, rho_eff=1.0, alpha_beta=0.0, nu_hyper=nu_conv, k_sheet=6.0, T_end=T_e, seed=42)
            exp_a[key] = r
            fdi = r["flux_duality_peak_inv"]
            fdp = r["flux_duality_peak_fwd"]
            print(f"      ExpA {key:9s} ({r['runtime_s']:5.1f}s,{r['params']['n_steps']:4d}st) W:{r['history'][0]['W']:.3f}->{r['history'][-1]['W']:.3f} | A_sp:{r['A_spec_init']:5.2f}->{r['A_spec_final']:4.2f} (PCA:{r['pca_aspect_final']:.2f}) | Pi+={fdp['Pi_fwd_max']:5.2f}, Pi-={fdi['Pi_inv_max']:5.2f}, Finv={fdi['F_inv_ratio']:.2f} | KJ={r['peak_J_diag']['K_J_full']:.2f} | sl={round(r['E_B_slope_peak_J'],2) if r['E_B_slope_peak_J'] else None}")

    for mode, tag, T_e in [("short", "A3_N256", 0.34), ("mod", "A8_N256", 0.40)]:
        r = run_2d_case(tag, N=256, mode=mode, de=0.04, rho_eff=1.0, alpha_beta=0.0, nu_hyper=nu_conv, k_sheet=6.0, T_end=T_e, seed=42)
        exp_a[tag] = r
        fdi = r["flux_duality_peak_inv"]
        fdp = r["flux_duality_peak_fwd"]
        print(f"      ExpA {tag:9s} ({r['runtime_s']:5.1f}s,{r['params']['n_steps']:4d}st) W:{r['history'][0]['W']:.3f}->{r['history'][-1]['W']:.3f} | A_sp:{r['A_spec_init']:5.2f}->{r['A_spec_final']:4.2f} (PCA:{r['pca_aspect_final']:.2f}) | Pi+={fdp['Pi_fwd_max']:5.2f}, Pi-={fdi['Pi_inv_max']:5.2f}, Finv={fdi['F_inv_ratio']:.2f} | KJ={r['peak_J_diag']['K_J_full']:.2f} | sl={round(r['E_B_slope_peak_J'],2) if r['E_B_slope_peak_J'] else None}")
    results["exp_A_aspect_and_convergence"] = exp_a

    print("[3/5] Exp B (Illustrative 2D KREHM, ab=0): Flux-Unfreezing Sensitivity (d_e=0.04 vs d_e=0.08 vs nu_H nabla^4)...")
    exp_b = {"A1_de004": exp_a["A1_N256"], "A16_de004": exp_a["A16_N256"]}
    for mode, pref, T_e in [("iso", "A1", 0.20), ("full", "A16", 0.40)]:
        r_d8 = run_2d_case(f"{pref}_de008", N=256, mode=mode, de=0.08, rho_eff=1.0, alpha_beta=0.0, nu_hyper=nu_conv, k_sheet=6.0, T_end=T_e, seed=42)
        r_nh = run_2d_case(f"{pref}_nuH", N=256, mode=mode, de=0.018, rho_eff=1.0, alpha_beta=0.0, nu_H=1.5e-5, nu_hyper=nu_conv, k_sheet=6.0, T_end=T_e, seed=42)
        exp_b[f"{pref}_de008"] = r_d8
        exp_b[f"{pref}_nuH"] = r_nh
        for nm, rr in [(f"{pref}_de008", r_d8), (f"{pref}_nuH", r_nh)]:
            fdi = rr["flux_duality_peak_inv"]
            fdp = rr["flux_duality_peak_fwd"]
            print(f"      ExpB {nm:9s} ({rr['runtime_s']:5.1f}s) t_dis={str(round(rr['t_disrupt_Wphi_015'],3)) if rr['t_disrupt_Wphi_015'] else 'None':>5} | A_sp:{rr['A_spec_init']:5.2f}->{rr['A_spec_final']:4.2f} | Pi+={fdp['Pi_fwd_max']:5.2f}, Pi-={fdi['Pi_inv_max']:5.2f}, Finv={fdi['F_inv_ratio']:.2f} | KJ={rr['peak_J_diag']['K_J_full']:.2f}")
    results["exp_B_flux_unfreezing_and_mass_ratio"] = exp_b

    print("[4/5] Exp C (Illustrative 2D Cold-Electron Extended PDE): Self-Consistent delta-B_par Inertia Comparison & Convergence...")
    # Directly restores delta-B_par electron inertia (alpha_beta in {0.0, 0.5, 1.0}) in the cold-electron
    # fluid PDE (c_in = 1.0, fixed d_e = 0.04, rho_eff = 1.0) without any assumed phenomenological d_eff(beta).
    exp_c = {}
    for ab, tag in [(0.0, "ab00_KREHM"), (0.5, "ab05_bi2"), (1.0, "ab10_EMHD")]:
        r_c = run_2d_case(
            f"A16_{tag}", N=256, mode="full", de=0.04, rho_eff=1.0, alpha_beta=ab, c_in=1.0,
            nu_hyper=nu_conv, k_sheet=6.0, T_end=0.40, seed=42,
        )
        r_c["alpha_beta"] = ab
        exp_c[f"A16_{tag}"] = r_c
        fdi = r_c["flux_duality_peak_inv"]
        fdp = r_c["flux_duality_peak_fwd"]
        print(f"      ExpC A16_{tag:10s} (ab={ab:.1f}, {r_c['runtime_s']:4.1f}s): t_dis={str(round(r_c['t_disrupt_Wphi_015'],4)) if r_c['t_disrupt_Wphi_015'] else 'None':>6} | A_sp:{r_c['A_spec_init']:5.2f}->{r_c['A_spec_final']:4.2f} | Pi+={fdp['Pi_fwd_max']:5.2f}, Pi-={fdi['Pi_inv_max']:5.2f}, Finv={fdi['F_inv_ratio']:.2f}")
        r_iso = run_2d_case(
            f"A1_{tag}", N=256, mode="iso", de=0.04, rho_eff=1.0, alpha_beta=ab, c_in=1.0,
            nu_hyper=nu_conv, k_sheet=6.0, T_end=0.20, seed=42,
        )
        r_iso["alpha_beta"] = ab
        exp_c[f"A1_{tag}"] = r_iso
        fdi_i = r_iso["flux_duality_peak_inv"]
        fdp_i = r_iso["flux_duality_peak_fwd"]
        print(f"      ExpC A1_{tag:11s} (ab={ab:.1f}, {r_iso['runtime_s']:4.1f}s): A_sp:{r_iso['A_spec_init']:5.2f}->{r_iso['A_spec_final']:4.2f} | Pi+={fdp_i['Pi_fwd_max']:5.2f}, Pi-={fdi_i['Pi_inv_max']:5.2f}, Finv={fdi_i['F_inv_ratio']:.2f}")
    # Grid convergence of extended EMHD solver (ab=1.0) across 192^2 -> 256^2 (-> 384^2 in full mode):
    emhd_conv_grids = [192] if args.fast else [192, 384]
    for N_g in emhd_conv_grids:
        r_ec = run_2d_case(
            f"A16_ab10_N{N_g}", N=N_g, mode="full", de=0.04, rho_eff=1.0, alpha_beta=1.0, c_in=1.0,
            nu_hyper=nu_conv, k_sheet=6.0, T_end=0.40, seed=42,
        )
        r_ec["alpha_beta"] = 1.0
        exp_c[f"A16_ab10_N{N_g}"] = r_ec
        fdi_e = r_ec["flux_duality_peak_inv"]
        fdp_e = r_ec["flux_duality_peak_fwd"]
        print(f"      ExpC A16_ab10_N{N_g:<3d} (ab=1.0, {r_ec['runtime_s']:4.1f}s): t_dis={r_ec['t_disrupt_Wphi_015']:.4f} | A_sp:{r_ec['A_spec_final']:4.2f} | Pi+={fdp_e['Pi_fwd_max']:5.3f}, Pi-={fdi_e['Pi_inv_max']:5.3f}")
    results["exp_C_dbpar_inertia_comparison"] = exp_c

    print("[5/5] Exp D (Illustrative 3D KREHM, ab=0): Isotropic KAW vs Pre-Aligned Entry (64^2x32 & 96^2x48)...")
    exp_d = {}
    grids_3d = [(64, 32)] if args.fast else [(64, 32), (96, 48)]
    for aligned, tag, T3 in [(False, "3D_iso", 0.35), (True, "3D_aligned", 0.72)]:
        for Nxy, Nz in grids_3d:
            key = f"{tag}_{Nxy}x{Nz}"
            r3 = run_3d_case(key, Nxy=Nxy, Nz=Nz, aligned=aligned, de=0.07, rho_eff=0.7071, alpha_beta=0.0, vA=1.0, T_end=T3)
            exp_d[key] = r3
            fdi = r3["flux_duality_peak_inv"]
            fdp = r3["flux_duality_peak_fwd"]
            print(f"      ExpD {key:18s} ({r3['runtime_s']:5.1f}s,{r3['params']['n_steps']:4d}st) A_sp:{r3['A_spec_init']:5.2f}->{r3['A_spec_final']:4.2f} | Pi+={fdp['Pi_fwd_max']:5.3f}, Pi-={fdi['Pi_inv_max']:5.3f}, Finv={fdi['F_inv_ratio']:.3f} | KJ={r3['peak_J_diag']['K_J_full']:.2f}")
    results["exp_D_3d_illustrative"] = exp_d

    results["total_runtime_seconds"] = round(time.time() - t_all, 2)
    out_name = "part2_fast_results.json" if args.fast else "part2_results.json"
    out_path = os.path.join(out_dir, out_name)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"DONE Part 2 ({results['mode']}) in {results['total_runtime_seconds']:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()
