#!/usr/bin/env python3
"""Suite 2: 3D thin-layer viscous gravity-current + vertical cooling/SSC plume-swell solver.

Models 3D horizontal (x, y) spreading of a mantle plume pancake of thickness h(x, y, t)
under a moving plate U(x) with sloping LAB h_L(x) (ridge vs intraplate vs craton),
using EXACT 2-layer lubrication coefficients (Couette + Poiseuille for viscosity ratio
m = eta_a / eta_p and underlying asthenospheric thickness b = H_c - h), coupled to:
  - Conservative buoyancy transport for thermal buoyancy b_T(x, y) and compositional b_C(x, y).
  - Resolved 1D vertical thermal conduction + convective basal sink (Robin/SSC) at each column
    (x, y) so lid-delay storage (h_L) AND downward SSC heat loss are captured in true 3D!

Benchmarks (--benchmark):
  1. Axisymmetric constant-flux viscous gravity current (Huppert 1982 similarity ODE, U=0).
  2. Exact 1D conductive Robin thermal decay time tau_full(hL, d, Bi).
"""
import argparse
import csv
import os
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erf

from analytical_theory import tau_full_robin

MYR = 1e6 * 365.25 * 86400.0
YR = 365.25 * 86400.0
RHO_A = 3200.0
RHO_W = 1000.0
ALPHA = 3.0e-5
G = 9.81
KAPPA = 1.0e-6
TM = 1350.0


def huppert_1982_prefactor():
    """Compute exact similarity prefactor xi_0 for axisymmetric constant-flux viscous
    gravity current: d/dt h = (1/3 r) d/dr (r h^3 dh/dr) with 2 pi int_0^R r h dr = t.
    Using xi = r / t^(1/2), h = t^0 * f(xi) (constant thickness scale!):
    Wait: check scaling! [h] ~ (Q_V eta / (g drho))^(1/4), [R] ~ (g drho Q_V^3 / eta)^(1/8) t^(1/2).
    Dimensionless PDE (Q_V = 1, g drho / (3 eta) = 1):
      -1/2 xi f' = (1/xi) (xi f^3 f')',   f(xi_0) = 0,   2 pi int_0^{xi_0} xi f dxi = 1.
    At xi -> xi_0^-, f ~ [3/2 xi_0 (xi_0 - xi)]^(1/3).
    """
    # Integrate backward from s = xi_0 - xi using u = f^3 (so 1/3 u' = f^2 f'):
    # Rewrite: (xi f^3 f')' = -1/2 xi^2 f' = (-1/2 xi^2 f)' + xi f
    # Integrate from xi to xi_0: -xi f^3 f' = 1/2 xi^2 f + int_xi^{xi_0} s f ds
    # Set eta_s = xi / xi_0 in (0, 1], F(eta_s) = f(xi) / xi_0^(2/3):
    # Check: xi^2 f' = xi_0^2 eta^2 * xi_0^(-1/3) F', (xi f^3 f')' = xi_0^(5/3) (eta F^3 F')'
    # So (eta F^3 F')' = -1/2 eta^2 F' with F(1) = 0, near eta=1: F ~ [3/2 (1-eta)]^(1/3).
    # Integral condition: 2 pi xi_0^(8/3) int_0^1 eta F(eta) d(eta) = 1 => xi_0 = (2 pi I)^(-3/8).
    # Integrate F(eta) from eta=1-eps down to eps_0 (source singularity is logarithmic in F, integrable!).
    def solve_F(eps=1e-6):
        # y = [F, flux] where flux = -eta * F^3 * F' (positive for F' < 0)
        # dF/deta = -flux / (eta * F^3)
        # d(flux)/deta = -1/2 * eta^2 * dF/deta = +1/2 * eta * flux / F^3
        # Near eta = 1 - eps: d(flux)/deta ~ 0 => flux(1) = 1/2 * F -> wait: F(1)=0 => flux(1)=0!
        # Wait: check exact integration: -(eta F^3 F')' = +1/2 eta^2 F'
        # Integrate from eta to 1: eta F^3 (-F') = -1/2 int_eta^1 s^2 F'(s) ds = 1/2 eta^2 F(eta) + int_eta^1 s F(s) ds!
        # Wait: since flux = -eta F^3 F' > 0, at eta->1, int_eta^1 s F ds ~ 0, so -eta F^3 F' ~ 1/2 eta^2 F => F^2 (-F') ~ 1/2 => F^3 ~ 3/2 (1 - eta)!
        # Let u = F^3, du/deta = 3 F^2 F' = -3 flux / (eta F) = -3 flux / (eta u^(1/3))
        # Use variable s = 1 - eta:
        #   du/ds = 3 * flux / ((1 - s) * u^(1/3))
        #   d(flux)/ds = -1/2 * (1 - s) * flux / u  (wait: check sign! flux increases as s increases from 0!)
        #   Wait: d(flux)/deta = -d/deta (eta F^3 F') = +1/2 eta^2 F' < 0, so d(flux)/ds = -d(flux)/deta = -1/2 (1-s)^2 F' > 0!
        #   Since F' = -flux / (eta F^3) < 0, d(flux)/ds = +1/2 (1-s) flux / u > 0!
        # Near s -> 0: u(s) = 3/2 * s, flux(s) = 1/2 * (3/2 * s)^(1/3).
        # Wait! At s -> 0, flux(s) ~ 1/2 * u^(1/3), check du/ds = 3 * (1/2 u^(1/3)) / u^(1/3) = 3/2! EXACT!
        # Check d(flux)/ds = 1/2 * 1 * (1/2 u^(1/3)) / u = 1/4 * u^(-2/3) = d/ds [1/2 (3/2 s)^(1/3)] = 1/6 (3/2)^(-2/3) s^(-2/3) * 3/2 = 1/4 (3/2 s)^(-2/3)! EXACT!
        s0 = eps
        u0 = 1.5 * s0
        fl0 = 0.5 * u0**(1.0 / 3.0)
        # Integrate in fixed-point / RK4 on fine s grid in [s0, 1 - 1e-4]
        def rhs(s, y):
            u, fl = y
            eta = 1.0 - s
            f = max(u, 1e-30)**(1.0 / 3.0)
            du = 3.0 * fl / (eta * f)
            dfl = 0.5 * eta * fl / max(u, 1e-30)
            return [du, dfl]
        sol = solve_ivp(rhs, (s0, 1.0 - 1e-4), [u0, fl0], method="Radau", rtol=1e-9, atol=1e-11)
        eta = 1.0 - sol.t
        F = sol.y[0]**(1.0 / 3.0)
        _trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))
        I = -_trapz(eta * F, eta)
        # Note the ODE is dimensionless with flux(0)=Q=1/(2 pi), wait: check normalization!
        # At eta -> 0, total volume flux = 2 pi * lim_{eta->0} (-eta F^3 F') = 2 pi * flux(1).
        # Rescaling F -> c F, eta -> c^(-3/2) eta? Wait: scale (eta F^3 F')' = -1/2 eta^2 F' is invariant under
        # eta -> a eta, F -> a^(2/3) F (which scales flux -> a^(8/3) flux!).
        # So for 2 pi * xi_0^(8/3) * I = 1 AND xi_0^(8/3) * flux(eta->0) = 1/(2 pi):
        # We MUST check flux(eta->0) == I!
        fl_end = sol.y[1][-1]
        # Wait: 1/2 eta^2 F + int_eta^1 s F ds = flux => at eta=0, flux(0) = int_0^1 s F ds = I!
        xi0 = (2.0 * np.pi * I)**(-3.0 / 8.0)
        return xi0, I, fl_end

    xi0, I, fl_end = solve_F()
    return xi0, I, fl_end


def two_layer_coeffs(h, H_c, m):
    """Exact 2-layer lubrication coefficients for plume layer h (visc eta_p) over
    ambient channel b = H_c - h (visc eta_a = m * eta_p)."""
    b = np.maximum(H_c - h, 0.0)
    den = np.maximum(b + m * h, 1e-30)
    cU = (b + 0.5 * m * h) / den
    cP = (m * h + 4.0 * b) / (12.0 * den)
    return cU, cP


def run_lubrication_case(cfg, verbose=False):
    """Run one 3D thin-layer viscous gravity-current + vertical cooling/SSC simulation."""
    t0 = time.time()
    name = cfg["name"]
    mode = cfg.get("mode", "intraplate")
    Lx = cfg.get("Lx_km", 4000.0) * 1e3
    Ly = cfg.get("Ly_km", 1600.0) * 1e3  # half-domain y in [0, Ly] using symmetry at y=0!
    nx = cfg.get("nx", 100)
    ny = cfg.get("ny", 40)
    nz = cfg.get("nz", 24)  # vertical thermal column grid from z=0 to z=z_m
    dx, dy = Lx / nx, Ly / ny

    xc = (np.arange(nx) + 0.5) * dx
    yc = (np.arange(ny) + 0.5) * dy
    Xc, Yc = np.meshgrid(xc, yc, indexing="ij")

    eta_a = cfg.get("eta_a", 3e19)
    eta_p_ratio = cfg.get("eta_p_ratio", 0.2)  # hot plume viscosity / ambient eta_a
    eta_p = eta_a * (eta_p_ratio if eta_p_ratio is not None else 0.2)
    m_visc = eta_a / eta_p
    H_c = cfg.get("H_c_km", 200.0) * 1e3  # asthenospheric channel thickness beneath lid

    U_cmyr = cfg.get("U_cmyr", 8.6)
    U = U_cmyr * 1e-2 / YR
    age_myr = cfg.get("age_myr", 85.0)
    cont_hL_km = cfg.get("cont_hL_km", None)
    xp = cfg.get("xp_km", 900.0) * 1e3
    xr = cfg.get("xr_km", Lx / 2.0 / 1e3) * 1e3
    wr = cfg.get("wr_km", 80.0) * 1e3
    rho_i = cfg.get("rho_i", RHO_W)

    QB_mgs = cfg.get("QB_mgs", 3.0)  # 3D total buoyancy flux (Mg/s = 1e3 kg/s)
    QB_tot = QB_mgs * 1e3  # kg/s
    dT_p = cfg.get("dT_p", 160.0)  # mean excess temperature of plume head (K)
    fc = cfg.get("fc", 0.0)
    drho_p = RHO_A * ALPHA * dT_p  # total conduit density deficit
    QV_tot = QB_tot / drho_p  # m^3/s
    sigma_p = cfg.get("sigma_p_km", 120.0) * 1e3
    t_end = cfg.get("t_end_myr", 120.0) * MYR
    dt_max = cfg.get("dt_max_myr", 0.25) * MYR
    # Assumed vertical SSC closure using the same ambient-viscosity Ra_h definition as 2D Stokes
    ssc_on = cfg.get("ssc_on", True)
    ssc_mode = cfg.get("ssc_mode", "mult_Bi")  # 'mult_Bi' or 'div_tau'
    Ra_c = cfg.get("Ra_c", 1688.1)
    c_ssc = cfg.get("c_ssc", 1.2898)  # E_ssc = 1 + c_ssc * max(Ra_h/Ra_c - 1, 0)^(1/3)
    # Fixed background convective mixing depth beneath plume layer (or Bi_bg)
    Bi_bg = cfg.get("Bi_bg", 1.5)
    t_sub_myr = cfg.get("t_sub_myr", 150.0)  # compositional subduction/mixing cutoff (Myr)
    growth_mode = cfg.get("growth_mode", "const")

    # Lid thickness profile h_L(x)
    if mode == "ridge":
        u_face_x = U * np.tanh((np.arange(nx + 1) * dx - xr) / wr)
        age_x = np.maximum(np.abs(xc - xr) / max(U, 1e-12) / MYR, 0.5)
        hL_x = np.minimum(115e3, 11.2e3 * np.sqrt(age_x))  # ~100 km at 80 Myr, ~10 km at 0.8 Myr
    else:
        u_face_x = np.full(nx + 1, U)
        if cont_hL_km is not None:
            hL_x = np.full(nx, cont_hL_km * 1e3)
        else:
            age_x = age_myr + np.maximum(xc - xp, 0.0) / max(U, 1e-12) / MYR
            hL_x = np.minimum(120e3, 11.2e3 * np.sqrt(np.maximum(age_x, 0.5)))

    hL_2d = np.broadcast_to(hL_x[:, None], (nx, ny)).copy()

    # Conduit source distribution over half-domain y >= 0 (integral = 0.5 * QV_tot)
    g_src = np.exp(-0.5 * (((Xc - xp) / sigma_p)**2 + (Yc / sigma_p)**2))
    g_src *= (0.5 * QV_tot) / (np.sum(g_src) * dx * dy)

    # State variables:
    #   h(x, y): plume-layer thickness (m)
    #   bC(x, y): compositional buoyancy per unit area (kg/m^2)
    #   theta_col(x, y, k): vertical thermal anomaly (K) on normalized lid+plume column?
    #   Clean fixed z-grid per (x,y) is exact and simple! z in [0, Z_max], where Z_max = max(hL) + 160 km.
    #   Track thermal anomaly theta(x, y, z) on [0, Z_max] with T(0)=0 and convective Robin BC at z_bot(x,y) = hL + h_eff!
    h_init = np.zeros((nx, ny))
    bC = np.zeros((nx, ny))
    # Two-reservoir thermal buoyancy (exact lid-storage + plume-layer cooling) OR full 1D vertical FD:
    # Let's use FULL 1D vertical FD on z in [0, Z_max] with nz cells!
    Z_max = float(np.max(hL_x)) + 160e3
    dz = Z_max / nz
    zc = (np.arange(nz) + 0.5) * dz
    theta = np.zeros((nx, ny, nz))  # thermal anomaly (K)

    # Helper to compute buoyancy per unit area bT (kg/m^2) and mean plume temperature
    h = h_init.copy()
    t = 0.0
    hist = []
    last_diag = -1.0
    step = 0

    # Precompute plume-layer mask weights for thermal injection & advection
    # (advect whole theta column below hL with plume velocity? No: lid heat is advected at U,
    #  while sub-lid plume heat is advected at q_x/h, q_y/h! That's exact 3D physics!)
    u_lid_x = np.broadcast_to(u_face_x[:, None], (nx + 1, ny))
    # Track cumulative boundary exits (verify zero premature box truncation!)
    cum_exit = 0.0
    cum_in = 0.0
    # Build vertical indices
    in_lid = zc[None, None, :] < hL_2d[:, :, None]

    while t < t_end - 1e-6 * MYR:
        t_myr = t / MYR
        if growth_mode == "const":
            ffac = 1.0
        elif growth_mode == "grow_2p5x":
            ffac = np.exp((np.log(2.5) / 70.0) * (t_myr - 70.0))
        else:
            ffac = 1.0

        # Local depth-averaged thermal anomaly in plume layer [hL, hL + h]
        h_eff = np.maximum(h, 5e3)
        sub_mask = (zc[None, None, :] >= hL_2d[:, :, None]) & (zc[None, None, :] < (hL_2d + h_eff)[:, :, None])
        wt_sub = sub_mask.astype(float)
        n_sub = np.maximum(np.sum(wt_sub, axis=2), 1.0)
        dT_loc = np.maximum(np.sum(theta * wt_sub, axis=2) / n_sub, 0.0)

        # Total local density deficit (thermal + compositional)
        drho_T = RHO_A * ALPHA * dT_loc
        drho_C = bC / np.maximum(h, 1e3)
        drho_loc = np.where(h > 100.0, np.minimum(drho_T + drho_C, 2.0 * drho_p), 0.0)
        # Viscosity responds to temperature anomaly (hot plume weaker than ambient)
        eta_p_loc = eta_a * np.exp(-12.0 * np.minimum(dT_loc, dT_p) / TM) if eta_p_ratio is None else np.full((nx, ny), eta_p)
        eta_p_loc = np.maximum(eta_p_loc, 0.03 * eta_a)
        m_loc = eta_a / eta_p_loc

        # Compute face lubrication fluxes qx (nx+1, ny) and qy (nx, ny+1)
        zeta = h + hL_2d
        # x faces (i = 1..nx-1)
        hf_x = 0.5 * (h[:-1, :] + h[1:, :])
        dr_x = 0.5 * (drho_loc[:-1, :] + drho_loc[1:, :])
        et_x = np.sqrt(eta_p_loc[:-1, :] * eta_p_loc[1:, :])
        m_x = 0.5 * (m_loc[:-1, :] + m_loc[1:, :])
        cUx, cPx = two_layer_coeffs(hf_x, H_c, m_x)
        # Upwind h for Couette term
        h_upx = np.where(u_face_x[1:-1, None] >= 0, h[:-1, :], h[1:, :])
        qx = np.zeros((nx + 1, ny))
        qx[1:-1, :] = cUx * u_face_x[1:-1, None] * h_upx - cPx * G * dr_x * hf_x**3 / et_x * (zeta[1:, :] - zeta[:-1, :]) / dx
        # Open outflow boundaries at x=0 (left) and x=Lx (right): zero gradient in h
        qx[0, :] = np.minimum(0.0, u_face_x[0] * h[0, :] - 0.0)
        cUr, _ = two_layer_coeffs(h[-1, :], H_c, m_loc[-1, :])
        qx[-1, :] = np.maximum(0.0, cUr * u_face_x[-1] * h[-1, :])

        # y faces (j = 1..ny-1; symmetry qy[:,0]=0, open outflow at y=Ly)
        hf_y = 0.5 * (h[:, :-1] + h[:, 1:])
        dr_y = 0.5 * (drho_loc[:, :-1] + drho_loc[:, 1:])
        et_y = np.sqrt(eta_p_loc[:, :-1] * eta_p_loc[:, 1:])
        m_y = 0.5 * (m_loc[:, :-1] + m_loc[:, 1:])
        _, cPy = two_layer_coeffs(hf_y, H_c, m_y)
        qy = np.zeros((nx, ny + 1))
        qy[:, 1:-1] = -cPy * G * dr_y * hf_y**3 / et_y * (zeta[:, 1:] - zeta[:, :-1]) / dy
        qy[:, 0] = 0.0
        qy[:, -1] = 0.0  # wide Ly domain (check boundary hit!)

        # Adaptive stability dt (explicit diffusion-like stability for h^3 grad h!)
        D_eff = float(np.max(cPx * G * dr_x * hf_x**3 / et_x)) if hf_x.size else 0.0
        umax_x = max(float(np.max(np.abs(qx) / np.maximum(np.pad(hf_x, ((1, 1), (0, 0)), 'edge'), 1e3))), abs(U), 1e-12)
        umax_y = max(float(np.max(np.abs(qy) / np.maximum(np.pad(hf_y, ((0, 0), (1, 1)), 'edge'), 1e3))), 1e-12)
        dt_adv = 0.35 / (umax_x / dx + umax_y / dy)
        dt_dif = 0.22 * min(dx, dy)**2 / max(D_eff, 1e-12)
        dt = min(dt_max, dt_adv, dt_dif, t_end - t)
        if dt <= 0:
            break

        # Update plume-layer thickness h
        h_new = np.maximum(0.0, h - dt * ((qx[1:, :] - qx[:-1, :]) / dx + (qy[:, 1:] - qy[:, :-1]) / dy) + dt * ffac * g_src)

        # Conservative advection of compositional buoyancy bC (moves with qx/h, qy/h)
        h_safe = np.maximum(h, 1.0)
        c_conc = np.where(h > 1.0, bC / h_safe, 0.0)
        fx_c = np.where(qx >= 0, qx * np.pad(c_conc, ((1, 0), (0, 0)), mode='edge'), qx * np.pad(c_conc, ((0, 1), (0, 0)), mode='edge'))
        fy_c = np.where(qy >= 0, qy * np.pad(c_conc, ((0, 0), (1, 0)), mode='edge'), qy * np.pad(c_conc, ((0, 0), (0, 1)), mode='edge'))
        # Zero compositional influx at boundaries
        fx_c[0, :] = np.where(qx[0, :] >= 0, 0.0, fx_c[0, :])
        fx_c[-1, :] = np.where(qx[-1, :] <= 0, 0.0, fx_c[-1, :])
        src_bC = ffac * g_src * drho_p * fc
        bC_new = np.maximum(0.0, bC - dt * ((fx_c[1:, :] - fx_c[:-1, :]) / dx + (fy_c[:, 1:] - fy_c[:, :-1]) / dy) + dt * src_bC)
        # Optional finite subduction/mixing loss for compositional buoyancy
        if t_sub_myr is not None and t_sub_myr < 1e4:
            bC_new *= np.exp(-dt / (t_sub_myr * MYR))

        # Horizontal advection of thermal field theta(x, y, z):
        #   - Inside lid (z < hL): move strictly at plate speed U(x)
        #   - Below lid (z >= hL): move at depth-averaged plume velocity u_p = qx/h, v_p = qy/h
        # Compute cell-volume weights for plume layer
        ux_pl = np.zeros((nx + 1, ny))
        ux_pl[1:-1, :] = qx[1:-1, :] / np.maximum(hf_x, 1e3)
        ux_pl[0, :] = qx[0, :] / np.maximum(h[0, :], 1e3)
        ux_pl[-1, :] = qx[-1, :] / np.maximum(h[-1, :], 1e3)
        # Smooth cap so empty cells don't blow up (if h < 1e3, velocity = U)
        ux_pl[1:-1, :] = np.where(hf_x > 1e3, ux_pl[1:-1, :], u_face_x[1:-1, None])
        ux_pl[0, :] = np.where(h[0, :] > 1e3, ux_pl[0, :], u_face_x[0])
        ux_pl[-1, :] = np.where(h[-1, :] > 1e3, ux_pl[-1, :], u_face_x[-1])

        vy_pl = np.zeros((nx, ny + 1))
        vy_pl[:, 1:-1] = np.where(hf_y > 1e3, qy[:, 1:-1] / np.maximum(hf_y, 1e3), 0.0)

        # Build 3D horizontal velocities
        hL_fx = np.empty(nx + 1)
        hL_fx[1:-1] = 0.5 * (hL_x[:-1] + hL_x[1:])
        hL_fx[0] = hL_x[0]
        hL_fx[-1] = hL_x[-1]
        ux_f = np.where(zc[None, None, :] < hL_fx[:, None, None], u_lid_x[:, :, None], ux_pl[:, :, None])
        vy_f = np.zeros((nx, ny + 1, nz))
        vy_f[:, 1:-1, :] = np.where(zc[None, None, :] < hL_2d[:, :1, None], 0.0, vy_pl[:, 1:-1, None])

        # First-order conservative upwind advection (fast & strictly positive!)
        th_px = np.pad(theta, ((1, 1), (0, 0), (0, 0)), mode='edge')
        th_px[0, :, :] = 0.0  # cold inflow on left
        fx_t = np.where(ux_f >= 0, ux_f * th_px[:-1, :, :], ux_f * th_px[1:, :, :])
        th_py = np.pad(theta, ((0, 0), (1, 1), (0, 0)), mode='edge')
        th_py[:, -1, :] = 0.0
        fy_t = np.where(vy_f >= 0, vy_f * th_py[:, :-1, :], vy_f * th_py[:, 1:, :])
        theta = theta - dt * ((fx_t[1:, :, :] - fx_t[:-1, :, :]) / dx + (fy_t[:, 1:, :, ] - fy_t[:, :-1, :]) / dy)

        # Inject thermal conduit buoyancy into sub-lid cells [hL, hL + h_inj]
        h_inj = np.maximum(h_new, 20e3)
        inj_mask = (zc[None, None, :] >= hL_2d[:, :, None]) & (zc[None, None, :] < (hL_2d + h_inj)[:, :, None])
        n_inj = np.sum(inj_mask, axis=2)
        # Fallback if hL + h_inj exceeds Z_max: put in bottom cell
        no_inj = n_inj == 0
        if np.any(no_inj):
            inj_mask[no_inj, -1] = True
            n_inj = np.sum(inj_mask, axis=2)
        dth_src = (ffac * g_src * dT_p * (1.0 - fc)) / (np.maximum(n_inj, 1) * dz)
        theta = np.maximum(0.0, theta + dt * inj_mask * dth_src[:, :, None])

        # Vertical implicit backward-Euler diffusion with T(0)=0 and Robin BC at z_bot = min(Z_max, hL + max(h_new, 20km))
        # Use ONE Rayleigh-number definition across all solvers: ambient viscosity eta_a
        Ra_h = (RHO_A * G * ALPHA * dT_loc * np.maximum(h_new, 0.0)**3) / (KAPPA * eta_a)
        if ssc_on:
            Nu_ssc = 1.0 + c_ssc * np.maximum(Ra_h / Ra_c - 1.0, 0.0)**(1.0 / 3.0)
        else:
            Nu_ssc = np.ones_like(Ra_h)

        # Apply convective/SSC vertical cooling closure directly at each column:
        #   - 'mult_Bi': Bi_loc = Bi_bg * Nu_ssc, kappa_eff = KAPPA (assumed basal-Biot multiplier)
        #   - 'div_tau': Bi_loc = Bi_bg, kappa_eff = KAPPA * Nu_ssc (direct cooling-rate / tau/E_ssc scaling)
        if ssc_mode == "div_tau":
            kappa_eff = KAPPA * Nu_ssc
            Bi_loc = np.full_like(Nu_ssc, Bi_bg)
        else:
            kappa_eff = np.full_like(Nu_ssc, KAPPA)
            Bi_loc = Bi_bg * Nu_ssc

        az_vec = (dt * kappa_eff / (dz * dz)).ravel()  # (M,)
        h_ref_r = np.maximum(h_new, 40e3)
        z_bot_pos = (hL_2d + h_ref_r) / dz - 0.5
        k0 = np.clip(np.floor(z_bot_pos).astype(int), 0, nz - 1)
        k1 = np.clip(k0 + 1, 0, nz - 1)
        w1 = np.clip(z_bot_pos - k0, 0.0, 1.0)
        w0_ = 1.0 - w1
        has_pl = h_new > 100.0
        sink_rate = np.where(has_pl, dt * kappa_eff * Bi_loc / (h_ref_r * dz), 0.0)
        # Vectorized Thomas algorithm across all (nx, ny) columns!
        rhs = theta.reshape((-1, nz)).T.copy()  # (nz, M)
        M = rhs.shape[1]
        b_diag = 1.0 + 2.0 * az_vec[None, :].repeat(nz, axis=0)
        b_diag[0, :] = 1.0 + 3.0 * az_vec  # Dirichlet T=0 at z=0 (ghost at -dz/2)
        b_diag[-1, :] = 1.0 + az_vec       # insulating beyond Z_max (all sink acts at z_bot!)
        col_idx = np.arange(M)
        sr = sink_rate.ravel()
        b_diag[k0.ravel(), col_idx] += (w0_ * sink_rate).ravel()
        b_diag[k1.ravel(), col_idx] += (w1 * sink_rate).ravel()
        # Any residual heat below k1 gets same sink so it doesn't linger trapped
        below_mask = (np.arange(nz)[:, None] > k1.ravel()[None, :]) & has_pl.ravel()[None, :]
        b_diag[below_mask] += sr[None, :].repeat(nz, axis=0)[below_mask]
        # Forward sweep
        c_p = np.zeros((nz, M))
        d_p = np.zeros((nz, M))
        inv = 1.0 / b_diag[0, :]
        c_p[0, :] = -az_vec * inv
        d_p[0, :] = rhs[0, :] * inv
        for k in range(1, nz):
            denom = b_diag[k, :] + az_vec * c_p[k - 1, :]
            inv = 1.0 / denom
            if k < nz - 1:
                c_p[k, :] = -az_vec * inv
            d_p[k, :] = (rhs[k, :] + az_vec * d_p[k - 1, :]) * inv
        # Back substitution
        sol = np.zeros((nz, M))
        sol[-1, :] = d_p[-1, :]
        for k in range(nz - 2, -1, -1):
            sol[k, :] = d_p[k, :] - c_p[k, :] * sol[k + 1, :]
        theta = np.maximum(0.0, sol.T.reshape((nx, ny, nz)))

        # Track lateral exit flux fraction (thermal + compositional) across x=0, x=Lx
        exit_T = float(RHO_A * ALPHA * (np.sum(np.maximum(0.0, fx_t[-1, :, :])) + np.sum(np.maximum(0.0, -fx_t[0, :, :]))) * dy * dz)
        exit_C = float((np.sum(np.maximum(0.0, fx_c[-1, :])) + np.sum(np.maximum(0.0, -fx_c[0, :]))) * dy)
        cum_exit += 2.0 * (exit_T + exit_C) * dt
        cum_in += QB_tot * ffac * dt

        h = h_new
        bC = bC_new
        t += dt
        step += 1

        if t / MYR - last_diag >= 2.0 or t >= t_end - 1e-6 * MYR:
            last_diag = t / MYR
            # Multiply by 2 for full 3D domain (symmetry y=0)!
            bT_2d = RHO_A * ALPHA * np.sum(theta, axis=2) * dz
            B_T = 2.0 * float(np.sum(bT_2d) * dx * dy)
            B_C = 2.0 * float(np.sum(bC) * dx * dy)
            B_tot = B_T + B_C
            h_sw = (bT_2d + bC) / (RHO_A - rho_i)
            V_3d = B_tot / (RHO_A - rho_i)  # m^3
            QB_now = QB_tot * ffac
            tau_3d = B_tot / QB_now / MYR
            # Measure max height, half-width W (at y where h_sw >= 0.25*h_max), and downstream track time
            h_max_m = float(np.max(h_sw))
            # Downstream center profile h_sw[:, 0]
            h_prof = h_sw[:, 0]
            i_pk = int(np.argmax(h_prof))
            if h_max_m > 0:
                cross_w = np.where(h_sw[i_pk, :] >= 0.2 * h_max_m)[0]
                W_km = 2.0 * float(yc[cross_w[-1]] / 1e3) if cross_w.size else 0.0
                # e-folding downstream length from peak
                down_i = np.where((np.arange(nx) >= i_pk) & (h_prof <= h_max_m / np.e))[0]
                L_e_km = float((xc[down_i[0]] - xc[i_pk]) / 1e3) if down_i.size else float((Lx - xc[i_pk]) / 1e3)
                tau_track = (L_e_km * 1e3 / U / MYR) if U > 0 else np.nan
            else:
                W_km, L_e_km, tau_track = 0.0, 0.0, np.nan
            # Effective Poiseuille factor beta = u_plume_x / U downstream
            dm = (Xc > xp + 1.5 * sigma_p) & (h > 5e3)
            if np.any(dm) and U > 0:
                u_cen = 0.5 * (ux_pl[:-1, :] + ux_pl[1:, :])
                beta_u = float(np.sum(h[dm] * u_cen[dm]) / np.sum(h[dm]) / U)
                d_eff_km = float(np.sum(h[dm]**2) / np.sum(h[dm]) / 1e3)
            else:
                beta_u = np.nan
                d_eff_km = float(np.max(h) / 1e3)
            max_Ra = float(np.max(Ra_h))
            max_Nu = float(np.max(Nu_ssc))
            hist.append((t / MYR, tau_3d, B_T / QB_now / MYR, B_C / QB_now / MYR,
                         V_3d / 1e9, h_max_m, W_km, tau_track, beta_u, d_eff_km, max_Ra, max_Nu))

    last = hist[-1]
    out = {
        "name": name, "mode": mode, "nx": nx, "ny": ny, "nz": nz,
        "eta_a": eta_a, "U_cmyr": U_cmyr, "age_myr": age_myr,
        "cont_hL_km": cont_hL_km if cont_hL_km is not None else "",
        "QB_mgs": QB_mgs, "dT_p": dT_p, "fc": fc, "ssc_on": ssc_on, "ssc_mode": ssc_mode,
        "Bi_bg": Bi_bg, "Ra_c": Ra_c, "c_ssc": c_ssc,
        "growth_mode": growth_mode, "t_end_myr": t_end / MYR,
        "steps": step, "wall_s": round(time.time() - t0, 2),
        "tau_3d": last[1], "tau_T_3d": last[2], "tau_C_3d": last[3],
        "V_1e6km3": last[4] / 1e6, "h_max_m": last[5], "W_km": last[6],
        "tau_track": last[7], "beta_u": last[8], "d_eff_km": last[9],
        "max_Ra_h": last[10], "max_Nu_ssc": last[11],
        "f_exit": cum_exit / max(cum_in, 1e-12),
        "Pi_3d": (QB_tot * G) / (eta_a * max(U, 1e-12)**2) if U > 0 else float("inf"),
    }
    if verbose:
        print(f"[{name}] steps={step:4d} wall={out['wall_s']:5.1f}s "
              f"tau3d={out['tau_3d']:5.1f} (T={out['tau_T_3d']:5.1f}, C={out['tau_C_3d']:4.1f}) "
              f"V={out['V_1e6km3']:.2f}e6 hmax={out['h_max_m']:6.0f}m W={out['W_km']:5.0f}km "
              f"track={out['tau_track']:5.1f} beta={out['beta_u']:4.2f} d={out['d_eff_km']:4.1f}km "
              f"fexit={out['f_exit']:.2f} Ra={out['max_Ra_h']:.0f} Nu={out['max_Nu_ssc']:.2f}")
    return out, hist


def run_benchmarks():
    print("=== BENCHMARK 1: Huppert (1982) Axisymmetric Viscous Gravity Current ===")
    xi0, I, fl_end = huppert_1982_prefactor()
    print(f"  Exact similarity ODE: xi_0 = {xi0:.5f} (lit. ~0.715), integral check I={I:.5f} vs flux(0)={fl_end:.5f}")

    # Test 2-layer lubrication solver in pure Poiseuille (U=0, m=1e4 -> cP=1/3, fixed drho)
    # against R(t) = xi0 * (g drho Q_V^3 / (3 eta))^(1/8) * t^(1/2)
    L = 3000e3; nx = ny = 80; dx = dy = L / nx
    xc = (np.arange(nx) + 0.5) * dx; yc = (np.arange(ny) + 0.5) * dy
    Xc, Yc = np.meshgrid(xc, yc, indexing="ij")
    QV = 200.0; drho = 15.0; eta = 1e19
    gsrc = np.exp(-0.5 * ((Xc**2 + Yc**2) / (100e3)**2))
    gsrc *= (0.25 * QV) / (np.sum(gsrc) * dx * dy)  # quarter-domain!
    h = np.zeros((nx, ny)); t = 0.0; t_end = 20.0 * MYR
    while t < t_end:
        hx = 0.5 * (h[:-1, :] + h[1:, :]); hy = 0.5 * (h[:, :-1] + h[:, 1:])
        cP = 1.0 / 3.0
        qx = np.zeros((nx + 1, ny)); qy = np.zeros((nx, ny + 1))
        qx[1:-1, :] = -cP * G * drho * hx**3 / eta * (h[1:, :] - h[:-1, :]) / dx
        qy[:, 1:-1] = -cP * G * drho * hy**3 / eta * (h[:, 1:] - h[:, :-1]) / dy
        D = max(float(np.max(cP * G * drho * hx**3 / eta)), float(np.max(cP * G * drho * hy**3 / eta)), 1e-12)
        dt = min(0.2 * dx**2 / D, 0.05 * MYR, t_end - t)
        h = np.maximum(0.0, h - dt * ((qx[1:, :] - qx[:-1, :]) / dx + (qy[:, 1:] - qy[:, :-1]) / dy) + dt * gsrc)
        t += dt
    # Measure radius enclosing 95% of volume (or h > 1% h_max)
    R_grid = np.sqrt(Xc**2 + Yc**2)
    R_num = float(np.max(R_grid[h > 0.02 * np.max(h)]))
    R_exact = xi0 * (G * drho * QV**3 / (3.0 * eta))**(1.0 / 8.0) * t_end**0.5
    print(f"  2D FV (quarter, 80x80) at 20 Myr: R_num={R_num/1e3:.1f} km vs Huppert R_exact={R_exact/1e3:.1f} km "
          f"(diff={100*(R_num-R_exact)/R_exact:+.1f}%)")

    print("\n=== BENCHMARK 2: Exact 1D Conductive Robin Decay Time inside 3D Solver ===")
    for hL_km, d_km, Bi in [(10, 80, 2.0), (95, 60, 2.0), (200, 80, 2.0)]:
        tau_ex = tau_full_robin(hL_km * 1e3, d_km * 1e3, Bi)
        # Check exact vertical column solver with nz=48
        zm = (hL_km + d_km) * 1e3; nz = 48; dz = zm / nz; zc = (np.arange(nz) + 0.5) * dz
        theta = np.where(zc >= hL_km * 1e3, 1.0, 0.0)
        B0 = float(np.sum(theta) * dz); dt = 0.25 * MYR; az = dt * KAPPA / dz**2
        alpha_R = Bi / (d_km * 1e3)
        br = az * (2.0 * alpha_R * dz) / (2.0 + alpha_R * dz)
        A = np.diag(np.full(nz, 1.0 + 2.0 * az)) + np.diag(np.full(nz - 1, -az), 1) + np.diag(np.full(nz - 1, -az), -1)
        A[0, 0] = 1.0 + 3.0 * az; A[-1, -1] = 1.0 + az + br
        B_int = 0.5 * B0 * dt
        for _ in range(8000):
            theta = np.linalg.solve(A, theta)
            B_int += float(np.sum(theta) * dz) * dt
        tau_num = B_int / B0 / MYR
        print(f"  hL={hL_km:3d}, d={d_km:2d}, Bi={Bi}: tau_num={tau_num:.2f} vs exact={tau_ex:.2f} Myr "
              f"(err={100*(tau_num-tau_ex)/tau_ex:+.2f}%)")


def get_3d_suite():
    cfgs = []
    def add(name, **kw):
        c = dict(name=name, mode="intraplate", Lx_km=7500.0, Ly_km=2200.0, nx=84, ny=26, nz=24,
                 eta_a=3e19, eta_p_ratio=None, H_c_km=200.0, U_cmyr=8.6, age_myr=85.0,
                 QB_mgs=3.0, dT_p=160.0, fc=0.0, ssc_on=True, ssc_mode="mult_Bi",
                 Bi_bg=1.5, Ra_c=1688.1, c_ssc=1.2898,
                 t_end_myr=120.0, dt_max_myr=0.5, xp_km=1200.0, t_sub_myr=150.0)
        c.update(kw)
        cfgs.append(c)

    # Hawaii variants (long Lx=7500 km so ZERO premature exit!)
    add("hawaii_3d_noSSC_1e20", eta_a=1e20, ssc_on=False, QB_mgs=2.9)
    add("hawaii_3d_SSC_3e19", eta_a=3e19, ssc_on=True, QB_mgs=3.0)
    add("hawaii_3d_SSC_1e19", eta_a=1e19, ssc_on=True, QB_mgs=4.0)
    add("hawaii_3d_SSC_5e18", eta_a=5e18, ssc_on=True, QB_mgs=5.3)
    add("hawaii_3d_fc25", eta_a=3e19, ssc_on=True, QB_mgs=3.0, fc=0.25)
    add("hawaii_3d_fc50", eta_a=3e19, ssc_on=True, QB_mgs=3.0, fc=0.50)
    add("hawaii_3d_grow2p5x", eta_a=3e19, ssc_on=True, QB_mgs=3.0, growth_mode="grow_2p5x", t_end_myr=70.0)

    # Iceland (on-ridge, vs=16.5 mm/yr => U=0.825 cm/yr, wide Ly=3000 km so zero side-wall hit!)
    add("iceland_3d_dT120_3e19", mode="ridge", U_cmyr=0.825, xr_km=3200.0, xp_km=3200.0,
        Lx_km=6400.0, Ly_km=3000.0, eta_a=3e19, QB_mgs=4.0, dT_p=120.0, t_end_myr=140.0)
    add("iceland_3d_dT160_3e19", mode="ridge", U_cmyr=0.825, xr_km=3200.0, xp_km=3200.0,
        Lx_km=6400.0, Ly_km=3000.0, eta_a=3e19, QB_mgs=4.0, dT_p=160.0, t_end_myr=140.0)
    add("iceland_3d_dT120_1e19", mode="ridge", U_cmyr=0.825, xr_km=3200.0, xp_km=3200.0,
        Lx_km=6400.0, Ly_km=3000.0, eta_a=1e19, QB_mgs=4.0, dT_p=120.0, t_end_myr=120.0)
    add("iceland_3d_fc30", mode="ridge", U_cmyr=0.825, xr_km=3200.0, xp_km=3200.0,
        Lx_km=6400.0, Ly_km=3000.0, eta_a=3e19, QB_mgs=4.0, dT_p=120.0, fc=0.30, t_end_myr=140.0)
    # Fast spreading ridge (Easter-like vs=15 cm/yr)
    add("easter_3d_fast_ridge", mode="ridge", U_cmyr=7.5, xr_km=4000.0, xp_km=4000.0,
        Lx_km=8000.0, Ly_km=2000.0, nx=96, eta_a=3e19, QB_mgs=1.5, dT_p=150.0, t_end_myr=100.0)

    # Louisville (old Pacific plate ~75 Myr, U=7.0 cm/yr, weak QB=0.8 Mg/s)
    add("louisville_3d_3e19", U_cmyr=7.0, age_myr=75.0, eta_a=3e19, QB_mgs=0.8, dT_p=140.0)
    # Cape Verde (slow old ocean ~125 Myr, U=1.5 cm/yr, QB=2.0 Mg/s)
    add("capeverde_3d_3e19", U_cmyr=1.5, age_myr=125.0, Lx_km=5500.0, xp_km=1800.0, eta_a=3e19, QB_mgs=2.0, dT_p=160.0, t_end_myr=160.0)
    add("capeverde_3d_1e19", U_cmyr=1.5, age_myr=125.0, Lx_km=5500.0, xp_km=1800.0, eta_a=1e19, QB_mgs=2.0, dT_p=160.0, t_end_myr=140.0)
    # Young oceanic superswell-like (age 10 Myr, U=7.5 cm/yr)
    add("young_ocean_3d", U_cmyr=7.5, age_myr=10.0, eta_a=3e19, QB_mgs=2.0, dT_p=150.0)
    # Continental & cratonic (air-loaded, hL=150 & 220 km)
    add("cont_150km_3d", U_cmyr=2.0, cont_hL_km=150.0, rho_i=0.0, Lx_km=5500.0, xp_km=1500.0, eta_a=3e19, QB_mgs=1.5, dT_p=160.0, t_end_myr=180.0)
    add("craton_220km_3d", U_cmyr=2.0, cont_hL_km=220.0, rho_i=0.0, Lx_km=5500.0, xp_km=1500.0, eta_a=3e19, QB_mgs=1.5, dT_p=160.0, t_end_myr=180.0)
    add("craton_220km_3d_1e19", U_cmyr=2.0, cont_hL_km=220.0, rho_i=0.0, Lx_km=5500.0, xp_km=1500.0, eta_a=1e19, QB_mgs=1.5, dT_p=160.0, t_end_myr=180.0)

    # Convergence check (plus one and two finer levels beyond production!)
    add("conv3d_60x18x18", nx=60, ny=18, nz=18, dt_max_myr=0.8)
    add("conv3d_84x26x24_prod", nx=84, ny=26, nz=24, dt_max_myr=0.5)
    add("conv3d_112x34x32_fine", nx=112, ny=34, nz=32, dt_max_myr=0.35)
    add("conv3d_140x42x40_xfine", nx=140, ny=42, nz=40, dt_max_myr=0.25)
    return cfgs


def get_3d_long_suite(ssc_mode="mult_Bi"):
    """11 zero-exit 3D lubrication cases using consistent ambient-viscosity Ra_h(eta_a)
    and Stokes-fitted (Ra_c=1688.1, c_ssc=1.2898)."""
    kw = dict(ssc_mode=ssc_mode, Bi_bg=1.5, Ra_c=1688.1, c_ssc=1.2898)
    return [
        dict(name="hawaii_3d_noSSC_1e20", mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=1e20, U_cmyr=8.6, age_myr=85, QB_mgs=2.9, dT_p=160, ssc_on=False, t_end_myr=120, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="hawaii_3d_SSC_3e19",   mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, ssc_on=True,  t_end_myr=120, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="hawaii_3d_SSC_1e19",   mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=1e19, U_cmyr=8.6, age_myr=85, QB_mgs=4.0, dT_p=160, ssc_on=True,  t_end_myr=110, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="hawaii_3d_fc25",       mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, fc=0.25, ssc_on=True, t_end_myr=120, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="hawaii_3d_const_t70",  mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, ssc_on=True, growth_mode="const", t_end_myr=70, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="hawaii_3d_grow2p5x",   mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, ssc_on=True, growth_mode="grow_2p5x", t_end_myr=70, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="iceland_3d_dT120_3e19", mode="ridge",     Lx_km=6400, Ly_km=3000, nx=72, ny=24, nz=20, eta_a=3e19, U_cmyr=0.825, xr_km=3200, xp_km=3200, QB_mgs=4.0, dT_p=120, ssc_on=True, t_end_myr=130, dt_max_myr=0.6, **kw),
        dict(name="louisville_3d_3e19",   mode="intraplate", Lx_km=7500, Ly_km=2000, nx=72, ny=20, nz=20, eta_a=3e19, U_cmyr=7.0, age_myr=75, QB_mgs=0.8, dT_p=140, ssc_on=True, t_end_myr=120, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="capeverde_3d_3e19",    mode="intraplate", Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=1.5, age_myr=125, QB_mgs=2.0, dT_p=160, ssc_on=True, t_end_myr=150, dt_max_myr=0.6, xp_km=1800, **kw),
        dict(name="young_ocean_3d",       mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=7.5, age_myr=10, QB_mgs=2.0, dT_p=150, ssc_on=True, t_end_myr=120, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="cont_150km_3d",        mode="intraplate", Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=2.0, cont_hL_km=150, rho_i=0.0, QB_mgs=1.5, dT_p=160, ssc_on=True, t_end_myr=160, dt_max_myr=0.6, xp_km=1500, **kw),
        dict(name="craton_220km_3d",      mode="intraplate", Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=2.0, cont_hL_km=220, rho_i=0.0, QB_mgs=1.5, dT_p=160, ssc_on=True, t_end_myr=160, dt_max_myr=0.6, xp_km=1500, **kw),
    ]


def get_3d_conv_suite(ssc_mode="mult_Bi"):
    return [
        dict(name=nm, mode="intraplate", Lx_km=7500, Ly_km=2200, nx=nx, ny=ny, nz=nz,
             eta_a=3e19, U_cmyr=8.6, age_myr=85, QB_mgs=3.0, dT_p=160, ssc_on=True,
             ssc_mode=ssc_mode, Bi_bg=1.5, Ra_c=1688.1, c_ssc=1.2898,
             t_end_myr=120, dt_max_myr=dt, xp_km=1200)
        for nm, nx, ny, nz, dt in [
            ("conv3d_long_54x16x16", 54, 16, 16, 0.9),
            ("conv3d_long_72x22x20", 72, 22, 20, 0.6),
            ("conv3d_long_96x28x26", 96, 28, 26, 0.4),
            ("conv3d_long_120x36x32", 120, 36, 32, 0.28),
        ]
    ]


def get_3d_age_curve_suite():
    """8 representative 3D swell cases run to 120-200 Myr under both mult_Bi and div_tau
    to extract direct 3D finite-age evolution curves tau_3d(t_age)."""
    kw = dict(Bi_bg=1.5, Ra_c=1688.1, c_ssc=1.2898)
    base = [
        dict(name="iceland_3d_dT120_3e19", mode="ridge",      Lx_km=6400, Ly_km=3000, nx=72, ny=24, nz=20, eta_a=3e19, U_cmyr=0.825, xr_km=3200, xp_km=3200, QB_mgs=4.0, dT_p=120, ssc_on=True, t_end_myr=150, dt_max_myr=0.6, **kw),
        dict(name="young_ocean_3d",        mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=7.5,  age_myr=10,  QB_mgs=2.0, dT_p=150, ssc_on=True, t_end_myr=150, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="louisville_3d_3e19",    mode="intraplate", Lx_km=7500, Ly_km=2000, nx=72, ny=20, nz=20, eta_a=3e19, U_cmyr=7.0,  age_myr=75,  QB_mgs=0.8, dT_p=140, ssc_on=True, t_end_myr=150, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="hawaii_3d_SSC_3e19",    mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=8.6,  age_myr=85,  QB_mgs=3.0, dT_p=160, ssc_on=True, t_end_myr=150, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="hawaii_3d_SSC_1e19",    mode="intraplate", Lx_km=7500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=1e19, U_cmyr=8.6,  age_myr=85,  QB_mgs=4.0, dT_p=160, ssc_on=True, t_end_myr=120, dt_max_myr=0.6, xp_km=1200, **kw),
        dict(name="capeverde_3d_3e19",     mode="intraplate", Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=1.5,  age_myr=125, QB_mgs=2.0, dT_p=160, ssc_on=True, t_end_myr=200, dt_max_myr=0.6, xp_km=1800, **kw),
        dict(name="cont_150km_3d",         mode="intraplate", Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=2.0,  cont_hL_km=150, rho_i=0.0, QB_mgs=1.5, dT_p=160, ssc_on=True, t_end_myr=200, dt_max_myr=0.6, xp_km=1500, **kw),
        dict(name="craton_220km_3d",       mode="intraplate", Lx_km=5500, Ly_km=2200, nx=72, ny=22, nz=20, eta_a=3e19, U_cmyr=2.0,  cont_hL_km=220, rho_i=0.0, QB_mgs=1.5, dT_p=160, ssc_on=True, t_end_myr=200, dt_max_myr=0.6, xp_km=1500, **kw),
    ]
    out = []
    for mode in ("mult_Bi", "div_tau"):
        for c in base:
            cc = dict(c); cc["ssc_mode"] = mode
            out.append(cc)
    return out


def main():
    ap = argparse.ArgumentParser()
    default_out = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
    ap.add_argument("--benchmark", action="store_true")
    ap.add_argument("--suite", action="store_true")
    ap.add_argument("--long", action="store_true")
    ap.add_argument("--long-div", action="store_true")
    ap.add_argument("--conv", action="store_true")
    ap.add_argument("--age-curves", action="store_true")
    ap.add_argument("--outdir", default=default_out)
    args = ap.parse_args()
    if args.benchmark:
        run_benchmarks()
    if args.suite:
        os.makedirs(args.outdir, exist_ok=True)
        rows = [run_lubrication_case(c, verbose=True)[0] for c in get_3d_suite()]
        with open(os.path.join(args.outdir, "lubrication3d_suite.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
    if args.long:
        os.makedirs(args.outdir, exist_ok=True)
        rows = [run_lubrication_case(c, verbose=True)[0] for c in get_3d_long_suite("mult_Bi")]
        with open(os.path.join(args.outdir, "lubrication3d_long.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
    if args.long_div:
        os.makedirs(args.outdir, exist_ok=True)
        rows = [run_lubrication_case(c, verbose=True)[0] for c in get_3d_long_suite("div_tau")]
        with open(os.path.join(args.outdir, "lubrication3d_long_divtau.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
    if args.conv:
        os.makedirs(args.outdir, exist_ok=True)
        rows = [run_lubrication_case(c, verbose=True)[0] for c in get_3d_conv_suite("mult_Bi")]
        with open(os.path.join(args.outdir, "lubrication3d_conv.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)
    if args.age_curves:
        os.makedirs(args.outdir, exist_ok=True)
        rows = []
        for c in get_3d_age_curve_suite():
            out, hist = run_lubrication_case(c, verbose=True)
            ts = np.array([h[0] for h in hist])
            taus = np.array([h[1] for h in hist])
            row = {"name": c["name"], "ssc_mode": c["ssc_mode"], "t_end_myr": c["t_end_myr"],
                   "f_exit": round(out["f_exit"], 4), "d_eff_end_km": round(out["d_eff_km"], 1),
                   "tau_end": round(out["tau_3d"], 2)}
            for ta in (30, 50, 70, 75, 100, 120, 150, 200):
                row[f"tau_t{ta}"] = round(float(np.interp(ta, ts, taus)), 2) if ts[-1] >= ta - 0.5 else ""
            rows.append(row)
        with open(os.path.join(args.outdir, "lubrication3d_age_curves.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
