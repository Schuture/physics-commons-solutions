"""
mantle_models.py — Earth-calibrated 2D variable-viscosity thermochemical mantle
convection simulator for PC-002199 ("What causes slabs and mantle plumes to turn
near 1,000 km depth?").

Physical scales (exact Earth calibration):
  D        = 2900 km  (mantle depth, z in [0, 1] downward: z=0 surface, z=1 CMB)
  rho_0    = 4000 kg/m^3
  g        = 10 m/s^2
  alpha_0  = 2.5e-5 K^-1  (depth-dependent alpha(z) option: 3.0e-5 in UM, 2.5->1.2e-5 in LM)
  dT_0     = 1000 K       (dimensionless temperature perturbation Theta = (T - T_m)/dT_0)
  drho_0   = rho_0 * alpha_0 * dT_0 = 100 kg/m^3
  eta_0    = 1e21 Pa*s    (reference upper-mantle viscosity)
  kappa    = 1e-6 m^2/s   (thermal diffusivity => Ra_0 = 2.4389e7, kappa_tilde = 1/Ra_0)
  v_0      = drho_0 * g * D^2 / eta_0 = 8.41e-6 m/s = 26540.0 cm/yr
  t_0      = D / v_0 = 0.0109270 Myr

Every simulation returns rich, objective, mesh-convergent quantitative diagnostics for
slabs, plumes, or coupled slab+plume systems, plus optional field snapshots for plotting.
"""

import time
import numpy as np
import scipy.sparse.linalg as spla
from stokes2d import (
    assemble_stokes_matrix, solve_stokes,
    harmonic_vertex_viscosity, harmonic_vertex_viscosity_periodic_x,
    compute_strain_rate_invariant,
    advect_rk2_koren, build_diffusion_operators, apply_diffusion_step,
    init_markers, advect_markers_rk4, markers_to_grid_2fields
)

# Physical constants
D_KM = 2900.0
RHO0 = 4000.0
G_ACC = 10.0
ALPHA0 = 2.5e-5
DT0 = 1000.0
DRHO0 = RHO0 * ALPHA0 * DT0  # 100 kg/m^3
ETA0 = 1.0e21
KAPPA = 1.0e-6
V0_M_S = DRHO0 * G_ACC * (D_KM * 1e3)**2 / ETA0      # 8.41e-6 m/s
V0_CM_YR = V0_M_S * 100.0 * 365.25 * 86400.0         # 26540.0 cm/yr
T0_MYR = (D_KM * 1e3 / V0_M_S) / (365.25 * 86400.0 * 1e6)  # 0.010927 Myr
RA0 = DRHO0 * G_ACC * (D_KM * 1e3)**3 / (KAPPA * ETA0)     # 2.4389e7
KAPPA_TILDE = 1.0 / RA0                                    # 4.1002e-8


def alpha_profile(z_dim, depth_dependent=True):
    """Dimensionless thermal expansivity alpha(z)/alpha_0 (Ballmer et al. 2015 / Tosi et al. 2013)."""
    if not depth_dependent:
        return np.ones_like(z_dim)
    z660 = 660.0 / D_KM
    # Smooth transition across 660 km from 1.2 (3.0e-5) to 1.0 (2.5e-5), then linear to 0.48 (1.2e-5) at CMB
    s = 0.5 * (1.0 + np.tanh((z_dim - z660) / (30.0 / D_KM)))
    lm_lin = 1.0 + (0.48 - 1.0) * np.clip((z_dim - z660) / (1.0 - z660), 0.0, 1.0)
    return (1.0 - s) * 1.2 + s * lm_lin


def background_viscosity(X, Z, model='step', r_eta=30.0, z_jump_km=1000.0, h_jump_km=40.0,
                         z_peak_km=1400.0, sigma_hill_km=320.0,
                         lvz_params=None, beams_params=None):
    """
    Construct dimensionless background viscosity eta_bg(x, z) / eta_0.
    Models:
      - 'step': smooth 1D tanh increase from 1 to r_eta across z_jump_km (width h_jump_km).
      - 'hill': non-monotonic viscosity hill peaking at r_eta around z_peak_km, decaying to 1
                in upper mantle and to eta_cmb (default max(3, r_eta/10)) near CMB.
      - 'lvz':  background 660-km jump (1 -> r_eta) PLUS a localized low-viscosity pocket
                (eta_lvz_factor * r_eta) in z in [660, 1000 km], |x - x_lvz| < W_lvz/2 (Li et al. 2026).
      - 'beams': uniform pyrolitic background (1 above 660, eta_pyro_lm below 660) PLUS
                 high-viscosity BEAMS blocks (Phi * eta_pyro_lm) in z in [1000, 2200 km]
                 (handled dynamically via compositional markers if beams_params['dynamic'], or static).
    """
    z_km = Z * D_KM
    x_km = X * D_KM
    if model == 'step':
        if r_eta == 1.0:
            return np.ones_like(Z)
        s = 0.5 * (1.0 + np.tanh((z_km - z_jump_km) / h_jump_km))
        return np.exp(np.log(r_eta) * s)
    elif model == 'hill':
        # Log-Gaussian hill above 660 km baseline + mild deep floor (r_cmb = max(2.0, r_eta**0.25))
        r_cmb = max(2.0, r_eta**0.25)
        s660 = 0.5 * (1.0 + np.tanh((z_km - 660.0) / 50.0))
        base = np.exp(np.log(r_cmb) * s660)
        hill = np.exp((np.log(r_eta) - np.log(r_cmb)) * np.exp(-0.5 * ((z_km - z_peak_km) / sigma_hill_km)**2))
        return base * hill
    elif model == 'lvz':
        # Reference lower-mantle jump at 660 km (r_eta), carved out locally between 660 and 1000 km!
        s660 = 0.5 * (1.0 + np.tanh((z_km - 660.0) / 35.0))
        eta = np.exp(np.log(r_eta) * s660)
        p = lvz_params or {}
        x_c = p.get('x_center_km', 2900.0)
        w_half = p.get('half_width_km', 800.0)
        alpha_lvz = p.get('alpha_lvz', 0.1)  # eta_LVZ / eta_LM = 0.1 (cf. Li et al. 2026: [0.08, 0.5])
        z_bot = p.get('z_bot_km', 1000.0)
        # Smooth boxcar mask for LVZ in z in [660, z_bot], |x - x_c| < w_half
        mz = 0.5 * (1.0 + np.tanh((z_km - 660.0) / 30.0)) * 0.5 * (1.0 - np.tanh((z_km - z_bot) / 35.0))
        mx = 0.5 * (1.0 - np.tanh((np.abs(x_km - x_c) - w_half) / 80.0))
        mask = mz * mx
        # Multiply by alpha_lvz inside mask (log-linear blend)
        return eta * np.exp(np.log(alpha_lvz) * mask)
    elif model == 'beams':
        # Pyrolitic background: modest 660-km jump (r_pyro = 5), stiff BEAMS domains added via composition C_beams
        p = beams_params or {}
        r_pyro = p.get('r_pyro', 5.0)
        s660 = 0.5 * (1.0 + np.tanh((z_km - 660.0) / 40.0))
        return np.exp(np.log(r_pyro) * s660)
    else:
        raise ValueError(f"Unknown viscosity model: {model}")


def phase_660_buoyancy(Z, Theta, gamma_660_MPa_K=0.0, drho_660_kg_m3=350.0, h_660_km=35.0):
    """
    Compute dimensionless 660-km endothermic phase-transition buoyancy anomaly:
      df_ph = (drho_660 / DRHO0) * [Gamma_660(z, Theta) - Gamma_660(z, 0)]
    where Gamma_660 = 0.5 * (1 + tanh((z_km - 660 - (gamma_660/(rho0*g))*dT) / h_660_km)).
    Note sign: for gamma_660 < 0 and cold slab (Theta < 0), z_tr > 660 => Gamma(Theta) < Gamma(0)
               => df_ph < 0 (upward force opposing slab sinking!).
               For hot plume (Theta > 0), z_tr < 660 => Gamma(Theta) > Gamma(0)
               => df_ph > 0 (downward force opposing plume rising!).
    """
    if gamma_660_MPa_K == 0.0:
        return np.zeros_like(Z)
    z_km = Z * D_KM
    # Displacement dz_tr (km) = (gamma_660 [Pa/K] / (rho0*g [Pa/m])) * (Theta * DT0 [K]) / 1000
    # = (gamma_660_MPa_K * 1e6 / 4e4) * (Theta * 1000) / 1000 = 25.0 * gamma_660_MPa_K * Theta (km)
    dz_tr_km = (gamma_660_MPa_K * 1e6 / (RHO0 * G_ACC)) * (Theta * DT0) / 1e3
    gam_T = 0.5 * (1.0 + np.tanh((z_km - 660.0 - dz_tr_km) / h_660_km))
    gam_0 = 0.5 * (1.0 + np.tanh((z_km - 660.0) / h_660_km))
    return (drho_660_kg_m3 / DRHO0) * (gam_T - gam_0)


def init_slab_field(Xc, Zc, x_trench_km=2200.0, dip_deg=60.0, z_top_km=100.0, z_bot_km=540.0,
                    half_thick_km=60.0, dT_slab=-0.8):
    """
    Smooth inclined cold slab segment initially residing cleanly above 660 km (z in [100, 540 km]),
    dipping downward-right at angle dip_deg.
    """
    x_km = Xc * D_KM
    z_km = Zc * D_KM
    rad = np.deg2rad(dip_deg)
    # Unit tangent along slab (downward-right) and normal
    tx, tz = np.cos(rad), np.sin(rad)
    nx_v, nz_v = -tz, tx
    L_slab = (z_bot_km - z_top_km) / tz
    dx_s = x_km - x_trench_km
    dz_s = z_km - z_top_km
    s_along = dx_s * tx + dz_s * tz
    d_perp = dx_s * nx_v + dz_s * nz_v

    # Smooth along-slab window [0, L_slab] with rounded taper (taper = 45 km)
    w_along = 0.5 * (1.0 + np.tanh(s_along / 45.0)) * 0.5 * (1.0 - np.tanh((s_along - L_slab) / 45.0))
    w_perp = np.exp(-0.5 * (d_perp / half_thick_km)**2)
    return dT_slab * w_along * w_perp


def init_plume_field(Xc, Zc, x_plume_km=2900.0, z_head_km=2250.0, sigma_x_km=260.0,
                     dT_plume=0.5):
    """
    Smooth initial nascent broad lower-mantle plume stem/head rooted at the CMB
    (diameter ~600 km matching French & Romanowicz 2015 broad deep conduits),
    fed continuously by a fixed Gaussian basal thermal patch at z = D.
    """
    x_km = Xc * D_KM
    z_km = Zc * D_KM
    stem = np.exp(-0.5 * ((x_km - x_plume_km) / sigma_x_km)**2) * 0.5 * (1.0 + np.tanh((z_km - z_head_km) / 110.0))
    r2 = ((x_km - x_plume_km) / (1.25 * sigma_x_km))**2 + ((z_km - z_head_km) / 180.0)**2
    head = np.exp(-0.5 * r2)
    return dT_plume * np.maximum(stem, head)


def run_simulation(config):
    """
    Unified 2D mantle convection experiment runner.
    Config keys (with clean defaults):
      mode: 'slab' | 'plume' | 'coupled'
      nx, nz: grid resolution (e.g. 192, 96 for Lx=5800 km; 288, 96 for Lx=8700 km)
      Lx_km: horizontal domain width in km (default 5800.0; 8700.0 for coupled)
      t_end_Myr: total physical integration time in Myr
      cfl: advective CFL number (default 0.35)
      visc_model: 'step' | 'hill' | 'lvz' | 'beams'
      r_eta: viscosity ratio (default 30.0)
      z_jump_km: depth of viscosity jump (default 1000.0)
      h_jump_km: half-width of viscosity jump (default 40.0)
      z_peak_km, sigma_hill_km: for 'hill'
      lvz_params, beams_params: dicts for 'lvz' and 'beams'
      b_T: Arrhenius thermal viscosity exponent eta ~ exp(-b_T * Theta) (0 => depth-only; 3.5 => ~33x per 1000K)
      eta_min, eta_max: viscosity cutoff bounds (relative to eta_0)
      non_newtonian_n: power-law stress exponent (1.0 => Newtonian; 3.0 => dislocation creep)
      eps_ref_dimless: reference transition strain rate for non-Newtonian weakening
      depth_alpha: bool, use depth-dependent alpha(z) (default True)
      gamma_660: Clapeyron slope in MPa/K (default 0.0)
      drho_LM_kg_m3: lower-mantle compositional excess density below z_comp_km (default 0.0)
      z_comp_km: initial depth of LM compositional interface (default 1000.0)
      drho_plume_extra_kg_m3: extra intrinsic chemical density inside CMB plume source (default 0.0)
      plume_inherits_LM: bool, whether CMB plume carries ambient C_LM (True when drho_LM > 0, unless testing pyrolitic plume)
      bc_top: 'free_slip' | 'plate_sin' (u_top = U_plate_cm_yr * sin(pi*x/Lx))
      U_plate_cm_yr: plate velocity amplitude for 'plate_sin' (default 0.0)
      dT_slab, dip_deg, x_trench_km: slab parameters
      dT_plume, sigma_plume_km, x_plume_km: plume parameters
      save_snapshot: bool, return full final 2D fields (downsampled if needed) for plotting
      ppc: particles per cell per direction for MIC (default 3 -> 9 markers/cell when composition active)
    """
    t_wall0 = time.time()
    mode = config.get('mode', 'plume')
    Lx_km = float(config.get('Lx_km', 8700.0 if mode == 'coupled' else 5800.0))
    nx = int(config.get('nx', 192))
    nz = int(config.get('nz', 96))
    Lx = Lx_km / D_KM
    D = 1.0
    dx = Lx / nx
    dz = D / nz
    cfl = float(config.get('cfl', 0.35))
    t_end_Myr = float(config.get('t_end_Myr', 120.0))
    t_end = t_end_Myr / T0_MYR

    xc = (np.arange(nx) + 0.5) * dx
    zc = (np.arange(nz) + 0.5) * dz
    xv = np.arange(nx + 1) * dx
    zv = np.arange(nz + 1) * dz
    Xc, Zc = np.meshgrid(xc, zc, indexing='ij')
    Xv, Zv = np.meshgrid(xv, zv, indexing='ij')

    # Thermal expansivity
    depth_alpha = bool(config.get('depth_alpha', True))
    alpha_c = alpha_profile(Zc, depth_dependent=depth_alpha)

    # Background viscosity
    visc_model = config.get('visc_model', 'step')
    r_eta = float(config.get('r_eta', 30.0))
    z_jump_km = float(config.get('z_jump_km', 1000.0))
    h_jump_km = float(config.get('h_jump_km', 40.0))
    z_peak_km = float(config.get('z_peak_km', 1400.0))
    sigma_hill_km = float(config.get('sigma_hill_km', 320.0))
    lvz_params = config.get('lvz_params', None)
    beams_params = config.get('beams_params', None)

    eta_bg_c = background_viscosity(
        Xc, Zc, model=visc_model, r_eta=r_eta, z_jump_km=z_jump_km, h_jump_km=h_jump_km,
        z_peak_km=z_peak_km, sigma_hill_km=sigma_hill_km,
        lvz_params=lvz_params, beams_params=beams_params
    )

    b_T = float(config.get('b_T', 0.0))
    eta_min = float(config.get('eta_min', 0.05))
    eta_max = float(config.get('eta_max', 5e3))
    nn_n = float(config.get('non_newtonian_n', 1.0))
    eps_ref = float(config.get('eps_ref_dimless', 2e-3))

    gamma_660 = float(config.get('gamma_660', 0.0))
    drho_LM = float(config.get('drho_LM_kg_m3', 0.0))
    z_comp_km = float(config.get('z_comp_km', 1000.0))
    drho_p_extra = float(config.get('drho_plume_extra_kg_m3', 0.0))
    plume_inherits_LM = bool(config.get('plume_inherits_LM', True))

    # Top boundary condition (free-slip or imposed plate wind)
    bc_top_cfg = config.get('bc_top', 'free_slip')
    U_plate_cm_yr = float(config.get('U_plate_cm_yr', 0.0))
    if bc_top_cfg == 'plate_sin' and U_plate_cm_yr != 0.0:
        bc_top = 'velocity'
        u_top_arr = (U_plate_cm_yr / V0_CM_YR) * np.sin(np.pi * xv / Lx)
    else:
        bc_top = 'free_slip'
        u_top_arr = 0.0

    # Initialize Temperature perturbation Theta
    Theta = np.zeros((nx, nz), dtype=np.float64)
    x_trench_km = float(config.get('x_trench_km', 2000.0 if mode == 'coupled' else Lx_km * 0.38))
    x_plume_km = float(config.get('x_plume_km', 6300.0 if mode == 'coupled' else Lx_km * 0.50))
    dT_slab = float(config.get('dT_slab', -0.8))
    dip_deg = float(config.get('dip_deg', 60.0))
    dT_plume = float(config.get('dT_plume', 0.5))
    sigma_plume_km = float(config.get('sigma_plume_km', 260.0))

    if mode in ('slab', 'coupled'):
        Theta += init_slab_field(Xc, Zc, x_trench_km=x_trench_km, dip_deg=dip_deg, dT_slab=dT_slab)
    if mode in ('plume', 'coupled'):
        Theta += init_plume_field(Xc, Zc, x_plume_km=x_plume_km, sigma_x_km=sigma_plume_km, dT_plume=dT_plume)

    # Fixed basal plume thermal patch at bottom row (sustains steady plume buoyancy flux!)
    has_plume = (mode in ('plume', 'coupled'))
    if has_plume:
        bot_patch = dT_plume * np.exp(-0.5 * ((xc * D_KM - x_plume_km) / sigma_plume_km)**2)
    else:
        bot_patch = None

    # Initialize Compositional Fields via Marker-in-Cell (only if composition or BEAMS active)
    use_beams = (visc_model == 'beams')
    use_comp = (drho_LM != 0.0) or (drho_p_extra != 0.0) or use_beams
    C_LM = np.zeros((nx, nz), dtype=np.float64)
    C_p = np.zeros((nx, nz), dtype=np.float64)
    # 1D hydrostatic reference for C_LM (smoothly 0 above z_comp_km, 1 below)
    C_LM_ref = 0.5 * (1.0 + np.tanh((Zc * D_KM - z_comp_km) / 25.0)) if drho_LM != 0.0 else np.zeros((nx, nz))

    if use_comp:
        ppc = int(config.get('ppc', 3))
        mx, mz = init_markers(nx, nz, dx, dz, ppc_x=ppc, ppc_z=ppc, seed=42)
        mz_km = mz * D_KM
        mx_km = mx * D_KM
        if use_beams:
            # Field 1 = BEAMS compositional index (blocks in z in [1000, 2200 km] with gaps!)
            bp = beams_params or {}
            blocks = bp.get('blocks_x_km', [(400.0, 2200.0), (3600.0, 5400.0)])
            z_b_top = bp.get('z_top_km', 1000.0)
            z_b_bot = bp.get('z_bot_km', 2200.0)
            mc1 = np.zeros_like(mx)
            for (x0, x1) in blocks:
                in_blk = (mx_km >= x0) & (mx_km <= x1) & (mz_km >= z_b_top) & (mz_km <= z_b_bot)
                mc1[in_blk] = 1.0
            mc2 = np.zeros_like(mx)
        else:
            # Field 1 = C_LM (1 below z_comp_km, 0 above)
            mc1 = (mz_km >= z_comp_km).astype(np.float64)
            if has_plume and (not plume_inherits_LM):
                # Test pure pyrolitic plume rising from CMB through dense LM (sets C_LM=0 in plume root)
                in_p = (np.abs(mx_km - x_plume_km) < 1.5 * sigma_plume_km) & (mz_km > 2200.0)
                mc1[in_p] = 0.0
            # Field 2 = C_p (extra dense CMB chemical component inside plume source)
            mc2 = np.zeros_like(mx)
            if has_plume and drho_p_extra != 0.0:
                in_p = (np.abs(mx_km - x_plume_km) < 1.2 * sigma_plume_km) & (mz_km > 2250.0)
                mc2[in_p] = 1.0
        C_LM, C_p = markers_to_grid_2fields(mx, mz, mc1, mc2, nx, nz, dx, dz, C_LM, C_p)

    # Check whether viscosity is purely static (allows ONE-TIME LU factorization!)
    is_static_visc = (b_T == 0.0) and (nn_n == 1.0) and (not use_beams)
    lu_static = None
    rhs_bc_static = None
    meta_static = None

    def get_eta_fields(Theta_cur, C_beams_cur, eps_II=None):
        eta_c = eta_bg_c.copy()
        if use_beams:
            Phi = float((beams_params or {}).get('Phi', 30.0))
            # Apply compositional stiffening below 660 km (Br+Fp stability field, Ballmer et al. 2017)
            lm_mask = 0.5 * (1.0 + np.tanh((Zc * D_KM - 660.0) / 35.0))
            eta_c *= np.exp(np.log(Phi) * C_beams_cur * lm_mask)
        if b_T != 0.0:
            eta_c *= np.exp(-b_T * Theta_cur)
        if nn_n > 1.0 and eps_II is not None:
            # Composite diffusion + dislocation creep: eta_eff = eta_c / (1 + (eps_II / eps_ref)^(1 - 1/n))
            eta_c = eta_c / (1.0 + (eps_II / eps_ref)**(1.0 - 1.0 / nn_n))
        eta_c = np.clip(eta_c, eta_min, eta_max)
        eta_s = harmonic_vertex_viscosity(eta_c)
        return eta_c, eta_s

    if is_static_visc:
        eta_n, eta_s = get_eta_fields(Theta, C_LM)
        A_st, rhs_bc_static, meta_static = assemble_stokes_matrix(
            nx, nz, dx, dz, eta_n, eta_s, bc_top=bc_top, u_top=u_top_arr
        )
        lu_static = spla.splu(A_st)

    # Time integration loop
    t = 0.0
    step = 0
    max_steps = int(config.get('max_steps', 1200))
    dt_max_Myr = float(config.get('dt_max_Myr', 1.5))
    dt_max = dt_max_Myr / T0_MYR
    dt_prev = -1.0
    A_lhs = A_rhs = rhs_diff = None

    # Time-series diagnostic history
    history = []
    u = np.zeros((nx + 1, nz))
    w = np.zeros((nx, nz + 1))

    # Track initial cold buoyancy mass for slab penetration metric
    cold_init_mass = float(np.sum(np.maximum(-Theta, 0.0)) * dx * dz) if mode in ('slab', 'coupled') else 0.0

    while t < t_end and step < max_steps:
        # Compute cell-centered buoyancy force f_z (in units of DRHO0 * g)
        # Cold slab (Theta < 0) => f_z > 0 (downward); Hot plume (Theta > 0) => f_z < 0 (upward)
        fz_c = -alpha_c * Theta
        if gamma_660 != 0.0:
            fz_c += phase_660_buoyancy(Zc, Theta, gamma_660_MPa_K=gamma_660)
        if use_beams:
            drho_beams = float((beams_params or {}).get('drho_beams_kg_m3', 20.0))
            fz_c += (drho_beams / DRHO0) * (C_LM - np.mean(C_LM, axis=0, keepdims=True))
        else:
            if drho_LM != 0.0:
                fz_c += (drho_LM / DRHO0) * (C_LM - C_LM_ref)
            if drho_p_extra != 0.0:
                fz_c += (drho_p_extra / DRHO0) * C_p

        # Interpolate buoyancy to interior horizontal velocity faces (nx, nz-1)
        fz_faces = 0.5 * (fz_c[:, :-1] + fz_c[:, 1:])

        # Solve Stokes (with Picard iterations if non-Newtonian)
        if is_static_visc:
            u, w, p = solve_stokes(lu_static, rhs_bc_static, meta_static, fz_faces)
        elif nn_n == 1.0:
            eta_n, eta_s = get_eta_fields(Theta, C_LM)
            A_st, rhs_bc, meta = assemble_stokes_matrix(
                nx, nz, dx, dz, eta_n, eta_s, bc_top=bc_top, u_top=u_top_arr
            )
            u, w, p = solve_stokes(A_st, rhs_bc, meta, fz_faces)
        else:
            # Picard fixed-point iteration for non-Newtonian stress-dependent rheology
            eps_II = compute_strain_rate_invariant(u, w, dx, dz, bc_top=bc_top, u_top=u_top_arr) if step > 0 else np.full((nx, nz), eps_ref)
            u_old, w_old = u.copy(), w.copy()
            for pit in range(12):
                eta_n, eta_s = get_eta_fields(Theta, C_LM, eps_II=eps_II)
                A_st, rhs_bc, meta = assemble_stokes_matrix(
                    nx, nz, dx, dz, eta_n, eta_s, bc_top=bc_top, u_top=u_top_arr
                )
                u_new, w_new, p = solve_stokes(A_st, rhs_bc, meta, fz_faces)
                if pit > 0:
                    # Gentle under-relaxation if needed
                    num = np.linalg.norm(u_new - u_old) + np.linalg.norm(w_new - w_old)
                    den = np.linalg.norm(u_new) + np.linalg.norm(w_new) + 1e-30
                    if num / den < 1e-4:
                        u, w = u_new, w_new
                        break
                    u = 0.7 * u_new + 0.3 * u_old
                    w = 0.7 * w_new + 0.3 * w_old
                else:
                    u, w = u_new, w_new
                u_old, w_old = u.copy(), w.copy()
                eps_II = compute_strain_rate_invariant(u, w, dx, dz, bc_top=bc_top, u_top=u_top_arr)

        # Compute CFL timestep
        umax = float(np.max(np.abs(u)))
        wmax = float(np.max(np.abs(w)))
        dt_cfl = cfl / max(umax / dx + wmax / dz, 1e-12)
        dt = min(dt_cfl, dt_max, t_end - t)
        if dt <= 1e-12:
            break

        # Advect Temperature (RK2 Koren TVD) + Implicit Crank-Nicolson Diffusion
        # Use Dirichlet top cooling (Theta=0 at surface) for plume/coupled runs so top doesn't accumulate heat
        t_top_bc = 'dirichlet' if has_plume else 'neumann'
        Theta_adv = advect_rk2_koren(Theta, u, w, dx, dz, dt, periodic_x=False,
                                     top_bc=t_top_bc, top_val=0.0, bot_bc='neumann', bot_val=0.0)
        if abs(dt - dt_prev) / max(dt, 1e-12) > 0.15 or A_lhs is None:
            A_lhs, A_rhs, rhs_diff = build_diffusion_operators(
                nx, nz, dx, dz, KAPPA_TILDE, dt, periodic_x=False,
                top_bc=t_top_bc, top_val=0.0, bot_bc='neumann', bot_val=0.0
            )
            dt_prev = dt
        Theta = apply_diffusion_step(Theta_adv, A_lhs, A_rhs, rhs_diff)

        # Reinforce basal plume thermal source patch (continuous CMB thermal boundary layer)
        if has_plume:
            s_bot = np.exp(-((D_KM - Zc * D_KM) / 120.0)**2)
            target = bot_patch[:, None] * np.ones((1, nz))
            Theta = np.where(s_bot > 0.25, np.maximum(Theta, target * s_bot), Theta)

        # Advect compositional markers (RK4) and project to grid
        if use_comp:
            advect_markers_rk4(mx, mz, u, w, dx, dz, Lx, D, dt, False)
            # Replenish basal plume chemical source inside bottom 120 km if drho_p_extra != 0
            if (not use_beams) and has_plume and drho_p_extra != 0.0:
                in_src = (np.abs(mx * D_KM - x_plume_km) < 1.0 * sigma_plume_km) & (mz * D_KM > D_KM - 140.0)
                mc2[in_src] = 1.0
            C_LM, C_p = markers_to_grid_2fields(mx, mz, mc1, mc2, nx, nz, dx, dz, C_LM, C_p)

        t += dt
        step += 1

        if step % 20 == 0 or t >= t_end - 1e-9:
            t_myr = t * T0_MYR
            rec = {'step': step, 't_Myr': float(t_myr), 'vmax_cm_yr': float(max(umax, wmax) * V0_CM_YR)}
            if mode in ('slab', 'coupled'):
                cold = np.maximum(-Theta, 0.0)
                msum = float(np.sum(cold))
                if msum > 1e-12:
                    rec['slab_z_cm_km'] = float(np.sum(cold * Zc * D_KM) / msum)
                    rec['slab_frac_gt660'] = float(np.sum(cold[Zc * D_KM > 660.0]) / msum)
                    rec['slab_frac_gt1200'] = float(np.sum(cold[Zc * D_KM > 1200.0]) / msum)
            if has_plume:
                hot = np.maximum(Theta - 0.12, 0.0)
                if np.any(hot > 0):
                    # Shallowest depth reached by hot plume (5th percentile of hot buoyancy mass!)
                    zs_h = (Zc * D_KM).ravel()
                    ws_h = hot.ravel()
                    idx_s = np.argsort(zs_h)
                    cdf = np.cumsum(ws_h[idx_s]) / np.sum(ws_h)
                    rec['plume_z_top_km'] = float(zs_h[idx_s[np.searchsorted(cdf, 0.05)]])
            history.append(rec)

    # ------------------------------------------------------------------
    # Final Objective Quantitative Diagnostics
    # ------------------------------------------------------------------
    diag = {
        'mode': mode, 'nx': nx, 'nz': nz, 'Lx_km': Lx_km,
        'steps': step, 't_end_Myr': float(t * T0_MYR),
        'wall_s': float(time.time() - t_wall0),
        'div_max': float(np.max(np.abs((u[1:, :] - u[:-1, :]) / dx + (w[:, 1:] - w[:, :-1]) / dz))),
    }

    uc = 0.5 * (u[:-1, :] + u[1:, :])
    wc = 0.5 * (w[:, :-1] + w[:, 1:])

    # 1. Slab Diagnostics (cold Theta < 0 is sign-disjoint from hot plume Theta > 0; no x-clipping needed)
    if mode in ('slab', 'coupled'):
        cold = np.maximum(-Theta - 0.10, 0.0)
        msum = float(np.sum(cold))
        if msum > 1e-12:
            z_cm = float(np.sum(cold * Zc * D_KM) / msum)
            x_cm = float(np.sum(cold * Xc * D_KM) / msum)
            z_std = float(np.sqrt(np.sum(cold * (Zc * D_KM - z_cm)**2) / msum))
            x_std = float(np.sqrt(np.sum(cold * (Xc * D_KM - x_cm)**2) / msum))
            # 90th percentile depth (tip)
            zs_f = (Zc * D_KM).ravel(); ws_f = cold.ravel()
            idx_s = np.argsort(zs_f); cdf = np.cumsum(ws_f[idx_s]) / msum
            z_tip = float(zs_f[idx_s[np.searchsorted(cdf, 0.90)]])
            frac_660 = float(np.sum(cold[Zc * D_KM > 660.0]) / msum)
            frac_1200 = float(np.sum(cold[Zc * D_KM > 1200.0]) / msum)
            frac_660_1200 = float(np.sum(cold[(Zc * D_KM >= 660.0) & (Zc * D_KM <= 1200.0)]) / msum)
            aspect = x_std / max(z_std, 1.0)
            # Objective regime classification:
            if frac_660 < 0.30:
                slab_regime = 'stagnant_660'
            elif frac_1200 < 0.25 and z_cm <= 1150.0:
                slab_regime = 'stagnant_1000'
            elif frac_1200 < 0.45 and aspect > 1.8:
                slab_regime = 'flattened_1000'
            else:
                slab_regime = 'deep_penetrating'
            diag['slab'] = {
                'z_cm_km': z_cm, 'z_tip90_km': z_tip, 'x_cm_km': x_cm,
                'W_spread_km': float(2.0 * np.sqrt(3.0) * x_std),
                'H_thick_km': float(2.0 * np.sqrt(3.0) * z_std),
                'aspect_W_over_H': aspect,
                'frac_gt660': frac_660, 'frac_660_1200': frac_660_1200, 'frac_gt1200': frac_1200,
                'regime': slab_regime,
            }

    # 2. Plume Diagnostics (hot Theta > 0 is sign-disjoint from cold slab Theta < 0; no x-clipping needed)
    if has_plume:
        hot_all = np.maximum(Theta, 0.0)
        z_km_1d = zc * D_KM
        x_km_1d = xc * D_KM

        # Profile by depth j: centerline x_c(z), peak Theta_max(z), smooth integral width W_eff(z), peak upward speed -w(z), upward thermal flux F_z(z)
        x_cent = np.full(nz, np.nan)
        T_peak = np.zeros(nz)
        W_eff = np.full(nz, np.nan)
        w_up_peak = np.zeros(nz)
        flux_z = np.zeros(nz)

        for j in range(nz):
            row_T = hot_all[:, j]
            tmax = float(np.max(row_T))
            T_peak[j] = tmax
            flux_z[j] = float(np.sum(row_T * (-wc[:, j])) * dx * D_KM * V0_CM_YR)
            if tmax > 0.08:
                # Centerline weighted by positive excess above 0.25*tmax (smooth, avoids distant noise)
                w_row = np.maximum(row_T - 0.25 * tmax, 0.0)
                if np.sum(w_row) > 1e-12:
                    x_cent[j] = float(np.sum(w_row * x_km_1d) / np.sum(w_row))
                # Continuous integral equivalent width (exact sqrt(2*pi)*sigma for Gaussian, ZERO grid quantization!)
                W_eff[j] = float(np.sum(row_T) * dx * D_KM / tmax)
                # Flux-weighted mean upward velocity across conduit core (row_T >= 0.5*tmax)
                core = row_T >= 0.5 * tmax
                w_up_peak[j] = float(np.sum(row_T[core] * (-wc[core, j])) / np.sum(row_T[core]) * V0_CM_YR)

        m_lm = (z_km_1d >= 1450.0) & (z_km_1d <= 2050.0) & np.isfinite(W_eff)
        m_um = (z_km_1d >= 450.0) & (z_km_1d <= 800.0) & np.isfinite(W_eff)

        W_LM = float(np.nanmedian(W_eff[m_lm])) if np.any(m_lm) else np.nan
        W_UM = float(np.nanmedian(W_eff[m_um])) if np.any(m_um) else np.nan
        # Smooth lateral spread inside LMTZ (660-1150 km): max of integral width W_eff AND 2*sqrt(3)*x_std!
        m_lmpz_z = (z_km_1d >= 660.0) & (z_km_1d <= 1150.0)
        W_lmpz_band = []
        for j in np.where(m_lmpz_z)[0]:
            row_T = hot_all[:, j]
            if np.max(row_T) >= 0.12:
                w_r = np.maximum(row_T - 0.06, 0.0)
                xc_j = np.sum(w_r * x_km_1d) / np.sum(w_r)
                xstd_j = np.sqrt(np.sum(w_r * (x_km_1d - xc_j)**2) / np.sum(w_r))
                W_lmpz_band.append(float(2.0 * np.sqrt(3.0) * xstd_j))
        W_LMPZ_max = float(max(W_lmpz_band)) if W_lmpz_band else 0.0

        W_lm_band = []
        for j in np.where((z_km_1d >= 1500.0) & (z_km_1d <= 2000.0))[0]:
            row_T = hot_all[:, j]
            if np.max(row_T) >= 0.12:
                w_r = np.maximum(row_T - 0.06, 0.0)
                xc_j = np.sum(w_r * x_km_1d) / np.sum(w_r)
                xstd_j = np.sqrt(np.sum(w_r * (x_km_1d - xc_j)**2) / np.sum(w_r))
                W_lm_band.append(float(2.0 * np.sqrt(3.0) * xstd_j))
        W_LM_012 = float(np.median(W_lm_band)) if W_lm_band else np.nan

        w_LM = float(np.nanmedian(w_up_peak[m_lm])) if np.any(m_lm) else np.nan
        w_UM = float(np.nanmedian(w_up_peak[m_um])) if np.any(m_um) else np.nan

        F_LM = float(np.mean(flux_z[(z_km_1d >= 1350.0) & (z_km_1d <= 1700.0)]))
        F_600 = float(np.mean(flux_z[(z_km_1d >= 450.0) & (z_km_1d <= 650.0)]))
        flux_ratio = float(F_600 / F_LM) if F_LM > 1e-8 else 0.0

        # Shallowest depth reached by hot plume (Theta >= 0.12)
        hot12_z = np.where(T_peak >= 0.12)[0]
        z_top = float(z_km_1d[hot12_z[0]]) if len(hot12_z) > 0 else D_KM

        # Conduit tilt angles theta_L (1350-2200 km) and theta_U (450-950 km)
        def fit_tilt(z_lo, z_hi):
            m = (z_km_1d >= z_lo) & (z_km_1d <= z_hi) & np.isfinite(x_cent)
            if np.sum(m) < 4:
                return np.nan, np.nan
            slope = float(np.polyfit(z_km_1d[m], x_cent[m], 1)[0])
            return float(np.rad2deg(np.arctan(abs(slope)))), float(abs(slope))

        theta_L_deg, tan_L = fit_tilt(1350.0, 2200.0)
        theta_U_deg, tan_U = fit_tilt(450.0, 950.0)
        refract = float(tan_U / max(tan_L, 1e-4)) if (np.isfinite(tan_U) and np.isfinite(tan_L)) else np.nan

        j_1800 = int(np.argmin(np.abs(z_km_1d - 1800.0)))
        j_top_u = int(np.argmin(np.abs(z_km_1d - max(z_top + 100.0, 450.0))))
        x_offset_km = float(abs(x_cent[j_top_u] - x_cent[j_1800])) if (np.isfinite(x_cent[j_top_u]) and np.isfinite(x_cent[j_1800])) else np.nan

        u_etz_rms = float(np.sqrt(np.mean((uc[:, (z_km_1d >= 550.0) & (z_km_1d <= 1000.0)] * V0_CM_YR)**2)))
        u_lm_rms = float(np.sqrt(np.mean((uc[:, (z_km_1d >= 1350.0) & (z_km_1d <= 2400.0)] * V0_CM_YR)**2)))

        # Detect secondary offset upper-mantle plumes above 660 km when ponded!
        # Check peak hot temperature at z ~ 450 km vs LMPZ spread
        spread_ratio = float(W_LMPZ_max / W_LM_012) if (np.isfinite(W_LM_012) and W_LM_012 > 1.0) else 0.0
        if z_top > 1200.0 and flux_ratio < 0.25:
            plume_regime = 'deep_stalled'
        elif spread_ratio >= 1.65 and (flux_ratio < 0.45 or z_top >= 620.0):
            plume_regime = 'LMPZ_ponded'
        elif np.isfinite(theta_U_deg) and theta_U_deg > 25.0 and (np.isfinite(refract) and refract > 1.3):
            plume_regime = 'bent_at_1000'
        elif np.isfinite(W_UM) and np.isfinite(W_LM) and (W_UM / W_LM < 1.05) and (w_UM / max(w_LM, 1e-6) > 1.30):
            plume_regime = 'accelerated_thinned'
        else:
            plume_regime = 'penetrating_straight'

        diag['plume'] = {
            'z_top_km': z_top,
            'W_LM_eff_km': W_LM, 'W_UM_eff_km': W_UM,
            'width_ratio_aU_over_aL': float(W_UM / W_LM) if (np.isfinite(W_UM) and np.isfinite(W_LM) and W_LM > 0) else np.nan,
            'w_LM_cm_yr': w_LM, 'w_UM_cm_yr': w_UM,
            'vel_ratio_wU_over_wL': float(w_UM / w_LM) if (np.isfinite(w_UM) and np.isfinite(w_LM) and w_LM > 0) else np.nan,
            'W_LM_std_km': W_LM_012, 'W_LMPZ_max_km': W_LMPZ_max,
            'LMPZ_spread_ratio': spread_ratio,
            'flux_ratio_600_over_1500': flux_ratio,
            'theta_L_deg': theta_L_deg, 'theta_U_deg': theta_U_deg,
            'refraction_tanU_over_tanL': refract,
            'x_offset_km': x_offset_km,
            'u_ETZ_rms_cm_yr': u_etz_rms, 'u_LM_rms_cm_yr': u_lm_rms,
            'u_ETZ_over_u_LM': float(u_etz_rms / max(u_lm_rms, 1e-8)),
            'regime': plume_regime,
        }

    diag['history'] = history
    if config.get('save_snapshot', False):
        diag['snapshot'] = {
            'xc_km': xc * D_KM, 'zc_km': zc * D_KM,
            'Theta': Theta.astype(np.float32),
            'uc_cm_yr': (uc * V0_CM_YR).astype(np.float32),
            'wc_cm_yr': (wc * V0_CM_YR).astype(np.float32),
            'C_LM': C_LM.astype(np.float32),
            'C_p': C_p.astype(np.float32),
        }
    return diag
