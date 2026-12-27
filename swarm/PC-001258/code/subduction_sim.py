#!/usr/bin/env python3
"""
subduction_sim.py

Dynamic 2D incompressible Boussinesq subduction simulator comparing:
  - geom='annulus'  (G): 2D cylindrical-annulus whole-mantle model (R_CMB=3480 km, R_s=6371 km)
  - geom='periodic' (P): matched periodic flat Cartesian wrap (L=40030.17 km)
  - geom='box'      (R): matched regional Cartesian box (identical [-4000, +4000] km nodal corridor)

Calls compiled C/OpenBLAS kernel libstokes_slab.so for variational streamfunction
Stokes solves, Picard yield-stress iteration, conservative implicit thermal diffusion,
and RK2 marker-in-cell advection.
"""
import ctypes
import json
import math
import os
import time
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional, Tuple
import numpy as np
from scipy.special import erf

HERE = os.path.dirname(os.path.abspath(__file__))
LIB_PATH = os.path.join(HERE, "libstokes_slab.so")
_lib = None

SEC_PER_YR = 365.25 * 86400.0
SEC_PER_MYR = 1e6 * SEC_PER_YR
CMYR_TO_MS = 0.01 / SEC_PER_YR
MS_TO_CMYR = 1.0 / CMYR_TO_MS

R_S = 6371e3
R_CMB = 3480e3
D_MANTLE = R_S - R_CMB        # 2891 km
L_CIRC = 2.0 * math.pi * R_S  # 40030.1736 km


def get_lib():
    global _lib
    if _lib is not None:
        return _lib
    lib = ctypes.CDLL(LIB_PATH)
    c_dp = ctypes.POINTER(ctypes.c_double)
    c_ip = ctypes.POINTER(ctypes.c_int)

    lib.picard_stokes_solve.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        c_dp, c_dp,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_dp, c_dp, c_dp,
        ctypes.c_double, ctypes.c_double,
        c_ip, c_dp,
        ctypes.c_int, ctypes.c_double, ctypes.c_int,
        c_dp, c_dp, c_dp, c_dp, c_dp, c_dp,
    ]
    lib.picard_stokes_solve.restype = ctypes.c_int

    lib.diffuse_temperature_implicit.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        c_dp, c_dp,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_dp, c_dp,
    ]
    lib.diffuse_temperature_implicit.restype = ctypes.c_int

    lib.advect_markers_rk2.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        c_dp, c_dp,
        ctypes.c_double, ctypes.c_double,
        c_dp,
        ctypes.c_int, c_dp, c_dp, ctypes.c_double,
    ]
    lib.advect_markers_rk2.restype = None

    lib.markers_to_cells.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        c_dp, c_dp,
        ctypes.c_double,
        ctypes.c_int, c_dp, c_dp, c_dp, c_ip,
        c_dp, c_dp, c_dp, c_dp, c_ip,
    ]
    lib.markers_to_cells.restype = None

    lib.update_marker_temperatures.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        c_dp, c_dp,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        c_dp, c_dp,
        ctypes.c_int, c_dp, c_dp, c_dp,
    ]
    lib.update_marker_temperatures.restype = None

    _lib = lib
    return _lib


def _dp(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)) if a is not None else None


def _ip(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_int)) if a is not None else None


@dataclass
class SimConfig:
    case_id: str = "test"
    geom: str = "annulus"           # 'box', 'periodic', 'annulus'
    topology: str = "corridor"      # 'corridor' (with trailing slot) or 'two_plate' (antipodal ridge)
    op_bc: str = "none"             # 'none', 'fixed', 'driven'
    op_bc_vel_cmyr: float = 0.0     # constant driven OP velocity (cm/yr)
    op_bc_start_km: float = 1500.0  # start of Dirichlet OP BC in box mode
    gamma_660_MPaK: float = -2.0
    eta_lm_jump: float = 30.0
    eta_trail: float = 4e19
    eta_crust: float = 1e20
    h_crust_km: float = 25.0
    h_op_km: float = 90.0
    sy_op_MPa: float = 300.0
    sy_mantle_MPa: float = 300.0
    f_op_visc: float = 1.0          # viscosity multiplier for rigid craton test
    eta_max: float = 4e23
    eta_min: float = 4e19
    age_sp_myr: float = 80.0
    box_half_width_km: float = 4000.0
    far_field_age_myr: float = 80.0
    use_410: bool = False
    eta_weak_660: float = 1.0       # factor below 660 km (0.1 for 120-km weak layer)
    n_corridor: int = 121
    n_outer: int = 60
    nz: int = 57
    mpx: int = 3
    mpz: int = 3
    dt_max_myr: float = 0.25
    cfl: float = 0.35
    picard_tol: float = 0.02
    d_660_km: float = 30.0
    drho_660: float = 280.0
    t_end_myr: float = 55.0
    tag: str = ""
    # Transient step-switch parameters
    switch_time_myr: float = -1.0
    switch_eta_trail: float = -1.0
    switch_op_bc: str = ""
    # Time-varying driven velocity history [(t_myr, v_op_cmyr), ...]
    driven_hist: Optional[List[Tuple[float, float]]] = field(default=None, repr=False)


def build_grids(cfg: SimConfig):
    """Build identical corridor s_nodes in [-W, +W] across G/P/R and smooth stretched z_nodes."""
    W = cfg.box_half_width_km * 1e3
    # Corridor density peaked near s = -200 km (where trench retreats)
    n_dense = 20001
    s_grid = np.linspace(-W, W, n_dense)
    ws = 1.0 + 1.25 * np.exp(-((s_grid + 200e3) / 1350e3) ** 2)
    cdf = np.cumsum(ws)
    cdf = (cdf - cdf[0]) / (cdf[-1] - cdf[0])
    s_corr = np.interp(np.linspace(0.0, 1.0, cfg.n_corridor), cdf, s_grid)
    s_corr[0] = -W
    s_corr[-1] = W

    if cfg.geom == "box":
        s_nodes = s_corr
        L_domain = 2.0 * W
    else:
        # Wrap periodic outer domain from +W to L_CIRC - W using n_outer intervals
        # Smooth symmetric cosh/sin stretching matching ds at +/-W
        L_out = L_CIRC - 2.0 * W
        n_out = cfg.n_outer
        u = np.linspace(0.0, 1.0, n_out + 1)
        # Density higher near ends (u=0,1) and optionally near antipode (u=0.5) for two_plate
        u_dense = np.linspace(0.0, 1.0, 10001)
        w_out = 1.0 + 3.5 * (np.exp(-(u_dense / 0.14) ** 2) + np.exp(-((1.0 - u_dense) / 0.14) ** 2))
        if cfg.topology == "two_plate":
            w_out += 2.5 * np.exp(-((u_dense - 0.5) / 0.08) ** 2)
        c_out = np.cumsum(w_out)
        c_out = (c_out - c_out[0]) / (c_out[-1] - c_out[0])
        s_out_full = W + L_out * np.interp(u, c_out, u_dense)
        # Periodic nodes exclude the final duplicate node (s_out_full[-1] == L_CIRC - W == s_corr[0] + L_CIRC)
        s_nodes = np.concatenate([s_corr, s_out_full[1:-1]])
        L_domain = L_CIRC

    # Vertical grid z in [0, D_MANTLE], refined near lithosphere (z=0) and 660 km
    z_dense = np.linspace(0.0, D_MANTLE, 20001)
    wz = (
        1.0
        + 4.3 * np.exp(-(z_dense / 110e3) ** 2)
        + 1.85 * np.exp(-((z_dense - 660e3) / 180e3) ** 2)
    )
    cz = np.cumsum(wz)
    cz = (cz - cz[0]) / (cz[-1] - cz[0])
    z_nodes = np.interp(np.linspace(0.0, 1.0, cfg.nz), cz, z_dense)
    z_nodes[0] = 0.0
    z_nodes[-1] = D_MANTLE

    return np.ascontiguousarray(s_nodes, dtype=np.float64), np.ascontiguousarray(z_nodes, dtype=np.float64), L_domain


def init_markers(cfg: SimConfig, mode: int, s_nodes: np.ndarray, z_nodes: np.ndarray, L_domain: float):
    """Deterministic sub-cell marker initialization with thermal plates, initial slab proto-tip,
    weak oceanic crust, buoyant OP lithosphere, and far-field lithosphere."""
    nx = len(s_nodes)
    nz = len(z_nodes)
    ncx = (nx - 1) if mode == 0 else nx
    ncz = nz - 1
    mpx, mpz = cfg.mpx, cfg.mpz

    ds = np.empty(ncx, dtype=np.float64)
    ds[:-1] = np.diff(s_nodes[:ncx])
    if mode == 0:
        ds[-1] = s_nodes[-1] - s_nodes[-2]
    else:
        ds[-1] = s_nodes[0] + L_domain - s_nodes[-1]
    dz = np.diff(z_nodes)

    fx = (np.arange(mpx) + 0.5) / mpx
    fz = (np.arange(mpz) + 0.5) / mpz
    ms_list = []
    mz_list = []
    # Vectorized marker coordinates
    s_cell_base = s_nodes[:ncx, None] + ds[:, None] * fx[None, :]  # (ncx, mpx)
    z_cell_base = z_nodes[:-1, None] + dz[:, None] * fz[None, :]   # (ncz, mpz)
    ms_all = np.broadcast_to(s_cell_base[:, None, :, None], (ncx, ncz, mpx, mpz)).ravel()
    mz_all = np.broadcast_to(z_cell_base[None, :, None, :], (ncx, ncz, mpx, mpz)).ravel()
    ms = np.ascontiguousarray(ms_all, dtype=np.float64)
    mz = np.ascontiguousarray(mz_all, dtype=np.float64)
    nm = len(ms)

    # Physical constants
    Tm = 1300.0
    kappa = 1e-6
    h_crust = cfg.h_crust_km * 1e3
    h_op = cfg.h_op_km * 1e3

    # Signed arc distance s_rel in [-L_domain/2, +L_domain/2) centered at trench s=0
    if mode == 0:
        s_rel = ms.copy()
    else:
        s_rel = ((ms + 0.5 * L_domain) % L_domain) - 0.5 * L_domain

    # Default mantle temperature
    mT = np.full(nm, Tm, dtype=np.float64)
    mmat = np.zeros(nm, dtype=np.int32)  # 0=mantle, 1=oceanic crust, 2=OP, 3=far-field

    # 1. Subducting plate (SP): passive ridge at s_ridge, thickening toward trench s=0
    if cfg.topology == "two_plate":
        # Antipodal ridge at s_rel = -L_CIRC/2 (approx -20015 km)
        s_ridge = -0.5 * L_CIRC
        sp_mask = (s_rel >= s_ridge) & (s_rel <= 0.0)
        # Half-space age tapers smoothly near ridge (<1000 km from ridge), reaches age_sp_myr at trench
        dist_from_ridge = s_rel[sp_mask] - s_ridge
        age_sp = cfg.age_sp_myr * np.minimum(1.0, (dist_from_ridge / 3000e3))
        age_sp = np.maximum(age_sp, 1.0)
        h_th_sp = 2.0 * np.sqrt(kappa * age_sp * SEC_PER_MYR)
        mT[sp_mask] = Tm * erf(mz[sp_mask] / h_th_sp)
        # Oceanic crust on SP top
        crust_sp = sp_mask & (mz <= h_crust) & (s_rel > s_ridge + 300e3)
        mmat[crust_sp] = 1
    else:
        # Corridor topology: passive free ridge centered at s = -3000 km
        s_ridge = -3000e3
        sp_mask = (s_rel >= s_ridge) & (s_rel <= 0.0)
        dist_r = np.maximum(s_rel[sp_mask] - s_ridge, 0.0)
        # Linearly young near ridge (1 Myr -> age_sp_myr over first 1000 km), uniform age_sp beyond
        frac = np.minimum(1.0, dist_r / 1200e3)
        age_sp = 1.0 + (cfg.age_sp_myr - 1.0) * frac
        h_th_sp = 2.0 * np.sqrt(kappa * age_sp * SEC_PER_MYR)
        mT[sp_mask] = Tm * erf(mz[sp_mask] / h_th_sp)
        crust_sp = sp_mask & (mz <= h_crust) & (s_rel > s_ridge + 150e3)
        mmat[crust_sp] = 1

    # 2. Overriding plate (OP): s_rel > 0 up to trailing slot (s=3000 km in corridor) or antipode (two_plate)
    # Thermal scale from h_op_km via h_op = 2.2 * sqrt(kappa * t_op) => 2*sqrt(kappa*t_op) = h_op / 1.1
    h_th_op = h_op / 1.10
    if cfg.topology == "two_plate":
        op_end = 0.5 * L_CIRC
        op_mask = (s_rel > 0.0) & (s_rel < op_end)
        # Taper age near antipodal ridge
        dist_r_op = np.maximum(op_end - s_rel[op_mask], 0.0)
        taper = np.minimum(1.0, dist_r_op / 1500e3)
        h_eff = np.maximum(15e3, h_th_op * np.sqrt(np.maximum(taper, 0.02)))
        mT[op_mask] = Tm * erf(mz[op_mask] / h_eff)
        # Buoyant OP lithosphere prevents self-subduction of OP
        op_lith = op_mask & (mz <= h_op) & (s_rel < op_end - 300e3)
        mmat[op_lith] = 2
    else:
        s_trail_0 = 3000e3
        s_trail_1 = 3250e3
        op_mask = (s_rel > 0.0) & (s_rel < s_trail_0)
        mT[op_mask] = Tm * erf(mz[op_mask] / h_th_op)
        op_lith = op_mask & (mz <= h_op)
        mmat[op_lith] = 2

        # Far-field lithosphere outside [-3000, +3250] km: applied identically inside [-4000, +4000] km
        # across R, P, and G when far_field_age_myr > 0 so R_pin vs G_pin is strictly matched.
        ff_mask = (s_rel < s_ridge) | (s_rel > s_trail_1)
        if cfg.far_field_age_myr > 0.0:
            h_th_ff = 2.0 * np.sqrt(kappa * cfg.far_field_age_myr * SEC_PER_MYR)
            dist_ff_l = np.maximum(s_ridge - s_rel, 0.0)
            dist_ff_r = np.maximum(s_rel - s_trail_1, 0.0)
            dist_ff = np.where(s_rel < s_ridge, dist_ff_l, dist_ff_r)
            taper = np.minimum(1.0, dist_ff / 250e3)
            h_eff = np.maximum(12e3, h_th_ff * np.sqrt(np.maximum(taper, 0.01)))
            mT[ff_mask] = Tm * erf(mz[ff_mask] / h_eff[ff_mask])
            ff_lith = ff_mask & (mz <= 95e3) & (dist_ff >= 100e3)
            mmat[ff_lith] = 3

    # 3. Initial proto-slab dipping at 35 deg from trench s=0 down to z_tip_0 = 240 km
    # Centerline: circular bend from (s=0, z=0) with radius R_b = 220 km down to dip=35 deg, then straight to z=240 km
    dip = math.radians(35.0)
    z_tip0 = 240e3
    h_th_slab = 2.0 * np.sqrt(kappa * cfg.age_sp_myr * SEC_PER_MYR)
    # Slab top interface curve s_int(z) for z in [0, z_tip0]:
    # Smooth curved bend: s_int(z) = z / tan(dip) for z >= 0 (with gentle initial nose at s=0)
    # Better: circular arc of radius R_b = 260 km tangent to surface at s = -40 km, transitioning to dip=38 deg
    s_bend0 = -30e3
    R_b = 280e3
    # For markers in the slab box (s_rel in [-300 km, +450 km], z in [0, z_tip0 + 30 km]):
    cand = (s_rel >= -300e3) & (s_rel <= 450e3) & (mz <= z_tip0 + 20e3)
    sc = s_rel[cand]
    zc = mz[cand]
    # Distance from circular arc centered at (s_bend0, R_b):
    dx_b = sc - s_bend0
    dz_b = zc - R_b
    rad_b = np.sqrt(dx_b**2 + dz_b**2)
    # Angle from vertical upward (0 at top of circle s=s_bend0, z=0; increases clockwise into mantle)
    theta_b = np.arctan2(dx_b, R_b - zc)
    # Normal distance into slab from top interface (positive downward into cold slab core, negative above interface)
    d_in = R_b - rad_b
    # Arc extends from theta_b = 0 to theta_max = dip_end (say 52 deg -> z = 280*(1-cos52) = 108 km -> wait, use R_b = 350 km, theta_max = 58 deg => z_top = 350*(1-cos58)=164 km, s_top=267 km, z_bot = 245 km!)
    # Let's use simple clean tilted proto-slab for z > 0 with smooth circular bend of R_b = 340 km up to theta = 55 deg (z_top = 145 km) + straight extension to z_tip0 = 240 km!
    R_b = 340e3
    th_max = math.radians(52.0)
    dx_b = sc - s_bend0
    dz_b = zc - R_b
    rad_b = np.sqrt(dx_b**2 + dz_b**2)
    th_b = np.arctan2(dx_b, R_b - zc)
    s_join = s_bend0 + R_b * math.sin(th_max)
    z_join = R_b * (1.0 - math.cos(th_max))
    # Tangential & normal coordinates along straight extension beyond (s_join, z_join)
    tx, tz = math.cos(th_max), math.sin(th_max)  # unit tangent along slab interface downward
    nx_u, nz_u = -tz, tx                          # unit inward normal pointing into slab (down-left)
    ds_ext = sc - s_join
    dz_ext = zc - z_join
    along_ext = ds_ext * tx + dz_ext * tz
    d_in_ext = ds_ext * nx_u + dz_ext * nz_u

    # Select bend region vs straight extension
    in_bend = (th_b >= 0.0) & (th_b <= th_max) & (rad_b <= R_b) & (rad_b >= R_b - 130e3)
    len_ext = (z_tip0 - z_join) / tz
    in_ext = (along_ext >= 0.0) & (along_ext <= len_ext) & (d_in_ext >= 0.0) & (d_in_ext <= 130e3)

    in_slab = in_bend | in_ext
    d_norm = np.where(in_bend, R_b - rad_b, d_in_ext)

    # Cold slab thermal profile (only cool markers colder than existing background, don't erase OP above)
    T_slab = Tm * erf(np.maximum(d_norm, 0.0) / h_th_slab)
    cand_idx = np.where(cand)[0]
    slab_idx = cand_idx[in_slab]
    mT[slab_idx] = np.minimum(mT[slab_idx], T_slab[in_slab])
    # Clear OP tag inside slab core and apply weak oceanic crust along top h_crust of proto-slab
    mmat[slab_idx] = np.where(d_norm[in_slab] <= h_crust, 1, 0)

    # Also ensure OP right next to trench doesn't overlap the weak crust channel
    # (already cleared by mmat[slab_idx] = 1 for d_norm <= h_crust)

    return ms, mz, mT, mmat


def run_simulation(cfg: SimConfig, save_json: Optional[str] = None, save_snap: Optional[str] = None):
    """Run one complete dynamic subduction simulation and return (summary_dict, full_dict)."""
    t_wall0 = time.perf_counter()
    lib = get_lib()

    mode_map = {"box": 0, "periodic": 1, "annulus": 2}
    mode = mode_map[cfg.geom]
    s_nodes, z_nodes, L_domain = build_grids(cfg)
    nx = len(s_nodes)
    nz = len(z_nodes)
    ncx = (nx - 1) if mode == 0 else nx
    ncz = nz - 1

    ds = np.empty(ncx, dtype=np.float64)
    ds[:-1] = np.diff(s_nodes[:ncx])
    if mode == 0:
        ds[-1] = s_nodes[-1] - s_nodes[-2]
    else:
        ds[-1] = s_nodes[0] + L_domain - s_nodes[-1]
    dz = np.diff(z_nodes)
    sc = s_nodes[:ncx] + 0.5 * ds
    zc = 0.5 * (z_nodes[:-1] + z_nodes[1:])
    rc = R_S - zc
    dA_cell = (rc[None, :] / R_S * ds[:, None] * dz[None, :]) if mode == 2 else (ds[:, None] * dz[None, :])
    dA_cell_geom = (rc[None, :] * (ds[:, None] / R_S) * dz[None, :]) if mode == 2 else (ds[:, None] * dz[None, :])

    # Corridor slice for diagnostics & snapshots (identical [-W, +W] across G/P/R)
    ncx_corr = cfg.n_corridor - 1
    sc_corr = sc[:ncx_corr]

    # Signed arc coordinate of cell centers in [-L/2, +L/2)
    if mode == 0:
        sc_rel = sc.copy()
    else:
        sc_rel = ((sc + 0.5 * L_domain) % L_domain) - 0.5 * L_domain

    # Depth-dependent viscosity multiplier f_LM(z) (smooth tanh jump at 660 km + optional weak layer)
    f_lm_z = 1.0 + (cfg.eta_lm_jump - 1.0) * 0.5 * (1.0 + np.tanh((zc - 660e3) / 30e3))
    if cfg.eta_weak_660 < 1.0:
        # Reduced-viscosity layer of thickness 120 km immediately below 660 km (660..780 km)
        w_layer = 0.5 * (1.0 + np.tanh((zc - 660e3) / 15e3)) * 0.5 * (1.0 - np.tanh((zc - 780e3) / 15e3))
        f_lm_z = f_lm_z * np.exp(w_layer * math.log(cfg.eta_weak_660))

    # Constants
    rho0 = 3300.0
    alpha = 3e-5
    Tm = 1300.0
    g_acc = 9.81
    kappa = 1e-6
    eta0 = 4e20
    fk_b = math.log(1e4)
    drho_op = -50.0  # compositional buoyancy preventing OP self-subduction
    z660 = 660e3
    d660 = cfg.d_660_km * 1e3
    gamma660 = cfg.gamma_660_MPaK * 1e6  # Pa/K
    # Optional exothermic 410-km phase transition (drho=200 kg/m^3, gamma=+2.5 MPa/K, d=25 km)
    z410 = 410e3
    d410 = 25e3
    drho410 = 200.0
    gamma410 = 2.5e6

    # Trailing weak/pinned Eulerian slot mask (corridor topology only)
    trail_mask = np.zeros((ncx, ncz), dtype=bool)
    if cfg.topology == "corridor":
        trail_mask = (sc_rel[:, None] >= 3000e3) & (sc_rel[:, None] <= 3250e3) & (zc[None, :] <= 110e3)

    # OP Dirichlet BC node mask (box mode only, s >= op_bc_start_km)
    op_bc_mask = np.zeros(nx, dtype=np.int32)
    op_bc_psi1 = np.zeros(nx, dtype=np.float64)

    def update_op_bc(op_bc_mode: str, vel_cmyr: float):
        op_bc_mask[:] = 0
        op_bc_psi1[:] = 0.0
        if mode == 0 and op_bc_mode in ("fixed", "driven"):
            u_ms = 0.0 if op_bc_mode == "fixed" else (vel_cmyr * CMYR_TO_MS)
            s_start = cfg.op_bc_start_km * 1e3
            # Apply on interior nodes s_nodes[i] >= s_start up to s <= 3100 km (OP body)
            for i in range(1, nx - 1):
                if s_nodes[i] >= s_start and s_nodes[i] <= 3250e3:
                    op_bc_mask[i] = 1
                    op_bc_psi1[i] = u_ms * dz[0]

    # Driven velocity interpolator if time-varying history supplied
    drv_t = None
    drv_v = None
    if cfg.driven_hist is not None and len(cfg.driven_hist) > 0:
        arr = np.asarray(cfg.driven_hist, dtype=np.float64)
        drv_t = arr[:, 0]
        drv_v = arr[:, 1]

    # Initialize markers
    ms, mz, mT, mmat = init_markers(cfg, mode, s_nodes, z_nodes, L_domain)
    nm = len(ms)

    # Allocate work arrays
    T_cell = np.full((ncx, ncz), Tm, dtype=np.float64)
    T_new = np.empty_like(T_cell)
    f_crust = np.zeros((ncx, ncz), dtype=np.float64)
    f_op = np.zeros((ncx, ncz), dtype=np.float64)
    f_ff = np.zeros((ncx, ncz), dtype=np.float64)
    cnt_cell = np.zeros((ncx, ncz), dtype=np.int32)

    psi = np.zeros((nx, nz), dtype=np.float64)
    ux = np.zeros((ncx, ncz), dtype=np.float64)
    uz = np.zeros((ncx, ncz), dtype=np.float64)
    eta_eff = np.full((ncx, ncz), eta0, dtype=np.float64)
    eII_c = np.zeros((ncx, ncz), dtype=np.float64)
    eII_n = np.zeros((nx, nz), dtype=np.float64)

    # Reference depth for slab diagnostics
    z_slab_min = max(220e3, (cfg.h_op_km + 60.0) * 1e3)
    j_slab_mask = zc >= z_slab_min
    j_lm_mask = zc >= 750e3
    j_deep_mask = zc >= 1000e3
    j_tz_mask = (zc >= 500e3) & (zc <= 780e3)
    j_dlm_mask = zc >= 1200e3

    # Precompute surface/deep-LM weights for NNR and deep-LM frames
    w_surf = ds.copy()
    w_dlm = dA_cell_geom[:, j_dlm_mask]
    w_dlm_sum = float(np.sum(w_dlm))
    # Angular velocity conversion weights for annulus rigid-body frame shift:
    # u_theta(r) -> u_theta(r) - omega * r, where omega minimizes weighted L2 of surface or deep-LM u_theta
    r_surf = rc[0]
    r_dlm = rc[j_dlm_mask]
    denom_dlm_ang = float(np.sum(w_dlm * (r_dlm[None, :] ** 2))) if mode == 2 else w_dlm_sum

    # Time loop
    t_myr = 0.0
    t_end = cfg.t_end_myr
    step = 0
    history = []
    snap_mid = None
    cur_eta_trail = cfg.eta_trail
    cur_op_bc = cfg.op_bc

    # Precompute phase background Gamma(z, Tm)
    gamma_bg_660 = 0.5 * (1.0 + np.tanh((zc - z660) / d660))
    gamma_bg_410 = 0.5 * (1.0 + np.tanh((zc - z410) / d410)) if cfg.use_410 else None

    # Indices for corridor diagnostic region
    s_trench_prev = 0.0

    while True:
        # Handle transient step switches
        if cfg.switch_time_myr > 0.0 and t_myr >= cfg.switch_time_myr:
            if cfg.switch_eta_trail > 0.0:
                cur_eta_trail = cfg.switch_eta_trail
            if cfg.switch_op_bc:
                cur_op_bc = cfg.switch_op_bc

        # Update OP Dirichlet BC
        if cur_op_bc == "driven" and drv_t is not None:
            v_drv = float(np.interp(t_myr, drv_t, drv_v))
            update_op_bc("driven", v_drv)
        else:
            update_op_bc(cur_op_bc, cfg.op_bc_vel_cmyr)

        # 1. Interpolate markers -> cell centers
        lib.markers_to_cells(
            mode, nx, nz, _dp(s_nodes), _dp(z_nodes), L_domain,
            nm, _dp(ms), _dp(mz), _dp(mT), _ip(mmat),
            _dp(T_cell), _dp(f_crust), _dp(f_op), _dp(f_ff), _ip(cnt_cell),
        )

        # 2. Compute density and viscous (pre-yield) viscosity on cells
        dT = T_cell - Tm
        # Thermal + compositional OP buoyancy
        rho = rho0 * (1.0 - alpha * dT) + drho_op * f_op
        # 660-km phase buoyancy
        z_eff_660 = zc[None, :] - z660 - (gamma660 * dT) / (rho0 * g_acc)
        gamma_660 = 0.5 * (1.0 + np.tanh(z_eff_660 / d660))
        rho += cfg.drho_660 * (gamma_660 - gamma_bg_660[None, :])
        if cfg.use_410:
            z_eff_410 = zc[None, :] - z410 - (gamma410 * dT) / (rho0 * g_acc)
            gamma_410 = 0.5 * (1.0 + np.tanh(z_eff_410 / d410))
            rho += drho410 * (gamma_410 - gamma_bg_410[None, :])

        # Frank-Kamenetskii mantle viscosity
        eta_m = eta0 * f_lm_z[None, :] * np.exp(-fk_b * (dT / Tm))
        # Rigid OP / far-field viscosity enhancement if f_op_visc > 1
        if cfg.f_op_visc != 1.0:
            eta_m = np.where((f_op > 0.25) | (f_ff > 0.25), eta_m * cfg.f_op_visc, eta_m)
        eta_m = np.clip(eta_m, cfg.eta_min, cfg.eta_max)

        # Weak oceanic crust (geometric mixing for z <= 250 km; eclogitizes below 250 km)
        shallow_mask = zc[None, :] <= 250e3
        fc_active = np.where(shallow_mask, f_crust, 0.0)
        if np.any(fc_active > 0.0):
            eta_visc = np.exp((1.0 - fc_active) * np.log(eta_m) + fc_active * math.log(cfg.eta_crust))
        else:
            eta_visc = eta_m

        # Trailing Eulerian slot viscosity (free vs pinned OP)
        if cfg.topology == "corridor":
            eta_visc[trail_mask] = cur_eta_trail

        # Yield stress field (separate sy_op for OP lithosphere vs sy_mantle for slab/mantle)
        sy_m_pa = cfg.sy_mantle_MPa * 1e6
        sy_op_pa = cfg.sy_op_MPa * 1e6
        if sy_op_pa != sy_m_pa:
            sy_cell = np.where((f_op > 0.25) | (f_ff > 0.25), sy_op_pa, sy_m_pa)
        else:
            sy_cell = np.full((ncx, ncz), sy_m_pa, dtype=np.float64)
        # Prevent yielding inside pinned trailing slot so eta_trail stays effective
        if cfg.topology == "corridor" and cur_eta_trail > 1e22:
            sy_cell[trail_mask] = 1e12

        # 3. Solve nonlinear Picard Stokes system in C
        eta_max_run = max(cfg.eta_max, cur_eta_trail)
        it_p = lib.picard_stokes_solve(
            mode, nx, nz, _dp(s_nodes), _dp(z_nodes),
            L_domain, R_S, g_acc,
            _dp(np.ascontiguousarray(eta_visc)), _dp(np.ascontiguousarray(sy_cell)),
            _dp(np.ascontiguousarray(rho)),
            cfg.eta_min, eta_max_run,
            _ip(op_bc_mask), _dp(op_bc_psi1),
            12, cfg.picard_tol, 1 if step > 0 else 0,
            _dp(psi), _dp(ux), _dp(uz), _dp(eta_eff), _dp(eII_c), _dp(eII_n),
        )
        if it_p < 0:
            raise RuntimeError(f"Stokes LAPACK error {-it_p} at step {step}, t={t_myr:.3f}")

        # 4. Diagnostics (every 4 steps, at t=0, t=t_end, or near key times)
        v_max_ms = float(np.max(np.hypot(ux, uz)))
        # Compute stable dt from CFL and dt_max
        # Use local cell crossing time in corridor (where velocities peak)
        dt_cfl = cfg.cfl * float(np.min(np.minimum(ds[:, None] / (np.abs(ux) + 1e-18),
                                                    dz[None, :] / (np.abs(uz) + 1e-18))))
        dt_s = min(cfg.dt_max_myr * SEC_PER_MYR, dt_cfl)
        if t_myr + dt_s / SEC_PER_MYR >= t_end - 1e-9:
            dt_s = max(0.0, (t_end - t_myr) * SEC_PER_MYR)
        is_end = (t_myr >= t_end - 1e-9)

        if step == 0 or (step % 4 == 0) or is_end or (snap_mid is None and t_myr >= 30.0):
            # Reference frame shifts (NNR = zero surface mean u_s; deep-LM = zero mean below 1200 km)
            if mode == 0:
                shift_nnr = 0.0
                shift_lm = 0.0
            elif mode == 1:
                shift_nnr = float(np.sum(ux[:, 0] * w_surf) / np.sum(w_surf))
                shift_lm = float(np.sum(ux[:, j_dlm_mask] * w_dlm) / w_dlm_sum)
            else:
                omega_nnr = float(np.sum(ux[:, 0] * w_surf) / (np.sum(w_surf) * r_surf))
                omega_lm = float(np.sum(ux[:, j_dlm_mask] * w_dlm * r_dlm[None, :]) / denom_dlm_ang)
                shift_nnr = omega_nnr * r_surf
                shift_lm = omega_lm * r_surf

            # Trench tracking: easternmost crustal/cold-interface point near z ~ 50-120 km inside corridor
            T_corr = T_cell[:ncx_corr, :]
            fc_corr = f_crust[:ncx_corr, :]
            j_tr = (zc >= 40e3) & (zc <= 110e3)
            # Find weighted position of weak crust in upper interface (or coldest slab hinge)
            w_tr = fc_corr[:, j_tr] * (T_corr[:, j_tr] < 0.85 * Tm)
            if np.sum(w_tr) > 0.05:
                s_trench = float(np.sum(sc_corr[:, None] * w_tr) / np.sum(w_tr))
            else:
                # Fallback: horizontal position of deepest cold hinge at z ~ 180-280 km
                j_fb = (zc >= 180e3) & (zc <= 280e3)
                cold_fb = np.maximum(0.0, 0.85 * Tm - T_corr[:, j_fb])
                if np.sum(cold_fb) > 0.0:
                    s_trench = float(np.sum(sc_corr[:, None] * cold_fb) / np.sum(cold_fb))
                else:
                    s_trench = s_trench_prev
            s_trench_prev = s_trench

            # Plate velocities (surface cell j=0):
            # SP sampled [s_trench - 1800 km, s_trench - 500 km] inside corridor
            # OP sampled [s_trench + 500 km, min(s_trench + 2200 km, 2700 km)] inside corridor
            sp_idx = (sc_corr >= max(-2700e3, s_trench - 1800e3)) & (sc_corr <= s_trench - 450e3)
            op_idx = (sc_corr >= s_trench + 450e3) & (sc_corr <= min(2700e3, s_trench + 2200e3))
            v_sp_raw = float(np.mean(ux[:ncx_corr, 0][sp_idx])) * MS_TO_CMYR if np.any(sp_idx) else 0.0
            v_op_raw = float(np.mean(ux[:ncx_corr, 0][op_idx])) * MS_TO_CMYR if np.any(op_idx) else 0.0

            s_nnr_cmyr = shift_nnr * MS_TO_CMYR
            s_lm_cmyr = shift_lm * MS_TO_CMYR
            v_sp_nnr = v_sp_raw - s_nnr_cmyr
            v_op_nnr = v_op_raw - s_nnr_cmyr
            v_sp_lm = v_sp_raw - s_lm_cmyr
            v_op_lm = v_op_raw - s_lm_cmyr

            # Cold-slab diagnostics (T <= 0.85*Tm, z >= max(220, h_op + 60) km, inside corridor)
            slab_mask = (T_corr <= 0.85 * Tm) & j_slab_mask[None, :]
            # Exclude far-field & OP markers from slab count
            slab_mask &= (f_op[:ncx_corr, :] < 0.5) & (f_ff[:ncx_corr, :] < 0.5)
            dA_corr = dA_cell[:ncx_corr, :]
            buoy_w = np.where(slab_mask, np.maximum(0.0, Tm - T_corr) * dA_corr, 0.0)
            buoy_tot = float(np.sum(buoy_w))
            if buoy_tot > 0.0:
                z_tip_km = float(np.max(np.where(slab_mask, zc[None, :], 0.0))) * 1e-3
                z_cm_km = float(np.sum(buoy_w * zc[None, :]) / buoy_tot) * 1e-3
                f_lm = float(np.sum(buoy_w[:, j_lm_mask]) / buoy_tot)
                f_deep = float(np.sum(buoy_w[:, j_deep_mask]) / buoy_tot)
                # Vertical tip velocity: mean uz of deepest 20% cold slab cells
                z_cut = max(z_slab_min, z_tip_km * 1e3 - 150e3)
                tip_cells = slab_mask & (zc[None, :] >= z_cut)
                v_tip_z = float(np.mean(uz[:ncx_corr, :][tip_cells])) * MS_TO_CMYR if np.any(tip_cells) else 0.0
                # Horizontal TZ slab extent (500 <= z <= 780 km)
                tz_cols = np.any(slab_mask[:, j_tz_mask], axis=1)
                if np.any(tz_cols):
                    s_tz = sc_corr[tz_cols]
                    L_flat_km = float(s_tz[-1] - s_tz[0] + float(np.mean(ds[:ncx_corr][tz_cols]))) * 1e-3
                else:
                    L_flat_km = 0.0
            else:
                z_tip_km = 0.0
                z_cm_km = 0.0
                f_lm = 0.0
                f_deep = 0.0
                v_tip_z = 0.0
                L_flat_km = 0.0

            history.append({
                "t_myr": float(t_myr),
                "s_trench_km": s_trench * 1e-3,
                "v_sp_nnr": v_sp_nnr,
                "v_op_nnr": v_op_nnr,
                "v_sp_lm": v_sp_lm,
                "v_op_lm": v_op_lm,
                "v_sp_raw": v_sp_raw,
                "v_op_raw": v_op_raw,
                "z_tip_km": z_tip_km,
                "z_cm_km": z_cm_km,
                "f_lm": f_lm,
                "f_deep": f_deep,
                "L_flat_km": L_flat_km,
                "v_tip_z": v_tip_z,
                "v_max": v_max_ms * MS_TO_CMYR,
                "slab_buoy_int": buoy_tot,
                "frame_shift_nnr_cmyr": s_nnr_cmyr,
                "frame_shift_lm_cmyr": s_lm_cmyr,
                "step": int(step),
            })

            if save_snap and snap_mid is None and t_myr >= 30.0:
                j_snap = zc <= 2050e3
                snap_mid = (T_corr[:, j_snap].astype(np.float32).copy(), float(t_myr))

        if is_end:
            break

        # 5. Implicit thermal diffusion + Gerya-Yuen marker temperature update
        info_d = lib.diffuse_temperature_implicit(
            mode, nx, nz, _dp(s_nodes), _dp(z_nodes), L_domain, R_S,
            kappa, dt_s, 0.0, _dp(T_cell), _dp(T_new),
        )
        if info_d != 0:
            raise RuntimeError(f"Diffusion LAPACK error {info_d}")

        lib.update_marker_temperatures(
            mode, nx, nz, _dp(s_nodes), _dp(z_nodes), L_domain,
            kappa, dt_s, 0.5, 0.0, Tm,
            _dp(T_cell), _dp(T_new),
            nm, _dp(ms), _dp(mz), _dp(mT),
        )

        # 6. RK2 marker advection
        lib.advect_markers_rk2(
            mode, nx, nz, _dp(s_nodes), _dp(z_nodes), L_domain, R_S,
            _dp(psi), nm, _dp(ms), _dp(mz), dt_s,
        )

        t_myr += dt_s / SEC_PER_MYR
        step += 1

    wall_s = time.perf_counter() - t_wall0

    # Save snapshot if requested
    if save_snap:
        os.makedirs(os.path.dirname(save_snap), exist_ok=True)
        j_snap = zc <= 2050e3
        T_mid_arr = snap_mid[0] if snap_mid is not None else T_cell[:ncx_corr, j_snap].astype(np.float32)
        t_mid_val = snap_mid[1] if snap_mid is not None else float(t_myr)
        np.savez_compressed(
            save_snap,
            s_km=(sc_corr * 1e-3).astype(np.float32),
            z_km=(zc[j_snap] * 1e-3).astype(np.float32),
            T_end=T_cell[:ncx_corr, j_snap].astype(np.float32),
            eta_end=np.log10(np.maximum(eta_eff[:ncx_corr, j_snap], 1e18)).astype(np.float32),
            t_end=np.float64(t_myr),
            T_mid=T_mid_arr,
            t_mid=np.float64(t_mid_val),
        )

    # Compute summary diagnostics matching solution.md definitions
    ts = np.array([h["t_myr"] for h in history])
    ztips = np.array([h["z_tip_km"] for h in history])
    flms = np.array([h["f_lm"] for h in history])
    fdeeps = np.array([h["f_deep"] for h in history])
    lflats = np.array([h["L_flat_km"] for h in history])
    strench = np.array([h["s_trench_km"] for h in history])
    vsps = np.array([h["v_sp_nnr"] for h in history])
    vops = np.array([h["v_op_nnr"] for h in history])
    vop_lms = np.array([h["v_op_lm"] for h in history])

    idx660 = np.where(ztips >= 660.0)[0]
    t_660 = float(ts[idx660[0]]) if len(idx660) > 0 else float(t_end)
    idx850 = np.where((ts >= t_660) & (ztips >= 850.0))[0]
    tau_stag = float(ts[idx850[0]] - t_660) if len(idx850) > 0 else float(t_end - t_660)

    def at_dt(arr, dt_myr):
        return float(np.interp(min(t_end, t_660 + dt_myr), ts, arr))

    f_lm_20 = at_dt(flms, 20.0)
    f_lm_30 = at_dt(flms, 30.0)
    f_lm_40 = at_dt(flms, 40.0)
    f_deep_30 = at_dt(fdeeps, 30.0)
    f_lm_end = float(flms[-1])
    z_tip_30 = at_dt(ztips, 30.0)
    z_tip_end = float(ztips[-1])
    L_flat_30 = at_dt(lflats, 30.0)
    L_flat_max = float(np.max(lflats))
    dx_trench_tot = float(strench[-1] - strench[0])

    # Mean velocities over [t_660, min(t_end, t_660 + 25 Myr)]
    t_w0 = t_660
    t_w1 = min(t_end, t_660 + 25.0)
    win = (ts >= t_w0) & (ts <= t_w1)
    if np.sum(win) >= 2:
        v_sp_mean = float(np.mean(vsps[win]))
        v_op_mean = float(np.mean(vops[win]))
        v_op_lm_mean = float(np.mean(vop_lms[win]))
        dt_w = max(1e-6, ts[win][-1] - ts[win][0])
        # Retreat speed (positive for trench rollback in -s direction, km/Myr = 0.1 cm/yr)
        v_ret_mean = float(-(strench[win][-1] - strench[win][0]) / dt_w * 0.1)
        # Sinking speed (tip depth advance over window, km/Myr = 0.1 cm/yr)
        v_sink_mean = float(max(0.05, (ztips[win][-1] - ztips[win][0]) / dt_w * 0.1))
    else:
        v_sp_mean = float(np.mean(vsps))
        v_op_mean = float(np.mean(vops))
        v_op_lm_mean = float(np.mean(vop_lms))
        v_ret_mean = 0.0
        v_sink_mean = 0.1
    ret_over_sink = float(v_ret_mean / max(v_sink_mean, 0.05))

    # Objective mode classification (matches solution.md Sec. 3.1)
    if f_lm_30 >= 0.50 and z_tip_30 >= 1000.0:
        slab_mode = "P"
    elif f_lm_30 <= 0.20 and (L_flat_max >= 450.0 or z_tip_30 < 900.0):
        slab_mode = "S"
    else:
        slab_mode = "T"

    summary = {
        "mode": slab_mode,
        "t_660_myr": t_660,
        "tau_stag_myr": tau_stag,
        "f_lm_20": f_lm_20,
        "f_lm_30": f_lm_30,
        "f_lm_40": f_lm_40,
        "f_deep_30": f_deep_30,
        "f_lm_end": f_lm_end,
        "z_tip_30_km": z_tip_30,
        "z_tip_end_km": z_tip_end,
        "L_flat_30_km": L_flat_30,
        "L_flat_max_km": L_flat_max,
        "dx_trench_tot_km": dx_trench_tot,
        "v_sp_mean": v_sp_mean,
        "v_op_mean": v_op_mean,
        "v_op_lm_mean": v_op_lm_mean,
        "v_ret_mean": v_ret_mean,
        "v_sink_mean": v_sink_mean,
        "ret_over_sink": ret_over_sink,
        "wall_s": wall_s,
        "nsteps": int(step),
    }

    meta = {k: v for k, v in asdict(cfg).items() if k not in ("case_id", "driven_hist")}
    result = {"case_id": cfg.case_id, "meta": meta, "summary": summary, "history": history}
    if save_json:
        os.makedirs(os.path.dirname(save_json), exist_ok=True)
        with open(save_json, "w") as f:
            json.dump(result, f)
    return summary, result


if __name__ == "__main__":
    # Quick smoke test of 5 reference cases on base 121x57
    for cid, geom, op_bc, et in [
        ("R_free_gm2p0", "box", "none", 4e19),
        ("R_pin_gm2p0", "box", "none", 4e23),
        ("R_fix_gm2p0", "box", "fixed", 4e23),
        ("G_free_gm2p0", "annulus", "none", 4e19),
        ("G_pin_gm2p0", "annulus", "none", 4e23),
    ]:
        cfg = SimConfig(case_id=cid, geom=geom, op_bc=op_bc, eta_trail=et, gamma_660_MPaK=-2.0)
        s, _ = run_simulation(cfg)
        print(f"{cid:15s}: mode={s['mode']} f30={s['f_lm_30']:.3f} tau={s['tau_stag_myr']:5.1f} "
              f"v_op={s['v_op_mean']:6.2f} v_sp={s['v_sp_mean']:5.2f} v_ret={s['v_ret_mean']:5.2f} "
              f"z30={s['z_tip_30_km']:6.0f} wall={s['wall_s']:5.1f}s ({s['nsteps']} steps)")
