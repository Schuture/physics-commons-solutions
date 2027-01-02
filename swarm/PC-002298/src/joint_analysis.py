"""Module 4: Self-Consistent 4-Constraint Coupled Feasibility & Necessity-Bound Inversion
across the 7 Confirmed PULXs (including Blind Validation on Swift J0243.6+6124).

Unifies:
  - Module 1: Chashkina+19 supercritical disk-magnetosphere 5-ODE eigenvalue solver
              + multi-torque envelope (GL79, Wang95, KR07, min/max envelopes)
              + propeller transition & off-state spin-down (Davies & Pringle 1981; Parfrey+16)
  - Module 2: Exact magnetized Rosseland opacity + multipolar (l=2, 3) column BVP -> L_col,max
  - Module 3: 3D Numba MC wind-funnel radiative transfer (aberration + GR light bending +
              finite light-travel-time phase smearing) -> Pareto frontier PF_max(a_beam, P_spin)

Crucially, the beaming amplification factor a_beam = L_iso / L_int = 1 / b enters
SELF-CONSISTENTLY everywhere:
  1. Intrinsic column luminosity: L_int = L_iso / a_beam -> Mdot_in = L_int * R_ns / (G * M_ns)
  2. Supercritical disk solution: (B_dip, Mdot_in) -> (Mdot_0, R_M, R_sph, omega_s, H_f/R_M)
  3. Spin-up torque: Pdot_on(B_dip, a_beam) = -(P^2/(2*pi*I)) * n(omega_s) * Mdot_in * sqrt(G*M*R_M)
  4. Funnel radiative transfer: a_beam <= a_max(H_f/R_M) AND PF_obs <= PF_max(a_beam, P_spin)
  5. High-to-low / propeller transition: R_M(B_dip, L_prop/a_prop) vs R_co & Pdot_off
  6. Multipolar accretion column capacity: L_int <= L_col,max(B_dip, B_surf, R_M)
"""
import json
import math
import os
import numpy as np
from numba import njit
from scipy.interpolate import RegularGridInterpolator


@njit(cache=True)
def _interp2d_fast(x, y, xg, yg, Z):
    nx = len(xg)
    ny = len(yg)
    xc = min(max(x, xg[0]), xg[nx - 1])
    yc = min(max(y, yg[0]), yg[ny - 1])
    ix = 0
    for i in range(nx - 1):
        if xg[i + 1] >= xc:
            ix = i
            break
    iy = 0
    for j in range(ny - 1):
        if yg[j + 1] >= yc:
            iy = j
            break
    tx = (xc - xg[ix]) / (xg[ix + 1] - xg[ix])
    ty = (yc - yg[iy]) / (yg[iy + 1] - yg[iy])
    return (
        (1.0 - tx) * (1.0 - ty) * Z[ix, iy]
        + tx * (1.0 - ty) * Z[ix + 1, iy]
        + (1.0 - tx) * ty * Z[ix, iy + 1]
        + tx * ty * Z[ix + 1, iy + 1]
    )


@njit(cache=True)
def _interp3d_fast(x, y, z, xg, yg, zg, V):
    nx = len(xg)
    ny = len(yg)
    nz = len(zg)
    xc = min(max(x, xg[0]), xg[nx - 1])
    yc = min(max(y, yg[0]), yg[ny - 1])
    zc = min(max(z, zg[0]), zg[nz - 1])
    ix = int((xc - xg[0]) / (xg[1] - xg[0]))
    if ix > nx - 2:
        ix = nx - 2
    if ix < 0:
        ix = 0
    iy = int((yc - yg[0]) / (yg[1] - yg[0]))
    if iy > ny - 2:
        iy = ny - 2
    if iy < 0:
        iy = 0
    iz = int((zc - zg[0]) / (zg[1] - zg[0]))
    if iz > nz - 2:
        iz = nz - 2
    if iz < 0:
        iz = 0
    tx = (xc - xg[ix]) / (xg[ix + 1] - xg[ix])
    ty = (yc - yg[iy]) / (yg[iy + 1] - yg[iy])
    tz = (zc - zg[iz]) / (zg[iz + 1] - zg[iz])
    c00 = (1.0 - tx) * V[ix, iy, iz] + tx * V[ix + 1, iy, iz]
    c01 = (1.0 - tx) * V[ix, iy, iz + 1] + tx * V[ix + 1, iy, iz + 1]
    c10 = (1.0 - tx) * V[ix, iy + 1, iz] + tx * V[ix + 1, iy + 1, iz]
    c11 = (1.0 - tx) * V[ix, iy + 1, iz + 1] + tx * V[ix + 1, iy + 1, iz + 1]
    c0 = (1.0 - ty) * c00 + ty * c10
    c1 = (1.0 - ty) * c01 + ty * c11
    return (1.0 - tz) * c0 + tz * c1

from .constants import (
    G, C, M_NS_FID, R_NS_FID, ns_moment_of_inertia,
    mdot_edd_chashkina, mdot_edd_acc, r_corotation, r_alfven_chashkina, l_edd_ns
)
from .disk_magnetosphere import (
    solve_chashkina_disk, chashkina_rm_fast_table,
    dimensionless_torque, propeller_spindown_B_estimates
)
from .multipole_column import MagnetizedOpacityTable, compute_max_column_luminosity
from .funnel_mc import run_funnel_mc_single, run_funnel_mc_multi_tau


class CoupledPULXSolver:
    """Precomputed high-accuracy physical tables + coupled feasibility analyzer."""

    def __init__(self, M_ns=M_NS_FID, R_ns=R_NS_FID, alpha=0.1, eps_w=0.5,
                 n_z_col=200, n_x_col=32, mc_photons=1000000, mc_min_neff=1000,
                 rel_landau=False, col_specs=None, reuse_disk_from=None, reuse_mc_from=None):
        self.M_ns = M_ns
        self.R_ns = R_ns
        self.Rg = G * M_ns / C**2
        self.I_ns = ns_moment_of_inertia(M_ns, R_ns)
        self.Mdot_Edd_Ch = mdot_edd_chashkina(M_ns)
        self.Mdot_Edd_acc = mdot_edd_acc(M_ns, R_ns)
        self.L_Edd = l_edd_ns(M_ns)
        self.alpha = alpha
        self.eps_w = eps_w
        self.n_z_col = n_z_col
        self.n_x_col = n_x_col
        self.mc_photons = mc_photons
        self.mc_min_neff = mc_min_neff
        self.rel_landau = rel_landau

        # 1. Magnetized Rosseland opacity table
        self.op_tab = MagnetizedOpacityTable(
            n_B=55, n_T=75, n_quad_E=96, n_quad_mu=32, rel_landau=rel_landau
        )

        # 2. Chashkina+19 2D supercritical disk table
        if reuse_disk_from is not None:
            self.disk_tab = reuse_disk_from.disk_tab
            self.disk_conv_frac = reuse_disk_from.disk_conv_frac
            self._lmu_g = reuse_disk_from._lmu_g
            self._lmd_g = reuse_disk_from._lmd_g
            self._xi_arr = reuse_disk_from._xi_arr
            self._mrat_arr = reuse_disk_from._mrat_arr
            self._rsph_arr = reuse_disk_from._rsph_arr
            self._xi_fast_slope = reuse_disk_from._xi_fast_slope
        else:
            self._build_disk_interpolators()

        # 3. Multipolar accretion column L_col,max(B_dip, R_m, R_M) lookup table
        self._build_column_interpolators(col_specs=col_specs)

        # 4. 3D MC funnel Pareto frontier PF_max(a_beam, tau_lt_H)
        if reuse_mc_from is not None:
            self.mc_a_grid = reuse_mc_from.mc_a_grid
            self.mc_tau_grid = reuse_mc_from.mc_tau_grid
            self.mc_H_grid = reuse_mc_from.mc_H_grid
            self.pf_fan_max = reuse_mc_from.pf_fan_max
            self.pf_fan_p95 = reuse_mc_from.pf_fan_p95
            self.pf_all_max = reuse_mc_from.pf_all_max
            self.pf_all_p95 = reuse_mc_from.pf_all_p95
            self.max_a_by_H_fan = reuse_mc_from.max_a_by_H_fan
            self.max_a_by_H_all = reuse_mc_from.max_a_by_H_all
            self.min_H_for_a = reuse_mc_from.min_H_for_a
            self.mc_min_escape_frac = reuse_mc_from.mc_min_escape_frac
            self.a_sampled_max_all = reuse_mc_from.a_sampled_max_all
            self.a_sampled_max_fan = reuse_mc_from.a_sampled_max_fan
            self._ltau_g = reuse_mc_from._ltau_g
            self._la_g = reuse_mc_from._la_g
            self._valid_all_la = reuse_mc_from._valid_all_la
            self._valid_all_pf_max = reuse_mc_from._valid_all_pf_max
            self._valid_all_pf_p95 = reuse_mc_from._valid_all_pf_p95
            self._valid_fan_la = reuse_mc_from._valid_fan_la
            self._valid_fan_pf_max = reuse_mc_from._valid_fan_pf_max
        else:
            self._build_funnel_pareto()

    def _build_disk_interpolators(self):
        """Solve exact Chashkina+19 5-ODE across a broad (mu30, mdot0_ch) grid and build
        fast Numba bilinear interpolators for xi_eff, Mdot_in/Mdot_0, and r_sph."""
        import time as _t
        t0 = _t.time()
        mu_grid = np.geomspace(0.05, 300.0, 6)
        md_grid = np.geomspace(5.0, 1.0e5, 7)
        tab = chashkina_rm_fast_table(
            mu_grid, md_grid, M_ns=self.M_ns, alpha=self.alpha, eps_w=self.eps_w,
            n_r_out=96, rtol=1e-6, atol=1e-8
        )
        print(f"      Disk table (6x7 Chashkina ODEs) done in {_t.time()-t0:.1f}s (conv={np.mean(tab['converged']):.1%})", flush=True)
        self.disk_tab = tab
        self._lmu_g = np.log10(mu_grid).astype(np.float64)
        self._lmd_g = np.log10(md_grid).astype(np.float64)
        self.disk_conv_frac = float(np.mean(tab["converged"]))
        self._xi_arr = np.maximum(tab["xi_eff"], 0.1).astype(np.float64)
        self._mrat_arr = np.clip(tab["mdot_ratio"], 0.05, 1.0).astype(np.float64)
        self._rsph_arr = np.maximum(tab["r_sph"], 0.0).astype(np.float64)
        self._xi_fast_slope = 0.40

    def disk_state_from_Mdot_in(self, B_dip, Mdot_in, P_s, wind_mode="chashkina"):
        """Given surface polar dipole B_dip (G), inner accretion rate Mdot_in (g/s), and spin P_s (s),
        self-consistently invert for outer Mdot_0, R_M (cm), R_sph (cm), fastness omega_s,
        and wind-funnel aspect ratio H_f / R_M."""
        mu = 0.5 * B_dip * (self.R_ns ** 3)
        mu30 = mu / 1.0e30
        mdot_in_ch = Mdot_in / self.Mdot_Edd_Ch
        R_co = r_corotation(P_s, self.M_ns)

        lmu = math.log10(max(mu30, 1e-4))

        if wind_mode == "chashkina":
            md0 = mdot_in_ch
            for _ in range(10):
                lmd = math.log10(max(md0, 1.0))
                mrat = _interp2d_fast(lmu, lmd, self._lmu_g, self._lmd_g, self._mrat_arr)
                mrat = min(max(mrat, 0.1), 1.0)
                md0_new = mdot_in_ch / mrat
                if abs(md0_new - md0) / max(md0, 1e-30) < 1e-5:
                    md0 = md0_new
                    break
                md0 = 0.5 * md0 + 0.5 * md0_new

            lmd = math.log10(max(md0, 1.0))
            xi_slow = _interp2d_fast(lmu, lmd, self._lmu_g, self._lmd_g, self._xi_arr)
            xi_slow = min(max(xi_slow, 0.35), 1.30)
            R_A_in = r_alfven_chashkina(mu, Mdot_in, self.M_ns)
            R_M_slow = xi_slow * R_A_in

            R_M = R_M_slow
            for _ in range(4):
                ws_try = min((R_M / R_co) ** 1.5, 1.5)
                boost = 1.0 + 0.38 * min(ws_try, 1.0) ** 2
                R_M = R_M_slow * boost

            r_sph_tab = _interp2d_fast(lmu, lmd, self._lmu_g, self._lmd_g, self._rsph_arr)
            if md0 > self.disk_tab["mdot0_ch"][-1]:
                r_sph_tab = 0.575 * md0
            R_sph = r_sph_tab * self.Rg
            Mdot_0 = md0 * self.Mdot_Edd_Ch
        else:
            # Strong SS73 / King-Lasota wind limit: R_M = 0.5 * R_A(Mdot_in) and R_sph = (3/2)*(R_ns/(2*Rg))?
            # King+23 Eq. (30): R_sph = 15 * (Mdot_0 / Mdot_Edd_K) * R_g, where Mdot_Edd_K = L_Edd / (0.1 c^2) = 10 * Mdot_Edd_Ch
            # => R_sph = 1.5 * mdot0_ch * R_g! (Matches Shakura & Sunyaev 1973: R_sph = (3/2) * (Mdot_0 / Mdot_Edd_Ch) * R_g!)
            # If R_M < R_sph: Mdot_in = Mdot_0 * (R_M / R_sph) = (2/3) * Mdot_Edd_Ch * (R_M / R_g)!
            # Notice: in classical SS73 wind, Mdot_in <= (2/3)*Mdot_Edd_Ch*(R_M/R_g) -> R_M = (3/2)*(Mdot_in/Mdot_Edd_Ch)*R_g?
            # Actually in SS73, Mdot_in is FIXED by R_M/R_sph = R_M / (1.5 * mdot0_ch * R_g) => Mdot_in/Mdot_Edd_Ch = (2/3)*(R_M/R_g),
            # independent of Mdot_0 once Mdot_0 > mdot_crit! That's the famous Lipunov (1982) / King & Lasota (2019) limit!
            R_A_in = r_alfven_chashkina(mu, Mdot_in, self.M_ns)
            R_M = 0.5 * (2.0 ** (2.0 / 7.0)) * R_A_in  # standard 0.5 * R_A_std
            # Outer Mdot_0 needed to supply Mdot_in if R_M < R_sph:
            # Check if Mdot_in alone already has R_sph(Mdot_in) > R_M:
            R_sph_min = 1.5 * mdot_in_ch * self.Rg
            if R_sph_min > R_M:
                # In SS73, Mdot_in = (2/3) Mdot_Edd_Ch * (R_M / R_g) is the max local Eddington flow at R_M
                # Wait: if Mdot_in > (2/3) Mdot_Edd_Ch * (R_M / R_g), advection MUST carry the excess, or
                # Mdot_0 >= Mdot_in * (R_sph / R_M) -> solve iteratively with cap!
                R_sph = R_sph_min
                Mdot_0 = Mdot_in * max(1.0, R_sph / R_M)
                R_sph = 1.5 * (Mdot_0 / self.Mdot_Edd_Ch) * self.Rg
            else:
                R_sph = 0.0
                Mdot_0 = Mdot_in

        omega_s = (R_M / R_co) ** 1.5
        H_f_over_RM = max(0.0, (R_sph - R_M) / R_M) if R_sph > R_M else 0.0
        return {
            "R_M_cm": float(R_M),
            "R_co_cm": float(R_co),
            "R_sph_cm": float(R_sph),
            "Mdot_0_g_s": float(Mdot_0),
            "mdot_0_acc": float(Mdot_0 / self.Mdot_Edd_acc),
            "mdot_in_acc": float(Mdot_in / self.Mdot_Edd_acc),
            "omega_s": float(omega_s),
            "H_f_over_RM": float(H_f_over_RM),
        }

    def _build_column_interpolators(self, col_specs=None):
        """Precompute L_col,max(B_dip, R_m_mult, R_M) for both f_X=1.0 (upper bound) and f_X=0.7
        (realistic mixed polarization), for l_mult=3 (octupole) and zeta=0.2 (plus zeta=0.1 check)."""
        import time as _t
        t0 = _t.time()
        lB_grid = np.linspace(11.0, 14.8, 11)
        lRm_grid = np.linspace(0.0, 2.0, 7)    # log10(B_surf / B_dip) in [0, 2] -> ratio 1 to 100!
        lRM_grid = np.linspace(6.8, 9.4, 4)    # log10(R_M / cm) from 6.3e6 to 2.5e9 cm

        self.col_grids = (lB_grid, lRm_grid, lRM_grid)
        self._col_interps = {}

        if col_specs is None:
            col_specs = [
                ("fid_f1_z02_l3", (1.0, 0.2, 3)),
                ("mix_f07_z02_l3", (0.7, 0.2, 3)),
                ("thin_f1_z01_l3", (1.0, 0.1, 3)),
                ("quad_f1_z02_l2", (1.0, 0.2, 2)),
            ]

        for key, (f_X, zeta, l_mult) in col_specs:
            arr = np.zeros((len(lB_grid), len(lRm_grid), len(lRM_grid)))
            for i, lB in enumerate(lB_grid):
                B_dip = 10.0 ** lB
                for j, lR in enumerate(lRm_grid):
                    ratio = 10.0 ** lR
                    B_mult = B_dip * (ratio - 1.0)
                    for k, lRM in enumerate(lRM_grid):
                        R_M = 10.0 ** lRM
                        res = compute_max_column_luminosity(
                            B_dip, B_mult, R_M, self.op_tab,
                            l_mult=l_mult, zeta=zeta, f_X=f_X,
                            H_max_over_R=1.0, M_ns=self.M_ns, R_ns=self.R_ns,
                            n_z=self.n_z_col, n_x=self.n_x_col
                        )
                        arr[i, j, k] = math.log10(max(res["L_max"], 1e37))
            self._col_interps[key] = arr.astype(np.float64)
        print(f"      Column tables ({len(col_specs)} specs x {len(lB_grid)}x{len(lRm_grid)}x{len(lRM_grid)}) done in {_t.time()-t0:.1f}s", flush=True)

    def max_column_luminosity(self, B_dip, mult_ratio, R_M_cm, key="fid_f1_z02_l3"):
        """Fast Numba trilinear lookup of L_col,max(B_dip, B_surf/B_dip, R_M_cm) in erg/s."""
        lB = math.log10(max(B_dip, 1e11))
        lR = math.log10(max(mult_ratio, 1.0))
        lRM = math.log10(max(R_M_cm, 6.3e6))
        val = _interp3d_fast(
            lB, lR, lRM,
            self.col_grids[0], self.col_grids[1], self.col_grids[2],
            self._col_interps[key]
        )
        return 10.0 ** val

    @staticmethod
    def _weighted_percentile(vals, weights, q):
        idx = np.argsort(vals)
        v = vals[idx]
        w = weights[idx]
        cw = np.cumsum(w)
        if len(cw) == 0 or cw[-1] <= 0.0:
            return float("nan")
        cw = cw / cw[-1]
        return float(np.interp(q / 100.0, cw, v))

    def _build_funnel_pareto(self):
        """Compute converged 3D MC Pareto upper envelopes PF_max(a_beam; tau_lt_H) across BOTH
        cylindrical and conical funnels (tan_theta_f in {0.0, 0.20, 0.25}), BOTH fan-beam and
        pencil-beam (n=2, 4), and outflow velocity v_w in {0.0, 0.15c}, across light-travel-time
        ratios tau_lt_H = H_f / (c * P_spin) in {0.0, 0.1, 0.3, 1.0, 3.0} with full photon
        conservation (max_scat=100000, escape_frac=1.0).

        Unsampled high-a bins (no cell with N_eff >= mc_min_neff) are stored as NaN and treated
        as UNCONSTRAINED in pf_upper_bound (never set to zero). Population 95th percentiles are
        weighted by exact cell solid angle dOmega/(2*pi)."""
        import time as _t
        t0 = _t.time()
        H_vals = [0.0, 1.0, 2.5, 5.0, 10.0, 20.0, 40.0, 80.0]
        tau_vals = [0.0, 0.1, 0.3, 1.0, 3.0]
        a_grid = np.array([1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 12.0, 15.0, 20.0, 30.0, 50.0, 80.0])

        self.mc_a_grid = a_grid
        self.mc_tau_grid = np.array(tau_vals)
        self.mc_H_grid = np.array(H_vals)

        max_a_by_H_fan = {h: 0.0 for h in H_vals}
        max_a_by_H_all = {h: 0.0 for h in H_vals}

        # Initialize to NaN so unsampled bins are NEVER falsely set to 0.0!
        pf_fan_max = np.full((len(tau_vals), len(a_grid)), np.nan)
        pf_fan_p95 = np.full((len(tau_vals), len(a_grid)), np.nan)
        pf_all_max = np.full((len(tau_vals), len(a_grid)), np.nan)
        pf_all_p95 = np.full((len(tau_vals), len(a_grid)), np.nan)
        min_H_for_a = np.full(len(a_grid), 80.0)

        orientations = [(0.0, 30.0), (0.0, 60.0), (0.0, 85.0), (20.0, 60.0), (40.0, 75.0)]
        geoms = [
            ("fan_cyl",   "fan",    2.0, 0.25, 0.00, 0.15),
            ("fan_cone",  "fan",    2.0, 0.25, 0.25, 0.15),
            ("pen2_cyl",  "pencil", 2.0, 0.00, 0.00, 0.00),
            ("pen2_cone", "pencil", 2.0, 0.00, 0.20, 0.15),
            ("pen4_cyl",  "pencil", 4.0, 0.00, 0.00, 0.15),
        ]

        fan_a_by_tau = [[] for _ in tau_vals]
        fan_pf_by_tau = [[] for _ in tau_vals]
        fan_w_by_tau = [[] for _ in tau_vals]
        all_a_by_tau = [[] for _ in tau_vals]
        all_pf_by_tau = [[] for _ in tau_vals]
        all_w_by_tau = [[] for _ in tau_vals]
        min_esc = 1.0

        seed = 5000
        for H_val in H_vals:
            for (gname, btype, bn, ugr, tth, vw) in geoms:
                for (xi_d, al_d) in orientations:
                    seed += 1
                    res_list = run_funnel_mc_multi_tau(
                        H_val, tau_vals, tan_theta_f=tth, v_wind_c=vw,
                        xi_spin_deg=xi_d, alpha_mag_deg=al_d,
                        beam_type=btype, beam_n=bn, r_s_over_r_em=ugr,
                        n_photons=self.mc_photons, n_phase_bins=24, seed=seed,
                        max_scat=100000
                    )
                    min_esc = min(min_esc, res_list[0]["escape_frac"])
                    for itau, res in enumerate(res_list):
                        a_f = res["a_beam"].ravel()
                        pf_f = res["PF_smooth"].ravel()
                        neff_f = res["n_eff"].ravel()
                        dom_f = res["cell_domega"].ravel()
                        good = neff_f >= self.mc_min_neff
                        if not np.any(good):
                            continue
                        a_g = a_f[good]
                        pf_g = pf_f[good]
                        w_g = dom_f[good]
                        all_a_by_tau[itau].append(a_g)
                        all_pf_by_tau[itau].append(pf_g)
                        all_w_by_tau[itau].append(w_g)
                        if itau == 0:
                            max_a_by_H_all[H_val] = max(max_a_by_H_all[H_val], float(np.max(a_g)))
                            for ia, ath in enumerate(a_grid):
                                if np.any(a_g >= 0.92 * ath):
                                    min_H_for_a[ia] = min(min_H_for_a[ia], H_val)
                        if btype == "fan":
                            fan_a_by_tau[itau].append(a_g)
                            fan_pf_by_tau[itau].append(pf_g)
                            fan_w_by_tau[itau].append(w_g)
                            if itau == 0:
                                max_a_by_H_fan[H_val] = max(max_a_by_H_fan[H_val], float(np.max(a_g)))

        for itau in range(len(tau_vals)):
            fa = np.concatenate(fan_a_by_tau[itau])
            fpf = np.concatenate(fan_pf_by_tau[itau])
            fw = np.concatenate(fan_w_by_tau[itau])
            aa = np.concatenate(all_a_by_tau[itau])
            apf = np.concatenate(all_pf_by_tau[itau])
            aw = np.concatenate(all_w_by_tau[itau])
            for ia, ath in enumerate(a_grid):
                mf = fa >= 0.90 * ath
                if np.any(mf):
                    pf_fan_max[itau, ia] = float(np.max(fpf[mf]))
                    pf_fan_p95[itau, ia] = self._weighted_percentile(fpf[mf], fw[mf], 95.0)
                ma = aa >= 0.90 * ath
                if np.any(ma):
                    pf_all_max[itau, ia] = float(np.max(apf[ma]))
                    pf_all_p95[itau, ia] = self._weighted_percentile(apf[ma], aw[ma], 95.0)

        self.pf_fan_max = pf_fan_max.astype(np.float64)
        self.pf_fan_p95 = pf_fan_p95.astype(np.float64)
        self.pf_all_max = pf_all_max.astype(np.float64)
        self.pf_all_p95 = pf_all_p95.astype(np.float64)
        self.max_a_by_H_fan = max_a_by_H_fan
        self.max_a_by_H_all = max_a_by_H_all
        self.min_H_for_a = min_H_for_a
        self.mc_min_escape_frac = float(min_esc)

        self._ltau_g = np.log10(np.maximum(self.mc_tau_grid, 1e-3)).astype(np.float64)
        self._la_g = np.log10(a_grid).astype(np.float64)

        valid_all = np.all(np.isfinite(self.pf_all_max), axis=0)
        valid_fan = np.all(np.isfinite(self.pf_fan_max), axis=0)
        self._valid_all_la = np.log10(a_grid[valid_all]).astype(np.float64)
        self._valid_all_pf_max = np.ascontiguousarray(self.pf_all_max[:, valid_all], dtype=np.float64)
        self._valid_all_pf_p95 = np.ascontiguousarray(self.pf_all_p95[:, valid_all], dtype=np.float64)
        self._valid_fan_la = np.log10(a_grid[valid_fan]).astype(np.float64)
        self._valid_fan_pf_max = np.ascontiguousarray(self.pf_fan_max[:, valid_fan], dtype=np.float64)
        self.a_sampled_max_all = float(a_grid[valid_all][-1]) if np.any(valid_all) else 1.0
        self.a_sampled_max_fan = float(a_grid[valid_fan][-1]) if np.any(valid_fan) else 1.0
        print(
            f"      3D MC Pareto (200 cfgs x {self.mc_photons} ph, N_eff>={self.mc_min_neff}, "
            f"min_esc={min_esc:.5f}, sampled a<={self.a_sampled_max_all:g} all / <={self.a_sampled_max_fan:g} fan) "
            f"done in {_t.time()-t0:.1f}s",
            flush=True
        )

    def pf_upper_bound(self, a_beam, tau_lt_H, mode="all_strict"):
        """Fast Numba bilinear lookup of PF upper bound for beaming a_beam and tau_lt_H.
        Any a_beam above the largest sampled grid bin in H/R <= 80 is treated as UNCONSTRAINED
        (returns 1.0), never interpolated toward zero."""
        lt = math.log10(max(tau_lt_H, 1e-3))
        if mode == "fan_strict":
            if a_beam > self.a_sampled_max_fan:
                return 1.0
            la = math.log10(max(a_beam, 1.0))
            val = _interp2d_fast(lt, la, self._ltau_g, self._valid_fan_la, self._valid_fan_pf_max)
        elif mode == "all_p95":
            if a_beam > self.a_sampled_max_all:
                return 1.0
            la = math.log10(max(a_beam, 1.0))
            val = _interp2d_fast(lt, la, self._ltau_g, self._valid_all_la, self._valid_all_pf_p95)
        else:
            if a_beam > self.a_sampled_max_all:
                return 1.0
            la = math.log10(max(a_beam, 1.0))
            val = _interp2d_fast(lt, la, self._ltau_g, self._valid_all_la, self._valid_all_pf_max)
        return min(max(val, 0.0), 1.0)

    def max_a_for_funnel_depth(self, H_f_over_RM, mode="all_strict"):
        """Maximum beaming amplification achievable for a funnel of aspect ratio H_f / R_M.
        Funnel depths beyond the simulated grid (H_f/R_M > 80) are treated as unconstrained (inf)."""
        d = self.max_a_by_H_fan if mode == "fan_strict" else self.max_a_by_H_all
        hs = np.array(sorted(d.keys()))
        av = np.array([d[h] for h in hs])
        if H_f_over_RM <= hs[0]:
            return float(av[0])
        if H_f_over_RM > hs[-1]:
            return float("inf")
        return float(np.interp(H_f_over_RM, hs, av))

    def analyze_source(self, src, wind_mode="chashkina", col_key="fid_f1_z02_l3",
                       pf_mode="all_strict", use_propeller=True, use_m82_orbital=False,
                       use_pf_range_min=True, n_B=120, n_a=100):
        """Perform complete 2D grid feasibility & necessity-bound inversion in (B_dip, a_beam)
        space for a single PULX, evaluating:
          - C1: Corotation (omega_s < 0.98)
          - C2: Spin-up torque envelope across GL79 / Wang95 / KR07 / min-max torque models
          - C3: Self-consistent 3D MC funnel beaming + PF + light-travel-time bound
          - C4: High-to-low flux transition / propeller constraint
          - C5: Accretion column capacity (pure dipole vs multipolar B_surf/B_dip > 1)
        """
        P = src["P_s"]
        L_iso = src["L_iso_on_erg_s"]
        L_iso_lo, L_iso_hi = src["L_iso_on_range_erg_s"]
        L_iso_peak = src["L_iso_max_erg_s"]
        PF_req = src["PF_obs_range"][0] if use_pf_range_min else src["PF_obs"]
        Pdot_on = src["Pdot_on_s_s"]
        Pdot_lo, Pdot_hi = src["Pdot_on_range_s_s"]  # note negative numbers: Pdot_lo is MORE negative!

        B_grid = np.geomspace(1.0e11, 5.0e14, n_B)
        a_grid = np.geomspace(1.0, 100.0, n_a)

        # Boolean feasibility masks over (n_B, n_a)
        m_C1 = np.zeros((n_B, n_a), dtype=bool)
        m_C2 = np.zeros((n_B, n_a), dtype=bool)
        m_C3_pf = np.zeros((n_B, n_a), dtype=bool)
        m_C3_fun = np.zeros((n_B, n_a), dtype=bool)
        m_C4 = np.zeros((n_B, n_a), dtype=bool)
        m_C4_cross = np.ones((n_B, n_a), dtype=bool)
        m_C4_spindown = np.ones((n_B, n_a), dtype=bool)
        m_C5_dip = np.zeros((n_B, n_a), dtype=bool)
        m_orb = np.ones((n_B, n_a), dtype=bool)

        req_mult_ratio = np.full((n_B, n_a), np.nan)
        dip_deficit = np.full((n_B, n_a), np.nan)
        omega_s_map = np.zeros((n_B, n_a))
        Hf_map = np.zeros((n_B, n_a))

        # Precompute propeller dipole bounds if applicable
        prop_B_lo, prop_B_hi = 0.0, 1e30
        if use_propeller:
            ttype = src["transition_type_obs"]
            if ttype == "confirmed_propeller_spindown":
                # NGC 5907 ULX-1: propeller transition at L_prop in [1.0, 2.5]e39 AND off-state spin-down!
                # Check B_dip where R_M(B_dip, L_prop / a_prop) == R_co for a_prop in [1, a_beam]
                # Plus off-state spin-down bracket (subsonic propeller to Parfrey open flux)
                sp_est = propeller_spindown_B_estimates(P, src["Pdot_off_s_s"], M_ns=self.M_ns, R_ns=self.R_ns)
                # Conservative off-state spin-down band: [0.5*B_ssp_eq, 1.5*B_psb_pole] (~[3.45e12, 1.13e14] G at 1.4 Msun);
                # transition-luminosity crossing (L_prop in [1.0, 2.5]e39 erg/s) is checked separately in c4_cross below.
                prop_B_lo = 0.5 * sp_est["B_dip_ssp_eq_G"]
                prop_B_hi = 1.5 * sp_est["B_dip_psb_pole_G"]
            elif ttype == "no_propeller_down_to_quiescence":
                # Swift J0243.6+6124: accreting & pulsing down to L_min = 6e35 erg/s (sub-Eddington, a=1)
                L_min = src["L_prop_upper_erg_s"]
                Mdot_min = L_min * self.R_ns / (G * self.M_ns)
                # Standard gas-dominated thin disk xi ~ 0.5-1.0 at L_min -> R_M(B_dip, Mdot_min) <= R_co
                R_co = r_corotation(P, self.M_ns)
                # mu_max from 0.5 * R_A_std <= R_co -> R_A_std = (mu^2/(Mdot*sqrt(2GM)))^(2/7) <= 2*R_co
                mu_max = math.sqrt((2.0 * R_co) ** 3.5 * Mdot_min * math.sqrt(2.0 * G * self.M_ns))
                prop_B_hi = 2.0 * mu_max / (self.R_ns ** 3)  # ~6e12 G!
            elif ttype in ("bimodal_propeller_or_precession", "candidate_propeller_or_superorb_offstate"):
                # Checked directly against L_prop_obs_range inside loop (allowing a_prop in [1, a_beam])
                pass

        for i, B_dip in enumerate(B_grid):
            for j, a_beam in enumerate(a_grid):
                L_int = L_iso / a_beam
                Mdot_in = L_int * self.R_ns / (G * self.M_ns)
                ds = self.disk_state_from_Mdot_in(B_dip, Mdot_in, P, wind_mode=wind_mode)
                R_M = ds["R_M_cm"]
                R_sph = ds["R_sph_cm"]
                ws = ds["omega_s"]
                Hf_RM = ds["H_f_over_RM"]
                omega_s_map[i, j] = ws
                Hf_map[i, j] = Hf_RM

                # C1: Corotation (steady accretion requires R_M < R_co)
                c1 = (ws < 0.98)
                m_C1[i, j] = c1

                # C2: Spin-up torque consistency across torque-model envelope & L_iso / Pdot_on ranges
                if Pdot_on is None:
                    # NGC 1313 X-2: spin torque unconstrained due to orbital Doppler dominance
                    c2 = c1
                else:
                    # Evaluate torque envelope across [L_iso_lo, L_iso_hi] and n(ws) in [min_env, max_env]
                    n_models = [dimensionless_torque(ws, m) for m in ("gl79", "wang95", "kr07", "min_envelope", "max_envelope")]
                    n_pos_max = max(n_models)
                    valid_n = [max(0.0, nm) for nm in n_models if nm > -5.0]
                    n_pos_min = min(valid_n) if (len(valid_n) > 0 and min(n_models) > 0.0) else 0.0
                    # Check if observed |Pdot_on| range overlaps achievable |Pdot_model| range
                    pdot_abs_max = (P**2 / (2.0 * math.pi * self.I_ns)) * max(0.0, n_pos_max) * (L_iso_hi / a_beam * self.R_ns / (G * self.M_ns)) * math.sqrt(G * self.M_ns * R_M)
                    pdot_abs_min = (P**2 / (2.0 * math.pi * self.I_ns)) * max(0.0, n_pos_min) * (L_iso_lo / a_beam * self.R_ns / (G * self.M_ns)) * math.sqrt(G * self.M_ns * R_M)
                    obs_min = abs(Pdot_hi)  # smaller magnitude
                    obs_max = abs(Pdot_lo)  # larger magnitude
                    c2 = c1 and (pdot_abs_max >= obs_min) and (pdot_abs_min <= obs_max)
                m_C2[i, j] = c2

                # C3: 3D MC wind-funnel beaming + pulsed fraction + light-travel-time bound
                # Light-travel-time parameter tau_lt = H_f / (c * P_spin), using actual funnel height H_f = max(R_sph - R_M, min_H(a)*R_M)
                H_min_needed = float(np.interp(a_beam, self.mc_a_grid, self.min_H_for_a))
                H_eff_cm = max(R_sph, H_min_needed * R_M) if a_beam > 2.2 else 0.0
                tau_lt = H_eff_cm / (C * P)
                pf_cap = self.pf_upper_bound(a_beam, tau_lt, mode=pf_mode)
                m_C3_pf[i, j] = (pf_cap >= PF_req)

                # Self-consistent funnel capacity: can the disk's actual supercritical wind funnel H_f/R_M achieve a_beam?
                # Allow 1.5x margin on H_f/R_M to account for wind launching outside R_sph / geometry
                a_cap_fun = self.max_a_for_funnel_depth(1.5 * Hf_RM, mode=pf_mode)
                m_C3_fun[i, j] = (a_beam <= a_cap_fun)

                # C4: Propeller / high-to-low transition constraint
                c4 = True
                c4_cross = True
                c4_spindown = True
                if use_propeller:
                    ttype = src["transition_type_obs"]
                    if ttype == "confirmed_propeller_spindown":
                        # Must enter propeller at L_prop in [1.0, 2.5]e39 (allowing a_prop in [1, a_beam])
                        # AND lie in off-state spin-down dipole band [prop_B_lo, prop_B_hi]
                        # (for NGC 5907 ULX-1, the transition-luminosity crossing condition sets the
                        # fiducial [1.40, 3.07]e13 G range; the off-state band [3.45e12, 1.13e14] G is wider/non-binding)
                        Lp_lo, Lp_hi = src["L_prop_obs_range_erg_s"]
                        ds_hi = self.disk_state_from_Mdot_in(B_dip, Lp_hi * self.R_ns / (G * self.M_ns), P, wind_mode=wind_mode)
                        ds_lo = self.disk_state_from_Mdot_in(B_dip, (Lp_lo / a_beam) * self.R_ns / (G * self.M_ns), P, wind_mode=wind_mode)
                        # R_M increases as Mdot decreases -> ds_hi has smaller omega_s, ds_lo has larger omega_s
                        c4_cross = (ds_hi["omega_s"] <= 1.15) and (ds_lo["omega_s"] >= 0.85)
                        c4_spindown = (prop_B_lo <= B_dip <= prop_B_hi)
                        c4 = c4_cross and c4_spindown
                    elif ttype == "no_propeller_down_to_quiescence":
                        c4 = (B_dip <= prop_B_hi)
                    elif ttype in ("bimodal_propeller_or_precession", "candidate_propeller_or_superorb_offstate"):
                        Lp_lo, Lp_hi = src["L_prop_obs_range_erg_s"]
                        ds_hi = self.disk_state_from_Mdot_in(B_dip, Lp_hi * self.R_ns / (G * self.M_ns), P, wind_mode=wind_mode)
                        ds_lo = self.disk_state_from_Mdot_in(B_dip, (Lp_lo / a_beam) * self.R_ns / (G * self.M_ns), P, wind_mode=wind_mode)
                        c4_cross = (ds_hi["omega_s"] <= 1.20) and (ds_lo["omega_s"] >= 0.80)
                        c4 = c4_cross
                m_C4[i, j] = c4
                m_C4_cross[i, j] = c4_cross
                m_C4_spindown[i, j] = c4_spindown

                # Optional M82 X-2 orbital decay constraint (Bachetti+22: Mdot_0 >= 150 Mdot_Edd_acc)
                if use_m82_orbital and src["id"] == "M82_X2":
                    m_orb[i, j] = (ds["mdot_0_acc"] >= 100.0)  # conservative >= 100 Eddington

                # C5: Accretion column luminosity capacity at peak/on luminosity!
                # Check against on-state luminosity L_iso_lo / a_beam (conservative lower bound on L_int!)
                L_int_cons = L_iso_lo / a_beam
                L_col_dip = self.max_column_luminosity(B_dip, 1.0, R_M, key=col_key)
                dip_deficit[i, j] = L_int_cons / L_col_dip
                m_C5_dip[i, j] = (L_col_dip >= L_int_cons)

                # If pure dipole insufficient, find minimum multipole ratio R_m = B_surf/B_dip
                if L_col_dip >= L_int_cons:
                    req_mult_ratio[i, j] = 1.0
                else:
                    # Scan log10(R_m) in [0, 2] via binary search
                    L_col_hi = self.max_column_luminosity(B_dip, 100.0, R_M, key=col_key)
                    if L_col_hi < L_int_cons:
                        req_mult_ratio[i, j] = np.inf
                    else:
                        lo_r, hi_r = 0.0, 2.0
                        for _ in range(18):
                            mid_r = 0.5 * (lo_r + hi_r)
                            if self.max_column_luminosity(B_dip, 10.0 ** mid_r, R_M, key=col_key) >= L_int_cons:
                                hi_r = mid_r
                            else:
                                lo_r = mid_r
                        req_mult_ratio[i, j] = 10.0 ** hi_r

        # Combine constraints progressively to diagnose EXACTLY which constraint excludes pure dipoles!
        # Track BOTH:
        #   - "pf_only": C1 & C2 & C3_pf & C4 & m_orb (does NOT assume Chashkina funnel depth limit, only MC PF bound!)
        #   - "full":    C1 & C2 & C3_pf & C3_fun & C4 & m_orb (full self-consistent disk-funnel coupling!)
        m_pre_pf = m_C1 & m_C2 & m_C3_pf & m_C4 & m_orb
        m_pre_full = m_pre_pf & m_C3_fun

        m_dip_pf = m_pre_pf & m_C5_dip
        m_dip_full = m_pre_full & m_C5_dip

        m_mult_pf = m_pre_pf & np.isfinite(req_mult_ratio)
        m_mult_full = m_pre_full & np.isfinite(req_mult_ratio)

        def summarize_mask(mask, name):
            if not np.any(mask):
                return {"feasible": False}
            bi, aj = np.where(mask)
            Bs = B_grid[bi]
            as_ = a_grid[aj]
            rms = req_mult_ratio[bi, aj]
            Bsurfs = Bs * rms
            return {
                "feasible": True,
                "n_cells": int(len(bi)),
                "B_dip_min_G": float(np.min(Bs)),
                "B_dip_max_G": float(np.max(Bs)),
                "a_beam_min": float(np.min(as_)),
                "a_beam_max": float(np.max(as_)),
                "mult_ratio_min": float(np.min(rms)),
                "mult_ratio_med": float(np.median(rms)),
                "B_surf_min_G": float(np.min(Bsurfs)),
                "B_surf_max_G": float(np.max(Bsurfs)),
                "omega_s_range": [float(np.min(omega_s_map[bi, aj])), float(np.max(omega_s_map[bi, aj]))],
            }

        # Pure-dipole deficit factor across all points satisfying C1..C4:
        def_pf = float(np.nanmin(dip_deficit[m_pre_pf])) if np.any(m_pre_pf) else float("nan")
        def_full = float(np.nanmin(dip_deficit[m_pre_full])) if np.any(m_pre_full) else float("nan")

        # Compute BOTH:
        #   - a_max_torque_only: corotation + spin-up torque ONLY (C1 & C2 & m_orb, WITHOUT C4 propeller/non-propeller cuts)
        #   - a_max_torque_with_propeller: corotation + spin-up torque + C4 propeller/non-propeller cut (C1 & C2 & C4 & m_orb)
        # and distinguish the sampled H/R <= 80 PF ceiling from the unconstrained-depth PF ceiling
        m_c12_only = m_C1 & m_C2 & m_orb
        m_c12_c4 = m_C1 & m_C2 & m_C4 & m_orb
        a_max_torque_only = float(np.max(a_grid[np.where(m_c12_only)[1]])) if np.any(m_c12_only) else float("nan")
        a_max_torque_with_prop = float(np.max(a_grid[np.where(m_c12_c4)[1]])) if np.any(m_c12_c4) else float("nan")
        a_max_pf = float(np.max(a_grid[np.where(m_pre_pf)[1]])) if np.any(m_pre_pf) else float("nan")
        a_samp_cap = self.a_sampled_max_fan if pf_mode == "fan_strict" else self.a_sampled_max_all
        m_pre_pf_sampled = m_pre_pf & (a_grid[None, :] <= a_samp_cap)
        a_max_pf_sampled_H80 = (
            float(np.max(a_grid[np.where(m_pre_pf_sampled)[1]])) if np.any(m_pre_pf_sampled) else float("nan")
        )
        pf_unconstrained_high_a = bool(np.any(m_pre_pf & (a_grid[None, :] > a_samp_cap)))

        # Check pure-dipole NO-beaming (a <= 2.0) feasibility too!
        m_dip_nobeam = m_dip_pf & (a_grid[None, :] <= 2.0)

        # C4 attribution diagnostics (separating transition-luminosity crossing vs off-state spin-down band)
        c4_diag = {"use_propeller": bool(use_propeller), "transition_type": src["transition_type_obs"]}
        if use_propeller and src["transition_type_obs"] == "confirmed_propeller_spindown":
            m_full_cross_only = m_C1 & m_C2 & m_C3_pf & m_C3_fun & m_C4_cross & m_orb & np.isfinite(req_mult_ratio)
            m_full_spindown_only = m_C1 & m_C2 & m_C3_pf & m_C3_fun & m_C4_spindown & m_orb & np.isfinite(req_mult_ratio)
            c4_diag["offstate_spindown_B_band_G"] = [float(prop_B_lo), float(prop_B_hi)]
            if np.any(m_full_cross_only):
                bi_co = np.where(m_full_cross_only)[0]
                c4_diag["full_B_dip_cross_only_G"] = [float(np.min(B_grid[bi_co])), float(np.max(B_grid[bi_co]))]
            if np.any(m_full_spindown_only):
                bi_so = np.where(m_full_spindown_only)[0]
                c4_diag["full_B_dip_spindown_only_G"] = [float(np.min(B_grid[bi_so])), float(np.max(B_grid[bi_so]))]
            c4_diag["offstate_band_binds_full"] = bool(not np.array_equal(m_mult_full, m_full_cross_only))
        elif use_propeller and src["transition_type_obs"] == "no_propeller_down_to_quiescence":
            c4_diag["non_propeller_B_dip_max_G"] = float(prop_B_hi)

        return {
            "source_id": src["id"],
            "source_name": src["name"],
            "config": {
                "wind_mode": wind_mode, "col_key": col_key, "pf_mode": pf_mode,
                "use_propeller": use_propeller, "use_m82_orbital": use_m82_orbital,
                "PF_req": PF_req
            },
            "a_max_torque_only": a_max_torque_only,
            "a_max_torque_with_propeller": a_max_torque_with_prop,
            "a_max_with_PF": a_max_pf,
            "a_max_with_PF_sampled_H80": a_max_pf_sampled_H80,
            "pf_unconstrained_above_sampled": pf_unconstrained_high_a,
            "a_sampled_ceiling": a_samp_cap,
            "c4_diagnostics": c4_diag,
            "pure_dipole_deficit_pf_only": def_pf,
            "pure_dipole_deficit_full": def_full,
            "pure_dipole_no_beam_feasible": bool(np.any(m_dip_nobeam)),
            "pure_dipole_pf_only": summarize_mask(m_dip_pf, "dip_pf"),
            "pure_dipole_full": summarize_mask(m_dip_full, "dip_full"),
            "multipolar_pf_only": summarize_mask(m_mult_pf, "mult_pf"),
            "multipolar_full": summarize_mask(m_mult_full, "mult_full"),
            "grids": {
                "B_grid": B_grid, "a_grid": a_grid,
                "m_C1": m_C1, "m_C2": m_C2, "m_C3_pf": m_C3_pf, "m_C3_fun": m_C3_fun,
                "m_C4": m_C4, "m_C5_dip": m_C5_dip, "m_pre_full": m_pre_full,
                "m_dip_full": m_dip_full, "m_mult_full": m_mult_full,
                "req_mult_ratio": req_mult_ratio, "dip_deficit": dip_deficit,
            }
        }
