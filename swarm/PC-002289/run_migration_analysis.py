#!/usr/bin/env python3
"""
PC-002289: Physical Mechanisms Driving Radial Migration of Stars and Gas in Disk Galaxies

Self-contained, offline, reproducible analysis pipeline combining:
  Module 0: Exact mathematical unit tests & analytical benchmarks (gradient check,
            static axisymmetric energy/L_z conservation, steady rotating bar Jacobi
            integral & resonant churning/heating benchmark, and 2.22 Myr vs 22.2 Myr
            temporal-interpolation self-calibration on FIRE-2 snaps 590..600).
  Module 1: Real cosmological FIRE-2 DR2 non-axisymmetric harmonic torque spectra,
            unaliased high-cadence (590..600) and prior-free multi-Gyr (500..590)
            pattern speeds, and first-order Born resonant torque spectral tests
            across 4 MW-mass galaxies (m12m, m12b, m12i, m12f; snaps 500..600,
            t = 11.694 -> 13.799 Gyr, dt = 2.105 Gyr).
  Module 2: Causal harmonic-ablation orbit integrations (7 potential toggles x 4 galaxies
            x 6,000 stars = 168,000 cosmological orbits) isolating baryonic m=1, m=2,
            m=3+4, and dark-matter/satellite tidal torques, nonlinear resonance overlap,
            cold churning vs. hot blurring, inward/outward heating asymmetry, synthetic
            chemical tagging observables, pure frequency-shift counterfactual tests of
            m=1 suppression, independent 3D vertical cross-check (m12m, m12f),
            and full convergence/sensitivity suite (dt, N_orb, cadence, interp scheme).
  Module 3: (A) Mass-conserving linearized 2D cylindrical forced-dissipative gas response
            driven by the time-averaged amplitude and coherent radial winding phase of
            the FIRE-2 m12m & m12i m=2 potentials (plus non-winding reference, pattern-speed
            sensitivity, exact Reynolds-stress non-acceleration balance, and exponential-disk
            check; zero artificial rescaling); (B) Exact heteroscedastic hierarchical
            Bayesian/profile meta-regression of all 45 VLT/MUSE spirals (Sánchez-Menguiano+20
            Table 1, arXiv:2001.03450) controlling for stellar mass and spatial resolution.

Run from any working directory:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 run_migration_analysis.py
"""
import csv
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline, RectBivariateSpline
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import lpmv
from scipy.stats import ks_2samp, norm, skew, kurtosis

BASE_DIR = Path(__file__).resolve().parent
DATA_NPZ = BASE_DIR / "data" / "fire2_potentials_4gal.npz"
MUSE_CSV = BASE_DIR / "data" / "muse45_sanchez20.csv"
OUT_JSON = BASE_DIR / "results_summary.json"

# Exact unit conversion: 1 km/s = 1.0227121650537077 kpc / Gyr
KPC_PER_GYR_PER_KMS = 1.0227121650537077
# Acceleration unit: (km/s)^2 / kpc -> (km/s) / Gyr is multiply by KPC_PER_GYR_PER_KMS
ACC_TO_KMS_PER_GYR = KPC_PER_GYR_PER_KMS

# 4th-order symplectic Yoshida coefficients
_CBRT2 = 2.0 ** (1.0 / 3.0)
YOSHIDA_W1 = 1.0 / (2.0 - _CBRT2)
YOSHIDA_W0 = -_CBRT2 / (2.0 - _CBRT2)
YOSHIDA_C = np.array([0.5 * YOSHIDA_W1, 0.5 * (YOSHIDA_W1 + YOSHIDA_W0),
                      0.5 * (YOSHIDA_W1 + YOSHIDA_W0), 0.5 * YOSHIDA_W1])
YOSHIDA_D = np.array([YOSHIDA_W1, YOSHIDA_W0, YOSHIDA_W1])

GALAXIES = ["m12m", "m12b", "m12i", "m12f"]


# =============================================================================
# 1. FAST VECTORIZED CUBIC-SPLINE POTENTIAL EVALUATOR (2D TILT-FREE MIDPLANE)
# =============================================================================
def build_cubic_spline_operator(u_grid):
    """Build exact linear operator M_spl of shape (4, n_seg, n_knots) mapping knot
    values y (n_knots,) -> CubicSpline polynomial coeffs c (4, n_seg) in du = u - u_grid[i]."""
    n = len(u_grid)
    M = np.zeros((4, n - 1, n), dtype=np.float64)
    for j in range(n):
        e = np.zeros(n, dtype=np.float64)
        e[j] = 1.0
        cs = CubicSpline(u_grid, e, bc_type="not-a-knot")
        M[:, :, j] = cs.c
    return M


class Fire2MidplanePotential:
    """Time-evolving non-axisymmetric midplane potential for a FIRE-2 galaxy with
    selective causal harmonic toggles and validated corotation-prior polar-phase
    (or Cartesian) temporal interpolation."""

    def __init__(self, npz_data, gal, interp_mode="polar", snap_stride=1):
        self.gal = gal
        self.interp_mode = interp_mode
        times_all = npz_data[f"{gal}_times"]
        R_nodes = npz_data[f"{gal}_R"]
        bar_all = npz_data[f"{gal}_bar_harm"]    # (101, 20, 9)
        dark_all = npz_data[f"{gal}_dark_harm"]  # (101, 20, 9)

        # Always include final snapshot when subsampling stride
        idx = list(range(0, len(times_all), snap_stride))
        if idx[-1] != len(times_all) - 1:
            idx.append(len(times_all) - 1)
        idx = np.array(idx, dtype=np.int32)

        self.times = times_all[idx].copy()
        self.R_nodes = R_nodes.copy()
        self.u_grid = np.arcsinh(self.R_nodes)
        self.M_spl = build_cubic_spline_operator(self.u_grid)  # (4, 19, 20)
        self.bar_harm = bar_all[idx].copy()
        self.dark_harm = dark_all[idx].copy()
        self.n_snap = len(self.times)
        self.n_R = len(self.R_nodes)

        # Precompute axisymmetric rotation curve v_c(R, t) and Omega_c(R, t) [rad/Gyr]
        # using total m=0 = bar_m0 + dark_m0
        self.tot_m0 = self.bar_harm[:, :, 0] + self.dark_harm[:, :, 0]
        self.vc_grid = np.zeros((self.n_snap, self.n_R), dtype=np.float64)
        self.om_grid = np.zeros((self.n_snap, self.n_R), dtype=np.float64)
        for k in range(self.n_snap):
            cs0 = CubicSpline(self.u_grid, self.tot_m0[k], bc_type="not-a-knot")
            dphi_du = cs0(self.u_grid, 1)
            dphi_dR = dphi_du / np.sqrt(1.0 + self.R_nodes ** 2)
            vc2 = np.maximum(self.R_nodes * dphi_dR, 1.0)
            self.vc_grid[k] = np.sqrt(vc2)
            # Omega_c in rad/Gyr
            self.om_grid[k] = (self.vc_grid[k] / self.R_nodes) * KPC_PER_GYR_PER_KMS

        # Precompute polar amplitude and unwrapped phase steps for polar-phase interpolation
        self._precompute_polar()

    def _precompute_polar(self):
        """Precompute (A, theta, dtheta) for each snapshot step for bar & dark m=1..4.
        Unwrapping prior:
          - Baryonic m=2,3,4: corotation-prior 0.75 * m * Omega_c(R) * dt (prograde bars/spirals)
          - Baryonic m=1 & Dark m=1..4: slow-mode prior 0.0 (nearest branch in [-pi, pi])
        Validated directly against 2.22 Myr ground truth on snaps 590..600 (Module 0.4).
        """
        self.polar = {}
        for comp_name, arr in [("bar", self.bar_harm), ("dark", self.dark_harm)]:
            A = np.zeros((self.n_snap, self.n_R, 4), dtype=np.float64)
            th = np.zeros((self.n_snap, self.n_R, 4), dtype=np.float64)
            dth = np.zeros((self.n_snap - 1, self.n_R, 4), dtype=np.float64)
            for m in range(1, 5):
                C = arr[:, :, 2 * m - 1]
                S = arr[:, :, 2 * m]
                A[:, :, m - 1] = np.hypot(C, S)
                th[:, :, m - 1] = np.arctan2(S, C)
                for k in range(self.n_snap - 1):
                    dt = self.times[k + 1] - self.times[k]
                    om_mid = 0.5 * (self.om_grid[k] + self.om_grid[k + 1])
                    if comp_name == "bar" and m >= 2:
                        prior = 0.75 * m * om_mid * dt
                    else:
                        prior = np.zeros(self.n_R, dtype=np.float64)
                    raw_diff = th[k + 1, :, m - 1] - th[k, :, m - 1]
                    # Closest branch to prior
                    dth[k, :, m - 1] = prior + ((raw_diff - prior + np.pi) % (2.0 * np.pi) - np.pi)
            self.polar[comp_name] = (A, th, dth)

    def get_harm_knots(self, t, bar_modes, dark_modes):
        """Return interpolated harmonic knot table shape (n_R, 9) at time t for
        requested active baryonic modes (tuple of m in 0..4) and dark modes."""
        # Clamp t inside [times[0], times[-1]]
        if t <= self.times[0]:
            k, w = 0, 0.0
        elif t >= self.times[-1]:
            k, w = self.n_snap - 2, 1.0
        else:
            k = int(np.searchsorted(self.times, t, side="right")) - 1
            k = min(max(k, 0), self.n_snap - 2)
            w = (t - self.times[k]) / (self.times[k + 1] - self.times[k])

        H = np.zeros((self.n_R, 9), dtype=np.float64)
        if 0 in bar_modes:
            H[:, 0] += (1.0 - w) * self.bar_harm[k, :, 0] + w * self.bar_harm[k + 1, :, 0]
        if 0 in dark_modes:
            H[:, 0] += (1.0 - w) * self.dark_harm[k, :, 0] + w * self.dark_harm[k + 1, :, 0]

        for comp_name, modes, arr in [("bar", bar_modes, self.bar_harm),
                                      ("dark", dark_modes, self.dark_harm)]:
            A, th, dth = self.polar[comp_name]
            for m in modes:
                if m == 0:
                    continue
                if self.interp_mode == "polar":
                    Am = (1.0 - w) * A[k, :, m - 1] + w * A[k + 1, :, m - 1]
                    thm = th[k, :, m - 1] + w * dth[k, :, m - 1]
                    H[:, 2 * m - 1] += Am * np.cos(thm)
                    H[:, 2 * m] += Am * np.sin(thm)
                else:
                    H[:, 2 * m - 1] += (1.0 - w) * arr[k, :, 2 * m - 1] + w * arr[k + 1, :, 2 * m - 1]
                    H[:, 2 * m] += (1.0 - w) * arr[k, :, 2 * m] + w * arr[k + 1, :, 2 * m]
        return H

    def eval_potential_and_accel(self, x, y, t, bar_modes, dark_modes, active_m=(0, 1, 2, 3, 4)):
        """Vectorized evaluation of Phi [(km/s)^2] and Cartesian accel (ax, ay) [(km/s)^2/kpc]."""
        H = self.get_harm_knots(t, bar_modes, dark_modes)  # (20, 9)
        # Spline coeffs: (4, 19, 9)
        C_spl = np.tensordot(self.M_spl, H, axes=([2], [0]))

        R = np.hypot(x, y)
        R_safe = np.maximum(R, 0.105)
        u = np.arcsinh(R_safe)
        seg = np.clip(np.searchsorted(self.u_grid, u, side="right") - 1, 0, self.n_R - 2)
        du = u - self.u_grid[seg]
        inv_sqrt = 1.0 / np.sqrt(1.0 + R_safe * R_safe)

        # Evaluate ONLY active harmonic spline channels for all particles (3-6x faster, bit-exact!)
        active_cols = [0]
        for m in active_m:
            if m > 0:
                active_cols.extend([2 * m - 1, 2 * m])
        ac = np.array(active_cols, dtype=np.int32)
        C_act = C_spl[:, :, ac]  # (4, 19, n_act)
        c0 = C_act[0, seg]  # (N, n_act)
        c1 = C_act[1, seg]
        c2 = C_act[2, seg]
        c3 = C_act[3, seg]
        du_col = du[:, None]
        val = ((c0 * du_col + c1) * du_col + c2) * du_col + c3
        dval_dR = ((3.0 * c0 * du_col + 2.0 * c1) * du_col + c2) * inv_sqrt[:, None]

        cos1 = x / R_safe
        sin1 = y / R_safe

        phi_tot = val[:, 0].copy()
        dphi_dR = dval_dR[:, 0].copy()
        dphi_dph = np.zeros_like(R)

        # Chebyshev recursion for cos(m*phi), sin(m*phi)
        pos_m = [m for m in active_m if m > 0]
        if pos_m:
            max_m = max(pos_m)
            col_map = {m: 1 + 2 * i for i, m in enumerate(pos_m)}
            cm_prev, sm_prev = 1.0, 0.0
            cm, sm = cos1, sin1
            for m in range(1, max_m + 1):
                if m in col_map:
                    kc = col_map[m]
                    ks = kc + 1
                    vc = val[:, kc]
                    vs = val[:, ks]
                    phi_tot += vc * cm + vs * sm
                    dphi_dR += dval_dR[:, kc] * cm + dval_dR[:, ks] * sm
                    dphi_dph += m * (-vc * sm + vs * cm)
                if m < max_m:
                    cm_next = 2.0 * cos1 * cm - cm_prev
                    sm_next = 2.0 * cos1 * sm - sm_prev
                    cm_prev, sm_prev = cm, sm
                    cm, sm = cm_next, sm_next

        f_R = -dphi_dR
        f_phi = -dphi_dph / R_safe
        ax = f_R * cos1 - f_phi * sin1
        ay = f_R * sin1 + f_phi * cos1
        return phi_tot, ax, ay

    def axi_props(self, R_eval, t):
        """Return exact axisymmetric (Phi0, dPhi0/dR, v_c, Omega [km/s/kpc], kappa [km/s/kpc]) at R_eval, t."""
        H = self.get_harm_knots(t, (0,), (0,))
        cs0 = CubicSpline(self.u_grid, H[:, 0], bc_type="not-a-knot")
        u = np.arcsinh(R_eval)
        phi0 = cs0(u)
        d1u = cs0(u, 1)
        d2u = cs0(u, 2)
        s = np.sqrt(1.0 + R_eval * R_eval)
        dphi_dR = d1u / s
        d2phi_dR2 = (d2u - (R_eval / s) * d1u) / (s * s)
        vc2 = np.maximum(R_eval * dphi_dR, 1.0)
        vc = np.sqrt(vc2)
        om = vc / R_eval  # km/s/kpc
        kap2 = np.maximum(d2phi_dR2 + 3.0 * dphi_dR / R_eval, 0.25 * om * om)
        kap = np.sqrt(kap2)
        return phi0, dphi_dR, vc, om, kap

    def build_Rg_mapper(self, t):
        """Return (Lz_to_Rg_spline, Phi0_cs) at time t for exact guiding-radius and
        exact nonlinear radial energy E_rad calculations."""
        R_dense = np.geomspace(0.15, 38.0, 400)
        phi0, _, vc, _, _ = self.axi_props(R_dense, t)
        Lz_c = R_dense * vc
        # Ensure strict monotonicity for inversion (rare inner dips)
        Lz_mono = np.maximum.accumulate(Lz_c + np.linspace(0, 1e-6, len(Lz_c)))
        Rg_spl = CubicSpline(Lz_mono, R_dense, extrapolate=True)
        H = self.get_harm_knots(t, (0,), (0,))
        phi0_cs = CubicSpline(self.u_grid, H[:, 0], bc_type="not-a-knot")
        return Rg_spl, phi0_cs


def integrate_2d_yoshida(pot, x0, y0, vx0, vy0, t_start, t_end, dt_gyr,
                         bar_modes, dark_modes):
    """4th-order symplectic Yoshida integrator in Cartesian (x, y) [kpc], (vx, vy) [km/s]."""
    active_m = tuple(sorted(set(bar_modes) | set(dark_modes)))
    x = x0.copy()
    y = y0.copy()
    vx = vx0.copy()
    vy = vy0.copy()

    n_steps = int(round((t_end - t_start) / dt_gyr))
    dt = (t_end - t_start) / n_steps
    t = t_start

    for _ in range(n_steps):
        # Drift 1
        x += YOSHIDA_C[0] * dt * KPC_PER_GYR_PER_KMS * vx
        y += YOSHIDA_C[0] * dt * KPC_PER_GYR_PER_KMS * vy
        t += YOSHIDA_C[0] * dt
        # Kick 1
        _, ax, ay = pot.eval_potential_and_accel(x, y, t, bar_modes, dark_modes, active_m)
        vx += YOSHIDA_D[0] * dt * ACC_TO_KMS_PER_GYR * ax
        vy += YOSHIDA_D[0] * dt * ACC_TO_KMS_PER_GYR * ay
        # Drift 2
        x += YOSHIDA_C[1] * dt * KPC_PER_GYR_PER_KMS * vx
        y += YOSHIDA_C[1] * dt * KPC_PER_GYR_PER_KMS * vy
        t += YOSHIDA_C[1] * dt
        # Kick 2
        _, ax, ay = pot.eval_potential_and_accel(x, y, t, bar_modes, dark_modes, active_m)
        vx += YOSHIDA_D[1] * dt * ACC_TO_KMS_PER_GYR * ax
        vy += YOSHIDA_D[1] * dt * ACC_TO_KMS_PER_GYR * ay
        # Drift 3
        x += YOSHIDA_C[2] * dt * KPC_PER_GYR_PER_KMS * vx
        y += YOSHIDA_C[2] * dt * KPC_PER_GYR_PER_KMS * vy
        t += YOSHIDA_C[2] * dt
        # Kick 3
        _, ax, ay = pot.eval_potential_and_accel(x, y, t, bar_modes, dark_modes, active_m)
        vx += YOSHIDA_D[2] * dt * ACC_TO_KMS_PER_GYR * ax
        vy += YOSHIDA_D[2] * dt * ACC_TO_KMS_PER_GYR * ay
        # Drift 4
        x += YOSHIDA_C[3] * dt * KPC_PER_GYR_PER_KMS * vx
        y += YOSHIDA_C[3] * dt * KPC_PER_GYR_PER_KMS * vy
        t += YOSHIDA_C[3] * dt

    return x, y, vx, vy


def compute_orbit_invariants(pot, x, y, vx, vy, t):
    """Compute exact (R, Lz, Rg, e_nl, E_rad) at time t in axisymmetric mapping."""
    R = np.hypot(x, y)
    Lz = x * vy - y * vx
    Rg_spl, phi0_cs = pot.build_Rg_mapper(t)
    Rg = np.clip(Rg_spl(np.maximum(Lz, 50.0)), 0.2, 35.0)
    vR = (x * vx + y * vy) / np.maximum(R, 1e-6)
    phi_R = phi0_cs(np.arcsinh(np.maximum(R, 0.11)))
    phi_Rg = phi0_cs(np.arcsinh(Rg))
    E_eff = 0.5 * vR * vR + phi_R + 0.5 * (Lz / np.maximum(R, 0.11)) ** 2
    E_circ = phi_Rg + 0.5 * (Lz / Rg) ** 2
    E_rad = np.maximum(E_eff - E_circ, 0.0)
    _, _, vc_Rg, _, _ = pot.axi_props(Rg, t)
    e_nl = np.sqrt(2.0 * E_rad) / np.maximum(vc_Rg, 10.0)
    return R, Lz, Rg, e_nl, E_rad


def initialize_disk_ensemble(pot, t0, n_orb=6000, seed=20261227, r_min=3.0, r_max=15.0):
    """Initialize matched 50% cold (sigma_R/vc=0.05) + 50% warm (0.15) epicyclic disk ensemble."""
    rng = np.random.default_rng(seed)
    Rg0 = rng.uniform(r_min, r_max, size=n_orb)
    phi0 = rng.uniform(0.0, 2.0 * np.pi, size=n_orb)
    psi_ep = rng.uniform(0.0, 2.0 * np.pi, size=n_orb)
    is_cold = np.zeros(n_orb, dtype=bool)
    is_cold[: n_orb // 2] = True

    _, _, vc0, om0, kap0 = pot.axi_props(Rg0, t0)
    # Rayleigh distribution for epicyclic amplitude so <v_R^2>^{1/2} = sigma_R
    sig_frac = np.where(is_cold, 0.05, 0.15)
    # In epicyclic approx, v_R = A_R * kappa * sin(psi), so A_R/Rg = (v_R_amp)/(Rg * kappa)
    # Set Rayleigh scale so RMS(e_nl) ~ sig_frac * sqrt(2)
    amp_vR = rng.rayleigh(scale=sig_frac * vc0)
    amp_R = np.minimum(amp_vR / np.maximum(kap0, 1.0), 0.28 * Rg0)
    R0 = Rg0 - amp_R * np.cos(psi_ep)
    vR0 = amp_R * kap0 * np.sin(psi_ep)
    Lz0 = Rg0 * vc0  # exact initial guiding radius = Rg0!
    vphi0 = Lz0 / R0

    x0 = R0 * np.cos(phi0)
    y0 = R0 * np.sin(phi0)
    vx0 = vR0 * np.cos(phi0) - vphi0 * np.sin(phi0)
    vy0 = vR0 * np.sin(phi0) + vphi0 * np.cos(phi0)
    return x0, y0, vx0, vy0, Rg0, is_cold


# =============================================================================
# 2. MODULE 0: UNIT TESTS & ANALYTICAL BENCHMARKS
# =============================================================================
def run_module0_benchmarks(npz_data):
    print("\n=== MODULE 0: UNIT TESTS & ANALYTICAL BENCHMARKS ===")
    out = {}

    # Test 0.1: Analytic force gradient vs central finite difference across all 4 galaxies
    max_rel_grad_err = 0.0
    rng = np.random.default_rng(42)
    tx = rng.uniform(-14.0, 14.0, 200)
    ty = rng.uniform(-14.0, 14.0, 200)
    mask = np.hypot(tx, ty) > 1.0
    tx, ty = tx[mask], ty[mask]
    eps = 1e-5
    for gal in GALAXIES:
        pot = Fire2MidplanePotential(npz_data, gal)
        t_mid = float(0.5 * (pot.times[0] + pot.times[-1]))
        _, ax, ay = pot.eval_potential_and_accel(tx, ty, t_mid, (0, 1, 2, 3, 4), (0, 1, 2, 3, 4))
        pxp, _, _ = pot.eval_potential_and_accel(tx + eps, ty, t_mid, (0, 1, 2, 3, 4), (0, 1, 2, 3, 4))
        pxm, _, _ = pot.eval_potential_and_accel(tx - eps, ty, t_mid, (0, 1, 2, 3, 4), (0, 1, 2, 3, 4))
        pyp, _, _ = pot.eval_potential_and_accel(tx, ty + eps, t_mid, (0, 1, 2, 3, 4), (0, 1, 2, 3, 4))
        pym, _, _ = pot.eval_potential_and_accel(tx, ty - eps, t_mid, (0, 1, 2, 3, 4), (0, 1, 2, 3, 4))
        ax_fd = -(pxp - pxm) / (2.0 * eps)
        ay_fd = -(pyp - pym) / (2.0 * eps)
        rel = float(np.max(np.hypot(ax - ax_fd, ay - ay_fd) / np.maximum(np.hypot(ax, ay), 1.0)))
        max_rel_grad_err = max(max_rel_grad_err, rel)
    assert max_rel_grad_err < 1e-7, f"Gradient test failed: {max_rel_grad_err}"
    out["grad_max_rel_err"] = max_rel_grad_err
    print(f"  [PASS] Test 0.1 Gradient consistency across 4 galaxies: max_rel_err = {max_rel_grad_err:.2e}")

    # Test 0.2: Static axisymmetric conservation (frozen snap 600 of m12m, 2.1 Gyr)
    pot_m12m = Fire2MidplanePotential(npz_data, "m12m")
    # Build static snap-600 potential by copying snap 600 to both endpoints
    t_static0, t_static1 = pot_m12m.times[-1], pot_m12m.times[-1] + 2.105
    # Integrate using a frozen wrapper
    x0, y0, vx0, vy0, Rg0, _ = initialize_disk_ensemble(pot_m12m, pot_m12m.times[-1], n_orb=500, seed=101)
    phi_i, _, _ = pot_m12m.eval_potential_and_accel(x0, y0, pot_m12m.times[-1], (0,), (0,), (0,))
    E0 = 0.5 * (vx0 ** 2 + vy0 ** 2) + phi_i
    Lz0 = x0 * vy0 - y0 * vx0
    # Because get_harm_knots clamps t >= times[-1] to snap 600, integrating t in [times[-1], times[-1]+2.105] is EXACTLY static snap 600!
    xf, yf, vxf, vyf = integrate_2d_yoshida(pot_m12m, x0, y0, vx0, vy0, t_static0, t_static1, 0.001, (0,), (0,))
    phi_f, _, _ = pot_m12m.eval_potential_and_accel(xf, yf, pot_m12m.times[-1], (0,), (0,), (0,))
    Ef = 0.5 * (vxf ** 2 + vyf ** 2) + phi_f
    Lzf = xf * vyf - yf * vxf
    max_dE = float(np.max(np.abs((Ef - E0) / E0)))
    max_dLz = float(np.max(np.abs((Lzf - Lz0) / Lz0)))
    assert max_dE < 5e-6 and max_dLz < 1e-12, f"Static conservation failed: dE={max_dE}, dLz={max_dLz}"
    out["static_axi_max_dE_rel"] = max_dE
    out["static_axi_max_dLz_rel"] = max_dLz
    print(f"  [PASS] Test 0.2 Static axisymmetric (2.1 Gyr, dt=1 Myr): max|dE/E|={max_dE:.2e}, max|dLz/Lz|={max_dLz:.2e}")

    # Test 0.3: Analytical steady rotating m=2 bar Jacobi benchmark (Sellwood & Binney 2002)
    # Bar: Phi_bar_test(R, phi, t) = -A_bar * (R/Rb)^2 / (1 + (R/Rb)^2)^2.5 * cos(2*(phi - Omega_b * t))
    Omega_b_kms = 40.0  # km/s/kpc -> R_CR ~ 7.2 kpc in m12m
    Omega_b_rad = Omega_b_kms * KPC_PER_GYR_PER_KMS  # rad/Gyr
    Rb = 4.0  # kpc
    A_bar = 18000.0  # (km/s)^2 -> Q_2 ~ 0.04 near CR
    H600_0 = pot_m12m.get_harm_knots(pot_m12m.times[-1], (0,), (0,))[:, 0]
    cs0 = CubicSpline(pot_m12m.u_grid, H600_0, bc_type="not-a-knot")
    # Locate exact R_CR and R_OLR
    R_scan = np.linspace(2.5, 15.0, 1000)
    _, _, vc_sc, om_sc, kap_sc = pot_m12m.axi_props(R_scan, pot_m12m.times[-1])
    R_CR = float(R_scan[int(np.argmin(np.abs(om_sc - Omega_b_kms)))])
    R_OLR = float(R_scan[int(np.argmin(np.abs((om_sc + 0.5 * kap_sc) - Omega_b_kms)))])
    #Wait: OLR is where Omega_c - kappa/2 = Omega_b? No: m*(Omega_b - Omega_c) = kappa => Omega_c + kappa/2 = Omega_b is OLR! Wait: outside CR, Omega_c < Omega_b, so Omega_b - Omega_c = kappa/2 => Omega_c + kappa/2 = Omega_b!
    def bar_phi_acc(x, y, t):
        R = np.hypot(x, y)
        R_s = np.maximum(R, 0.11)
        u = np.arcsinh(R_s)
        phi0 = cs0(u)
        dphi0_dR = cs0(u, 1) / np.sqrt(1.0 + R_s * R_s)
        q = R_s / Rb
        q2 = q * q
        g = -A_bar * q2 / ((1.0 + q2) ** 2.5)
        dg_dR = -A_bar * (2.0 * q * (1.0 - 1.5 * q2) / ((1.0 + q2) ** 3.5)) / Rb
        ph = np.arctan2(y, x)
        ang = 2.0 * (ph - Omega_b_rad * t)
        c2 = np.cos(ang)
        s2 = np.sin(ang)
        phi_tot = phi0 + g * c2
        f_R = -(dphi0_dR + dg_dR * c2)
        f_phi = -(-2.0 * g * s2) / R_s
        c1, s1 = x / R_s, y / R_s
        return phi_tot, f_R * c1 - f_phi * s1, f_R * s1 + f_phi * c1

    rng_b = np.random.default_rng(202)
    N_b = 1200
    Rg_b = rng_b.uniform(3.5, 14.0, N_b)
    ph_b = rng_b.uniform(0.0, 2.0 * np.pi, N_b)
    _, _, vc_b, _, _ = pot_m12m.axi_props(Rg_b, pot_m12m.times[-1])
    xb = Rg_b * np.cos(ph_b)
    yb = Rg_b * np.sin(ph_b)
    vxb = -vc_b * np.sin(ph_b)
    vyb = vc_b * np.cos(ph_b)
    p0_b, _, _ = bar_phi_acc(xb, yb, 0.0)
    Lz_b0 = xb * vyb - yb * vxb
    EJ0 = 0.5 * (vxb ** 2 + vyb ** 2) + p0_b - Omega_b_kms * Lz_b0

    t_b = 0.0
    dt_b = 0.001  # 1 Myr
    n_b = 1500    # 1.5 Gyr
    for _ in range(n_b):
        xb += YOSHIDA_C[0] * dt_b * KPC_PER_GYR_PER_KMS * vxb
        yb += YOSHIDA_C[0] * dt_b * KPC_PER_GYR_PER_KMS * vyb
        t_b += YOSHIDA_C[0] * dt_b
        _, ax, ay = bar_phi_acc(xb, yb, t_b)
        vxb += YOSHIDA_D[0] * dt_b * ACC_TO_KMS_PER_GYR * ax
        vyb += YOSHIDA_D[0] * dt_b * ACC_TO_KMS_PER_GYR * ay
        xb += YOSHIDA_C[1] * dt_b * KPC_PER_GYR_PER_KMS * vxb
        yb += YOSHIDA_C[1] * dt_b * KPC_PER_GYR_PER_KMS * vyb
        t_b += YOSHIDA_C[1] * dt_b
        _, ax, ay = bar_phi_acc(xb, yb, t_b)
        vxb += YOSHIDA_D[1] * dt_b * ACC_TO_KMS_PER_GYR * ax
        vyb += YOSHIDA_D[1] * dt_b * ACC_TO_KMS_PER_GYR * ay
        xb += YOSHIDA_C[2] * dt_b * KPC_PER_GYR_PER_KMS * vxb
        yb += YOSHIDA_C[2] * dt_b * KPC_PER_GYR_PER_KMS * vyb
        t_b += YOSHIDA_C[2] * dt_b
        _, ax, ay = bar_phi_acc(xb, yb, t_b)
        vxb += YOSHIDA_D[2] * dt_b * ACC_TO_KMS_PER_GYR * ax
        vyb += YOSHIDA_D[2] * dt_b * ACC_TO_KMS_PER_GYR * ay
        xb += YOSHIDA_C[3] * dt_b * KPC_PER_GYR_PER_KMS * vxb
        yb += YOSHIDA_C[3] * dt_b * KPC_PER_GYR_PER_KMS * vyb
        t_b += YOSHIDA_C[3] * dt_b

    pf_b, _, _ = bar_phi_acc(xb, yb, t_b)
    Lz_bf = xb * vyb - yb * vxb
    EJf = 0.5 * (vxb ** 2 + vyb ** 2) + pf_b - Omega_b_kms * Lz_bf
    max_dEJ = float(np.max(np.abs((EJf - EJ0) / EJ0)))
    assert max_dEJ < 1e-5, f"Jacobi integral conservation failed: {max_dEJ}"
    _, _, Rg_bf, e_bf, _ = compute_orbit_invariants(pot_m12m, xb, yb, vxb, vyb, pot_m12m.times[-1])
    dRg_b = Rg_bf - Rg_b
    m_cr = np.abs(Rg_b - R_CR) < 0.8
    m_olr = np.abs(Rg_b - R_OLR) < 0.8
    m_off = (Rg_b > R_CR + 1.5) & (Rg_b < R_OLR - 1.5)
    sig_cr = float(np.std(dRg_b[m_cr]))
    e_cr = float(np.mean(e_bf[m_cr]))
    sig_olr = float(np.std(dRg_b[m_olr]))
    e_olr = float(np.mean(e_bf[m_olr]))
    sig_off = float(np.std(dRg_b[m_off]))
    e_off = float(np.mean(e_bf[m_off]))
    out["rotating_bar_benchmark"] = {
        "Omega_b_kms_kpc": Omega_b_kms,
        "R_CR_kpc": round(R_CR, 3),
        "R_OLR_kpc": round(R_OLR, 3),
        "max_dEJ_rel": max_dEJ,
        "CR_sigma_dRg_kpc": round(sig_cr, 4),
        "CR_mean_e_final": round(e_cr, 4),
        "OLR_sigma_dRg_kpc": round(sig_olr, 4),
        "OLR_mean_e_final": round(e_olr, 4),
        "offres_sigma_dRg_kpc": round(sig_off, 4),
        "offres_mean_e_final": round(e_off, 4),
        "churn_to_heat_CR_vs_OLR": round((sig_cr / max(e_cr, 1e-6)) / (sig_olr / max(e_olr, 1e-6)), 2),
    }
    print(f"  [PASS] Test 0.3 Steady rotating bar (1.5 Gyr, R_CR={R_CR:.2f}, R_OLR={R_OLR:.2f} kpc): "
          f"max|dE_J/E_J|={max_dEJ:.2e}")
    print(f"         CR: sigma(dRg)={sig_cr:.3f} kpc, <e>={e_cr:.4f} (cold churning) | "
          f"OLR: sigma(dRg)={sig_olr:.3f} kpc, <e>={e_olr:.4f} (resonant heating) | "
          f"Off-res: sigma(dRg)={sig_off:.3f}, <e>={e_off:.4f}")

    # Test 0.4: 2.22 Myr ground-truth temporal interpolation benchmark on snaps 590..600
    interp_bench = {}
    for gal in GALAXIES:
        pot_gt = Fire2MidplanePotential(npz_data, gal, interp_mode="polar", snap_stride=1)
        # snaps 590..600 are indices 90..100 (22.19 Myr span sampled at 2.22 Myr!)
        t90, t100 = pot_gt.times[90], pot_gt.times[100]
        # Construct 2-snapshot coarse potential (only snaps 590 and 600 -> 22.19 Myr step)
        coarse_npz = {
            f"{gal}_times": npz_data[f"{gal}_times"][[90, 100]],
            f"{gal}_R": npz_data[f"{gal}_R"],
            f"{gal}_bar_harm": npz_data[f"{gal}_bar_harm"][[90, 100]],
            f"{gal}_dark_harm": npz_data[f"{gal}_dark_harm"][[90, 100]],
        }
        pot_pol = Fire2MidplanePotential(coarse_npz, gal, interp_mode="polar", snap_stride=1)
        pot_car = Fire2MidplanePotential(coarse_npz, gal, interp_mode="cartesian", snap_stride=1)
        # Measure relative RMS harmonic error across R in [3, 14] kpc and intermediate times 591..599
        iR_disk = (pot_gt.R_nodes >= 2.8) & (pot_gt.R_nodes <= 15.0)
        errs_pol = {m: [] for m in [1, 2, 3, 4]}
        errs_car = {m: [] for m in [1, 2, 3, 4]}
        norms_m = {m: [] for m in [1, 2, 3, 4]}
        for k in range(91, 100):
            tk = pot_gt.times[k]
            H_gt = pot_gt.get_harm_knots(tk, (1, 2, 3, 4), ())
            H_po = pot_pol.get_harm_knots(tk, (1, 2, 3, 4), ())
            H_ca = pot_car.get_harm_knots(tk, (1, 2, 3, 4), ())
            for m in [1, 2, 3, 4]:
                sl = slice(2 * m - 1, 2 * m + 1)
                errs_pol[m].append(np.sum((H_po[iR_disk, sl] - H_gt[iR_disk, sl]) ** 2))
                errs_car[m].append(np.sum((H_ca[iR_disk, sl] - H_gt[iR_disk, sl]) ** 2))
                norms_m[m].append(np.sum(H_gt[iR_disk, sl] ** 2))
        # Also orbit-level delta L_z over the 22.2 Myr window (1000 stars)
        xo, yo, vxo, vyo, Rgo, _ = initialize_disk_ensemble(pot_gt, t90, n_orb=1000, seed=303)
        Lz_init = xo * vyo - yo * vxo
        modes_all = (0, 1, 2, 3, 4)
        xf_gt, yf_gt, vxf_gt, vyf_gt = integrate_2d_yoshida(pot_gt, xo, yo, vxo, vyo, t90, t100, 0.0005, modes_all, modes_all)
        xf_po, yf_po, vxf_po, vyf_po = integrate_2d_yoshida(pot_pol, xo, yo, vxo, vyo, t90, t100, 0.0005, modes_all, modes_all)
        xf_ca, yf_ca, vxf_ca, vyf_ca = integrate_2d_yoshida(pot_car, xo, yo, vxo, vyo, t90, t100, 0.0005, modes_all, modes_all)
        dLz_gt = (xf_gt * vyf_gt - yf_gt * vxf_gt) - Lz_init
        dLz_po = (xf_po * vyf_po - yf_po * vxf_po) - Lz_init
        dLz_ca = (xf_ca * vyf_ca - yf_ca * vxf_ca) - Lz_init
        interp_bench[gal] = {
            f"rel_rms_err_m{m}": {
                "polar": round(float(np.sqrt(sum(errs_pol[m]) / max(sum(norms_m[m]), 1e-12))), 4),
                "cartesian": round(float(np.sqrt(sum(errs_car[m]) / max(sum(norms_m[m]), 1e-12))), 4),
            } for m in [1, 2, 3, 4]
        }
        interp_bench[gal]["orbit_dLz_rms_ratio_to_2Myr_truth"] = {
            "polar": round(float(np.std(dLz_po) / np.std(dLz_gt)), 4),
            "cartesian": round(float(np.std(dLz_ca) / np.std(dLz_gt)), 4),
        }
        interp_bench[gal]["orbit_dLz_corr_with_2Myr_truth"] = {
            "polar": round(float(np.corrcoef(dLz_gt, dLz_po)[0, 1]), 4),
            "cartesian": round(float(np.corrcoef(dLz_gt, dLz_ca)[0, 1]), 4),
        }
        print(f"  [Test 0.4 {gal}] 22.2 Myr vs 2.22 Myr truth: "
              f"m=2 err polar={interp_bench[gal]['rel_rms_err_m2']['polar']:.3f} vs cart={interp_bench[gal]['rel_rms_err_m2']['cartesian']:.3f} | "
              f"m=3 err polar={interp_bench[gal]['rel_rms_err_m3']['polar']:.3f} vs cart={interp_bench[gal]['rel_rms_err_m3']['cartesian']:.3f} | "
              f"orbit dLz std ratio polar={interp_bench[gal]['orbit_dLz_rms_ratio_to_2Myr_truth']['polar']:.3f} "
              f"(r={interp_bench[gal]['orbit_dLz_corr_with_2Myr_truth']['polar']:.3f}) vs "
              f"cart={interp_bench[gal]['orbit_dLz_rms_ratio_to_2Myr_truth']['cartesian']:.3f} "
              f"(r={interp_bench[gal]['orbit_dLz_corr_with_2Myr_truth']['cartesian']:.3f})")
    out["temporal_interp_benchmark_590_600"] = interp_bench
    return out


# =============================================================================
# 3. MODULE 1: COSMOLOGICAL HARMONIC TORQUE SPECTRA & PATTERN KINEMATICS
# =============================================================================
def run_module1_torque_spectra(npz_data):
    print("\n=== MODULE 1: FIRE-2 COSMOLOGICAL TORQUE SPECTRA & PATTERN KINEMATICS ===")
    out = {}
    zones = [("inner_3_6", 3.0, 6.0), ("mid_6_10", 6.0, 10.0), ("outer_10_15", 10.0, 15.0)]
    for gal in GALAXIES:
        pot = Fire2MidplanePotential(npz_data, gal)
        R = pot.R_nodes
        vc2 = pot.vc_grid ** 2  # (101, 20)
        # Dimensionless azimuthal torque Q_m(t, R) = m * |Phi_m(t, R)| / v_c^2(t, R)
        # Use uniform-time weights (snaps 500..590 are ~23 Myr, 591..600 are 2.22 Myr!)
        dt_w = np.zeros(pot.n_snap)
        dt_w[0] = 0.5 * (pot.times[1] - pot.times[0])
        dt_w[-1] = 0.5 * (pot.times[-1] - pot.times[-2])
        dt_w[1:-1] = 0.5 * (pot.times[2:] - pot.times[:-2])
        dt_w /= np.sum(dt_w)

        gal_res = {
            "t_start_Gyr": round(float(pot.times[0]), 4),
            "t_end_Gyr": round(float(pot.times[-1]), 4),
            "dt_total_Gyr": round(float(pot.times[-1] - pot.times[0]), 4),
            "max_disk_tilt_deg": round(float(np.max(npz_data[f"{gal}_tilts_deg"])), 2),
            "vc_8kpc_t0_kms": round(float(np.interp(8.0, R, pot.vc_grid[0])), 1),
            "vc_8kpc_tf_kms": round(float(np.interp(8.0, R, pot.vc_grid[-1])), 1),
            "vc_8kpc_growth_pct": round(100.0 * float((np.interp(8.0, R, pot.vc_grid[-1]) /
                                                       np.interp(8.0, R, pot.vc_grid[0])) - 1.0), 2),
            "zones": {},
            "high_cadence_590_600_pattern_speeds_kms_kpc": {},
        }

        for zname, rlo, rhi in zones:
            # Interpolate Q_m^2 onto fine radial grid inside zone for uniform radial averaging
            r_fine = np.linspace(rlo, rhi, 15)
            zdict = {}
            for comp_name, arr in [("bar", pot.bar_harm), ("dark", pot.dark_harm)]:
                q_tot_sq = np.zeros(pot.n_snap)
                for m in [1, 2, 3, 4]:
                    amp = np.hypot(arr[:, :, 2 * m - 1], arr[:, :, 2 * m])  # (101, 20)
                    Qm = m * amp / vc2
                    Qm_zone = np.array([np.mean(np.interp(r_fine, R, Qm[k]) ** 2) for k in range(pot.n_snap)])
                    rms_q = float(np.sqrt(np.sum(dt_w * Qm_zone)))
                    zdict[f"Q_{comp_name}_m{m}"] = round(rms_q, 5)
                    q_tot_sq += Qm_zone
                zdict[f"Q_{comp_name}_tot"] = round(float(np.sqrt(np.sum(dt_w * q_tot_sq))), 5)
            gal_res["zones"][zname] = zdict

        # Exact unaliased m=2 and m=3 pattern speeds on 2.22 Myr window (snaps 590..600)
        ts_hi = pot.times[90:101]
        for Rt in [3.06, 5.96, 8.25, 11.39]:
            kR = int(np.argmin(np.abs(R - Rt)))
            vc_r = float(np.mean(pot.vc_grid[90:101, kR]))
            om_c = vc_r / float(R[kR])
            pdict = {"R_kpc": round(float(R[kR]), 2), "Omega_c": round(om_c, 2)}
            for m in [1, 2, 3]:
                C = pot.bar_harm[90:101, kR, 2 * m - 1]
                S = pot.bar_harm[90:101, kR, 2 * m]
                # Potential minimum phase: m*phi = atan2(-S, -C)
                ph = np.unwrap(np.arctan2(-S, -C)) / m
                om_m = float(np.polyfit(ts_hi, ph, 1)[0]) / KPC_PER_GYR_PER_KMS
                pdict[f"Omega_m{m}"] = round(om_m, 2)
            gal_res["high_cadence_590_600_pattern_speeds_kms_kpc"][f"R_{R[kR]:.1f}"] = pdict

        # Multi-Gyr (500..590) prior-free amplitude-weighted mean pattern speeds for m=1,2
        # (unaliased for m=1 at all R >= 3 kpc [Nyq=127.8 km/s/kpc] and for m=2 at R >= 6 kpc [Nyq=63.9])
        # plus full 2.105 Gyr pattern-speed power spectra & first-order Born resonant dLz test!
        dts_500_590 = np.diff(pot.times[:91])
        dt_max_500_590 = float(np.max(dts_500_590))
        prior_free = {
            "nyquist_m1_kms_kpc": round((math.pi / dt_max_500_590) / KPC_PER_GYR_PER_KMS, 2),
            "nyquist_m2_kms_kpc": round((math.pi / (2.0 * dt_max_500_590)) / KPC_PER_GYR_PER_KMS, 2),
            "radii": {},
        }
        for Rt in [3.06, 4.28, 5.96, 8.25, 11.39]:
            kR = int(np.argmin(np.abs(R - Rt)))
            om_c_mean = float(np.mean(pot.om_grid[:, kR])) / KPC_PER_GYR_PER_KMS
            rdict = {"R_kpc": round(float(R[kR]), 2), "Omega_c_mean": round(om_c_mean, 2)}
            for m in [1, 2]:
                Z = pot.bar_harm[:91, kR, 2 * m - 1] + 1j * pot.bar_harm[:91, kR, 2 * m]
                step = Z[1:] * np.conj(Z[:-1])
                w_st = np.abs(step)
                om_np = float(np.sum(w_st * (np.angle(step) / (m * dts_500_590))) / max(np.sum(w_st), 1e-30)) / KPC_PER_GYR_PER_KMS
                rdict[f"Omega_m{m}_500_590_noprior"] = round(om_np, 2)
                rdict[f"unaliased_m{m}"] = bool(om_c_mean < (math.pi / (m * dt_max_500_590)) / KPC_PER_GYR_PER_KMS)
            prior_free["radii"][f"R_{R[kR]:.1f}"] = rdict

        # Zero-prior (raw Cartesian-interpolated) near-CR spectral power check at R=8.25 kpc
        # for m=1, 2 (both unaliased at R=8.25 kpc since Nyq = 127.8, 63.9 > Omega_c!)
        pot_car_chk = Fire2MidplanePotential(npz_data, gal, interp_mode="cartesian", snap_stride=1)
        kR8 = int(np.argmin(np.abs(R - 8.25)))
        n_t_chk = 1053
        ts_chk = np.linspace(float(pot.times[0]), float(pot.times[-1]), n_t_chk)
        dt_chk = ts_chk[1] - ts_chk[0]
        freqs_chk = np.fft.fftfreq(n_t_chk, d=dt_chk) * 2.0 * np.pi
        win_chk = np.hanning(n_t_chk)
        H_car8 = np.array([pot_car_chk.get_harm_knots(tk, (1, 2), ())[kR8] for tk in ts_chk])
        oc8 = float(np.mean(pot.om_grid[:, kR8])) / KPC_PER_GYR_PER_KMS
        car_spec_8 = {"R_kpc": round(float(R[kR8]), 2), "Omega_c_mean": round(oc8, 2)}
        for m in [1, 2]:
            zc = H_car8[:, 2 * m - 1] + 1j * H_car8[:, 2 * m]
            sp = np.abs(np.fft.fft(zc * win_chk)) ** 2
            omp = (freqs_chk / m) / KPC_PER_GYR_PER_KMS
            car_spec_8[f"cartesian_power_frac_near_CR_35pct_m{m}"] = round(
                float(np.sum(sp[np.abs(omp - oc8) <= 0.35 * oc8]) / max(float(np.sum(sp)), 1e-30)), 4
            )
        prior_free["cartesian_noprior_R8p25_near_CR_power"] = car_spec_8

        # Unaliased prior-free net full rotation turns at R=8.25 kpc over snaps 500..590 (2.08 Gyr)
        net_turns = {
            "R_kpc": round(float(R[kR8]), 2),
            "dt_500_590_Gyr": round(float(pot.times[90] - pot.times[0]), 4),
            "stellar_circular_orbits": round(float(np.mean(pot.om_grid[:91, kR8]) * (pot.times[90] - pot.times[0]) / (2.0 * math.pi)), 2),
        }
        for m in [1, 2]:
            Zm = pot.bar_harm[:91, kR8, 2 * m - 1] + 1j * pot.bar_harm[:91, kR8, 2 * m]
            dth_m = np.angle(Zm[1:] * np.conj(Zm[:-1]))
            net_turns[f"prior_free_net_turns_m{m}"] = round(float(np.sum(dth_m) / (m * 2.0 * math.pi)), 2)
        prior_free["prior_free_net_turns_500_590_at_8p25"] = net_turns
        # Full 2.105 Gyr spectral power & first-order Born resonant torque test along circular orbits
        n_t = 1053
        ts_spec = np.linspace(float(pot.times[0]), float(pot.times[-1]), n_t)
        dt_spec = ts_spec[1] - ts_spec[0]
        H_t = np.zeros((n_t, pot.n_R, 9), dtype=np.float64)
        for ks, tk in enumerate(ts_spec):
            H_t[ks] = pot.get_harm_knots(tk, (0, 1, 2, 3, 4), (0,))
        om_c_t = np.zeros((n_t, pot.n_R), dtype=np.float64)
        for iR in range(pot.n_R):
            om_c_t[:, iR] = np.interp(ts_spec, pot.times, pot.om_grid[:, iR])
        phi_c = np.cumsum(om_c_t, axis=0) * dt_spec
        om_c_avg_kms = np.mean(pot.om_grid, axis=0) / KPC_PER_GYR_PER_KMS
        freqs = np.fft.fftfreq(n_t, d=dt_spec) * 2.0 * np.pi
        win = np.hanning(n_t)

        born_spec = {}
        for zname, rlo, rhi in zones:
            iRs = np.where((R >= rlo) & (R <= rhi))[0]
            zspec = {}
            born_vars = {}
            for m in [1, 2, 3, 4]:
                Zp = H_t[:, :, 2 * m - 1] + 1j * H_t[:, :, 2 * m]
                tau_list, born_list, pcr_list, om_mean_list = [], [], [], []
                for iR in iRs:
                    z_sig = Zp[:, iR]
                    tau_rms = math.sqrt(0.5) * m * math.sqrt(float(np.mean(np.abs(z_sig) ** 2)))
                    integ = np.trapezoid(np.conj(z_sig) * np.exp(1j * m * phi_c[:, iR]), ts_spec)
                    born_sig = math.sqrt(0.5) * m * abs(integ) * KPC_PER_GYR_PER_KMS
                    spec = np.abs(np.fft.fft(z_sig * win)) ** 2
                    om_p_kms = (freqs / m) / KPC_PER_GYR_PER_KMS
                    oc = float(om_c_avg_kms[iR])
                    tot_p = max(float(np.sum(spec)), 1e-30)
                    p_cr = float(np.sum(spec[np.abs(om_p_kms - oc) <= 0.35 * oc]) / tot_p)
                    mask_p = np.abs(om_p_kms) < 200.0
                    om_m_avg = float(np.sum(spec[mask_p] * om_p_kms[mask_p]) / max(float(np.sum(spec[mask_p])), 1e-30))
                    tau_list.append(tau_rms)
                    born_list.append(born_sig)
                    pcr_list.append(p_cr)
                    om_mean_list.append(om_m_avg)
                born_rms = math.sqrt(float(np.mean(np.array(born_list) ** 2)))
                born_vars[m] = born_rms ** 2
                zspec[f"m{m}"] = {
                    "tau_rms_kms2": round(math.sqrt(float(np.mean(np.array(tau_list) ** 2))), 1),
                    "born_sigma_dLz_kpc_kms": round(born_rms, 1),
                    "power_frac_near_CR_35pct": round(float(np.mean(pcr_list)), 4),
                    "power_weighted_mean_Omega_p_kms_kpc": round(float(np.mean(om_mean_list)), 2),
                    "mean_Omega_c_kms_kpc": round(float(np.mean(om_c_avg_kms[iRs])), 2),
                }
            b_tot = max(sum(born_vars.values()), 1e-12)
            zspec["born_var_shares"] = {
                "m1": round(born_vars[1] / b_tot, 4),
                "m2": round(born_vars[2] / b_tot, 4),
                "m34": round((born_vars[3] + born_vars[4]) / b_tot, 4),
            }
            born_spec[zname] = zspec

        gal_res["multi_gyr_prior_free_pattern_speeds"] = prior_free
        gal_res["multi_gyr_born_spectral_test"] = born_spec

        out[gal] = gal_res
        zm = gal_res["zones"]["mid_6_10"]
        zi = gal_res["zones"]["inner_3_6"]
        zo = gal_res["zones"]["outer_10_15"]
        print(f"  [{gal}] vc(8kpc)={gal_res['vc_8kpc_t0_kms']}->{gal_res['vc_8kpc_tf_kms']} km/s "
              f"({gal_res['vc_8kpc_growth_pct']:+.1f}%) | "
              f"Inner(3-6) Q_bar(m1,m2,m3,m4)=({zi['Q_bar_m1']:.3f},{zi['Q_bar_m2']:.3f},{zi['Q_bar_m3']:.3f},{zi['Q_bar_m4']:.3f}), Q_dk={zi['Q_dark_tot']:.3f} | "
              f"Mid(6-10) Q_bar=({zm['Q_bar_m1']:.3f},{zm['Q_bar_m2']:.3f},{zm['Q_bar_m3']:.3f},{zm['Q_bar_m4']:.3f}), Q_dk={zm['Q_dark_tot']:.3f} | "
              f"Out(10-15) Q_bar=({zo['Q_bar_m1']:.3f},{zo['Q_bar_m2']:.3f},{zo['Q_bar_m3']:.3f},{zo['Q_bar_m4']:.3f}), Q_dk={zo['Q_dark_tot']:.3f}")
    return out


# =============================================================================
# 4. MODULE 2: CAUSAL HARMONIC-ABLATION ORBIT INTEGRATIONS + 3D + CONVERGENCE
# =============================================================================
TOGGLES = {
    "Full":          ((0, 1, 2, 3, 4), (0, 1, 2, 3, 4)),
    "Axi_m0":        ((0,),            (0,)),
    "Only_m2":       ((0, 2),          (0,)),
    "Only_m1":       ((0, 1),          (0,)),
    "Only_m34":      ((0, 3, 4),       (0,)),
    "Only_DM_tidal": ((0,),            (0, 1, 2, 3, 4)),
    "Internal_only": ((0, 1, 2, 3, 4), (0,)),
}


def summarize_orbit_run(pot, x0, y0, vx0, vy0, xf, yf, vxf, vyf, Rg0, is_cold, t0, tf, feh0):
    """Compute radial-zone migration, heating, churning/blurring, inward/outward asymmetry,
    and synthetic solar-neighborhood chemical-tagging metrics."""
    R0, Lz0, Rg_check, e0, _ = compute_orbit_invariants(pot, x0, y0, vx0, vy0, t0)
    Rf, Lzf, Rgf, ef, _ = compute_orbit_invariants(pot, xf, yf, vxf, vyf, tf)
    dRg = Rgf - Rg0
    dLz = Lzf - Lz0
    de = ef - e0

    zones = [("all_3_15", 3.0, 15.0), ("inner_3_6", 3.0, 6.0),
             ("mid_6_10", 6.0, 10.0), ("outer_10_15", 10.0, 15.0)]
    z_out = {}
    for zname, rlo, rhi in zones:
        m = (Rg0 >= rlo) & (Rg0 < rhi)
        mc = m & is_cold
        mw = m & (~is_cold)
        sig_dRg = float(np.std(dRg[m]))
        sig_dRg_c = float(np.std(dRg[mc]))
        sig_dRg_w = float(np.std(dRg[mw]))
        sig_dLz = float(np.std(dLz[m]))
        med_dRg = float(np.median(dRg[m]))
        mean_de = float(np.mean(de[m]))
        mean_de_c = float(np.mean(de[mc]))
        mean_ef_c = float(np.mean(ef[mc]))
        # Churning vs heating ratio on initially cold stars
        sig_frac_c = float(np.std(dRg[mc] / Rg0[mc]))
        heat_to_churn_c = float(mean_de_c / max(sig_frac_c, 1e-6))
        # Large migrators (|dRg| > 1.5 kpc) and cold-migrator fraction (ef < 0.12)
        big = m & (np.abs(dRg) > 1.5)
        n_big = int(np.sum(big))
        frac_big = float(n_big / max(int(np.sum(m)), 1))
        cold_mig_frac = float(np.sum(big & (ef < 0.12)) / max(n_big, 1)) if n_big >= 10 else float("nan")
        # Inward vs outward migrator final eccentricity asymmetry (Steel+2026 diagnostic!)
        inw = m & (dRg < -1.5)
        outw = m & (dRg > 1.5)
        n_inw, n_outw = int(np.sum(inw)), int(np.sum(outw))
        e_inw = float(np.mean(ef[inw])) if n_inw >= 15 else float("nan")
        e_outw = float(np.mean(ef[outw])) if n_outw >= 15 else float("nan")
        z_out[zname] = {
            "n": int(np.sum(m)),
            "sigma_dRg_kpc": round(sig_dRg, 4),
            "sigma_dRg_cold_kpc": round(sig_dRg_c, 4),
            "sigma_dRg_warm_kpc": round(sig_dRg_w, 4),
            "cold_to_warm_mig_ratio": round(sig_dRg_c / max(sig_dRg_w, 1e-6), 3),
            "sigma_dLz_kpc_kms": round(sig_dLz, 1),
            "median_dRg_kpc": round(med_dRg, 4),
            "mean_de": round(mean_de, 4),
            "mean_de_cold": round(mean_de_c, 4),
            "mean_ef_cold": round(mean_ef_c, 4),
            "heat_to_churn_cold": round(heat_to_churn_c, 4),
            "frac_abs_dRg_gt_1p5": round(frac_big, 4),
            "cold_migrator_frac": None if math.isnan(cold_mig_frac) else round(cold_mig_frac, 4),
            "n_inw_gt1p5": n_inw,
            "n_outw_gt1p5": n_outw,
            "e_final_inward_mig": None if math.isnan(e_inw) else round(e_inw, 4),
            "e_final_outward_mig": None if math.isnan(e_outw) else round(e_outw, 4),
            "e_asym_inw_minus_outw": None if (math.isnan(e_inw) or math.isnan(e_outw)) else round(e_inw - e_outw, 4),
        }

    # Synthetic chemical tagging diagnostics at final Solar-like ring R_final in [7, 9] kpc
    msol = (Rf >= 7.0) & (Rf <= 9.0)
    feh_sol = feh0[msol]
    ef_sol = ef[msol]
    Rg0_sol = Rg0[msol]
    smr_cold = (feh_sol > 0.0) & (ef_sol < 0.10)  # SMR relative to solar [Fe/H](8 kpc) = -0.26 -> > 0.0 is +0.26 dex above local mean!
    # Local birth metallicity at R=8 is +0.30 - 0.07*8 = -0.26; define SMR as > local + 0.20 dex (i.e. > -0.06)
    smr_thresh = (0.30 - 0.07 * 8.0) + 0.20
    chem = {
        "n_solar_ring": int(np.sum(msol)),
        "feh_mean": round(float(np.mean(feh_sol)), 4),
        "feh_std": round(float(np.std(feh_sol)), 4),
        "feh_skew": round(float(skew(feh_sol)), 4),
        "feh_excess_kurt": round(float(kurtosis(feh_sol)), 4),
        "frac_smr_all": round(float(np.mean(feh_sol > smr_thresh)), 4),
        "frac_smr_cold_e_lt_0p10": round(float(np.mean((feh_sol > smr_thresh) & (ef_sol < 0.10))), 4),
        "corr_feh_ef": round(float(np.corrcoef(feh_sol, ef_sol)[0, 1]), 4),
        "sigma_birth_Rg_in_solar_ring": round(float(np.std(Rg0_sol)), 4),
    }
    return {"zones": z_out, "chem_solar_7_9": chem}


def run_module2_causal_ablation(npz_data):
    print("\n=== MODULE 2: CAUSAL HARMONIC-ABLATION ORBIT INTEGRATIONS (4 GALAXIES x 7 TOGGLES) ===")
    t_mod2 = time.time()
    out = {"galaxies": {}, "convergence": {}, "crosscheck_3d": {}}

    for gal in GALAXIES:
        tg = time.time()
        pot = Fire2MidplanePotential(npz_data, gal, interp_mode="polar", snap_stride=1)
        t0, tf = float(pot.times[0]), float(pot.times[-1])
        x0, y0, vx0, vy0, Rg0, is_cold = initialize_disk_ensemble(pot, t0, n_orb=6000, seed=20261227)
        rng_ch = np.random.default_rng(777)
        feh0 = 0.30 - 0.070 * Rg0 + rng_ch.normal(0.0, 0.05, size=len(Rg0))

        toggles_res = {}
        for tname, (b_m, d_m) in TOGGLES.items():
            xf, yf, vxf, vyf = integrate_2d_yoshida(pot, x0, y0, vx0, vy0, t0, tf, 0.001, b_m, d_m)
            toggles_res[tname] = summarize_orbit_run(pot, x0, y0, vx0, vy0, xf, yf, vxf, vyf, Rg0, is_cold, t0, tf, feh0)

        # Compute variance attribution & nonlinear mode-coupling overlap factor eta_overlap per zone
        attrib = {}
        for zname in ["all_3_15", "inner_3_6", "mid_6_10", "outer_10_15"]:
            s2_full = toggles_res["Full"]["zones"][zname]["sigma_dRg_kpc"] ** 2
            s2_axi = toggles_res["Axi_m0"]["zones"][zname]["sigma_dRg_kpc"] ** 2
            # Subtract tiny Axi_m0 adiabatic baseline variance (which is from slight vc(R,t) radial shape change; note dLz==0!)
            s2_m1 = max(toggles_res["Only_m1"]["zones"][zname]["sigma_dRg_kpc"] ** 2 - s2_axi, 0.0)
            s2_m2 = max(toggles_res["Only_m2"]["zones"][zname]["sigma_dRg_kpc"] ** 2 - s2_axi, 0.0)
            s2_m34 = max(toggles_res["Only_m34"]["zones"][zname]["sigma_dRg_kpc"] ** 2 - s2_axi, 0.0)
            s2_dm = max(toggles_res["Only_DM_tidal"]["zones"][zname]["sigma_dRg_kpc"] ** 2 - s2_axi, 0.0)
            s2_int = max(toggles_res["Internal_only"]["zones"][zname]["sigma_dRg_kpc"] ** 2 - s2_axi, 0.0)
            s2_full_net = max(s2_full - s2_axi, 1e-12)
            s2_sum = max(s2_m1 + s2_m2 + s2_m34 + s2_dm, 1e-12)
            # Also compute exact Lz-based attribution (where Axi_m0 has EXACT zero dLz!)
            l2_full = toggles_res["Full"]["zones"][zname]["sigma_dLz_kpc_kms"] ** 2
            l2_m1 = toggles_res["Only_m1"]["zones"][zname]["sigma_dLz_kpc_kms"] ** 2
            l2_m2 = toggles_res["Only_m2"]["zones"][zname]["sigma_dLz_kpc_kms"] ** 2
            l2_m34 = toggles_res["Only_m34"]["zones"][zname]["sigma_dLz_kpc_kms"] ** 2
            l2_dm = toggles_res["Only_DM_tidal"]["zones"][zname]["sigma_dLz_kpc_kms"] ** 2
            l2_int = toggles_res["Internal_only"]["zones"][zname]["sigma_dLz_kpc_kms"] ** 2
            l2_sum = max(l2_m1 + l2_m2 + l2_m34 + l2_dm, 1e-12)
            attrib[zname] = {
                "share_Rg_m1": round(s2_m1 / s2_sum, 4),
                "share_Rg_m2": round(s2_m2 / s2_sum, 4),
                "share_Rg_m34": round(s2_m34 / s2_sum, 4),
                "share_Rg_DM_tidal": round(s2_dm / s2_sum, 4),
                "eta_overlap_Rg": round(s2_full_net / s2_sum, 4),
                "internal_to_full_var_Rg": round(s2_int / s2_full_net, 4),
                "share_Lz_m1": round(l2_m1 / l2_sum, 4),
                "share_Lz_m2": round(l2_m2 / l2_sum, 4),
                "share_Lz_m34": round(l2_m34 / l2_sum, 4),
                "share_Lz_DM_tidal": round(l2_dm / l2_sum, 4),
                "eta_overlap_Lz": round(l2_full / l2_sum, 4),
                "internal_to_full_var_Lz": round(l2_int / max(l2_full, 1e-12), 4),
            }

        out["galaxies"][gal] = {"toggles": toggles_res, "attribution": attrib}
        za = attrib["mid_6_10"]
        zf = toggles_res["Full"]["zones"]["mid_6_10"]
        zi = attrib["inner_3_6"]
        zo = attrib["outer_10_15"]
        print(f"  [{gal}] ({time.time()-tg:.1f}s) Mid(6-10) Full sig(dRg)={zf['sigma_dRg_kpc']:.3f} kpc "
              f"(cold={zf['sigma_dRg_cold_kpc']:.3f}, warm={zf['sigma_dRg_warm_kpc']:.3f}, "
              f"inw-outw e={zf['e_asym_inw_minus_outw']}) | "
              f"Lz shares(m1,m2,m34,DM)=({za['share_Lz_m1']:.2f},{za['share_Lz_m2']:.2f},{za['share_Lz_m34']:.2f},{za['share_Lz_DM_tidal']:.2f}) "
              f"eta_ov={za['eta_overlap_Lz']:.2f} | "
              f"Inner m2={zi['share_Lz_m2']:.2f}, Outer(m1,m2,DM)=({zo['share_Lz_m1']:.2f},{zo['share_Lz_m2']:.2f},{zo['share_Lz_DM_tidal']:.2f})")

    # --- Convergence & Sensitivity Suite (on m12m and m12i, running 1 step beyond baseline!) ---
    print("  Running convergence & sensitivity suite (dt, N_orb, cadence, interp mode)...")
    for gal in ["m12m", "m12i"]:
        pot_base = Fire2MidplanePotential(npz_data, gal, interp_mode="polar", snap_stride=1)
        t0, tf = float(pot_base.times[0]), float(pot_base.times[-1])
        conv = {}
        # 1. Timestep convergence: dt = 2.0, 1.0 (baseline), 0.5 Myr on Full (2000 stars)
        x0, y0, vx0, vy0, Rg0, is_cold = initialize_disk_ensemble(pot_base, t0, n_orb=2000, seed=505)
        dt_res = {}
        for dt_myr in [2.0, 1.0, 0.5]:
            xf, yf, vxf, vyf = integrate_2d_yoshida(pot_base, x0, y0, vx0, vy0, t0, tf, dt_myr * 1e-3,
                                                    (0, 1, 2, 3, 4), (0, 1, 2, 3, 4))
            _, Lzf, Rgf, ef, _ = compute_orbit_invariants(pot_base, xf, yf, vxf, vyf, tf)
            m_mid = (Rg0 >= 6.0) & (Rg0 < 10.0)
            dt_res[f"dt_{dt_myr}Myr"] = {
                "sigma_dRg_all": round(float(np.std(Rgf - Rg0)), 5),
                "sigma_dRg_mid": round(float(np.std((Rgf - Rg0)[m_mid])), 5),
                "mean_ef_mid": round(float(np.mean(ef[m_mid])), 5),
            }
        conv["timestep"] = dt_res

        # 2. Particle-count convergence: N = 2000, 6000 (baseline), 12000 on Full
        n_res = {}
        for n_o in [2000, 6000, 12000]:
            xn, yn, vxn, vyn, Rgn, _ = initialize_disk_ensemble(pot_base, t0, n_orb=n_o, seed=20261227)
            xf, yf, vxf, vyf = integrate_2d_yoshida(pot_base, xn, yn, vxn, vyn, t0, tf, 0.001,
                                                    (0, 1, 2, 3, 4), (0, 1, 2, 3, 4))
            _, _, Rgf, ef, _ = compute_orbit_invariants(pot_base, xf, yf, vxf, vyf, tf)
            m_mid = (Rgn >= 6.0) & (Rgn < 10.0)
            n_res[f"N_{n_o}"] = {
                "sigma_dRg_all": round(float(np.std(Rgf - Rgn)), 4),
                "sigma_dRg_mid": round(float(np.std((Rgf - Rgn)[m_mid])), 4),
                "mean_ef_mid": round(float(np.mean(ef[m_mid])), 4),
            }
        conv["particle_count"] = n_res

        # 3. Temporal interpolation & snapshot cadence sensitivity: Polar(stride=1), Polar(stride=2), Cartesian(stride=1)
        cad_res = {}
        for lbl, imode, stride in [("polar_stride1_baseline", "polar", 1),
                                   ("polar_stride2_45Myr", "polar", 2),
                                   ("cartesian_stride1", "cartesian", 1)]:
            pot_c = Fire2MidplanePotential(npz_data, gal, interp_mode=imode, snap_stride=stride)
            s_out = {}
            for tname in ["Full", "Only_m1", "Only_m2", "Only_m34", "Only_DM_tidal"]:
                bm, dm = TOGGLES[tname]
                xf, yf, vxf, vyf = integrate_2d_yoshida(pot_c, x0, y0, vx0, vy0, t0, tf, 0.001, bm, dm)
                _, Lzf, Rgf, _, _ = compute_orbit_invariants(pot_c, xf, yf, vxf, vyf, tf)
                Lz0 = x0 * vy0 - y0 * vx0
                m_mid = (Rg0 >= 6.0) & (Rg0 < 10.0)
                s_out[tname] = {
                    "sigma_dRg_mid": round(float(np.std((Rgf - Rg0)[m_mid])), 4),
                    "sigma_dLz_mid": round(float(np.std((Lzf - Lz0)[m_mid])), 1),
                }
            l2s = {k: s_out[k]["sigma_dLz_mid"] ** 2 for k in ["Only_m1", "Only_m2", "Only_m34", "Only_DM_tidal"]}
            lsum = max(sum(l2s.values()), 1e-12)
            s_out["shares_Lz_mid"] = {k: round(v / lsum, 4) for k, v in l2s.items()}
            cad_res[lbl] = s_out
        conv["cadence_and_interp"] = cad_res
        out["convergence"][gal] = conv
        print(f"    [{gal} conv] dt(2,1,0.5) mid dRg=({dt_res['dt_2.0Myr']['sigma_dRg_mid']:.4f}, "
              f"{dt_res['dt_1.0Myr']['sigma_dRg_mid']:.4f}, {dt_res['dt_0.5Myr']['sigma_dRg_mid']:.4f}) | "
              f"N(2k,6k,12k)=({n_res['N_2000']['sigma_dRg_mid']:.4f}, {n_res['N_6000']['sigma_dRg_mid']:.4f}, {n_res['N_12000']['sigma_dRg_mid']:.4f}) | "
              f"Polar vs Cart Full dRg_mid=({cad_res['polar_stride1_baseline']['Full']['sigma_dRg_mid']:.3f}, "
              f"{cad_res['cartesian_stride1']['Full']['sigma_dRg_mid']:.3f})")

    # --- Independent Full 3D Cross-Check on m12m and m12f (snaps 550..600, dt=0.93 Gyr) ---
    print("  Running independent 3D full-potential cross-check (m12m & m12f, snaps 550..600)...")
    out["crosscheck_3d"] = run_3d_crosscheck(npz_data)

    # --- Direct Causal Counterfactual Test of m=1 Suppression (Pure Frequency Shift) ---
    print("  Running pure frequency-shift counterfactual test of m=1 suppression (4 galaxies, N=2000)...")
    out["m1_frequency_shift_counterfactual"] = run_m1_frequency_shift_counterfactual(npz_data)
    print(f"  Module 2 finished in {time.time() - t_mod2:.1f}s")
    return out


class ShiftedPotentialWrapper:
    """Wrapper applying pure rigid pattern-speed shifts {m: delta_om_kms} to selected
    baryonic harmonics while preserving 100% of their exact space-time amplitudes
    and stochastic phase fluctuations."""

    def __init__(self, base_pot, shifts_kms):
        self.base = base_pot
        self.shifts = {m: om * KPC_PER_GYR_PER_KMS for m, om in shifts_kms.items()}
        self.t0 = float(base_pot.times[0])
        self.u_grid = base_pot.u_grid
        self.M_spl = base_pot.M_spl
        self.n_R = base_pot.n_R

    def eval_potential_and_accel(self, x, y, t, bar_modes, dark_modes, active_m=(0, 1, 2, 3, 4)):
        H = self.base.get_harm_knots(t, bar_modes, dark_modes)
        for m, d_om_rad in self.shifts.items():
            if m in bar_modes and d_om_rad != 0.0:
                ang = m * d_om_rad * (t - self.t0)
                ca, sa = math.cos(ang), math.sin(ang)
                C = H[:, 2 * m - 1].copy()
                S = H[:, 2 * m].copy()
                H[:, 2 * m - 1] = C * ca - S * sa
                H[:, 2 * m] = C * sa + S * ca

        C_spl = np.tensordot(self.M_spl, H, axes=([2], [0]))
        R = np.hypot(x, y)
        R_safe = np.maximum(R, 0.105)
        u = np.arcsinh(R_safe)
        seg = np.clip(np.searchsorted(self.u_grid, u, side="right") - 1, 0, self.n_R - 2)
        du = u - self.u_grid[seg]
        inv_sqrt = 1.0 / np.sqrt(1.0 + R_safe * R_safe)

        active_cols = [0]
        for mm in active_m:
            if mm > 0:
                active_cols.extend([2 * mm - 1, 2 * mm])
        ac = np.array(active_cols, dtype=np.int32)
        C_act = C_spl[:, :, ac]
        c0, c1, c2, c3 = C_act[0, seg], C_act[1, seg], C_act[2, seg], C_act[3, seg]
        du_col = du[:, None]
        val = ((c0 * du_col + c1) * du_col + c2) * du_col + c3
        dval_dR = ((3.0 * c0 * du_col + 2.0 * c1) * du_col + c2) * inv_sqrt[:, None]

        cos1 = x / R_safe
        sin1 = y / R_safe
        phi_tot = val[:, 0].copy()
        dphi_dR = dval_dR[:, 0].copy()
        dphi_dph = np.zeros_like(R)
        pos_m = [mm for mm in active_m if mm > 0]
        if pos_m:
            max_m = max(pos_m)
            col_map = {mm: 1 + 2 * i for i, mm in enumerate(pos_m)}
            cm_prev, sm_prev = 1.0, 0.0
            cm, sm = cos1, sin1
            for mm in range(1, max_m + 1):
                if mm in col_map:
                    kc = col_map[mm]
                    ks = kc + 1
                    vc, vs = val[:, kc], val[:, ks]
                    phi_tot += vc * cm + vs * sm
                    dphi_dR += dval_dR[:, kc] * cm + dval_dR[:, ks] * sm
                    dphi_dph += mm * (-vc * sm + vs * cm)
                if mm < max_m:
                    cm_next = 2.0 * cos1 * cm - cm_prev
                    sm_next = 2.0 * cos1 * sm - sm_prev
                    cm_prev, sm_prev = cm, sm
                    cm, sm = cm_next, sm_next
        f_R = -dphi_dR
        f_phi = -dphi_dph / R_safe
        return phi_tot, f_R * cos1 - f_phi * sin1, f_R * sin1 + f_phi * cos1


def run_m1_frequency_shift_counterfactual(npz_data):
    """Direct causal test of why baryonic m=1 drives minimal migration and hot blurring
    despite large Q_1, while m=2 and m=3+4 drive strong cold churning: preserves 100%
    of real FIRE-2 space-time amplitude |Phi_m(R,t)| and stochastic phase fluctuations
    while applying pure pattern-speed shifts:
      - Only_m1 shifted up by +Omega_c(8 kpc) (from quasi-static ~0 into disk corotation),
      - Only_m2 shifted down by -<Omega_2(8.25 kpc)>_{500..590} (from prograde down to ~0),
      - Only_m34 shifted down by -Omega_c(8 kpc) (from prograde down near ~0).
    Tracks both Delta L_z variance AND the cold heating-to-churning ratio H_cold!
    """
    out_cf = {}
    for gal in GALAXIES:
        pot = Fire2MidplanePotential(npz_data, gal, interp_mode="polar", snap_stride=1)
        t0, tf = float(pot.times[0]), float(pot.times[-1])
        x0, y0, vx0, vy0, Rg0, is_cold = initialize_disk_ensemble(pot, t0, n_orb=2000, seed=20261227)
        _, Lz0, _, e0, _ = compute_orbit_invariants(pot, x0, y0, vx0, vy0, t0)
        _, _, _, om8_arr, _ = pot.axi_props(np.array([8.0]), 0.5 * (t0 + tf))
        om8 = float(om8_arr[0])

        # Prior-free unaliased mean Omega_2 at R=8.25 kpc across snaps 500..590
        i8 = int(np.argmin(np.abs(pot.R_nodes - 8.25)))
        Z2 = pot.bar_harm[:91, i8, 3] + 1j * pot.bar_harm[:91, i8, 4]
        dts = np.diff(pot.times[:91])
        step2 = Z2[1:] * np.conj(Z2[:-1])
        om2_8 = float(np.sum(np.abs(step2) * (np.angle(step2) / (2.0 * dts))) / max(np.sum(np.abs(step2)), 1e-30)) / KPC_PER_GYR_PER_KMS

        p_m1_up = ShiftedPotentialWrapper(pot, {1: +om8})
        p_m2_dn = ShiftedPotentialWrapper(pot, {2: -om2_8})
        p_m34_dn = ShiftedPotentialWrapper(pot, {3: -om8, 4: -om8})

        runs = {}
        m_in = (Rg0 >= 3.0) & (Rg0 < 6.0)
        m_mid = (Rg0 >= 6.0) & (Rg0 < 10.0)
        mc_mid = m_mid & is_cold
        for lbl, pw, bm in [
            ("Only_m1_real", pot, (0, 1)),
            ("Only_m1_shifted_plus_Om8", p_m1_up, (0, 1)),
            ("Only_m2_real", pot, (0, 2)),
            ("Only_m2_shifted_minus_Om2", p_m2_dn, (0, 2)),
            ("Only_m34_real", pot, (0, 3, 4)),
            ("Only_m34_shifted_minus_Om8", p_m34_dn, (0, 3, 4)),
        ]:
            xf, yf, vxf, vyf = integrate_2d_yoshida(pw, x0, y0, vx0, vy0, t0, tf, 0.001, bm, (0,))
            _, Lzf, Rgf, ef, _ = compute_orbit_invariants(pot, xf, yf, vxf, vyf, tf)
            dLz = Lzf - Lz0
            dRg = Rgf - Rg0
            de = ef - e0
            h_cold = float(np.mean(de[mc_mid]) / max(np.std(dRg[mc_mid] / Rg0[mc_mid]), 1e-6))
            runs[lbl] = {
                "sigma_dLz_inner_3_6": round(float(np.std(dLz[m_in])), 1),
                "sigma_dLz_mid_6_10": round(float(np.std(dLz[m_mid])), 1),
                "sigma_dRg_mid_6_10": round(float(np.std(dRg[m_mid])), 4),
                "heat_to_churn_cold_mid": round(h_cold, 3),
            }
        m1_in_rat = (runs["Only_m1_shifted_plus_Om8"]["sigma_dLz_inner_3_6"] / max(runs["Only_m1_real"]["sigma_dLz_inner_3_6"], 1e-6)) ** 2
        m1_mid_rat = (runs["Only_m1_shifted_plus_Om8"]["sigma_dLz_mid_6_10"] / max(runs["Only_m1_real"]["sigma_dLz_mid_6_10"], 1e-6)) ** 2
        m2_mid_rat = (runs["Only_m2_shifted_minus_Om2"]["sigma_dLz_mid_6_10"] / max(runs["Only_m2_real"]["sigma_dLz_mid_6_10"], 1e-6)) ** 2
        m34_mid_rat = (runs["Only_m34_shifted_minus_Om8"]["sigma_dLz_mid_6_10"] / max(runs["Only_m34_real"]["sigma_dLz_mid_6_10"], 1e-6)) ** 2
        out_cf[gal] = {
            "n_orb": 2000,
            "shift_m1_plus_Omc8_kms_kpc": round(om8, 2),
            "shift_m2_minus_Om2_8kpc_kms_kpc": round(om2_8, 2),
            "shift_m34_minus_Omc8_kms_kpc": round(om8, 2),
            "runs": runs,
            "var_ratio_m1_shifted_over_real_inner": round(m1_in_rat, 2),
            "var_ratio_m1_shifted_over_real_mid": round(m1_mid_rat, 2),
            "var_ratio_m2_shifted_over_real_mid": round(m2_mid_rat, 4),
            "var_ratio_m34_shifted_over_real_mid": round(m34_mid_rat, 4),
        }
        print(f"    [{gal}] Pure shift: m1_mid {runs['Only_m1_real']['sigma_dLz_mid_6_10']}->{runs['Only_m1_shifted_plus_Om8']['sigma_dLz_mid_6_10']} "
              f"({m1_mid_rat:.1f}x var, H {runs['Only_m1_real']['heat_to_churn_cold_mid']:.2f}->{runs['Only_m1_shifted_plus_Om8']['heat_to_churn_cold_mid']:.2f}) | "
              f"m2_mid {runs['Only_m2_real']['sigma_dLz_mid_6_10']}->{runs['Only_m2_shifted_minus_Om2']['sigma_dLz_mid_6_10']} "
              f"({m2_mid_rat:.3f}x, H {runs['Only_m2_real']['heat_to_churn_cold_mid']:.2f}->{runs['Only_m2_shifted_minus_Om2']['heat_to_churn_cold_mid']:.2f}) | "
              f"m34_mid {runs['Only_m34_real']['sigma_dLz_mid_6_10']}->{runs['Only_m34_shifted_minus_Om8']['sigma_dLz_mid_6_10']} "
              f"({m34_mid_rat:.4f}x, H {runs['Only_m34_real']['heat_to_churn_cold_mid']:.2f}->{runs['Only_m34_shifted_minus_Om8']['heat_to_churn_cold_mid']:.2f})")
    return out_cf


def run_3d_crosscheck(npz_data):
    """Independent 3D orbit integration directly in raw 3D (R, z) CylSpline + 3D Multipole
    potentials on snaps 550..600 (t=12.87->13.80 Gyr, max tilt < 3 deg) for m12m and m12f,
    compared side-by-side against our 2D tilt-free midplane integrator on the exact same window."""
    out_3d = {}
    snaps_all = npz_data["snaps"]
    snaps_3d = npz_data["snaps_3d"]
    i550 = int(np.where(snaps_all == snaps_3d[0])[0][0])

    for gal in ["m12m", "m12f"]:
        times_3d = npz_data[f"{gal}_times"][i550:]
        t0, tf = float(times_3d[0]), float(times_3d[-1])
        R_3d = npz_data[f"{gal}_3d_R"]
        Z_3d = npz_data[f"{gal}_3d_Z"]
        bar_3d = npz_data[f"{gal}_3d_bar"].astype(np.float64)    # (51, 9, 21, 19)
        dk_r = npz_data[f"{gal}_3d_dark_r"]
        dk_lm = npz_data[f"{gal}_3d_dark_lm"]
        dk_phi = npz_data[f"{gal}_3d_dark_phi"].astype(np.float64)
        dk_dphi = npz_data[f"{gal}_3d_dark_dphi"].astype(np.float64)
        ez_3d = npz_data[f"{gal}_ez"][i550:]

        # Precompute 2D bilinear-in-asinh? No: use exact 2D bicubic via RectBivariateSpline at snapshot knots
        # Fast vectorized 3D force: interpolate bar_3d(t) in Cartesian harmonics on snaps 550..600
        # (and compare against 2D Cartesian on the exact same 550..600 window so interp is matched!)
        uR = np.arcsinh(R_3d)
        uZ = np.arcsinh(Z_3d)
        log_dr = np.log(dk_r)
        # Precompute Y_lm norms
        norms = np.array([
            math.sqrt((2 * l + 1) * math.factorial(l - abs(m)) / math.factorial(l + abs(m))) *
            (math.sqrt(2.0) if m != 0 else 1.0)
            for l, m in dk_lm
        ])
        m_order = [0, 1, -1, 2, -2, 3, -3, 4, -4]

        # Build spline cache per snapshot for 3D bar (9 harmonics) and dark (25 multipoles)
        # To keep 3D cross-check super fast (~4s per galaxy for 1000 stars), precompute splines on every 2nd snap (26 snaps, ~37 Myr) or every snap (51 snaps)
        # Actually RectBivariateSpline.ev(qR, qZ, dx=1/dy=1) for 1000 particles takes 0.08ms! Let's build splines for all 51 snaps!
        bar_spls = []
        dk_spls = []
        for k in range(len(times_3d)):
            bs = [RectBivariateSpline(uR, uZ, bar_3d[k, jm], kx=3, ky=3) for jm in range(9)]
            ds = [CubicHermiteSpline(log_dr, dk_phi[k, :, c], dk_r * dk_dphi[k, :, c]) for c in range(len(dk_lm))]
            bar_spls.append(bs)
            dk_spls.append(ds)

        def eval_3d_snap_accel(k, x, y, z, b_modes, d_modes):
            R = np.hypot(x, y)
            R_s = np.maximum(R, 0.12)
            qR = np.arcsinh(R_s)
            qZ = np.arcsinh(np.clip(z, -4.0, 4.0))
            inv_sR = 1.0 / np.sqrt(1.0 + R_s * R_s)
            inv_sZ = 1.0 / np.sqrt(1.0 + np.clip(z, -4.0, 4.0) ** 2)
            phi = np.arctan2(y, x)
            c1, s1 = x / R_s, y / R_s

            dPhi_dR = np.zeros_like(x)
            dPhi_dph = np.zeros_like(x)
            dPhi_dz = np.zeros_like(x)
            bs = bar_spls[k]
            for jm, m in enumerate(m_order):
                am = abs(m)
                if am not in b_modes:
                    continue
                val = bs[jm].ev(qR, qZ)
                dR = bs[jm].ev(qR, qZ, dx=1) * inv_sR
                dz = bs[jm].ev(qR, qZ, dy=1) * inv_sZ
                if m == 0:
                    dPhi_dR += dR
                    dPhi_dz += dz
                elif m > 0:
                    cm, sm = np.cos(m * phi), np.sin(m * phi)
                    dPhi_dR += dR * cm
                    dPhi_dz += dz * cm
                    dPhi_dph += -m * val * sm
                else:
                    cm, sm = np.cos(am * phi), np.sin(am * phi)
                    dPhi_dR += dR * sm
                    dPhi_dz += dz * sm
                    dPhi_dph += am * val * cm
            ax = -dPhi_dR * c1 + (dPhi_dph / R_s) * s1
            ay = -dPhi_dR * s1 - (dPhi_dph / R_s) * c1
            az = -dPhi_dz

            # Dark multipole 3D accel via spherical (r, cos_th, phi) exact derivatives
            r = np.sqrt(R_s * R_s + z * z)
            lr = np.log(r)
            ct = np.clip(z / r, -0.99999, 0.99999)
            st = np.sqrt(np.maximum(1.0 - ct * ct, 1e-10))
            ds = dk_spls[k]
            dP_dr = np.zeros_like(x)
            dP_dct = np.zeros_like(x)
            dP_dph = np.zeros_like(x)
            # Finite-diff in ct is exact to 1e-10 for degree<=4 polynomials!
            dct = 1e-6
            ct_p = np.clip(ct + dct, -0.999999, 0.999999)
            ct_m = np.clip(ct - dct, -0.999999, 0.999999)
            for c_idx, (l, m) in enumerate(dk_lm):
                am = abs(m)
                if am not in d_modes:
                    continue
                rad = ds[c_idx](lr)
                drad = ds[c_idx](lr, 1) / r
                plm = norms[c_idx] * lpmv(am, l, ct)
                dplm = norms[c_idx] * (lpmv(am, l, ct_p) - lpmv(am, l, ct_m)) / (ct_p - ct_m)
                if m == 0:
                    dP_dr += drad * plm
                    dP_dct += rad * dplm
                elif m > 0:
                    cm, sm = np.cos(m * phi), np.sin(m * phi)
                    dP_dr += drad * plm * cm
                    dP_dct += rad * dplm * cm
                    dP_dph += -m * rad * plm * sm
                else:
                    cm, sm = np.cos(am * phi), np.sin(am * phi)
                    dP_dr += drad * plm * sm
                    dP_dct += rad * dplm * sm
                    dP_dph += am * rad * plm * cm
            # Convert spherical gradient (dP_dr, dP_dct, dP_dph) to Cartesian
            # dct/dx = -z*x/r^3, dct/dy = -z*y/r^3, dct/dz = (1 - ct^2)/r
            ax -= dP_dr * (x / r) + dP_dct * (-z * x / (r ** 3)) + dP_dph * (-y / (R_s * R_s))
            ay -= dP_dr * (y / r) + dP_dct * (-z * y / (r ** 3)) + dP_dph * (x / (R_s * R_s))
            az -= dP_dr * (z / r) + dP_dct * ((1.0 - ct * ct) / r)
            return ax, ay, az

        def eval_3d_accel(x, y, z, t, b_modes, d_modes):
            if t <= times_3d[0]:
                return eval_3d_snap_accel(0, x, y, z, b_modes, d_modes)
            if t >= times_3d[-1]:
                return eval_3d_snap_accel(len(times_3d) - 1, x, y, z, b_modes, d_modes)
            k = int(np.searchsorted(times_3d, t, side="right")) - 1
            k = min(max(k, 0), len(times_3d) - 2)
            w = (t - times_3d[k]) / (times_3d[k + 1] - times_3d[k])
            ax0, ay0, az0 = eval_3d_snap_accel(k, x, y, z, b_modes, d_modes)
            ax1, ay1, az1 = eval_3d_snap_accel(k + 1, x, y, z, b_modes, d_modes)
            return (1.0 - w) * ax0 + w * ax1, (1.0 - w) * ay0 + w * ay1, (1.0 - w) * az0 + w * az1

        # Initialize 1,000 stars at t0 (snap 550) in disk plane + thin vertical Gaussian (sigma_z=0.25 kpc, sigma_vz=15 km/s)
        pot_2d_car = Fire2MidplanePotential(npz_data, gal, interp_mode="cartesian", snap_stride=1)
        x0, y0, vx0, vy0, Rg0, is_cold = initialize_disk_ensemble(pot_2d_car, t0, n_orb=1000, seed=909)
        rng3 = np.random.default_rng(909)
        z0_loc = rng3.normal(0.0, 0.25, size=len(x0))
        vz0_loc = rng3.normal(0.0, 15.0, size=len(x0))
        # Rotate (x0, y0, z0_loc) into snap-550 tilted disk plane using ez_3d[0]
        ez0 = ez_3d[0]
        e_zref = np.array([0.0, 0.0, 1.0])
        v = np.cross(e_zref, ez0)
        s = float(np.linalg.norm(v))
        c = float(np.dot(e_zref, ez0))
        if s > 1e-12:
            K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
            Q0 = np.eye(3) + K + (K @ K) * ((1.0 - c) / (s * s))
        else:
            Q0 = np.eye(3)
        pos0 = (Q0 @ np.vstack([x0, y0, z0_loc]))
        vel0 = (Q0 @ np.vstack([vx0, vy0, vz0_loc]))
        # Initial parallel angular momentum L_par0 = (r x v) . ez0
        L_vec0 = np.cross(pos0.T, vel0.T)
        L_par0 = L_vec0 @ ez0

        # Run 3D Leapfrog (dt = 1.5 Myr -> ~620 steps) and matched 2D on exact same snaps 550..600!
        gal_3d = {"t_start_Gyr": round(t0, 4), "t_end_Gyr": round(tf, 4), "dt_Gyr": round(tf - t0, 4),
                  "toggles_3d": {}, "toggles_2d_matched": {}}
        m_mid = (Rg0 >= 6.0) & (Rg0 < 10.0)
        for tname in ["Full", "Only_m1", "Only_m2", "Only_m34", "Only_DM_tidal"]:
            bm, dm = TOGGLES[tname]
            # 3D Velocity Verlet (2nd-order symplectic, 1 eval/step -> fast!)
            x, y, z = pos0[0].copy(), pos0[1].copy(), pos0[2].copy()
            vx, vy, vz = vel0[0].copy(), vel0[1].copy(), vel0[2].copy()
            n_st = 465  # dt ~ 2.0 Myr
            dt = (tf - t0) / n_st
            ax, ay, az = eval_3d_accel(x, y, z, t0, bm, dm)
            t = t0
            for _ in range(n_st):
                vx += 0.5 * dt * ACC_TO_KMS_PER_GYR * ax
                vy += 0.5 * dt * ACC_TO_KMS_PER_GYR * ay
                vz += 0.5 * dt * ACC_TO_KMS_PER_GYR * az
                x += dt * KPC_PER_GYR_PER_KMS * vx
                y += dt * KPC_PER_GYR_PER_KMS * vy
                z += dt * KPC_PER_GYR_PER_KMS * vz
                t += dt
                ax, ay, az = eval_3d_accel(x, y, z, t, bm, dm)
                vx += 0.5 * dt * ACC_TO_KMS_PER_GYR * ax
                vy += 0.5 * dt * ACC_TO_KMS_PER_GYR * ay
                vz += 0.5 * dt * ACC_TO_KMS_PER_GYR * az
            # At snap 600, ez = [0, 0, 1], so L_par_f = x*vy - y*vx and z_disk = z!
            L_par_f = x * vy - y * vx
            dLz_3d = L_par_f - L_par0
            Rg_spl_f, _ = pot_2d_car.build_Rg_mapper(tf)
            Rgf_3d = np.clip(Rg_spl_f(np.maximum(L_par_f, 50.0)), 0.2, 35.0)
            gal_3d["toggles_3d"][tname] = {
                "sigma_dLz_mid": round(float(np.std(dLz_3d[m_mid])), 1),
                "sigma_dRg_mid": round(float(np.std((Rgf_3d - Rg0)[m_mid])), 4),
                "sigma_z_final_mid_kpc": round(float(np.std(z[m_mid])), 4),
                "sigma_vz_final_mid_kms": round(float(np.std(vz[m_mid])), 2),
            }
            # Matched 2D Cartesian on exact same snaps 550..600 and initial (x0, y0, vx0, vy0)
            xf2, yf2, vxf2, vyf2 = integrate_2d_yoshida(pot_2d_car, x0, y0, vx0, vy0, t0, tf, 0.002, bm, dm)
            _, Lzf2, Rgf2, _, _ = compute_orbit_invariants(pot_2d_car, xf2, yf2, vxf2, vyf2, tf)
            Lz0_2 = x0 * vy0 - y0 * vx0
            gal_3d["toggles_2d_matched"][tname] = {
                "sigma_dLz_mid": round(float(np.std((Lzf2 - Lz0_2)[m_mid])), 1),
                "sigma_dRg_mid": round(float(np.std((Rgf2 - Rg0)[m_mid])), 4),
            }
        # Compare Lz shares 3D vs 2D
        for tag, dct in [("shares_3d", gal_3d["toggles_3d"]), ("shares_2d_matched", gal_3d["toggles_2d_matched"])]:
            l2 = {k: dct[k]["sigma_dLz_mid"] ** 2 for k in ["Only_m1", "Only_m2", "Only_m34", "Only_DM_tidal"]}
            ls = max(sum(l2.values()), 1e-12)
            gal_3d[tag] = {k: round(v / ls, 4) for k, v in l2.items()}
        gal_3d["ratio_3d_to_2d_Full_dRg_mid"] = round(
            gal_3d["toggles_3d"]["Full"]["sigma_dRg_mid"] /
            max(gal_3d["toggles_2d_matched"]["Full"]["sigma_dRg_mid"], 1e-6), 3
        )
        out_3d[gal] = gal_3d
        print(f"    [{gal} 3D vs 2D (550..600)] Full dRg_mid: 3D={gal_3d['toggles_3d']['Full']['sigma_dRg_mid']:.3f} vs "
              f"2D={gal_3d['toggles_2d_matched']['Full']['sigma_dRg_mid']:.3f} kpc (ratio={gal_3d['ratio_3d_to_2d_Full_dRg_mid']:.3f}) | "
              f"3D shares={gal_3d['shares_3d']} vs 2D={gal_3d['shares_2d_matched']} | "
              f"sig_z(Full)={gal_3d['toggles_3d']['Full']['sigma_z_final_mid_kpc']:.3f} kpc")
    return out_3d


# =============================================================================
# 5. MODULE 3A: GAS REVERSIBLE STREAMING VS NET RADIAL TRANSPORT DIAGNOSTIC
# =============================================================================
def _build_coherent_phi2_profile(pot, winding=True):
    """Extract time-averaged RMS amplitude A2(R) and (if winding=True) coherent radial
    phase psi2(R) from all 101 FIRE-2 snapshots via time-weighted adjacent-knot complex
    cross-correlations:
        Phi_2(R, phi) = Re[ Phi2(R) * exp(i * 2 * phi) ],   Phi2(R) = -A2(R) * exp(i * psi2(R)),
    where dpsi2/dR > 0 corresponds to a trailing spiral (potential min phi_min decreases with R).
    """
    times = pot.times
    dt_w = np.zeros(pot.n_snap, dtype=np.float64)
    dt_w[0] = 0.5 * (times[1] - times[0])
    dt_w[-1] = 0.5 * (times[-1] - times[-2])
    dt_w[1:-1] = 0.5 * (times[2:] - times[:-2])
    dt_w /= np.sum(dt_w)

    Z2 = pot.bar_harm[:, :, 3] - 1j * pot.bar_harm[:, :, 4]  # (101, 20)
    A2_rms = np.sqrt(np.sum(dt_w[:, None] * (np.abs(Z2) ** 2), axis=0))
    psi_nodes = np.zeros(pot.n_R, dtype=np.float64)
    coh_nodes = np.zeros(pot.n_R - 1, dtype=np.float64)
    if winding:
        for i in range(pot.n_R - 1):
            cc = np.sum(dt_w * Z2[:, i + 1] * np.conj(Z2[:, i]))
            denom = math.sqrt(float(np.sum(dt_w * np.abs(Z2[:, i + 1]) ** 2) *
                                    np.sum(dt_w * np.abs(Z2[:, i]) ** 2)))
            coh_nodes[i] = abs(cc) / max(denom, 1e-30)
            psi_nodes[i + 1] = psi_nodes[i] + float(np.angle(cc))
    cs_A = CubicSpline(pot.u_grid, A2_rms, bc_type="not-a-knot")
    cs_psi = CubicSpline(pot.u_grid, psi_nodes, bc_type="not-a-knot")
    return cs_A, cs_psi, coh_nodes


def _solve_linear_gas_case(pot, Omega_p, winding=True, n_R=1281, dlnSig0_dR=0.0):
    """Solve mass-conserving linearized 2D cylindrical gas response with ZERO rescaling:
        (i*om_D + gamma) dv_R - 2*Omega*dv_phi = -dPhi_2/dR
        (kappa^2/(2*Omega)) dv_R + (i*om_D + gamma) dv_phi = -(i*m/R)*Phi_2
        i*om_D * s = -(1/R)*d(R*dv_R)/dR - dlnSig0_dR * dv_R - (i*m/R)*dv_phi
        (i*om_D + gamma_mix) dZ = -grad_Z * dv_R + Y_SF * s
    Computes exact second-order angular momentum budget:
        tau_g / Sigma_0 = (m/2) Im(Phi_2 * s*)
        div_reyn = (1/R) d(R^2 <dv_R dv_phi>)/dR + dlnSig0_dR * R <dv_R dv_phi>
        vR_tau = tau_g / (R*kappa^2/(2*Omega))
        vR_net = (tau_g - div_reyn) / (R*kappa^2/(2*Omega))   [internal shock balance]
        vR_net_with_drag = (tau_g + tau_drag - div_reyn) / (R*kappa^2/(2*Omega))
    and wrap-free torque-weighted phase offset Delta_phi = phi_max(Sigma) - phi_min(Phi)
    = angle(mean(-Phi_2 * s*)) / m in (-90, +90] deg (positive => gas leads potential min
    => tau_g < 0 inflow inside CR; negative => gas lags potential min => tau_g > 0 outflow).
    """
    m = 2
    grad_Z = -0.05  # dex / kpc
    gamma_mix = (1.0 / 0.15) / KPC_PER_GYR_PER_KMS  # tau_mix = 150 Myr

    # Locate resonances on [1.0, 19.0] kpc so inner ILRs near 2.5-3.0 kpc are detected
    R_res = np.linspace(1.0, 19.0, 1441)
    _, _, _, om_res, kap_res = pot.axi_props(R_res, pot.times[-1])
    R_CR = float(R_res[int(np.argmin(np.abs(om_res - Omega_p)))])
    ilr_curve = om_res - 0.5 * kap_res
    olr_curve = om_res + 0.5 * kap_res
    R_ILR = float(R_res[int(np.argmin(np.abs(ilr_curve - Omega_p)))]) if (np.min(ilr_curve) <= Omega_p <= np.max(ilr_curve)) else None
    R_OLR = float(R_res[int(np.argmin(np.abs(olr_curve - Omega_p)))]) if (np.min(olr_curve) <= Omega_p <= np.max(olr_curve)) else None

    R_eval = np.linspace(3.0, 19.0, n_R)
    u_ev = np.arcsinh(R_eval)
    sR = np.sqrt(1.0 + R_eval * R_eval)
    _, _, vc, om, kap = pot.axi_props(R_eval, pot.times[-1])

    cs_A, cs_psi, coh_nodes = _build_coherent_phi2_profile(pot, winding=winding)
    A = cs_A(u_ev)
    dA_dR = cs_A(u_ev, 1) / sR
    psi = cs_psi(u_ev)
    kR = cs_psi(u_ev, 1) / sR
    Phi2 = -A * np.exp(1j * psi)
    dPhi2_dR = -(dA_dR + 1j * kR * A) * np.exp(1j * psi)

    m411 = (R_eval >= 4.0) & (R_eval <= 11.0)
    mean_pitch_deg = 90.0 if not winding else float(np.degrees(np.arctan2(m, np.mean(R_eval[m411] * kR[m411]))))

    def eval_regime(alpha_shock, Y_SF):
        om_D = m * (om - Omega_p)
        gam = alpha_shock * om
        nu = 1j * om_D + gam
        det = nu * nu + kap * kap
        safe = np.abs(om_D) > 0.5
        if alpha_shock == 0.0:
            safe = safe & (np.abs(kap - np.abs(om_D)) > 1.5)
        det_s = np.where(safe, det, 1.0 + 0j)
        nu_s = np.where(safe, nu, 1.0 + 0j)
        omD_s = np.where(safe, om_D, 1.0)

        rhs1 = -dPhi2_dR
        rhs2 = -(1j * m / R_eval) * Phi2
        dvR = (nu_s * rhs1 + 2.0 * om * rhs2) / det_s
        dvph = (-(kap * kap / (2.0 * om)) * rhs1 + nu_s * rhs2) / det_s

        # Mass-conserving continuity equation (NO gamma in continuity, NO rescaling!)
        d_RdvR_dR = np.gradient(R_eval * dvR, R_eval, edge_order=2)
        s = -(d_RdvR_dR / R_eval + dlnSig0_dR * dvR + (1j * m / R_eval) * dvph) / (1j * omD_s)

        tau_g = 0.5 * m * np.imag(Phi2 * np.conj(s))
        reyn = 0.5 * np.real(dvR * np.conj(dvph))
        div_reyn = np.gradient(R_eval * R_eval * reyn, R_eval, edge_order=2) / R_eval + dlnSig0_dR * R_eval * reyn
        tau_drag = -R_eval * gam * 0.5 * np.real(s * np.conj(dvph))
        dLz_dR = R_eval * (kap ** 2) / (2.0 * om)
        vR_tau = tau_g / dLz_dR
        vR_net = (tau_g - div_reyn) / dLz_dR
        vR_net_drag = (tau_g + tau_drag - div_reyn) / dLz_dR
        f_eul = 0.5 * np.real(s * np.conj(dvR))

        g_m = 0.0 if (alpha_shock == 0.0 and Y_SF == 0.0) else gamma_mix
        dZ = (-grad_Z * dvR + Y_SF * s) / (1j * omD_s + g_m)
        dOH = (4.0 / np.pi) * np.real(dZ * np.conj(s)) / np.maximum(np.abs(s), 1e-12)
        Q_vZ = 0.5 * np.real(dvR * np.conj(dZ))
        W = -Phi2 * np.conj(s)
        return dict(safe=safe, s=s, dvR=dvR, vR_tau=vR_tau, vR_net=vR_net,
                    vR_net_drag=vR_net_drag, f_eul=f_eul, dOH=dOH, Q_vZ=Q_vZ, W=W)

    # First evaluate all regimes so we define ONE fixed strictly-linear radial window per case
    # (excluding 1.5 kpc around ILR, CR, OLR AND restricting to contiguous |s| < 0.5 across all alpha)
    regime_specs = [
        (0.0, 0.0), (0.0, 0.025),
        (0.05, 0.0),
        (0.15, 0.0), (0.15, 0.025),
        (0.30, 0.0),
    ]
    raw_regs = {(a, y): eval_regime(a, y) for a, y in regime_specs}

    r_in_lo = 4.2 if R_ILR is None else max(4.2, R_ILR + 1.5)
    r_in_hi = R_CR - 1.5
    r_out_lo = R_CR + 1.5
    r_out_hi = min(18.0, R_OLR - 1.5) if R_OLR is not None else 18.0
    if R_CR < 9.5:
        r_out_hi = min(r_out_hi, 12.5)

    # Enforce strict linear validity |s(R)| < 0.50 across all alpha WITHOUT rescaling
    lin_all = np.ones_like(R_eval, dtype=bool)
    for (a, y), rd in raw_regs.items():
        sg = rd["safe"].copy()
        sg[1:] &= rd["safe"][:-1]
        sg[:-1] &= rd["safe"][1:]
        lin_all &= sg & (np.abs(rd["s"]) < 0.50)

    def largest_contiguous_mask(base_mask):
        idx = np.where(base_mask)[0]
        if len(idx) == 0:
            return np.zeros_like(base_mask, dtype=bool)
        splits = np.where(np.diff(idx) > 1)[0] + 1
        runs = np.split(idx, splits)
        best = max(runs, key=len)
        m_out = np.zeros_like(base_mask, dtype=bool)
        m_out[best] = True
        return m_out

    in_cr = largest_contiguous_mask(lin_all & (R_eval >= r_in_lo) & (R_eval <= r_in_hi))
    out_cr = largest_contiguous_mask(lin_all & (R_eval >= r_out_lo) & (R_eval <= r_out_hi))
    assert np.any(in_cr) and np.any(out_cr), f"Empty linear window for Omega_p={Omega_p}"

    scans = {}
    for (alpha_shock, Y_SF), rd in raw_regs.items():
        key = f"alpha_{alpha_shock:.2f}_YSF_{Y_SF:.3f}"
        max_s_in = float(np.max(np.abs(rd["s"][in_cr])))
        max_s_out = float(np.max(np.abs(rd["s"][out_cr])))
        assert max_s_in < 0.50 and max_s_out < 0.50, f"Nonlinear |s| in linear window: {max_s_in}, {max_s_out}"
        lag_in = math.degrees(np.angle(np.mean(rd["W"][in_cr]))) / m
        lag_out = math.degrees(np.angle(np.mean(rd["W"][out_cr]))) / m
        scans[key] = {
            "inner_max_abs_s": round(max_s_in, 4),
            "outer_max_abs_s": round(max_s_out, 4),
            "inner_mean_dOH_arm_dex": round(float(np.mean(rd["dOH"][in_cr])), 5),
            "outer_mean_dOH_arm_dex": round(float(np.mean(rd["dOH"][out_cr])), 5),
            "inner_mean_vR_tau_only_kms": round(float(np.mean(rd["vR_tau"][in_cr])), 6),
            "outer_mean_vR_tau_only_kms": round(float(np.mean(rd["vR_tau"][out_cr])), 6),
            "inner_mean_vR_net_kms": round(float(np.mean(rd["vR_net"][in_cr])), 6),
            "outer_mean_vR_net_kms": round(float(np.mean(rd["vR_net"][out_cr])), 6),
            "inner_mean_vR_net_with_drag_kms": round(float(np.mean(rd["vR_net_drag"][in_cr])), 6),
            "outer_mean_vR_net_with_drag_kms": round(float(np.mean(rd["vR_net_drag"][out_cr])), 6),
            "inner_mean_F_eddy_euler_kms": round(float(np.mean(rd["f_eul"][in_cr])), 6),
            "outer_mean_F_eddy_euler_kms": round(float(np.mean(rd["f_eul"][out_cr])), 6),
            "inner_mean_Q_vZ_kms_dex": round(float(np.mean(rd["Q_vZ"][in_cr])), 6),
            "outer_mean_Q_vZ_kms_dex": round(float(np.mean(rd["Q_vZ"][out_cr])), 6),
            "inner_mean_phase_offset_deg": round(lag_in, 2),
            "outer_mean_phase_offset_deg": round(lag_out, 2),
            "inner_mean_vR_amp_kms": round(float(np.mean(np.abs(rd["dvR"][in_cr]))), 2),
        }

    # Exact zero-dissipation non-acceleration & zero-eddy-flux assertions!
    r0 = scans["alpha_0.00_YSF_0.000"]
    dR_step = 16.0 / (n_R - 1)
    tol_vR = 1e-12 if not winding else max(2e-6, 5e-4 * (dR_step / 0.1) ** 2)
    assert abs(r0["inner_mean_vR_net_kms"]) < tol_vR and abs(r0["outer_mean_vR_net_kms"]) < tol_vR
    assert abs(r0["inner_mean_Q_vZ_kms_dex"]) < 1e-12 and abs(r0["outer_mean_Q_vZ_kms_dex"]) < 1e-12
    if not winding:
        assert abs(r0["inner_mean_vR_tau_only_kms"]) < 1e-12 and abs(r0["outer_mean_vR_tau_only_kms"]) < 1e-12
        assert abs(r0["inner_mean_phase_offset_deg"]) < 1e-10 and abs(r0["outer_mean_phase_offset_deg"]) < 1e-10

    return {
        "Omega_p_kms_kpc": Omega_p,
        "winding": winding,
        "mean_pitch_4_11_kpc_deg": round(mean_pitch_deg, 1),
        "R_ILR_kpc": None if R_ILR is None else round(R_ILR, 2),
        "R_CR_kpc": round(R_CR, 2),
        "R_OLR_kpc": None if R_OLR is None else round(R_OLR, 2),
        "inner_window_kpc": [round(float(R_eval[in_cr][0]), 2), round(float(R_eval[in_cr][-1]), 2)],
        "outer_window_kpc": [round(float(R_eval[out_cr][0]), 2), round(float(R_eval[out_cr][-1]), 2)],
        "dlnSig0_dR": round(dlnSig0_dR, 4),
        "regimes": scans,
    }


def run_module3a_gas_quadrature(npz_data):
    """Idealized steady single-pattern-speed, mass-conserving linearized 2D cylindrical
    gas response driven by the time-averaged amplitude and coherent radial winding phase
    of the FIRE-2 m12m and m12i m=2 potentials (with ZERO rescaling, strict |s| < 0.5
    resonance-buffered linear windows, non-winding reference, measured pattern-speed
    sensitivity sweeps, grid-convergence check of the non-acceleration identity, and
    exponential-disk Sigma_0(R) check).
    """
    print("\n=== MODULE 3A: MASS-CONSERVING LINEARIZED 2D GAS RESPONSE (WINDING + NON-WINDING) ===")
    out = {"primary_winding": {}, "reference_nonwinding": {}, "pattern_speed_sensitivity": {},
           "non_acceleration_grid_convergence": {}, "exponential_disk_check": {}}

    # Primary measured pattern speeds:
    # - m12m: 41.4 km/s/kpc (measured 590..600 bar/inner-spiral speed at 5.96 kpc; 42.1 at 4.28 kpc)
    # - m12i: 22.7 km/s/kpc (prior-free unaliased 2.1-Gyr 500..590 mean at 8.25 kpc)
    primary_specs = [("m12m", 41.4), ("m12i", 22.7)]
    sweep_specs = {
        "m12m": [("Om_41.4_bar_590_600", 41.4), ("Om_35.6_mid_590_600", 35.6), ("Om_26.9_mid_2Gyr", 26.9)],
        "m12i": [("Om_22.7_mid_2Gyr", 22.7), ("Om_17.8_mid_590_600", 17.8), ("Om_28.0_inner_2Gyr", 28.0)],
    }

    for gal, Om_p in primary_specs:
        pot = Fire2MidplanePotential(npz_data, gal)
        res_w = _solve_linear_gas_case(pot, Om_p, winding=True, n_R=1281)
        res_nw = _solve_linear_gas_case(pot, Om_p, winding=False, n_R=1281)
        out["primary_winding"][gal] = res_w
        out["reference_nonwinding"][gal] = res_nw
        for tag, rcase in [("WINDING", res_w), ("NON-WINDING", res_nw)]:
            r0 = rcase["regimes"]["alpha_0.00_YSF_0.000"]
            r0sf = rcase["regimes"]["alpha_0.00_YSF_0.025"]
            rd = rcase["regimes"]["alpha_0.15_YSF_0.000"]
            rdsf = rcase["regimes"]["alpha_0.15_YSF_0.025"]
            print(f"  [{gal} {tag}, Om_p={Om_p}, R_CR={rcase['R_CR_kpc']} kpc, pitch={rcase['mean_pitch_4_11_kpc_deg']}d, "
                  f"In={rcase['inner_window_kpc']}, Out={rcase['outer_window_kpc']}]")
            print(f"    a=0,Y=0:    max|s|=({r0['inner_max_abs_s']:.2f},{r0['outer_max_abs_s']:.2f}) dOH=({r0['inner_mean_dOH_arm_dex']:+.4f},{r0['outer_mean_dOH_arm_dex']:+.4f}) "
                  f"vR_tau=({r0['inner_mean_vR_tau_only_kms']:+.4f},{r0['outer_mean_vR_tau_only_kms']:+.4f}) "
                  f"vR_net=({r0['inner_mean_vR_net_kms']:+.6f},{r0['outer_mean_vR_net_kms']:+.6f}) "
                  f"dphi=({r0['inner_mean_phase_offset_deg']:+.2f},{r0['outer_mean_phase_offset_deg']:+.2f})d QvZ=({r0['inner_mean_Q_vZ_kms_dex']:+.5f},{r0['outer_mean_Q_vZ_kms_dex']:+.5f})")
            print(f"    a=0,Y=.025: dOH=({r0sf['inner_mean_dOH_arm_dex']:+.4f},{r0sf['outer_mean_dOH_arm_dex']:+.4f}) "
                  f"vR_net=({r0sf['inner_mean_vR_net_kms']:+.6f},{r0sf['outer_mean_vR_net_kms']:+.6f}) "
                  f"QvZ=({r0sf['inner_mean_Q_vZ_kms_dex']:+.5f},{r0sf['outer_mean_Q_vZ_kms_dex']:+.5f})")
            print(f"    a=.15,Y=0:  max|s|=({rd['inner_max_abs_s']:.2f},{rd['outer_max_abs_s']:.2f}) dOH=({rd['inner_mean_dOH_arm_dex']:+.4f},{rd['outer_mean_dOH_arm_dex']:+.4f}) "
                  f"vR_tau=({rd['inner_mean_vR_tau_only_kms']:+.4f},{rd['outer_mean_vR_tau_only_kms']:+.4f}) "
                  f"vR_net=({rd['inner_mean_vR_net_kms']:+.4f},{rd['outer_mean_vR_net_kms']:+.4f}) "
                  f"dphi=({rd['inner_mean_phase_offset_deg']:+.2f},{rd['outer_mean_phase_offset_deg']:+.2f})d QvZ=({rd['inner_mean_Q_vZ_kms_dex']:+.5f},{rd['outer_mean_Q_vZ_kms_dex']:+.5f})")
            print(f"    a=.15,Y=.025: dOH=({rdsf['inner_mean_dOH_arm_dex']:+.4f},{rdsf['outer_mean_dOH_arm_dex']:+.4f}) "
                  f"vR_net=({rdsf['inner_mean_vR_net_kms']:+.4f},{rdsf['outer_mean_vR_net_kms']:+.4f}) "
                  f"dphi=({rdsf['inner_mean_phase_offset_deg']:+.2f},{rdsf['outer_mean_phase_offset_deg']:+.2f})d")

        # Pattern-speed sensitivity sweep (winding)
        out["pattern_speed_sensitivity"][gal] = {}
        for lbl, om_s in sweep_specs[gal]:
            out["pattern_speed_sensitivity"][gal][lbl] = _solve_linear_gas_case(pot, om_s, winding=True, n_R=1281)

    # Grid-convergence proof of exact non-acceleration identity (m12m winding, Om_p=41.4, a=0)
    pot_m = Fire2MidplanePotential(npz_data, "m12m")
    for nR_c in [161, 321, 641, 1281, 2561]:
        rc = _solve_linear_gas_case(pot_m, 41.4, winding=True, n_R=nR_c)
        # Re-evaluate unrounded vR_net at alpha=0 to preserve exact O(dR^2) scaling below 1e-6
        R_g = np.linspace(3.0, 19.0, nR_c)
        u_g = np.arcsinh(R_g)
        sR_g = np.sqrt(1.0 + R_g * R_g)
        _, _, _, om_g, kap_g = pot_m.axi_props(R_g, pot_m.times[-1])
        cs_Ag, cs_psig, _ = _build_coherent_phi2_profile(pot_m, winding=True)
        Ag, pg = cs_Ag(u_g), cs_psig(u_g)
        Phi2_g = -Ag * np.exp(1j * pg)
        dPhi2_g = -(cs_Ag(u_g, 1) / sR_g + 1j * (cs_psig(u_g, 1) / sR_g) * Ag) * np.exp(1j * pg)
        omD_g = 2.0 * (om_g - 41.4)
        safe_g = (np.abs(omD_g) > 0.5) & (np.abs(kap_g - np.abs(omD_g)) > 1.5)
        det_g = np.where(safe_g, kap_g ** 2 - omD_g ** 2, 1.0 + 0j)
        omD_gs = np.where(safe_g, omD_g, 1.0)
        dvR_g = (1j * omD_gs * (-dPhi2_g) + 2.0 * om_g * (-(2j / R_g) * Phi2_g)) / det_g
        dvph_g = (-(kap_g ** 2 / (2.0 * om_g)) * (-dPhi2_g) + 1j * omD_gs * (-(2j / R_g) * Phi2_g)) / det_g
        s_g = -(np.gradient(R_g * dvR_g, R_g, edge_order=2) / R_g + (2j / R_g) * dvph_g) / (1j * omD_gs)
        tau_g0 = np.imag(Phi2_g * np.conj(s_g))
        reyn0 = 0.5 * np.real(dvR_g * np.conj(dvph_g))
        div_reyn0 = np.gradient(R_g * R_g * reyn0, R_g, edge_order=2) / R_g
        vR_net0 = (tau_g0 - div_reyn0) / (R_g * kap_g ** 2 / (2.0 * om_g))
        in_w = rc["inner_window_kpc"]
        out_w = rc["outer_window_kpc"]
        im_g = (R_g >= in_w[0]) & (R_g <= in_w[1])
        om_g_m = (R_g >= out_w[0]) & (R_g <= out_w[1])
        r0 = rc["regimes"]["alpha_0.00_YSF_0.000"]
        out["non_acceleration_grid_convergence"][f"nR_{nR_c}"] = {
            "dR_kpc": round(16.0 / (nR_c - 1), 5),
            "inner_vR_net_kms": float(f"{float(np.mean(vR_net0[im_g])):.3e}"),
            "outer_vR_net_kms": float(f"{float(np.mean(vR_net0[om_g_m])):.3e}"),
            "inner_vR_tau_only_kms": r0["inner_mean_vR_tau_only_kms"],
            "outer_vR_tau_only_kms": r0["outer_mean_vR_tau_only_kms"],
        }

    # Exponential background disk Sigma_0(R) ~ exp(-R / 3.5 kpc) check on m12m winding
    out["exponential_disk_check"]["m12m_Rd_3p5_kpc"] = _solve_linear_gas_case(
        pot_m, 41.4, winding=True, n_R=1281, dlnSig0_dR=-1.0 / 3.5
    )

    # Independent momentum-conserving isothermal (c_s = 10 km/s) + internal bulk-viscous
    # 1D linear BVP (exact zero external drag torque: Pi_ij = (-c_s^2 Sigma + Sigma nu_bulk div v) delta_ij)
    bvp_out = {}
    for gal, Om_p in primary_specs:
        pot = Fire2MidplanePotential(npz_data, gal)
        in_w = out["primary_winding"][gal]["inner_window_kpc"]
        out_w = out["primary_winding"][gal]["outer_window_kpc"]
        n_R_b = 1021
        R_b = np.linspace(2.5, 19.5, n_R_b)
        dR_b = R_b[1] - R_b[0]
        u_b = np.arcsinh(R_b)
        sR_b = np.sqrt(1.0 + R_b * R_b)
        _, _, _, om_b, kap_b = pot.axi_props(R_b, pot.times[-1])
        cs_Ab, cs_pb, _ = _build_coherent_phi2_profile(pot, winding=True)
        Ab, pb = cs_Ab(u_b), cs_pb(u_b)
        Phi2_b = -Ab * np.exp(1j * pb)
        dPhi2_b = -(cs_Ab(u_b, 1) / sR_b + 1j * (cs_pb(u_b, 1) / sR_b) * Ab) * np.exp(1j * pb)
        omD_b = 2.0 * (om_b - Om_p)
        sponge = 20.0 * np.maximum(0.0, (3.2 - R_b) / 0.7) ** 2 + 20.0 * np.maximum(0.0, (R_b - 18.3) / 1.2) ** 2
        im_b = (R_b >= in_w[0]) & (R_b <= in_w[1])
        om_bm = (R_b >= out_w[0]) & (R_b <= out_w[1])
        c_s = 10.0
        gamma_mix = (1.0 / 0.15) / KPC_PER_GYR_PER_KMS
        bvp_gal = {"c_s_kms": c_s, "Omega_p_kms_kpc": Om_p, "inner_window_kpc": in_w, "outer_window_kpc": out_w, "regimes": {}}
        for beta_v in [0.0, 0.5, 1.5, 3.0]:
            nu_bulk = beta_v * (c_s ** 2) / np.maximum(om_b, 1.0)
            Ce = c_s ** 2 + 1j * omD_b * nu_bulk
            Nb = 3 * n_R_b
            Mb = lil_matrix((Nb, Nb), dtype=np.complex128)
            rb = np.zeros(Nb, dtype=np.complex128)
            for i in range(n_R_b):
                r = R_b[i]
                iR, iP, iS = 3 * i, 3 * i + 1, 3 * i + 2
                nsp = 1j * omD_b[i] + sponge[i]
                if i == 0 or i == n_R_b - 1:
                    Mb[iR, iR] = 1.0
                    Mb[iP, iP] = 1.0
                    Mb[iS, iS] = 1.0
                    continue
                Mb[iR, iR] = nsp
                Mb[iR, iP] = -2.0 * om_b[i]
                Mb[iR, 3 * (i + 1) + 2] = Ce[i + 1] / (2.0 * dR_b)
                Mb[iR, 3 * (i - 1) + 2] = -Ce[i - 1] / (2.0 * dR_b)
                rb[iR] = -dPhi2_b[i]
                Mb[iP, iR] = kap_b[i] ** 2 / (2.0 * om_b[i])
                Mb[iP, iP] = nsp
                Mb[iP, iS] = (2j / r) * Ce[i]
                rb[iP] = -(2j / r) * Phi2_b[i]
                Mb[iS, iS] = nsp
                Mb[iS, 3 * (i + 1)] = R_b[i + 1] / (2.0 * r * dR_b)
                Mb[iS, 3 * (i - 1)] = -R_b[i - 1] / (2.0 * r * dR_b)
                Mb[iS, iP] = 2j / r
            sol_b = spsolve(Mb.tocsc(), rb)
            dvR_b, dvph_b, s_b = sol_b[0::3], sol_b[1::3], sol_b[2::3]
            tau_gb = np.imag(Phi2_b * np.conj(s_b))
            reyn_b = 0.5 * np.real(dvR_b * np.conj(dvph_b))
            div_reyn_b = np.gradient(R_b * R_b * reyn_b, R_b, edge_order=2) / R_b
            dLz_b = R_b * (kap_b ** 2) / (2.0 * om_b)
            vR_tau_b = tau_gb / dLz_b
            vR_net_b = (tau_gb - div_reyn_b) / dLz_b
            Wb = -Phi2_b * np.conj(s_b)
            g_mb = 0.0 if beta_v == 0.0 else gamma_mix
            dZ_b = (0.05 * dvR_b) / (1j * omD_b + g_mb + 1e-12)
            dOH_b = (4.0 / np.pi) * np.real(dZ_b * np.conj(s_b)) / np.maximum(np.abs(s_b), 1e-12)
            QvZ_b = 0.5 * np.real(dvR_b * np.conj(dZ_b))
            bvp_gal["regimes"][f"beta_v_{beta_v:.1f}"] = {
                "inner_max_abs_s": round(float(np.max(np.abs(s_b[im_b]))), 4),
                "outer_max_abs_s": round(float(np.max(np.abs(s_b[om_bm]))), 4),
                "inner_mean_dOH_arm_dex": round(float(np.mean(dOH_b[im_b])), 5),
                "outer_mean_dOH_arm_dex": round(float(np.mean(dOH_b[om_bm])), 5),
                "inner_mean_vR_tau_only_kms": round(float(np.mean(vR_tau_b[im_b])), 5),
                "outer_mean_vR_tau_only_kms": round(float(np.mean(vR_tau_b[om_bm])), 5),
                "inner_mean_vR_net_kms": round(float(np.mean(vR_net_b[im_b])), 6),
                "outer_mean_vR_net_kms": round(float(np.mean(vR_net_b[om_bm])), 6),
                "inner_mean_phase_offset_deg": round(math.degrees(np.angle(np.mean(Wb[im_b]))) / 2.0, 2),
                "outer_mean_phase_offset_deg": round(math.degrees(np.angle(np.mean(Wb[om_bm]))) / 2.0, 2),
                "inner_mean_Q_vZ_kms_dex": round(float(np.mean(QvZ_b[im_b])), 6),
                "outer_mean_Q_vZ_kms_dex": round(float(np.mean(QvZ_b[om_bm])), 6),
            }
        bvp_out[gal] = bvp_gal
        r0b = bvp_gal["regimes"]["beta_v_0.0"]
        r3b = bvp_gal["regimes"]["beta_v_3.0"]
        print(f"  [Isothermal+BulkVisc BVP {gal} cs=10] b=0 vR_net=({r0b['inner_mean_vR_net_kms']:+.2e},{r0b['outer_mean_vR_net_kms']:+.2e}) "
              f"dOH=({r0b['inner_mean_dOH_arm_dex']:+.4f},{r0b['outer_mean_dOH_arm_dex']:+.4f}) | "
              f"b=3 vR_net=({r3b['inner_mean_vR_net_kms']:+.5f},{r3b['outer_mean_vR_net_kms']:+.5f}) "
              f"dphi=({r3b['inner_mean_phase_offset_deg']:+.2f},{r3b['outer_mean_phase_offset_deg']:+.2f})d")
    out["isothermal_bulk_viscous_bvp"] = bvp_out

    # Raw snapshot-by-snapshot winding ensemble check (21 snapshots 500, 505, ..., 600; zero time-averaging!)
    snap_ens = {}
    for gal, Om_p in primary_specs:
        pot = Fire2MidplanePotential(npz_data, gal)
        in_w = out["primary_winding"][gal]["inner_window_kpc"]
        out_w = out["primary_winding"][gal]["outer_window_kpc"]
        R_s = np.linspace(3.0, 19.0, 641)
        u_s = np.arcsinh(R_s)
        sR_s = np.sqrt(1.0 + R_s * R_s)
        _, _, _, om_s, kap_s = pot.axi_props(R_s, pot.times[-1])
        im_s = (R_s >= in_w[0]) & (R_s <= in_w[1])
        om_sm = (R_s >= out_w[0]) & (R_s <= out_w[1])
        v0_in, v0_out, v15_in, v15_out = [], [], [], []
        for ks in range(0, 101, 5):
            Z2s = pot.bar_harm[ks, :, 3] - 1j * pot.bar_harm[ks, :, 4]
            cs_re = CubicSpline(pot.u_grid, Z2s.real, bc_type="not-a-knot")
            cs_im = CubicSpline(pot.u_grid, Z2s.imag, bc_type="not-a-knot")
            Phi2s = cs_re(u_s) + 1j * cs_im(u_s)
            dPhi2s = (cs_re(u_s, 1) + 1j * cs_im(u_s, 1)) / sR_s
            for alpha_s in [0.0, 0.15]:
                omDs = 2.0 * (om_s - Om_p)
                nus = 1j * omDs + alpha_s * om_s
                safe_s = (np.abs(omDs) > 0.5) & ((alpha_s > 0.0) | (np.abs(kap_s - np.abs(omDs)) > 1.5))
                det_ss = np.where(safe_s, nus * nus + kap_s * kap_s, 1.0 + 0j)
                nu_ss = np.where(safe_s, nus, 1.0 + 0j)
                omD_ss = np.where(safe_s, omDs, 1.0)
                dvRs = (nu_ss * (-dPhi2s) + 2.0 * om_s * (-(2j / R_s) * Phi2s)) / det_ss
                dvphs = (-(kap_s * kap_s / (2.0 * om_s)) * (-dPhi2s) + nu_ss * (-(2j / R_s) * Phi2s)) / det_ss
                ss = -(np.gradient(R_s * dvRs, R_s, edge_order=2) / R_s + (2j / R_s) * dvphs) / (1j * omD_ss)
                tau_gs = np.imag(Phi2s * np.conj(ss))
                reyns = 0.5 * np.real(dvRs * np.conj(dvphs))
                div_reyns = np.gradient(R_s * R_s * reyns, R_s, edge_order=2) / R_s
                vR_ns = (tau_gs - div_reyns) / (R_s * kap_s ** 2 / (2.0 * om_s))
                if alpha_s == 0.0:
                    v0_in.append(float(np.mean(vR_ns[im_s])))
                    v0_out.append(float(np.mean(vR_ns[om_sm])))
                else:
                    v15_in.append(float(np.mean(vR_ns[im_s])))
                    v15_out.append(float(np.mean(vR_ns[om_sm])))
        snap_ens[gal] = {
            "n_snapshots": len(v15_in),
            "Omega_p_kms_kpc": Om_p,
            "alpha0_max_abs_vR_net_in_kms": float(f"{max(abs(x) for x in v0_in):.2e}"),
            "alpha0_max_abs_vR_net_out_kms": float(f"{max(abs(x) for x in v0_out):.2e}"),
            "alpha015_median_vR_net_in_kms": round(float(np.median(v15_in)), 4),
            "alpha015_median_vR_net_out_kms": round(float(np.median(v15_out)), 4),
            "alpha015_iqr_vR_net_in_kms": [round(float(np.percentile(v15_in, 25)), 4), round(float(np.percentile(v15_in, 75)), 4)],
            "alpha015_iqr_vR_net_out_kms": [round(float(np.percentile(v15_out, 25)), 4), round(float(np.percentile(v15_out, 75)), 4)],
            "alpha015_frac_inflow_inside_CR": round(float(np.mean(np.array(v15_in) < 0.0)), 3),
            "alpha015_frac_outflow_outside_CR": round(float(np.mean(np.array(v15_out) > 0.0)), 3),
        }
        print(f"  [21-Snap Raw Winding {gal}] a=0 max|vR_net|=({snap_ens[gal]['alpha0_max_abs_vR_net_in_kms']:.1e},{snap_ens[gal]['alpha0_max_abs_vR_net_out_kms']:.1e}) | "
              f"a=.15 med=({snap_ens[gal]['alpha015_median_vR_net_in_kms']:+.4f},{snap_ens[gal]['alpha015_median_vR_net_out_kms']:+.4f}), "
              f"sign ok=({snap_ens[gal]['alpha015_frac_inflow_inside_CR']*100:.0f}%,{snap_ens[gal]['alpha015_frac_outflow_outside_CR']*100:.0f}%)")
    out["raw_snapshot_winding_ensemble"] = snap_ens

    print(f"  [Grid conv m12m winding a=0] nR=2561 vR_net = "
          f"({out['non_acceleration_grid_convergence']['nR_2561']['inner_vR_net_kms']:+.2e}, "
          f"{out['non_acceleration_grid_convergence']['nR_2561']['outer_vR_net_kms']:+.2e}) km/s")
    return out


# =============================================================================
# 6. MODULE 3B: HETEROSCEDASTIC HIERARCHICAL META-REGRESSION OF 45 MUSE SPIRALS
# =============================================================================
def fit_heteroscedastic_linear_model(X, y, yerr, n_grid=500, prior_sd=0.05):
    """Exact heteroscedastic hierarchical linear model:
        y_i ~ Normal(X_i @ beta, yerr_i^2 + sigma_int^2)
    Evaluates:
      1. Exact profile MLE over sigma_int >= 0 (returning beta_hat, SE_beta, Wald z/p, logL_max, AICc, BIC).
      2. Exact Bayesian marginal log-evidence log Z with Gaussian prior beta_0 ~ N(0, 0.1^2),
         beta_{j>=1} ~ N(0, prior_sd^2) and uniform prior sigma_int in [0, 0.05] via composite
         trapezoidal quadrature over n_grid points (analytical Gaussian integral over beta!).
    """
    n, p = X.shape
    sig_grid = np.linspace(0.0, 0.05, n_grid)

    # Prior precision matrix Lambda_0 on beta (weakly informative on intercept & standardized/binary predictors)
    prior_vars = np.full(p, prior_sd ** 2, dtype=np.float64)
    prior_vars[0] = 0.10 ** 2  # intercept
    inv_V0 = np.diag(1.0 / prior_vars)
    logdet_V0 = float(np.sum(np.log(prior_vars)))

    logL_prof = np.zeros(n_grid)
    log_marg_integrand = np.zeros(n_grid)

    best_ll = -np.inf
    best_state = None
    for idx, sint in enumerate(sig_grid):
        v = yerr ** 2 + sint ** 2
        w = 1.0 / v
        XtW = X.T * w
        XtWX = XtW @ X
        XtWy = XtW @ y
        # Profile MLE beta
        beta_mle = np.linalg.solve(XtWX, XtWy)
        resid = y - X @ beta_mle
        ll = -0.5 * (np.sum(np.log(2.0 * np.pi * v)) + float(np.sum((resid ** 2) * w)))
        logL_prof[idx] = ll
        if ll > best_ll:
            best_ll = ll
            cov_b = np.linalg.inv(XtWX)
            best_state = (float(sint), beta_mle, np.sqrt(np.diag(cov_b)), cov_b)

        # Exact analytical marginal likelihood p(y | sigma_int) = int N(y|X b, V) N(b|0, V0) db
        # = N(y | 0, V + X V0 X^T), computed via Woodbury / precision form:
        P_post = XtWX + inv_V0
        sign, logdet_P = np.linalg.slogdet(P_post)
        b_post = np.linalg.solve(P_post, XtWy)
        quad = float(np.sum((y ** 2) * w) - b_post @ XtWy)
        log_p_y_given_s = -0.5 * (n * math.log(2.0 * math.pi) + float(np.sum(np.log(v))) +
                                  logdet_V0 + logdet_P + quad)
        log_marg_integrand[idx] = log_p_y_given_s

    # Integrate over sigma_int in [0, 0.05] with uniform prior p(sint) = 1/0.05
    m_max = float(np.max(log_marg_integrand))
    Z_int = float(np.trapezoid(np.exp(log_marg_integrand - m_max), sig_grid)) / 0.05
    log_evidence = m_max + math.log(max(Z_int, 1e-300))

    sint_hat, beta_hat, se_hat, _ = best_state
    z_vals = beta_hat / se_hat
    p_vals = 2.0 * norm.sf(np.abs(z_vals))
    k_params = p + 1  # p regression coeffs + sigma_int
    aic = 2.0 * k_params - 2.0 * best_ll
    aicc = aic + (2.0 * k_params * (k_params + 1)) / max(n - k_params - 1, 1)
    bic = k_params * math.log(n) - 2.0 * best_ll

    # Posterior mean & SD of beta marginalized over sigma_int
    post_w = np.exp(log_marg_integrand - m_max)
    post_w /= np.sum(post_w)
    b_post_mean = np.zeros(p)
    b_post_second = np.zeros(p)
    for idx, sint in enumerate(sig_grid):
        w = 1.0 / (yerr ** 2 + sint ** 2)
        P_post = (X.T * w) @ X + inv_V0
        cov_p = np.linalg.inv(P_post)
        bp = cov_p @ ((X.T * w) @ y)
        b_post_mean += post_w[idx] * bp
        b_post_second += post_w[idx] * (bp ** 2 + np.diag(cov_p))
    b_post_sd = np.sqrt(np.maximum(b_post_second - b_post_mean ** 2, 0.0))

    return {
        "n": int(n),
        "k_params": int(k_params),
        "sigma_int_mle": round(sint_hat, 5),
        "logL_max": round(best_ll, 4),
        "AICc": round(aicc, 3),
        "BIC": round(bic, 3),
        "log_evidence": round(log_evidence, 4),
        "beta_mle": [round(float(x), 5) for x in beta_hat],
        "se_mle": [round(float(x), 5) for x in se_hat],
        "z_wald": [round(float(x), 3) for x in z_vals],
        "p_wald": [round(float(x), 5) for x in p_vals],
        "beta_post_mean": [round(float(x), 5) for x in b_post_mean],
        "beta_post_sd": [round(float(x), 5) for x in b_post_sd],
    }


def run_module3b_muse_audit():
    print("\n=== MODULE 3B: 45-GALAXY VLT/MUSE HIERARCHICAL META-REGRESSION AUDIT ===")
    rows = []
    with open(MUSE_CSV, "r", newline="") as f:
        for r in csv.DictReader(f):
            rows.append({
                "galaxy": r["galaxy"],
                "morph_T": float(r["morph_T"]),
                "z": float(r["z"]),
                "res_pc": float(r["res_pc"]),
                "log_mstar": float(r["log_mstar"]),
                "arm_class": r["arm_class"],
                "bar_class": r["bar_class"],
                "doh_hii": float(r["doh_hii"]),
                "e_doh_hii": float(r["e_doh_hii"]),
                "doh_sp": float(r["doh_sp"]),
                "e_doh_sp": float(r["e_doh_sp"]),
            })
    out = {"n_total": len(rows)}

    # Check confounding between log_mstar, res_pc, arm_class, and bar_class (filter missing log_mstar: NGC 5584)
    gd_m = [r["log_mstar"] for r in rows if r["arm_class"] == "GD" and not math.isnan(r["log_mstar"])]
    fl_m = [r["log_mstar"] for r in rows if r["arm_class"] == "F" and not math.isnan(r["log_mstar"])]
    b_m = [r["log_mstar"] for r in rows if r["bar_class"] == "B" and not math.isnan(r["log_mstar"])]
    u_m = [r["log_mstar"] for r in rows if r["bar_class"] == "U" and not math.isnan(r["log_mstar"])]
    gd_res = [r["res_pc"] for r in rows if r["arm_class"] == "GD" and not math.isnan(r["res_pc"])]
    fl_res = [r["res_pc"] for r in rows if r["arm_class"] == "F" and not math.isnan(r["res_pc"])]
    out["confounding_diagnostics"] = {
        "mean_logM_GD": round(float(np.mean(gd_m)), 3),
        "mean_logM_F": round(float(np.mean(fl_m)), 3),
        "diff_logM_GD_minus_F": round(float(np.mean(gd_m) - np.mean(fl_m)), 3),
        "ks_p_logM_GD_vs_F": round(float(ks_2samp(gd_m, fl_m).pvalue), 5),
        "mean_logM_Barred": round(float(np.mean(b_m)), 3),
        "mean_logM_Unbarred": round(float(np.mean(u_m)), 3),
        "diff_logM_B_minus_U": round(float(np.mean(b_m) - np.mean(u_m)), 3),
        "mean_res_pc_GD": round(float(np.mean(gd_res)), 1),
        "mean_res_pc_F": round(float(np.mean(fl_res)), 1),
    }
    print(f"  Confounding check: <log M*> GD={out['confounding_diagnostics']['mean_logM_GD']} vs "
          f"F={out['confounding_diagnostics']['mean_logM_F']} (diff={out['confounding_diagnostics']['diff_logM_GD_minus_F']:+.3f} dex, "
          f"KS p={out['confounding_diagnostics']['ks_p_logM_GD_vs_F']:.4f}); "
          f"Barred={out['confounding_diagnostics']['mean_logM_Barred']} vs Unbarred={out['confounding_diagnostics']['mean_logM_Unbarred']}")

    for ds_name, y_col, e_col in [("HII", "doh_hii", "e_doh_hii"), ("Spaxel", "doh_sp", "e_doh_sp")]:
        # Valid subset with complete arm_class, bar_class, log_mstar, res_pc (so all nested models share IDENTICAL N!)
        sub_all = [r for r in rows if not math.isnan(r[y_col])]
        sub_cc = [r for r in sub_all
                  if r["arm_class"] in ("GD", "F") and r["bar_class"] in ("B", "U")
                  and not math.isnan(r["log_mstar"]) and not math.isnan(r["res_pc"])]

        # Reproduce Sánchez-Menguiano+20 univariate K-S tests on sub_all
        y_hiM = [r[y_col] for r in sub_all if not math.isnan(r["log_mstar"]) and r["log_mstar"] >= 10.7]
        y_loM = [r[y_col] for r in sub_all if not math.isnan(r["log_mstar"]) and r["log_mstar"] < 10.7]
        y_gd = [r[y_col] for r in sub_all if r["arm_class"] == "GD"]
        y_fl = [r[y_col] for r in sub_all if r["arm_class"] == "F"]
        y_b = [r[y_col] for r in sub_all if r["bar_class"] == "B"]
        y_u = [r[y_col] for r in sub_all if r["bar_class"] == "U"]

        uni = {
            "n_valid": len(sub_all),
            "n_complete_case": len(sub_cc),
            "ks_p_mass_ge10p7": round(float(ks_2samp(y_hiM, y_loM).pvalue), 5),
            "ks_p_GD_vs_F": round(float(ks_2samp(y_gd, y_fl).pvalue), 5),
            "ks_p_B_vs_U": round(float(ks_2samp(y_b, y_u).pvalue), 5),
            "mean_GD": round(float(np.mean(y_gd)), 4),
            "mean_F": round(float(np.mean(y_fl)), 4),
            "mean_B": round(float(np.mean(y_b)), 4),
            "mean_U": round(float(np.mean(y_u)), 4),
        }

        # Complete-case vectors (centered continuous predictors for clean Bayes factor interpretability)
        y = np.array([r[y_col] for r in sub_cc], dtype=np.float64)
        ye = np.array([r[e_col] for r in sub_cc], dtype=np.float64)
        lm = np.array([r["log_mstar"] for r in sub_cc], dtype=np.float64)
        lm_c = lm - np.mean(lm)
        lr = np.log10(np.array([r["res_pc"] for r in sub_cc], dtype=np.float64))
        lr_c = lr - np.mean(lr)
        is_gd = np.array([1.0 if r["arm_class"] == "GD" else 0.0 for r in sub_cc], dtype=np.float64)
        is_b = np.array([1.0 if r["bar_class"] == "B" else 0.0 for r in sub_cc], dtype=np.float64)
        ones = np.ones_like(y)

        model_specs = {
            "M0_null":          (["intercept"], np.column_stack([ones])),
            "M1_mass":          (["intercept", "logM_c"], np.column_stack([ones, lm_c])),
            "M2_res":           (["intercept", "logRes_c"], np.column_stack([ones, lr_c])),
            "M3_arm_only":      (["intercept", "is_GD"], np.column_stack([ones, is_gd])),
            "M4_bar_only":      (["intercept", "is_Barred"], np.column_stack([ones, is_b])),
            "M5_mass_res":      (["intercept", "logM_c", "logRes_c"], np.column_stack([ones, lm_c, lr_c])),
            "M6_mass_res_arm":  (["intercept", "logM_c", "logRes_c", "is_GD"], np.column_stack([ones, lm_c, lr_c, is_gd])),
            "M7_mass_res_bar":  (["intercept", "logM_c", "logRes_c", "is_Barred"], np.column_stack([ones, lm_c, lr_c, is_b])),
            "M8_full":          (["intercept", "logM_c", "logRes_c", "is_GD", "is_Barred"], np.column_stack([ones, lm_c, lr_c, is_gd, is_b])),
        }
        fits = {}
        for mname, (cols, X) in model_specs.items():
            res = fit_heteroscedastic_linear_model(X, y, ye, n_grid=500, prior_sd=0.05)
            res["predictors"] = cols
            fits[mname] = res

        # Exact log Bayes Factors relative to M0_null and relative to M5_mass_res (conditional test of arm/bar!)
        logZ_null = fits["M0_null"]["log_evidence"]
        logZ_mr = fits["M5_mass_res"]["log_evidence"]
        logZ_m1 = fits["M1_mass"]["log_evidence"]
        bfs = {
            "lnBF_mass_vs_null": round(fits["M1_mass"]["log_evidence"] - logZ_null, 3),
            "lnBF_arm_only_vs_null": round(fits["M3_arm_only"]["log_evidence"] - logZ_null, 3),
            "lnBF_bar_only_vs_null": round(fits["M4_bar_only"]["log_evidence"] - logZ_null, 3),
            "lnBF_arm_given_mass_res": round(fits["M6_mass_res_arm"]["log_evidence"] - logZ_mr, 3),
            "lnBF_bar_given_mass_res": round(fits["M7_mass_res_bar"]["log_evidence"] - logZ_mr, 3),
            "lnBF_full_vs_mass_only": round(fits["M8_full"]["log_evidence"] - logZ_m1, 3),
        }

        # Exact LRT p-values (nested models) + 5,000-draw conditional Freedman-Lane permutation test for is_GD & is_Barred in M8_full!
        from scipy.stats import chi2
        lrt_arm_cond = max(0.0, 2.0 * (fits["M6_mass_res_arm"]["logL_max"] - fits["M5_mass_res"]["logL_max"]))
        lrt_bar_cond = max(0.0, 2.0 * (fits["M7_mass_res_bar"]["logL_max"] - fits["M5_mass_res"]["logL_max"]))
        lrt_mass_only = max(0.0, 2.0 * (fits["M1_mass"]["logL_max"] - fits["M0_null"]["logL_max"]))

        # Fast weighted Freedman-Lane permutation (5,000 draws using fixed sigma_int from reduced model)
        rng_p = np.random.default_rng(2026)
        n_perm = 5000
        def perm_p_cond(X_red, z_col, sint_red, obs_t):
            w = 1.0 / (ye ** 2 + sint_red ** 2)
            # Weighted projection of y and z_col orthogonal to X_red
            W_half = np.sqrt(w)
            Xr_w = X_red * W_half[:, None]
            Q, _ = np.linalg.qr(Xr_w)
            yw = y * W_half
            zw = z_col * W_half
            y_res = yw - Q @ (Q.T @ yw)
            z_res = zw - Q @ (Q.T @ zw)
            z_norm = np.linalg.norm(z_res)
            # Observed t-stat in weighted orthogonalized space
            def calc_t(yr):
                b = float(np.dot(z_res, yr)) / (z_norm ** 2)
                e = yr - b * z_res
                se = math.sqrt(float(np.dot(e, e)) / max(len(y) - X_red.shape[1] - 1, 1)) / z_norm
                return abs(b / max(se, 1e-12))
            t_obs = calc_t(y_res)
            ge = 0
            for _ in range(n_perm):
                perm = rng_p.permutation(len(y))
                if calc_t(y_res[perm]) >= t_obs - 1e-12:
                    ge += 1
            return round((ge + 1) / (n_perm + 1), 5)

        X_mr = np.column_stack([ones, lm_c, lr_c])
        p_perm_arm = perm_p_cond(X_mr, is_gd, fits["M5_mass_res"]["sigma_int_mle"], fits["M6_mass_res_arm"]["z_wald"][3])
        p_perm_bar = perm_p_cond(X_mr, is_b, fits["M5_mass_res"]["sigma_int_mle"], fits["M7_mass_res_bar"]["z_wald"][3])

        # Quadrature convergence check on M8_full (n_grid = 200, 500, 1000)
        q_conv = {}
        for ng in [200, 500, 1000]:
            r_ng = fit_heteroscedastic_linear_model(model_specs["M8_full"][1], y, ye, n_grid=ng, prior_sd=0.05)
            q_conv[f"ngrid_{ng}"] = round(r_ng["log_evidence"], 6)

        out[ds_name] = {
            "univariate_ks": uni,
            "models": fits,
            "bayes_factors": bfs,
            "lrt_p_mass_vs_null": round(float(chi2.sf(lrt_mass_only, 1)), 5),
            "lrt_p_arm_given_mass_res": round(float(chi2.sf(lrt_arm_cond, 1)), 5),
            "lrt_p_bar_given_mass_res": round(float(chi2.sf(lrt_bar_cond, 1)), 5),
            "perm_p_arm_given_mass_res": p_perm_arm,
            "perm_p_bar_given_mass_res": p_perm_bar,
            "quadrature_convergence_logZ_M8": q_conv,
        }
        f8 = fits["M8_full"]
        print(f"  [{ds_name}, N_cc={len(sub_cc)}] Univariate KS p: mass={uni['ks_p_mass_ge10p7']}, GD-F={uni['ks_p_GD_vs_F']}, B-U={uni['ks_p_B_vs_U']}")
        print(f"    M8_full beta={dict(zip(f8['predictors'], f8['beta_mle']))}, p_wald={dict(zip(f8['predictors'], f8['p_wald']))}, sigma_int={f8['sigma_int_mle']}")
        print(f"    Conditional LRT/Perm p: arm|mass+res LRT={out[ds_name]['lrt_p_arm_given_mass_res']} perm={p_perm_arm} (lnBF={bfs['lnBF_arm_given_mass_res']:+.2f}) | "
              f"bar|mass+res LRT={out[ds_name]['lrt_p_bar_given_mass_res']} perm={p_perm_bar} (lnBF={bfs['lnBF_bar_given_mass_res']:+.2f}) | "
              f"mass vs null LRT={out[ds_name]['lrt_p_mass_vs_null']} (lnBF={bfs['lnBF_mass_vs_null']:+.2f})")
    return out


# =============================================================================
# MAIN
# =============================================================================
def main():
    t_all = time.time()
    print(f"Loading FIRE-2 DR2 potentials from {DATA_NPZ} ...")
    npz_data = np.load(DATA_NPZ, allow_pickle=False)

    results = {
        "metadata": {
            "problem_id": "PC-002289",
            "galaxies": GALAXIES,
            "snaps": [int(npz_data["snaps"][0]), int(npz_data["snaps"][-1])],
            "n_orb_per_toggle": 6000,
            "dt_baseline_Myr": 1.0,
            "integrator": "4th-order symplectic Yoshida",
            "interp_baseline": "corotation-prior polar-phase",
        },
        "module0_benchmarks": run_module0_benchmarks(npz_data),
        "module1_torque_spectra": run_module1_torque_spectra(npz_data),
        "module2_causal_ablation": run_module2_causal_ablation(npz_data),
        "module3a_gas_quadrature": run_module3a_gas_quadrature(npz_data),
        "module3b_muse_audit": run_module3b_muse_audit(),
    }
    results["metadata"]["total_runtime_s"] = round(time.time() - t_all, 2)

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL MODULES COMPLETED in {results['metadata']['total_runtime_s']:.1f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
