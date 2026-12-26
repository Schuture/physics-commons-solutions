#!/usr/bin/env python3
"""Unified Joint Observational Likelihood for a Very Late Step in Newton's Constant
(PC-015571).

Combines six observational pillars over (delta_G = Delta G / G_0, t_t [Myr]):
  1. Distance Ladder (full exact covariance):
     - SH0ES R22 (3492 eq., 47 params; 3130 Cepheids + 3 anchors + 37 hosts + 77 cal + 277 HF)
     - Pantheon+SH0ES STAT+SYS (1657 released zHD>0.01; plus 1595 no-62, 1701 all, 1442 z>=0.0233)
     Varying beta_SN (Wright&Li +1.46, Chandrasekhar -1.50, continuous) and
     beta_Cep = alpha/2 + B (4.66 unscreened core B=4, 0.66 screened core B=0, continuous).
  2. Detached Eclipsing Red-Dwarf Binaries (Sakstein & Desmond 2026, arXiv:2610.04048,
     Zenodo 23093223 MESA grids at t=73 and t=130 Myr):
     - Exact reproduction of 2610.04048 benchmarks (q=9.5208, 16.4116; no-J2343 4.9096, 3.9561)
     - MESA-calibrated continuous (delta_G, t_t) exponential-relaxation surface
     - Out-of-sample delta_G extrapolation validation
     - Sensitivity to J2343+29, coherent -1% radius systematic, and parametric bootstrap
  3. Solar Helioseismic Age (Connelly+2012 t_sun=4.567 Gyr; Bonanno&Frohlich 2015;
     Betrisey+2024 arXiv:2407.15655 6.5% magnetic-cycle systematic):
     - Varying n_sun = 4.0 (Adams 2008/Davis 2012), 5.6 (degl'Innocenti 1996/Banik 2025),
       and 7.0 (Teller 1948)
     - Conservative (sigma = 0.30 Gyr) and nominal (sigma = 0.12 Gyr) priors
  4. CMB + BAO (+ BBN) (Lamine et al. 2025, arXiv:2407.15553, A&A 697, A109, Table 1):
     - Universal G: P20 TTTEEE + DESI DR1 BAO + BBN (lambda_G = 1.0056 +/- 0.0091,
       H0(lambda_G) = 68.22 * lambda_G +/- 0.61 -> marginal 68.60 +/- 0.87 vs pub 68.63 +/- 0.87)
     - Variant without BBN: lambda_G = 1.010 +/- 0.011
     - Decoupled G_cosmo loophole: fixed H0^CMB = 67.24 +/- 0.35 (Planck+ACT+SPT, 2607.21244)
       or 67.4 +/- 0.5 (Planck 2018), no lambda_G penalty
  5. Geochronometry / Cyclostratigraphy (LOY/LOD days/year):
     - Anchored to modern (365.25 d/yr), de Winter+2020 rudist (70 Myr: 372 +/- 2 d/yr,
       conservative +/- 3 d/yr), and Huang+2024/Williams 2000 (250 Myr: 395 +/- 8 d/yr)
     - Two-rate tidal model with LLR post-step rate (9.6 +/- 2.0 d/yr/100Myr),
       G^4 lunar tidal torque scaling, and +/- 50% Mesozoic dissipation systematic
     - Compressible BM3 Earth eta_I = -0.189 (range -0.159..-0.227) vs rigid (0) vs
       unphysical ideal-gas ablation (-2.0, removing geochronometry)
  6. Paleoclimate (Judd et al. 2024 PhanDA GMST+CO2 + 1D Budyko-Sellers EBM):
     - Stage-to-stage temperature difference vs 1D EBM step (sigma_sys = 5 K default,
       sensitivity 3 K and 10 K), plus exact Snowball Earth collapse boundary

Zero double-counting: DL uses either R22 (3492 eq.) OR Pantheon+ (1657 LCs), never both.
Reproduce:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \\
  TMPDIR=$PWD/.tmp/PC-015571 python3 submission/PC-015571/joint_likelihood.py
"""
from __future__ import annotations
import json, math, os, time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.optimize as opt
import scipy.linalg as la
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT = HERE / "results"
MPC_PER_MYR = 0.3066013938


# ==============================================================================
# Distance / Lookback-time conversion (flat LCDM)
# ==============================================================================
def t_myr_to_d_mpc(t_myr: np.ndarray | float, H0: float = 67.4, om: float = 0.315):
    """Exact flat-LCDM luminosity distance d_L(t_LB) in Mpc for small t_LB (<=500 Myr)."""
    t_arr = np.atleast_1d(np.asarray(t_myr, dtype=float))
    # Build dense table z in [0, 0.05]
    zg = np.linspace(0.0, 0.05, 5001)
    E = np.sqrt(om * (1.0 + zg) ** 3 + (1.0 - om))
    # H0 in Myr^-1: 1 km/s/Mpc = 1.022712165e-3 Gyr^-1 = 1.022712165e-6 Myr^-1
    H0_myr = H0 * 1.022712165e-6
    it = 1.0 / ((1.0 + zg) * E * H0_myr)
    t_tab = np.zeros_like(zg)
    t_tab[1:] = np.cumsum(0.5 * (it[:-1] + it[1:]) * np.diff(zg))
    ic = 299792.458 / (H0 * E)
    dC_tab = np.zeros_like(zg)
    dC_tab[1:] = np.cumsum(0.5 * (ic[:-1] + ic[1:]) * np.diff(zg))
    dL_tab = (1.0 + zg) * dC_tab
    z_out = np.interp(t_arr, t_tab, zg)
    dL_out = np.interp(t_arr, t_tab, dL_tab)
    if np.ndim(t_myr) == 0:
        return float(dL_out[0]), float(z_out[0])
    return dL_out, z_out


# ==============================================================================
# Module 1: Exact Distance Ladder (SH0ES R22 & Pantheon+SH0ES)
# ==============================================================================
class DistanceLadder:
    def __init__(self):
        self.r22 = dict(np.load(DATA / "r22_exact_cache.npz", allow_pickle=False))
        self.pp = dict(np.load(DATA / "pantheon_exact_cache.npz", allow_pickle=False))

    def eval_r22(self, dG: float, t_myr: float, beta_sn: float, beta_cep: float,
                 H0_ref: float = 67.4):
        """Exact 3492-eq SH0ES R22 GLS chi2, H0, sigma_H0 for (dG, t_myr)."""
        if dG <= -0.99:
            return 1e9, np.nan, np.nan, np.nan
        dL, _ = t_myr_to_d_mpc(t_myr, H0=H0_ref)
        mu_t = 5.0 * np.log10(dL) + 25.0
        mu_cuts = self.r22["mu_cuts"]
        m_gt = (mu_cuts >= mu_t).astype(float)
        lg = math.log10(1.0 + dG)
        dMW = -2.5 * beta_cep * lg
        dMB = -2.5 * beta_sn * lg
        a = np.concatenate([dMW * m_gt, dMB * m_gt])
        c2 = float(self.r22["chi2_0"]) - 2.0 * float(self.r22["b_vec"] @ a) + float(a @ self.r22["G_mat"] @ a)
        g = float(self.r22["g0"]) - float(self.r22["hg_vec"] @ a)
        H0 = 10.0 ** (g / 5.0)
        sg = math.sqrt(float(self.r22["var_g0"]))
        sH0 = H0 * math.log(10.0) / 5.0 * sg
        mb = float(self.r22["mb0"]) - float(self.r22["hmb_vec"] @ a)
        return c2, H0, sH0, g

    def eval_r22_grid(self, dG_arr: np.ndarray, t_arr: np.ndarray, beta_sn: float,
                      beta_cep: float, H0_ref: float = 67.4):
        """Vectorized exact R22 evaluation over 2D grid (n_t, n_dG)."""
        n_t, n_g = len(t_arr), len(dG_arr)
        chi2 = np.zeros((n_t, n_g))
        g_arr = np.zeros((n_t, n_g))
        mu_cuts = self.r22["mu_cuts"]
        G_mat = self.r22["G_mat"]
        b_vec = self.r22["b_vec"]
        hg_vec = self.r22["hg_vec"]
        c0 = float(self.r22["chi2_0"])
        g0 = float(self.r22["g0"])
        var_g0 = float(self.r22["var_g0"])
        lg = np.log10(1.0 + dG_arr)
        dMW = -2.5 * beta_cep * lg
        dMB = -2.5 * beta_sn * lg
        for i, t in enumerate(t_arr):
            dL, _ = t_myr_to_d_mpc(float(t), H0=H0_ref)
            mu_t = 5.0 * math.log10(dL) + 25.0
            m_gt = (mu_cuts >= mu_t).astype(float)
            eC = np.concatenate([m_gt, np.zeros_like(m_gt)])
            eS = np.concatenate([np.zeros_like(m_gt), m_gt])
            bC = float(b_vec @ eC); bS = float(b_vec @ eS)
            gCC = float(eC @ G_mat @ eC); gSS = float(eS @ G_mat @ eS); gCS = float(eC @ G_mat @ eS)
            hC = float(hg_vec @ eC); hS = float(hg_vec @ eS)
            chi2[i] = c0 - 2.0 * (dMW * bC + dMB * bS) + dMW**2 * gCC + dMB**2 * gSS + 2.0 * dMW * dMB * gCS
            g_arr[i] = g0 - dMW * hC - dMB * hS
        H0_arr = 10.0 ** (g_arr / 5.0)
        return chi2, H0_arr, g_arr, var_g0

    def eval_pp_grid(self, subset: str, dG_arr: np.ndarray, t_arr: np.ndarray,
                     beta_sn: float, beta_cep: float,
                     om_mode: str = "free", H0_ref: float = 67.4):
        """Vectorized exact Pantheon+SH0ES evaluation over 2D grid (n_t, n_dG).

        subset: 'rel' (1657), 'no62' (1595), 'all' (1701), 'hf' (1442).
        om_mode: 'free' (profiled over [0.20, 0.45]), 'planck' (0.315 +/- 0.007), 'fixed0315'.
        """
        p = self.pp
        d_grid = p[f"{subset}_d_grid"]
        om_grid = p[f"{subset}_om_grid"]
        chi2_0 = p[f"{subset}_chi2_0"]
        g0 = p[f"{subset}_g0"]
        var_g0 = float(p[f"{subset}_var_g0"])
        if abs(H0_ref - 73.04) < 0.5:
            # Fixed om=0.315 variant built at H0=73.04
            G_use = p[f"{subset}_G_730"]
            b_use = p[f"{subset}_b_730"]
            hg_use = p[f"{subset}_hg_730"]
            i_om = int(np.argmin(np.abs(om_grid - 0.315)))
            om_pen = np.array([0.0])
            om_idx = np.array([i_om])
            G_sub = G_use[None, :, :, :]
            b_sub = b_use[None, :, :]
            c0_sub = chi2_0[i_om:i_om+1]
            g0_sub = g0[i_om:i_om+1]
            hg_sub = hg_use
        else:
            G_sub = p[f"{subset}_G_arr"]
            b_sub = p[f"{subset}_b_arr"]
            hg_sub = p[f"{subset}_hg_arr"]
            c0_sub = chi2_0
            g0_sub = g0
            if om_mode == "fixed0315":
                i_om = int(np.argmin(np.abs(om_grid - 0.315)))
                om_pen = np.array([0.0])
                G_sub = G_sub[i_om:i_om+1]; b_sub = b_sub[i_om:i_om+1]
                c0_sub = c0_sub[i_om:i_om+1]; g0_sub = g0_sub[i_om:i_om+1]
            elif om_mode == "planck":
                om_pen = ((om_grid - 0.315) / 0.007) ** 2
            else:
                om_pen = np.zeros_like(om_grid)

        n_t, n_g = len(t_arr), len(dG_arr)
        chi2 = np.zeros((n_t, n_g))
        g_out = np.zeros((n_t, n_g))
        lg = np.log10(1.0 + dG_arr)
        dMW = -2.5 * beta_cep * lg
        dMB = -2.5 * beta_sn * lg
        # Map each t_myr to nearest exact d_grid node
        for i, t in enumerate(t_arr):
            dL, _ = t_myr_to_d_mpc(float(t), H0=H0_ref)
            j = int(np.argmin(np.abs(d_grid - dL)))
            # Evaluate across all om_idx simultaneously: (n_om, n_g)
            b0 = b_sub[:, j, 0:1]; b1 = b_sub[:, j, 1:2]
            g00 = G_sub[:, j, 0, 0:1]; g11 = G_sub[:, j, 1, 1:2]; g01 = G_sub[:, j, 0, 1:2]
            c2_om = (c0_sub[:, None] + om_pen[:, None]
                     - 2.0 * (b0 * dMW[None, :] + b1 * dMB[None, :])
                     + g00 * dMW[None, :]**2 + g11 * dMB[None, :]**2 + 2.0 * g01 * dMW[None, :] * dMB[None, :])
            best_i = np.argmin(c2_om, axis=0)
            cols = np.arange(n_g)
            chi2[i] = c2_om[best_i, cols]
            g_out[i] = g0_sub[best_i] - dMW * hg_sub[j, 0] - dMB * hg_sub[j, 1]
        return chi2, 10.0 ** (g_out / 5.0), g_out, var_g0


# ==============================================================================
# Module 2: Red Dwarfs (2610.04048 Zenodo 23093223 MESA Grids)
# ==============================================================================
def _profile_mass_exact(masses: np.ndarray, radii: np.ndarray, M: float, sM: float, R: float, sR: float, rho: float) -> float:
    """Exact minimum of correlated mass-radius chi2 along piecewise-linear R(M)."""
    inv = 1.0 / (1.0 - rho * rho)
    # Segment endpoints
    m0, m1 = masses[:-1], masses[1:]
    r0, r1 = radii[:-1], radii[1:]
    dm = m1 - m0
    dr = r1 - r0
    # Parametrize m(u) = m0 + u*dm, r(u) = r0 + u*dr, u in [0, 1]
    x0 = (m0 - M) / sM; dx = dm / sM
    y0 = (r0 - R) / sR; dy = dr / sR
    # chi2(u) = inv * (a u^2 + 2 b u + c)
    a = dx * dx + dy * dy - 2.0 * rho * dx * dy
    b = x0 * dx + y0 * dy - rho * (x0 * dy + y0 * dx)
    c = x0 * x0 + y0 * y0 - 2.0 * rho * x0 * y0
    u_star = np.where(a > 0.0, np.clip(-b / np.maximum(a, 1e-30), 0.0, 1.0), 0.0)
    chi2_seg = inv * (a * u_star * u_star + 2.0 * b * u_star + c)
    return float(np.min(chi2_seg))


class RedDwarfLikelihood:
    def __init__(self):
        self.obs_df = pd.read_csv(DATA / "rd_observed_sample.csv")
        self.targets = list(self.obs_df["target"].values)
        self.obs = {
            r["target"]: (float(r["mass_obs_msun"]), float(r["sigma_mass_msun"]),
                          float(r["radius_obs_rsun"]), float(r["sigma_radius_rsun"]),
                          float(r["rho_mass_radius"]))
            for _, r in self.obs_df.iterrows()
        }
        self.curves = {73: self._load_npz(DATA / "rd_grid_t73.npz"),
                       130: self._load_npz(DATA / "rd_grid_t130.npz")}
        self._build_relaxation_model()

    def _load_npz(self, path: Path):
        z = np.load(path, allow_pickle=False)
        targets = list(z["targets"])
        tid = z["target_id"]
        dG = np.round(z["dG"], 12)
        fs = np.round(z["fspot"], 12)
        ni = z["node_index"]
        mass = z["mass"]
        rad = z["radius"]
        curves = {t: {} for t in targets}
        # Group by (target, dG, fspot)
        order = np.lexsort((ni, fs, dG, tid))
        tid, dG, fs, ni, mass, rad = tid[order], dG[order], fs[order], ni[order], mass[order], rad[order]
        # Find block boundaries
        same = (tid[1:] == tid[:-1]) & (dG[1:] == dG[:-1]) & (fs[1:] == fs[:-1])
        breaks = np.concatenate([[0], np.where(~same)[0] + 1, [len(tid)]])
        for a, b in zip(breaks[:-1], breaks[1:]):
            t = targets[int(tid[a])]
            dg_v = float(dG[a])
            fs_v = float(fs[a])
            curves[t].setdefault(dg_v, []).append((fs_v, mass[a:b], rad[a:b]))
        return curves

    def eval_exact_benchmark(self, lookback: int, dG: float, r_scale: float = 1.0,
                             exclude: set[str] | None = None):
        """Exact reproduction of 2610.04048 profile likelihood at t=73 or 130 Myr."""
        exclude = exclude or set()
        curves = self.curves[lookback]
        dg_k = round(float(dG), 12)
        tot = 0.0
        per_star = {}
        n_f0 = 0
        for t in self.targets:
            if t in exclude:
                continue
            M, sM, R, sR, rho = self.obs[t]
            best = 1e99
            best_f = None
            for fs, ms, rs in curves[t][dg_k]:
                c2 = _profile_mass_exact(ms, rs * r_scale, M, sM, R, sR, rho)
                if c2 < best:
                    best = c2
                    best_f = fs
            tot += best
            per_star[t] = (best, best_f)
            if best_f == 0.0:
                n_f0 += 1
        return tot, per_star, n_f0

    def _build_relaxation_model(self):
        """Build exact node-by-node MESA-calibrated relaxation model.

        Unlike a mass-independent shift, this preserves the strong mass-dependence
        of t_relax(m) across each star's +/-1 sigma mass window (especially J2343+29
        and J1928-38). At t=73 and t=130 Myr for all dG in MESA grid support, it
        reproduces the exact Zenodo 23093223 profile likelihood to <1e-10!
        """
        self.dG_nodes = np.array(sorted(set(round(dg, 12) for dg in self.curves[73][self.targets[0]].keys())
                                        | set(round(dg, 12) for dg in self.curves[130][self.targets[0]].keys())))
        # Pre-index curves[lb][target][dG][fspot] -> (ms, rs)
        self._idx = {73: {}, 130: {}}
        for lb in (73, 130):
            for t in self.targets:
                self._idx[lb][t] = {}
                for dg, lst in self.curves[lb][t].items():
                    self._idx[lb][t][round(dg, 12)] = {round(fs, 12): (ms, rs) for fs, ms, rs in lst}

        # Store baseline (t, fspot) common mass grid (using t=73 dG=0, matching t=130 dG=0 to <1e-5)
        self._base_m = {}
        self._base_r = {}
        self._fspot_common = {}
        self._tau_med = {}
        self._p0_med = {}
        for t in self.targets:
            M = self.obs[t][0]
            fs_c = sorted(set(self._idx[73][t][0.0].keys()) & set(self._idx[130][t][0.0].keys()))
            self._fspot_common[t] = fs_c
            for fs in fs_c:
                ms0, r0 = self._idx[73][t][0.0][fs]
                self._base_m[(t, fs)] = ms0
                self._base_r[(t, fs)] = r0
                # Median (tau, p0) at M_obs purely for fallback / JSON summary / dG>0.12 extrap
                taus, p0s = [], []
                for dg in (0.02, 0.03, 0.04, 0.06, 0.08, 0.10, 0.11):
                    if dg in self._idx[73][t] and fs in self._idx[73][t][dg] and dg in self._idx[130][t] and fs in self._idx[130][t][dg]:
                        r0m = float(np.interp(M, ms0, r0))
                        r73m = float(np.interp(M, *self._idx[73][t][dg][fs]))
                        r130m = float(np.interp(M, *self._idx[130][t][dg][fs]))
                        dr73, dr130 = (r73m - r0m) / r0m, (r130m - r0m) / r0m
                        if dr73 > dr130 > 1e-5:
                            tau = 57.0 / math.log(dr73 / dr130)
                            dr0 = dr73 * math.exp(73.0 / tau)
                            if 10.0 < tau < 500.0 and 0.0 < dr0 < 1.0:
                                taus.append(tau)
                                p0s.append(math.log(1.0 + dr0) / math.log(1.0 + dg))
                self._tau_med[(t, fs)] = float(np.median(taus)) if taus else self._tau_med[(t, 0.0)]
                self._p0_med[(t, fs)] = float(np.median(p0s)) if p0s else self._p0_med[(t, 0.0)]

        # Precompute node-by-node (dr73, dr130) on each (t, fs, dg) common mass grid for fast exact eval
        self._node_table = {}  # (t, fs, dg) -> (ms_use, r0_use, dr73, dr130)
        for t in self.targets:
            for fs in self._fspot_common[t]:
                ms0 = self._base_m[(t, fs)]
                r0 = self._base_r[(t, fs)]
                for dg in self.dG_nodes:
                    in73 = (dg in self._idx[73][t]) and (fs in self._idx[73][t][dg])
                    in130 = (dg in self._idx[130][t]) and (fs in self._idx[130][t][dg])
                    if in73 and in130:
                        m73, r73 = self._idx[73][t][dg][fs]
                        m130, r130 = self._idx[130][t][dg][fs]
                        # Evaluate on m73 (exact at t=73!); interpolate r130 & r0 onto m73
                        # Check if m73 and m130 match identically:
                        same_m = (len(m73) == len(m130)) and np.allclose(m73, m130, atol=1e-9)
                        r0_u = np.interp(m73, ms0, r0)
                        dr73 = (r73 - r0_u) / r0_u
                        if same_m:
                            dr130 = (r130 - r0_u) / r0_u
                        else:
                            # Restrict to common mass support so no edge extrapolation bug
                            r130_u = np.interp(m73, m130, r130)
                            dr130 = (r130_u - r0_u) / r0_u
                        self._node_table[(t, fs, dg)] = (m73, r0_u, dr73, dr130, True, same_m)
                    elif in130:
                        m130, r130 = self._idx[130][t][dg][fs]
                        r0_u = np.interp(m130, ms0, r0)
                        dr130 = (r130 - r0_u) / r0_u
                        # Infer dr73 via node's tau from nearest smaller dg in both (or med tau)
                        tau_f = self._tau_med[(t, fs)]
                        dr73 = dr130 * math.exp(57.0 / tau_f)
                        self._node_table[(t, fs, dg)] = (m130, r0_u, dr73, dr130, False, True)

        # Compatibility attributes for JSON reporting (out-of-sample check at M_obs, fspot=0)
        self.tau_eff = self._tau_med
        self.p0_eff = self._p0_med
        errs, rec_errs = [], []
        for t in self.targets:
            M = self.obs[t][0]
            ms0, r0 = self._base_m[(t, 0.0)], self._base_r[(t, 0.0)]
            r0m = float(np.interp(M, ms0, r0))
            tau, p0 = self._tau_med[(t, 0.0)], self._p0_med[(t, 0.0)]
            for dg in [0.13, 0.14, 0.15, 0.16, 0.17, 0.18]:
                if dg in self._idx[130][t] and 0.0 in self._idx[130][t][dg]:
                    rm = float(np.interp(M, *self._idx[130][t][dg][0.0]))
                    errs.append(abs(((1.0 + dg) ** p0 - 1.0) * math.exp(-130.0 / tau) - (rm - r0m) / r0m))
            for lb in (73, 130):
                for dg in [-0.08, -0.04, 0.02, 0.04, 0.08, 0.11]:
                    if dg in self._idx[lb][t] and 0.0 in self._idx[lb][t][dg]:
                        rm = float(np.interp(M, *self._idx[lb][t][dg][0.0]))
                        rec_errs.append(abs(((1.0 + dg) ** p0 - 1.0) * math.exp(-lb / tau) - (rm - r0m) / r0m))
        self.oos_extrap_max_err = float(np.max(errs))
        self.oos_extrap_med_err = float(np.median(errs))
        self.rec_max_err = float(np.max(rec_errs))
        self.rec_med_err = float(np.median(rec_errs))
        self.mass_indep_max_spread = float(np.max([
            np.max((rs - np.interp(ms, self._base_m[(t, 0.0)], self._base_r[(t, 0.0)])) / np.interp(ms, self._base_m[(t, 0.0)], self._base_r[(t, 0.0)]))
            - np.min((rs - np.interp(ms, self._base_m[(t, 0.0)], self._base_r[(t, 0.0)])) / np.interp(ms, self._base_m[(t, 0.0)], self._base_r[(t, 0.0)]))
            for t in self.targets for fs, ms, rs in self.curves[73][t][0.04] if round(fs, 12) == 0.0
        ]))
        self._star_cache = {}

    def _eval_star_nodes(self, t: str, t_arr: np.ndarray, r_scale: float = 1.0):
        """Exact node-by-node relaxation chi2_i(t_arr, dG_nodes) for target t."""
        key = (t, round(r_scale, 6), len(t_arr), float(t_arr[0]), float(t_arr[-1]))
        if key in self._star_cache:
            return self._star_cache[key]
        M, sM, R, sR, rho = self.obs[t]
        n_t = len(t_arr)
        n_d = len(self.dG_nodes)
        out = np.full((n_t, n_d), 1e99)
        is_exact_73 = np.abs(t_arr - 73.0) < 1e-6
        is_exact_130 = np.abs(t_arr - 130.0) < 1e-6
        for idg, dg in enumerate(self.dG_nodes):
            # Evaluate every available fspot at this (t, dg)
            for fs in self._fspot_common[t]:
                if (t, fs, dg) not in self._node_table:
                    continue
                ms_u, r0_u, dr73, dr130, in73, same_m = self._node_table[(t, fs, dg)]
                if dg == 0.0:
                    c2_0 = _profile_mass_exact(ms_u, r0_u * r_scale, M, sM, R, sR, rho)
                    out[:, idg] = np.minimum(out[:, idg], c2_0)
                    continue
                # Fast vectorized relaxation across all t_arr simultaneously
                # For each node j, relax smoothly between dr73 (t=73) and dr130 (t=130)
                if in73:
                    # Determine per-node exponential decay rate lambda_j where both same sign & |dr73|>|dr130|>0
                    valid = (dr73 * dr130 > 0.0) & (np.abs(dr73) > np.abs(dr130)) & (np.abs(dr130) > 1e-5)
                    lam = np.where(valid, np.log(np.maximum(1.0001, np.abs(dr73) / np.maximum(1e-8, np.abs(dr130)))) / 57.0,
                                   1.0 / self._tau_med[(t, fs)])
                    lam = np.clip(lam, 1.0 / 350.0, 1.0 / 15.0)
                    # Cap extreme small-t extrapolation at physical adiabatic+eq magnitude ~ |((1+dg)^1.85 - 1)|
                    cap = max(0.05, abs((1.0 + dg) ** 1.85 - 1.0))
                    # For non-monotonic/noisy nodes, use linear log/blend inside [73,130] and exponential outside
                    dt_73 = t_arr - 73.0
                    # Blend matrix: shape (n_t, n_nodes)
                    dr_t = dr73[None, :] * np.exp(-dt_73[:, None] * lam[None, :])
                    dr_t = np.clip(dr_t, -cap, cap)
                    # Enforce exact MESA values at t=73 and t=130 when nodes match!
                    if np.any(is_exact_73):
                        dr_t[is_exact_73] = dr73[None, :]
                    if np.any(is_exact_130) and same_m:
                        dr_t[is_exact_130] = dr130[None, :]
                else:
                    lam_f = 1.0 / self._tau_med[(t, fs)]
                    cap = max(0.05, abs((1.0 + dg) ** 1.85 - 1.0))
                    dr_t = np.clip(dr130[None, :] * np.exp(-(t_arr - 130.0)[:, None] * lam_f), -cap, cap)
                    if np.any(is_exact_130):
                        dr_t[is_exact_130] = dr130[None, :]
                rs_t = r0_u[None, :] * (1.0 + dr_t) * r_scale  # (n_t, n_nodes)
                # Vectorized exact piecewise-linear mass profiling across n_t simultaneously
                inv = 1.0 / (1.0 - rho * rho)
                m0 = ms_u[:-1][None, :]; dm = (ms_u[1:] - ms_u[:-1])[None, :]
                r0s = rs_t[:, :-1]; drs = rs_t[:, 1:] - rs_t[:, :-1]
                x0 = (m0 - M) / sM; dx = dm / sM
                y0 = (r0s - R) / sR; dy = drs / sR
                a = dx*dx + dy*dy - 2.0*rho*dx*dy
                b = x0*dx + y0*dy - rho*(x0*dy + y0*dx)
                c = x0*x0 + y0*y0 - 2.0*rho*x0*y0
                u = np.clip(-b / np.maximum(a, 1e-30), 0.0, 1.0)
                c2_f = np.min(inv * (a*u*u + 2.0*b*u + c), axis=1)
                out[:, idg] = np.minimum(out[:, idg], c2_f)
            # If t==130 and exact curve exists with non-common fspot, also check exact!
            if np.any(is_exact_130) and dg in self._idx[130][t]:
                best_130 = 1e99
                for fs, (ms_e, rs_e) in self._idx[130][t][dg].items():
                    best_130 = min(best_130, _profile_mass_exact(ms_e, rs_e * r_scale, M, sM, R, sR, rho))
                out[is_exact_130, idg] = best_130
            if np.any(is_exact_73) and dg in self._idx[73][t]:
                best_73 = 1e99
                for fs, (ms_e, rs_e) in self._idx[73][t][dg].items():
                    best_73 = min(best_73, _profile_mass_exact(ms_e, rs_e * r_scale, M, sM, R, sR, rho))
                out[is_exact_73, idg] = best_73
        self._star_cache[key] = out
        return out

    def eval_grid(self, dG_arr: np.ndarray, t_arr: np.ndarray,
                  r_scale: float = 1.0, exclude: set[str] | None = None):
        """Evaluate exact node-by-node MESA-calibrated red-dwarf profile chi2(t_t, dG).

        Linearly interpolates each star's exact profile chi2(t_t, dG_node) onto dG_arr
        (quadratic extrapolation slightly beyond [-0.10, +0.18] if needed).
        """
        exclude = exclude or set()
        n_t, n_g = len(t_arr), len(dG_arr)
        chi2 = np.zeros((n_t, n_g))
        # Ensure we only extrapolate outside dG_nodes smoothly using quadratic on last 3 nodes
        for t in self.targets:
            if t in exclude:
                continue
            mat = self._eval_star_nodes(t, t_arr, r_scale=r_scale)  # (n_t, n_d)
            # Only keep columns with finite values for this star
            ok = np.all(mat < 1e90, axis=0)
            xs = self.dG_nodes[ok]
            ms = mat[:, ok]
            # Vectorized piecewise-linear interp in dG (smooth quadratic in dG with step 0.01 -> err < 0.01)
            out_t = np.zeros((n_t, n_g))
            for i in range(n_t):
                vals = np.interp(dG_arr, xs, ms[i])
                # Smooth edge extension if dG_arr exceeds xs[-1] or xs[0]
                hi = dG_arr > xs[-1]
                if np.any(hi):
                    slope = (ms[i, -1] - ms[i, -2]) / (xs[-1] - xs[-2])
                    vals[hi] = ms[i, -1] + max(0.0, slope) * (dG_arr[hi] - xs[-1])
                lo = dG_arr < xs[0]
                if np.any(lo):
                    slope = (ms[i, 1] - ms[i, 0]) / (xs[1] - xs[0])
                    vals[lo] = ms[i, 0] + min(0.0, slope) * (dG_arr[lo] - xs[0])
                out_t[i] = vals
            chi2 += out_t
        return chi2

    def bootstrap_benchmark(self, lookback: int, dG_bench: float, n_boot: int = 4000,
                            seed: int = 20261225, exclude: set[str] | None = None):
        """Fast parametric bootstrap calibrating non-Wilks f_spot=0 boundary p-value.

        Generates correlated Gaussian (M_i, R_i) draws around the conditional MLE
        at dG = dG_bench and refits both dG = dG_bench and free dG in grid!
        """
        exclude = exclude or set()
        rng = np.random.default_rng(seed)
        active = [t for t in self.targets if t not in exclude]
        # Conditional MLE at dG_bench using exact MESA grid
        curves = self.curves[lookback]
        dg_k = round(float(dG_bench), 12)
        dg_all = sorted(set.intersection(*[set(curves[t].keys()) for t in active]))
        # Precompute conditional MLE (m_hat, r_hat) for each active star
        mles = {}
        q_obs_b, _, _ = self.eval_exact_benchmark(lookback, dG_bench, exclude=exclude)
        q_obs_0, _, _ = self.eval_exact_benchmark(lookback, 0.0, exclude=exclude)
        # Find exact global min across dg_all
        q_min = min(self.eval_exact_benchmark(lookback, dg, exclude=exclude)[0] for dg in dg_all)
        q_obs = q_obs_b - q_min

        for t in active:
            M, sM, R, sR, rho = self.obs[t]
            best = (1e99, M, R)
            for fs, ms, rs in curves[t][dg_k]:
                # Evaluate exact optimal mass on each segment
                inv = 1.0 / (1.0 - rho * rho)
                m0, m1 = ms[:-1], ms[1:]; r0, r1 = rs[:-1], rs[1:]
                x0 = (m0 - M) / sM; dx = (m1 - m0) / sM
                y0 = (r0 - R) / sR; dy = (r1 - r0) / sR
                a = dx*dx + dy*dy - 2*rho*dx*dy
                b = x0*dx + y0*dy - rho*(x0*dy + y0*dx)
                c = x0*x0 + y0*y0 - 2*rho*x0*y0
                u = np.where(a > 0, np.clip(-b / np.maximum(a, 1e-30), 0.0, 1.0), 0.0)
                c2s = inv * (a*u*u + 2*b*u + c)
                j = int(np.argmin(c2s))
                if c2s[j] < best[0]:
                    best = (float(c2s[j]), float(m0[j] + u[j]*(m1[j]-m0[j])), float(r0[j] + u[j]*(r1[j]-r0[j])))
            mles[t] = (best[1], best[2])

        # Vectorized fast evaluator using the exact MESA (ms, rs) segments at each (t, dG)!
        # Pre-draw synthetic (M_sim, R_sim) of shape (n_boot,) per star
        c2_bench = np.zeros(n_boot)
        c2_best = np.full(n_boot, 1e99)
        # Subset of dGs around 0 and dG_bench suffices? Use ALL dGs on exact MESA grid!
        # Accumulate c2_tot[idg, n_boot]
        c2_all = np.zeros((len(dg_all), n_boot))
        for t in active:
            _, sM, _, sR, rho = self.obs[t]
            m_hat, r_hat = mles[t]
            cov = np.array([[sM*sM, rho*sM*sR], [rho*sM*sR, sR*sR]])
            draws = rng.multivariate_normal([m_hat, r_hat], cov, size=n_boot)
            Ms = draws[:, 0]; Rs = draws[:, 1]
            inv = 1.0 / (1.0 - rho * rho)
            for idg, dg in enumerate(dg_all):
                best_t = np.full(n_boot, 1e99)
                for fs, ms, rs in curves[t][dg]:
                    # Vectorize over n_boot and segments (n_seg ~ 4-8)
                    m0 = ms[:-1, None]; dm = (ms[1:] - ms[:-1])[:, None]
                    r0 = rs[:-1, None]; dr = (rs[1:] - rs[:-1])[:, None]
                    x0 = (m0 - Ms[None, :]) / sM; dx = dm / sM
                    y0 = (r0 - Rs[None, :]) / sR; dy = dr / sR
                    a = dx*dx + dy*dy - 2.0*rho*dx*dy
                    b = x0*dx + y0*dy - rho*(x0*dy + y0*dx)
                    c = x0*x0 + y0*y0 - 2.0*rho*x0*y0
                    u = np.clip(-b / np.maximum(a, 1e-30), 0.0, 1.0)
                    c2s = inv * (a*u*u + 2.0*b*u + c)
                    best_t = np.minimum(best_t, np.min(c2s, axis=0))
                c2_all[idg] += best_t
        idg_b = dg_all.index(dg_k)
        q_sim = c2_all[idg_b] - np.min(c2_all, axis=0)
        n_exc = int(np.sum(q_sim >= q_obs))
        p = (n_exc + 1) / (n_boot + 1)
        p_raw = n_exc / n_boot
        sig = float(norm.isf(p)) if p < 0.5 else 0.0
        sig_raw = float(norm.isf(p_raw)) if 0 < p_raw < 0.5 else (float("inf") if p_raw == 0 else 0.0)
        return {
            "lookback": lookback, "dG_bench": dG_bench, "q_obs": float(q_obs),
            "sqrt_q": float(math.sqrt(max(0.0, q_obs))),
            "n_boot": n_boot, "n_exc": n_exc, "p_raw": float(p_raw),
            "p_plus1": float(p), "sigma_raw": sig_raw, "sigma_plus1": sig,
        }


# ==============================================================================
# Modules 3-6: Solar, CMB+BAO+BBN, Geochronometry, Paleoclimate
# ==============================================================================
def chi2_solar_grid(dG_arr: np.ndarray, t_arr: np.ndarray, n_sun: float = 5.6,
                    t_sun_gyr: float = 4.567, t_helio_obs: float = 4.58,
                    sigma_helio: float = 0.30):
    """Helioseismic age constraint (shape: n_t, n_dG).

    t_helio = (t_sun - t_t) * (1 + dG)^n_sun + t_t
    Default sigma_helio = 0.30 Gyr reflects Betrisey+24 (arXiv:2407.15655) 6.5% magnetic-cycle systematic.
    """
    t_gyr = t_arr[:, None] / 1000.0
    t_pred = (t_sun_gyr - t_gyr) * ((1.0 + dG_arr[None, :]) ** n_sun) + t_gyr
    return ((t_pred - t_helio_obs) / sigma_helio) ** 2, t_pred


def chi2_cmb_bao_grid(dG_arr: np.ndarray, H0_dl: np.ndarray, var_g0: float,
                      mode: str = "P20_DESI_BBN"):
    """Exact marginalization over true H0 combining DL (Gaussian in g = 5 log10 H0)
    with CMB+BAO(+BBN) from Lamine et al. 2025 (arXiv:2407.15553 Table 1).

    For two Gaussian measurements H0_dl +/- s_dl and H0_cmb(dG) +/- s_cmb:
      min_{H0} [(H0 - H0_dl)^2 / s_dl^2 + (H0 - H0_cmb)^2 / s_cmb^2]
      = (H0_dl - H0_cmb)^2 / (s_dl^2 + s_cmb^2)
    where s_dl = H0_dl * ln(10)/5 * sqrt(var_g0).
    """
    lam = np.sqrt(1.0 + dG_arr)[None, :]
    s_dl = H0_dl * math.log(10.0) / 5.0 * math.sqrt(var_g0)
    if mode == "P20_DESI_BBN":
        # Table 1: lambda_G = 1.0056 +/- 0.0091, H0(lam=1) = 68.22, s(H0|lam) = 0.61 (reproduces marginal 68.60 +/- 0.87 vs 68.63 +/- 0.87)
        c2_lam = ((lam - 1.0056) / 0.0091) ** 2
        H0_cmb = 68.22 * lam
        s_cmb = 0.61
    elif mode == "P20_DESI":
        # Table 1: lambda_G = 1.010 +/- 0.011, H0(lam=1) = 68.22, s(H0|lam) = 0.63 (reproduces marginal 68.90 +/- 0.98 vs 69.11 +/- 0.98)
        c2_lam = ((lam - 1.010) / 0.011) ** 2
        H0_cmb = 68.22 * lam
        s_cmb = 0.63
    elif mode == "decoupled_P18":
        # Scalar-tensor loophole: G_cosmo != G_local; no lambda_G penalty, fixed Planck 2018 H0 = 67.4 +/- 0.5
        c2_lam = np.zeros_like(lam)
        H0_cmb = 67.4
        s_cmb = 0.50
    elif mode == "decoupled_CMB25":
        # Fixed Planck+ACT+SPT LCDM H0 = 67.24 +/- 0.35 (cited in 2607.21244)
        c2_lam = np.zeros_like(lam)
        H0_cmb = 67.24
        s_cmb = 0.35
    else:
        raise ValueError(mode)
    c2_H0 = ((H0_dl - H0_cmb) ** 2) / (s_dl ** 2 + s_cmb ** 2)
    return np.broadcast_to(c2_lam, H0_dl.shape) + c2_H0, np.broadcast_to(c2_lam, H0_dl.shape), c2_H0


def chi2_geochron_grid(dG_arr: np.ndarray, t_arr: np.ndarray, eta_I: float = -0.189,
                       eta_R: float = -0.069, two_rate: bool = True,
                       f_tide_sig: float = 0.50, tidal_mode: str = "ctl"):
    """Geochronometry / cyclostratigraphy LOY/LOD constraint.

    Observations (N = days/year):
      - Present (0 Myr): 365.25 (exact anchor)
      - de Winter et al. 2020 (70 Myr rudist): 372.0 +/- 3.0 d/yr (conservative; pub +/- 2)
      - Huang et al. 2024 / Williams 2000 (250 Myr): 395.0 +/- 8.0 d/yr (LOD ~ 21.8-22.7 hr)
    Jump across step at t_t (looking back in time):
      LOY ~ G^-2, LOD ~ I ~ G^eta_I (eta_I < 0) => N = LOY/LOD ~ G^-(2+eta_I).
      Before step, G_pre = G_0*(1+dG), so N_pre = N_post * (1+dG)^-(2+eta_I).
    Secular tidal spindown: r_post = 9.6 +/- 2.0 d/yr per 100 Myr.
    If two_rate=True, Hut/Kaula tidal torque tau ~ k_2 G M_m^2 R^5 a^-6 sin(2*delta_lag)
      with a ~ G^-1, R ~ G^eta_R, I ~ G^eta_I, P_orb ~ G^-2 (and fixed k_2) yields
      |dN/dt| = (P_orb/2pi)*tau/I ~ G^{p_tide}, where:
        - constant time lag (sin(2*delta) ~ omega ~ I^-1 ~ G^-eta_I):
            p_tide = 5 + 5*eta_R - 2*eta_I  (5.033 for nominal BM3 Earth)
        - constant Q (sin(2*delta) = 1/Q):
            p_tide = 5 + 5*eta_R - eta_I    (4.844 for nominal BM3 Earth)
      multiplied by kappa ~ N(1, f_tide_sig^2) (+/-50% Mesozoic dissipation systematic).
    """
    exp_N = -(2.0 + eta_I)  # e.g. -1.811 for BM3 Earth, 0.0 for ideal-gas Earth
    if abs(exp_N) < 1e-6:
        return np.zeros((len(t_arr), len(dG_arr)))
    N0 = 365.25
    t1, y1, s1 = 70.0, 372.0, 3.0
    t2, y2, s2 = 250.0, 395.0, 8.0
    r_mu, r_sig = 9.6, 2.0

    kappas = np.linspace(0.2, 2.5, 47) if two_rate else np.array([1.0])
    n_t, n_g = len(t_arr), len(dG_arr)
    ratio = (1.0 + dG_arr)[None, :] ** exp_N          # (1, n_g)
    if tidal_mode == "ctl":
        p_tide = 5.0 + 5.0 * eta_R - 2.0 * eta_I
    elif tidal_mode == "cq":
        p_tide = 5.0 + 5.0 * eta_R - eta_I
    else:
        raise ValueError(f"Unknown tidal_mode: {tidal_mode}")
    tidal_boost = (1.0 + dG_arr)[None, :] ** p_tide if two_rate else np.ones((1, n_g))
    t_col = t_arr[:, None] / 100.0                     # (n_t, 1)
    t1_c, t2_c = t1 / 100.0, t2 / 100.0
    m1_pre = (t1 > t_arr)[:, None]                     # True if 70 Myr is before step
    m2_pre = (t2 > t_arr)[:, None]                     # True if 250 Myr is before step

    best_chi2 = np.full((n_t, n_g), 1e99)
    for kap in kappas:
        prior_kap = ((kap - 1.0) / f_tide_sig) ** 2 if two_rate else 0.0
        f_pre = tidal_boost * kap
        # Model: y_k(r) = A_k + B_k * r_post
        A1 = np.where(m1_pre, N0 * ratio, N0)
        B1 = np.where(m1_pre, t_col * ratio + f_pre * (t1_c - t_col), t1_c)
        A2 = np.where(m2_pre, N0 * ratio, N0)
        B2 = np.where(m2_pre, t_col * ratio + f_pre * (t2_c - t_col), t2_c)
        # Quadratic in r: (y1-A1-B1*r)^2/s1^2 + (y2-A2-B2*r)^2/s2^2 + (r-r_mu)^2/r_sig^2
        inv1, inv2, invr = 1.0 / s1**2, 1.0 / s2**2, 1.0 / r_sig**2
        qA = B1**2 * inv1 + B2**2 * inv2 + invr
        qB = B1 * (y1 - A1) * inv1 + B2 * (y2 - A2) * inv2 + r_mu * invr
        r_star = np.maximum(0.0, qB / qA)  # physical tidal dissipation >= 0
        c2 = (((y1 - (A1 + B1 * r_star)) / s1) ** 2
              + ((y2 - (A2 + B2 * r_star)) / s2) ** 2
              + ((r_star - r_mu) / r_sig) ** 2
              + prior_kap)
        best_chi2 = np.minimum(best_chi2, c2)
    return best_chi2


class PaleoclimateLikelihood:
    """1D diffusive Budyko-Sellers EBM + Judd et al. (2024) PhanDA GMST & CO2."""
    def __init__(self, A_cal: float | None = None):
        self.phanda = pd.read_csv(DATA / "PhanDA_GMSTandCO2_percentiles.csv")
        self.B = 2.09
        self.D = 0.649
        self.S0 = 1361.0
        self.aw, self.ai = 0.30, 0.62
        self.Ts, self.dTs = -10.0, 2.0
        self.N = 120
        if A_cal is None:
            self.A = float(opt.brentq(lambda a: self._solve_ebm(1.0, 280.0, a, 14.0)[0] - 14.0, 190.0, 230.0, xtol=1e-5))
        else:
            self.A = float(A_cal)
        # Precompute 2D lookup table (S_ratio in [0.55, 1.25], CO2 in [200, 1400] ppm)
        self.s_grid = np.linspace(0.55, 1.25, 71)
        self.c_grid = np.array([200.0, 300.0, 500.0, 750.0, 1000.0, 1300.0])
        self.T_warm = np.zeros((len(self.c_grid), len(self.s_grid)))
        self.ice_after = np.zeros((len(self.c_grid), len(self.s_grid)))
        for ic, co2 in enumerate(self.c_grid):
            t0, _ = self._solve_ebm(1.0, co2, self.A, 22.0)
            for js, sr in enumerate(self.s_grid):
                T_m, ice_f = self._solve_ebm(sr, co2, self.A, t0)
                self.T_warm[ic, js] = T_m
                self.ice_after[ic, js] = ice_f

    def _solve_ebm(self, S_ratio: float, co2_ppm: float, A: float, T_init: float):
        N = self.N
        dx = 1.0 / N
        x = (np.arange(N) + 0.5) * dx
        xe = np.linspace(0.0, 1.0, N + 1)
        s = 1.0 - 0.241 * (3.0 * x**2 - 1.0)
        s /= np.mean(s)
        Q = 0.25 * self.S0
        dF = 5.35 * math.log(co2_ppm / 280.0)
        k = self.D * (1.0 - xe**2) / dx
        k[0] = 0.0
        dt = 0.25
        ab = np.zeros((3, N))
        ab[0, 1:] = -k[1:-1] / dx
        ab[1, :] = (1.0 / dt + self.B) + (k[:-1] + k[1:]) / dx
        ab[2, :-1] = -k[1:-1] / dx
        T = np.full(N, T_init, dtype=float)
        for _ in range(3000):
            al = 0.5 * (self.aw + self.ai) + 0.5 * (self.aw - self.ai) * np.tanh(np.clip((T - self.Ts) / self.dTs, -40.0, 40.0))
            rhs = T / dt + Q * S_ratio * s * (1.0 - al) - A + dF
            Tn = la.solve_banded((1, 1), ab, rhs)
            if np.max(np.abs(Tn - T)) < 1e-7:
                T = Tn
                break
            T = 0.5 * T + 0.5 * Tn
        return float(np.mean(T)), float(np.mean(T < self.Ts))

    def _interp_ebm(self, S_ratio: np.ndarray, co2_ppm: float):
        # Bilinear interp in (co2, S_ratio)
        ic = int(np.searchsorted(self.c_grid, co2_ppm) - 1)
        ic = max(0, min(len(self.c_grid) - 2, ic))
        w = (co2_ppm - self.c_grid[ic]) / (self.c_grid[ic + 1] - self.c_grid[ic])
        Tw = (1 - w) * np.interp(S_ratio, self.s_grid, self.T_warm[ic]) + w * np.interp(S_ratio, self.s_grid, self.T_warm[ic + 1])
        ice = (1 - w) * np.interp(S_ratio, self.s_grid, self.ice_after[ic]) + w * np.interp(S_ratio, self.s_grid, self.ice_after[ic + 1])
        return Tw, ice

    def eval_grid(self, dG_arr: np.ndarray, t_arr: np.ndarray, n_sun: float = 5.6,
                  sigma_sys_K: float = 5.0):
        """Compare EBM step dT = T(post) - T(pre) vs PhanDA stage-to-stage dT across t_t.

        Uses PhanDA GMST_50 and symmetric half-width (GMST_84 - GMST_16)/2.
        """
        df = self.phanda.sort_values("AverageAge")
        ages = df["AverageAge"].values
        gmst = df["GMST_50"].values
        sig = 0.5 * (df["GMST_84"].values - df["GMST_16"].values)
        co2 = df["CO2_50"].values

        n_t, n_g = len(t_arr), len(dG_arr)
        chi2 = np.zeros((n_t, n_g))
        snowball = np.zeros((n_t, n_g), dtype=bool)
        runaway = np.zeros((n_t, n_g), dtype=bool)
        S_rat = (1.0 + dG_arr) ** (-(n_sun + 2.0))
        # Clip S_rat to lookup table [0.55, 1.25] (conservative against excluding large negative dG
        # such as MP21, where S_rat=1.88 at n=4.0 and 2.23 at n=5.6 would enter runaway greenhouse).
        S_rat_clip = np.clip(S_rat, self.s_grid[0], self.s_grid[-1])
        for i, t in enumerate(t_arr):
            # Smoothly compare stage-to-stage GMST across a +/- 6 Myr window centered on t
            # (eliminating discontinuous stage-boundary jumps while tracking real PhanDA curve!)
            dt_win = 6.0
            gm_post = float(np.interp(max(0.0, t - dt_win), ages, gmst))
            gm_pre = float(np.interp(min(ages[-1], t + dt_win), ages, gmst))
            sg_post = float(np.interp(max(0.0, t - dt_win), ages, sig))
            sg_pre = float(np.interp(min(ages[-1], t + dt_win), ages, sig))
            dT_obs = gm_post - gm_pre
            s_tot = math.sqrt(sg_post**2 + sg_pre**2 + sigma_sys_K**2)
            co2_t = float(np.clip(np.interp(t, ages, co2), 200.0, 1300.0))
            T_pre, _ = self._interp_ebm(np.array([1.0]), co2_t)
            T_post, ice_post = self._interp_ebm(S_rat_clip, co2_t)
            dT_pred = T_post - float(T_pre[0])
            snowball[i] = (ice_post > 0.99) | (S_rat < self.s_grid[0])
            runaway[i] = S_rat > self.s_grid[-1]
            chi2[i] = ((dT_pred - dT_obs) / s_tot) ** 2
        return chi2, snowball, runaway


# ==============================================================================
# Helper: Contour / Tension-Region Statistics
# ==============================================================================
def summarize_surface(name: str, dG_arr: np.ndarray, t_arr: np.ndarray,
                      chi2_tot: np.ndarray, H0_dl: np.ndarray,
                      H0_solve_thresh: float = 68.4, H0_partial_thresh: float = 70.0,
                      c2_parts: dict | None = None):
    c2_gr_idx = int(np.argmin(np.abs(dG_arr)))
    c2_gr_min = float(np.min(chi2_tot[:, c2_gr_idx]))
    flat_min = int(np.argmin(chi2_tot))
    it_m, ig_m = np.unravel_index(flat_min, chi2_tot.shape)
    c2_min = float(chi2_tot[it_m, ig_m])
    # Tension-solving mask: local DL H0 brought down to <= 68.4 (resolving >82% of 73.04-67.4 tension)
    # Wait: also report <= 69.5 (partial, ~63% resolved) and <= 68.4 (full, ~82% resolved)!
    mask_full = H0_dl <= H0_solve_thresh
    mask_part = H0_dl <= H0_partial_thresh

    def min_in_mask(mask):
        if not np.any(mask):
            return None
        masked = np.where(mask, chi2_tot, np.inf)
        idx = int(np.argmin(masked))
        ii, jj = np.unravel_index(idx, chi2_tot.shape)
        c2_v = float(chi2_tot[ii, jj])
        parts = {k: float(v[ii, jj] - v[ii, c2_gr_idx]) for k, v in c2_parts.items()} if c2_parts else {}
        dchi2_excl_h0 = float(sum(val for k, val in parts.items() if k != "H0")) if parts else float("nan")
        return {
            "dG": float(dG_arr[jj]), "t_Myr": float(t_arr[ii]),
            "H0_DL": float(H0_dl[ii, jj]),
            "chi2": c2_v,
            "dchi2_vs_GR": float(c2_v - c2_gr_min),
            "dchi2_excl_H0": dchi2_excl_h0,
            "dchi2_vs_min": float(c2_v - c2_min),
            "sigma_vs_GR": float(math.sqrt(max(0.0, c2_v - c2_gr_min))),
            "sigma_excl_H0": float(math.sqrt(max(0.0, dchi2_excl_h0))) if math.isfinite(dchi2_excl_h0) else float("nan"),
            "sigma_vs_min": float(math.sqrt(max(0.0, c2_v - c2_min))),
            "parts_dchi2_vs_GR": parts,
        }

    return {
        "name": name,
        "chi2_GR": c2_gr_min,
        "chi2_min": c2_min,
        "best_dG": float(dG_arr[ig_m]),
        "best_t_Myr": float(t_arr[it_m]),
        "best_H0_DL": float(H0_dl[it_m, ig_m]),
        "dchi2_min_vs_GR": float(c2_min - c2_gr_min),
        "full_solve_H0le68.4": min_in_mask(mask_full),
        "partial_solve_H0le70.0": min_in_mask(mask_part),
    }


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    print("Loading exact-covariance caches & building models...")
    dl = DistanceLadder()
    rd = RedDwarfLikelihood()
    ebm = PaleoclimateLikelihood()
    print(f"  EBM A_cal={ebm.A:.4f}; RD mass-indep spread={rd.mass_indep_max_spread:.5f}, "
          f"rec_max_err={rd.rec_max_err:.5f}, OOS extrap [0.13..0.18] med={rd.oos_extrap_med_err:.5f} max={rd.oos_extrap_max_err:.5f}")

    # 1. Exact reproduction checks of prior papers
    print("\n=== 1. Exact Literature Reproduction Checks ===")
    repro = {}
    c2_r22_0, H0_r22_0, sH0_r22_0, _ = dl.eval_r22(0.0, 73.0, 1.46, 4.66)
    repro["R22_baseline"] = {"chi2": c2_r22_0, "H0": H0_r22_0, "sH0": sH0_r22_0}
    print(f"  R22 baseline: chi2={c2_r22_0:.4f} (2612.12937: 3552.76), H0={H0_r22_0:.4f}+/-{sH0_r22_0:.4f} (73.04+/-1.01)")
    # Red-dwarf exact benchmarks
    for tag, lb, dg, exp_q, exp_noJ in [("EGSM", 73, 0.04, 9.5208, 4.9096), ("OGSM", 130, 0.11, 16.4116, 3.9561)]:
        c0, _, _ = rd.eval_exact_benchmark(lb, 0.0)
        cb, _, nf0 = rd.eval_exact_benchmark(lb, dg)
        c0_nJ, _, _ = rd.eval_exact_benchmark(lb, 0.0, exclude={"J2343+29"})
        cb_nJ, _, _ = rd.eval_exact_benchmark(lb, dg, exclude={"J2343+29"})
        c0_r1, _, _ = rd.eval_exact_benchmark(lb, 0.0, r_scale=0.99)
        cb_r1, _, _ = rd.eval_exact_benchmark(lb, dg, r_scale=0.99)
        repro[f"RD_{tag}"] = {
            "q_all8": cb - c0, "q_noJ2343": cb_nJ - c0_nJ, "q_minus1pctR": cb_r1 - c0_r1,
            "n_fspot0": nf0,
        }
        print(f"  RD {tag} ({lb}Myr, +{dg:.2f}): q={cb-c0:.4f} (exp {exp_q}), noJ={cb_nJ-c0_nJ:.4f} (exp {exp_noJ}), -1%R={cb_r1-c0_r1:.4f}, n_f0={nf0}")

    # Intra-calibrator R22 step check (reproducing Ruchika+24 2306.05450)
    r22d = dl.r22
    i_3175 = int(np.argmin(np.abs(r22d["cal_step_mu_t"] - 31.75)))
    repro["R22_cal_step_at_31.75"] = {
        "mu_t": float(r22d["cal_step_mu_t"][i_3175]),
        "d_Mpc": float(r22d["cal_step_d_Mpc"][i_3175]),
        "t_Myr": float(r22d["cal_step_t_Myr"][i_3175]),
        "n_cal_ge": int(r22d["cal_step_n_ge"][i_3175]),
        "dM_cal": float(r22d["cal_step_dM"][i_3175]),
        "sdM_cal": float(r22d["cal_step_sdM"][i_3175]),
        "dchi2": float(r22d["cal_step_dchi2"][i_3175]),
    }
    i_max = int(np.argmax(r22d["cal_step_dchi2"]))
    repro["R22_cal_step_max"] = {
        "mu_t": float(r22d["cal_step_mu_t"][i_max]),
        "d_Mpc": float(r22d["cal_step_d_Mpc"][i_max]),
        "t_Myr": float(r22d["cal_step_t_Myr"][i_max]),
        "dM_cal": float(r22d["cal_step_dM"][i_max]),
        "sdM_cal": float(r22d["cal_step_sdM"][i_max]),
        "dchi2": float(r22d["cal_step_dchi2"][i_max]),
    }
    print(f"  R22 cal-step @31.75: dM={repro['R22_cal_step_at_31.75']['dM_cal']:+.4f}+/-{repro['R22_cal_step_at_31.75']['sdM_cal']:.4f}, dchi2={repro['R22_cal_step_at_31.75']['dchi2']:.2f} (Ruchika+24: M_B1=-19.32, M'_B2=-19.22)")
    print(f"  R22 cal-step MAX @mu={repro['R22_cal_step_max']['mu_t']:.3f} ({repro['R22_cal_step_max']['t_Myr']:.1f} Myr): dM={repro['R22_cal_step_max']['dM_cal']:+.4f}+/-{repro['R22_cal_step_max']['sdM_cal']:.4f}, dchi2={repro['R22_cal_step_max']['dchi2']:.2f}")

    # Pantheon+ 1657 step check (reproducing 2612.12937 Table 2)
    pp = dl.pp
    i_pmax = int(np.argmax(pp["rel_step_dchi2_333"]))
    repro["PP1657_step_max"] = {
        "z_t": float(pp["rel_step_zt"][i_pmax]),
        "dchi2": float(pp["rel_step_dchi2_333"][i_pmax]),
        "H0": float(pp["rel_step_H0_333"][i_pmax]),
        "A_mag": float(pp["rel_step_A_333"][i_pmax]),
    }
    print(f"  PP1657 step MAX @z_t={repro['PP1657_step_max']['z_t']:.5f}: dchi2={repro['PP1657_step_max']['dchi2']:.2f} (exp 11.33), H0={repro['PP1657_step_max']['H0']:.2f} (exp 68.58), A={repro['PP1657_step_max']['A_mag']:+.4f} (exp -0.157)")

    # 2. Build primary high-resolution 2D grid (n_dG=161, n_t=113)
    # Primary domain: dG in [-0.12, +0.20] (step 0.002), t_t in [25, 305] Myr (step 2.5 Myr; above NGC 4258 at 24.7 Myr!)
    dG_grid = np.linspace(-0.12, 0.20, 161)
    t_grid = np.linspace(25.0, 305.0, 113)
    # Check exact benchmark indices
    i73 = int(np.argmin(np.abs(t_grid - 73.0)))
    i130 = int(np.argmin(np.abs(t_grid - 130.0)))
    i145 = int(np.argmin(np.abs(t_grid - 145.0)))
    i182 = int(np.argmin(np.abs(t_grid - 182.5)))
    ig0 = int(np.argmin(np.abs(dG_grid)))
    ig04 = int(np.argmin(np.abs(dG_grid - 0.04)))
    ig05 = int(np.argmin(np.abs(dG_grid - 0.05)))
    ig11 = int(np.argmin(np.abs(dG_grid - 0.11)))
    igm10 = int(np.argmin(np.abs(dG_grid + 0.10)))

    # Precompute common non-DL components
    c2_rd_8 = rd.eval_grid(dG_grid, t_grid)
    c2_rd_7 = rd.eval_grid(dG_grid, t_grid, exclude={"J2343+29"})
    c2_rd_7_r1 = rd.eval_grid(dG_grid, t_grid, r_scale=0.99, exclude={"J2343+29"})
    c2_sol = {n: chi2_solar_grid(dG_grid, t_grid, n_sun=n, sigma_helio=0.30)[0] for n in [4.0, 5.6, 7.0]}
    c2_sol_nom = {n: chi2_solar_grid(dG_grid, t_grid, n_sun=n, sigma_helio=0.12)[0] for n in [4.0, 5.6, 7.0]}
    c2_geo_bm3 = chi2_geochron_grid(dG_grid, t_grid, eta_I=-0.189, eta_R=-0.069, two_rate=True, f_tide_sig=0.50, tidal_mode="ctl")
    c2_geo_bm3_cq = chi2_geochron_grid(dG_grid, t_grid, eta_I=-0.189, eta_R=-0.069, two_rate=True, f_tide_sig=0.50, tidal_mode="cq")
    c2_geo_soft = chi2_geochron_grid(dG_grid, t_grid, eta_I=-0.227, eta_R=-0.084, two_rate=True, f_tide_sig=0.50, tidal_mode="ctl")
    c2_geo_rig = chi2_geochron_grid(dG_grid, t_grid, eta_I=0.0, eta_R=0.0, two_rate=True, f_tide_sig=0.50, tidal_mode="ctl")
    c2_clim = {n: ebm.eval_grid(dG_grid, t_grid, n_sun=n, sigma_sys_K=5.0) for n in [4.0, 5.6, 7.0]}
    c2_clim_10 = {n: ebm.eval_grid(dG_grid, t_grid, n_sun=n, sigma_sys_K=10.0) for n in [4.0, 5.6, 7.0]}

    # 3. Evaluate the full model-variant matrix!
    print("\n=== 2. Unified Joint Likelihood Model Matrix ===")
    summaries = []
    # Also save primary 2D surfaces for plotting & CSV contours
    saved_surfaces = {}

    variants = [
        # (name, dl_type, beta_sn, beta_cep, n_sun, cmb_mode, rd_key, sol_sig, use_geo, use_clim, geo_eta)
        ("V1_Core_R22_WL_B4_n5.6",       "r22",    1.46, 4.66, 5.6, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V2_Core_R22_WL_B4_n4.0",       "r22",    1.46, 4.66, 4.0, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V3_Core_R22_WL_B4_n7.0",       "r22",    1.46, 4.66, 7.0, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V4_Core_R22_WL_B0_n5.6",       "r22",    1.46, 0.66, 5.6, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V5_Core_R22_WL_B0_n4.0",       "r22",    1.46, 0.66, 4.0, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V6_Core_R22_Ch_B0_n5.6",       "r22",   -1.50, 0.66, 5.6, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V7_Core_R22_Ch_B4_n5.6",       "r22",   -1.50, 4.66, 5.6, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V8_Full_R22_WL_B4_n5.6",       "r22",    1.46, 4.66, 5.6, "P20_DESI_BBN",    "8",    0.30, True,  True,  -0.189),
        ("V9_Full_R22_WL_B4_n4.0",       "r22",    1.46, 4.66, 4.0, "P20_DESI_BBN",    "8",    0.30, True,  True,  -0.189),
        ("V10_Full_PP1657_WL_B4_n5.6",   "pp_rel", 1.46, 4.66, 5.6, "P20_DESI_BBN",    "8",    0.30, True,  True,  -0.189),
        ("V11_Core_PP1657_WL_B4_n4.0",   "pp_rel", 1.46, 4.66, 4.0, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V12_Core_PPno62_WL_B4_n4.0",   "pp_no62",1.46, 4.66, 4.0, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V13_Core_R22_WL_B4_n4.0_noBBN","r22",    1.46, 4.66, 4.0, "P20_DESI",        "8",    0.30, False, False, -0.189),
        ("V14_Stress_noJ_m1R_n4_decG",   "r22",    1.46, 4.66, 4.0, "decoupled_P18",   "7r1",  0.30, False, False, -0.189),
        ("V15_Stress_noJ_n4_decG_B4",    "r22",    1.46, 4.66, 4.0, "decoupled_P18",   "7",    0.30, False, False, -0.189),
        ("V16_Stress_noJ_n5.6_decG_B4",  "r22",    1.46, 4.66, 5.6, "decoupled_P18",   "7",    0.30, False, False, -0.189),
        ("V17_Stress_noJ_m1R_n4_CMB25",  "r22",    1.46, 4.66, 4.0, "decoupled_CMB25", "7r1",  0.30, False, False, -0.189),
        ("V18_Full_noJ_m1R_n4_B4",       "r22",    1.46, 4.66, 4.0, "P20_DESI_BBN",    "7r1",  0.30, True,  True,  -0.227),
        ("V19_Core_R22_WL_B4_n4_nomSol", "r22",    1.46, 4.66, 4.0, "P20_DESI_BBN",    "8",    0.12, False, False, -0.189),
        ("V20_Core_R22_WL_B4_n5.6_decG", "r22",    1.46, 4.66, 5.6, "decoupled_P18",   "8",    0.30, False, False, -0.189),
        ("V21_NoEarth_PP1701_WL_B4_n4",  "pp_all", 1.46, 4.66, 4.0, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V22_NoEarth_R22_WL_B4_n4_cH0", "r22",    1.46, 4.66, 4.0, "P20_DESI_BBN",    "8",    0.30, False, False, -0.189),
        ("V23_Full_R22_WL_B4_n4_sC10",   "r22",    1.46, 4.66, 4.0, "P20_DESI_BBN",    "8",    0.30, True,  True,  -0.189),
    ]

    for (name, dl_t, bsn, bcep, nsun, cmb_m, rd_k, ssig, ugeo, uclim, geta) in variants:
        if dl_t == "r22":
            c2_dl, H0_dl, _, vg = dl.eval_r22_grid(dG_grid, t_grid, bsn, bcep)
        elif dl_t == "pp_rel":
            c2_dl, H0_dl, _, vg = dl.eval_pp_grid("rel", dG_grid, t_grid, bsn, bcep, om_mode="free")
        elif dl_t == "pp_no62":
            c2_dl, H0_dl, _, vg = dl.eval_pp_grid("no62", dG_grid, t_grid, bsn, bcep, om_mode="free")
        elif dl_t == "pp_all":
            c2_dl, H0_dl, _, vg = dl.eval_pp_grid("all", dG_grid, t_grid, bsn, bcep, om_mode="free")
        c2_rd = {"8": c2_rd_8, "7": c2_rd_7, "7r1": c2_rd_7_r1}[rd_k]
        c2_s = c2_sol[nsun] if ssig == 0.30 else c2_sol_nom[nsun]
        c2_cmb, c2_lam, c2_H0 = chi2_cmb_bao_grid(dG_grid, H0_dl, vg, mode=cmb_m)
        parts = {"DL": c2_dl, "RD": c2_rd, "Solar": c2_s, "CMB_G": c2_lam, "H0": c2_H0}
        c2_tot = c2_dl + c2_rd + c2_s + c2_cmb
        if ugeo:
            cg = c2_geo_soft if geta < -0.20 else (c2_geo_rig if abs(geta) < 1e-6 else c2_geo_bm3)
            parts["Geo"] = cg
            c2_tot = c2_tot + cg
        if uclim:
            cc = c2_clim_10[nsun][0] if "sC10" in name else c2_clim[nsun][0]
            parts["Clim"] = cc
            c2_tot = c2_tot + cc
        s = summarize_surface(name, dG_grid, t_grid, c2_tot, H0_dl, c2_parts=parts)
        summaries.append(s)
        if name in ("V1_Core_R22_WL_B4_n5.6", "V2_Core_R22_WL_B4_n4.0", "V8_Full_R22_WL_B4_n5.6",
                    "V9_Full_R22_WL_B4_n4.0", "V14_Stress_noJ_m1R_n4_decG", "V10_Full_PP1657_WL_B4_n5.6",
                    "V6_Core_R22_Ch_B0_n5.6", "V4_Core_R22_WL_B0_n5.6"):
            saved_surfaces[name] = {
                "chi2": c2_tot, "H0_dl": H0_dl, "parts": parts,
                "snowball": c2_clim[nsun][1],
            }
        fs_txt = (f"dG={s['full_solve_H0le68.4']['dG']:+.3f}@{s['full_solve_H0le68.4']['t_Myr']:.0f}Myr "
                  f"dchi2={s['full_solve_H0le68.4']['dchi2_vs_GR']:+.2f} "
                  f"exclH0={s['full_solve_H0le68.4']['dchi2_excl_H0']:+.2f}({s['full_solve_H0le68.4']['sigma_excl_H0']:.2f}sig)"
                  if s["full_solve_H0le68.4"] else "NONE")
        print(f"  {name:30s} | best dG={s['best_dG']:+.3f}@{s['best_t_Myr']:5.1f} H0={s['best_H0_DL']:.2f} dchi2={s['dchi2_min_vs_GR']:+6.2f} | solve(<=68.4): {fs_txt}")

    # 4. Specific Benchmark Table (EGSM, OGSM, GSM-130, MP21, PP-step)
    print("\n=== 3. Specific Benchmark Breakdown (dchi2 relative to GR dG=0 at same t_t) ===")
    bench_defs = [
        ("EGSM (+4%, 73 Myr, WL, B=4)",        0.04,  73.0,  1.46, 4.66),
        ("EGSM (+4%, 73 Myr, WL, B=0)",        0.04,  73.0,  1.46, 0.66),
        ("OGSM (+11%, 130 Myr, WL, B=4)",      0.11, 130.0,  1.46, 4.66),
        ("OGSM (+11%, 130 Myr, WL, B=0)",      0.11, 130.0,  1.46, 0.66),
        ("GSM-130 (+5%, 130 Myr, WL, B=4)",    0.05, 130.0,  1.46, 4.66),
        ("MP21 (-10%, 145 Myr, Ch, B=0)",     -0.10, 145.0, -1.50, 0.66),
        ("PP-step (+10%, 182 Myr, WL, B=4)",   0.10, 182.5,  1.46, 4.66),
    ]
    bench_table = []
    for bname, dg, tt, bsn, bcep in bench_defs:
        it = int(np.argmin(np.abs(t_grid - tt)))
        ig = int(np.argmin(np.abs(dG_grid - dg)))
        c_dl, H_dl, sH_dl, _ = dl.eval_r22(dg, tt, bsn, bcep)
        c_dl0, _, _, _ = dl.eval_r22(0.0, tt, bsn, bcep)
        c_pp_g, H_pp_g, _, vg_pp = dl.eval_pp_grid("rel", np.array([0.0, dg]), np.array([tt]), bsn, bcep)
        d_dl = c_dl - c_dl0
        d_pp = float(c_pp_g[0, 1] - c_pp_g[0, 0])
        d_rd8 = float(c2_rd_8[it, ig] - c2_rd_8[it, ig0])
        d_rd7 = float(c2_rd_7[it, ig] - c2_rd_7[it, ig0])
        d_rd7r = float(c2_rd_7_r1[it, ig] - c2_rd_7_r1[it, ig0])
        d_s4 = float(c2_sol[4.0][it, ig])
        d_s56 = float(c2_sol[5.6][it, ig])
        d_s7 = float(c2_sol[7.0][it, ig])
        c_cmb, c_lam, c_h0 = chi2_cmb_bao_grid(np.array([dg]), np.array([[H_dl]]), float(dl.r22["var_g0"]), "P20_DESI_BBN")
        c_cmb0, c_lam0, c_h00 = chi2_cmb_bao_grid(np.array([0.0]), np.array([[73.0428]]), float(dl.r22["var_g0"]), "P20_DESI_BBN")
        d_lam = float(c_lam[0, 0] - c_lam0[0, 0])
        d_h0 = float(c_h0[0, 0] - c_h00[0, 0])
        d_geo = float(c2_geo_bm3[it, ig] - c2_geo_bm3[it, ig0])
        d_geo_cq = float(c2_geo_bm3_cq[it, ig] - c2_geo_bm3_cq[it, ig0])
        d_cl4 = float(c2_clim[4.0][0][it, ig] - c2_clim[4.0][0][it, ig0])
        d_cl56 = float(c2_clim[5.6][0][it, ig] - c2_clim[5.6][0][it, ig0])
        sb4 = bool(c2_clim[4.0][1][it, ig])
        sb56 = bool(c2_clim[5.6][1][it, ig])
        rg4 = bool(c2_clim[4.0][2][it, ig])
        rg56 = bool(c2_clim[5.6][2][it, ig])
        d_core_56 = d_dl + d_rd8 + d_s56 + d_lam + d_h0
        d_core_4 = d_dl + d_rd8 + d_s4 + d_lam + d_h0
        d_core_56_ex = d_dl + d_rd8 + d_s56 + d_lam
        d_core_4_ex = d_dl + d_rd8 + d_s4 + d_lam
        d_full_56 = d_core_56 + d_geo + d_cl56
        d_full_4 = d_core_4 + d_geo + d_cl4
        d_full_56_ex = d_core_56_ex + d_geo + d_cl56
        d_full_4_ex = d_core_4_ex + d_geo + d_cl4
        row = {
            "benchmark": bname, "dG": dg, "t_Myr": tt, "H0_R22": H_dl, "H0_PP": float(H_pp_g[0, 1]),
            "d_R22": d_dl, "d_PP1657": d_pp, "d_RD8": d_rd8, "d_RD7": d_rd7, "d_RD7_m1R": d_rd7r,
            "d_Solar_n4": d_s4, "d_Solar_n5.6": d_s56, "d_Solar_n7": d_s7,
            "d_CMB_G": d_lam, "d_H0": d_h0, "d_Geo_BM3": d_geo, "d_Geo_BM3_CQ": d_geo_cq,
            "d_Clim_n4": d_cl4, "d_Clim_n5.6": d_cl56, "SB_n4": sb4, "SB_n5.6": sb56,
            "S_rat_clipped_hi_n4": rg4, "S_rat_clipped_hi_n5.6": rg56,
            "d_Core_n5.6": d_core_56, "d_Core_n4": d_core_4,
            "d_Core_n5.6_exclH0": d_core_56_ex, "d_Core_n4_exclH0": d_core_4_ex,
            "d_Full_n5.6": d_full_56, "d_Full_n4": d_full_4,
            "d_Full_n5.6_exclH0": d_full_56_ex, "d_Full_n4_exclH0": d_full_4_ex,
            "sigma_Core_n5.6_exclH0": math.sqrt(max(0.0, d_core_56_ex)),
            "sigma_Core_n4_exclH0": math.sqrt(max(0.0, d_core_4_ex)),
            "sigma_Full_n5.6_exclH0": math.sqrt(max(0.0, d_full_56_ex)),
            "sigma_Full_n4_exclH0": math.sqrt(max(0.0, d_full_4_ex)),
            "sigma_Core_n5.6": math.sqrt(max(0.0, d_core_56)),
            "sigma_Core_n4": math.sqrt(max(0.0, d_core_4)),
            "sigma_Full_n5.6": math.sqrt(max(0.0, d_full_56)),
            "sigma_Full_n4": math.sqrt(max(0.0, d_full_4)),
        }
        bench_table.append(row)
        print(f"  {bname:33s}: H0={H_dl:5.2f} | DL={d_dl:+5.2f} PP={d_pp:+5.2f} RD8={d_rd8:+5.2f} S4/5.6={d_s4:+5.2f}/{d_s56:+5.2f} CMB={d_lam:+5.2f} H0p={d_h0:+6.2f} Geo={d_geo:+5.2f} Cl5.6={d_cl56:+6.2f} | C5.6ex={d_core_56_ex:+6.2f} C4ex={d_core_4_ex:+6.2f} | C5.6={d_core_56:+6.2f} F5.6={d_full_56:+6.2f}")

    # 5. Continuous beta_SN sweep (fixing B=4 and B=0, finding required dG & min joint dchi2)
    print("\n=== 4. Continuous beta_SN Sweep (min joint dchi2 inside H0<=68.4) ===")
    bsn_grid = np.array([-2.0, -1.5, -1.0, 0.0, 0.5, 1.0, 1.46, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0])
    bsn_sweep = []
    for bcep in [4.66, 0.66]:
        for bsn in bsn_grid:
            c2_dl, H0_dl, _, vg = dl.eval_r22_grid(dG_grid, t_grid, float(bsn), bcep)
            c2_cmb, c2_lam, c2_h0 = chi2_cmb_bao_grid(dG_grid, H0_dl, vg, "P20_DESI_BBN")
            c2_core = c2_dl + c2_rd_8 + c2_sol[5.6] + c2_cmb
            c2_core4 = c2_dl + c2_rd_8 + c2_sol[4.0] + c2_cmb
            c2_full4 = c2_core4 + c2_geo_bm3 + c2_clim[4.0][0]
            s56 = summarize_surface(f"bcep={bcep}_bsn={bsn}", dG_grid, t_grid, c2_core, H0_dl)
            s4 = summarize_surface(f"bcep={bcep}_bsn={bsn}_n4", dG_grid, t_grid, c2_core4, H0_dl)
            sf4 = summarize_surface(f"bcep={bcep}_bsn={bsn}_f4", dG_grid, t_grid, c2_full4, H0_dl)
            bsn_sweep.append({
                "beta_Cep": bcep, "beta_SN": float(bsn),
                "core_n5.6_solve": s56["full_solve_H0le68.4"],
                "core_n4_solve": s4["full_solve_H0le68.4"],
                "full_n4_solve": sf4["full_solve_H0le68.4"],
                "core_n4_best": {"dG": s4["best_dG"], "t_Myr": s4["best_t_Myr"], "H0": s4["best_H0_DL"], "dchi2": s4["dchi2_min_vs_GR"]},
            })
            v4 = s4["full_solve_H0le68.4"]
            v56 = s56["full_solve_H0le68.4"]
            s_v4_txt = f"dG={v4['dG']:+.3f}@{v4['t_Myr']:.0f} dchi2={v4['dchi2_vs_GR']:+6.2f}" if v4 else "NONE"
            s_v56_txt = f"dchi2={v56['dchi2_vs_GR']:+6.2f}" if v56 else "NONE"
            print(f"  B_cep={bcep:.2f} b_SN={bsn:+5.2f} | Core(n4) solve: {s_v4_txt:30s} | Core(n5.6): {s_v56_txt}")

    # 6. Check Red-Dwarf non-Wilks parametric bootstrap convergence
    print("\n=== 5. Red-Dwarf Parametric Bootstrap Convergence ===")
    boot_results = []
    for n_b in [1000, 2000, 4000]:
        b_e = rd.bootstrap_benchmark(73, 0.04, n_boot=n_b, seed=20261225)
        b_o = rd.bootstrap_benchmark(130, 0.11, n_boot=n_b, seed=20261226)
        b_en = rd.bootstrap_benchmark(73, 0.04, n_boot=n_b, seed=20261227, exclude={"J2343+29"})
        b_on = rd.bootstrap_benchmark(130, 0.11, n_boot=n_b, seed=20261228, exclude={"J2343+29"})
        boot_results.extend([b_e, b_o, b_en, b_on])
        print(f"  N={n_b:4d}: EGSM p={b_e['p_plus1']:.4e} ({b_e['sigma_plus1']:.2f}sig, sqrt_q={b_e['sqrt_q']:.2f}) | "
              f"OGSM p={b_o['p_plus1']:.4e} ({b_o['sigma_plus1']:.2f}sig) | "
              f"noJ-E {b_en['sigma_plus1']:.2f}sig | noJ-O {b_on['sigma_plus1']:.2f}sig")

    # 7. Grid-resolution Convergence Check (41x29 -> 81x57 -> 161x113 -> 321x225)
    print("\n=== 6. Grid-Resolution Convergence Check (V2 Core n=4.0 & V8 Full n=5.6) ===")
    conv_rows = []
    for ng, nt in [(41, 29), (81, 57), (161, 113), (321, 225)]:
        dg_c = np.linspace(-0.12, 0.20, ng)
        t_c = np.linspace(25.0, 305.0, nt)
        c2_dl_c, H0_dl_c, _, vg_c = dl.eval_r22_grid(dg_c, t_c, 1.46, 4.66)
        c2_rd_c = rd.eval_grid(dg_c, t_c)
        c2_s4_c = chi2_solar_grid(dg_c, t_c, n_sun=4.0, sigma_helio=0.30)[0]
        c2_s56_c = chi2_solar_grid(dg_c, t_c, n_sun=5.6, sigma_helio=0.30)[0]
        c2_cmb_c, _, _ = chi2_cmb_bao_grid(dg_c, H0_dl_c, vg_c, "P20_DESI_BBN")
        c2_geo_c = chi2_geochron_grid(dg_c, t_c, eta_I=-0.189, eta_R=-0.069, two_rate=True, f_tide_sig=0.50, tidal_mode="ctl")
        c2_cl56_c, _, _ = ebm.eval_grid(dg_c, t_c, n_sun=5.6, sigma_sys_K=5.0)
        s_v2 = summarize_surface("V2", dg_c, t_c, c2_dl_c + c2_rd_c + c2_s4_c + c2_cmb_c, H0_dl_c)
        s_v8 = summarize_surface("V8", dg_c, t_c, c2_dl_c + c2_rd_c + c2_s56_c + c2_cmb_c + c2_geo_c + c2_cl56_c, H0_dl_c)
        row = {
            "n_dG": ng, "n_t": nt,
            "V2_best_dG": s_v2["best_dG"], "V2_best_t": s_v2["best_t_Myr"], "V2_dchi2_min": s_v2["dchi2_min_vs_GR"],
            "V2_solve_dchi2": s_v2["full_solve_H0le68.4"]["dchi2_vs_GR"],
            "V2_solve_dG": s_v2["full_solve_H0le68.4"]["dG"],
            "V2_solve_t": s_v2["full_solve_H0le68.4"]["t_Myr"],
            "V8_solve_dchi2": s_v8["full_solve_H0le68.4"]["dchi2_vs_GR"],
            "V8_solve_dG": s_v8["full_solve_H0le68.4"]["dG"],
            "V8_solve_t": s_v8["full_solve_H0le68.4"]["t_Myr"],
        }
        conv_rows.append(row)
        print(f"  {ng:3d}x{nt:3d}: V2 best=({row['V2_best_dG']:+.4f},{row['V2_best_t']:5.1f}) dchi2={row['V2_dchi2_min']:+6.3f} | "
              f"V2 solve={row['V2_solve_dchi2']:+6.3f} @({row['V2_solve_dG']:+.4f},{row['V2_solve_t']:5.1f}) | "
              f"V8 solve={row['V8_solve_dchi2']:+6.3f} @({row['V8_solve_dG']:+.4f},{row['V8_solve_t']:5.1f})")

    # 8. Also check H0_ref = 73.04 vs 67.4 for z->d_L map AND check t_t down to 10 Myr (crossing NGC 4258 at 24.7 Myr!)
    t_ext = np.linspace(10.0, 305.0, 119)
    c2_dl_e, H0_dl_e, _, vg_e = dl.eval_r22_grid(dG_grid, t_ext, 1.46, 4.66, H0_ref=67.4)
    c2_rd_e = rd.eval_grid(dG_grid, t_ext)
    c2_s4_e = chi2_solar_grid(dG_grid, t_ext, n_sun=4.0, sigma_helio=0.30)[0]
    c2_cmb_e, _, _ = chi2_cmb_bao_grid(dG_grid, H0_dl_e, vg_e, "P20_DESI_BBN")
    s_ext = summarize_surface("V2_ext_10_305Myr", dG_grid, t_ext, c2_dl_e + c2_rd_e + c2_s4_e + c2_cmb_e, H0_dl_e)
    c2_dl_73, H0_dl_73, _, vg_73 = dl.eval_r22_grid(dG_grid, t_grid, 1.46, 4.66, H0_ref=73.04)
    c2_cmb_73, _, _ = chi2_cmb_bao_grid(dG_grid, H0_dl_73, vg_73, "P20_DESI_BBN")
    s_h73 = summarize_surface("V2_H0ref73", dG_grid, t_grid, c2_dl_73 + c2_rd_8 + c2_sol[4.0] + c2_cmb_73, H0_dl_73)
    print(f"\n=== 7. Extension & Mapping Checks ===")
    print(f"  t_t in [10,305] Myr (incl. NGC 4258): V2 solve={s_ext['full_solve_H0le68.4']['dchi2_vs_GR']:+.2f} @({s_ext['full_solve_H0le68.4']['dG']:+.3f},{s_ext['full_solve_H0le68.4']['t_Myr']:.1f})")
    print(f"  H0_ref=73.04 map:                     V2 solve={s_h73['full_solve_H0le68.4']['dchi2_vs_GR']:+.2f} @({s_h73['full_solve_H0le68.4']['dG']:+.3f},{s_h73['full_solve_H0le68.4']['t_Myr']:.1f})")

    # 9. Save JSON results + compact contour CSV + NPZ for plotting
    payload = {
        "reproduction": repro,
        "rd_model_validation": {
            "rec_max_err": rd.rec_max_err,
            "rec_med_err": rd.rec_med_err,
            "oos_extrap_max_err_0.13_0.18": rd.oos_extrap_max_err,
            "oos_extrap_med_err_0.13_0.18": rd.oos_extrap_med_err,
            "mass_indep_max_spread": rd.mass_indep_max_spread,
            "tau_eff_fspot0_Myr": {t: rd.tau_eff[(t, 0.0)] for t in rd.targets},
            "p0_eff_fspot0": {t: rd.p0_eff[(t, 0.0)] for t in rd.targets},
        },
        "ebm_A_cal": ebm.A,
        "model_matrix": summaries,
        "benchmarks": bench_table,
        "beta_SN_sweep": bsn_sweep,
        "rd_bootstrap_convergence": boot_results,
        "grid_convergence": conv_rows,
        "ext_10_305": s_ext,
        "H0ref73_check": s_h73,
    }
    (OUT / "joint_results.json").write_text(json.dumps(payload, indent=2) + "\n")

    # Save 2D contour surfaces for plotting (compact float32)
    np.savez_compressed(
        OUT / "surfaces_2d.npz",
        dG_grid=dG_grid, t_grid=t_grid,
        V1_dchi2=(saved_surfaces["V1_Core_R22_WL_B4_n5.6"]["chi2"] - summaries[0]["chi2_GR"]).astype(np.float32),
        V1_H0=saved_surfaces["V1_Core_R22_WL_B4_n5.6"]["H0_dl"].astype(np.float32),
        V2_dchi2=(saved_surfaces["V2_Core_R22_WL_B4_n4.0"]["chi2"] - summaries[1]["chi2_GR"]).astype(np.float32),
        V2_H0=saved_surfaces["V2_Core_R22_WL_B4_n4.0"]["H0_dl"].astype(np.float32),
        V8_dchi2=(saved_surfaces["V8_Full_R22_WL_B4_n5.6"]["chi2"] - summaries[7]["chi2_GR"]).astype(np.float32),
        V9_dchi2=(saved_surfaces["V9_Full_R22_WL_B4_n4.0"]["chi2"] - summaries[8]["chi2_GR"]).astype(np.float32),
        V14_dchi2=(saved_surfaces["V14_Stress_noJ_m1R_n4_decG"]["chi2"] - summaries[13]["chi2_GR"]).astype(np.float32),
        V14_H0=saved_surfaces["V14_Stress_noJ_m1R_n4_decG"]["H0_dl"].astype(np.float32),
        V6_dchi2=(saved_surfaces["V6_Core_R22_Ch_B0_n5.6"]["chi2"] - summaries[5]["chi2_GR"]).astype(np.float32),
        V6_H0=saved_surfaces["V6_Core_R22_Ch_B0_n5.6"]["H0_dl"].astype(np.float32),
        V4_dchi2=(saved_surfaces["V4_Core_R22_WL_B0_n5.6"]["chi2"] - summaries[3]["chi2_GR"]).astype(np.float32),
        V4_H0=saved_surfaces["V4_Core_R22_WL_B0_n5.6"]["H0_dl"].astype(np.float32),
        SB_n4=saved_surfaces["V9_Full_R22_WL_B4_n4.0"]["snowball"],
        SB_n56=saved_surfaces["V8_Full_R22_WL_B4_n5.6"]["snowball"],
        dchi2_RD8=(c2_rd_8 - c2_rd_8[:, ig0:ig0+1]).astype(np.float32),
        dchi2_Sol4=c2_sol[4.0].astype(np.float32),
        dchi2_Sol56=c2_sol[5.6].astype(np.float32),
        dchi2_Geo=(c2_geo_bm3 - c2_geo_bm3[:, ig0:ig0+1]).astype(np.float32),
        dchi2_Clim56=(c2_clim[5.6][0] - c2_clim[5.6][0][:, ig0:ig0+1]).astype(np.float32),
        cal_step_mu_t=r22d["cal_step_mu_t"],
        cal_step_t_Myr=r22d["cal_step_t_Myr"],
        cal_step_dM=r22d["cal_step_dM"],
        cal_step_sdM=r22d["cal_step_sdM"],
        cal_step_dchi2=r22d["cal_step_dchi2"],
    )
    print(f"\nSaved results to {OUT} in {time.time() - t0:.1f}s")

if __name__ == "__main__":
    main()
