#!/usr/bin/env python3
"""
WallGo out-of-equilibrium bubble wall velocity runner and steady-wall breakdown
diagnostics for the Z_2-symmetric xSM (PC-002799).

Runs:
  1. Gauge-independent 3D EFT (exact NNLO FreeEnergyArrays for hydrodynamics
     + gauge-independent NNLO-endpoint-matched 3D EFT potential for the wall EOM)
     across the a2 sweep loaded from data/xsm_sweep.json and
     data/xsm_fine_turnover_smooth.csv.
     Verifies exact xi-invariance across xi in {0, 1, 5, 20}.
  2. Conventional 4D Arnold-Espinosa daisy 1-loop (xi in {0, 1, 5, 20}) at
     representative points for direct v_w gauge-sensitivity comparison.
  3. Steady-wall diagnostics:
       - Bodeker-Moore 1->1 mean-field criterion (arXiv:0903.4099):
         Delta F_LO(T_n) = F_+^LO(T_n) - F_-^LO(T_n) (vacuum + O(T^2) thermal-mass
         terms, without double-counting P_{1->1})
       - Hybrid/deflagration and detonation root status up to v_w = 0.99,
         v_J, v_w^LTE, v_w^out-of-eq
       - Tachyonic quasiparticle regions m^2(phi(z))/T^2 < 0 along wall profile
         (at fixed T_n and along local res.temperatureProfile T(z))
       - Boltzmann linearization criteria (|P[df]|/|P[feq]|, |P[df2]|/|P[feq+df]|,
         max|deltaF/f_eq|) and spectral truncation error
  4. Convergence tables (odd spectral momentum order N in {5, 11, 21} —
     WallGo requires odd N — and spatial grid M in {15, 30, 50, 70}).

Note: Out-of-equilibrium top-quark Boltzmann collision integrals use the QCD
leading-log 2->2 matrix elements (WallGoCollision, g3 = sqrt(1.48409)).
Gauge invariance of the out-of-equilibrium collision kernel itself beyond the
potential/LTE level is NOT claimed and is documented honestly in solution.md.
"""
import argparse
import csv
import json
import logging
import math
import os
import pathlib
import time
import numpy as np

import WallGo
from WallGo import (
    EffectivePotential,
    Fields,
    FreeEnergyArrays,
    GenericModel,
    Particle,
    PhaseInfo,
    VeffDerivativeSettings,
    WallGoManager,
    WallSolverSettings,
    ESolutionType,
)

from xsm_3deft import (
    G_STAR_XSM, M_Z, G_S, sm_xsm_msbar_at_MZ, run_params_4d, match_3d_eft, V3d_pieces
)
from xsm_4d_daisy import V4d_daisy
from run_xsm_sweep import F_3d_phase, f_rad_xsm

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
DEFAULT_QCD_ROOT = ".tmp/collisions"
DEFAULT_EW_COL_DIR = ".tmp/wg_sm_N11"


def _cached_matcher(pMZ, T_cache_round=4):
    cache = {}
    def get_prm(T):
        key = round(float(T), T_cache_round)
        if key not in cache:
            cache[key] = match_3d_eft(pMZ, float(T))
        return cache[key]
    return get_prm


class XSM3DEFTPotential(EffectivePotential):
    """Gauge-independent 3D EFT potential (in GeV^4) with exact NNLO endpoint
    matching to F_+(T) at (0, x0) and F_-(T) at (v0, 0) via a smooth zero-gradient
    switch s_sw(h) = u^2(3-2u), u = clip(h^2/v0^2, 0, 1), preserving the smooth
    LO barrier shape and keeping WallGo's EOM driving pressure 100% consistent
    with the gauge-independent NNLO FreeEnergyArrays hydrodynamics!
    Uses CubicSpline tables over T so WallGo evaluates in microseconds."""
    fieldCount = 2
    effectivePotentialError = 1e-7

    def __init__(self, pMZ, T_ref, order_hydro="NNLO", xi=0.0):
        from scipy import interpolate
        self.pMZ = pMZ
        self.T_ref = T_ref
        self.order_hydro = order_hydro
        self.xi = xi
        T_lo = max(18.0, 0.35 * T_ref)
        T_hi = min(280.0, 1.85 * T_ref)
        Ts = np.linspace(T_lo, T_hi, 80)
        keys = ("mphi2_bar", "mS2_bar", "lam_bar", "a2_bar", "b4_bar")
        arrs = {k: [] for k in keys}
        Tp_a, dFp_a, Tm_a, dFm_a, v0sq_a = [], [], [], [], []
        for T in Ts:
            t = float(T)
            prm = match_3d_eft(pMZ, t)
            for k in keys:
                arrs[k].append(prm[k])
            fr = f_rad_xsm(t)
            if prm["mS2_bar"] < -1e-4 and prm["b4_bar"] > 0.0:
                x0 = math.sqrt(-prm["mS2_bar"] / prm["b4_bar"])
                V0p = fr + t * V3d_pieces(0.0, x0, prm, xi=xi, use_lo=False)[0]
                Fp = F_3d_phase("+", t, pMZ, order=order_hydro, xi=xi)
                if Fp is not None:
                    Tp_a.append(t); dFp_a.append(Fp - V0p)
            if prm["mphi2_bar"] < -1e-4 and prm["lam_bar"] > 0.0:
                v0 = math.sqrt(-prm["mphi2_bar"] / prm["lam_bar"])
                V0m = fr + t * V3d_pieces(v0, 0.0, prm, xi=xi, use_lo=False)[0]
                Fm = F_3d_phase("-", t, pMZ, order=order_hydro, xi=xi)
                if Fm is not None:
                    Tm_a.append(t); dFm_a.append(Fm - V0m); v0sq_a.append(v0 * v0 * t)
        self._spl = {k: interpolate.CubicSpline(Ts, np.array(arrs[k]), extrapolate=True) for k in keys}
        self._dFp = interpolate.CubicSpline(np.array(Tp_a), np.array(dFp_a), extrapolate=True) if len(Tp_a) >= 4 else (lambda t: 0.0)
        self._dFm = interpolate.CubicSpline(np.array(Tm_a), np.array(dFm_a), extrapolate=True) if len(Tm_a) >= 4 else (lambda t: 0.0)
        self._v0sq = interpolate.CubicSpline(np.array(Tm_a), np.array(v0sq_a), extrapolate=True) if len(Tm_a) >= 4 else (lambda t: 0.0)
        self._get_prm = lambda T: {k: float(self._spl[k](T)) for k in keys}

    def _eval_one(self, h, s, T):
        if T <= 5.0:
            return 0.0
        mh2 = float(self._spl["mphi2_bar"](T))
        mS2 = float(self._spl["mS2_bar"](T))
        lam = float(self._spl["lam_bar"](T))
        a2 = float(self._spl["a2_bar"](T))
        b4 = float(self._spl["b4_bar"](T))
        v2 = (h * h) / T
        x2 = (s * s) / T
        V0 = 0.5 * mh2 * v2 + 0.5 * mS2 * x2 + 0.25 * lam * v2 * v2 + 0.25 * b4 * x2 * x2 + 0.25 * a2 * v2 * x2
        base = f_rad_xsm(T) + T * V0
        if self.order_hydro == "LO":
            return base
        dFp = float(self._dFp(T))
        dFm = float(self._dFm(T))
        v0_sq = float(self._v0sq(T))
        if v0_sq > 0.0:
            u = min(1.0, max(0.0, (h * h) / v0_sq))
            sw = u * u * (3.0 - 2.0 * u)
        else:
            sw = 0.0
        return base + dFp * (1.0 - sw) + dFm * sw

    def evaluate(self, fields, temperature):
        f_arr = np.asarray(fields, dtype=float)
        t_arr = np.asarray(temperature, dtype=float)
        if f_arr.ndim == 1 and t_arr.ndim == 0:
            return float(self._eval_one(float(f_arr[0]), float(f_arr[1]), float(t_arr)))
        if f_arr.ndim == 1 and t_arr.ndim >= 1:
            return np.array([self._eval_one(float(f_arr[0]), float(f_arr[1]), float(tt)) for tt in t_arr.ravel()]).reshape(t_arr.shape)
        if t_arr.ndim == 0:
            pts = f_arr.reshape(-1, 2)
            return np.array([self._eval_one(float(p[0]), float(p[1]), float(t_arr)) for p in pts]).reshape(f_arr.shape[:-1])
        h_b, s_b, t_b = np.broadcast_arrays(f_arr[..., 0], f_arr[..., 1], t_arr)
        return np.array([self._eval_one(float(hh), float(ss), float(tt)) for hh, ss, tt in zip(h_b.ravel(), s_b.ravel(), t_b.ravel())]).reshape(h_b.shape)

    def findLocalMinimum(self, initialGuess, temperature, tol=None, method=None):
        """Exact analytical LO Z_2 minima (0, x0) / (v0, 0), preventing Nelder-Mead
        from rolling off the ridge into the wrong vacuum near the spinodal!"""
        T_arr = np.atleast_1d(np.asarray(temperature, dtype=float))
        n_pts = max(T_arr.shape[0], initialGuess.numPoints())
        guesses = initialGuess.resizeFields(n_pts, initialGuess.numFields())
        T_arr = np.resize(T_arr, (n_pts,))
        locs = np.empty_like(guesses, dtype=float)
        vals = np.empty(n_pts, dtype=float)
        for i in range(n_pts):
            T = float(T_arr[i])
            g = guesses.getFieldPoint(i)
            prm = self._get_prm(T)
            sqT = math.sqrt(max(T, 1e-12))
            if abs(float(g[1])) > abs(float(g[0])) and prm["mS2_bar"] < 0.0 and prm["b4_bar"] > 0.0:
                x0 = math.sqrt(-prm["mS2_bar"] / prm["b4_bar"]) * sqT
                locs[i] = [0.0, x0]
            elif prm["mphi2_bar"] < 0.0 and prm["lam_bar"] > 0.0:
                v0 = math.sqrt(-prm["mphi2_bar"] / prm["lam_bar"]) * sqT
                locs[i] = [v0, 0.0]
            else:
                locs[i] = [0.0, 0.0]
            vals[i] = self._eval_one(float(locs[i, 0]), float(locs[i, 1]), T)
        return Fields.castFromNumpy(locs), vals


class XSMConv4DPotential(EffectivePotential):
    """Conventional 4D Arnold-Espinosa daisy-resummed 1-loop potential in R_xi gauge."""
    fieldCount = 2
    effectivePotentialError = 1e-7

    def __init__(self, pMZ, xi=0.0):
        self.pMZ = pMZ
        self.xi = xi

    def _eval_one(self, h, s, T):
        if T <= 5.0:
            return 0.0
        return V4d_daisy(h, s, T, self.pMZ, xi=self.xi, mu=M_Z, include_rad=True)

    def evaluate(self, fields, temperature):
        f_arr = np.asarray(fields, dtype=float)
        t_arr = np.asarray(temperature, dtype=float)
        if f_arr.ndim == 1 and t_arr.ndim == 0:
            return float(self._eval_one(float(f_arr[0]), float(f_arr[1]), float(t_arr)))
        if f_arr.ndim == 1 and t_arr.ndim >= 1:
            return np.array([self._eval_one(float(f_arr[0]), float(f_arr[1]), float(tt)) for tt in t_arr.ravel()]).reshape(t_arr.shape)
        if t_arr.ndim == 0:
            pts = f_arr.reshape(-1, 2)
            return np.array([self._eval_one(float(p[0]), float(p[1]), float(t_arr)) for p in pts]).reshape(f_arr.shape[:-1])
        h_b, s_b, t_b = np.broadcast_arrays(f_arr[..., 0], f_arr[..., 1], t_arr)
        return np.array([self._eval_one(float(hh), float(ss), float(tt)) for hh, ss, tt in zip(h_b.ravel(), s_b.ravel(), t_b.ravel())]).reshape(h_b.shape)

    def findLocalMinimum(self, initialGuess, temperature, tol=None, method=None):
        """Axis-constrained Z_2 minimization along s=0 or h=0 so Nelder-Mead
        cannot roll across the ridge near the spinodal."""
        from scipy import optimize
        T_arr = np.atleast_1d(np.asarray(temperature, dtype=float))
        n_pts = max(T_arr.shape[0], initialGuess.numPoints())
        guesses = initialGuess.resizeFields(n_pts, initialGuess.numFields())
        T_arr = np.resize(T_arr, (n_pts,))
        locs = np.empty_like(guesses, dtype=float)
        vals = np.empty(n_pts, dtype=float)
        for i in range(n_pts):
            T = float(T_arr[i])
            g = guesses.getFieldPoint(i)
            if abs(float(g[1])) > abs(float(g[0])):
                res = optimize.minimize_scalar(lambda s: self._eval_one(0.0, s, T), bounds=(5.0, 280.0), method="bounded")
                locs[i] = [0.0, float(res.x)]
                vals[i] = float(res.fun)
            else:
                res = optimize.minimize_scalar(lambda h: self._eval_one(h, 0.0, T), bounds=(5.0, 340.0), method="bounded")
                locs[i] = [float(res.x), 0.0]
                vals[i] = float(res.fun)
        return Fields.castFromNumpy(locs), vals


class XSMWallGoModel(GenericModel):
    def __init__(self, eff_pot, yt_eff):
        self._eff_pot = eff_pot
        self.yt = yt_eff
        self.clearParticles()
        def top_msq(fields: Fields):
            return 0.5 * (self.yt ** 2) * (fields.getField(0) ** 2)
        def top_dmsq(fields: Fields):
            return (self.yt ** 2) * np.transpose([fields.getField(0), 0.0 * fields.getField(1)])
        self.addParticle(Particle("top", index=0, msqVacuum=top_msq, msqDerivative=top_dmsq, statistics="Fermion", totalDOFs=12))

    @property
    def fieldCount(self) -> int:
        return 2

    def getEffectivePotential(self) -> EffectivePotential:
        return self._eff_pot


class XSMWallGoEWModel(GenericModel):
    """Out-of-equilibrium TopL (6 d.o.f.) + TopR (6 d.o.f.) + SU(2) W/Z gauge bosons (9 d.o.f.),
    matching WallGo's StandardModel QCD+EW 2->2 collision setup (matrixElements.ew.json)."""
    def __init__(self, eff_pot, yt_eff, gw_eff):
        self._eff_pot = eff_pot
        self.yt = yt_eff
        self.gw = gw_eff
        self.clearParticles()
        def top_msq(fields: Fields):
            return 0.5 * (self.yt ** 2) * (fields.getField(0) ** 2)
        def top_dmsq(fields: Fields):
            return (self.yt ** 2) * np.transpose([fields.getField(0), 0.0 * fields.getField(1)])
        def w_msq(fields: Fields):
            return 0.25 * (self.gw ** 2) * (fields.getField(0) ** 2)
        def w_dmsq(fields: Fields):
            return 0.5 * (self.gw ** 2) * np.transpose([fields.getField(0), 0.0 * fields.getField(1)])
        self.addParticle(Particle("TopL", index=0, msqVacuum=top_msq, msqDerivative=top_dmsq, statistics="Fermion", totalDOFs=6))
        self.addParticle(Particle("TopR", index=1, msqVacuum=top_msq, msqDerivative=top_dmsq, statistics="Fermion", totalDOFs=6))
        self.addParticle(Particle("W", index=4, msqVacuum=w_msq, msqDerivative=w_dmsq, statistics="Boson", totalDOFs=9))

    @property
    def fieldCount(self) -> int:
        return 2

    def getEffectivePotential(self) -> EffectivePotential:
        return self._eff_pot


def build_3d_free_energy_arrays(eff_pot, Tn, n_pts=450):
    """Build exact gauge-independent 3D EFT FreeEnergyArrays directly from eff_pot's
    matched spline tables (0.01s, <1e-14 consistency!)."""
    T_lo_h = max(25.0, 0.45 * Tn)
    T_hi_h = min(280.0, 1.80 * Tn)
    Ts_h, mins_h, Fs_h = [], [], []
    for T in np.linspace(T_lo_h, T_hi_h, n_pts):
        t = float(T)
        mS2 = float(eff_pot._spl["mS2_bar"](t))
        b4 = float(eff_pot._spl["b4_bar"](t))
        if mS2 >= -1e-4 or b4 <= 0.0:
            continue
        x0 = math.sqrt(-mS2 / b4) * math.sqrt(t)
        F = eff_pot._eval_one(0.0, x0, t)
        if math.isfinite(F):
            Ts_h.append(t); mins_h.append([0.0, x0]); Fs_h.append(float(F))

    T_lo_l = max(25.0, 0.40 * Tn)
    T_hi_l = min(175.0, 1.55 * Tn)
    Ts_l, mins_l, Fs_l = [], [], []
    for T in np.linspace(T_lo_l, T_hi_l, n_pts):
        t = float(T)
        mh2 = float(eff_pot._spl["mphi2_bar"](t))
        lam = float(eff_pot._spl["lam_bar"](t))
        if mh2 >= -1e-4 or lam <= 0.0:
            continue
        v0 = math.sqrt(-mh2 / lam) * math.sqrt(t)
        F = eff_pot._eval_one(v0, 0.0, t)
        if math.isfinite(F):
            Ts_l.append(t); mins_l.append([v0, 0.0]); Fs_l.append(float(F))

    fe_high = FreeEnergyArrays(np.array(Ts_h), np.array(mins_h), np.array(Fs_h), allowedDiscrepancy=1e-4)
    fe_low = FreeEnergyArrays(np.array(Ts_l), np.array(mins_l), np.array(Fs_l), allowedDiscrepancy=1e-4)
    return fe_high, fe_low


def bodeker_moore_diagnostics(pMZ, Tn, order="NNLO"):
    """Evaluate the Bodeker-Moore 1->1 ballistic mean-field criterion (arXiv:0903.4099)
    at T_n without double-counting the T^2 thermal-mass pressure.

    In the ultrarelativistic limit (gamma_w >> 1), the net 1->1 driving pressure is
    Delta V_vac - P_{1->1} = V_MF(phi_+, T_n) - V_MF(phi_-, T_n), where the mean-field
    potential V_MF retains vacuum plus O(T^2) thermal-mass terms and omits ultrasoft
    one-loop (-m^3 T / 12 pi) and two-loop corrections. In our 3D EFT this is
    Delta F_LO(T_n) = F_+^LO(T_n) - F_-^LO(T_n) (also cross-checked against the pure
    O(g^2) mean-field potential T_n [V_0^{LO}(0, x_0) - V_0^{LO}(v_0, 0)]).
    """
    pr = match_3d_eft(pMZ, Tn)
    v0 = math.sqrt(max(0.0, -pr["mphi2_bar"] / pr["lam_bar"])) if pr["mphi2_bar"] < 0 else 0.0
    x0 = math.sqrt(max(0.0, -pr["mS2_bar"] / pr["b4_bar"])) if pr["mS2_bar"] < 0 else 0.0
    v_4d = v0 * math.sqrt(Tn)
    x_4d = x0 * math.sqrt(Tn)
    Fp_lo = F_3d_phase("+", Tn, pMZ, order="LO")
    Fm_lo = F_3d_phase("-", Tn, pMZ, order="LO")
    dF_lo = (Fp_lo - Fm_lo) if (Fp_lo is not None and Fm_lo is not None) else None
    Fp_ord = F_3d_phase("+", Tn, pMZ, order=order)
    Fm_ord = F_3d_phase("-", Tn, pMZ, order=order)
    dF_ord = (Fp_ord - Fm_ord) if (Fp_ord is not None and Fm_ord is not None) else None
    V0p_og2 = V3d_pieces(0.0, x0, pr, use_lo=True)[0]
    V0m_og2 = V3d_pieces(v0, 0.0, pr, use_lo=True)[0]
    dV_mf_og2 = Tn * (V0p_og2 - V0m_og2)
    T4 = Tn ** 4
    return {
        "dF_NNLO_Tn": dF_ord,
        "dF_LO_Tn": dF_lo,
        "dF_LO_over_T4": (dF_lo / T4) if (dF_lo is not None and T4 > 0) else None,
        "dV_MF_Og2_Tn": dV_mf_og2,
        "bm_1to1_broken_preferred": bool(dF_lo > 0.0) if dF_lo is not None else None,
        "v_4d": v_4d,
        "x_4d": x_4d,
    }


def tachyonic_wall_diagnostics(res, pMZ, Tn):
    """Measure min m^2(phi(z))/T^2 for CP-even scalars and Goldstones along WallGo wall profile.

    In 3D EFT units, mphi2_bar and mS2_bar have dimension GeV^2, lam_bar/a2_bar/b4_bar
    have dimension GeV, and v = h/sqrt(T), x = s/sqrt(T) have dimension GeV^{1/2},
    so Mhh, Mss, Mhs, and mG2 are already in GeV^2 (no extra factor of T).

    Reports both fixed-T_n values (min_mS2_over_T2, min_mG2_over_T2) and
    local-temperature values along res.temperatureProfile
    (min_mS2_over_Tz2, min_mG2_over_Tz2, frac_wall_tach_*_Tz).
    """
    if res is None or res.fieldProfiles is None:
        return None
    pr = match_3d_eft(pMZ, Tn)
    sqT = math.sqrt(Tn)
    h_arr = np.asarray(res.fieldProfiles.getField(0), dtype=float)
    s_arr = np.asarray(res.fieldProfiles.getField(1), dtype=float)
    min_ms = float("inf")
    min_mg = float("inf")
    n_tach_s = 0
    n_tach_g = 0
    for hh, ss in zip(h_arr, s_arr):
        v, x = hh / sqT, ss / sqT
        Mhh = pr["mphi2_bar"] + 3.0 * pr["lam_bar"] * v * v + 0.5 * pr["a2_bar"] * x * x
        Mss = pr["mS2_bar"] + 3.0 * pr["b4_bar"] * x * x + 0.5 * pr["a2_bar"] * v * v
        Mhs = pr["a2_bar"] * v * x
        lam_lo = 0.5 * ((Mhh + Mss) - math.sqrt((Mhh - Mss) ** 2 + 4.0 * Mhs * Mhs))
        mG2 = pr["mphi2_bar"] + pr["lam_bar"] * v * v + 0.5 * pr["a2_bar"] * x * x
        min_ms = min(min_ms, lam_lo)
        min_mg = min(min_mg, mG2)
        if lam_lo < 0.0:
            n_tach_s += 1
        if mG2 < 0.0:
            n_tach_g += 1
    n = len(h_arr)
    out = {
        "min_mS2_over_T2": min_ms / (Tn * Tn),
        "min_mG2_over_T2": min_mg / (Tn * Tn),
        "frac_wall_tach_scalar": n_tach_s / n,
        "frac_wall_tach_goldstone": n_tach_g / n,
    }
    T_prof = getattr(res, "temperatureProfile", None)
    if T_prof is not None and len(T_prof) == n:
        T_arr = np.asarray(T_prof, dtype=float)
        min_ms_z = float("inf")
        min_mg_z = float("inf")
        n_ts_z = 0
        n_tg_z = 0
        pr_cache = {}
        for hh, ss, Tz in zip(h_arr, s_arr, T_arr):
            t_key = round(float(Tz), 4)
            if t_key not in pr_cache:
                pr_cache[t_key] = match_3d_eft(pMZ, float(Tz))
            pz = pr_cache[t_key]
            v, x = hh / math.sqrt(Tz), ss / math.sqrt(Tz)
            Mhh = pz["mphi2_bar"] + 3.0 * pz["lam_bar"] * v * v + 0.5 * pz["a2_bar"] * x * x
            Mss = pz["mS2_bar"] + 3.0 * pz["b4_bar"] * x * x + 0.5 * pz["a2_bar"] * v * v
            Mhs = pz["a2_bar"] * v * x
            lam_lo = 0.5 * ((Mhh + Mss) - math.sqrt((Mhh - Mss) ** 2 + 4.0 * Mhs * Mhs))
            mG2 = pz["mphi2_bar"] + pz["lam_bar"] * v * v + 0.5 * pz["a2_bar"] * x * x
            min_ms_z = min(min_ms_z, lam_lo / (Tz * Tz))
            min_mg_z = min(min_mg_z, mG2 / (Tz * Tz))
            if lam_lo < 0.0:
                n_ts_z += 1
            if mG2 < 0.0:
                n_tg_z += 1
        out.update({
            "min_mS2_over_Tz2": min_ms_z,
            "min_mG2_over_Tz2": min_mg_z,
            "frac_wall_tach_scalar_Tz": n_ts_z / n,
            "frac_wall_tach_goldstone_Tz": n_tg_z / n,
        })
    return out


def classify_steady_wall(wg, bm):
    if wg.get("error") or wg.get("solve_error") or wg.get("solution_type") == "ERROR":
        return "ERROR"
    if wg.get("vw_outofeq") is not None:
        return "STEADY_DEFLAGRATION"
    if wg.get("deton_vw") is not None:
        return "STEADY_DETONATION"
    return "NO_WALLGO_ROOT"


def run_wallgo_case(
    pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=11, M=30,
    include_offeq=True, col_dir=None, check_deton=True,
    species="top", w_mass_mode="su2", err_tol=1e-3, max_iter=20, smoothing=None,
):
    t0 = time.time()
    pT = run_params_4d(pMZ, M_Z, 4.0 * math.pi * math.exp(-0.5772156649) * Tn)
    yt_eff = pT["yt"] if mode == "3d" else pMZ["yt"]
    g_src = pT if mode == "3d" else pMZ
    if w_mass_mode == "wz_avg":
        gw_eff = math.sqrt(g_src["g"] ** 2 + g_src["gp"] ** 2 / 3.0)
    else:
        gw_eff = g_src["g"]

    if mode == "3d":
        pr = match_3d_eft(pMZ, Tn)
        if pr["mphi2_bar"] >= 0 or pr["mS2_bar"] >= 0:
            return {"mode": mode, "species": species, "error": "missing phase at Tn"}
        v0 = math.sqrt(-pr["mphi2_bar"] / pr["lam_bar"]) * math.sqrt(Tn)
        x0 = math.sqrt(-pr["mS2_bar"] / pr["b4_bar"]) * math.sqrt(Tn)
        eff_pot = XSM3DEFTPotential(pMZ, Tn, order_hydro=order, xi=xi)
        fe_high, fe_low = build_3d_free_energy_arrays(eff_pot, Tn, n_pts=450)
    else:
        eff_pot = XSMConv4DPotential(pMZ, xi=xi)
        v0, x0 = 200.0, 100.0
        fe_high, fe_low = None, None

    if species == "top_W":
        model = XSMWallGoEWModel(eff_pot, yt_eff, gw_eff)
    else:
        model = XSMWallGoModel(eff_pot, yt_eff)
    mgr = WallGoManager()
    mgr.setVerbosity(logging.WARNING)
    mgr.registerModel(model)
    mgr.config.configGrid.spatialGridSize = M
    mgr.config.configGrid.momentumGridSize = N
    mgr.config.configGrid.ratioPointsWall = 0.5
    mgr.config.configGrid.smoothing = smoothing if smoothing is not None else (0.3 if species == "top_W" else 0.1)
    mgr.config.configEOM.errTol = err_tol
    mgr.config.configEOM.pressRelErrTol = 0.1
    mgr.config.configEOM.maxIterations = max_iter
    mgr.config.configHydrodynamics.tmin = 0.1
    mgr.config.configHydrodynamics.tmax = 5.0
    mgr.config.configHydrodynamics.relativeTol = 1e-6
    mgr.config.configHydrodynamics.absoluteTol = 1e-10
    mgr.config.configThermodynamics.tmin = 0.6
    mgr.config.configThermodynamics.tmax = 1.4
    mgr.config.configThermodynamics.phaseTracerTol = 1e-6

    if col_dir is None:
        if species == "top_W":
            col_dir = DEFAULT_EW_COL_DIR
        else:
            col_dir = os.path.join(DEFAULT_QCD_ROOT, f"qcd_N{N}")
    mgr.setPathToCollisionData(pathlib.Path(col_dir).resolve())

    phase_info = PhaseInfo(temperature=Tn, phaseLocation1=Fields([0.0, x0]), phaseLocation2=Fields([v0, 0.0]))
    dscale = VeffDerivativeSettings(temperatureVariationScale=max(2.0, 0.05 * Tn), fieldValueVariationScale=[max(10.0, 0.15 * v0), max(10.0, 0.15 * x0)])

    try:
        mgr.setupThermodynamicsHydrodynamics(phase_info, dscale, freeEnergyArraysHighT=fe_high, freeEnergyArraysLowT=fe_low)
    except Exception as e:
        return {"mode": mode, "species": species, "w_mass_mode": w_mass_mode, "order": order, "xi": xi, "N": N, "M": M, "error": f"setup failed: {e}"}

    try:
        vw_lte = float(mgr.wallSpeedLTE())
    except Exception:
        vw_lte = None
    vJ = float(mgr.hydrodynamics.vJ)
    vMin = float(mgr.hydrodynamics.vMin)

    out = {
        "mode": mode, "species": species, "w_mass_mode": w_mass_mode if species == "top_W" else None,
        "order": order, "xi": xi, "N": N, "M": M, "Tn": Tn,
        "vw_LTE": vw_lte, "vJ": vJ, "vMin": vMin, "runtime_s": 0.0,
    }
    if not include_offeq:
        out["runtime_s"] = round(time.time() - t0, 2)
        return out

    wset = WallSolverSettings(bIncludeOffEquilibrium=True, meanFreePathScale=50.0, wallThicknessGuess=5.0)
    try:
        res = mgr.solveWall(wset)
        sol_type = res.solutionType.name
        vw_oe = float(res.wallVelocity) if res.wallVelocity is not None else None
        out.update({
            "solution_type": sol_type,
            "vw_outofeq": vw_oe,
            "vw_err": float(res.wallVelocityError) if res.wallVelocityError is not None else None,
            "T_plus": float(res.temperaturePlus) if res.temperaturePlus is not None else None,
            "T_minus": float(res.temperatureMinus) if res.temperatureMinus is not None else None,
            "wall_widths_T": [float(w * Tn) for w in res.wallWidths] if res.wallWidths is not None else None,
            "lin_crit_1": float(res.linearizationCriterion1) if getattr(res, "linearizationCriterion1", None) is not None else None,
            "lin_crit_2": float(res.linearizationCriterion2) if getattr(res, "linearizationCriterion2", None) is not None else None,
            "trunc_err": float(res.truncationError) if getattr(res, "truncationError", None) is not None else None,
            "eom_resid": [float(x) for x in res.eomResidual] if getattr(res, "eomResidual", None) is not None else None,
            "em_viol": [float(x) for x in res.violationOfEMConservation] if getattr(res, "violationOfEMConservation", None) is not None else None,
            "max_abs_deltaF": float(np.max(np.abs(res.deltaF))) if getattr(res, "deltaF", None) is not None else None,
            "success": bool(getattr(res, "success", True)),
            "message": str(getattr(res, "message", "")),
            "tach": tachyonic_wall_diagnostics(res, pMZ, Tn) if mode == "3d" else None,
        })
        if check_deton and vw_oe is None and sol_type in ("RUNAWAY", "DEFLAGRATION_OR_RUNAWAY"):
            try:
                dlist = mgr.solveWallDetonation(wset, onlySmallest=True)
                if dlist:
                    d0 = dlist[0]
                    out["deton_type"] = d0.solutionType.name
                    out["deton_vw"] = float(d0.wallVelocity) if d0.wallVelocity is not None else None
                    l1 = getattr(d0, "linearizationCriterion1", None)
                    l2 = getattr(d0, "linearizationCriterion2", None)
                    out["deton_lin1"] = float(l1) if l1 is not None else None
                    out["deton_lin2"] = float(l2) if l2 is not None else None
            except Exception as e:
                out["deton_error"] = str(e)
    except Exception as e:
        out["solve_error"] = str(e)

    out["runtime_s"] = round(time.time() - t0, 2)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep-json", default=os.path.join(DATA_DIR, "xsm_sweep.json"))
    ap.add_argument("--fine-csv", default=os.path.join(DATA_DIR, "xsm_fine_turnover_smooth.csv"))
    ap.add_argument("--qcd-col-root", default=DEFAULT_QCD_ROOT)
    ap.add_argument("--ew-col-dir", default=DEFAULT_EW_COL_DIR)
    ap.add_argument("--conv-a2", type=float, default=1.00)
    ap.add_argument("--skip-conv-4d", action="store_true")
    ap.add_argument("--skip-ew", action="store_true")
    args = ap.parse_args()

    with open(args.sweep_json) as f:
        sweep_raw = json.load(f)
    # Build unified sorted list of points; for fine points (a2 >= 1.010), use smooth fine T_n when available
    fine_map = {}
    if os.path.exists(args.fine_csv):
        with open(args.fine_csv) as f:
            for fr in csv.DictReader(f):
                a2f = round(float(fr["a2"]), 4)
                if fr.get("T_n"):
                    fine_map[a2f] = {
                        "a2": float(fr["a2"]), "Mh2": 125.0, "b4": 1.0,
                        "fj_exact": {"T_n": float(fr["T_n"]), "completed": fr["completed"] == "True"},
                        "from_fine": True,
                    }
    sweep = []
    seen = set()
    for row in sweep_raw:
        k = round(float(row["a2"]), 4)
        if k in fine_map:
            merged = dict(row)
            merged["fj_exact"] = dict(row["fj_exact"])
            merged["fj_exact"]["T_n"] = fine_map[k]["fj_exact"]["T_n"]
            merged["from_fine"] = True
            sweep.append(merged)
        else:
            sweep.append(row)
        seen.add(k)
    for k, frow in sorted(fine_map.items()):
        if k not in seen:
            sweep.append(frow)
    sweep.sort(key=lambda r: r["a2"])

    # Check available QCD odd-N collision dirs
    avail_N = []
    if os.path.isdir(args.qcd_col_root):
        for d in os.listdir(args.qcd_col_root):
            if d.startswith("qcd_N") and os.listdir(os.path.join(args.qcd_col_root, d)):
                avail_N.append(int(d.split("qcd_N")[1]))
    avail_N.sort()
    print(f"Available odd-N QCD collision dirs in {args.qcd_col_root}: {avail_N}", flush=True)
    base_N = 11 if 11 in avail_N else avail_N[0]
    qcd_dir = lambda n: os.path.join(args.qcd_col_root, f"qcd_N{n}")

    results = {
        "sweep": [], "ew_top_W": [], "xi_check_3d": [],
        "conv_4d_xi": [], "convergence_N": [], "convergence_M": [],
    }
    fine_results = []
    ew_targets = {0.90, 0.95, 1.00, 1.015, 1.020, 1.024}

    for row in sweep:
        a2 = row["a2"]
        fj = row["fj_exact"]
        Tn = fj.get("T_n")
        if Tn is None:
            print(f"a2={a2:.3f}: skipped (no T_n)", flush=True)
            results["sweep"].append({"a2": a2, "skipped": True})
            continue
        pMZ = sm_xsm_msbar_at_MZ(row["Mh2"], a2, row["b4"], one_loop_bsm=True)
        bm = bodeker_moore_diagnostics(pMZ, Tn, order="NNLO")
        wg = run_wallgo_case(pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=base_N, M=30, include_offeq=True, col_dir=qcd_dir(base_N), species="top")
        wg["a2"] = a2
        wg["from_fine"] = bool(row.get("from_fine", False))
        wg["bodeker_moore"] = bm
        wg["steady_wall_status"] = classify_steady_wall(wg, bm)
        print(f"a2={a2:.3f} Tn={Tn:.2f} [top]: vw_LTE={wg.get('vw_LTE')} vJ={wg.get('vJ')} vw_oe={wg.get('vw_outofeq')} "
              f"type={wg.get('solution_type')} status={wg['steady_wall_status']} dF_LO/T4={bm['dF_LO_over_T4']:.4f} ({wg.get('runtime_s')}s)", flush=True)
        results["sweep"].append(wg)
        if row.get("from_fine"):
            fine_results.append(wg)

        # Electroweak TopL + TopR + W gauge-boson friction check at key points
        if not args.skip_ew and os.path.isdir(args.ew_col_dir) and any(abs(a2 - t) < 1e-4 for t in ew_targets):
            modes_w = ["su2", "wz_avg"] if any(abs(a2 - t) < 1e-4 for t in (0.95, 1.00, 1.020)) else ["su2"]
            M_ew = 20 if a2 <= 0.96 else 15
            for wm in modes_w:
                we = run_wallgo_case(
                    pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=11, M=M_ew,
                    include_offeq=True, col_dir=args.ew_col_dir, species="top_W",
                    w_mass_mode=wm, err_tol=2e-3, max_iter=15, smoothing=0.3,
                )
                we["a2"] = a2
                we["bodeker_moore"] = bm
                we["steady_wall_status"] = classify_steady_wall(we, bm)
                print(f"  [top+W {wm:6s} M={M_ew}] a2={a2:.3f} Tn={Tn:.2f}: vw_oe={we.get('vw_outofeq')} type={we.get('solution_type')} "
                      f"deton={we.get('deton_vw')} status={we['steady_wall_status']} lin1={we.get('lin_crit_1')} trunc={we.get('trunc_err')} ({we.get('runtime_s')}s)", flush=True)
                results["ew_top_W"].append(we)

        # Explicit xi-invariance test for 3D EFT LTE + out-of-eq at a2 = conv_a2
        if abs(a2 - args.conv_a2) < 1e-4:
            for xi in [0.0, 1.0, 5.0, 20.0]:
                wx = run_wallgo_case(pMZ, Tn, mode="3d", order="NNLO", xi=xi, N=base_N, M=30, include_offeq=True, col_dir=qcd_dir(base_N), check_deton=False)
                print(f"  [3D xi={xi:4.1f}] vw_LTE={wx.get('vw_LTE')} vw_oe={wx.get('vw_outofeq')} err={wx.get('error') or wx.get('solve_error')}", flush=True)
                results["xi_check_3d"].append(wx)

            # Convergence in spectral momentum grid N (odd!)
            for N_t in avail_N:
                wn = run_wallgo_case(pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=N_t, M=30, include_offeq=True, col_dir=qcd_dir(N_t), check_deton=False)
                print(f"  [conv N={N_t:2d}] vw_oe={wn.get('vw_outofeq')} trunc={wn.get('trunc_err')} lin1={wn.get('lin_crit_1')} ({wn.get('runtime_s')}s)", flush=True)
                results["convergence_N"].append(wn)

            # Convergence in spatial grid M
            for M_t in [15, 30, 50, 70]:
                wm_r = run_wallgo_case(pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=base_N, M=M_t, include_offeq=True, col_dir=qcd_dir(base_N), check_deton=False)
                print(f"  [conv M={M_t:2d}] vw_oe={wm_r.get('vw_outofeq')} trunc={wm_r.get('trunc_err')} eom={wm_r.get('eom_resid')} ({wm_r.get('runtime_s')}s)", flush=True)
                results["convergence_M"].append(wm_r)

        # Conventional 4D daisy 1-loop xi sweep comparison
        if not args.skip_conv_4d and row.get("conv_4d") and a2 in (0.95, 1.00, 1.05):
            for cr in row["conv_4d"]:
                if cr.get("mu_mode") == "MZ" and cr.get("Tn") is not None:
                    wc = run_wallgo_case(pMZ, cr["Tn"], mode="4d_conv", xi=cr["xi"], N=base_N, M=30, include_offeq=True, col_dir=qcd_dir(base_N), check_deton=False)
                    wc["a2"] = a2
                    print(f"  [4D conv a2={a2:.2f} xi={cr['xi']:4.1f}] Tn={cr['Tn']:.2f} vw_LTE={wc.get('vw_LTE')} vw_oe={wc.get('vw_outofeq')} err={wc.get('error')}", flush=True)
                    results["conv_4d_xi"].append(wc)

        with open(os.path.join(DATA_DIR, "wallgo_results.json"), "w") as f:
            json.dump(results, f, indent=2)
        with open(os.path.join(DATA_DIR, "wallgo_fine_results.json"), "w") as f:
            json.dump(fine_results, f, indent=2)

    # Compact CSV for sweep
    csv_path = os.path.join(DATA_DIR, "wallgo_summary.csv")
    cols = ["a2", "Tn", "vw_LTE", "vJ", "vMin", "vw_outofeq", "solution_type", "steady_wall_status", "deton_vw",
            "dF_LO_Tn", "dF_NNLO_Tn", "dF_LO_over_T4", "bm_1to1_broken_preferred",
            "lin_crit_1", "lin_crit_2", "trunc_err",
            "min_mS2_over_T2", "min_mG2_over_T2", "min_mS2_over_Tz2", "min_mG2_over_Tz2",
            "frac_wall_tach_scalar", "frac_wall_tach_scalar_Tz", "frac_wall_tach_goldstone_Tz"]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in results["sweep"]:
            if r.get("skipped"):
                continue
            bm = r.get("bodeker_moore") or {}
            ta = r.get("tach") or {}
            w.writerow({
                "a2": r.get("a2"), "Tn": r.get("Tn"), "vw_LTE": r.get("vw_LTE"), "vJ": r.get("vJ"),
                "vMin": r.get("vMin"), "vw_outofeq": r.get("vw_outofeq"), "solution_type": r.get("solution_type"),
                "steady_wall_status": r.get("steady_wall_status"),
                "deton_vw": r.get("deton_vw"),
                "dF_LO_Tn": bm.get("dF_LO_Tn"),
                "dF_NNLO_Tn": bm.get("dF_NNLO_Tn"),
                "dF_LO_over_T4": bm.get("dF_LO_over_T4"),
                "bm_1to1_broken_preferred": bm.get("bm_1to1_broken_preferred"),
                "lin_crit_1": r.get("lin_crit_1"),
                "lin_crit_2": r.get("lin_crit_2"), "trunc_err": r.get("trunc_err"),
                "min_mS2_over_T2": ta.get("min_mS2_over_T2"), "min_mG2_over_T2": ta.get("min_mG2_over_T2"),
                "min_mS2_over_Tz2": ta.get("min_mS2_over_Tz2"), "min_mG2_over_Tz2": ta.get("min_mG2_over_Tz2"),
                "frac_wall_tach_scalar": ta.get("frac_wall_tach_scalar"),
                "frac_wall_tach_scalar_Tz": ta.get("frac_wall_tach_scalar_Tz"),
                "frac_wall_tach_goldstone_Tz": ta.get("frac_wall_tach_goldstone_Tz"),
            })
    print(f"\nSaved {csv_path}, wallgo_results.json, and wallgo_fine_results.json")


if __name__ == "__main__":
    main()
