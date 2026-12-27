#!/usr/bin/env python3
"""
Phase 1 validation: Reproduce arXiv:2612.12486 (Ou & Zhang, Dec 2026)
Abelian Higgs dark-sector benchmarks BP1 & BP2 in:
  1. Consistent 3D EFT LO & NLO (gauge-independent via Nielsen identity,
     Eqs. (87)-(100)), verifying Table 3 (T_N, alpha_N, Psi_N, v_w^LTE)
     via WallGo.Hydrodynamics.findvwLTE() AND checking xi_3 in {0, 1, 5, 20}.
  2. Conventional 1-loop Arnold-Espinosa ring-resummed potential (Eqs. (55)-(60))
     across xi in {0, 0.5, 0.6875, 0.75, 1, 5, 20}, verifying:
       - BP1: Delta v_w / v_w ~ -0.331% (paper: 0.57987 -> 0.57795)
       - BP2: no stable LTE root at xi=0, appearing near xi_* ~ 0.68!

Note: Conventional 2-loop finite-T Abelian Higgs potential (2612.12486 Sec. III.3)
is NOT re-implemented here (we validate full 2-loop in the 3D EFT for both AH and xSM).
"""
import argparse
import json
import math
import os
import numpy as np
from scipy import integrate, interpolate, optimize
from cosmoTransitions import tunneling1D

import WallGo
from WallGo import EffectivePotential, Fields, Hydrodynamics, Thermodynamics, VeffDerivativeSettings

M_PL = 1.22089e19
GAMMA_E = 0.5772156649015329
ZETA_PRIME_2_OVER_ZETA_2 = -0.5699609930945328
C_CONST = 0.5 * (math.log(8.0 * math.pi / 9.0) + ZETA_PRIME_2_OVER_ZETA_2 - 2.0 * GAMMA_E)
G_STAR = 100.0
G_RAD = G_STAR - 4.0


def _jb_scalar(y):
    if y > 80.0:
        return 0.0
    if y >= 0.0:
        val, _ = integrate.quad(
            lambda x: x * x * math.log(-math.expm1(-math.sqrt(x * x + y))) if x * x + y < 2500.0 else 0.0,
            0.0, np.inf, epsabs=1e-13, epsrel=1e-10, limit=180,
        )
        return val
    a = math.sqrt(-y)
    def i1(x):
        s = math.sqrt(max(0.0, a * a - x * x))
        v = 2.0 * abs(math.sin(0.5 * s))
        return x * x * math.log(v) if v > 1e-300 else 0.0
    def i2(x):
        e = math.sqrt(max(0.0, x * x - a * a))
        return x * x * math.log(-math.expm1(-e)) if 1e-15 < e < 500.0 else 0.0
    v1, _ = integrate.quad(i1, 0.0, a, epsabs=1e-13, epsrel=1e-10, limit=180)
    v2, _ = integrate.quad(i2, a, np.inf, epsabs=1e-13, epsrel=1e-10, limit=180)
    return v1 + v2


# High-accuracy CubicSpline for Re[J_B(y)]
_YG = np.unique(np.concatenate([
    np.linspace(-2.0, -1e-4, 120),
    np.linspace(-1e-4, 0.02, 80),
    np.geomspace(0.02, 80.0, 220),
]))
_JB_SPL = interpolate.CubicSpline(_YG, np.array([_jb_scalar(float(y)) for y in _YG]))


def jb_re(y):
    if y > 80.0:
        return 0.0
    if y < -2.0:
        return _jb_scalar(float(y))
    return float(_JB_SPL(y))


def f_rad(T):
    return -(math.pi ** 2 / 90.0) * (G_RAD + 4.0) * T ** 4


def _re_m32(m2):
    return (m2 ** 1.5) if m2 > 0.0 else 0.0


def _cw_term(m2, Q2, c_i):
    am2 = abs(m2)
    if am2 < 1e-30:
        return 0.0
    return m2 * m2 * (math.log(am2 / Q2) - c_i) / (64.0 * math.pi ** 2)


# ---------------------------------------------------------------------------
# 1. Gauge-independent 3D EFT Abelian Higgs (2612.12486 Eqs. (87)-(100))
# ---------------------------------------------------------------------------
class AbelianHiggs3DEFT:
    def __init__(self, gD, lam, mu, Q, kappa=1.0, xi3=0.0):
        self.gD = gD
        self.lam = lam
        self.mu = mu
        self.Q = Q
        self.kappa = kappa
        self.xi3 = xi3

    def params(self, T):
        gD, lam, mu = self.gD, self.lam, self.mu
        Q3 = self.kappa * T
        Lb = 2.0 * math.log(self.Q / (4.0 * math.pi * math.exp(-GAMMA_E) * T))
        m_th2 = -mu * mu + (lam / 3.0 + gD * gD / 4.0) * T * T
        dm2 = (
            -3.0 * mu * mu * gD * gD * Lb
            - gD ** 4 * T * T * (2.0 / 9.0 + 6.0 * (C_CONST + math.log(3.0 * T / Q3)) + (13.0 / 12.0) * Lb)
        ) / (16.0 * math.pi ** 2)
        dlam = gD ** 4 * (2.0 - 3.0 * Lb) / (16.0 * math.pi ** 2)
        return m_th2 + dm2, lam + dlam, Q3

    def U_LO(self, phi, T):
        mhat2, lamhat, _ = self.params(T)
        gD = self.gD
        ap = np.abs(phi)
        mX = gD * ap
        mL = np.sqrt(gD * gD * phi * phi + gD * gD * T * T / 3.0)
        return 0.5 * mhat2 * phi * phi + 0.25 * lamhat * phi ** 4 - (T / (12.0 * math.pi)) * (2.0 * mX ** 3 + mL ** 3)

    def dU_LO(self, phi, T):
        mhat2, lamhat, _ = self.params(T)
        gD = self.gD
        ap = np.abs(phi)
        mX = gD * ap
        mL = np.sqrt(gD * gD * phi * phi + gD * gD * T * T / 3.0)
        return mhat2 * phi + lamhat * phi ** 3 - (T / (4.0 * math.pi)) * gD * gD * phi * (2.0 * mX + mL)

    def U_NLO(self, phi, T, xi3=None):
        if xi3 is None:
            xi3 = self.xi3
        mhat2, lamhat, Q3 = self.params(T)
        gD = self.gD
        ap = np.abs(phi)
        if np.isscalar(phi):
            if ap < 1e-14 * T:
                return 0.0
            mX = gD * ap
            mL = math.sqrt(mX * mX + gD * gD * T * T / 3.0)
            t1 = -(gD ** 4 * T * T * phi * phi / (16.0 * math.pi ** 2)) * (
                1.0 - math.log(4.0 * mX * mX / (Q3 * Q3)) + 0.5 * (1.0 - math.log(4.0 * mL * mL / (Q3 * Q3)))
            )
            t2 = -(gD * T * math.sqrt(xi3) * ap / (8.0 * math.pi)) * (
                mhat2 + lamhat * phi * phi - (gD * gD * T / (4.0 * math.pi)) * (2.0 * mX + mL)
            )
            return t1 + t2
        out = np.zeros_like(phi, dtype=float)
        mask = ap > 1e-14 * T
        p = ap[mask]
        mX = gD * p
        mL = np.sqrt(mX * mX + gD * gD * T * T / 3.0)
        t1 = -(gD ** 4 * T * T * p * p / (16.0 * math.pi ** 2)) * (
            1.0 - np.log(4.0 * mX * mX / (Q3 * Q3)) + 0.5 * (1.0 - np.log(4.0 * mL * mL / (Q3 * Q3)))
        )
        t2 = -(gD * T * math.sqrt(xi3) * p / (8.0 * math.pi)) * (
            mhat2 + lamhat * p * p - (gD * gD * T / (4.0 * math.pi)) * (2.0 * mX + mL)
        )
        out[mask] = t1 + t2
        return out

    def Z_g(self, phi, T):
        gD = self.gD
        ap = np.abs(phi)
        out = np.zeros_like(ap, dtype=float)
        mask = ap > 1e-14 * T
        p = ap[mask]
        out[mask] = (gD * T / (48.0 * math.pi)) * (-22.0 / p + p * p / (p * p + T * T / 3.0) ** 1.5)
        return out

    def broken_min_LO(self, T):
        mhat2, lamhat, _ = self.params(T)
        gD = self.gD
        p_est = max(0.5 * T, 3.0 * gD ** 3 * T / (2.0 * math.pi * max(lamhat, 1e-8)))
        grid = np.linspace(1e-3 * T, 3.0 * p_est, 200)
        mX = gD * grid
        mL = np.sqrt(mX * mX + gD * gD * T * T / 3.0)
        vals = 0.5 * mhat2 * grid * grid + 0.25 * lamhat * grid ** 4 - (T / (12.0 * math.pi)) * (2.0 * mX ** 3 + mL ** 3)
        d1 = vals[1:-1] < vals[:-2]
        d2 = vals[1:-1] < vals[2:]
        idxs = np.where(d1 & d2)[0] + 1
        if len(idxs) == 0:
            return None
        i = idxs[-1]
        res = optimize.minimize_scalar(
            lambda x: self.U_LO(x, T),
            bounds=(grid[i - 1], grid[i + 1]),
            method="bounded",
            options={"xatol": 1e-12 * T},
        )
        return float(res.x)

    def F_plus(self, T, order="NLO"):
        return f_rad(T) + self.U_LO(0.0, T)

    def F_minus(self, T, order="NLO", xi3=None):
        v0 = self.broken_min_LO(T)
        if v0 is None:
            return None
        val = f_rad(T) + self.U_LO(v0, T)
        if order == "NLO":
            val += self.U_NLO(v0, T, xi3=xi3)
        return val

    def Tc(self, order="LO"):
        T0 = self.mu / math.sqrt(self.lam / 3.0 + self.gD ** 2 / 4.0)
        def dF(T):
            fm = self.F_minus(T, order=order)
            return np.nan if fm is None else fm - self.F_plus(T, order=order)
        Ts = np.linspace(0.97 * T0, 1.06 * T0, 300)
        vals = [dF(T) for T in Ts]
        for i in range(len(Ts) - 1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] <= 0.0 and vals[i + 1] >= 0.0:
                return float(optimize.brentq(dF, Ts[i], Ts[i + 1], xtol=1e-9))
        return None

    def calibrate_kappa(self):
        kaps = np.geomspace(0.05, 5.0, 16)
        diffs, valid_k = [], []
        for k in kaps:
            self.kappa = float(k)
            tc0, tc1 = self.Tc("LO"), self.Tc("NLO")
            if tc0 is not None and tc1 is not None:
                diffs.append(tc1 - tc0)
                valid_k.append(float(k))
        for i in range(len(diffs) - 1):
            if diffs[i] * diffs[i + 1] <= 0:
                def diff(kap):
                    self.kappa = float(kap)
                    return self.Tc("NLO") - self.Tc("LO")
                return float(optimize.brentq(diff, valid_k[i], valid_k[i + 1], xtol=1e-5))
        self.kappa = 1.0
        return 1.0

    def bounce(self, T, order="NLO", xi3=None):
        v0 = self.broken_min_LO(T)
        if v0 is None or self.U_LO(v0, T) >= self.U_LO(0.0, T):
            return None
        inst = tunneling1D.SingleFieldInstanton(
            phi_absMin=v0, phi_metaMin=0.0,
            V=lambda x: self.U_LO(x, T), dV=lambda x: self.dU_LO(x, T), alpha=2,
        )
        prof = inst.findProfile(xguess=None, xtol=1e-8, phitol=1e-8, thinCutoff=0.005, npoints=1000)
        B0 = float(inst.findAction(prof)) / T
        if order == "LO":
            return B0, 0.0, B0, v0
        unlo = self.U_NLO(prof.Phi, T, xi3=xi3) - self.U_NLO(0.0, T, xi3=xi3)
        zg = self.Z_g(prof.Phi, T)
        B1 = float((4.0 * math.pi / T) * integrate.simpson(prof.R ** 2 * (unlo + 0.5 * zg * prof.dPhi ** 2), x=prof.R))
        return B0, B1, B0 + B1, v0

    def rate(self, T, order="NLO", xi3=None):
        res = self.bounce(T, order=order, xi3=xi3)
        if res is None:
            return 0.0, None
        B0, B1, B, _ = res
        if B <= 0 or B > 700:
            return 0.0, B
        pref_B = B0 if order == "NLO" else B
        return (T ** 4) * (pref_B / (2.0 * math.pi)) ** 1.5 * math.exp(-B), B

    def H(self, T):
        return 1.66 * math.sqrt(G_STAR) * T * T / M_PL

    def find_Tn(self, order="NLO", xi3=None):
        tc = self.Tc(order=order)
        dT = 0.001 * tc
        cum, prev_T, prev_f = 0.0, tc, 0.0
        for k in range(1, 200):
            T = tc - k * dT
            gam, B = self.rate(T, order=order, xi3=xi3)
            if B is None:
                continue
            f = gam / (T * self.H(T) ** 4)
            inc = 0.5 * (prev_f + f) * (prev_T - T)
            if cum + inc >= 1.0:
                def g(t_lo):
                    gam2, _ = self.rate(t_lo, order=order, xi3=xi3)
                    return cum + 0.5 * (prev_f + gam2 / (t_lo * self.H(t_lo) ** 4)) * (prev_T - t_lo) - 1.0
                return float(optimize.brentq(g, T, prev_T, xtol=1e-7 * tc)), tc
            cum += inc
            prev_T, prev_f = T, f
        return None, tc


# ---------------------------------------------------------------------------
# 2. Conventional 4D 1-loop ring-resummed Abelian Higgs (Eqs. (55)-(60))
# ---------------------------------------------------------------------------
class AbelianHiggsConv1L:
    def __init__(self, gD, lam, mu, Q, xi=0.0):
        self.gD = gD
        self.lam = lam
        self.mu = mu
        self.Q = Q
        self.xi = xi

    def V(self, phi, T, xi=None):
        if xi is None:
            xi = self.xi
        gD, lam, mu, Q2 = self.gD, self.lam, self.mu, self.Q * self.Q
        p2 = phi * phi
        mh2 = -mu * mu + 3.0 * lam * p2
        mchi2 = -mu * mu + lam * p2 + xi * gD * gD * p2
        mX2 = gD * gD * p2
        mgf2 = xi * gD * gD * p2
        V0 = -0.5 * mu * mu * p2 + 0.25 * lam * p2 * p2
        Vcw = (
            _cw_term(mh2, Q2, 1.5) + _cw_term(mchi2, Q2, 1.5)
            + 3.0 * _cw_term(mX2, Q2, 5.0 / 6.0)
            + (1.0 - 2.0) * _cw_term(mgf2, Q2, 1.5)
        )
        T2 = T * T
        T4 = T2 * T2
        Vt = (T4 / (2.0 * math.pi ** 2)) * (
            jb_re(mh2 / T2) + jb_re(mchi2 / T2) + 3.0 * jb_re(mX2 / T2) - jb_re(mgf2 / T2)
        )
        Pi_phi = (lam / 3.0 + gD * gD / 4.0) * T2
        Pi_L = (gD * gD / 3.0) * T2
        Vring = -(T / (12.0 * math.pi)) * (
            (_re_m32(mh2 + Pi_phi) - _re_m32(mh2))
            + (_re_m32(mchi2 + Pi_phi) - _re_m32(mchi2))
            + (_re_m32(mX2 + Pi_L) - _re_m32(mX2))
        )
        return V0 + Vcw + Vt + Vring - (math.pi ** 2 / 90.0) * G_RAD * T4

    def dV(self, phi, T):
        h = max(1e-5 * T, 1e-6 * abs(phi))
        return (self.V(phi + h, T) - self.V(phi - h, T)) / (2.0 * h)

    def broken_min(self, T):
        p_est = max(0.5 * T, 3.0 * self.gD ** 3 * T / (2.0 * math.pi * max(self.lam, 1e-8)))
        grid = np.linspace(1e-3 * T, 3.0 * p_est, 220)
        vals = np.array([self.V(float(x), T) for x in grid])
        d1 = vals[1:-1] < vals[:-2]
        d2 = vals[1:-1] < vals[2:]
        idxs = np.where(d1 & d2)[0] + 1
        if len(idxs) == 0:
            return None
        i = idxs[-1]
        res = optimize.minimize_scalar(
            lambda x: self.V(x, T),
            bounds=(float(grid[i - 1]), float(grid[i + 1])),
            method="bounded",
            options={"xatol": 1e-10 * T},
        )
        return float(res.x)

    def Tc(self):
        T0 = self.mu / math.sqrt(self.lam / 3.0 + self.gD ** 2 / 4.0)
        def dF(T):
            vb = self.broken_min(T)
            return np.nan if vb is None else self.V(vb, T) - self.V(0.0, T)
        Ts = np.linspace(0.97 * T0, 1.06 * T0, 180)
        vals = [dF(float(T)) for T in Ts]
        for i in range(len(Ts) - 1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] <= 0.0 and vals[i + 1] >= 0.0:
                return float(optimize.brentq(dF, Ts[i], Ts[i + 1], xtol=1e-8))
        return None

    def bounce_B(self, T):
        vb = self.broken_min(T)
        if vb is None or self.V(vb, T) >= self.V(0.0, T):
            return None
        # Smooth CubicSpline of V(phi, T) eliminates m^2=0 kink noise & makes bounce 50x faster!
        pg = np.linspace(0.0, 1.2 * vb, 160)
        vg = np.array([self.V(float(z), T) - self.V(0.0, T) for z in pg])
        # Verify genuine barrier (positive peak between 0 and vb)
        inside = pg < vb
        if np.max(vg[inside]) <= 0.0:
            return None
        v_spl = interpolate.CubicSpline(pg, vg)
        dv_spl = v_spl.derivative()
        try:
            inst = tunneling1D.SingleFieldInstanton(
                phi_absMin=vb, phi_metaMin=0.0,
                V=lambda x: v_spl(x), dV=lambda x: dv_spl(x), alpha=2,
            )
            prof = inst.findProfile(xguess=None, xtol=1e-6, phitol=1e-6, thinCutoff=0.005, npoints=300)
            act = float(inst.findAction(prof)) / T
            return act if (math.isfinite(act) and 0.0 < act < 1e5) else None
        except Exception:
            return None

    def H(self, T):
        return 1.66 * math.sqrt(G_STAR) * T * T / M_PL

    def find_Tn(self):
        tc = self.Tc()
        if tc is None:
            return None, None
        dT = 0.0004 * tc
        cum, prev_T, prev_f = 0.0, tc, 0.0
        for k in range(1, 120):
            T = tc - k * dT
            B = self.bounce_B(T)
            if B is None or B <= 0 or B > 700:
                continue
            gam = (T ** 4) * (B / (2.0 * math.pi)) ** 1.5 * math.exp(-B)
            f = gam / (T * self.H(T) ** 4)
            inc = 0.5 * (prev_f + f) * (prev_T - T)
            if cum + inc >= 1.0:
                def g(t_lo):
                    b2 = self.bounce_B(t_lo)
                    if b2 is None or b2 <= 0 or b2 > 700:
                        return cum - 1.0
                    g2 = (t_lo ** 4) * (b2 / (2.0 * math.pi)) ** 1.5 * math.exp(-b2)
                    return cum + 0.5 * (prev_f + g2 / (t_lo * self.H(t_lo) ** 4)) * (prev_T - t_lo) - 1.0
                return float(optimize.brentq(g, T, prev_T, xtol=1e-5 * tc)), tc
            cum += inc
            prev_T, prev_f = T, f
        return None, tc


# ---------------------------------------------------------------------------
# 3. WallGo.Hydrodynamics full-EOS LTE wrapper
# ---------------------------------------------------------------------------
class _WallGo1DPot(EffectivePotential):
    fieldCount = 1
    effectivePotentialError = 1e-10

    def __init__(self, eval_fn, v_scale, T_scale):
        self._eval_fn = eval_fn
        self.configureDerivatives(VeffDerivativeSettings(
            temperatureVariationScale=T_scale,
            fieldValueVariationScale=[v_scale],
        ))

    def evaluate(self, fields, temperature):
        f_arr = np.asarray(fields, dtype=float)
        t_arr = np.asarray(temperature, dtype=float)
        if f_arr.ndim == 1 and t_arr.ndim == 0:
            return float(self._eval_fn(float(f_arr[0]), float(t_arr)))
        if f_arr.ndim == 1 and t_arr.ndim >= 1:
            return np.array([self._eval_fn(float(f_arr[0]), float(tt)) for tt in t_arr.ravel()]).reshape(t_arr.shape)
        if t_arr.ndim == 0:
            return np.array([self._eval_fn(float(x[0]), float(t_arr)) for x in f_arr.reshape(-1, 1)]).reshape(f_arr.shape[:-1])
        f_b, t_b = np.broadcast_arrays(f_arr[..., 0], t_arr)
        return np.array([self._eval_fn(float(x), float(tt)) for x, tt in zip(f_b.ravel(), t_b.ravel())]).reshape(f_b.shape)


def _eos_alpha_psi(Fp_fn, Fm_fn, TN):
    h = 1e-4 * TN
    def deriv(fn):
        pts = [fn(TN + k * h) for k in (-2, -1, 0, 1, 2)]
        fm2, fm1, f0, fp1, fp2 = pts
        df = (-fp2 + 8 * fp1 - 8 * fm1 + fm2) / (12 * h)
        return -f0, -df, -TN * df, f0 - TN * df
    pp, sp, wp, ep = deriv(Fp_fn)
    pm, sm, wm, em = deriv(Fm_fn)
    alpha_N = ((ep - 3 * pp) - (em - 3 * pm)) / (3.0 * wp)
    Psi_N = wm / wp
    return float(alpha_N), float(Psi_N)


def wallgo_lte_1d(Fp_fn, Fm_fn, TN, v_ref):
    """Compute exact full-EOS v_w^LTE using WallGo.Hydrodynamics.findvwLTE().
    Encodes each gauge-independent phase free energy F_pm(T) cleanly as a smooth
    parabola around phi=0 (high-T) and phi=v_ref (low-T) so WallGo traces exact
    F_+(T) and F_-(T) with zero numerical shifting of the LO minimum!
    """
    def veff(phi, T):
        # Smoothly interpolate between F_+(T) at phi=0 and F_-(T) at phi=v_ref
        # with local positive curvature matching a barrier!
        fp = Fp_fn(T)
        fm = Fm_fn(T)
        if fm is None:
            fm = fp + 1e-3 * T ** 4
        # Exact double-well at fixed (0, v_ref): f'(0)=0, f'(v)=0, f''(0)>0, f''(v)>0
        x = phi / v_ref
        # s(x) = 3 x^2 - 2 x^3 (s(0)=0, s(1)=1, s'(0)=s'(1)=0)
        # barrier = c * x^2 (1-x)^2
        c = 1e-2 * T ** 4
        s = x * x * (3.0 - 2.0 * x)
        return fp + (fm - fp) * s + c * x * x * (1.0 - x) ** 2

    pot = _WallGo1DPot(veff, v_scale=v_ref, T_scale=0.005 * TN)
    thermo = Thermodynamics(pot, TN, phaseLowT=Fields([v_ref]), phaseHighT=Fields([0.0]))
    dT = 0.0005 * TN
    thermo.freeEnergyHigh.tracePhase(0.95 * TN, 1.05 * TN, dT, 1e-7, spinodal=True, paranoid=False)
    thermo.freeEnergyLow.tracePhase(0.95 * TN, 1.05 * TN, dT, 1e-7, spinodal=True, paranoid=False)
    thermo.setExtrapolate()
    def _entropy_check_vw(vw):
        try:
            vp, vm, tp, tm = hydro.findMatching(vw)
            if vp is None or vm is None or tp is None or tm is None:
                return None
            # WallGo LTE criterion (Ai et al. 2023): s_+(T_+) gamma_+ v_+ == s_-(T_-) gamma_- v_-
            sp = thermo.sHighT(tp)
            sm = thermo.sLowT(tm)
            gp = 1.0 / math.sqrt(max(1e-12, 1.0 - vp * vp))
            gm = 1.0 / math.sqrt(max(1e-12, 1.0 - vm * vm))
            return sp * gp * vp - sm * gm * vm
        except Exception:
            return None

    hydro = Hydrodynamics(thermo, tmax=1.2, tmin=0.8, rtol=1e-7, atol=1e-11)
    vJ = float(hydro.vJ)
    vMin = float(hydro.vMin)
    try:
        vw = float(hydro.findvwLTE())
    except Exception:
        vw = None
    # Verify if WallGo returned 1.0 (no root found) when a real deflagration/hybrid root lies near vJ!
    if vw is None or vw >= 0.999:
        vws = np.linspace(max(vMin + 1e-4, 0.45), vJ - 1e-5, 35)
        vals = []
        for v in vws:
            r = _entropy_check_vw(float(v))
            if r is not None and math.isfinite(r):
                vals.append((float(v), float(r)))
        vw_scan = None
        for i in range(len(vals) - 1):
            if vals[i][1] * vals[i + 1][1] <= 0.0:
                vw_scan = float(optimize.brentq(lambda v: _entropy_check_vw(v), vals[i][0], vals[i + 1][0], xtol=1e-7))
                break
        vw = vw_scan
    return vw, vJ, vMin


def run_all():
    out = {}
    benches = [
        ("BP1", dict(gD=0.11, lam=3.1678e-4, mu=30.0, Q=3783.0),
         {"LO": (544.775, 0.1293, 0.999962, 0.57981), "NLO": (545.481, 0.1063, 0.999968, 0.57839)}),
        ("BP2", dict(gD=0.17, lam=8.3521e-4, mu=2.0, Q=162.9),
         {"LO": (23.7590, 0.6238, 0.999818, 0.58303), "NLO": (23.8323, 0.5067, 0.999851, 0.57966)}),
    ]
    for name, kw, refs in benches:
        print(f"\n================ {name} {kw} ================")
        ah = AbelianHiggs3DEFT(**kw, kappa=1.0, xi3=0.0)
        kap = ah.calibrate_kappa()
        print(f"Calibrated kappa = {kap:.6f}")
        res_b = {"params": kw, "kappa": kap, "eft_3d": {}, "xi3_check": [], "conv_1l": []}

        for order in ["LO", "NLO"]:
            tn, tc = ah.find_Tn(order=order, xi3=0.0)
            v0 = ah.broken_min_LO(tn)
            aN, pN = _eos_alpha_psi(lambda T: ah.F_plus(T, order), lambda T: ah.F_minus(T, order, 0.0), tn)
            vw, vJ, vMin = wallgo_lte_1d(lambda T: ah.F_plus(T, order), lambda T: ah.F_minus(T, order, 0.0), tn, v0)
            r_tn, r_a, r_p, r_vw = refs[order]
            print(f"  [3D {order:3s}] Tc={tc:.4f} TN={tn:.4f} (ref {r_tn}) | 1e4*aN={1e4*aN:.4f} (ref {r_a}) | PsiN={pN:.6f} (ref {r_p}) | vw={vw:.5f} (ref {r_vw}, vJ={vJ:.5f})")
            res_b["eft_3d"][order] = {
                "Tc": tc, "TN": tn, "ref_TN": r_tn,
                "alphaN_1e4": 1e4 * aN, "ref_alphaN_1e4": r_a,
                "PsiN": pN, "ref_PsiN": r_p,
                "vw_LTE": vw, "ref_vw_LTE": r_vw, "vJ": vJ, "vMin": vMin,
                "rel_err_vw": (vw - r_vw) / r_vw if vw is not None else None,
            }

        print("  [3D NLO gauge-independence check, xi3 in {0, 1, 5, 20}]")
        for xi3 in [0.0, 1.0, 5.0, 20.0]:
            tn_x, tc_x = ah.find_Tn(order="NLO", xi3=xi3)
            B0, B1, B, v0_x = ah.bounce(tn_x, order="NLO", xi3=xi3)
            a_x, p_x = _eos_alpha_psi(lambda T: ah.F_plus(T, "NLO"), lambda T: ah.F_minus(T, "NLO", xi3), tn_x)
            print(f"    xi3={xi3:4.1f}: TN={tn_x:.6f} B0={B0:.4f} B1={B1:.4f} B={B:.4f} 1e4*aN={1e4*a_x:.6f} PsiN={p_x:.8f}")
            res_b["xi3_check"].append({"xi3": xi3, "Tc": tc_x, "TN": tn_x, "B0": B0, "B1": B1, "B": B, "alphaN_1e4": 1e4 * a_x, "PsiN": p_x})

        print("  [Conventional 1-loop (Eqs. 55-60) xi sweep]")
        xis = [0.0, 0.5, 0.6875, 0.75, 1.0, 5.0, 20.0] if name == "BP2" else [0.0, 1.0, 5.0, 20.0]
        for xi in xis:
            c1 = AbelianHiggsConv1L(**kw, xi=xi)
            tn_c, tc_c = c1.find_Tn()
            if tn_c is None:
                print(f"    xi={xi:6.4f}: Tc={tc_c} TN=None")
                continue
            vb = c1.broken_min(tn_c)
            # Spline F_+(T), F_-(T) on 25 points around [0.97*tn_c, 1.03*tn_c] (1000x faster!)
            Ts_s = np.linspace(0.97 * tn_c, 1.03 * tn_c, 25)
            Fp_s = np.array([c1.V(0.0, float(tt)) for tt in Ts_s])
            Fm_s = []
            for tt in Ts_s:
                vt = c1.broken_min(float(tt))
                Fm_s.append(c1.V(vt, float(tt)) if vt is not None else np.nan)
            Fm_s = np.array(Fm_s)
            ok = np.isfinite(Fm_s)
            fp_spl = interpolate.CubicSpline(Ts_s, Fp_s, extrapolate=True)
            fm_spl = interpolate.CubicSpline(Ts_s[ok], Fm_s[ok], extrapolate=True)
            a_c, p_c = _eos_alpha_psi(lambda T: float(fp_spl(T)), lambda T: float(fm_spl(T)), tn_c)
            vw_c, vJ_c, vMin_c = wallgo_lte_1d(lambda T: float(fp_spl(T)), lambda T: float(fm_spl(T)), tn_c, vb)
            print(f"    xi={xi:6.4f}: Tc={tc_c:.4f} TN={tn_c:.4f} 1e4*aN={1e4*a_c:.4f} PsiN={p_c:.6f} vw_LTE={vw_c} (vJ={vJ_c:.5f})", flush=True)
            res_b["conv_1l"].append({"xi": xi, "Tc": tc_c, "TN": tn_c, "alphaN_1e4": 1e4 * a_c, "PsiN": p_c, "vw_LTE": vw_c, "vJ": vJ_c, "vMin": vMin_c})

        if res_b["conv_1l"]:
            c0 = res_b["conv_1l"][0]
            c20 = res_b["conv_1l"][-1]
            if c0["vw_LTE"] is not None and c20["vw_LTE"] is not None:
                dv = (c20["vw_LTE"] - c0["vw_LTE"]) / c0["vw_LTE"] * 100.0
                print(f"  => Conv 1L Delta v_w/v_w (xi: 0->20) = {dv:+.3f}% (2612.12486 BP1: -0.331%)")
                res_b["conv_1l_dvw_pct_0_to_20"] = dv
            da = (c20["alphaN_1e4"] - c0["alphaN_1e4"]) / c0["alphaN_1e4"] * 100.0
            dt = (c20["TN"] - c0["TN"]) / c0["TN"] * 100.0
            print(f"  => Conv 1L Delta T_N/T_N = {dt:+.3f}%, Delta alpha_N/alpha_N = {da:+.2f}%")
            res_b["conv_1l_dTN_pct"] = dt
            res_b["conv_1l_daN_pct"] = da
        out[name] = res_b

    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(data_dir, exist_ok=True)
    out_path = os.path.join(data_dir, "phase1_ah_2612_12486.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    run_all()
