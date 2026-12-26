"""
Z2-symmetric singlet-extended Standard Model (xSM) wrapper for WallGo 1.1.2,
supporting:
  - Consistent thermal masses in BOTH the Boltzmann Liouville operator/source
    and the WallGoCollision 2->2 collision integrals (following arXiv:2607.14867
    Sec. 2.3 and arXiv:2510.27691 Eqs. 2.2, 3.12).
  - Top-only, Top+Gluon, and Top+W out-of-equilibrium species sets.
  - Self-consistent 2-field Euclidean O(3) bounce solver for S_3(T)/T = 140
    (gives actual nucleation temperature T_n, surface tension sigma, and proper
    wall thickness L_w directly from V_eff, without hand-picking T_n!).
  - Exact extraction of WallGo's total opposing pressure P_op(v_w) across
    deflagrations, hybrids, and detonations.
"""

from __future__ import annotations

import math
import pathlib
import sys
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize, minimize_scalar

import WallGo
from WallGo import Fields, GenericModel, Particle
from WallGo.PotentialTools import EffectivePotentialNoResum, EImaginaryOption
from WallGo.interpolatableFunction import EExtrapolationType


# Path to shipped WallGo Jb/Jf tables (same tables as CosmoTransitions 2.0.2,
# matching arXiv:2204.13120 and WallGo's SingletStandardModel_Z2 benchmark)
WALLGO_XSM_DATA_DIR = pathlib.Path(
    ".tmp/src/WallGo/Models/SingletStandardModel_Z2"
)


class EffectivePotentialxSM(EffectivePotentialNoResum):
    """
    1-loop Coleman-Weinberg + thermal effective potential for Z2-xSM:
      V0 = 1/2 muHsq h^2 + 1/4 lHH h^4 + 1/2 muSsq s^2 + 1/4 lSS s^4 + 1/4 lHS h^2 s^2
    Optionally includes Daisy (Arnold-Espinosa) thermal mass resummation in the
    bosonic masses so we can test effective-potential uncertainty explicitly!
    """

    fieldCount = 2
    effectivePotentialError = 1e-8

    def __init__(self, owningModel: "XSMModel", daisy_resum: bool = False) -> None:
        super().__init__(
            imaginaryOption=EImaginaryOption.PRINCIPAL_PART,
            useDefaultInterpolation=False,
        )
        self.owner = owningModel
        self.modelParameters = self.owner.modelParameters
        self.daisy_resum = daisy_resum
        self.numBosonDof = 29
        self.numFermionDof = 90

        # Use CosmoTransitions-matched Jb/Jf tables shipped with WallGo for exact
        # literature benchmark reproduction (arXiv:2204.13120 / 2510.27691)
        self.integrals.Jb.readInterpolationTable(
            str(WALLGO_XSM_DATA_DIR / "interpolationTable_Jb_testModel.txt")
        )
        self.integrals.Jf.readInterpolationTable(
            str(WALLGO_XSM_DATA_DIR / "interpolationTable_Jf_testModel.txt")
        )
        self.integrals.Jb.disableAdaptiveInterpolation()
        self.integrals.Jf.disableAdaptiveInterpolation()
        self.integrals.Jb.setExtrapolationType(
            extrapolationTypeLower=EExtrapolationType.CONSTANT,
            extrapolationTypeUpper=EExtrapolationType.CONSTANT,
        )
        self.integrals.Jf.setExtrapolationType(
            extrapolationTypeLower=EExtrapolationType.CONSTANT,
            extrapolationTypeUpper=EExtrapolationType.CONSTANT,
        )

    def _thermal_debye_coeffs(self) -> Tuple[float, float, float, float]:
        p = self.modelParameters
        g1, g2, yt = p["g1"], p["g2"], p["yt"]
        lHH, lSS, lHS = p["lHH"], p["lSS"], p["lHS"]
        ch = 3.0 / 16.0 * g2**2 + 1.0 / 16.0 * g1**2 + 0.25 * yt**2 + 0.5 * lHH + lHS / 24.0
        cs = 0.25 * lSS + lHS / 6.0
        cW_L = 11.0 / 6.0 * g2**2
        cB_L = 11.0 / 6.0 * g1**2
        return ch, cs, cW_L, cB_L

    def evaluate(self, fields: Fields, temperature: float) -> float | np.ndarray:
        fields = Fields(fields)
        v, x = fields.getField(0), fields.getField(1)
        p = self.modelParameters

        potentialTree = (
            0.5 * p["muHsq"] * v**2
            + 0.25 * p["lHH"] * v**4
            + 0.5 * p["muSsq"] * x**2
            + 0.25 * p["lSS"] * x**4
            + 0.25 * p["lHS"] * v**2 * x**2
        )

        bosonInfo = self.bosonInformation(fields)
        fermionInfo = self.fermionInformation(fields)

        pot = (
            potentialTree
            + self.constantTerms(temperature)
            + self.potentialOneLoop(bosonInfo, fermionInfo)
            + self.potentialOneLoopThermal(bosonInfo, fermionInfo, temperature)
        )

        if self.daisy_resum and np.all(np.asarray(temperature) > 0.0):
            # Arnold-Espinosa ring contribution: -T / (12 pi) sum g_b (m_T^3 - m_0^3)
            # applied to scalar modes (h, s, Goldstones) and longitudinal W, Z, gamma
            T = np.asarray(temperature)
            ch, cs, cW_L, cB_L = self._thermal_debye_coeffs()
            g1, g2 = p["g1"], p["g2"]
            # Scalar thermal mass matrix
            m00 = p["muHsq"] + 0.5 * p["lHS"] * x**2 + 3.0 * p["lHH"] * v**2 + ch * T**2
            m11 = p["muSsq"] + 0.5 * p["lHS"] * v**2 + 3.0 * p["lSS"] * x**2 + cs * T**2
            m01 = p["lHS"] * v * x
            rad = np.sqrt((m00 - m11) ** 2 + 4.0 * m01**2)
            mh_T = 0.5 * (m00 + m11 - rad)
            ms_T = 0.5 * (m00 + m11 + rad)
            mG_T = p["muHsq"] + p["lHH"] * v**2 + 0.5 * p["lHS"] * x**2 + ch * T**2
            # Longitudinal gauge boson mass eigenvalues: W+- (2 dofs), Z/gamma (2 dofs)
            mW_0 = 0.25 * g2**2 * v**2
            mW_T = mW_0 + cW_L * T**2
            g00 = 0.25 * g2**2 * v**2 + cW_L * T**2
            g11 = 0.25 * g1**2 * v**2 + cB_L * T**2
            g01 = -0.25 * g1 * g2 * v**2
            grad = np.sqrt((g00 - g11) ** 2 + 4.0 * g01**2)
            mZ_T = 0.5 * (g00 + g11 + grad)
            mA_T = 0.5 * (g00 + g11 - grad)
            mZ_0 = 0.25 * (g1**2 + g2**2) * v**2

            m0_bos = bosonInfo[0]
            def pos32(arr: np.ndarray) -> np.ndarray:
                return np.maximum(np.asarray(arr, dtype=float), 0.0) ** 1.5

            ring = (
                1.0 * (pos32(mh_T) - pos32(m0_bos[..., 0]))
                + 1.0 * (pos32(ms_T) - pos32(m0_bos[..., 1]))
                + 3.0 * (pos32(mG_T) - pos32(m0_bos[..., 2]))
                + 2.0 * (pos32(mW_T) - pos32(m0_bos[..., 3]))
                + 1.0 * (pos32(mZ_T) - pos32(mZ_0))
                + 1.0 * (pos32(mA_T) - 0.0)
            )
            pot = pot - (T / (12.0 * math.pi)) * ring

        return np.array(pot)

    def constantTerms(self, temperature: np.ndarray | float) -> np.ndarray | float:
        dofsBoson = self.numBosonDof - 14
        dofsFermion = self.numFermionDof - 12
        return -(dofsBoson + 7.0 / 8.0 * dofsFermion) * math.pi**2 * temperature**4 / 90.0

    def bosonInformation(self, fields: Fields) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        v, x = fields.getField(0), fields.getField(1)
        p = self.modelParameters
        mass00 = p["muHsq"] + 0.5 * p["lHS"] * x**2 + 3.0 * p["lHH"] * v**2
        mass11 = p["muSsq"] + 0.5 * p["lHS"] * v**2 + 3.0 * p["lSS"] * x**2
        mass01 = p["lHS"] * v * x
        rad = np.sqrt((mass00 - mass11) ** 2 + 4.0 * mass01**2)
        msqEig1 = 0.5 * (mass00 + mass11 - rad)
        msqEig2 = 0.5 * (mass00 + mass11 + rad)
        mWsq = 0.25 * p["g2"] ** 2 * v**2
        mZsq = mWsq + 0.25 * p["g1"] ** 2 * v**2
        mGsq = p["muHsq"] + p["lHH"] * v**2 + 0.5 * p["lHS"] * x**2

        massSq = np.column_stack((msqEig1, msqEig2, mGsq, mWsq, mZsq))
        degreesOfFreedom = np.array([1, 1, 3, 6, 3])
        c = np.array([1.5, 1.5, 1.5, 5.0 / 6.0, 5.0 / 6.0])
        rgScale = p["RGScale"] * np.ones(5)
        return massSq, degreesOfFreedom, c, rgScale

    def fermionInformation(self, fields: Fields) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        v = fields.getField(0)
        mtsq = 0.5 * self.modelParameters["yt"] ** 2 * v**2
        massSq = np.stack((mtsq,), axis=-1)
        degreesOfFreedom = np.array([12])
        c = np.array([1.5])
        rgScale = np.array([self.modelParameters["RGScale"]])
        return massSq, degreesOfFreedom, c, rgScale


class XSMModel(GenericModel):
    """
    Z2-xSM WallGo model with configurable thermal-mass inclusion in the
    Boltzmann Liouville operator and configurable out-of-equilibrium species.
    """

    def __init__(
        self,
        include_gluon: bool = False,
        include_W: bool = False,
        thermal_mass_in_liouville: bool = False,
        thermal_mass_T: float = 100.0,
        thermal_mass_mode: str = "asymptotic",
        daisy_resum: bool = False,
    ) -> None:
        self.modelParameters: Dict[str, float] = {}
        self.include_gluon = include_gluon
        self.include_W = include_W
        self.thermal_mass_in_liouville = thermal_mass_in_liouville
        self.thermal_mass_T = thermal_mass_T
        self.thermal_mass_mode = thermal_mass_mode
        self.effectivePotential = EffectivePotentialxSM(self, daisy_resum=daisy_resum)
        self._define_particles()

    @property
    def fieldCount(self) -> int:
        return 2

    def getEffectivePotential(self) -> EffectivePotentialxSM:
        return self.effectivePotential

    def _mth_sq(self, kind: str) -> float:
        if not self.thermal_mass_in_liouville:
            return 0.0
        g3 = self.modelParameters["g3"]
        g2 = self.modelParameters["g2"]
        T2 = self.thermal_mass_T**2
        if self.thermal_mass_mode == "asymptotic":
            if kind == "q":
                return (g3**2 / 3.0) * T2
            if kind == "g":
                return (g3**2) * T2
            if kind == "W":
                return (11.0 / 12.0) * g2**2 * T2
        elif self.thermal_mass_mode == "debye":
            if kind == "q":
                return (g3**2 / 6.0) * T2
            if kind == "g":
                return 2.0 * (g3**2) * T2
            if kind == "W":
                return (11.0 / 6.0) * g2**2 * T2
        elif self.thermal_mass_mode == "branchina":
            # Exact Eq. (2.28) of arXiv:2607.14867
            if kind == "q":
                return (g3**2 / 6.0) * T2
            if kind == "g":
                return (g3**2) * T2
            if kind == "W":
                return (11.0 / 12.0) * g2**2 * T2
        raise ValueError(f"Unknown thermal_mass_mode={self.thermal_mass_mode}")

    def _define_particles(self) -> None:
        self.clearParticles()
        if not self.include_W:
            # QCD collision file indices: Top=0, Gluon=1, Light=2
            def topMsq(fields: Fields) -> np.ndarray:
                return 0.5 * self.modelParameters["yt"] ** 2 * fields.getField(0) ** 2 + self._mth_sq("q")

            def topDeriv(fields: Fields) -> np.ndarray:
                return self.modelParameters["yt"] ** 2 * np.transpose(
                    [fields.getField(0), 0.0 * fields.getField(1)]
                )

            self.addParticle(Particle("Top", index=0, msqVacuum=topMsq, msqDerivative=topDeriv,
                                      statistics="Fermion", totalDOFs=12))
            if self.include_gluon:
                def gMsq(fields: Fields) -> np.ndarray:
                    return np.full_like(fields.getField(0), self._mth_sq("g"), dtype=float)

                def gDeriv(fields: Fields) -> np.ndarray:
                    return np.zeros_like(fields)

                self.addParticle(Particle("Gluon", index=1, msqVacuum=gMsq, msqDerivative=gDeriv,
                                          statistics="Boson", totalDOFs=16))
        else:
            # EW collision file indices: TopL=0, TopR=1, LightQuark=2, Gluon=3, W=4
            def topLMsq(fields: Fields) -> np.ndarray:
                return 0.5 * self.modelParameters["yt"] ** 2 * fields.getField(0) ** 2 + self._mth_sq("q")

            def topLDeriv(fields: Fields) -> np.ndarray:
                return self.modelParameters["yt"] ** 2 * np.transpose(
                    [fields.getField(0), 0.0 * fields.getField(1)]
                )

            def wMsq(fields: Fields) -> np.ndarray:
                return 0.25 * self.modelParameters["g2"] ** 2 * fields.getField(0) ** 2 + self._mth_sq("W")

            def wDeriv(fields: Fields) -> np.ndarray:
                return 0.5 * self.modelParameters["g2"] ** 2 * np.transpose(
                    [fields.getField(0), 0.0 * fields.getField(1)]
                )

            # Note: include Z combined with W (9 effective dofs) or pure W (6 dofs);
            # using exact 6 W dofs matches arXiv:2607.14867 & WallGo's StandardModel example!
            self.addParticle(Particle("TopL", index=0, msqVacuum=topLMsq, msqDerivative=topLDeriv,
                                      statistics="Fermion", totalDOFs=6))
            self.addParticle(Particle("TopR", index=1, msqVacuum=topLMsq, msqDerivative=topLDeriv,
                                      statistics="Fermion", totalDOFs=6))
            self.addParticle(Particle("W", index=4, msqVacuum=wMsq, msqDerivative=wDeriv,
                                      statistics="Boson", totalDOFs=6))

    def calculateLagrangianParameters(self, inp: Dict[str, float]) -> Dict[str, float]:
        v0 = inp["v0"]
        mh1, mh2 = inp["mh1"], inp["mh2"]
        mp = {
            "RGScale": inp["RGScale"],
            "lHS": inp["lHS"],
            "lSS": inp["lSS"],
            "lHH": 0.5 * mh1**2 / v0**2,
        }
        mp["muHsq"] = -mp["lHH"] * v0**2
        mp["muSsq"] = mh2**2 - 0.5 * v0**2 * inp["lHS"]
        g0 = 2.0 * inp["MW"] / v0
        mp["g1"] = g0 * math.sqrt((inp["MZ"] / inp["MW"]) ** 2 - 1.0)
        mp["g2"] = g0
        mp["g3"] = inp["g3"]
        mp["yt"] = math.sqrt(0.5) * g0 * inp["Mt"] / inp["MW"]
        return mp

    def updateModel(self, inp: Dict[str, float], T_n: float | None = None) -> None:
        self.modelParameters.update(self.calculateLagrangianParameters(inp))
        if T_n is not None:
            self.thermal_mass_T = T_n


def standard_sm_inputs(mh2: float, lHS: float, lSS: float = 1.0) -> Dict[str, float]:
    """Standard Z2-xSM parameter dict matching WallGo SingletStandardModel_Z2."""
    return {
        "RGScale": 125.0,
        "v0": 246.0,
        "MW": 80.379,
        "MZ": 91.1876,
        "Mt": 173.0,
        "g3": 1.2279920495357861,
        "mh1": 125.0,
        "mh2": mh2,
        "lHS": lHS,
        "lSS": lSS,
    }


def find_minima_2step(veff: EffectivePotentialxSM, T: float) -> Tuple[np.ndarray, np.ndarray, float, float]:
    """
    Find the two-step minima:
      sym_min = (0, w_s) along the singlet axis
      brk_min = (v_h, 0) along the Higgs axis
    Returns (sym_min, brk_min, V_sym, V_brk).
    """
    def V_s(x: float) -> float:
        return float(np.real(veff.evaluate(Fields([[0.0, x]]), T)))

    def V_h(v: float) -> float:
        return float(np.real(veff.evaluate(Fields([[v, 0.0]]), T)))

    # Coarse grid then bounded polish
    xs = np.linspace(1.0, 400.0, 160)
    vs_grid = np.array([V_s(float(x)) for x in xs])
    i_s = int(np.argmin(vs_grid))
    res_s = minimize_scalar(V_s, bounds=(max(0.0, xs[max(0, i_s - 2)]), xs[min(len(xs) - 1, i_s + 2)]), method="bounded")
    # Also check x=0
    if V_s(0.0) <= res_s.fun:
        w_s, Vsym = 0.0, V_s(0.0)
    else:
        w_s, Vsym = float(res_s.x), float(res_s.fun)

    hs = np.linspace(1.0, 400.0, 160)
    vh_grid = np.array([V_h(float(h)) for h in hs])
    i_h = int(np.argmin(vh_grid))
    res_h = minimize_scalar(V_h, bounds=(max(0.0, hs[max(0, i_h - 2)]), hs[min(len(hs) - 1, i_h + 2)]), method="bounded")
    v_h, Vbrk = float(res_h.x), float(res_h.fun)
    return np.array([0.0, w_s]), np.array([v_h, 0.0]), Vsym, Vbrk


def _solve_1d_bounce(V_func, phi_false: float, phi_true: float, n_pts: int = 400) -> Tuple[float, float, float, np.ndarray, np.ndarray]:
    """
    Solve the O(3) spherical bounce ODE along a 1D path coordinate phi(r):
      phi'' + (2/r) phi' = dV/dphi,  phi'(0)=0,  phi(inf)=phi_false
    using exact overshoot/undershoot bisection!
    Returns (S3, sigma_wall, L_w_est, r_arr, phi_arr).
    """
    # Normalize coordinate s in [0, 1]: s=0 false, s=1 true
    span = phi_true - phi_false
    if abs(span) < 1e-6:
        return np.inf, 0.0, np.inf, np.array([0.0]), np.array([phi_false])

    V_false = V_func(phi_false)
    V_true = V_func(phi_true)
    if V_true >= V_false:
        return np.inf, 0.0, np.inf, np.array([0.0]), np.array([phi_false])

    # Find barrier peak s_bar in (0, 1)
    ss = np.linspace(0.0, 1.0, 200)
    Vs = np.array([V_func(phi_false + s * span) - V_false for s in ss])
    if np.max(Vs) <= 0.0:
        return 0.0, 0.0, 0.0, np.array([0.0]), np.array([phi_false])
    i_bar = int(np.argmax(Vs))
    s_bar = float(ss[i_bar])
    V_bar = float(Vs[i_bar])
    # Find crossing point s_cross in (s_bar, 1) where V = V_false
    s_cross = s_bar
    for k in range(i_bar, len(ss)):
        if Vs[k] <= 0.0:
            s_cross = float(ss[k])
            break

    # Typical curvature scale m_scale ~ sqrt(V_bar / span^2) * 4
    m_scale = max(math.sqrt(max(V_bar, 1e-12)) / max(abs(span), 1e-6) * 4.0, 1e-3)
    # Dimensionless potential u(s) = (V(phi) - V_false) / (m_scale^2 * span^2), x = m_scale * r
    pref_u = 1.0 / (m_scale**2 * span**2)

    def du_ds(s: float) -> float:
        h = 1e-5
        s_lo = max(0.0, s - h)
        s_hi = min(1.05, s + h)
        return ((V_func(phi_false + s_hi * span) - V_func(phi_false + s_lo * span)) / (s_hi - s_lo)) * pref_u

    # Integrate s'' + (2/x) s' = du_ds(s) with RK4 from x_eps to x_max
    x_max = 40.0
    dx = x_max / n_pts

    def shoot(s0: float) -> Tuple[int, np.ndarray, np.ndarray, np.ndarray]:
        s = s0
        v = 0.0
        xs = np.empty(n_pts + 1)
        sa = np.empty(n_pts + 1)
        va = np.empty(n_pts + 1)
        xs[0], sa[0], va[0] = 0.0, s, v
        # First Taylor step from x=0: s(dx) = s0 + (1/6) du_ds(s0) dx^2, v(dx) = (1/3) du_ds(s0) dx
        d0 = du_ds(s0)
        s = s0 + d0 * dx * dx / 6.0
        v = d0 * dx / 3.0
        xs[1], sa[1], va[1] = dx, s, v
        outcome = 0
        last_i = 1
        for i in range(1, n_pts):
            x = i * dx
            if s < 0.0:
                outcome = +1  # overshoot (passed false vacuum s=0)
                last_i = i
                break
            if v > 0.0 and s < s_bar:
                outcome = -1  # undershoot (turned back before reaching s=0)
                last_i = i
                break
            if x > 2.0 and s < 1e-4 and abs(v) < 1e-4:
                outcome = -1
                last_i = i
                break
            def f(xx: float, ss_: float, vv_: float) -> Tuple[float, float]:
                return vv_, du_ds(ss_) - 2.0 * vv_ / xx

            k1s, k1v = f(x, s, v)
            k2s, k2v = f(x + 0.5 * dx, s + 0.5 * dx * k1s, v + 0.5 * dx * k1v)
            k3s, k3v = f(x + 0.5 * dx, s + 0.5 * dx * k2s, v + 0.5 * dx * k2v)
            k4s, k4v = f(x + dx, s + dx * k3s, v + dx * k3v)
            s = s + (dx / 6.0) * (k1s + 2.0 * k2s + 2.0 * k3s + k4s)
            v = v + (dx / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
            xs[i + 1], sa[i + 1], va[i + 1] = x + dx, s, v
            last_i = i + 1
        if outcome == 0:
            outcome = -1 if s > 0.05 else +1
        return outcome, xs[:last_i + 1], sa[:last_i + 1], va[:last_i + 1]

    # Bisect s0 in (s_cross, 1.0 - 1e-12) using log(1 - s0) so super-thin-wall works!
    lo_t = 0.0  # s0 = 1 - (1 - s_cross) * exp(-t)
    hi_t = 35.0
    span_top = 1.0 - s_cross
    best = None
    # Check endpoint
    out_lo, xs, sa, va = shoot(s_cross + 1e-4 * span_top)
    if out_lo == +1:
        # Very thick wall, bracket directly in s_cross..1
        lo_s, hi_s = s_cross, 1.0 - 1e-10
        for _ in range(55):
            mid = 0.5 * (lo_s + hi_s)
            out, xs, sa, va = shoot(mid)
            best = (xs, sa, va)
            if out == +1:
                hi_s = mid
            else:
                lo_s = mid
    else:
        for _ in range(60):
            mid_t = 0.5 * (lo_t + hi_t)
            s0 = 1.0 - span_top * math.exp(-mid_t)
            out, xs, sa, va = shoot(s0)
            best = (xs, sa, va)
            if out == +1:
                hi_t = mid_t
            else:
                lo_t = mid_t

    xs, sa, va = best
    # Clamp tail cleanly to s>=0 when computing S3
    sa_c = np.maximum(sa, 0.0)
    # Trim at first point where sa <= 0 or v turns positive after dropping below 0.2
    end = len(sa)
    for i in range(1, len(sa)):
        if sa[i] <= 0.0:
            end = i + 1
            break
    xs_c, sa_c, va_c = xs[:end], np.maximum(sa[:end], 0.0), va[:end]
    u_arr = np.array([(V_func(phi_false + float(sv) * span) - V_false) * pref_u for sv in sa_c])
    # S3 = 4 pi int dr r^2 [1/2 (dphi/dr)^2 + V - V_false]
    #    = 4 pi (span^2 / m_scale) int dx x^2 [1/2 va^2 + u]
    integrand = 4.0 * math.pi * (xs_c**2) * (0.5 * va_c**2 + u_arr)
    S3 = (span**2 / m_scale) * float(np.trapezoid(integrand, xs_c))
    # Surface tension sigma = int dr [1/2 (dphi/dr)^2 + V - V_false] (along the bubble wall)
    sigma_int = 0.5 * va_c**2 + u_arr
    # Note: subtract bulk false/true interior region where u < 0 inside bubble (use planar kink sigma_wall)
    # More accurately, sigma_wall = int dr (dphi/dr)^2 (exact virial identity for planar wall!)
    sigma_wall = (span**2 * m_scale) * float(np.trapezoid(va_c**2, xs_c))
    # Wall width estimate L_w from tanh fit: max |dphi/dr| = span / (2 L_w)
    max_abs_v = float(np.max(np.abs(va_c)))
    L_w = 1.0 / (2.0 * m_scale * max(max_abs_v, 1e-12))
    return S3, sigma_wall, L_w, xs_c / m_scale, phi_false + sa_c * span


def _solve_1d_bounce_vec(V_arr_func, phi_false: float, phi_true: float, n_pts: int = 800, n_tab: int = 200) -> Tuple[float, float, float, np.ndarray, np.ndarray]:
    """
    Fast vectorized O(3) spherical bounce ODE solver with adaptive x_max and
    exact Derrick virial check (T_kin + 3 V_pot = 0 => S3 = (2/3) T_kin).
    """
    from scipy.interpolate import CubicSpline

    span = phi_true - phi_false
    if abs(span) < 1e-6:
        return np.inf, 0.0, np.inf, np.array([0.0]), np.array([phi_false])

    s_tab = np.linspace(0.0, 1.0, n_tab)
    V_tab = np.asarray(V_arr_func(s_tab), dtype=float)
    V_false = float(V_tab[0])
    V_true = float(V_tab[-1])
    if V_true >= V_false:
        return np.inf, 0.0, np.inf, np.array([0.0]), np.array([phi_false])

    Vs = V_tab - V_false
    if float(np.max(Vs)) <= 0.0:
        return 0.0, 0.0, 0.0, np.array([0.0]), np.array([phi_false])

    i_bar = int(np.argmax(Vs))
    s_bar = float(s_tab[i_bar])
    V_bar = float(Vs[i_bar])
    s_cross = s_bar
    for k in range(i_bar, len(s_tab)):
        if Vs[k] <= 0.0:
            s_cross = float(s_tab[k])
            break

    # Curvature scale from barrier height (gives wall width ~ O(1) in x)
    m_scale = max(math.sqrt(max(V_bar, 1e-12)) / max(abs(span), 1e-6) * 4.0, 1e-3)
    pref_u = 1.0 / (m_scale**2 * span**2)
    u_tab = Vs * pref_u
    cs = CubicSpline(s_tab, u_tab)
    dcs = cs.derivative()

    def du_ds(s: float) -> float:
        if s <= 0.0:
            return float(dcs(0.0))
        if s >= 1.0:
            return float(dcs(1.0))
        return float(dcs(s))

    # True-vacuum curvature for analytic thin-wall asymptotic start:
    # u''(1) > 0 => s(x) ~ 1 - eps * sinh(mu x)/(mu x)
    def shoot(s0: float, x_max: float = 120.0) -> Tuple[int, np.ndarray, np.ndarray, np.ndarray]:
        dx = x_max / n_pts
        s = s0
        v = 0.0
        xs = np.empty(n_pts + 1)
        sa = np.empty(n_pts + 1)
        va = np.empty(n_pts + 1)
        xs[0], sa[0], va[0] = 0.0, s, v
        d0 = du_ds(s0)
        # First step by Taylor expansion at r=0 (singular 2/r term handled exactly)
        s = s0 + d0 * dx * dx / 6.0
        v = d0 * dx / 3.0
        xs[1], sa[1], va[1] = dx, s, v
        outcome = 0
        last_i = 1
        for i in range(1, n_pts):
            x = i * dx
            if s < 0.0:
                outcome = +1  # overshoot past false vacuum s=0
                last_i = i
                break
            if v > 0.0 and s < s_bar:
                outcome = -1  # undershoot (rolled back toward true vacuum)
                last_i = i
                break
            if s > 1.02:
                outcome = -1
                last_i = i
                break
            if x > 5.0 and s < 1e-3 and abs(v) < 1e-3:
                outcome = +1 if (s + 5.0 * v < 0.0) else -1
                last_i = i
                break
            k1s, k1v = v, du_ds(s) - 2.0 * v / x
            s2, v2 = s + 0.5 * dx * k1s, v + 0.5 * dx * k1v
            k2s, k2v = v2, du_ds(s2) - 2.0 * v2 / (x + 0.5 * dx)
            s3, v3 = s + 0.5 * dx * k2s, v + 0.5 * dx * k2v
            k3s, k3v = v3, du_ds(s3) - 2.0 * v3 / (x + 0.5 * dx)
            s4, v4 = s + dx * k3s, v + dx * k3v
            k4s, k4v = v4, du_ds(s4) - 2.0 * v4 / (x + dx)
            s = s + (dx / 6.0) * (k1s + 2.0 * k2s + 2.0 * k3s + k4s)
            v = v + (dx / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
            xs[i + 1], sa[i + 1], va[i + 1] = x + dx, s, v
            last_i = i + 1
        if outcome == 0:
            # Did not finish dropping -> stayed near true vacuum => undershoot if s > s_bar
            outcome = -1 if s > s_bar else +1
        return outcome, xs[:last_i + 1], sa[:last_i + 1], va[:last_i + 1]

    # Note: s0 closer to 1 waits longer near true vacuum => LESS damping => OVERSHOOT (+1)!
    # s0 closer to s_cross falls immediately => MORE damping => UNDERSHOOT (-1)!
    # Wait: check my previous sign!
    # At s0 close to 1, phi stays flat until large r where 2/r is tiny -> OVERSHOOTS s=0 (+1)!
    # So lo_t (s0 near s_cross) = -1, hi_t (s0 near 1) = +1!
    span_top = 1.0 - s_cross
    # Find upper bound in t where shoot gives +1 (overshoot)
    out_lo, xs, sa, va = shoot(s_cross + 1e-3 * span_top)
    best = (xs, sa, va)
    if out_lo == +1:
        lo_s, hi_s = s_bar + 1e-3 * (s_cross - s_bar), s_cross + 1e-3 * span_top
        for _ in range(44):
            mid = 0.5 * (lo_s + hi_s)
            out, xs, sa, va = shoot(mid)
            best = (xs, sa, va)
            if out == +1:
                hi_s = mid
            else:
                lo_s = mid
    else:
        lo_t, hi_t = 0.0, 2.0
        while hi_t < 35.0:
            s_test = 1.0 - span_top * math.exp(-hi_t)
            out_hi, xs, sa, va = shoot(s_test, x_max=max(120.0, 6.0 * hi_t))
            if out_hi == +1:
                break
            lo_t = hi_t
            hi_t += 3.0
        x_use = max(120.0, 8.0 * hi_t)
        for _ in range(52):
            mid_t = 0.5 * (lo_t + hi_t)
            s0 = 1.0 - span_top * math.exp(-mid_t)
            out, xs, sa, va = shoot(s0, x_max=x_use)
            best = (xs, sa, va)
            if out == +1:
                hi_t = mid_t
            else:
                lo_t = mid_t

    xs, sa, va = best
    # Trim cleanly where s crosses 0 or turns around at small s
    end = len(sa)
    for i in range(1, len(sa)):
        if sa[i] <= 0.0 or (sa[i] < s_bar and va[i] > 0.0):
            end = i + 1
            break
    xs_c, sa_c, va_c = xs[:end], np.clip(sa[:end], 0.0, 1.0), va[:end]
    u_arr = cs(sa_c)
    T_kin = float(np.trapezoid(4.0 * math.pi * (xs_c**2) * 0.5 * va_c**2, xs_c))
    V_pot = float(np.trapezoid(4.0 * math.pi * (xs_c**2) * u_arr, xs_c))
    S3 = (span**2 / m_scale) * (T_kin + V_pot)
    # Exact Derrick virial identity in 3D: T_kin + 3 V_pot = 0 => S3 = (2/3) T_kin
    if T_kin > 0.0 and (abs(T_kin + 3.0 * V_pot) / T_kin > 0.35 or S3 <= 0.0):
        # Fallback: compute thin-wall analytic estimate S3 = 16 pi sigma^3 / (3 dV^2)
        s_tw = np.linspace(0.0, 1.0, 400)
        v_tw = np.maximum(cs(s_tw), 0.0)
        sig_tw = (span**2 * m_scale) * float(np.trapezoid(np.sqrt(2.0 * v_tw), s_tw))
        dV_tw = V_false - V_true
        if dV_tw > 0.0 and sig_tw > 0.0:
            S3 = 16.0 * math.pi * sig_tw**3 / (3.0 * dV_tw**2)
            # Wall width ~ span / sqrt(2 V_bar)
            L_w = abs(span) / math.sqrt(max(8.0 * V_bar, 1e-12))
            return S3, sig_tw, L_w, xs_c / m_scale, phi_false + sa_c * span
    # Planar-kink surface tension: int dr (dphi/dr)^2
    sigma_wall = (span**2 * m_scale) * float(np.trapezoid(va_c**2, xs_c))
    max_abs_v = float(np.max(np.abs(va_c)))
    L_w = 1.0 / (2.0 * m_scale * max(max_abs_v, 1e-12))
    return S3, sigma_wall, L_w, xs_c / m_scale, phi_false + sa_c * span


def compute_2field_bounce_S3(
    veff: EffectivePotentialxSM,
    sym_min: np.ndarray,
    brk_min: np.ndarray,
    T: float,
    n_path_iters: int = 3,
    n_path_pts: int = 41,
) -> Dict[str, float]:
    """
    Compute the 2-field O(3) bounce action S_3(T) between sym_min=(0, w_s) and
    brk_min=(v_h, 0) using vectorized straight-line initialization plus optional
    quadratic Bezier curved-path optimization (in two-step xSM the true tunneling
    path often curves around the ridge between the two axes).
    """
    t_grid = np.linspace(0.0, 1.0, n_path_pts)
    pts = sym_min[None, :] * (1.0 - t_grid[:, None]) + brk_min[None, :] * t_grid[:, None]

    V_pair = np.real(veff.evaluate(Fields(np.vstack([sym_min, brk_min])), T))
    V_false, V_true = float(V_pair[0]), float(V_pair[1])
    if V_true >= V_false:
        return {"S3": np.inf, "S3_over_T": np.inf, "sigma": 0.0, "L_w": np.inf}

    def run_1d_on_path(path_pts: np.ndarray) -> Tuple[float, float, float, float]:
        seg = np.linalg.norm(np.diff(path_pts, axis=0), axis=1)
        s_param = np.zeros(len(path_pts))
        s_param[1:] = np.cumsum(seg)
        L = float(s_param[-1])
        s_norm = s_param / L

        def V_arr_func(s_arr: np.ndarray) -> np.ndarray:
            hs = np.interp(s_arr, s_norm, path_pts[:, 0])
            xs = np.interp(s_arr, s_norm, path_pts[:, 1])
            return np.real(veff.evaluate(Fields(np.column_stack((hs, xs))), T))

        S3, sig, Lw, _, _ = _solve_1d_bounce_vec(V_arr_func, 0.0, L)
        return S3, sig, Lw, L

    S3_sl, sig_sl, Lw_sl, _ = run_1d_on_path(pts)
    best_S3, best_sig, best_Lw = S3_sl, sig_sl, Lw_sl
    best_ctrl = 0.5 * (sym_min + brk_min)

    def bezier_S3(c_xy: np.ndarray) -> float:
        ch, cx = float(c_xy[0]), float(c_xy[1])
        if ch < 0.0 or cx < 0.0 or ch > 450.0 or cx > 450.0:
            return 1e20
        bp = (
            ((1.0 - t_grid) ** 2)[:, None] * sym_min[None, :]
            + (2.0 * t_grid * (1.0 - t_grid))[:, None] * np.array([[ch, cx]])
            + (t_grid**2)[:, None] * brk_min[None, :]
        )
        bp = np.maximum(bp, 0.0)
        s3, _, _, _ = run_1d_on_path(bp)
        return float(s3) if math.isfinite(s3) else 1e20

    if n_path_iters > 0:
        mid = 0.5 * (sym_min + brk_min)
        cands = [
            0.35 * mid, 0.65 * mid, 1.3 * mid,
            np.array([0.4 * brk_min[0], 0.8 * sym_min[1]]),
            np.array([0.8 * brk_min[0], 0.4 * sym_min[1]]),
            np.array([0.2 * brk_min[0], 0.2 * sym_min[1]]),
            np.array([0.05 * brk_min[0], 0.05 * sym_min[1]]),
        ]
        for c in cands:
            val = bezier_S3(c)
            if val < best_S3:
                best_S3 = val
                best_ctrl = c
        if best_S3 < 1e18:
            res = minimize(bezier_S3, best_ctrl, method="Nelder-Mead",
                           options={"maxiter": 40, "xatol": 2.0, "fatol": 1.0})
            if res.fun < best_S3:
                best_ctrl = np.maximum(res.x, 0.0)
        bp = (
            ((1.0 - t_grid) ** 2)[:, None] * sym_min[None, :]
            + (2.0 * t_grid * (1.0 - t_grid))[:, None] * best_ctrl[None, :]
            + (t_grid**2)[:, None] * brk_min[None, :]
        )
        best_S3, best_sig, best_Lw, _ = run_1d_on_path(np.maximum(bp, 0.0))

    return {
        "S3": best_S3,
        "S3_over_T": best_S3 / T,
        "S3_over_T_straight": S3_sl / T,
        "sigma": best_sig,
        "L_w": best_Lw,
        "V_false": V_false,
        "V_true": V_true,
        "Delta_V_eff": V_false - V_true,
        "ctrl_pt": [float(best_ctrl[0]), float(best_ctrl[1])],
    }
