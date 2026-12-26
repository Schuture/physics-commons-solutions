"""
Benchmark scalar-sector models for PC-014513:
  1. SMEFTPhi6Model: single-field SM + |Phi|^6 / M^2 (2607.18207v1 Eqs. 26-29),
     using WallGo's exact 1-loop Jb/Jf thermal integrals (optional daisy resummation),
     with out-of-equilibrium TopL+TopR+W (or top-only).
  2. LightHiggsSMModel: wrapper around WallGo's StandardModel light-Higgs benchmark
     (2607.18207v1 Sec. 4.2; Moore & Prokopec hep-ph/9506475).
  3. Z2xSMModel: wrapper around WallGo's SingletSMZ2 benchmark (2510.27691v2 Sec. 2.1,
     2612.31337v1 Sec. 4.1-4.2).
  4. CubicQuarticLTEModel: textbook cubic+quartic potential for verifying the exact
     tanh kink limit as T_n -> T_c.

Also includes a self-contained 1D O(3) bounce action solver S_3(T)/T = S_target
(overshoot-undershoot shooting) to determine T_n first-principles for 1-field models.
"""

from __future__ import annotations

import pathlib
import sys
import numpy as np
import scipy.integrate
import scipy.interpolate
import scipy.optimize

import WallGo
from WallGo import EffectivePotential, Fields, GenericModel, Particle
from WallGo.PotentialTools import EffectivePotentialNoResum, EImaginaryOption

REPO_MODELS = pathlib.Path(__file__).resolve().parents[2] / ".tmp" / "PC-014513" / "WallGo_repo" / "Models"
if str(REPO_MODELS) not in sys.path:
    sys.path.insert(0, str(REPO_MODELS))
if str(REPO_MODELS / "SingletStandardModel_Z2") not in sys.path:
    sys.path.insert(0, str(REPO_MODELS / "SingletStandardModel_Z2"))
if str(REPO_MODELS / "StandardModel") not in sys.path:
    sys.path.insert(0, str(REPO_MODELS / "StandardModel"))


# ==============================================================================
# 1. Single-field phi^6 SMEFT (2607.18207v1 Eqs. 26-29)
# ==============================================================================

class SMEFTPhi6Model(GenericModel):
    """
    Single-field SM + phi^6 / (8 M^2) with exact 1-loop finite-T integrals.
    Supports:
      - particle_mode = 'top' (12 DOFs, QCD collision files from SingletStandardModel_Z2)
      - particle_mode = 'top_W' (TopL 6, TopR 6, W 9; QCD+EW files from StandardModel)
      - include_thermal_mass_in_boltz: adds asymptotic thermal mass m_th^2 to msqVacuum
        inside the Boltzmann particle definition (leaves msqDerivative unchanged since
        m_th is phi-independent).
      - daisy_resum: Arnold-Espinosa daisy correction for W, Z, h, Goldstones.
    """

    def __init__(
        self,
        cutoff_M: float = 700.0,
        particle_mode: str = "top",
        include_thermal_mass_in_boltz: bool = False,
        daisy_resum: bool = False,
    ):
        self.particle_mode = particle_mode
        self.include_thermal_mass_in_boltz = include_thermal_mass_in_boltz
        self.daisy_resum = daisy_resum
        self.modelParameters: dict[str, float] = {}
        self.update_cutoff(cutoff_M)
        self.effectivePotential = EffectivePotentialSMEFTPhi6(self)
        self._define_particles()

    @property
    def fieldCount(self) -> int:
        return 1

    def getEffectivePotential(self) -> "EffectivePotentialSMEFTPhi6":
        return self.effectivePotential

    def update_cutoff(self, cutoff_M: float, T_ref_th: float = 100.0) -> None:
        v = 246.22
        mh = 125.0
        mW = 80.379
        mZ = 91.1876
        mt = 173.0
        g3 = 1.2279920495357861
        g2 = 2.0 * mW / v
        g1 = 2.0 * np.sqrt(mZ**2 - mW**2) / v
        yt = np.sqrt(2.0) * mt / v

        # Eq. (28) of 2607.18207v1: keep v and m_h fixed at T=0
        mu2 = mh**2 / 2.0 - 3.0 * v**4 / (4.0 * cutoff_M**2)
        lam = mh**2 / (2.0 * v**2) - 3.0 * v**2 / (2.0 * cutoff_M**2)
        # Eq. (29) of 2607.18207v1
        beta = (6.0 * mW**4 + 3.0 * mZ**4 - 12.0 * mt**4) / (8.0 * np.pi**2 * v**4)

        self.modelParameters.update({
            "v0": v, "mH": mh, "mW": mW, "mZ": mZ, "mt": mt,
            "g1": g1, "g2": g2, "g3": g3, "yt": yt,
            "M": float(cutoff_M), "mu2": mu2, "lam": lam, "beta": beta,
            "T_ref_th": float(T_ref_th),
        })

    def set_thermal_mass_temp(self, T_n: float) -> None:
        self.modelParameters["T_ref_th"] = float(T_n)

    def _define_particles(self) -> None:
        self.clearParticles()

        def top_msq(fields: Fields):
            phi = fields.getField(0)
            m2 = 0.5 * self.modelParameters["yt"]**2 * phi**2
            if self.include_thermal_mass_in_boltz:
                gs = self.modelParameters["g3"]
                T = self.modelParameters["T_ref_th"]
                # Asymptotic quark thermal mass^2 = g_s^2 T^2 / 3 (Eq. 2.2 of 2510.27691v2)
                m2 = m2 + (gs**2 * T**2) / 3.0
            return m2

        def top_dmsq(fields: Fields):
            return self.modelParameters["yt"]**2 * fields.getField(0)

        def w_msq(fields: Fields):
            phi = fields.getField(0)
            m2 = 0.25 * self.modelParameters["g2"]**2 * phi**2
            if self.include_thermal_mass_in_boltz:
                gw = self.modelParameters["g2"]
                T = self.modelParameters["T_ref_th"]
                # Asymptotic transverse W mass^2 ~ m_D^2/2 = (11/12) g_w^2 T^2 (or 3/5 g_w^2 T^2 matching WallGo SM)
                m2 = m2 + (3.0 / 5.0) * gw**2 * T**2
            return m2

        def w_dmsq(fields: Fields):
            return 0.5 * self.modelParameters["g2"]**2 * fields.getField(0)

        if self.particle_mode == "top":
            self.addParticle(Particle("top", 0, top_msq, top_dmsq, "Fermion", 12))
        elif self.particle_mode == "top_W":
            self.addParticle(Particle("TopL", 0, top_msq, top_dmsq, "Fermion", 6))
            self.addParticle(Particle("TopR", 1, top_msq, top_dmsq, "Fermion", 6))
            self.addParticle(Particle("W", 4, w_msq, w_dmsq, "Boson", 9))
        else:
            raise ValueError(f"Unknown particle_mode: {self.particle_mode}")


class EffectivePotentialSMEFTPhi6(EffectivePotentialNoResum):
    fieldCount = 1
    effectivePotentialError = 1e-8

    def __init__(self, owner: SMEFTPhi6Model):
        super().__init__(
            imaginaryOption=EImaginaryOption.PRINCIPAL_PART,
            useDefaultInterpolation=True,
        )
        self.owner = owner
        self.mp = owner.modelParameters
        # Standard Model total DOFs: 28 bosons, 90 fermions; we include W(6), Z(3), h(1), G(3) = 13 bosons, t(12) fermions
        self.numBosonDof = 28
        self.numFermionDof = 90

    def _masses_sq(self, phi: np.ndarray):
        mp = self.mp
        mW2 = 0.25 * mp["g2"]**2 * phi**2
        mZ2 = 0.25 * (mp["g1"]**2 + mp["g2"]**2) * phi**2
        mt2 = 0.5 * mp["yt"]**2 * phi**2
        # Tree-level scalar masses including phi^6/(8 M^2)
        mh2 = -mp["mu2"] + 3.0 * mp["lam"] * phi**2 + 15.0 * phi**4 / (4.0 * mp["M"]**2)
        mG2 = -mp["mu2"] + mp["lam"] * phi**2 + 3.0 * phi**4 / (4.0 * mp["M"]**2)
        return mW2, mZ2, mt2, mh2, mG2

    def _daisy(self, phi: np.ndarray, T: np.ndarray | float) -> np.ndarray:
        if not self.owner.daisy_resum:
            return 0.0
        phi_b, T_b = np.broadcast_arrays(np.asarray(phi, dtype=float), np.asarray(T, dtype=float))
        mp = self.mp
        g1, g2, yt, lam = mp["g1"], mp["g2"], mp["yt"], mp["lam"]
        mW2, mZ2, _, mh2, mG2 = self._masses_sq(phi_b)
        PiW = (11.0 / 6.0) * g2**2 * T_b**2
        PiB = (11.0 / 6.0) * g1**2 * T_b**2
        Pih = (3.0 * g2**2 + g1**2 + 4.0 * yt**2 + 8.0 * lam) * T_b**2 / 16.0

        def term(m2, pi, dof):
            a = np.maximum(m2, 0.0)
            b = np.maximum(m2 + pi, 0.0)
            return -dof * T_b / (12.0 * np.pi) * (b**1.5 - a**1.5)

        A = 0.25 * g2**2 * phi_b**2 + PiW
        B = 0.25 * g1**2 * phi_b**2 + PiB
        C = -0.25 * g1 * g2 * phi_b**2
        disc = np.sqrt((A - B)**2 + 4.0 * C**2)
        mZL2_T = 0.5 * (A + B + disc)
        mgamL2_T = 0.5 * (A + B - disc)
        res = term(mW2, PiW, 2.0)
        res = res + (-1.0 * T_b / (12.0 * np.pi) * (np.maximum(mZL2_T, 0.0)**1.5 - np.maximum(mZ2, 0.0)**1.5))
        res = res + (-1.0 * T_b / (12.0 * np.pi) * (np.maximum(mgamL2_T, 0.0)**1.5))
        res = res + term(mh2, Pih, 1.0) + term(mG2, Pih, 3.0)
        return np.where(T_b > 0, res, 0.0)

    def bosonInformation(self, fields: Fields):
        phi = np.asarray(Fields(fields).getField(0), dtype=float)
        mW2, mZ2, _, _, _ = self._masses_sq(phi)
        massSq = np.column_stack((mW2, mZ2))
        return massSq, np.array([6.0, 3.0]), np.array([5.0 / 6.0, 5.0 / 6.0]), np.array([self.mp["v0"], self.mp["v0"]])

    def fermionInformation(self, fields: Fields):
        phi = np.asarray(Fields(fields).getField(0), dtype=float)
        _, _, mt2, _, _ = self._masses_sq(phi)
        massSq = mt2[:, None]
        return massSq, np.array([12.0]), np.array([1.5]), np.array([self.mp["v0"]])

    def evaluate(self, fields: Fields, temperature: float):
        phi = np.asarray(Fields(fields).getField(0), dtype=float)
        mp = self.mp
        v, M = mp["v0"], mp["M"]
        # Eq. (27) zero-T potential with CW (guard log(0))
        phi2 = np.maximum(phi**2, 1e-300)
        cw = np.where(
            phi**2 > 1e-300,
            (mp["beta"] / 8.0) * (phi**4 * (np.log(phi2 / v**2) - 1.5) + 2.0 * phi**2 * v**2),
            0.0,
        )
        V0 = -0.5 * mp["mu2"] * phi**2 + 0.25 * mp["lam"] * phi**4 + phi**6 / (8.0 * M**2) + cw

        T = np.asarray(temperature, dtype=float)
        if np.any(T <= 0):
            return np.asarray(V0, dtype=float)

        mW2, mZ2, mt2, mh2, mG2 = self._masses_sq(phi)
        # Thermal 1-loop integral Jb/Jf via WallGo's exact integrals (return scalar or (n,) array)
        # Match 2607.18207 Eq. (26): W(6), Z(3), t(12), plus radiation bath for remaining DOFs
        bos_info = self.bosonInformation(fields)
        ferm_info = self.fermionInformation(fields)
        V_th = np.asarray(self.potentialOneLoopThermal(bos_info, ferm_info, temperature), dtype=float)
        dofs_b_rem = self.numBosonDof - 9
        dofs_f_rem = self.numFermionDof - 12
        V_rad = -(dofs_b_rem + 7.0 / 8.0 * dofs_f_rem) * np.pi**2 * T**4 / 90.0
        V_daisy = self._daisy(phi, T)
        return np.asarray(V0 + V_th + V_rad + V_daisy, dtype=float)


# ==============================================================================
# 2. Pure cubic+quartic analytic test potential (exact tanh kink at T = T_c!)
# ==============================================================================

class CubicQuarticTestModel(GenericModel):
    """
    V(phi, T) = D (T^2 - T0^2) phi^2 - E T phi^3 + (lam/4) phi^4 - g* pi^2/90 T^4.
    At T = T_c, phi_c = 2 E T_c / lam and the EXACT static wall profile is:
        phi(z) = (phi_c/2) * [1 - tanh(z / L_c)],   L_c = 2 / (phi_c * sqrt(2 * lam))
    so R_RMS^exact -> 0 and v_w^exact - v_w^tanh -> 0 as T_n -> T_c in LTE!
    """

    def __init__(self, D=0.16, E=0.05, lam=0.12, T0=100.0):
        self.modelParameters = {"D": D, "E": E, "lam": lam, "T0": T0, "gstar": 106.75}
        self.effectivePotential = EffectivePotentialCubicQuartic(self)
        self.clearParticles()
        # Dummy massless particle only if needed; LTE tests run with includeOffEq=False
        self.addParticle(Particle("top", 0, lambda f: 0.5 * f.getField(0)**2, lambda f: f.getField(0), "Fermion", 12))

    @property
    def fieldCount(self) -> int:
        return 1

    def getEffectivePotential(self):
        return self.effectivePotential

    def Tc_and_phic(self):
        p = self.modelParameters
        # Critical temp: D(Tc^2 - T0^2) = E^2 Tc^2 / lam => Tc^2 = D T0^2 / (D - E^2/lam)
        Tc = p["T0"] * np.sqrt(p["D"] / (p["D"] - p["E"]**2 / p["lam"]))
        phic = 2.0 * p["E"] * Tc / p["lam"]
        Lc = 2.0 / (phic * np.sqrt(2.0 * p["lam"]))
        return float(Tc), float(phic), float(Lc)


class EffectivePotentialCubicQuartic(EffectivePotential):
    fieldCount = 1
    effectivePotentialError = 1e-15

    def __init__(self, owner: CubicQuarticTestModel):
        super().__init__()
        self.p = owner.modelParameters

    def evaluate(self, fields: Fields, temperature: float):
        phi = np.asarray(Fields(fields).getField(0), dtype=float)
        T = np.asarray(temperature, dtype=float)
        p = self.p
        return (
            p["D"] * (T**2 - p["T0"]**2) * phi**2
            - p["E"] * T * phi**3
            + 0.25 * p["lam"] * phi**4
            - p["gstar"] * np.pi**2 / 90.0 * T**4
        )


# ==============================================================================
# 3. 1D O(3) bounce action solver S_3(T)/T = 140
# ==============================================================================

def find_1d_minima(veff: EffectivePotential, T: float, phi_max: float = 400.0):
    """Find symmetric minimum phi_sym ~ 0 and broken minimum phi_br > 0 at temperature T."""
    grid = np.linspace(0.0, phi_max, 400)
    V = np.asarray(veff.evaluate(Fields.castFromNumpy(grid[:, None]), T), dtype=float)
    # Find local minimum away from 0
    best = None
    for i in range(1, len(grid) - 1):
        if V[i] <= V[i - 1] and V[i] <= V[i + 1] and grid[i] > 5.0:
            res = scipy.optimize.minimize_scalar(
                lambda x: float(veff.evaluate(Fields.castFromNumpy(np.array([[x]])), T)[0]),
                bounds=(grid[i - 1], grid[i + 1]),
                method="bounded",
            )
            if best is None or res.fun < best[1]:
                best = (float(res.x), float(res.fun))
    V0 = float(veff.evaluate(Fields.castFromNumpy(np.array([[0.0]])), T)[0])
    if best is None:
        return 0.0, V0, None, None
    return 0.0, V0, best[0], best[1]


def compute_S3_over_T_1d(veff: EffectivePotential, T: float, phi_br: float) -> tuple[float, bool]:
    """
    Solve the O(3) radial bounce equation:
        phi''(r) + (2/r) phi'(r) = dV/dphi(phi, T)
    with phi'(0) = 0, phi(inf) = 0 via overshoot-undershoot shooting.
    """
    def find_1d_potential_spline(T: float, phi_max_loc: float):
        xs = np.linspace(0.0, phi_max_loc, 300)
        Vs = np.asarray(veff.evaluate(Fields.castFromNumpy(xs[:, None]), T), dtype=float)
        return scipy.interpolate.CubicSpline(xs, Vs)

    phi_max_loc = max(1.25 * phi_br, 10.0)
    V_spl = find_1d_potential_spline(T, phi_max_loc)
    V0 = float(V_spl(0.0))
    V_br = float(V_spl(phi_br))
    if V_br >= V0:
        return np.inf, False

    def dV(x: float) -> float:
        return float(V_spl(np.clip(x, 0.0, phi_max_loc), 1))

    # Find barrier peak between 0 and phi_br
    xs = np.linspace(0.0, phi_br, 200)
    Vs = V_spl(xs)
    phi_bar = float(xs[np.argmax(Vs)])
    if phi_bar <= 1e-3 or phi_bar >= phi_br - 1e-3:
        return 0.0, False

    # Estimate characteristic radial scale from curvature at broken min
    d2V_br = float(V_spl(phi_br, 2))
    r_scale = 1.0 / np.sqrt(max(d2V_br, (0.01 * T)**2))
    r0 = 1e-3 * r_scale
    r_max = 40.0 * r_scale

    # Overshoot if crosses 0; undershoot if turns back (dphi > 0) before reaching 0
    # Use log-distance from phi_br for thin-wall accuracy!
    def shoot(s_log: float):
        phi_init = phi_br * (1.0 - np.exp(-s_log))
        # Taylor step near r=0: phi(r0) = phi_init + dV(phi_init)*r0^2/6
        d0 = dV(phi_init)
        y = np.array([phi_init + d0 * r0**2 / 6.0, d0 * r0 / 3.0])

        def rhs(r, st):
            return [st[1], dV(st[0]) - 2.0 * st[1] / r]

        def ev_zero(r, st):
            return st[0]
        ev_zero.terminal = True
        ev_zero.direction = -1

        def ev_turn(r, st):
            return st[1]
        ev_turn.terminal = True
        ev_turn.direction = 1

        sol = scipy.integrate.solve_ivp(
            rhs, (r0, r_max), y, events=[ev_zero, ev_turn],
            rtol=1e-7, atol=1e-9 * phi_br, max_step=0.25 * r_scale,
        )
        overshoot = len(sol.t_events[0]) > 0
        return overshoot, sol

    # Bracket s_log in [s_lo (undershoot), s_hi (overshoot)]
    s_lo = 0.05
    while shoot(s_lo)[0] and s_lo > 1e-4:
        s_lo *= 0.25
    # Verify s_lo is undershoot: wait, smaller phi_init -> closer to barrier -> undershoot!
    # Larger s_log -> phi_init closer to phi_br -> stays longer -> overshoot!
    if shoot(s_lo)[0]:
        return np.nan, False
    s_hi = max(1.0, s_lo * 2.0)
    found_hi = False
    for _ in range(30):
        ov, _ = shoot(s_hi)
        if ov:
            found_hi = True
            break
        s_lo = s_hi
        s_hi += 2.0 if s_hi < 10.0 else 4.0
        if s_hi > 45.0:
            break
    if not found_hi:
        return np.nan, False

    for _ in range(45):
        s_mid = 0.5 * (s_lo + s_hi)
        ov, sol = shoot(s_mid)
        if ov:
            s_hi = s_mid
        else:
            s_lo = s_mid
        if abs(s_hi - s_lo) < 1e-10:
            break

    # Compute S_3 on final trajectory (truncate cleanly at closest approach to 0)
    _, sol = shoot(s_lo)
    r = sol.t
    phi = np.maximum(sol.y[0], 0.0)
    dphi = sol.y[1]
    V_vals = V_spl(phi) - V0
    integrand = 4.0 * np.pi * r**2 * (0.5 * dphi**2 + V_vals)
    S3 = float(np.trapezoid(integrand, r)) if hasattr(np, "trapezoid") else float(np.trapz(integrand, r))
    return S3 / T, True


def find_Tc_and_Tn_1d(veff: EffectivePotential, T_low: float = 30.0, T_high: float = 200.0, S_target: float = 140.0):
    """Find T_c (degenerate minima) and T_n (S_3(T_n)/T_n = S_target) for a 1D potential."""
    def dV_min(T):
        _, V0, pb, Vb = find_1d_minima(veff, T)
        if pb is None:
            return +1e12
        return Vb - V0

    # Find T_c where dV_min changes sign
    Ts = np.linspace(T_low, T_high, 80)
    vals = [dV_min(t) for t in Ts]
    T_c = None
    for i in range(len(Ts) - 1):
        if vals[i] < 0 and vals[i + 1] > 0:
            T_c = scipy.optimize.brentq(dV_min, Ts[i], Ts[i + 1], xtol=1e-4)
            break
    if T_c is None:
        return None, None, None

    # Find T_0 (loss of barrier) by searching downward from T_c
    def has_barrier(T):
        _, _, pb, Vb = find_1d_minima(veff, T)
        if pb is None:
            return False
        xs = np.linspace(0.0, pb, 120)
        Vs = np.asarray(veff.evaluate(Fields.castFromNumpy(xs[:, None]), T), dtype=float)
        return float(np.max(Vs)) > float(Vs[0]) + 1e-8 * T**4

    T_scan = np.linspace(T_c * 0.995, T_low, 80)
    bracket = None
    prev_t, prev_s = None, None
    for t in T_scan:
        if not has_barrier(t):
            break
        _, _, pb, _ = find_1d_minima(veff, t)
        s3t, ok = compute_S3_over_T_1d(veff, t, pb)
        if not ok or not np.isfinite(s3t):
            continue
        if prev_s is not None and (prev_s - S_target) * (s3t - S_target) <= 0:
            bracket = (t, prev_t)
            break
        prev_t, prev_s = t, s3t
        if s3t < S_target:
            # already below S_target on first valid point
            return float(T_c), float(t), float(pb)

    if bracket is None:
        return float(T_c), None, None

    def obj(T):
        _, _, pb, _ = find_1d_minima(veff, T)
        s3t, ok = compute_S3_over_T_1d(veff, T, pb)
        return s3t - S_target

    T_n = float(scipy.optimize.brentq(obj, bracket[0], bracket[1], xtol=1e-3))
    _, _, phi_n, _ = find_1d_minima(veff, T_n)
    return float(T_c), T_n, float(phi_n)
