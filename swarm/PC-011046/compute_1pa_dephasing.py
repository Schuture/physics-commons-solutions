#!/usr/bin/env python3
"""Complete quantitative analysis of missing 1PA phase contributions for
nonspinning quasicircular Schwarzschild small-mass-ratio inspirals (PC-011046).

Uses genuine public BHPToolkit self-force data (stored in ./data/):
  - Flux_Edot.dat (1SF infinity & horizon fluxes, r in [6, 10000] M, 10000 pts)
  - 1SFCircShwarzDotEInf.m, 1SFCircShwarzDotEHorizon.m (WaSABI 1PAT1/1PAT1ea)
  - 2SFCircShwarzDotEInf.m (WaSABI, from Warburton et al. 2021 [2107.01298])
  - 1SFCircShwarzRedshfit.m (WaSABI 1SF Detweiler redshift z_1SF)
  - Slow_chi1_2SFCircShwarzDotEInf.m, Slow_chi1_2SFCircShwarzDotEHorizon.m (WaSABI)
  - SecondOrderEbindingEnergy.dat (Pound et al. 2020 [1908.07419])
  - Redshift_and_spin_invariants.dat (Dolan et al. 2015 [1406.4890])
  - Horizon_PN_22p5.m (Fujita 2015 [1412.5689], SeriesData y^9..y^27, 4PN to 22.0PN w/ O(y^{55/2}) rem.)

Outputs compact JSON tables to ./results/dephasing_results.json and prints summaries.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import pathlib
import re
from typing import Callable

import mpmath as mp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator, make_interp_spline
from scipy.optimize import brentq

DATA_DIR = pathlib.Path(__file__).resolve().parent / "data"
RES_DIR = pathlib.Path(__file__).resolve().parent / "results"
GAMMA_E = 0.5772156649015328606
B0_BHPT = 2.0 / math.sqrt(math.e)  # 2M / sqrt(e) ~ 1.2130613 M


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_wl_num(tok: str) -> float:
    tok = tok.strip()
    if "/" in tok and "e" not in tok.lower():
        a, b = tok.split("/")
        return float(a) / float(b)
    return float(tok)


def load_wl_pairs_real(path: pathlib.Path) -> np.ndarray:
    s = path.read_text()
    s = re.sub(r"\(\*.*?\*\)", "", s, flags=re.S)
    s = s.replace("*^", "e").replace(" ", "").replace("\n", "")
    pairs = re.findall(r"\{([^,{}]+),([^,{}]+)\}", s)
    return np.array([[parse_wl_num(a), parse_wl_num(b)] for a, b in pairs], dtype=float)


def load_wl_pairs_complex(path: pathlib.Path) -> list[tuple[float, complex]]:
    s = path.read_text()
    s = re.sub(r"\(\*.*?\*\)", "", s, flags=re.S)
    s = s.replace("*^", "e").replace("*I", "j").replace(" ", "").replace("\n", "")
    pairs = re.findall(r"\{([^,{}]+),([^,{}]+)\}", s)
    return [(float(a), complex(b)) for a, b in pairs]


def parse_horizon_pn_series(path: pathlib.Path) -> tuple[list[str], int, int]:
    txt = path.read_text()
    m = re.search(r"SeriesData\[y,\s*0,\s*\{(.*)\},\s*(\d+),\s*(\d+),\s*(\d+)\]", txt, flags=re.S)
    if not m:
        raise ValueError(f"Could not parse SeriesData in {path}")
    body = m.group(1)
    n_min, denom = int(m.group(2)), int(m.group(4))
    terms, buf, depth = [], [], 0
    for ch in body:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0:
            terms.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
    terms.append("".join(buf).strip())
    return terms, n_min, denom


def eval_wl_pn_term(expr: str, yval: mp.mpf) -> mp.mpf:
    e = (
        expr.replace("Log[", "log(")
        .replace("Zeta[", "zeta(")
        .replace("[", "(")
        .replace("]", ")")
        .replace("^", "**")
        .replace("Pi", "pi")
        .replace("EulerGamma", "euler")
        .replace("Logy", "logy")
    )
    tree = ast.parse(e, mode="eval")
    ns = {"pi": mp.pi, "euler": mp.euler, "log": mp.log, "zeta": mp.zeta, "logy": mp.log(yval)}

    def ev(node):
        if isinstance(node, ast.Expression):
            return ev(node.body)
        if isinstance(node, ast.Constant):
            return mp.mpf(node.value)
        if isinstance(node, ast.Name):
            return ns[node.id]
        if isinstance(node, ast.UnaryOp):
            v = ev(node.operand)
            return -v if isinstance(node.op, ast.USub) else v
        if isinstance(node, ast.BinOp):
            a, b = ev(node.left), ev(node.right)
            if isinstance(node.op, ast.Add):
                return a + b
            if isinstance(node.op, ast.Sub):
                return a - b
            if isinstance(node.op, ast.Mult):
                return a * b
            if isinstance(node.op, ast.Div):
                return a / b
            if isinstance(node.op, ast.Pow):
                return a**b
        if isinstance(node, ast.Call):
            fn = ev(node.func)
            return fn(*(ev(arg) for arg in node.args))
        raise ValueError(f"Unsupported AST node: {ast.dump(node)}")

    return ev(tree)


class SFData:
    """Container for all genuine BHPToolkit 1SF/2SF datasets and interpolants."""

    def __init__(self, flux_thin: int = 1, spline_kind: str = "cubic", use_wasabi_1sf: bool = False):
        self.flx_raw = np.loadtxt(DATA_DIR / "Flux_Edot.dat")[::-1]  # ascending r
        self.wa_f1i = load_wl_pairs_real(DATA_DIR / "1SFCircShwarzDotEInf.m")
        self.wa_f1h = load_wl_pairs_real(DATA_DIR / "1SFCircShwarzDotEHorizon.m")
        f2_raw = load_wl_pairs_complex(DATA_DIR / "2SFCircShwarzDotEInf.m")
        self.r2 = np.array([math.exp(a) for a, _ in f2_raw])
        self.f2 = np.array([np.real(np.exp(b)) for _, b in f2_raw])
        self.z1 = load_wl_pairs_real(DATA_DIR / "1SFCircShwarzRedshfit.m")
        self.fa_i = load_wl_pairs_real(DATA_DIR / "Slow_chi1_2SFCircShwarzDotEInf.m")
        self.fa_h = load_wl_pairs_real(DATA_DIR / "Slow_chi1_2SFCircShwarzDotEHorizon.m")
        self.e2_raw = np.loadtxt(DATA_DIR / "SecondOrderEbindingEnergy.dat")
        self.rs_raw = np.loadtxt(DATA_DIR / "Redshift_and_spin_invariants.dat")

        if use_wasabi_1sf:
            r1 = self.wa_f1i[::flux_thin, 0]
            fi1 = self.wa_f1i[::flux_thin, 1]
            fh1 = self.wa_f1h[::flux_thin, 1]
        else:
            r1 = self.flx_raw[::flux_thin, 0]
            fi1 = self.flx_raw[::flux_thin, 1]
            fh1 = self.flx_raw[::flux_thin, 2]
            if r1[-1] != self.flx_raw[-1, 0]:
                r1 = np.append(r1, self.flx_raw[-1, 0])
                fi1 = np.append(fi1, self.flx_raw[-1, 1])
                fh1 = np.append(fh1, self.flx_raw[-1, 2])

        self._fi_sp = self._make_spline(np.log(r1), np.log(fi1), spline_kind)
        self._fh_sp = self._make_spline(np.log(r1), np.log(fh1), spline_kind)
        self._f2_sp = self._make_spline(np.log(self.r2), np.log(-self.f2), spline_kind)
        self._z_sp = self._make_spline(self.z1[:, 0], self.z1[:, 1], spline_kind)
        self._fa_i_sp = self._make_spline(self.fa_i[:, 0], self.fa_i[:, 1], spline_kind)
        self._fa_h_sp = self._make_spline(self.fa_h[:, 0], self.fa_h[:, 1], spline_kind)

        # Second-order binding energy arrays sorted ascending in y = 1/inv_y
        inv_y = self.e2_raw[:, 0]
        idx = np.argsort(1.0 / inv_y)
        self.e2_y = (1.0 / inv_y)[idx]
        self.e2_inv_y = inv_y[idx]
        self.e2_ESF = self.e2_raw[idx, 1]
        self.e2_err = self.e2_raw[idx, 2]
        self.e2_Econs = self.e2_raw[idx, 3]
        self.e2_EFL = self.e2_raw[idx, 4]
        self._dE_sf_sp = self._make_spline(self.e2_y, self.e2_ESF - self.e2_EFL, spline_kind)
        self._dE_cons_sp = self._make_spline(self.e2_y, self.e2_Econs - self.e2_EFL, spline_kind)
        self._dE_sf_minus_cons_sp = self._make_spline(self.e2_y, self.e2_ESF - self.e2_Econs, spline_kind)

        # Exact derivative of EFLx (1PAT1.m)
        x_z = self.z1[:, 0]
        self._eflx_sp = self._make_spline(
            x_z,
            0.5 * self._z_sp(x_z)
            - (x_z / 3.0) * self._z_sp(x_z, 1)
            - 1.0
            + np.sqrt(1.0 - 3.0 * x_z)
            + (x_z / 6.0) * (7.0 - 24.0 * x_z) / (1.0 - 3.0 * x_z) ** 1.5,
            spline_kind,
        )

    @staticmethod
    def _make_spline(x: np.ndarray, y: np.ndarray, kind: str):
        if kind == "cubic":
            return CubicSpline(x, y)
        if kind == "quintic":
            return make_interp_spline(x, y, k=5)
        if kind == "pchip":
            return PchipInterpolator(x, y)
        raise ValueError(f"Unknown spline kind: {kind}")

    def F1_inf(self, r: float) -> float:
        return float(np.exp(self._fi_sp(math.log(r))))

    def F1_H(self, r: float) -> float:
        return float(np.exp(self._fh_sp(math.log(r))))

    def F1_tot(self, r: float) -> float:
        return self.F1_inf(r) + self.F1_H(r)

    def dF1_tot_dr(self, r: float) -> float:
        lr = math.log(r)
        fi = float(np.exp(self._fi_sp(lr))) * float(self._fi_sp(lr, 1)) / r
        fh = float(np.exp(self._fh_sp(lr))) * float(self._fh_sp(lr, 1)) / r
        return fi + fh

    def F2_inf(self, r: float) -> float:
        return -float(np.exp(self._f2_sp(math.log(r))))

    def Fa_tot(self, r: float) -> float:
        return float(self._fa_i_sp(r) + self._fa_h_sp(r))

    def Fa_inf(self, r: float) -> float:
        return float(self._fa_i_sp(r))

    def Fa_H(self, r: float) -> float:
        return float(self._fa_h_sp(r))

    def EFLx_prime(self, x: float) -> float:
        return float(self._eflx_sp(x, 1))

    @staticmethod
    def a_fac(x: float) -> float:
        return 3.0 * (1.0 - 3.0 * x) ** 1.5 * math.sqrt(x) / (1.0 - 6.0 * x)

    def F0(self, r: float) -> float:
        return self.a_fac(1.0 / r) * self.F1_tot(r)

    def F1_base(self, r: float) -> float:
        """Original 1PAT1 F1 (uses EFL and F2_inf, no F2_H, no evolving primary)."""
        x = 1.0 / r
        return self.a_fac(x) * (
            self.F2_inf(r) + (2.0 * (1.0 - 3.0 * x) ** 1.5 / (1.0 - 6.0 * x)) * self.F1_tot(r) * self.EFLx_prime(x)
        )

    def F1_extra(self, r: float) -> float:
        """Mathews et al. (2026) 1PAT1ea F1ExtraTerm (FH*E_dm1 + LH*E_dchi1)."""
        x = 1.0 / r
        return -(x**1.5) * (5.0 - 12.0 * x) / (1.0 - 6.0 * x) * self.F1_H(r)

    def F1_deltaM(self, r: float) -> float:
        """Mathews et al. (2026) 1PAT1ea F1deltaM."""
        x = 1.0 / r
        term1 = self.a_fac(x) * (-(2.0 / 3.0) * r * self.dF1_tot_dr(r))
        term2 = math.sqrt(1.0 - 3.0 * x) * math.sqrt(x) * (3.0 * (7.0 - 6.0 * x) * x - 2.0) / (1.0 - 6.0 * x) ** 2 * self.F1_tot(r)
        return term1 + term2

    def F1_s1(self, r: float) -> float:
        """Mathews et al. (2026) 1PAT1ea F1s1."""
        x = 1.0 / r
        term1 = self.a_fac(x) * self.Fa_tot(r)
        term2 = -2.0 * math.sqrt(1.0 - 3.0 * x) * x**2 * (36.0 * x**2 - 33.0 * x + 10.0) / (1.0 - 6.0 * x) ** 2 * self.F1_tot(r)
        return term1 + term2


# -------- EOB Factorized Horizon Flux (Nagar & Akcay 2012, PRD 85, 044025) --------

def eob_A_pade13(u: float, nu: float) -> float:
    """3PN EOB potential A(u; nu) = P^1_3[1 - 2u + 2 nu u^3 + a4 nu u^4]."""
    a4 = 94.0 / 3.0 - (41.0 / 32.0) * math.pi**2
    # Taylor: 1 + c1 u + c2 u^2 + c3 u^3 + c4 u^4 with c1=-2, c2=0, c3=2*nu, c4=a4*nu
    c1, c2, c3, c4 = -2.0, 0.0, 2.0 * nu, a4 * nu
    # Pade(1,3): (1 + n1 u) / (1 + d1 u + d2 u^2 + d3 u^3) = 1 + c1 u + c2 u^2 + c3 u^3 + c4 u^4 + O(u^5)
    # Matching coeffs of u^1..u^4:
    #   n1 = c1 + d1
    #   d1*c1 + d2 = -c2
    #   d1*c2 + d2*c1 + d3 = -c3
    #   d1*c3 + d2*c2 + d3*c1 = -c4
    # Since c2 = 0: d2 = -c1*d1, d3 = -c3 - c1*d2 = -c3 + c1^2*d1
    # Substitute into u^4: d1*c3 + (-c3 + c1^2*d1)*c1 = -c4 => d1*(c3 + c1^3) = c1*c3 - c4
    if nu == 0.0:
        return 1.0 - 2.0 * u
    denom = c3 + c1**3
    d1 = (c1 * c3 - c4) / denom
    d2 = -c1 * d1
    d3 = -c3 + c1**2 * d1
    n1 = c1 + d1
    return (1.0 + n1 * u) / (1.0 + d1 * u + d2 * u**2 + d3 * u**3)


def eob_Heff_of_x(x: float, nu: float) -> tuple[float, float, float]:
    """Return (u, Heff(x; nu), j_hat(x; nu)) for circular orbits in 3PN Pade(1,3) EOB."""
    if nu == 0.0:
        return x, (1.0 - 2.0 * x) / math.sqrt(1.0 - 3.0 * x), 1.0 / math.sqrt(1.0 - 3.0 * x)

    def m_omega_from_u(u: float) -> tuple[float, float, float]:
        h = 1e-7 * max(u, 1e-4)
        A = eob_A_pade13(u, nu)
        Ap = (eob_A_pade13(u + h, nu) - eob_A_pade13(u - h, nu)) / (2.0 * h)
        # (u^2 A)' = 2u A + u^2 A'
        j2 = -Ap / (2.0 * u * A + u**2 * Ap)
        Heff = math.sqrt(A * (1.0 + j2 * u**2))
        Hreal = math.sqrt(1.0 + 2.0 * nu * (Heff - 1.0))
        mom = A * math.sqrt(j2) * u**2 / (Hreal * Heff)
        return mom, Heff, math.sqrt(j2)

    target = x**1.5
    u = brentq(lambda uv: m_omega_from_u(uv)[0] - target, 0.5 * x, 1.5 * x, xtol=1e-14, rtol=1e-13)
    _, Heff, j = m_omega_from_u(u)
    j_hat = j * math.sqrt(x)  # j_N = 1/sqrt(x)
    return u, Heff, j_hat


def eob_horizon_flux_NA12(x: float, nu: float, sf: SFData | None = None, barycentric: bool = True) -> float:
    """Nagar & Akcay (2012) Eqs. (35)-(36) factorized horizon flux (22 + 21 modes).
    If sf is provided, calibrates rho_22^H(x; 0) so nu=0 reproduces exact Flux_Edot.dat
    (minus the 21 mode modeled via j_hat^2) while keeping exact O(nu) 1PN residual (-5/4 nu x)
    and exact 3PN EOB effective source H_eff(x; nu).
    """
    X1 = 0.5 * (1.0 + math.sqrt(1.0 - 4.0 * nu))
    X2 = 1.0 - X1
    fac_nu = 1.0 - 4.0 * nu + 2.0 * nu**2
    _, Heff, j_hat = eob_Heff_of_x(x, nu)
    F22_LO = (32.0 / 5.0) * fac_nu * x**9
    F21_LO = (32.0 / 5.0) * fac_nu * x**10
    if sf is None:
        rho22 = 1.0 + (4.0 - 21.0 * nu + 27.0 * nu**2 - 8.0 * nu**3) / (4.0 * fac_nu) * x
        f22 = F22_LO * Heff**2 * rho22**4
        f21 = F21_LO * j_hat**2
    else:
        # Calibrate nu=0 rho_22^H so F_22(x;0) + F_21(x;0) == exact F_1^H(1/x)!
        Heff0 = (1.0 - 2.0 * x) / math.sqrt(1.0 - 3.0 * x)
        jhat0 = 1.0 / math.sqrt(1.0 - 3.0 * x)
        f21_0 = (32.0 / 5.0) * x**10 * jhat0**2
        f22_0_exact = sf.F1_H(1.0 / x) - f21_0
        rho22_0 = (f22_0_exact / ((32.0 / 5.0) * x**9 * Heff0**2)) ** 0.25
        drho_nu = (4.0 - 21.0 * nu + 27.0 * nu**2 - 8.0 * nu**3) / (4.0 * fac_nu) - 1.0
        rho22 = rho22_0 + drho_nu * x
        f22 = F22_LO * Heff**2 * rho22**4
        f21 = F21_LO * j_hat**2
    tot = f22 + f21
    if barycentric:
        z1 = 1.0 - X2 * x - 0.5 * X2**2 * x
        tot *= z1
    return tot


def make_F2H_models(sf: SFData) -> dict[str, Callable[[float], float]]:
    """Return dictionary of F_H^(2)(x) models (coeff of nu^3 at fixed M*Omega)."""
    dnu_step = 1e-5

    def dnu_eob(x: float, calibrated: bool, barycentric: bool) -> float:
        s_in = sf if calibrated else None
        fp = eob_horizon_flux_NA12(x, dnu_step, s_in, barycentric)
        f0 = eob_horizon_flux_NA12(x, 0.0, s_in, barycentric)
        return (fp - f0) / dnu_step

    return {
        "Alb22_Eq31_audit": lambda x: (32.0 / 5.0) * x**9 * (-4.0 + 18.0 * x),
        "PN_0PN": lambda x: (32.0 / 5.0) * x**9 * (-4.0),
        "PN_1PN_local": lambda x: (32.0 / 5.0) * x**9 * (-4.0 - 21.0 * x),
        "PN_1PN_bary": lambda x: (32.0 / 5.0) * x**9 * (-4.0 - 22.0 * x),
        "Mult_1SF_m4": lambda x: -4.0 * sf.F1_H(1.0 / x),
        "Mult_1PNratio": lambda x: -(4.0 + 6.0 * x) * sf.F1_H(1.0 / x),
        "EOB_NA12_raw_local": lambda x: dnu_eob(x, False, False),
        "EOB_NA12_raw_bary": lambda x: dnu_eob(x, False, True),
        "EOB_NA12_cal_bary": lambda x: dnu_eob(x, True, True),
        "Env_m8_F1H": lambda x: -8.0 * sf.F1_H(1.0 / x),
        "Env_cal_plus50x2": lambda x: dnu_eob(x, True, True) + 50.0 * (32.0 / 5.0) * x**11,
        "Env_cal_minus50x2": lambda x: dnu_eob(x, True, True) - 50.0 * (32.0 / 5.0) * x**11,
    }


# -------- ODE Integrators (1PAT1, 1PAT1ea, and Perturbed Models) --------

def integrate_1pat1_ode(
    sf: SFData,
    nu: float,
    r0: float,
    rf: float,
    delta_F1_fn: Callable[[float], float] | None = None,
    method: str = "DOP853",
    rtol: float = 1e-12,
    atol: float = 1e-14,
) -> dict:
    """Integrate dOmega/dt = nu F0 + nu^2 (F1_base + delta_F1), dPhi/dt = Omega (M=1)."""
    om0 = r0 ** (-1.5)
    omf = rf ** (-1.5)

    def rhs(t, state):
        om = state[0]
        r = om ** (-2.0 / 3.0)
        f1 = sf.F1_base(r) + (delta_F1_fn(r) if delta_F1_fn is not None else 0.0)
        dom = nu * sf.F0(r) + nu**2 * f1
        return [dom, om]

    def stop_ev(t, state):
        return state[0] - omf

    stop_ev.terminal = True
    stop_ev.direction = 1.0

    # Estimate upper bound on integration time from 0PA quadrupole: 5/(256 nu) r0^4
    tmax = 2.0 * (5.0 / (256.0 * nu)) * r0**4 + 1e4
    sol = solve_ivp(rhs, (0.0, tmax), [om0, 0.0], method=method, rtol=rtol, atol=atol, events=stop_ev)
    if not sol.success or len(sol.t_events[0]) == 0:
        raise RuntimeError(f"ODE failed for nu={nu}, r0={r0}, rf={rf}: {sol.message}")
    return {
        "t_f": float(sol.t_events[0][0]),
        "phi_orb": float(sol.y_events[0][0][1]),
        "phi_22": float(2.0 * sol.y_events[0][0][1]),
        "nfev": int(sol.nfev),
    }


def integrate_1pat1ea_ode(
    sf: SFData,
    nu: float,
    r0: float,
    rf: float,
    include_extra: bool = True,
    include_dm: bool = True,
    include_dchi: bool = True,
    include_delta_F1: Callable[[float], float] | None = None,
    method: str = "DOP853",
    rtol: float = 1e-12,
    atol: float = 1e-14,
) -> dict:
    """Integrate the exact Mathews et al. (2026) 1PAT1ea coupled ODE (nonspinning start):
      dOmega/dt   = nu F0 + nu^2 (F1_base + F1ExtraTerm + dm*F1deltaM + delta_F1) + nu chi_t1 F1s1
      dPhi/dt     = Omega
      d(dm)/dt    = nu F1_H
      d(chi_t1)/dt = nu^2 r^(3/2) F1_H
    """
    om0 = r0 ** (-1.5)
    omf = rf ** (-1.5)

    def rhs(t, state):
        om, phi, dm, chit1 = state
        r = om ** (-2.0 / 3.0)
        f1 = sf.F1_base(r)
        if include_extra:
            f1 += sf.F1_extra(r)
        if include_dm:
            f1 += dm * sf.F1_deltaM(r)
        if include_delta_F1 is not None:
            f1 += include_delta_F1(r)
        dom = nu * sf.F0(r) + nu**2 * f1
        if include_dchi:
            dom += nu * chit1 * sf.F1_s1(r)
        fh = sf.F1_H(r)
        return [dom, om, nu * fh, nu**2 * r**1.5 * fh]

    def stop_ev(t, state):
        return state[0] - omf

    stop_ev.terminal = True
    stop_ev.direction = 1.0

    tmax = 2.0 * (5.0 / (256.0 * nu)) * r0**4 + 1e4
    sol = solve_ivp(rhs, (0.0, tmax), [om0, 0.0, 0.0, 0.0], method=method, rtol=rtol, atol=atol, events=stop_ev)
    if not sol.success or len(sol.t_events[0]) == 0:
        raise RuntimeError(f"1PAT1ea ODE failed for nu={nu}, r0={r0}, rf={rf}: {sol.message}")
    ev = sol.y_events[0][0]
    return {
        "t_f": float(sol.t_events[0][0]),
        "phi_orb": float(ev[1]),
        "phi_22": float(2.0 * ev[1]),
        "delta_m": float(ev[2]),
        "chi_t1": float(ev[3]),
        "nfev": int(sol.nfev),
    }


def integrate_1pat1_vs_ea_phase(sf: SFData, delta_F1_fn: Callable[[float], float], r0: float, rf: float) -> float:
    """Exact asymptotic O(nu^0) GW22 phase shift: Delta Phi_22 = -2 * int (Omega * delta_F1 / F0^2) dOmega."""
    def integrand(r):
        f0 = sf.F0(r)
        return -2.0 * r ** (-1.5) * delta_F1_fn(r) / (f0**2) * (1.5 * r ** (-2.5))

    val, _ = quad(integrand, rf, r0, epsabs=0.0, epsrel=1e-10, limit=200)
    return float(val)


def dE_to_dF1(sf: SFData, dE_prime_fn: Callable[[float], float]) -> Callable[[float], float]:
    """Convert d(E_new - E_FL)/dx into the corresponding delta F1(r)."""
    def fn(r: float) -> float:
        x = 1.0 / r
        return sf.a_fac(x) * (2.0 * (1.0 - 3.0 * x) ** 1.5 / (1.0 - 6.0 * x)) * sf.F1_tot(r) * dE_prime_fn(x)
    return fn


def dEdiss_dx(x: float, b0_over_M: float) -> float:
    lnmb0 = -math.log(b0_over_M)
    c0 = -(64.0 / 5.0) * lnmb0 + (64.0 / 5.0) * GAMMA_E + (128.0 / 5.0) * math.log(2.0) + 16.0 / 15.0
    c1 = 96.0 / 5.0
    return x**4 * (5.0 * (c0 + c1 * math.log(x)) + c1)


def Ediss_norm(y: np.ndarray, b0_over_M: float) -> np.ndarray:
    lnmb0 = -math.log(b0_over_M)
    return -(64.0 / 5.0) * lnmb0 + (96.0 / 5.0) * np.log(y) + (64.0 / 5.0) * GAMMA_E + (128.0 / 5.0) * math.log(2.0) + 16.0 / 15.0


# -------- Analysis Sections --------

def analyze_horizon_pn_convergence(sf: SFData) -> dict:
    terms, n_min, denom = parse_horizon_pn_series(DATA_DIR / "Horizon_PN_22p5.m")
    mp.mp.dps = 50
    radii = [6.0, 6.25, 7.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0]
    orders_k = [0, 2, 4, 6, 8, 12, 16, 20, 28, len(terms) - 1]
    table = {}
    for r in radii:
        yv = mp.mpf(1) / mp.mpf(r)
        fh_ex = sf.F1_H(r)
        fh_N = (32.0 / 5.0) * (1.0 / r) ** 9
        s = mp.mpf(0)
        row = {"exact_FH_over_FHN": fh_ex / fh_N, "orders": {}}
        for k, t in enumerate(terms):
            pwr = mp.mpf(n_min + k) / denom
            if t != "0":
                s += eval_wl_pn_term(t, yv) * (yv**pwr)
            if k in orders_k:
                val = float(s)
                row["orders"][f"{k / 2:.1f}PN"] = {
                    "ratio_to_FHN": val / fh_N,
                    "rel_err": abs(val - fh_ex) / fh_ex,
                }
        table[f"r={r}"] = row

    # Compare Nagar & Akcay (2012) raw nu=0 EOB factorized flux vs exact Flux_Edot.dat
    eob_bench = {}
    for r in [6.0, 6.25, 7.0, 8.0, 10.0, 15.0, 20.0, 30.0]:
        x = 1.0 / r
        ex = sf.F1_H(r)
        raw = eob_horizon_flux_NA12(x, 0.0, None, False)
        f2n_raw = (eob_horizon_flux_NA12(x, 1e-5, None, True) - eob_horizon_flux_NA12(x, 0.0, None, True)) / 1e-5
        f2n_cal = (eob_horizon_flux_NA12(x, 1e-5, sf, True) - eob_horizon_flux_NA12(x, 0.0, sf, True)) / 1e-5
        fh_N = (32.0 / 5.0) * x**9
        eob_bench[f"r={r}"] = {
            "F1H_exact_over_N": ex / fh_N,
            "F1H_NA12_raw_over_N": raw / fh_N,
            "NA12_raw_rel_err": (raw - ex) / ex,
            "F2H_1PN_bary_over_N": -4.0 - 22.0 * x,
            "F2H_NA12_raw_bary_over_N": f2n_raw / fh_N,
            "F2H_NA12_cal_bary_over_N": f2n_cal / fh_N,
            "F2H_cal_over_F1H": f2n_cal / ex,
            "F2H_Alb22_Eq31_over_N": -4.0 + 18.0 * x,
        }
    return {"pn_table": table, "eob_benchmark": eob_bench}


def analyze_part_iii(sf: SFData) -> dict:
    models = make_F2H_models(sf)
    # Check finite-difference convergence of EOB derivative
    eob_fd_conv = {}
    for x in [1.0 / 6.0, 1.0 / 10.0, 1.0 / 20.0]:
        vals = {}
        for h in [1e-4, 1e-5, 1e-6, 1e-7]:
            vals[f"h={h:.0e}"] = (eob_horizon_flux_NA12(x, h, sf, True) - eob_horizon_flux_NA12(x, 0.0, sf, True)) / h
        eob_fd_conv[f"r={1/x:.2f}"] = vals

    intervals = [
        ("r=30->6.25", 30.0, 6.25),
        ("r=30->6.05", 30.0, 6.05),
        ("r=30->6.002", 30.0, 6.002),
        ("r=20->6.05", 20.0, 6.05),
        ("r=10->6.25", 10.0, 6.25),
        ("Alb22_w22_0.023->0.09", (0.0115) ** (-2.0 / 3.0), (0.045) ** (-2.0 / 3.0)),
    ]
    asymptotic = {}
    for label, r0, rf in intervals:
        row = {}
        # Reference 0PA F1_H (nu * Delta Phi_22)
        dphi_0pa_f1h = integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * sf.F1_H(r), r0, rf)
        row["ref_0PA_nu_dPhi22_F1H"] = dphi_0pa_f1h
        for name, fn in models.items():
            row[name] = integrate_1pat1_vs_ea_phase(sf, lambda r, f=fn: sf.a_fac(1.0 / r) * f(1.0 / r), r0, rf)
        asymptotic[label] = row

    # Initial-radius convergence r0 -> infinity (using exact Flux_Edot.dat through r0=10000 M + analytic tail!)
    r0_conv = {}
    for r0 in [10.0, 20.0, 30.0, 50.0, 100.0, 300.0, 1000.0, 5000.0, 10000.0]:
        f1h_0pa = integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * sf.F1_H(r), r0, 6.05)
        p_0pn = integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["PN_0PN"](1.0 / r), r0, 6.05)
        p_1pn = integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["PN_1PN_bary"](1.0 / r), r0, 6.05)
        p_m4 = integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["Mult_1SF_m4"](1.0 / r), r0, 6.05)
        p_cal = integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["EOB_NA12_cal_bary"](1.0 / r), r0, 6.05)
        r0_conv[f"r0={r0:.0f}"] = {
            "ref_0PA_nu_dPhi22_F1H": f1h_0pa,
            "PN_0PN": p_0pn,
            "PN_1PN_bary": p_1pn,
            "Mult_1SF_m4": p_m4,
            "EOB_NA12_cal_bary": p_cal,
        }
    # Analytic tail r0 = 10000 -> infinity for PN_0PN:
    # dPhi22 = -2 * int_0^{x0} [x^(3/2) * a(x) * (-4 * 32/5 x^9) / (a(x) * 32/5 x^5)^2] * (3/2 x^(1/2)) dx
    # With a(x) ~ 3 x^(1/2): +8 * (3/2) / (3 * 32/5) * int_0^{x0} x^(1/2) dx = (5/8) * (2/3) x0^(3/2) = (5/12) x0^(3/2).
    x_tail = 1.0 / 10000.0
    tail_0pn_inf = (5.0 / 12.0) * x_tail**1.5
    tail_0pa_f1h_inf = -(5.0 / 48.0) * x_tail**1.5
    # Verify tail formula between r=5000 and r=10000:
    exact_slice_0pn = r0_conv["r0=10000"]["PN_0PN"] - r0_conv["r0=5000"]["PN_0PN"]
    analytic_slice_0pn = (5.0 / 12.0) * ((1.0 / 5000.0) ** 1.5 - (1.0 / 10000.0) ** 1.5)
    # Audit Albertini et al. (2022) LSO horizon-flux ratio:
    ratio_f1h_f1i_r6 = sf.F1_H(6.0) / sf.F1_inf(6.0)
    ratio_f2h_f2i_r625 = {
        "PN_1PN_bary": abs(models["PN_1PN_bary"](1.0 / 6.25) / sf.F2_inf(6.25)),
        "EOB_NA12_cal_bary": abs(models["EOB_NA12_cal_bary"](1.0 / 6.25) / sf.F2_inf(6.25)),
        "Alb22_Eq31": abs(models["Alb22_Eq31_audit"](1.0 / 6.25) / sf.F2_inf(6.25)),
    }
    return {
        "asymptotic_O_nu0_GW22_rad": asymptotic,
        "r0_convergence_to_6p05": r0_conv,
        "analytic_tail_10000_to_inf_PN_0PN": tail_0pn_inf,
        "analytic_tail_10000_to_inf_0PA_nu_F1H": tail_0pa_f1h_inf,
        "tail_5000_to_10000_exact_vs_analytic": [exact_slice_0pn, analytic_slice_0pn],
        "audit_F1H_over_F1inf_at_r6": ratio_f1h_f1i_r6,
        "audit_abs_F2H_over_F2inf_at_r6p25": ratio_f2h_f2i_r625,
        "eob_fd_step_convergence": eob_fd_conv,
    }


def analyze_part_ii(sf: SFData) -> dict:
    # Full asymptotic O(nu^0) decomposition
    decomp = {}
    for label, r0, rf in [("r=30->6.25", 30.0, 6.25), ("r=30->6.05", 30.0, 6.05), ("r=20->6.05", 20.0, 6.05), ("r=10->6.25", 10.0, 6.25)]:
        rs = np.geomspace(rf, r0, 300)
        dm_vals = np.array([quad(lambda rp: (sf.F1_H(rp) / sf.F0(rp)) * (1.5 * rp**-2.5), r, r0, epsrel=1e-11)[0] for r in rs])
        dc_vals = np.array([quad(lambda rp: (rp**1.5 * sf.F1_H(rp) / sf.F0(rp)) * (1.5 * rp**-2.5), r, r0, epsrel=1e-11)[0] for r in rs])
        dm_sp = CubicSpline(rs, dm_vals)
        dc_sp = CubicSpline(rs, dc_vals)

        p_extra = integrate_1pat1_vs_ea_phase(sf, sf.F1_extra, r0, rf)
        p_dm = integrate_1pat1_vs_ea_phase(sf, lambda r: float(dm_sp(r)) * sf.F1_deltaM(r), r0, rf)
        p_chi = integrate_1pat1_vs_ea_phase(sf, lambda r: float(dc_sp(r)) * sf.F1_s1(r), r0, rf)
        decomp[label] = {
            "delta_m_final": float(dm_sp(rf)),
            "delta_chi1_over_nu_final": float(dc_sp(rf)),
            "GW22_F1ExtraTerm": p_extra,
            "GW22_dm_F1deltaM": p_dm,
            "GW22_dchi1_F1s1": p_chi,
            "GW22_total_ii": p_extra + p_dm + p_chi,
        }

    # Note: Albertini et al. (2022) comparison (r=100 -> 6.001)
    dm_100 = quad(lambda rp: (sf.F1_H(rp) / sf.F0(rp)) * (1.5 * rp**-2.5), 6.001, 100.0, epsrel=1e-11)[0]
    ds_100 = quad(lambda rp: (rp**1.5 * sf.F1_H(rp) / sf.F0(rp)) * (1.5 * rp**-2.5), 6.001, 100.0, epsrel=1e-11)[0]

    # Exact ODE cross-check for finite q, plus Matthews et al. (2026) Fig. 3 check (q=10)
    # Also check induced-spin ISCO shift: dr_ISCO/dchi = -4*sqrt(2/3) ~ -3.266 (prograde)
    ode_q = {}
    for q in [10, 100, 1000, 10000, 100000, 1000000]:
        nu = q / (1.0 + q) ** 2
        r0 = 30.0
        # Respect 1PAT1.m stopcondition: r_stop(nu) = Max[6.25, 6.05 + 4.5*nu - 1.5*nu^2]
        rf = max(6.25, 6.05 + 4.5 * nu - 1.5 * nu**2)
        b = integrate_1pat1_ode(sf, nu, r0, rf)
        ea = integrate_1pat1ea_ode(sf, nu, r0, rf)
        ea_extra = integrate_1pat1ea_ode(sf, nu, r0, rf, include_extra=True, include_dm=False, include_dchi=False)
        ea_dm = integrate_1pat1ea_ode(sf, nu, r0, rf, include_extra=False, include_dm=True, include_dchi=False)
        ea_chi = integrate_1pat1ea_ode(sf, nu, r0, rf, include_extra=False, include_dm=False, include_dchi=True)
        ode_q[f"q={q}"] = {
            "nu": nu,
            "rf_used": rf,
            "t_f_M": b["t_f"],
            "phi_22_1PAT1": b["phi_22"],
            "dPhi22_ii_total": ea["phi_22"] - b["phi_22"],
            "dPhi22_F1Extra": ea_extra["phi_22"] - b["phi_22"],
            "dPhi22_dm": ea_dm["phi_22"] - b["phi_22"],
            "dPhi22_dchi": ea_chi["phi_22"] - b["phi_22"],
            "delta_m_final": ea["delta_m"],
            "chi_t1_final": ea["chi_t1"],
            "dr_ISCO_from_chi_t1": -4.0 * math.sqrt(2.0 / 3.0) * ea["chi_t1"],
        }

    # Check q=10, r0=10..15 -> r_f=6.42 (just above 1PAT1 stopcondition 6.412, Mathews+26 Fig. 3 regime)
    nu10 = 10.0 / 121.0
    rf10 = 6.45
    m_fig3 = {}
    for r0 in [10.0, 12.0, 14.0, 15.0]:
        b = integrate_1pat1_ode(sf, nu10, r0, rf10)
        ea = integrate_1pat1ea_ode(sf, nu10, r0, rf10)
        m_fig3[f"q=10_r0={r0}_rf={rf10}"] = {
            "t_f_M": b["t_f"],
            "delta_m_final": ea["delta_m"],
            "chi_t1_final": ea["chi_t1"],
            "dPhi22_ea_minus_1PAT1": ea["phi_22"] - b["phi_22"],
        }
    return {
        "asymptotic_decomposition": decomp,
        "Alb22_check_r100_to_6p001": {"delta_m1": dm_100, "delta_s1": ds_100},
        "finite_q_ODE_r30_to_6p25": ode_q,
        "Mathews26_Fig3_regime": m_fig3,
    }


def analyze_part_i(sf: SFData) -> dict:
    y = sf.e2_y
    inv_y = sf.e2_inv_y
    E_SF, E_cons, E_FL, err = sf.e2_ESF, sf.e2_Econs, sf.e2_EFL, sf.e2_err

    # 1. Verify E_SF - E_cons = -F1_inf + 3*F1_H (for r >= 6)
    bc_check = []
    for i in range(len(y)):
        r = float(inv_y[i])
        if r >= 6.0:
            diff_num = float(E_SF[i] - E_cons[i])
            f1i = sf.F1_inf(r)
            f1h = sf.F1_H(r)
            pred = -f1i + 3.0 * f1h
            bc_check.append({
                "r": r,
                "E_SF_minus_E_cons": diff_num,
                "minus_F1inf": -f1i,
                "minus_F1inf_plus_3F1H": pred,
                "rel_err_vs_minus_F1inf": abs(diff_num + f1i) / f1i,
                "rel_err_vs_minus_F1inf_plus_3F1H": abs(diff_num - pred) / abs(pred),
                "implied_F1H_coeff": (diff_num + f1i) / f1h,
            })

    # 2. Compare E_cons - E_FL against Trestini (2025) Eq. (5.7a) zero-parameter predictions
    trestini_cmp = []
    for i in range(len(y)):
        r = float(inv_y[i])
        if 5.0 <= r <= 30.0:
            dnorm = float((E_cons[i] - E_FL[i]) / y[i] ** 5)
            snorm = float(err[i] / y[i] ** 5)
            row = {"r": r, "y": float(y[i]), "data_norm": dnorm, "err_norm": snorm}
            for lab, b0m in [("M", 1.0), ("2M_over_sqrte", B0_BHPT), ("2M", 2.0)]:
                pred = float(Ediss_norm(np.array([y[i]]), b0m)[0])
                row[f"pred_{lab}"] = pred
                row[f"res_{lab}"] = dnorm - pred
                row[f"frac_explained_{lab}"] = 1.0 - abs(dnorm - pred) / abs(dnorm)
            trestini_cmp.append(row)

    # 3. Weighted least-squares fits for b0/M (and free log coeff)
    Y_b0M = (E_cons - E_FL) / y**5 - Ediss_norm(y, 1.0)
    sig = err / y**5
    wls_fits = {}
    for rmin in [5.0, 6.0, 7.0, 8.0, 9.0, 10.0]:
        m = inv_y >= rmin
        w = 1.0 / sig[m]
        ym, Ym = y[m], Y_b0M[m]
        entry = {"N": int(m.sum())}
        for mod, cols in [("lin", [np.ones_like(ym), ym]), ("quad", [np.ones_like(ym), ym, ym**2]), ("p1p5", [np.ones_like(ym), ym, ym**1.5])]:
            X = np.column_stack(cols)
            Xw = X * w[:, None]
            cov = np.linalg.inv(Xw.T @ Xw)
            beta = cov @ (Xw.T @ (Ym * w))
            chi2 = float(np.sum(((Ym - X @ beta) * w) ** 2))
            dof = int(len(ym) - X.shape[1])
            b0 = float(math.exp(beta[0] / (64.0 / 5.0)))
            b0_err = float(b0 * math.sqrt(cov[0, 0]) / (64.0 / 5.0))
            entry[mod] = {
                "b0_over_M": b0,
                "b0_err": b0_err,
                "coeffs": [float(c) for c in beta],
                "chi2_per_dof": chi2 / dof,
            }
        wls_fits[f"r>={rmin:.0f}"] = entry

    free_log_fits = {}
    for rmin in [5.0, 6.0, 7.0]:
        m = inv_y >= rmin
        w = 1.0 / sig[m]
        ym = y[m]
        Yr = (E_cons[m] - E_FL[m]) / ym**5
        X = np.column_stack([np.ones_like(ym), np.log(ym), ym, ym**2])
        Xw = X * w[:, None]
        cov = np.linalg.inv(Xw.T @ Xw)
        beta = cov @ (Xw.T @ (Yr * w))
        chi2 = float(np.sum(((Yr - X @ beta) * w) ** 2))
        free_log_fits[f"r>={rmin:.0f}"] = {
            "a_ln": float(beta[1]),
            "a_ln_err": float(math.sqrt(cov[1, 1])),
            "theory_Trestini": 19.2,
            "chi2_per_dof": chi2 / (len(ym) - 4),
        }

    # 4. Reproduce Albertini et al. (2022) Fig. 1 (Q_1^omega(E_cons) - Q_1^omega(E_FL))
    alb_fig1 = []
    for w22 in [0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09]:
        x = (w22 / 2.0) ** (2.0 / 3.0)
        dQ1_cons = -(4.0 / 3.0) * x**2.5 / sf.F1_tot(1.0 / x) * float(sf._dE_cons_sp(x, 1))
        dQ1_sf = -(4.0 / 3.0) * x**2.5 / sf.F1_tot(1.0 / x) * float(sf._dE_sf_sp(x, 1))
        dQ1_diss = -(4.0 / 3.0) * x**2.5 / sf.F1_tot(1.0 / x) * dEdiss_dx(x, B0_BHPT)
        alb_fig1.append({
            "omega_22": w22,
            "x": x,
            "r": 1.0 / x,
            "dQ1_Econs_minus_EFL": dQ1_cons,
            "dQ1_ESF_minus_EFL": dQ1_sf,
            "dQ1_4PN_Ediss_2M_sqrte": dQ1_diss,
        })

    # 5. Dephasing Delta Phi_22^(i) + Monte Carlo error bar propagation from err_E!
    rng = np.random.default_rng(20261225)
    n_mc = 1000
    intervals = [
        ("Alb22_w22_0.023->0.09", (0.0115) ** (-2.0 / 3.0), (0.045) ** (-2.0 / 3.0)),
        ("r=30->6.25", 30.0, 6.25),
        ("r=30->6.05", 30.0, 6.05),
        ("r=20->6.05", 20.0, 6.05),
        ("r=10->6.25", 10.0, 6.25),
    ]
    deph = {}
    for label, r0, rf in intervals:
        x1, x2 = 1.0 / r0, 1.0 / rf
        p_sf = integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: float(sf._dE_sf_sp(x, 1))), r0, rf)
        p_co = integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: float(sf._dE_cons_sp(x, 1))), r0, rf)
        p_d_05 = integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: dEdiss_dx(x, 0.5)), r0, rf)
        p_d_1 = integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: dEdiss_dx(x, 1.0)), r0, rf)
        p_d_b0 = integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: dEdiss_dx(x, B0_BHPT)), r0, rf)
        p_d_2 = integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: dEdiss_dx(x, 2.0)), r0, rf)
        p_res = p_co - p_d_b0

        # Analytic check of E_SF - E_cons = -F1_inf + 3*F1_H:
        def d_bc(x: float) -> float:
            r = 1.0 / x
            h = 1e-6 * x
            dfi = (sf.F1_inf(1.0 / (x + h)) - sf.F1_inf(1.0 / (x - h))) / (2.0 * h)
            dfh = (sf.F1_H(1.0 / (x + h)) - sf.F1_H(1.0 / (x - h))) / (2.0 * h)
            return -dfi + 3.0 * dfh

        p_bc_analytic = integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, d_bc), r0, rf)

        # Propagate SecondOrderEbindingEnergy.dat error bars err_E via smooth MC draws
        # Use integration by parts on dPhi22 = -2 int_{x1}^{x2} (x^{3/2}/F1) dE' dx:
        #   = [-2 (x^{3/2}/F1) dE]_{x1}^{x2} + 2 int_{x1}^{x2} d(x^{3/2}/F1)/dx * dE dx
        # (Exact, and avoids taking derivatives of noisy MC draws!)
        grid = np.linspace(x1, x2, 400)
        ker = -2.0 * grid**1.5 / np.array([sf.F1_tot(1.0 / xv) for xv in grid])
        dk_dx = np.gradient(ker, grid)
        # Basis matrix mapping knot vector e_vals -> dPhi22 via linear spline + exact trapezoidal IBP
        e_knots = sf.e2_y
        # Interpolate linear hat basis functions (or cubic spline basis) onto grid
        basis = np.zeros((len(e_knots), len(grid)))
        for k in range(len(e_knots)):
            ev = np.zeros(len(e_knots))
            ev[k] = 1.0
            sp_k = CubicSpline(e_knots, ev)
            basis[k] = sp_k(grid)
        # Linear functional w_k such that dPhi22(e) = sum_k w_k * e_k
        trap_w = np.full(len(grid), (grid[-1] - grid[0]) / (len(grid) - 1))
        trap_w[0] *= 0.5
        trap_w[-1] *= 0.5
        w_lin = basis[:, -1] * ker[-1] - basis[:, 0] * ker[0] - (basis @ (dk_dx * trap_w))
        # Verify linear functional reproduces p_co!
        p_co_ibp = float(w_lin @ (E_cons - E_FL))
        # Uncorrelated Gaussian sigma AND worst-case correlated L1 bound:
        sig_uncorr = float(math.sqrt(np.sum((w_lin * err) ** 2)))
        sig_corr_env = float(np.sum(np.abs(w_lin) * err))
        # Also run direct MC check with N=1000 draws:
        draws = rng.normal(0.0, 1.0, size=(n_mc, len(err))) * err[None, :]
        mc_std = float(np.std(draws @ w_lin))

        deph[label] = {
            "E_SF_minus_E_FL": p_sf,
            "E_cons_minus_E_FL": p_co,
            "E_cons_minus_E_FL_IBP_check": p_co_ibp,
            "err_uncorr_1sigma": sig_uncorr,
            "err_uncorr_MC_1sigma": mc_std,
            "err_corr_L1_envelope": sig_corr_env,
            "E_SF_minus_E_cons": p_sf - p_co,
            "analytic_minus_F1inf_plus_3F1H": p_bc_analytic,
            "Trestini_4PN_Ediss_b0_0p5M": p_d_05,
            "Trestini_4PN_Ediss_b0_1M": p_d_1,
            "Trestini_4PN_Ediss_b0_2M_sqrte": p_d_b0,
            "Trestini_4PN_Ediss_b0_2M": p_d_2,
            "residual_Econs_minus_Ediss_2M_sqrte": p_res,
        }

    # 6. Check WaSABI 2SFCircShwarzDotEInf.m against 4.5PN_x vs 4.5PN_y(b0) (r in [12, 30])
    r2, f2 = sf.r2, sf.f2
    y2 = 1.0 / r2
    norm2 = f2 / ((32.0 / 5.0) * y2**5)

    def f2_35(yv):
        return (
            -(35.0 / 12.0) * yv
            + (9271.0 / 504.0) * yv**2
            - (583.0 / 24.0) * math.pi * yv**2.5
            + (-134543.0 / 7776.0 + 41.0 / 48.0 * math.pi**2) * yv**3
            + (214745.0 / 1728.0) * math.pi * yv**3.5
        )

    def f2_4pn_y(yv, ln_m_b0):
        return (
            -1467849789229.0 / 1466942400.0
            + 10118.0 / 245.0 * GAMMA_E
            - 267127.0 / 4608.0 * math.pi**2
            - 85418.0 / 2205.0 * np.log(2.0)
            + 47385.0 / 392.0 * np.log(3.0)
            - 26301.0 / 245.0 * np.log(yv)
            + 128.0 * ln_m_b0
        ) * yv**4

    def f2_45pn(yv):
        return math.pi * (2062241.0 / 22176.0 + 41.0 / 12.0 * math.pi**2) * yv**4.5

    def f2_4pn_x(xv):
        return (
            -1452202403629.0 / 1466942400.0
            + 41478.0 / 245.0 * GAMMA_E
            - 267127.0 / 4608.0 * math.pi**2
            + 479062.0 / 2205.0 * np.log(2.0)
            + 47385.0 / 392.0 * np.log(3.0)
            + 20739.0 / 245.0 * np.log(xv)
        ) * xv**4

    mask = (r2 >= 11.5) & (r2 <= 30.5)
    dx_res = norm2[mask] - (f2_35(y2[mask]) + f2_4pn_x(y2[mask]) + f2_45pn(y2[mask]))
    dy_2me = norm2[mask] - (f2_35(y2[mask]) + f2_4pn_y(y2[mask], -math.log(B0_BHPT)) + f2_45pn(y2[mask]))
    dy_1m = norm2[mask] - (f2_35(y2[mask]) + f2_4pn_y(y2[mask], 0.0) + f2_45pn(y2[mask]))
    f2_pn_cmp = {
        "radii": [float(rv) for rv in r2[mask]],
        "rms_vs_4p5PN_x": float(np.sqrt(np.mean(dx_res**2))),
        "rms_vs_4p5PN_y_2M_sqrte": float(np.sqrt(np.mean(dy_2me**2))),
        "rms_vs_4p5PN_y_M": float(np.sqrt(np.mean(dy_1m**2))),
        "max_vs_4p5PN_x": float(np.max(np.abs(dx_res))),
        "max_vs_4p5PN_y_2M_sqrte": float(np.max(np.abs(dy_2me))),
        "max_vs_4p5PN_y_M": float(np.max(np.abs(dy_1m))),
        "per_radius": [
            {
                "r": float(r2[mask][k]),
                "res_4p5PN_x": float(dx_res[k]),
                "res_4p5PN_y_2M_sqrte": float(dy_2me[k]),
                "res_4p5PN_y_M": float(dy_1m[k]),
            }
            for k in range(int(mask.sum()))
        ],
    }

    return {
        "boundary_condition_check": bc_check,
        "trestini_zero_param_cmp": trestini_cmp,
        "wls_b0_fits": wls_fits,
        "free_log_fits": free_log_fits,
        "alb22_fig1_reproduction": alb_fig1,
        "dephasing_GW22_rad": deph,
        "f2_wasabi_vs_4p5PN": f2_pn_cmp,
    }


def analyze_finite_q_summary(sf: SFData) -> dict:
    """Expanded 1PAT1 / 1PAT1ea ODE differences (dOmega/dt = nu F0 + nu^2 F1) across q in [10, 10^6]."""
    models = make_F2H_models(sf)
    out = {}
    for label, r0, rf in [("r=30->6.50", 30.0, 6.50), ("r=30->6.25", 30.0, 6.25), ("r=20->6.05", 20.0, 6.05), ("r=10->6.50", 10.0, 6.50)]:
        rows = {}
        for q in [10, 100, 1000, 10000, 100000, 1000000]:
            nu = q / (1.0 + q) ** 2
            rf_eff = max(rf, 6.05 + 4.5 * nu - 1.5 * nu**2) if q == 10 else rf
            if q == 10 and rf < 6.42:
                continue  # skip unphysical region past 1PAT1 singular point r~6.39M for q=10
            base = integrate_1pat1_ode(sf, nu, r0, rf_eff)
            ea = integrate_1pat1ea_ode(sf, nu, r0, rf_eff)
            f2h_1pn = integrate_1pat1_ode(sf, nu, r0, rf_eff, lambda r: sf.a_fac(1.0 / r) * models["PN_1PN_bary"](1.0 / r))
            f2h_cal = integrate_1pat1_ode(sf, nu, r0, rf_eff, lambda r: sf.a_fac(1.0 / r) * models["EOB_NA12_cal_bary"](1.0 / r))
            f2h_m8 = integrate_1pat1_ode(sf, nu, r0, rf_eff, lambda r: sf.a_fac(1.0 / r) * models["Env_m8_F1H"](1.0 / r))
            e_cons = integrate_1pat1_ode(sf, nu, r0, rf_eff, dE_to_dF1(sf, lambda x: float(sf._dE_cons_sp(x, 1))))
            e_diss = integrate_1pat1_ode(sf, nu, r0, rf_eff, dE_to_dF1(sf, lambda x: dEdiss_dx(x, B0_BHPT)))
            no_f2inf = integrate_1pat1_ode(sf, nu, r0, rf_eff, lambda r: -sf.a_fac(1.0 / r) * sf.F2_inf(r))
            rows[f"q={q}"] = {
                "nu": nu,
                "rf_used": rf_eff,
                "phi_22_1PAT1": base["phi_22"],
                "ref_1PA_F2inf": base["phi_22"] - no_f2inf["phi_22"],
                "dPhi22_ii_1PAT1ea": ea["phi_22"] - base["phi_22"],
                "dPhi22_iii_1PN_bary": f2h_1pn["phi_22"] - base["phi_22"],
                "dPhi22_iii_EOB_cal": f2h_cal["phi_22"] - base["phi_22"],
                "dPhi22_iii_Env_m8": f2h_m8["phi_22"] - base["phi_22"],
                "dPhi22_i_Econs": e_cons["phi_22"] - base["phi_22"],
                "dPhi22_i_Ediss_2M_sqrte": e_diss["phi_22"] - base["phi_22"],
            }
        # Also add exact O(nu^0) asymptotic limit (including exact F2_inf ref!)
        rows["nu->0_asymp"] = {
            "ref_1PA_F2inf": integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * sf.F2_inf(r), r0, rf),
            "dPhi22_iii_1PN_bary": integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["PN_1PN_bary"](1.0 / r), r0, rf),
            "dPhi22_iii_EOB_cal": integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["EOB_NA12_cal_bary"](1.0 / r), r0, rf),
            "dPhi22_iii_Env_m8": integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["Env_m8_F1H"](1.0 / r), r0, rf),
            "dPhi22_i_Econs": integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: float(sf._dE_cons_sp(x, 1))), r0, rf),
            "dPhi22_i_Ediss_2M_sqrte": integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: dEdiss_dx(x, B0_BHPT)), r0, rf),
        }
        out[label] = rows
    return out


def run_convergence_studies(sf: SFData) -> dict:
    """Comprehensive convergence tables (including one finer resolution beyond relied-upon)."""
    nu_test = 1e-4  # q ~ 1e4 EMRI
    r0, rf = 30.0, 6.05
    models = make_F2H_models(sf)
    fn_f2h = lambda r: sf.a_fac(1.0 / r) * models["PN_1PN_bary"](1.0 / r)
    fn_econs = dE_to_dF1(sf, lambda x: float(sf._dE_cons_sp(x, 1)))

    # 1. ODE solver & tolerance convergence (including finer rtol=1e-13 beyond relied-upon 1e-12!)
    ode_conv = {}
    base_ref = integrate_1pat1_ode(sf, nu_test, r0, rf, method="DOP853", rtol=1e-13, atol=1e-15)
    f2h_ref = integrate_1pat1_ode(sf, nu_test, r0, rf, fn_f2h, method="DOP853", rtol=1e-13, atol=1e-15)
    ref_dphi = f2h_ref["phi_22"] - base_ref["phi_22"]
    for meth in ["RK45", "DOP853", "Radau"]:
        for rtol in [1e-6, 1e-8, 1e-10, 1e-12, 1e-13]:
            if meth == "RK45" and rtol < 1e-12:
                continue
            atol = rtol * 1e-2
            b = integrate_1pat1_ode(sf, nu_test, r0, rf, method=meth, rtol=rtol, atol=atol)
            p = integrate_1pat1_ode(sf, nu_test, r0, rf, fn_f2h, method=meth, rtol=rtol, atol=atol)
            dp = p["phi_22"] - b["phi_22"]
            ode_conv[f"{meth}_rtol={rtol:.0e}"] = {
                "phi_22_base": b["phi_22"],
                "dPhi22_1PN_bary": dp,
                "abs_err_vs_DOP853_1e-13": abs(dp - ref_dphi),
                "base_abs_err_vs_DOP853_1e-13": abs(b["phi_22"] - base_ref["phi_22"]),
                "nfev_base": b["nfev"],
            }

    # 2. Grid thinning & spline-order convergence (1SF flux grid, 2SF spline, E_cons spline)
    grid_conv = {}
    for label, kwargs in [
        ("FluxEdot_thin4_cubic", dict(flux_thin=4, spline_kind="cubic", use_wasabi_1sf=False)),
        ("FluxEdot_thin2_cubic", dict(flux_thin=2, spline_kind="cubic", use_wasabi_1sf=False)),
        ("FluxEdot_thin1_cubic", dict(flux_thin=1, spline_kind="cubic", use_wasabi_1sf=False)),
        ("FluxEdot_thin1_quintic", dict(flux_thin=1, spline_kind="quintic", use_wasabi_1sf=False)),
        ("FluxEdot_thin1_pchip", dict(flux_thin=1, spline_kind="pchip", use_wasabi_1sf=False)),
        ("WaSABI_241pts_cubic", dict(flux_thin=1, spline_kind="cubic", use_wasabi_1sf=True)),
        ("WaSABI_241pts_quintic", dict(flux_thin=1, spline_kind="quintic", use_wasabi_1sf=True)),
    ]:
        s = SFData(**kwargs)
        p_f2inf = integrate_1pat1_vs_ea_phase(s, lambda r: s.a_fac(1.0 / r) * s.F2_inf(r), 30.0, 6.25)
        p_f2h = integrate_1pat1_vs_ea_phase(s, lambda r: s.a_fac(1.0 / r) * (32.0 / 5.0) * (1.0 / r) ** 9 * (-4.0 - 22.0 / r), 30.0, 6.05)
        p_f1h_0pa = integrate_1pat1_vs_ea_phase(s, lambda r: s.a_fac(1.0 / r) * s.F1_H(r), 30.0, 6.05)
        p_extra = integrate_1pat1_vs_ea_phase(s, s.F1_extra, 30.0, 6.05)
        p_econs = integrate_1pat1_vs_ea_phase(s, dE_to_dF1(s, lambda x: float(s._dE_cons_sp(x, 1))), 30.0, 6.05)
        grid_conv[label] = {
            "ref_1PA_F2inf_30to6p25": p_f2inf,
            "ref_0PA_nu_F1H_30to6p05": p_f1h_0pa,
            "dPhi22_iii_1PN_bary_30to6p05": p_f2h,
            "dPhi22_ii_F1Extra_30to6p05": p_extra,
            "dPhi22_i_Econs_30to6p05": p_econs,
        }

    # 3. Stopping radius convergence r_f -> r_ISCO = 6M (for O(nu^0) terms!)
    rf_conv = {}
    for rf_v in [6.25, 6.10, 6.05, 6.02, 6.01, 6.005, 6.002, 6.001]:
        rf_conv[f"rf={rf_v}"] = {
            "ref_0PA_nu_F1H": integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * sf.F1_H(r), 30.0, rf_v),
            "dPhi22_iii_PN_1PN_bary": integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["PN_1PN_bary"](1.0 / r), 30.0, rf_v),
            "dPhi22_iii_EOB_cal": integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * models["EOB_NA12_cal_bary"](1.0 / r), 30.0, rf_v),
            "dPhi22_ii_F1Extra": integrate_1pat1_vs_ea_phase(sf, sf.F1_extra, 30.0, rf_v),
            "dPhi22_i_Econs": integrate_1pat1_vs_ea_phase(sf, fn_econs, 30.0, rf_v),
            "dPhi22_i_Ediss_2M_sqrte": integrate_1pat1_vs_ea_phase(sf, dE_to_dF1(sf, lambda x: dEdiss_dx(x, B0_BHPT)), 30.0, rf_v),
        }

    # 4. 2SF F2_inf numerical uncertainty impact (Leather et al. 2026: ~3e-3 relative max difference vs Lorenz!)
    f2_ref = integrate_1pat1_vs_ea_phase(sf, lambda r: sf.a_fac(1.0 / r) * sf.F2_inf(r), 30.0, 6.25)
    f2_shift_3e3 = 0.003 * f2_ref
    f2_shift_3e4 = 0.0003 * f2_ref

    return {
        "ode_solver_convergence_q1e4_r30to6p05": ode_conv,
        "grid_and_spline_convergence": grid_conv,
        "rf_to_ISCO_convergence_r30": rf_conv,
        "F2inf_numerical_uncertainty_30to6p25": {
            "ref_1PA_F2inf": f2_ref,
            "shift_at_3e-4_rel_median_22": f2_shift_3e4,
            "shift_at_3e-3_rel_max_Leather26": f2_shift_3e3,
        },
    }


def main():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    sf = SFData(flux_thin=1, spline_kind="cubic", use_wasabi_1sf=False)

    checksums = {p.name: sha256_file(p) for p in sorted(DATA_DIR.iterdir()) if p.is_file()}
    print("Computing horizon PN & EOB benchmarks...")
    h_pn = analyze_horizon_pn_convergence(sf)
    print("Computing Part (iii) second-order horizon flux dephasing...")
    p3 = analyze_part_iii(sf)
    print("Computing Part (ii) evolving primary mass/spin dephasing...")
    p2 = analyze_part_ii(sf)
    print("Computing Part (i) binding energy vs first law & Schott term...")
    p1 = analyze_part_i(sf)
    print("Computing finite-q unexpanded ODE summary...")
    fq = analyze_finite_q_summary(sf)
    print("Running convergence tables (ODE, grid, spline, r_f -> ISCO)...")
    conv = run_convergence_studies(sf)

    results = {
        "data_sha256": checksums,
        "horizon_pn_and_eob": h_pn,
        "part_iii_horizon_flux": p3,
        "part_ii_evolving_primary": p2,
        "part_i_binding_energy": p1,
        "finite_q_ode_summary": fq,
        "convergence": conv,
    }
    out_path = RES_DIR / "dephasing_results.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n")

    # Concise stdout summary
    print("\n================ SUMMARY (GW22 rad, O(nu^0) unless noted) ================")
    for lbl in ["r=30->6.25", "r=30->6.05", "r=10->6.25"]:
        r3 = p3["asymptotic_O_nu0_GW22_rad"][lbl]
        print(f"\n[{lbl}]")
        print(f"  ref 0PA F1_H (nu * dPhi22):  {r3['ref_0PA_nu_dPhi22_F1H']:+.6f}")
        for k in ["Alb22_Eq31_audit", "PN_0PN", "PN_1PN_local", "PN_1PN_bary", "Mult_1SF_m4", "Mult_1PNratio", "EOB_NA12_raw_bary", "EOB_NA12_cal_bary", "Env_m8_F1H", "Env_cal_plus50x2", "Env_cal_minus50x2"]:
            print(f"  (iii) {k:20s}: {r3[k]:+.6f}")
        r2 = p2["asymptotic_decomposition"][lbl]
        print(f"  (ii)  F1Extra={r2['GW22_F1ExtraTerm']:+.6f}, dm*F1dM={r2['GW22_dm_F1deltaM']:+.6f}, dchi1*F1s1={r2['GW22_dchi1_F1s1']:+.6f}, TOTAL={r2['GW22_total_ii']:+.6f}")
        r1 = p1["dephasing_GW22_rad"][lbl]
        print(f"  (i)   E_SF-E_FL={r1['E_SF_minus_E_FL']:+.6f}, E_cons-E_FL={r1['E_cons_minus_E_FL']:+.6f} (uncorr ±{r1['err_uncorr_1sigma']:.4f}, corr ±{r1['err_corr_L1_envelope']:.4f})")
        print(f"        Ediss(2M/sqrte)={r1['Trestini_4PN_Ediss_b0_2M_sqrte']:+.6f}, Ediss(M)={r1['Trestini_4PN_Ediss_b0_1M']:+.6f}, Ediss(2M)={r1['Trestini_4PN_Ediss_b0_2M']:+.6f}, res={r1['residual_Econs_minus_Ediss_2M_sqrte']:+.6f}")
    print(f"\nSaved full JSON results to {out_path} ({out_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
