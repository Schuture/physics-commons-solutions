"""Triangular ramp with competition between old walls and fresh nuclei.

The wall displacement uses the primitive in wall_kinetics.py. The default
solver integrates only over birth fields that can matter, splitting at the
grain area cap and at the clipping of U_M. A separate uniform trapezoid
implementation (n_grid supplied) reproduces the discretization in the
posted calculation. Both implementations evaluate the same model.
"""

from dataclasses import dataclass
from functools import cached_property
import math

import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.optimize import brentq
from scipy.special import dawsn

if __package__:
    from .wall_kinetics import B_LAT_A, E_CHG, KB_EV, UNIT_PS_E, Ps_of_T, wall_law
else:
    from wall_kinetics import B_LAT_A, E_CHG, KB_EV, UNIT_PS_E, Ps_of_T, wall_law

EPS0 = 8.8541878128e-12
COS_111 = 0.583  # projection on the (111) normal
NU0 = 1.0e12
N_SITE_M2 = 1.0 / (5.266e-10 * 5.047e-10)
R0 = NU0 * N_SITE_M2
LN2 = math.log(2.0)


@dataclass(frozen=True)
class Fresh:
    """Nucleation ansatz. Only fresh births use the screening correction."""

    d_nm: float
    T: float = 300.0
    nuc_mode: str = "het_KG_UM"
    Ps0: float = 0.52
    Tc: float = 900.0
    phi_het: float = 0.012
    eps_r: float = 30.0
    ls_m: float = 2.0e-12
    kg_sigma_meVA2: float = 18.8

    def __post_init__(self):
        if self.d_nm <= 0 or not 0 < self.T < self.Tc or self.ls_m < 0:
            raise ValueError("Invalid thickness, temperature or screening length")
        if self.Tc <= 300.0 or self.Ps0 <= 0 or self.eps_r <= 0 or self.kg_sigma_meVA2 <= 0:
            raise ValueError("Need Tc above 300 K and positive material parameters")
        if self.nuc_mode not in ("het_KG_UM", "het_KG", "het_3D", "bulk_3D", "pbca_b2_simple"):
            raise ValueError(self.nuc_mode)

    @cached_property
    def ps(self):
        return Ps_of_T(self.T, self.Ps0, self.Tc)

    @cached_property
    def soft(self):
        return (1.0 - self.T / self.Tc) / (1.0 - 300.0 / self.Tc)

    @cached_property
    def screening(self):
        d = self.d_nm * 1.0e-9
        denom = d + 2.0 * self.ls_m * self.eps_r
        return d / denom, 2.0 * self.ps * self.ls_m / (EPS0 * denom * 1.0e8)

    def effective_E(self, E):
        s, e0 = self.screening
        return s * E + e0

    @cached_property
    def kg(self):
        t = B_LAT_A / 2.0
        a = math.pi * self.ps * UNIT_PS_E * t
        b = (7.0 * math.pi / 11.0) * self.kg_sigma_meVA2 * 1.0e-3 * self.soft * t
        c = (self.ps**2 * t / (4.0 * EPS0 * self.eps_r)) * (1.0e-30 / E_CHG)
        return a, b, c, self.d_nm * 10.0

    def saddles(self, E):
        a, b, c, d = self.kg
        x = a * self.effective_E(E)
        length = 2.0 * c * b / x**2 if x > 0 else math.inf
        return dict(
            l_L_nm=length / 10.0,
            U_L_eV=b * length / 2.0,
            U_M_eV=b * d - (x * d) ** 2 / (4.0 * c),
            E_eff_MVcm=self.effective_E(E),
            l_L_lt_d=(length < d),
        )

    @cached_property
    def um(self):
        # U_M/kT = q - p * E_eff^2
        a, b, c, d = self.kg
        kT = KB_EV * self.T
        return b * d / kT, (a * d) ** 2 / (4.0 * c * kT)

    def um_field_at(self, barrier_kT):
        q, p = self.um
        s, e0 = self.screening
        return max(0.0, (math.sqrt(max(0.0, (q - barrier_kT) / p)) - e0) / s)

    def energy(self, E):
        if E < 0:
            return math.inf
        e = self.effective_E(E)
        if self.nuc_mode == "het_KG_UM":
            q, p = self.um
            return KB_EV * self.T * max(0.0, q - p * e**2)
        if self.nuc_mode == "het_KG":
            u = self.saddles(E)
            return max(0.0, u["U_L_eV"] if u["l_L_lt_d"] else u["U_M_eV"])
        if self.nuc_mode == "pbca_b2_simple":
            t = B_LAT_A / 2.0
            drive = self.ps * UNIT_PS_E * e * t + 0.0011 * self.soft
            return 0.25 * math.pi * 0.01253 * 0.02434 * (self.soft * t) ** 2 / drive
        if e <= 0:
            return math.inf
        phi = self.phi_het if self.nuc_mode == "het_3D" else 1.0
        return (
            phi
            * (4.0 * math.pi / 3.0)
            * (0.01126**2 * 0.02385 * self.soft**3)
            / (self.ps * UNIT_PS_E * e) ** 2
        )

    def rate(self, E):
        return R0 * math.exp(-self.energy(E) / (KB_EV * self.T))

    def integral(self, E):
        """Integral of R/R0 over field, without any area or ramp factors."""
        if E <= 0.0:
            return 0.0
        if self.nuc_mode != "het_KG_UM":
            return quad(lambda z: self.rate(z) / R0, 0.0, E, epsabs=1.0e-32, epsrel=2.0e-11)[0]
        # Dawson derivative identity, integrated up to U_M=0. The tail
        # above that field has constant rate R0.
        q, p = self.um
        s, e0 = self.screening
        u = min(E, self.um_field_at(0.0))
        a = math.sqrt(p)

        def antiderivative(x):
            return math.exp(min(0.0, p * x * x - q)) * dawsn(a * x) / (a * s)

        return float(max(0.0, antiderivative(self.effective_E(u)) - antiderivative(e0)) + (E - u))


def dU_nuc_fresh(E_MVcm, d_nm, T=300.0, nuc_mode="het_KG_UM", **kwargs):
    return Fresh(d_nm, T, nuc_mode, **kwargs).energy(E_MVcm)


def nuc_rate_m2s(E_MVcm, d_nm, T=300.0, **kwargs):
    return Fresh(d_nm, T, **kwargs).rate(E_MVcm)


def root_hazard(fn, E_max, target=LN2):
    """First crossing of a nondecreasing cumulative hazard, or infinity."""
    if fn(E_max) < target:
        return math.inf
    return float(brentq(lambda e: fn(e) - target, 0.0, E_max, xtol=2.0e-13, rtol=2.0e-14))


class Ramp:
    def __init__(
        self,
        d_nm,
        L_nm,
        T=300.0,
        f_Hz=1.0e3,
        E_ref_MVcm=5.0,
        nuc_mode="het_KG_UM",
        dw_kwargs=None,
        nuc_kwargs=None,
        exact_grain_cap=True,
        nuc_expand_mode="exact_twohop",
    ):
        self.peak = E_ref_MVcm
        self.S = 4.0 * f_Hz * E_ref_MVcm
        self.L = L_nm * 1.0e-9
        if self.peak <= 0 or self.S <= 0.0 or self.L <= 0.0:
            raise ValueError("Need a positive ramp and grain size")
        self.wall = wall_law(T, **(dw_kwargs or {}))
        self.expansion = (
            self.wall if nuc_expand_mode == self.wall.mode else wall_law(T, mode=nuc_expand_mode)
        )
        self.fresh = Fresh(d_nm, T, nuc_mode, **(nuc_kwargs or {}))
        self.cap = exact_grain_cap
        self.scale = R0 * self.L**2 / self.S
        self.target_distance = self.S * self.L / math.sqrt(math.pi)

    def X(self, E):
        return self.wall.integral(E) / self.S

    def births(self, E):
        """Mean birth attempts in the whole grain up to field E."""
        return self.scale * self.fresh.integral(E)

    def omega_N(self, E):
        """Extended fresh area, evaluated with the finite-grain cap.

        Below z0 the footprint is saturated. Break at z0 even when the
        remaining growth interval is much shorter than a uniform grid cell.
        For U_M ignore a tail bounded by 1e-18 in absolute hazard.
        """
        if E <= 0.0:
            return 0.0
        if not self.cap:
            return self.births(E)
        F = self.expansion.integral
        end = F(E)
        if end <= 0:
            return 0.0
        start, points = 0.0, []
        if self.fresh.nuc_mode == "het_KG_UM":
            log_tail = math.log(max(1.0, self.scale * E) * 1.0e18)
            start = self.fresh.um_field_at(log_tail)
            if E <= start:
                return 0.0
            points.append(self.fresh.um_field_at(0.0))
        cap = self.target_distance
        roots = self.expansion.crossings()

        def travelled(z):
            # Avoid subtracting nearly equal primitives at saturation. At
            # small widths use three-point Gaussian integration of v itself.
            w = E - z
            if w < 1.0e-5 * E and not any(z < x < E for x in roots):
                v = self.expansion.velocity
                mid = z + 0.5 * w
                dx = math.sqrt(0.6) * w * 0.5
                return w * (5.0 * v(mid - dx) + 8.0 * v(mid) + 5.0 * v(mid + dx)) / 18.0
            return max(0.0, end - F(z))

        if travelled(start) > cap:
            z0 = brentq(lambda z: travelled(z) - cap, start, E, xtol=1.0e-14)
            covered = self.births(z0)
        else:
            z0, covered = start, 0.0

        def partial(z):
            r = travelled(z) / cap
            return self.fresh.rate(z) * self.L**2 / self.S * min(1.0, r * r)

        points.extend(roots)
        partial_area = quad(
            partial,
            z0,
            E,
            points=[x for x in points if z0 < x < E],
            epsabs=2.0e-12 + 1.0e-10 * covered,
            epsrel=2.0e-9,
            limit=100,
        )[0]
        return float(covered + partial_area)

    def boundary(self, E_max=None):
        """C=1 iff Omega_N=ln2/2 and rho=ln2/(4 X), at the same field."""
        E_max = self.peak if E_max is None else E_max
        e = root_hazard(self.omega_N, E_max, LN2 / 2.0)
        if not math.isfinite(e):
            raise ValueError("Equal-contribution crossing outside ramp")
        rho = LN2 / (4.0 * self.X(e))
        return e, rho

    def solve(self, rho, E_max=None, n_grid=None):
        E_max = self.peak if E_max is None else E_max
        if E_max <= 0.0:
            raise ValueError("Need a positive field limit")
        if rho < 0.0:
            raise ValueError("Negative mobile wall density")

        def G(E):
            return 2.0 * rho * self.X(E)

        def total(E):
            return G(E) + self.omega_N(E)

        if n_grid is None:
            eg = root_hazard(G, E_max)
            en = root_hazard(self.omega_N, E_max)
            # Reuse a pure root for a numerically absent second channel.
            if not math.isfinite(min(eg, en)):
                ec = root_hazard(total, E_max)
            elif eg <= en and self.omega_N(eg) < 1.0e-14:
                ec = eg
            elif en <= eg and G(en) < 1.0e-14:
                ec = en
            else:
                # Roundoff can leave a pure root just below target.
                hi = min(E_max, min(eg, en) + 1.0e-10)
                ec = root_hazard(total, hi)
            g, n = (
                (G(ec), self.omega_N(ec)) if math.isfinite(ec) else (G(E_max), self.omega_N(E_max))
            )
        else:
            ec, eg, en, g, n = self._uniform(rho, E_max, n_grid)
        if not math.isfinite(ec):
            return dict(
                Ec_001=ec,
                Ec_111=ec,
                Ec_G_001=eg,
                Ec_N_001=en,
                regime="unswitched",
                E_max_MVcm=E_max,
                OmG_at_Emax=g,
                OmN_at_Emax=n,
            )
        ratio = g / n if n > 0.0 else math.inf
        # Heuristic NLS label based on a 5%-of-ramp lateral growth time.
        v = self.expansion.velocity(ec)
        grain = math.pi * (v * 0.05 * ec / self.S / self.L) ** 2
        active = self.wall.active(ec)
        if ratio > 3.0:
            regime = {
                "half": "KAI_DW_1hop",
                "full": "KAI_DW_2hop",
                "prx_mu2": "KAI_DW_PRX_mu2",
                "pbca_cross": "KAI_DW_Pbca",
            }[active]
        elif ratio < 1.0 / 3.0:
            regime = "NLS_nuc" if grain >= 1.0 else "KAI_nuc"
        else:
            regime = "mixed"
        return dict(
            Ec_001=ec,
            Ec_111=ec / COS_111,
            Ec_G_001=eg,
            Ec_N_001=en,
            OmG_at_Ec=g,
            OmN_at_Ec=n,
            f_G=g / (g + n),
            C_ratio=ratio,
            G_avrami=grain,
            wall_branch_at_Ec=active,
            regime=regime,
        )

    def _uniform(self, rho, E_max, n):
        """Original uniform rule with binary search for the first crossing.
        No use of the analytic velocity integral or birth quadrature here.
        """
        if n < 2:
            raise ValueError("Need at least two nodes")
        es = np.linspace(0.0, E_max, n)
        dt = es[1] / self.S

        def distance(law):
            vs = [law.velocity(float(e)) for e in es]
            return cumulative_trapezoid(vs, dx=dt, initial=0.0)

        x = distance(self.wall)
        xn = x if self.expansion == self.wall else distance(self.expansion)
        rates = np.array([self.fresh.rate(float(e)) for e in es])
        g = 2.0 * rho * x

        def om(i):
            if self.cap:
                area = np.minimum(self.L**2, math.pi * (xn[i] - xn[: i + 1]) ** 2)
            else:
                area = self.L**2
            z = rates[: i + 1] * area
            return float((0.5 * (z[0] + z[-1]) + np.sum(z[1:-1])) * dt) if i else 0.0

        def crossing(fn):
            if fn(n - 1) < LN2:
                return math.inf, n - 1, 0.0
            i, j = 0, n - 1
            while j - i > 1:
                k = (i + j) // 2
                if fn(k) >= LN2:
                    j = k
                else:
                    i = k
            w = float((LN2 - fn(i)) / (fn(j) - fn(i)))
            return float(es[i] + w * es[1]), i, w

        eg = crossing(lambda i: g[i])[0]
        en = crossing(om)[0]
        ec, i, w = crossing(lambda i: g[i] + om(i))
        j = min(i + 1, n - 1)
        return ec, eg, en, float((1 - w) * g[i] + w * g[j]), float((1 - w) * om(i) + w * om(j))


def solve_ramp_switching(
    d_nm,
    L_nm,
    rho_mob_m1,
    T=300.0,
    f_Hz=1.0e3,
    E_ref_MVcm=5.0,
    nuc_mode="het_KG_UM",
    n_grid=None,
    E_max_MVcm=None,
    dw_kwargs=None,
    nuc_kwargs=None,
    exact_grain_cap=True,
    nuc_expand_mode="exact_twohop",
):
    """Split integral through the ramp peak by default.

    Supply n_grid to use a uniform grid and E_max_MVcm for a different
    numerical cutoff, e.g. the historical convergence controls.
    """
    model = Ramp(
        d_nm,
        L_nm,
        T,
        f_Hz,
        E_ref_MVcm,
        nuc_mode,
        dw_kwargs,
        nuc_kwargs,
        exact_grain_cap,
        nuc_expand_mode,
    )
    return model.solve(rho_mob_m1, E_max_MVcm, n_grid)
