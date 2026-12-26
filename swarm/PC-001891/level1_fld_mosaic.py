#!/usr/bin/env python3
"""Volume-weighted independent-domain mosaic of solution.md, Section 2.

Units T* = a = k_B = tau_inf = 1, E_inf = 0.  We specialize Eqs. (36)-(37)
of Tarjus et al. (cond-mat/0509127) to kappa = 1 and m_sh = 0.  Only the
single-size RFOT comparison uses a single relaxation time.  The FLD peak
search and slope measurements use log lag, with no cap on log tau.
"""
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre


MODELS = {"KKT": (2.0 / 3.0, 0.0), "Coulomb": (0.6301, 0.0363)}
# Nodes per panel, not the number of nodes in one global rule.
ORDER = 32
E_INV = math.exp(-1.0)


@lru_cache(None)
def legendre(order):
    return roots_legendre(order)


def size_law(mode, nu, eta):
    """L* = A K^(-a) t^ell."""
    if mode == "KKT":
        return 1.0, 0.5, nu
    if mode == "Coulomb":
        return 2.0**(-1.0 / 3.0), 1.0 / 3.0, (1.0 - eta) * nu / 3.0
    raise ValueError(f"Unknown mode {mode}")


class Mosaic:
    """Quadrature for the distributed sizes at one (T,K).

    h = log(lag) - b*gamma is only a numerical coordinate. Temperature
    derivatives are always at fixed physical lag and fixed K.
    """

    def __init__(self, T, K, mode="KKT", nu=None, eta=None, b=1.0, B0=1.0,
                 c_bg=1.5, n_quad=ORDER, Lmax_fac=6.0):
        if not (0 < T < 1 and K > 0 and b > 0 and B0 > 0 and Lmax_fac > 1):
            raise ValueError("Require 0 < T < 1, K,b,B0 > 0 and xmax > 1")
        nu = MODELS[mode][0] if nu is None else nu
        eta = MODELS[mode][1] if eta is None else eta
        t = 1.0 - T
        self.T, self.t, self.K, self.mode = T, t, K, mode
        self.nu, self.eta, self.b = nu, eta, b
        A, a, ell = size_law(mode, nu, eta)
        self.psi = 2.0 * (nu + ell)
        self.L = L = A * K**(-a) * t**ell
        self.xi = t**(-nu)
        sig = t**(2.0 * nu)
        self.gamma = gam = B0 * sig * L**2 / T
        self.g = g = math.sqrt(gam)
        self.center = b * gam
        # Two regions with appreciable number weight, near x = 0 and x = 1.
        # y = sqrt(gamma)*(x-1). Interior and endpoint widths in y are O(1).
        self.nodes, self.weights = legendre(n_quad)
        mesh = np.array([0., 0.5, 1., 2., 4., 8., 16., 24.])
        self.xmax = Lmax_fac
        self.edges = np.unique(np.clip(
            np.r_[-g + mesh, -0.5 * g, -mesh, mesh, g * (Lmax_fac - 1)],
            -g, g * (Lmax_fac - 1)))
        x, y, w, d = self.rule(self.edges)
        z0, z3 = w.sum(), w @ x**3
        self.z3 = z3
        v = w * x**3 / z3
        # Evaluate the true dispersion about its mean in centered coordinates.
        dl = b * y * (2.0 * g + y)
        self.sd_log_tau = math.sqrt(v @ (dl - v @ dl)**2)
        self.dbar = v @ d

        # Log derivatives with respect to T at fixed K. For Z_n = integral
        # x^n exp(-d) dx, d = gamma D(x), use moments under that same weight.
        self.G = G = -self.psi / t - 1.0 / T
        Gp = -self.psi / t**2 + 1.0 / T**2

        def logZ_derivatives(prob):
            mu = prob @ d
            return -G * mu, G**2 * (prob @ (d - mu)**2) - (G**2 + Gp) * mu

        z0p, z0pp = logZ_derivatives(w / z0)
        z3p, z3pp = logZ_derivatives(v)
        U = math.log(L * z0)
        Up = -ell / t + z0p
        Upp = -ell / t**2 + z0pp
        self.v1 = L**3 * z3 / z0
        Vp = -3.0 * ell / t + z3p - z0p
        Vpp = -3.0 * ell / t**2 + z3pp - z0pp
        # f_fluct = -T U exp(-V), U = ln(L* Z_0), V = ln(v1).
        self.f_fluct = -T * U / self.v1
        self.c_fluct = T / self.v1 * (2 * (Up - U * Vp) +
            T * (Upp - 2 * Up * Vp + U * (Vp**2 - Vpp)))
        p = 2.0 * nu - ell
        self.f_bulk = 1.5 * sig / L - t**(3 * nu)
        self.c_bulk = T / t**2 * (3 * nu * (3 * nu - 1) * t**(3 * nu)
                                     - p * (p - 1) * 1.5 * sig / L)
        self.c_tot = c_bg + self.c_bulk + self.c_fluct
        if self.c_tot <= 0:
            raise ValueError("A positive total heat capacity is required")

    def rule(self, edges):
        """Return x, y, dx exp(-d) and d for a split Gauss-Legendre rule."""
        half = 0.5 * np.diff(edges)
        y = (edges[:-1, None] + half[:, None] * (1.0 + self.nodes)).ravel()
        x = (self.g + y) / self.g
        # D(x) = x^2 - 1.5*x^3 + 0.5*x^5 in factored form.
        d = 0.5 * x**2 * (x + 2) * y**2
        w = (half[:, None] * self.weights).ravel() * np.exp(-d) / self.g
        return x, y, w, d

    def at(self, h):
        """Full quadrature and log-lag derivatives at the centered log lag h."""
        # Resolve the O(1) layer in z = log(lag/tau(x)) even at gamma >> 1.
        # Invert h - z = b*y*(2*g+y) using the cancellation-free root.
        dz = (h - np.array([-48., -24., -12., -6., -3., -1.,
                             0., 1., 2., 3., 4., 8.])) / self.b
        dz = dz[dz > -self.gamma]
        cuts = dz / (self.g + np.sqrt(self.gamma + dz))
        cuts = cuts[(cuts > self.edges[0]) & (cuts < self.edges[-1])]
        edges = np.unique(np.r_[self.edges, cuts])
        x, y, w, d = self.rule(edges)
        v = w * x**3 / self.z3
        z = h - self.b * y * (2.0 * self.g + y)
        # For z >= 8 the survival probability is already zero in double
        # precision. This protects exp(z) without clipping any log lifetime.
        r = np.exp(np.minimum(z, 8.0))
        p = np.exp(-r)
        rp = r * p
        F = v @ p
        # Dg = partial F / partial ln(gamma) at FIXED lag. Include both
        # the change of the individual barriers and of the normalized weights.
        barrier = self.center * x**2
        Dg = v @ (barrier * rp - (d - self.dbar) * p)
        Dg_h = v @ (rp * (barrier * (1.0 - r) + d - self.dbar))
        chiT = self.G * Dg
        factor = (self.T * self.G)**2 / self.c_tot
        therm = factor * Dg**2
        therm_h = 2.0 * factor * Dg * Dg_h
        w6 = self.L**3 * v * x**3
        coop = w6 @ (-p * np.expm1(-r))
        coop_h = w6 @ (rp * (2.0 * p - 1.0))
        return dict(F=F, minus_F_h=v @ rp, chiT=chiT,
                    coop=coop, therm=therm, nvt=coop + therm,
                    coop_h=coop_h, therm_h=therm_h, nvt_h=coop_h + therm_h)

    def observables(self, scan_step=0.5):
        """Solve F = 1/e, then maximize both terms and their pointwise sum."""
        width = max(1.0, 2.0 * self.b * self.g / math.sqrt(3.0))
        grid = np.arange(-10.0, 10.01, scan_step) * width
        # Also sample the small-x population at log lag of order unity.
        grid = np.unique(np.r_[grid, -self.center + np.arange(-8., 17., 1.)])
        samples = [self.at(h) for h in grid]
        if not samples[0]["F"] > E_INV > samples[-1]["F"]:
            raise ArithmeticError("Alpha time outside scan")
        ha = brentq(lambda h: self.at(h)["F"] - E_INV, grid[0], grid[-1])
        alpha = self.at(ha)
        log_tau = self.center + ha
        out = dict(mode=self.mode, nu=self.nu, eta=self.eta, psi=self.psi,
                   K=self.K, T=self.T, t=self.t, Lstar=self.L, xi0=self.xi,
                   valid_Lstar_ge_xi0=bool(self.L >= self.xi),
                   Lstar_over_xi0=self.L / self.xi, gamma=self.gamma,
                   dE_star=self.center * self.T, ln_tau_a=log_tau,
                   tau_a=math.exp(log_tau) if log_tau < 709 else None,
                   sd_log_tau=self.sd_log_tau, beta_kww=math.e * alpha["minus_F_h"],
                   c_bulk=self.c_bulk, c_fluct=self.c_fluct,
                   c_exc=self.c_bulk + self.c_fluct, c_tot=self.c_tot, v1=self.v1)

        for channel in ("coop", "therm", "nvt"):
            i = int(np.argmax([s[channel] for s in samples]))
            if i == 0 or i == len(grid) - 1:
                raise ArithmeticError(f"{channel} peak outside scan")
            derivative = channel + "_h"
            hp = brentq(lambda h: self.at(h)[derivative], grid[i-1], grid[i+1],
                        xtol=1.e-9)
            val = self.at(hp)
            if val[channel] < (1 - 1.e-9) * samples[i][channel]:
                raise ArithmeticError(f"{channel} maximum not resolved")
            out["chi4_" + channel + "_pk"] = val[channel]
            out["ln_t_pk_" + channel] = self.center + hp
            if channel == "nvt":
                out["R_nvt"] = val["therm"] / val["nvt"]
                out["t_pk_nvt"] = math.exp(self.center + hp) if self.center + hp < 709 else None
        return out


def fld_mosaic_observables(T_over_Tstar, K, nu=None, b=1.0, m_sh=0.0, kappa=1.0,
                           B0=1.0, c_bg=1.5, mode="KKT", eta=None, n_quad=ORDER,
                           Lmax_fac=6.0, scan_step=0.5):
    """Peak data for the unshifted case. The quadrature order is per panel."""
    if kappa != 1.0 or m_sh != 0.0:
        raise ValueError("This calculation specializes to kappa = 1, m_sh = 0")
    return Mosaic(T_over_Tstar, K, mode, nu, eta, b, B0, c_bg,
                  n_quad, Lmax_fac).observables(scan_step=scan_step)


def slope_targets(mode):
    """Limiting fixed-K temperature slopes, separate from numerical fits."""
    nu, eta = MODELS[mode]
    _, _, ell = size_law(mode, nu, eta)
    psi = 2.0 * (nu + ell)
    return dict(coop=3.0 * ell / psi - 0.5, therm_times_c=1.0 - 2.0 / psi)


def K_for_gamma(mode, t, gamma):
    """Select a K for the *first* endpoint, using b=B0=1. Hold it fixed."""
    nu, eta = MODELS[mode]
    A, a, ell = size_law(mode, nu, eta)
    return (A**2 * t**(2 * (nu + ell)) / ((1 - t) * gamma))**(0.5 / a)


def measured_slopes(first, last):
    """Secants of quadrature peaks versus measured ln(tau_alpha), at fixed K."""
    if first["K"] != last["K"] or first["mode"] != last["mode"]:
        raise ValueError("A temperature slope requires the same model and K")
    if not all(r["valid_Lstar_ge_xi0"] and r["ln_tau_a"] > 50.
               for r in (first, last)):
        raise ValueError("Endpoints outside the large-barrier check")
    dx = math.log(last["ln_tau_a"] / first["ln_tau_a"])

    def slope(key, times_c=False):
        y1, y2 = first[key], last[key]
        if times_c:
            y1 *= first["c_tot"]
            y2 *= last["c_tot"]
        return math.log(y2 / y1) / dx

    return dict(coop=slope("chi4_coop_pk"), therm=slope("chi4_therm_pk"),
                therm_times_c=slope("chi4_therm_pk", times_c=True),
                c_tot=slope("c_tot"), nvt=slope("chi4_nvt_pk"),
                sd_log_tau=slope("sd_log_tau"))


def slope_window(mode, t0, gamma0, **options):
    K = K_for_gamma(mode, t0, gamma0)
    pair = [fld_mosaic_observables(1 - t, K, mode=mode, **options)
            for t in (t0, 2 * t0)]
    return dict(t0=t0, gamma0=gamma0, K=K, points=pair,
                measured=measured_slopes(*pair))


def single_size_rfot(T):
    """RFOT estimate only. Report the thermal fraction at the summed peak."""
    xi = (T - 1)**-1
    ln_tau = xi**2 / T
    c4_coop = 0.25 * xi**3
    dln_tau_dT = -ln_tau * (1 / T + 2 / (T - 1))
    amp = (T * dln_tau_dT)**2 / 2.5
    c4_th = amp * math.exp(-2)
    # At lag/tau = r the two terms are xi^3 p(1-p) and amp*(r*p)^2.
    root = brentq(lambda r: xi**3 * (2 - math.exp(r)) + 2 * amp * r * (1 - r),
                  math.log(2), 1.0)
    p = math.exp(-root)
    th = amp * (root * p)**2
    return dict(T=T, xi=xi, ln_tau=ln_tau, c4_coop=c4_coop, c4_th=c4_th,
                t_pk_over_tau=root, R=th / (xi**3 * p * (1 - p) + th),
                R_sep=c4_th / (c4_coop + c4_th))


def main():
    out = dict(convergence=[], tables=[], slopes={}, rfot=[],
               settings=dict(kappa=1, m_sh=0, b=1, B0=1, c_bg=1.5,
                             n_quad_per_panel=ORDER, xmax=6.0, scan_step=0.5))
    print("=== KKT convergence, T = 0.65, K = 0.05 (order per panel) ===")
    for n in [8, 16, 32, 64]:
        r = fld_mosaic_observables(0.65, 0.05, n_quad=n)
        out["convergence"].append(dict(n_quad=n, **{key: r[key] for key in
            ("c_bulk", "c_fluct", "tau_a", "chi4_coop_pk", "chi4_therm_pk", "R_nvt")}))
        print(f"n={n:2d} c_bulk={r['c_bulk']:.9f} c_fl={r['c_fluct']:.9f} "
              f"tau={r['tau_a']:.9f} coop={r['chi4_coop_pk']:.9f} "
              f"therm={r['chi4_therm_pk']:.9f} R={r['R_nvt']:.9f}")

    for mode in MODELS:
        print(f"\n=== {mode} finite parameters ===")
        for K in [0.20, 0.05, 0.01]:
            for T in [0.85, 0.80, 0.75, 0.70, 0.65, 0.55]:
                r = fld_mosaic_observables(T, K, mode=mode)
                out["tables"].append(r)
                flag = "OK" if r["valid_Lstar_ge_xi0"] else "L*<xi0"
                print(f"K={K:.2f} T={T:.2f} [{flag:6s}] L*={r['Lstar']:5.2f} "
                      f"c_bulk={r['c_bulk']:+.3f} c_fl={r['c_fluct']:+.3f} "
                      f"c_exc={r['c_exc']:+.3f} coop={r['chi4_coop_pk']:6.2f} "
                      f"therm={r['chi4_therm_pk']:6.2f} total={r['chi4_nvt_pk']:6.2f} "
                      f"beta={r['beta_kww']:.3f} R={r['R_nvt']:.4f}")

        print(f"\n=== {mode}: measured temperature slopes vs ln(tau_alpha) ===")
        block = dict(targets=slope_targets(mode), windows=[], convergence=[])
        out["slopes"][mode] = block
        for t0, gamma0 in [(1.e-2, 1.e2), (1.e-3, 1.e4), (1.e-4, 1.e6),
                           (1.e-5, 1.e8), (1.e-6, 1.e10)]:
            window = slope_window(mode, t0, gamma0)
            block["windows"].append(window)
            m = window["measured"]
            p, q = window["points"]
            print(f"t={t0:.0e}..{2*t0:.0e} K={p['K']:.6e} "
                  f"ln_tau={p['ln_tau_a']:.7g}..{q['ln_tau_a']:.7g} "
                  f"min(L*/xi0)={p['Lstar_over_xi0']:.4g} "
                  f"coop={m['coop']:+.7f} therm*c={m['therm_times_c']:+.7f} "
                  f"therm={m['therm']:+.7f} total={m['nvt']:+.7f} "
                  f"width={m['sd_log_tau']:.7f} R1={p['R_nvt']:.7f}")
        print("Limiting powers:", block["targets"])

        print("Refinement on the last window:")
        for n, xmax, scan in [(12, 6., 0.5), (20, 6., 0.5), (ORDER, 6., 0.5),
                              (48, 8., 0.25)]:
            win = slope_window(mode, t0, gamma0, n_quad=n, Lmax_fac=xmax, scan_step=scan)
            m = win["measured"]
            metrics = [{key: r[key] for key in
                        ("ln_tau_a", "chi4_coop_pk", "chi4_therm_pk", "c_tot", "R_nvt")}
                       for r in win["points"]]
            block["convergence"].append(dict(n_quad=n, xmax=xmax, scan_step=scan,
                                              points=metrics, measured=m))
            print(f"n={n:2d} xmax={xmax:.1f} scan={scan:.2f} "
                  f"coop={m['coop']:+.10f} therm*c={m['therm_times_c']:+.10f} "
                  f"therm={m['therm']:+.10f}")

    print("\n=== KKT, fixed t=0.001: varying K at fixed temperature ===")
    out["KKT_ratio"] = []
    for gamma0 in (1.e2, 1.e4, 1.e6, 1.e8):
        K = K_for_gamma("KKT", 1.e-3, gamma0)
        row = fld_mosaic_observables(0.999, K)
        row["separate_peak_ratio"] = row["chi4_therm_pk"] / row["chi4_coop_pk"]
        out["KKT_ratio"].append(row)
        print(f"K={K:.6e} therm/coop={row['separate_peak_ratio']:.7f} "
              f"c_tot={row['c_tot']:.7f} R={row['R_nvt']:.7f}")

    print("\n=== RFOT single size only (T_K=1, c_tot=2.5) ===")
    for T in [1.80, 1.50, 1.30, 1.20, 1.15]:
        row = single_size_rfot(T)
        out["rfot"].append(row)
        print(f"T={T:.2f} ln_tau={row['ln_tau']:.3f} R={row['R']:.4f} "
              f"R_sep={row['R_sep']:.4f}")

    path = Path(__file__).resolve().parent / "data" / "level1_data.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"\nSaved {path.name}")


if __name__ == "__main__":
    main()
