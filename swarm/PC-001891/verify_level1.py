#!/usr/bin/env python3
"""Independent numerical checks for Section 2. Reads only level1_data.json.

Here b=B0=1. Work in log lifetime lambda=gamma*x^2. Its unnormalized
volume density is lambda*exp[-gamma*D(sqrt(lambda/gamma))]. At fixed
lambda, differentiating its log w.r.t. ln gamma gives (up to a constant)
H=3*gamma*x^3*(x^2-1)/4. Thus dF/d ln gamma = Cov_v(P,H). The rate in
these coordinates has no temperature derivative. This tests the full
rate-plus-weight derivative used in level1_fld_mosaic.py.

For the slow, broad part of an integral use q=(lambda-gamma)/(2*g),
g=sqrt(gamma). Then x^3 dx = x^2 dq/g. Integrate the sharp difference
P - step(lambda-log_lag) separately in z=lambda-log_lag. The response
and heat capacity use adaptive Gauss-Kronrod rules (scipy.integrate.quad)
and finite differences of free energies, respectively.
"""
import json
import math
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar


def integral(fun, low, high, points=()):
    if high <= low:
        return 0.0
    cuts = [x for x in points if low < x < high]
    return quad(fun, low, high, epsabs=2e-13, epsrel=5e-13, points=cuts,
                limit=150)[0]


class Reference:
    def __init__(self, mode, eps, K):
        self.eps, self.T = eps, 1 - eps
        if mode == "KKT":
            nu = 2 / 3
            self.L = eps**nu / math.sqrt(K)
            psi = 4 * nu
        else:
            nu, eta = 0.6301, 0.0363
            s = K * eps**((1 + eta) * nu)
            self.L = (eps**(2 * nu) / (2 * s))**(1/3)
            psi = (8 - 2 * eta) * nu / 3
        self.gamma = eps**(2 * nu) * self.L**2 / self.T
        self.g = math.sqrt(self.gamma)
        self.G = -(psi / eps + 1 / self.T)
        # From here use g times the integrals, so the normalizer stays O(1).
        self.norm = self.tail(-math.inf)
        self.bulk = 1.5 * eps**(2 * nu) / self.L - eps**(3 * nu)
        z0 = self.tail(-math.inf, n=0) / self.g
        self.fluct = -self.T * math.log(self.L * z0) * z0 * self.g / (
            self.L**3 * self.norm)

    def tail(self, lower, n=3, score=False):
        """Integral from q=lower up of g*x^n exp(-gamma*D) dx, optionally times H/g.

        The small-size part x < 1/2 uses w=sqrt(lambda), resolving x=0
        even when the other minimum is 100000 widths away. At w or |q|>20
        in the respective pieces, gamma*D exceeds 100.
        """
        g = self.g

        def small(w):
            x = w / g
            density = x**n * math.exp(-w*w * (1 - 1.5*x + 0.5*x**3))
            return density * (0.75 * g * x**3 * (x*x - 1) if score else 1.)

        def large(q):
            x = math.sqrt(1 + 2*q/g)
            d = 2 * q*q * x*x * (x + 2) / (x + 1)**2
            return x**(n - 1) * math.exp(-d) * (1.5 * q * x**3 if score else 1.)

        low = math.sqrt(max(0., self.gamma + 2 * g * lower))
        return (integral(small, low, min(g/2, 20), (1, 3, 7)) +
                integral(large, max(lower, -3*g/8, -20.), 20., (-5, -2, 0, 2, 5)))

    def curves(self, h):
        """Return F, coop and c_tot * thermal at log lag = gamma + h."""
        g = self.g
        q0 = h / (2 * g)

        def layer(z, channel):
            q = (h + z) / (2 * g)
            x2 = max(0., 1 + 2*q/g)
            x = math.sqrt(x2)
            d = 2 * q*q * x2 * (x + 2) / (x + 1)**2
            weight = x2 * math.exp(-d)
            r = math.exp(-z)
            if channel == "coop":
                return weight * x**3 * math.exp(-r) * (-math.expm1(-r))
            delta = math.exp(-r) if z < 0 else math.expm1(-r)
            return weight * delta * (1.5 * q * x**3 if channel == "score" else 1.)

        def correction(channel):
            return integral(lambda z: layer(z, channel), max(-7., -self.gamma - h),
                            52., (-4., -1., 0., 1., 4., 10., 20.)) / (2 * g)

        F = (self.tail(q0) + correction("F")) / self.norm
        ph = (self.tail(q0, score=True) + correction("score")) / self.norm
        Hbar = self.tail(-math.inf, score=True) / self.norm
        chiT = self.G * g * (ph - F * Hbar)
        return F, self.L**3 * correction("coop") / self.norm, (self.T * chiT)**2


def heat(mode, eps, K, step):
    """5-point centered second differences at constant K, in epsilon."""
    d = eps * step
    states = [Reference(mode, eps + i*d, K) for i in range(-2, 3)]

    def capacity(attr):
        f = [getattr(s, attr) for s in states]
        return (1 - eps) * math.fsum([f[0], -16*f[1], 30*f[2], -16*f[3], f[4]]) / (12*d*d)

    return capacity("bulk"), capacity("fluct")


def fixed_lag_response(row, step):
    """Differentiate F itself at the stored thermal peak, without a score.

    The log-lag center changes with temperature. Hold the *physical* lag
    fixed and offset by each new gamma. The step resolves this displacement
    on the scale W and is applied in epsilon to retain precision near T*.
    """
    eps = 1. - row["T"]
    delta = step * eps / math.sqrt(row["gamma"])

    def F(i):
        state = Reference(row["mode"], eps - i * delta, row["K"])
        return state.curves(row["ln_t_pk_therm"] - state.gamma)[0]

    return math.fsum([F(-2), -8*F(-1), 8*F(1), -F(2)]) / (12*delta)


def fixed_K_fit(mode, K=1.e-22):
    """Independent five-temperature fit with the same K for both size laws.

    These temperatures are prescribed directly. Neither the fit nor its
    peaks use the target powers, the saved windows or the original solver.
    """
    x, y_coop, y_adj = [], [], []
    for eps in (1.e-5, 1.5e-5, 2.e-5, 3.e-5, 4.e-5):
        state = Reference(mode, eps, K)

        def trace(u):
            return state.curves(u * state.g)

        u_alpha = brentq(lambda u: trace(u)[0] - math.exp(-1), -5., 5.)
        x.append(math.log(state.gamma + state.g * u_alpha))
        for channel, values in ((1, y_coop), (2, y_adj)):
            peak = minimize_scalar(lambda u: -trace(u)[channel], bounds=(-4., 4.),
                                   method="bounded", options={"xatol": 2.e-8})
            if not peak.success:
                raise ArithmeticError(peak.message)
            values.append(math.log(-peak.fun))

    def slope(y):
        xm = math.fsum(x) / len(x)
        ym = math.fsum(y) / len(y)
        return (math.fsum((u - xm) * (v - ym) for u, v in zip(x, y)) /
                math.fsum((u - xm)**2 for u in x))

    return slope(y_coop), slope(y_adj)


def profile_errors(points):
    """Finite-window departures from the limiting shapes at seven scaled lags."""
    worst = [0., 0., 0., 0.]
    for row in points:
        ref = Reference(row["mode"], 1. - row["T"], row["K"])
        W = 2. * ref.g / math.sqrt(3.)
        R = row["R_nvt"]
        for u in (-2., -1., -0.5, 0., 0.5, 1., 2.):
            F, C, adj = ref.curves(u * W)
            H = adj / row["c_tot"]
            normal = math.exp(-0.5 * u**2)
            errors = [F - 0.5 * math.erfc(u / math.sqrt(2.)),
                      C / row["chi4_coop_pk"] - normal,
                      H / row["chi4_therm_pk"] - normal**2,
                      (C + H) / row["chi4_nvt_pk"] - (1. - R) * normal - R * normal**2]
            worst = [max(a, abs(b)) for a, b in zip(worst, errors)]
    return worst


def validate():
    data = json.loads((Path(__file__).resolve().parent / "data" /
                       "level1_data.json").read_text())
    errors = {}

    # Diagnose the original small-barrier points. They are excluded from
    # every slope calculation, including the additional fit below.
    print("Excluded points at K=1e-4:")
    for mode, nu in (("KKT", 2./3.), ("Coulomb", 0.6301)):
        for eps in (0.02, 0.01):
            ref = Reference(mode, eps, 1.e-4)
            X = brentq(lambda u: ref.curves(u - ref.gamma)[0] - math.exp(-1), 0., 5.)
            print(f"  {mode} epsilon={eps:.2f}: gamma={ref.gamma:.6f}, "
                  f"X={X:.6f}, L*/xi0={ref.L * eps**nu:.6f}")

    def record(name, error):
        if not math.isfinite(error):
            raise AssertionError(name)
        errors[name] = max(errors.get(name, 0.), abs(error))

    controls = data["tables"] + data["KKT_ratio"]
    endpoints = []
    for mode, block in data["slopes"].items():
        for window in block["windows"]:
            a, b = window["points"]
            if not (a["K"] == b["K"] == window["K"] and
                    min(a["ln_tau_a"], b["ln_tau_a"]) > 100 and
                    min(a["Lstar_over_xi0"], b["Lstar_over_xi0"]) > 9):
                raise AssertionError("Bad slope window")
            endpoints.extend((a, b))
            dx = math.log(b["ln_tau_a"]) - math.log(a["ln_tau_a"])
            for field, metric in [("chi4_coop_pk", "coop"), ("chi4_therm_pk", "therm"),
                                  ("chi4_nvt_pk", "nvt"), ("c_tot", "c_tot"),
                                  ("sd_log_tau", "sd_log_tau")]:
                value = (math.log(b[field]) - math.log(a[field])) / dx
                record("secants", value - window["measured"][metric])
            measured = window["measured"]
            record("secants", measured["therm"] + measured["c_tot"] - measured["therm_times_c"])
        final = block["windows"][-1]
        m = final["measured"]
        for key in ("coop", "therm_times_c"):
            record("slope vs limit", m[key] - block["targets"][key])
        record("width slope vs 1/2", m["sd_log_tau"] - 0.5)
        for key in m:
            record("slope refinement", m[key] - block["convergence"][-1]["measured"][key])
        for r in final["points"]:
            # Amplitude checks distinguish a measured peak from, e.g., the
            # value at the alpha time, which would have the same power law.
            W = 2 * math.sqrt(r["gamma"] / 3)
            coop = r["Lstar"]**3 * math.log(2) / (math.sqrt(2 * math.pi) * W)
            adj = (3 / (8 * math.pi) * r["gamma"] *
                   (1 + r["psi"] * r["T"] / r["t"])**2)
            record("large-barrier amplitude", r["chi4_coop_pk"] / coop - 1)
            record("large-barrier amplitude", r["chi4_therm_pk"] * r["c_tot"] / adj - 1)
        print(f"{mode}: final slopes C={m['coop']:.8f}, c_tot*H={m['therm_times_c']:.8f}, "
              f"H={m['therm']:.8f}, sum={m['nvt']:.8f}")

    n_opt = 0
    points = endpoints + controls
    for i, row in enumerate(points):
        args = row["mode"], 1 - row["T"], row["K"]
        check = Reference(*args)
        cb, cf = heat(*args, step=0.001)
        cb2, cf2 = heat(*args, step=0.0005)
        record("heat difference (absolute)", cb - row["c_bulk"])
        record("heat difference (absolute)", cf - row["c_fluct"])
        record("heat step halving (absolute)", cb - cb2)
        record("heat step halving (absolute)", cf - cf2)
        F, _, _ = check.curves(row["ln_tau_a"] - check.gamma)
        record("alpha root residual", F - math.exp(-1))
        c = 1.5 + cb + cf
        if i < len(endpoints):
            for step in (0.01, 0.005):
                dF = fixed_lag_response(row, step)
                if dF >= 0.0:
                    raise AssertionError("F should decrease with T here")
                relative = (row["T"] * dF)**2 / (c * row["chi4_therm_pk"]) - 1.
                record("fixed-lag thermal peak (FD)", relative)

        def values(h):
            _, coop, adj_therm = check.curves(h)
            return {"coop": coop, "therm": adj_therm / c, "nvt": coop + adj_therm / c}

        for kind in ("coop", "therm", "nvt"):
            h = row["ln_t_pk_" + kind] - check.gamma
            val = values(h)
            pk = row["chi4_" + kind + "_pk"]
            record("peak values (relative)", val[kind] / pk - 1)
            if kind == "nvt":
                record("fraction (absolute)", val["therm"] / val["nvt"] - row["R_nvt"])
            # Check the maxima with derivative-free optimization on every
            # endpoint of the scaling study. Exclude fixed-T ratio controls.
            if i < len(endpoints):
                result = minimize_scalar(lambda u: -values(u * check.g)[kind] / pk,
                                         bounds=(-4, 4), method="bounded",
                                         options={"xatol": 2.e-8})
                if not result.success:
                    raise ArithmeticError(result.message)
                record("reoptimized peaks (relative)", -result.fun - 1)
                n_opt += 1
    print(f"Checked {len(points)} rows and reoptimized {n_opt} maxima. Maximum errors:")
    for key, value in errors.items():
        print(f"  {key:31s} {value:.3e}")
    limits = {"slope vs limit": 1.e-6, "width slope vs 1/2": 1.e-6,
              "alpha root residual": 1.e-8, "slope refinement": 1.e-8,
              "secants": 1.e-12, "reoptimized peaks (relative)": 2.e-9,
              "large-barrier amplitude": 1.e-8, "heat difference (absolute)": 1.e-7,
              "fixed-lag thermal peak (FD)": 2.e-6,
              "peak values (relative)": 1.e-7}
    for key, value in errors.items():
        if value > limits.get(key, 1.e-6):
            raise AssertionError(f"{key}: {value:g}")
    final_points = [r for block in data["slopes"].values()
                    for r in block["windows"][-1]["points"]]
    shape = profile_errors(final_points)
    print("Maximum absolute departures from limiting time profiles (F, C, H, sum):",
          *(f"{a:.3e}" for a in shape))
    if max(shape) > 1.e-4:
        raise AssertionError("Large-barrier profiles")
    print("Additional five-temperature fits at fixed K=1e-22:")
    for mode, block in data["slopes"].items():
        coop, adj = fixed_K_fit(mode)
        print(f"  {mode}: C={coop:.8f}, c_tot*H={adj:.8f}")
        if max(abs(coop - block["targets"]["coop"]),
               abs(adj - block["targets"]["therm_times_c"])) > 1.e-4:
            raise AssertionError(f"{mode} five-temperature fit")
    print("Independent Level 1 checks passed.")


if __name__ == "__main__":
    validate()
