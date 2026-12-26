"""Independent numerical checks for the revised hafnia calculation.

This file uses the input dots and the output tables. It does not import the
production wall model, rate solver or any of their primitives. The red fit
is profiled by linear least squares at fixed h. SI expressions and positive
Gauss-Legendre sums test motion, grain footprints and the half-reversal
condition, including every point of the phase diagram and all seeded draws.

Run with Python 3, NumPy and SciPy. The script stops on disagreement and
writes verification.json only after the checks pass.
"""

import csv
from functools import lru_cache
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

BASE = Path(__file__).resolve().parent
CHARGE = 1.602176634e-19
K = 8.617333262e-5
T = 300.0
P = 0.52 * math.sqrt(2.0 / 3.0)
B = 5.047e-10
L2 = math.log(2.0)
PI = math.pi
EPS0 = 8.8541878128e-12


def read_json(name):
    def reject(value):
        raise ValueError("Non-standard JSON number " + value)

    return json.loads((BASE / name).read_text(), parse_constant=reject)


def read_csv(name):
    with (BASE / name).open() as f:
        return list(csv.DictReader(f))


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def close(a, b, label, tol=1.0e-8):
    if not math.isclose(a, b, rel_tol=tol, abs_tol=tol):
        raise AssertionError(f"{label} differs: {a} vs {b}")


def fit(data):
    xb, yb = np.array(data["dw_lgd_e_blue_dots"]).T
    xr, yr = np.array(data["dw_lgd_e_red_dots"]).T

    def profile(h):
        xx = 1.0 / (1.0 / xr - h)
        design = np.column_stack([xx, np.ones_like(xx)])
        coef = np.linalg.lstsq(design, yr, rcond=None)[0]
        return float(np.sum((design @ coef - yr) ** 2)), *coef

    h = minimize_scalar(
        lambda h: profile(h)[0], bounds=(0.0, 0.17), method="bounded", options={"xatol": 1.0e-15}
    ).x
    rss, a, c = profile(h)
    return dict(
        A_blue=float(sum(xb * yb) / sum(xb * xb)),
        A_red=float(a),
        C_red=float(c),
        h_red=float(h),
        red_rmse=math.sqrt(rss / len(xr)),
    )


@lru_cache(maxsize=8)
def quad01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1.0) * 0.5, w * 0.5


def integrate(function, lo, hi, n=64):
    if hi <= lo:
        return 0.0
    x, w = quad01(n)
    return float(np.sum(w * function(lo + (hi - lo) * x)) * (hi - lo))


class Reference:
    """Independent quadrature, only for the nominal U_M birth model."""

    def __init__(
        self,
        fit,
        off=0.14,
        d=60.0,
        L=50.0,
        freq=1.0e3,
        m=3.0,
        ps0=0.52,
        gamma=None,
        temp=300.0,
        sigma=18.8,
        ls=2.0,
        mu2=False,
        half_factor=0.5,
        full_factor=1.0,
        n=64,
    ):
        self.T = temp
        self.m = m
        self.ps = ps0 * math.sqrt(1.0 - temp / 900.0)
        soft = (900.0 - temp) / 600.0
        # J/m^2 gained per MV/cm
        drive = self.ps * B * 1.0e8
        nominal_drive = P * B * 1.0e8
        self.h = (off * 1.0e-3 * CHARGE / 1.0e-20) * soft / drive
        if gamma is None:
            a0 = fit["A_blue"] * soft * nominal_drive / drive
        else:
            a0 = PI * (gamma * 1.0e-3 * CHARGE / 1.0e-10) ** 2 * soft / drive / CHARGE
        self.A = a0 * fit["A_red"] / fit["A_blue"]
        self.C = fit["C_red"] * soft
        self.B = 2.0 * a0
        self.mu2 = mu2
        self.n = n
        self.S = 20.0 * freq
        self.L = L * 1.0e-9
        self.d = d * 1.0e-9
        self.ls = ls * 1.0e-12
        self.sigma = sigma * 1.0e-3 * CHARGE / 1.0e-20 * soft
        self.half_factor = half_factor
        self.full_factor = full_factor
        self.breaks = self.roots(half_factor, full_factor)
        self.rate0 = 1.0e12 / (5.266e-10 * B)
        self.kT = K * temp * CHARGE
        self.pole_a = PI * self.ps * (B / 2.0)
        self.pole_b = (7.0 * PI / 11.0) * self.sigma * (B / 2.0)
        self.pole_c = self.ps**2 * (B / 2.0) / (4.0 * EPS0 * 30.0)

    def coeff(self, half, full):
        return [
            half * self.C,
            half * (self.A - self.C * self.h) - full * self.B,
            full * self.B * self.h,
        ]

    def roots(self, half, full):
        return sorted(
            float(r.real)
            for r in np.roots(self.coeff(half, full))
            if r.imag == 0 and r.real > self.h
        )

    def v(self, E):
        if self.mu2:
            return 1000.0 * np.exp(-57.4 / (self.T * E**2))
        # Calculate each speed separately, then take their maximum.
        diff = E - self.h
        half = np.zeros_like(E, dtype=float)
        take = diff > 0
        half[take] = np.exp(
            -self.half_factor * (self.C + self.A / diff[take]) / (self.m * K * self.T)
        )
        full = np.exp(-self.full_factor * self.B / (self.m * K * self.T * E))
        return 1000.0 * np.maximum(half, full)

    def travel(self, starts, E):
        """Vector of displacements from birth fields 'starts' through E."""
        z = np.atleast_1d(starts)
        cuts = [0.0] + [r for r in self.breaks if r < E] + [E]
        x, w = quad01(self.n)
        values = np.zeros(len(z))
        for lo, hi in zip(cuts, cuts[1:]):
            left = np.maximum(z, lo)
            span = hi - left
            mask = span > 0.0
            nodes = left[mask, None] + span[mask, None] * x
            values[mask] += np.sum(self.v(nodes) * w, axis=-1) * span[mask] / self.S
        return values

    def G(self, rho, E):
        return 2.0 * rho * float(self.travel(0.0, E)[0])

    def R(self, z):
        # Compute the radius that minimizes U(u,d), then evaluate all terms.
        ee = (1.0e8 * z * self.d + 2.0 * self.ps * self.ls / EPS0) / (self.d + 60.0 * self.ls)
        u = self.pole_a * ee * self.d / (2.0 * self.pole_c)
        U = self.pole_b * self.d - self.pole_a * u * ee * self.d + self.pole_c * u**2
        return self.rate0 * np.exp(-np.maximum(0.0, U) / self.kT)

    def field(self, barrier):
        # Birth field at which the unclipped endpoint energy equals barrier*kT.
        u2 = (self.pole_b * self.d - barrier * self.kT) / self.pole_c
        ee = 2.0 * self.pole_c * math.sqrt(max(0.0, u2)) / (self.pole_a * self.d)
        return max(
            0.0,
            (ee * (self.d + 60.0 * self.ls) - 2.0 * self.ps * self.ls / EPS0) / (1.0e8 * self.d),
        )

    def N(self, E):
        # Exclude a tail bounded by R0 L^2 E/S exp(-85), then directly
        # integrate birth footprints. No production rate integral is used.
        start = self.field(85.0)
        if start >= E:
            return 0.0
        cuts = [start, E]
        clip = self.field(0.0)
        if start < clip < E:
            cuts.append(clip)

        def gap(z):
            return float(self.travel(z, E)[0]) * math.sqrt(PI) - self.L

        if gap(start) > 0:
            cuts.append(brentq(gap, start, E, xtol=1.0e-14))
        cuts.extend(r for r in self.breaks if start < r < E)
        cuts.sort()

        def density(z):
            return self.R(z) * np.minimum(self.L**2, PI * self.travel(z, E) ** 2) / self.S

        return sum(integrate(density, lo, hi, self.n) for lo, hi in zip(cuts, cuts[1:]))


def check_roots(fit_, atoms):
    cert = []
    for row in atoms["xc_functional_table"]:
        ref = Reference(fit_, off=abs(row["signed_d_sigma_meVA2"]))
        close(ref.h, row["Eth_300K_MVcm"], "threshold")
        for key, lam in [("bare_barrier_roots_MVcm", 1.0), ("equal_rate_roots_MVcm", 0.5)]:
            aa, bb, cc = ref.coeff(lam, 1.0)
            roots = ref.roots(lam, 1.0)
            require(
                np.allclose(roots, row[key], rtol=2.0e-8, atol=1.0e-10), "quadratic intersections"
            )
            for x in roots:
                close(lam * (ref.C + ref.A / (x - ref.h)), ref.B / x, "weighted equality")
            cert.append(
                dict(
                    case=row["case"],
                    lambda_half=lam,
                    h=ref.h,
                    quadratic=[aa, bb, cc],
                    discriminant=bb**2 - 4 * aa * cc,
                    real_roots_above_h=roots,
                )
            )
    return cert


def check_md(fit_, data, velocity):
    csv_rows = read_csv("velocity_comparison.csv")
    by_coord = {(float(r["T_K"]), float(r["inv_E2"])): r for r in csv_rows}
    errors, counts = [], {}
    red_fields = [1.0 / x for x, _ in data["dw_lgd_e_red_dots"]]
    overlap = []
    for t, points in data["dw_mech_c_v_md"].items():
        ref = Reference(fit_, temp=float(t))
        v = ref.v
        errs = []
        for x, y in points:
            E = 1.0 / math.sqrt(x)
            rec = by_coord[(float(t), x)]
            close(float(rec["E_MVcm"]), E, "MD field")
            close(float(rec["v_MD_m_s"]), y, "MD dot")
            model = float(v(np.array([E]))[0])
            close(float(rec["corrected"]), model, "MD prediction")
            errs.append(math.log(model / y))
            close(float(rec["ln_corrected_over_MD"]), errs[-1], "log residual")
            close(float(rec["modeled_U_half_eV"]), ref.C + ref.A / (E - ref.h), "half energy")
            implied = 6.0 * K * ref.T * math.log(1000.0 / y)
            close(float(rec["implied_U_half_from_MD_eV"]), implied, "inverted MD speed")
            inside = min(red_fields) <= E <= max(red_fields)
            require(rec["within_red_field_range"] == str(inside), "field coverage")
            if inside:
                overlap.append(errs[-1])
        errors.extend(errs)
        counts[t] = dict(n=len(errs), mean_ln_ratio=float(np.mean(errs)))
        close(
            float(np.mean(errs)),
            velocity["by_temperature_corrected"][t]["log_bias"],
            "per-T residual",
        )
    require(
        len(errors) == len(csv_rows) == 51 and max(errors) < 0.0, "all 51 direct comparisons low"
    )
    partial = velocity["field_coverage"]["MD_inside_red_field_range"]
    require(len(overlap) == partial["n"] and max(overlap) < 0.0, "overlap points")
    close(math.sqrt(np.mean(np.square(overlap))), partial["rmse_lnv"], "coverage residual")
    rmse = math.sqrt(np.mean(np.square(errors)))
    close(rmse, velocity["aggregate"]["corrected"]["rmse_lnv"], "MD error")
    return dict(
        n=len(errors),
        rmse_lnv=rmse,
        max_ln_ratio=max(errors),
        mean_log_by_temperature=counts,
        n_inside_red_range=len(overlap),
    )


def check_tables(fit_, c):
    residuals = []

    def test(label, ref, rho, e, expected_f=None, expansion=None):
        g, n = ref.G(rho, e), (expansion or ref).N(e)
        err = abs(g + n - L2)
        require(err < 5.0e-7, f"{label}: half reversal error {err}")
        if expected_f is not None:
            close(g / L2, expected_f, label + " contribution", tol=5.0e-7)
        residuals.append(dict(case=label, Ec=e, OmG=g, OmN=n, residual=err))

    for row in c["phase_boundary_d_vs_rho"]:
        d = row["d_nm"]
        for name, ds in [
            ("PRX6e_0p14", 0.14),
            ("PRX5b_0p26", 0.26),
            ("SCAN_0p80", 0.8),
            ("PBE_2p20", 2.2),
            ("PBEsol_3p50", 3.5),
        ]:
            ref = Reference(fit_, off=ds, d=d)
            test(f"boundary d={d} ds={ds}", ref, row[name], row["equal_fields_001"][name], 0.5)
        test(f"fresh d={d}", Reference(fit_, d=d), 0.0, row["Ec_N_001_MVcm"], 0.0)
    for row in c["phase_boundary_pulsed_f"]:
        f = row["f_Hz"]
        ref = Reference(fit_, d=10.0, freq=f)
        test(f"fast boundary f={f}", ref, row["rho_c_m1"], row["equal_field_001"], 0.5)
        test(f"fast fresh f={f}", ref, 0.0, row["Ec_N_001"], 0.0)
    for row in c["kai_frequency_sweep"]:
        f = row["f_Hz"]
        for key, ds in [
            ("PRX6e", 0.14),
            ("PRX5b", 0.26),
            ("SCAN", 0.8),
            ("PBE", 2.2),
            ("PRX_mu2", 0.14),
        ]:
            ref = Reference(fit_, off=ds, freq=f, mu2=key == "PRX_mu2")
            expansion = Reference(fit_, off=ds, freq=f) if ref.mu2 else ref
            test(f"{key} f={f}", ref, 1.0e8, row[key + "_001"], row["fG_" + key], expansion)
            close(expansion.N(row[key + "_N_001"]), L2, "pure N hazard", tol=5.0e-7)
            if not ref.mu2 and row["fG_" + key] > 0.75:
                x = row[key + "_001"]
                first = x > ref.h and 0.5 * (ref.C + ref.A / (x - ref.h)) < ref.B / x
                expected = "KAI_DW_1hop" if first else "KAI_DW_2hop"
                require(expected == row["reg_" + key], "frequency branch")
            close(ref.G(1.0e8, row[key + "_G_001"]), L2, "pure G hazard", tol=5.0e-7)
    for row in c["kg_saddle_audit"]:
        d = row["d_nm"]
        test(f"fresh L=30 d={d}", Reference(fit_, d=d, L=30.0), 0.0, row["Ec_001_MVcm"], 0.0)
    return dict(
        n=len(residuals),
        max_abs_residual=max(r["residual"] for r in residuals),
        largest=max(residuals, key=lambda r: r["residual"]),
        cases=residuals,
    )


def replay_grids(ref, ds):
    """Independent uniform-grid replay. Form all capped footprints as a matrix.

    The posted law used gamma to set the half-cell coefficient as well as
    the coupled coefficient, and scaled and capped the old offset constant.
    The third calculation retains only the old rule for extrapolating C.
    """
    field, step = np.linspace(0.0, 2.0, 300, retstep=True)
    dt = step / ref.S
    E = field[1:]
    tkt = ref.m * K * ref.T
    h = ref.h
    u = np.full_like(E, np.inf)
    ok = E > h
    u[ok] = min(0.2, 0.0306 * ds / 0.14) + (ref.B / 2.0) / (E[ok] - h)
    previous = 1000.0 * np.exp(-np.minimum(u, ref.B / E) / tkt)
    u[ok] = 0.5 * (min(0.2, ref.C * ds / 0.14) + ref.A / (E[ok] - h))
    scaled = 1000.0 * np.exp(-np.minimum(u, ref.B / E) / tkt)
    weights = ref.R(field) * dt
    weights[0] *= 0.5

    def ec(speeds):
        increments = 0.5 * dt * (speeds + np.r_[0.0, speeds[:-1]])
        x = np.r_[0.0, np.cumsum(increments)]
        # Later births have zero footprint. The upper trapezoid endpoint
        # vanishes, so only the very first weight needs a factor of 1/2.
        radius = np.maximum(x[:, None] - x[None, :], 0.0)
        N = np.minimum(PI * radius**2, ref.L**2) @ weights
        hazard = 2.0e8 * x + N
        require(hazard[-1] >= L2, "mesh limit")
        return float(np.interp(L2, hazard, field))

    return ec(previous), ec(ref.v(E)), ec(scaled)


def check_draws(fit_, c):
    rng = np.random.default_rng(2026)
    rows = read_csv("uncertainty_samples.csv")
    errors, gerrors, nerrors, roots = [], [], [], []
    mesh_errors = []
    require(len(rows) == 400, "sample count")
    for i, row in enumerate(rows):
        p, u, g, m = rng.random(4)
        ps, ds, gam, mv = 0.5 + 0.2 * p, 0.14 * 25**u, 6.0 + 3.0 * g, 1.0 + 2.0 * m
        for key, x in [("Ps0_C_m2", ps), ("ds_meV_A2", ds), ("gamma_meV_A", gam), ("m_Av", mv)]:
            close(float(row[key]), x, "sample inputs " + key, tol=1.0e-12)
        e, eg, en = [float(row[k]) for k in ["Ec_001", "Ec_G_001", "Ec_N_001"]]
        ref = Reference(fit_, off=ds, m=mv, gamma=gam, ps0=ps)
        g, n = ref.G(1.0e8, e), ref.N(e)
        require(e <= min(eg, en) + 1.0e-10, "combined field ordering")
        errors.append(abs(g + n - L2))
        gerrors.append(abs(ref.G(1.0e8, eg) - L2))
        close(float(row["f_G"]), g / L2, "draw fraction " + str(i), tol=5.0e-7)
        nerrors.append(abs(ref.N(en) - L2))
        old, new, scaled = replay_grids(ref, ds)
        mesh_errors.append(
            max(
                abs(old - float(row["posted_Ec_001_grid300"])),
                abs(new - float(row["Ec_001_grid300"])),
                abs(scaled - float(row["scaled_C_Ec_001_grid300"])),
            )
        )
        roots.append([e, eg, old, new, scaled])
    require(max(errors + gerrors + nerrors) < 5.0e-7, "paired sample hazards")
    require(max(mesh_errors) < 1.0e-10, "original grid replay")
    q = np.percentile(roots, [5, 50, 95], axis=0)
    u = c["uncertainty_60nm_1kHz"]
    for j, key in enumerate(["p05", "median", "p95"]):
        for k, info in enumerate(
            [
                u,
                u["wall_only"],
                u["posted_grid300_combined"],
                u["grid300_combined"],
                u["scaled_C_grid300_combined"],
            ]
        ):
            close(q[j, k], info[key + "_001_MVcm"], "quantile")
            close(q[j, k] / 0.583, info[key + "_111_MVcm"], "projection")
    return dict(
        n=len(rows),
        max_combined_residual=max(errors),
        max_wall_residual=max(gerrors),
        max_fresh_residual=max(nerrors),
        max_mesh_replay_difference_MVcm=max(mesh_errors),
        old_grid_percentiles=q[:, 2].tolist(),
        corrected_grid_percentiles=q[:, 3].tolist(),
        scaled_C_grid_percentiles=q[:, 4].tolist(),
        combined_percentiles=q[:, 0].tolist(),
        wall_only_percentiles=q[:, 1].tolist(),
    )


def check_mapping(fit_, vel):
    """Rate controls and one-at-a-time changes in Sec. 3."""
    out = []
    for row in vel["full_cell_factor_control"]:
        ref = Reference(fit_, off=row["offset_meVA2"], full_factor=row["lambda_full"])
        e = row["Ec_G"]
        close(ref.G(1.0e8, e), L2, "full-cell mapping")
        close(ref.breaks[0], row["lower_crossing"], "mapping crossing")
        is_half = (
            e > ref.h
            and ref.half_factor * (ref.C + ref.A / (e - ref.h)) < ref.full_factor * ref.B / e
        )
        require(row["branch_at_Ec"] == ("half" if is_half else "full"), "mapping branch")
    scaled = vel["scaled_C_control"]
    ref = Reference(fit_, off=0.26)
    ref.C *= 0.26 / 0.14
    ref.breaks = ref.roots(0.5, 1.0)
    close(ref.breaks[0], scaled["lower_crossing"], "scaled-C crossing")
    close(ref.G(1.0e8, scaled["Ec_G"]), L2, "scaled-C growth integral")
    cases = vel["ramp_comparison"]["cases"]
    for label, row in cases.items():
        old = label in ("posted", "posted_C0", "slope_only_control")
        ref = Reference(
            fit_,
            gamma=7.525 if old else None,
            mu2=label == "PRX_empirical",
            half_factor=1.0 if old or label == "red_unmapped" else 0.5,
        )
        if old:
            ref.A = fit_["A_red"] if label == "slope_only_control" else ref.B / 2.0
            ref.C = 0.0 if label == "posted_C0" else 0.0306
        elif label == "red_exact_offset":
            ref.h = fit_["h_red"]
        ref.breaks = ref.roots(ref.half_factor, ref.full_factor)
        close(float(ref.v(np.array([0.45]))[0]), row["v_045_m_s"], "example speed")
        close(ref.G(1.0e8, row["Ec_G"]), L2, label + " integrated growth")
        fields, step = np.linspace(0.0, 2.0, 500, retstep=True)
        v = np.r_[0.0, ref.v(fields[1:])]
        hazard = np.r_[0.0, 1.0e8 * step / ref.S * np.cumsum(v[:-1] + v[1:])]
        e = float(np.interp(L2, hazard, fields))
        close(e, row["Ec_G_grid500"], label + " grid500")
        out.append(dict(case=label, Ec_G=row["Ec_G"], grid500=e))
    return out


def check_geometry(fit_, film):
    """Direct SI edge integration and half-ellipse volume work.

    For the separate slow-wall check integrate the sine-Gordon kink over
    its displacement and perform the velocity and birth quadratures.
    """
    scale = 1.0e-3 * CHARGE / 1.0e-20
    sx, sz, se = (18.8 * 2.0 / 3.0 * scale, 24.34 * scale, -1.1 * scale)
    t = B / 2.0

    def platelet(z_nm):
        z = z_nm * 1.0e-9
        x = z * sx / sz
        semi = 0.5 * PI * x * z

        def energy(th):
            return np.hypot(sx * z * np.cos(th), sz * x * np.sin(th))

        edge = t * integrate(energy, 0.0, PI)
        volume = semi * t
        u = -2.0 * P * 2.5e8 * volume + 2.0 * se * semi + edge
        return u / CHARGE, volume * 1.0e27

    sol = minimize_scalar(lambda z: -platelet(z)[0], bounds=(0.0, 20.0), method="bounded")
    require(sol.success, "platelet maximum")
    u, volume = platelet(sol.x)
    row = read_json("results_nucleation.json")["pathways"]["3b_Pbca_b2_simpleCDW_PBE"]
    close(round(u, 3), row["dU_at_2p5_eV"], "platelet work")
    close(round(volume, 3), row["V_at_2p5_nm3"], "platelet volume")
    vp = 0.51 * CHARGE / (5.266e-10 * 5.077e-10)

    def kink(k):
        return integrate(lambda y: np.sqrt(2.0 * k * scale * vp) * np.sin(PI * y / B), 0.0, B)

    gamma = math.sqrt(kink(18.4) * kink(91.75))

    def slow(E):
        force = 2.0 * P * B * 1.0e8 * E
        radius = gamma / force
        saddle = 2.0 * PI * radius * gamma - PI * radius**2 * force
        return 1000.0 * np.exp(-saddle / (3.0 * K * T * CHARGE))

    proxy = Reference(fit_)
    proxy.v = slow
    proxy.breaks = []
    bounds = film["limiting_cases"]["pbca_locked"]
    field = bounds["E_max_MVcm"]
    g, n = proxy.G(1.0e8, field), proxy.N(field)
    require(math.isclose(g, bounds["OmG_at_Emax"], rel_tol=1.0e-7), "slow wall growth")
    require(math.isclose(n, bounds["OmN_at_Emax"], rel_tol=1.0e-5), "slow new footprints")
    require(g + n < L2 and bounds["regime"] == "unswitched", "finite-ramp limit")
    return dict(
        platelet_max_eV=u,
        platelet_volume_nm3=volume,
        gamma_b_meV_A=gamma * 1.0e-10 / CHARGE * 1.0e3,
        cutoff_MVcm=field,
        slow_m_s=float(slow(field)),
        Omega_G=g,
        Omega_N=n,
    )


def check_summary(result, fit_, vel, film, checks):
    """Match the rounded machine-readable claims to the verified values."""
    sweep = next(row for row in film["kai_frequency_sweep"] if row["f_Hz"] == 1000.0)
    cases = result["nominal_cases"]
    require([r["offset_meV_A2"] for r in cases] == [0.14, 0.26], "nominal offsets")
    for case, key in zip(cases, ["PRX6e_001", "PRX5b_001"]):
        ref = Reference(fit_, off=case["offset_meV_A2"])
        for label, value in [
            ("threshold_MVcm", ref.h),
            ("lower_equal_rate_MVcm", ref.breaks[0]),
            ("combined_Ec_001_MVcm", sweep[key]),
        ]:
            require(round(value, 5) == case[label], "result.json " + label)

    md = result["direct_velocity_check"]
    dot = vel["example_300K"]["nearest_digitized"]
    require(md["points"] == md["below_MD"] == checks["MD"]["n"], "result.json MD count")
    require(md["rmse_ln_v"] == round(checks["MD"]["rmse_lnv"], 5), "result.json RMS")
    require(md["E_001_MVcm"] == round(dot["E_MVcm"], 6), "result.json digitized field")
    require(md["model_m_s"] == round(dot["corrected"], 3), "result.json modeled speed")
    require(md["MD_m_s"] == dot["v_MD_m_s"], "result.json MD speed")
    v045 = float(Reference(fit_).v(np.array([0.45]))[0])
    require(md["nominal_E_0p45_model_m_s"] == round(v045, 3), "result.json nominal speed")
    require(result["percentile_levels"] == [5, 50, 95], "result.json percentile levels")
    for label in ("combined", "wall_only"):
        values = [round(x, 5) for x in checks["draws"][label + "_percentiles"]]
        require(result[label + "_percentiles_001_MVcm"] == values, label + " result.json")


def main():
    data = read_json("prx15_digitized.json")
    atom = read_json("results_two_hop.json")
    vel = read_json("results_velocity.json")
    film = read_json("results_crossover.json")
    result = read_json("result.json")
    independent = fit(data)
    for key in ("A_red", "A_blue", "C_red", "h_red"):
        close(independent[key], vel["paired_fit"][key], key, tol=5.0e-8)
    # Use the full-precision stored coefficients for residuals, so small fit
    # differences do not mask a quadrature or rate-law error.
    fit_ = vel["paired_fit"]
    out = dict(
        description="Independent SI and Gauss-Legendre re-evaluation. Residuals compare total extended area at the saved field to ln(2).",
        independent_profile_fit=independent,
        crossings=check_roots(fit_, atom),
        MD=check_md(fit_, data, vel),
        controls=check_mapping(fit_, vel),
        geometry=check_geometry(fit_, film),
        ramp=check_tables(fit_, film),
        draws=check_draws(fit_, film),
    )
    check_summary(result, fit_, vel, film, out)
    (BASE / "verification.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("Independent checks passed. MD points:", out["MD"]["n"])
    print(
        "Ramp rows:", out["ramp"]["n"], "largest hazard residual:", out["ramp"]["max_abs_residual"]
    )
    print("Draws:", out["draws"])


if __name__ == "__main__":
    main()
