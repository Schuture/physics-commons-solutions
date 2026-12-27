#!/usr/bin/env python3
"""Offline numerical checks for the revision, independent of the scan code.

This script imports neither physics script. It uses lepton-angle integration
for the decay and direct integration over the log(x1),log(x2) triangle for
production. The scan uses a one-dimensional decay formula and partonic
invariant mass and longitudinal rapidity for production.
"""

import gzip
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
HC = 1.973269804e-13  # GeV mm
GF = 1.1663788e-5  # GeV^-2
MW, MZ = 80.377, 91.1876  # GeV
GW, GZ = 2.085, 2.4952  # GeV
ALPHA, SW2 = 1.0 / 127.95, 0.23121
PI = math.pi
S = 13000.0**2
LO = "NNPDF31_lo_as_0118"
NLO = "NNPDF31_nlo_as_0118"


def close(a, b, rtol=1.0e-10, label=""):
    if not math.isclose(a, b, rel_tol=rtol, abs_tol=1.0e-24):
        raise AssertionError(f"{label}: {a:.12g} and {b:.12g} (relative tolerance {rtol:g})")


@lru_cache(None)
def gauss(n):
    z, w = roots_legendre(n)
    return (1 + z) / 2.0, w / 2.0


def gamma_e(M, m):
    """Contract the scalar and massless V-A currents explicitly.

    In the lepton-pair rest frame z is the cosine of the electron angle to
    the parent. One integrated two-body phase space contributes
    sqrt(K)/(8 pi M^2), the other contributes dz/(16 pi).
    """
    u, w = gauss(96)
    v, h = gauss(4)
    q2 = (M - m) ** 2 * u[:, None]
    z = 2 * v - 1
    k = ((M + m) ** 2 - q2) * ((M - m) ** 2 - q2)
    # H = p_C + p_N, a,b = the two final lepton momenta.
    ha = (M**2 - m**2 - np.sqrt(k) * z) / 2.0
    hb = (M**2 - m**2 + np.sqrt(k) * z) / 2.0
    hh = 2 * (M**2 + m**2) - q2
    contracted = 8 * (2 * ha * hb - hh * q2 / 2.0)
    msq = 2 * GF**2 * contracted / (1.0 - q2 / MW**2) ** 2
    dphi = np.sqrt(k) / (8 * PI * M**2) * (2 * h) / (16 * PI) * (M - m) ** 2 * w[:, None] / (2 * PI)
    return float(np.sum(dphi * msq) / (2 * M))


@lru_cache(None)
def alphas_grid():
    info = (DATA / "grids" / LO / (LO + ".info")).read_text().splitlines()

    def values(key):
        entry = next(s for s in info if s.startswith(key + ":"))
        return np.fromstring(entry.split("[", 1)[1].split("]")[0], sep=",")

    return np.log(values("AlphaS_Qs")), values("AlphaS_Vals")


def width_factor(x):
    a = np.interp(np.log(x), *alphas_grid())
    return 3 * x / (16 * PI) * (1 + 17 * a / (3 * PI))


@lru_cache(None)
def high_q_grid(name):
    """Parse just the high-Q block used here. Interpolate Q before x."""
    dat = DATA / "grids" / name / (name + "_0000.dat.gz")
    with gzip.open(dat, "rt") as f:
        part = [x.strip() for x in f.read().split("---") if x.strip()][-1]
    xs, qs, pids, values = part.split("\n", 3)
    lx, lq = (np.log(np.fromstring(v, sep=" ")) for v in (xs, qs))
    flavors = list(map(int, pids.split()))
    xf = np.fromstring(values, sep=" ").reshape(len(lx), len(lq), len(flavors))
    return lx, lq, flavors, xf


def grid_at(name, Q):
    lx, lq, flavors, xf = high_q_grid(name)
    i = np.searchsorted(lq, math.log(Q))
    if not 0 < i < len(lq):
        raise ValueError(Q)
    f = (math.log(Q) - lq[i - 1]) / (lq[i] - lq[i - 1])
    rows = ((1 - f) * xf[:, i - 1, :] + f * xf[:, i, :]).T

    def evaluate(lx_arg):
        return {
            pdg: np.maximum(np.interp(lx_arg, lx, r), 0.0) for pdg, r in zip(flavors, rows) if abs(pdg) <= 5
        }

    return evaluate


def log_interp(x, points):
    xx, yy = np.asarray(points).T
    return float(np.exp(np.interp(x, xx, np.log(yy))))


@lru_cache(None)
def dy(m1, m2, channel, n=240, kinematics=False):
    """LO fb with NLO PDFs. Integrate dlog(x1) dlog(x2) times x1 f1 x2 f2."""
    t, w = gauss(n)
    a = -math.log((m1 + m2) ** 2 / S)
    x = (a * (t - 1.0))[:, None]
    y = -(a + x) * (1.0 - t**2)
    jac = (a * w[:, None]) * (a + x) * (2.0 * t * w)
    fx = grid_at(NLO, (m1 + m2) / 2.0)
    f1, f2 = fx(x), fx(y)

    def lum(i, j):
        return f1[i] * f2[j] + f1[j] * f2[i]

    sh = S * np.exp(x + y)
    # Use the CM energy of particle 1 to find the common momentum.
    e1 = (sh + m1**2 - m2**2) / (2 * np.sqrt(sh))
    phase = (4 * np.maximum(e1 * e1 - m1 * m1, 0) / sh) ** 1.5
    if channel == "CN":
        ckm = [(2, 1, 0.97373), (2, 3, 0.2243), (4, 1, 0.221), (4, 3, 0.975), (4, 5, 0.0411)]
        ff = sum(v * v * (lum(i, -j) + lum(-i, j)) for i, j, v in ckm)
        ampsq = ff * np.abs(sh / (sh - MW**2 + 1j * GW * MW) / (2 * SW2)) ** 2
    else:
        q, t3 = {"NN": (0.0, 0.5), "CC": (-1.0, -0.5), "RR": (-1.0, 0.0)}[channel]
        z = (t3 - q * SW2) * sh / (sh - MZ**2 + 1j * GZ * MZ) / (SW2 * (1 - SW2))
        ampsq = 0.0
        for i in range(1, 6):
            qi, ti = (2 / 3, 0.5) if i in (2, 4) else (-1 / 3, -0.5)
            left = qi * q + (ti - qi * SW2) * z
            right = qi * q - qi * SW2 * z
            ampsq += lum(i, -i) * (np.abs(left) ** 2 + np.abs(right) ** 2)
    weights = phase * jac * ampsq / sh
    if kinematics:
        return np.sqrt(np.maximum(e1 * e1 - m1 * m1, 0)), weights / np.sum(weights)
    return float(np.sum(weights) * PI * ALPHA**2 / 18.0 * 0.3893793721e12)


def rates_at(m, K, n=240):
    M = math.hypot(m, MW * math.sqrt(99 / 101))
    g_jj = HC / 30 * width_factor(M) / width_factor(m)
    B = gamma_e(M, m) / (gamma_e(M, m) + g_jj)
    nn = K * dy(m, m, "NN", n)
    nc = K * dy(M, m, "CN", n)
    cc = K * dy(M, M, "CC", n)
    direct = nn + K * (dy(m, m, "CN", n) + dy(m, m, "CC", n))
    return {
        "NN_fb": nn,
        "CN_split_fb": nc,
        "CC_split_fb": cc,
        "split_sum_Bmin_fb": nn + B * nc + B * B * cc,
        "degenerate_sum_fb": direct,
    }


def check_decays(split):
    for p in split["points"] + split["charged_lifetime_comparison"]:
        m, M, lam = p["m_N_GeV"], p["m_C_GeV"], p["lambda_abs"]
        close(M**2 - m**2, MW**2 * 99 / 101)
        ge = gamma_e(M, m)
        gj = lam**2 * width_factor(M)
        close(ge, p["gamma_C_e_nu_GeV"], 5.0e-9, "weak width")
        close(gj, p["gamma_C_dijet_GeV"])
        close(ge / (ge + gj), p["B_conv_min"], 5.0e-9)
        close(gj / (ge + gj), p["B_dijet_max"], 5.0e-9)
        close(HC / (ge + gj), p["ct_C_max_mm"], 5.0e-9)
        close(HC / (ge + gj) * 6500 / M, p["mean_transverse_C_max_mm"], 5.0e-9)
        if "gamma_N_GeV" in p:
            close(HC / (lam**2 * width_factor(m)), 30.0)
            B = p["B_conv_min"]
            close(p["NN_fb"] + p["CN_split_fb"] * B + p["CC_split_fb"] * B**2, p["split_sum_Bmin_fb"])
    p = split["charged_lifetime_comparison"][0]
    close(HC / p["gamma_C_dijet_GeV"], 30 * 299.792458)
    d = split["charged_30ns_scale"]["delta_matching_30ns_electron_only_leading_GeV"]
    close(GF**2 * d**5 / (15 * PI**3), HC / (30 * 299.792458))
    print("Mass gap, angular integration, branching fractions and proper lengths OK")


def check_rates(data, split, raw):
    K = split["inputs"]["K_DY"]
    close(K, data["benchmark"]["K_DY_NLO_NLL_calibrated_to_CMS_2410_09164"])
    cms = raw["cms_hscp_2410_09164_fig6r"]
    theory = cms["cms_theory_stau_LR_pb"]
    alt_K = np.median([1e3 * s / (dy(m, m, "CC") + dy(m, m, "RR")) for m, s in theory])
    close(K, alt_K, 1.0e-4, "DY calibration")
    panels = raw["cms_displaced_2012_01581_fig7"]
    obs = panels["right_vs_mass"]["ct30"]["obs"]
    points = {p["m_N_GeV"]: p for p in split["points"]}
    max_rel = 0.0
    for m in (1040.0, 1041.0, 1042.0, 1043.0):
        rates = rates_at(m, K)
        for key, value in rates.items():
            close(value, points[m][key], 1.0e-4, key)
            max_rel = max(max_rel, abs(value / points[m][key] - 1))
        limit = log_interp(m, obs)
        close(limit, points[m]["cms_obs_fb"])
        nn = rates["NN_fb"]
        converted = rates["split_sum_Bmin_fb"] - nn
        close(
            (limit - nn) / converted,
            points[m]["epsilon_rel_required_Bmin"],
            1.0e-4,
            "relative event efficiency required",
        )
        close(
            K * limit / (nn + converted),
            points[m]["K_DY_required_Bmin_eta1"],
            1.0e-4,
            "production normalization required",
        )
        if (rates["degenerate_sum_fb"] >= limit) != (m <= 1042):
            raise AssertionError("Degenerate crossing bracket failed")
        if (rates["split_sum_Bmin_fb"] >= limit) != (m <= 1040):
            raise AssertionError("Split crossing bracket failed")
    print(f"Independent parton integration, max relative rate difference {max_rel:.3g}")
    print("Independent 30 mm brackets: 1042–1043 GeV direct, 1040–1041 GeV converted")
    ref = points[1042.0]
    delta = ref["K_DY_required_Bmin_eta1"] / K - 1.0
    print(
        f"At 1042 GeV with B_min: eta = {ref['epsilon_rel_required_Bmin']:.4f} "
        f"or a {delta:+.2%} change in production would give equality"
    )
    for scenario, row in split["crossings"].items():
        m = row["m_N_GeV"]
        limit = log_interp(m, obs)
        close(limit, row["cms_obs_fb"])
        close(limit, row["effective_fb"], 1.0e-8)
        close(HC / width_factor(m) / row["lambda_abs"] ** 2, 30.0)
        if scenario == "neutral_only":
            pred = K * dy(m, m, "NN")
        elif scenario == "degenerate":
            pred = rates_at(m, K)["degenerate_sum_fb"]
        else:
            r = rates_at(m, K)
            if scenario == "split_B1":
                pred = r["NN_fb"] + r["CN_split_fb"] + r["CC_split_fb"]
            else:
                eta = float(scenario.split("eta")[-1])
                pred = r["NN_fb"] + eta * (r["split_sum_Bmin_fb"] - r["NN_fb"])
        close(limit, pred, 1.0e-4, scenario)
    print("All reported 30 mm crossings reproduce the CMS curve within 0.01% in rate")


def check_charged(data, raw):
    k = data["benchmark"]["K_DY_NLO_NLL_calibrated_to_CMS_2410_09164"]
    h = data["cms_hscp_2410_09164_stable_GeV"]
    obs = raw["cms_hscp_2410_09164_fig6r"]["obs_dy_ioniz_pb"]
    for rho, key in [
        (0, "smuL_only"),
        (0.5, "doublet_rho05"),
        (0.75, "doublet_rho075"),
        (1, "doublet_rho10"),
    ]:
        m = h[key + "_ioniz_GeV"]
        close(
            k * (dy(m, m, "CC") + rho * dy(m, m, "CN")),
            1e3 * log_interp(m, obs),
            2.0e-4,
            "stable ionization",
        )
    peak = max(data["atlas_hscp_2502_06694_reint"], key=lambda p: p["reint_m_L_GeV"])
    m, a = peak["reint_m_L_GeV"], peak["atlas_m_LR_GeV"]
    close(dy(m, m, "CC"), dy(a, a, "CC") + dy(a, a, "RR"), 2.0e-4, "ATLAS rate rescaling")
    close(peak["ctau0_mm"], HC / width_factor(m) / peak["lam_at_m_L"] ** 2)
    print("Degenerate-only charged-track rate rescalings OK")


def resonant_accepted(m, cut):
    """Unit-coupling LO rate in pb using the inverse-decay relation.

    The two orderings integrate equally with the symmetric rapidity cut.
    Split the quadrature at both acceptance edges and all PDF knots.
    """
    y_max = math.log(13000 / m)
    q = grid_at(LO, m)
    lx, *_ = high_q_grid(LO)
    edges = np.unique(np.clip(np.r_[lx + y_max, -lx - y_max, 2.5 - cut, 2.5], 0, y_max))
    u, w = gauss(8)
    y = edges[:-1, None] + np.diff(edges)[:, None] * u
    wt = np.diff(edges)[:, None] * w
    p, r = q(y - y_max), q(-y - y_max)

    def beam(i, j):
        return p[i] * r[j] + r[i] * p[j]

    lum = 2 * beam(1, -1)
    for i, v in [(2, 0.97373), (4, 0.221)]:
        lum += v**2 * (beam(i, -1) + beam(-i, 1))
    # Luminosity above uses xf, so remove x1*x2. The y<0 half is identical.
    acceptance = np.tanh(np.clip(2.5 - y, 0.0, cut))
    flux = 2 * np.sum(wt * lum * acceptance) * S / m**2
    gamma0 = 3 * m / (16 * PI)
    return 4 * PI**2 * gamma0 / (9 * m * S) * flux * 0.3893793721e9


def check_prompt(data):
    max_rel = 0.0
    for row in data["prompt_resonant_limits"]:
        m = row["m_GeV"]
        for key, cut in [("tla", 0.3 if m <= 700 else 0.6), ("cms18", 0.65), ("cms19", 0.55)]:
            if key + "_obs_pb" not in row:
                continue
            lim = row[key + "_obs_pb"]
            calculated = math.sqrt(lim / (1.3 * resonant_accepted(m, cut)))
            reported = row[key + "_lam_NLO_K130"]
            close(calculated, reported, 1.0e-3, "resonant limits")
            max_rel = max(max_rel, abs(calculated / reported - 1))
    print(f"Independent resonant quadrature, max relative coupling difference {max_rel:.3g}")


def check_profile(row, figure):
    """Check interval membership pointwise, without the profile root finder.

    Use geometric interpolation of positive cross sections. Test all
    original knots and a dense sample, including both types of clipped
    endpoints and intervals with no passing point.
    """
    m = row["m_GeV"]
    knots = np.array([3.0, 30.0, 300.0, 3000.0])
    obs = [log_interp(m, figure["right_vs_mass"][f"ct{t:g}"]["obs"]) for t in knots]
    lo, hi = row["ct_domain_mm"]
    close(lo, 1.0 if 300 <= m <= 1000 else 3.0)
    close(hi, 10000.0 if 300 <= m <= 1000 else 3000.0)

    def geom(t, x, y):
        return np.exp(np.interp(np.log(t), np.log(x), np.log(y)))

    times = np.r_[np.geomspace(lo, hi, 1001), knots]
    if lo == 1.0:
        left = figure["left_vs_ctau"]
        a, b = [np.asarray(left[k]["obs"]).T for k in ("m300", "m1000")]
        times = np.clip(np.r_[times, a[0], b[0]], lo, hi)
        w = math.log(m / 300) / math.log(1000 / 300)

        def base(t):
            return geom(t, *a) ** (1.0 - w) * geom(t, *b) ** w

        factors = obs / base(knots)

        def model(t):
            return base(t) * geom(t, knots, factors)
    else:

        def model(t):
            return geom(t, knots, obs)

    for key, rate in (("obs", row["sig_tot_fb"]), ("snu_only", row["sig_snu_fb"])):
        low, high = row[key + "_ct_mm"]
        passed = model(times) <= rate
        selected = (times >= low) & (times <= high) if low is not None else np.zeros_like(passed)
        if not np.array_equal(selected, passed):
            raise AssertionError(f"Profile mismatch at {m:g} GeV for {key}")
        if low is not None:
            for t, clip in zip((low, high), row[key + "_ct_clipped"]):
                if not clip:
                    close(model(t), rate, 1.0e-9, "lifetime crossing")
    if m == 500:
        close(base(row["left_panel_check_ct_mm"][1]), row["sig_tot_fb"])
    if m == 1000:
        for t in row["four_slice_check_ct_mm"]:
            close(geom(t, knots, obs), row["sig_tot_fb"])


def check_windows(data, raw):
    for row in data["displaced_dijet_limits"]:
        check_profile(row, raw["cms_displaced_2012_01581_fig7"])
        m = row["m_GeV"]
        for prefix in ("obs", "snu_only"):
            t0, t1 = row[prefix + "_ct_mm"]
            l0, l1 = row[prefix + "_lam"]
            if t0 is None:
                if any(t is not None for t in (t1, l0, l1)):
                    raise AssertionError("Incomplete window")
                continue
            if not (0.0 < t0 <= t1 and 0.0 < l0 <= l1):
                raise AssertionError("Window endpoints out of order")
            close(t0 * l1 * l1 * width_factor(m), HC)
            close(t1 * l0 * l0 * width_factor(m), HC)
            for t, edge, flag in zip((t0, t1), row["ct_domain_mm"], row[prefix + "_ct_clipped"]):
                if flag:
                    close(t, edge)
        if m == 1000:
            panel = raw["cms_displaced_2012_01581_fig7"]["left_vs_ctau"]["m1000"]["obs"]
            for t in row["obs_ct_mm"]:
                val = np.exp(np.interp(np.log(t), *np.log(panel).T))
                close(val, row["sig_tot_fb"], 1.0e-4, "direct Fig. 7 lifetime check")
    print("Displaced profiles, lifetime inversion and 500/1000 GeV interpolation checks OK")


def check_summary(data, split):
    result = json.loads((ROOT / "result.json").read_text())
    h = result["charged_tracks_imposed_degeneracy_only"]
    f = data["cms_hscp_2410_09164_stable_GeV"]
    atlas_peak = max(x["reint_m_L_GeV"] for x in data["atlas_hscp_2502_06694_reint"])
    close(h["atlas_pair_30ns_GeV"], round(atlas_peak))
    close(h["cms_stable_ionization_pair_GeV"], round(f["smuL_only_ioniz_GeV"], 1))
    for mass, key in zip(h["cms_stable_ionization_with_associated_GeV"], ("rho05", "rho10")):
        close(mass, round(f["doublet_" + key + "_ioniz_GeV"], 1))
    for field, scenario in [
        ("direct_degenerate_equal_efficiency_GeV", "degenerate"),
        ("split_prompt_conversion_equal_efficiency_GeV", "split_eta1"),
        ("split_prompt_conversion_90pct_relative_efficiency_GeV", "split_eta0.9"),
        ("direct_neutral_pairs_only_GeV", "neutral_only"),
    ]:
        close(result["displaced_check"][field], round(split["crossings"][scenario]["m_N_GeV"], 1))
    summary = result["displaced_check"]["at_m_N_1042_GeV"]
    point = next(p for p in split["points"] if p["m_N_GeV"] == 1042.0)
    for field, key, digits in [
        ("lambda_abs", "lambda_abs", 11),
        ("delta_GeV", "delta_GeV", 3),
        ("electron_only_conversion_BR_lower_estimate", "B_conv_min", 6),
        ("charged_proper_length_upper_estimate_mm", "ct_C_max_mm", 5),
        ("degenerate_fb", "degenerate_sum_fb", 5),
        ("split_two_sneutrinos_equal_efficiency_fb", "split_sum_Bmin_fb", 5),
        ("observed_limit_fb", "cms_obs_fb", 5),
        ("relative_efficiency_required_for_converted_events", "epsilon_rel_required_Bmin", 3),
        ("K_DY_required_at_equal_efficiency", "K_DY_required_Bmin_eta1", 4),
    ]:
        close(summary[field], round(point[key], digits), label=field)
    if result["verdict"] != "partial":
        raise AssertionError("Scope")
    print("Rounded masses and 1042 GeV comparison in result.json OK")


def check_geometry(split):
    """Test radial envelopes against the immediate, zero-recoil limit.

    This independent integration uses triangular x1,x2 quadrature again,
    retaining the produced CM momentum. Both particles have the same pT,
    and the neutral daughter inherits pT/M in this limiting case.
    """
    order = split["radial_check_1042"]
    fine, mid = order[-1]["bounds"], order[-2]["bounds"]
    m = 1042.0
    M = math.hypot(m, MW * math.sqrt(99 / 101))
    for name, a, b in [("NN", m, m), ("CN", M, m), ("CC", M, M)]:
        pstar, weights = dy(a, b, name, n=160, kinematics=True)
        v, w = gauss(36)
        p_any, p_both = 0.0, 0.0
        for z, wt in zip(v, w):
            sin2 = 4 * z * (1 - z)
            pt = pstar * math.sqrt(sin2)

            def contained(mass):
                length = np.maximum(pt * 30 / mass, 1.0e-30)
                return np.exp(-1 / length) - np.exp(-500 / length)

            p1, p2 = contained(a), contained(b)
            p_any += 1.5 * sin2 * wt * np.sum(weights * (p1 + p2 - p1 * p2))
            p_both += 1.5 * sin2 * wt * np.sum(weights * p1 * p2)
        for key, val in [("P_any", p_any), ("P_both", p_both)]:
            lower, upper = fine[name][key]
            if not 0.0 <= lower <= upper <= 1.0:
                raise AssertionError("Invalid radial envelope")
            if not lower - 2.0e-6 <= val <= upper + 2.0e-6:
                raise AssertionError((name, key, lower, val, upper))
            if np.max(np.abs(np.subtract(fine[name][key], mid[name][key]))) > 1.0e-6:
                raise AssertionError("Radial quadrature unstable")
    print("Zero-recoil radial check within numerical envelopes")


def check_grids():
    import hashlib

    manifest = json.loads((DATA / "sources.json").read_text())
    for name, src in manifest["uncompressed_grids"].items():
        path = DATA / "grids" / name
        if path.suffix == ".dat":
            payload = gzip.decompress(path.with_suffix(".dat.gz").read_bytes())
        else:
            payload = path.read_bytes()
        if hashlib.sha256(payload).hexdigest() != src["sha256"]:
            raise AssertionError("Grid differs from manifest: " + name)
    print("Uncompressed LHAPDF grid digests OK")


def main():
    data = json.loads((DATA / "rpv_lambda211_results.json").read_text())
    split = json.loads((DATA / "conversion_30mm.json").read_text())
    raw = json.loads((DATA / "extracted_limits.json").read_text())
    check_grids()
    check_decays(split)
    check_geometry(split)
    check_rates(data, split, raw)
    check_charged(data, raw)
    check_prompt(data)
    check_windows(data, raw)
    check_summary(data, split)


if __name__ == "__main__":
    main()
