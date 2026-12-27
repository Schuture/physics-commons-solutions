#!/usr/bin/env python3
"""Independent numerical checks of PC-008094, using only the standard library.

No import from the main analysis. The six input tuples are the specified
diagonal kinetic scales and singlet VEV, in units of 1e8 GeV. Compute the
phase overlap analytically, find the grid point from the continuous zero,
and contract the spin fractions separately for p and n. Rebuild the discrete
weights in units of the KSVZ15 decay constant.
"""

import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
INPUTS = {
    "B1": (3.8, 3.8, 3.8, 3.8, 0.5),
    "B2": (3.8, 2.21, 1.49, 1.49, 0.6),
    "B3": (3.8, 2.21, 1.49, 1.49, 0.8),
    "B4": (3.2, 2.11, 1.43, 1.43, 0.6),
    "B5": (2.3, 1.55, 1.06, 1.06, 0.5),
    "B6": (3.8, 2.40, 1.70, 1.70, 0.6),
}
SHELLS = (
    (1, 1.80, 0.28, 17),
    (3, 1.65, 0.28, 19),
    (5, 1.45, 0.27, 23),
    (7, 1.20, 0.26, 30),
    (8.5, 0.98, 0.25, 36),
    (10, 0.72, 0.23, 33),
    (11.5, 0.45, 0.20, 26),
    (13, 0.25, 0.16, 18),
    (15, 0.10, 0.12, 11),
    (17, 0.03, 0.10, 6),
)
F15 = 380_000_000
M_N = 0.93827
BOUND = (6e-10) ** 2
PEAK = max(SHELLS, key=lambda row: row[3])[1:3]


def require(test, description):
    if not test:
        raise ValueError(description)


def close(got, expected, name):
    # Absolute tolerance scales with the value to expose errors in tiny g's.
    if not math.isclose(got, expected, rel_tol=5e-10, abs_tol=1e-24):
        raise ValueError(f"{name}: got {got!r}, expected {expected!r}")


def vector(got, expected, name):
    require(len(got) == len(expected), name + " length")
    for i, (x, y) in enumerate(zip(got, expected)):
        close(x, y, f"{name}[{i}]")


def ratios(density, proton_fraction):
    asymmetry = (1 - 2 * proton_fraction) * density
    return (0.465 * (1 + 0.044 * asymmetry), 0.0233 * (1 - 0.333 * density + 0.022 * asymmetry))


def angle(w, *, continuous=False):
    if not w:
        return 1.0
    # I_a / g_A = w[1 - (2+r_u-r_d)/(1+t^2)] - (1-z)/D.
    z, s = ratios(*PEAK)
    target = (1 - z) / (1 + z + s) / w
    beta_root = math.sqrt(1.5434 / (1 - target) - 1)
    if continuous:
        return beta_root
    i = math.floor(2000 * beta_root)
    require(1000 <= i < 5000, "continuous zero in original grid")
    return min((i / 2000, (i + 1) / 2000), key=lambda t: abs(1 - 1.5434 / (1 + t * t) - target))


def quarks(t):
    # Reconstruct charges from the left-handed chiral pairs Q+u^c, Q+d^c.
    # Pair hypercharges are -1/2 and +1/2, and 2N_PQ = -2.
    diff = (1 - t * t) / (1 + t * t)
    u, d, top = (-1 + diff) / -2, (-1 - diff) / -2, (1 + diff) / -2
    return (u, d, d, top), (u - 0.2276 * top, d + 0.2290 * top, d + 0.2290 * top)


def spin(density, kappa, shift):
    ga = 1.2754
    if density:
        k_over_mpi = 2 * density ** (1 / 3)
        kernel = 1 - 3 * (k_over_mpi - math.atan(k_over_mpi)) / k_over_mpi**3
        rho = density * 0.16 * 197.327**3
        ga += shift * rho / (92.2**2 * 700) * (-0.85 / 4 - ga * kernel * (9.1 + 350 / 938.27) / 3)
    g0 = 0.44 * (1 + kappa * density)
    return ((g0 + ga) / 2, (g0 - ga) / 2, -0.035)


def contract(charges, density, y, anomaly, kappa=0.0, shift=1.0):
    # Direct proton/neutron matrix elements, without sum/difference matching.
    z, s = ratios(density, y)
    inv = anomaly / (1 + z + s)
    u, d, strange = (q - r * inv for q, r in zip(charges, (1, z, s)))
    du, dd, ds = spin(density, kappa, shift)
    return du * u + dd * d + ds * strange, dd * u + du * d + ds * strange


def norm2(pair):
    return sum(x * x for x in pair)


def kernel(pair, y, mixed):
    # Expand both kernels into separate coefficients on p^2 and n^2.
    p, n = pair
    if mixed:
        return (2 * y - y * y) * p * p + (1 - y * y) * n * n
    return (y * p) ** 2 + ((1 - y) * n) ** 2


def shell_sum(fn, mixed=False):
    return math.fsum(
        (r * density * T**1.75) ** 2 * kernel(fn(density, y), y, mixed) for r, density, y, T in SHELLS
    )


def ksvz_vac(density, y):
    return contract((0.0, 0.0, 0.0), 0.0, y, 1)


def phase_inputs(key):
    if key == "KSVZ15":
        return F15, 0.0, 0.0
    if key == "M1-Q-only":
        f3, v = F15, 1.33e8
        aq = 0.0
    else:
        f3, fb, fc, fd, v = (1e8 * x for x in INPUTS[key])
        # Residual squared projection after both gauge shifts and QCD.
        rem = fd * fd + 1 / ((1 / fb) ** 2 + (0.5 / fc) ** 2)
        aq = math.sqrt(1 / (f3 * f3 + v * v) - 1 / (f3 * f3 + v * v + rem))
    return f3 * v / math.hypot(f3, v), 1 / (1 + (v / f3) ** 2), aq


def verify_row(key, row, mix, refs):
    fa, w, aq = phase_inputs(key)
    tb = angle(w)
    uv, ir = quarks(tb)
    for k, val in (
        ("f_a_GeV", fa),
        ("m_a_meV", 5.7e9 / fa),
        ("w_open", w),
        ("aq_ALP1_GeVinv", aq),
        ("tanb", tb),
    ):
        close(row[k], val, f"{key}/{k}")
        if aq:
            close(mix[k], val, f"{key}/mix/{k}")
    vector(row["QCD_UV_udst"], [w * x for x in uv], key + " QCD UV")
    vector(row["QCD_2GeV_uds"], [w * x for x in ir], key + " QCD IR")
    if aq:
        vector(mix["f_input_GeV"], [1e8 * x for x in INPUTS[key]], key + " starting scales")
        vector(mix["ALP1_UV_udst"], uv, key + " ALP UV")
        vector(mix["ALP1_2GeV_uds"], ir, key + " ALP IR")

    def q(x, y, kappa=0.0, shift=1.0):
        return contract([w * u for u in ir], x, y, 1, kappa, shift)

    def a(x, y, kappa=0.0, shift=1.0):
        return contract(ir, x, y, 0, kappa, shift) if aq else (0.0, 0.0)

    qv, av = q(0, 0), a(0, 0)
    qp, ap = q(*PEAK), a(*PEAK)
    if aq:
        for _, x, y, _ in SHELLS:
            kv = contract((0.0, 0.0, 0.0), x, y, 1)
            vector(q(x, y), [k + w * b for k, b in zip(kv, a(x, y))], key + " direct contribution")
        for tag, values in (("vac", av), ("peak", ap)):
            vector([mix["Cp_ALP1_" + tag], mix["Cn_ALP1_" + tag]], values, key + " ALP mix " + tag)
        vector([mix["g_ap_res"], mix["g_an_res"]], [M_N * aq * abs(u) for u in av], key + " ALP g")
        close(mix["g_N_rss_res"], M_N * aq * math.hypot(*av), key + " mix ALP norm")
        close(mix["g_N_rss_res_peak"], M_N * aq * math.hypot(*ap), key + " mix ALP norm at peak")
    for tag, qpair, apair in (("vac", qv, av), ("peak", qp, ap)):
        vector([row["cp_" + tag], row["cn_" + tag]], qpair, key + " Q " + tag)
        vector(
            [row["g_ap_" + tag], row["g_an_" + tag]], [M_N * abs(u) / fa for u in qpair], key + " Q g " + tag
        )
        vector([row["Cp_ALP1_" + tag], row["Cn_ALP1_" + tag]], apair, key + " A " + tag)
    vector(
        [row["g_rss_vac"], row["g_rss_peak_n098"], row["g_rss_alp1"], row["g_rss_alp1_peak"]],
        [
            M_N * math.hypot(*qv) / fa,
            M_N * math.hypot(*qp) / fa,
            M_N * aq * math.hypot(*av),
            M_N * aq * math.hypot(*ap),
        ],
        key + " norms",
    )

    def g2(qpair, apair, factor=1):
        return M_N**2 / BOUND * (factor * norm2(qpair) / fa**2 + aq**2 * norm2(apair))

    qfix = shell_sum(lambda x, y: qv)
    r = shell_sum(q) / qfix
    expected = {
        "med_over_vac_ratio": r,
        "L_qcd_vac_nonp_over_KSVZ15": qfix * (F15 / fa) ** 2 / refs[0],
        "g_tot_vac_sq_over_3p6em19": g2(qv, av),
        "g_tot_peak_sq_over_3p6em19": g2(qp, ap),
        "g_tot_peak_vac_alp_sq_over_3p6em19": g2(qp, av),
        "g_tot_worst_medvac_over_3p6em19": g2(qv, av, r),
    }
    for j, suffix in enumerate(("nonp", "np")):
        qq = shell_sum(q, j) * (F15 / fa) ** 2 / refs[j]
        aa = shell_sum(a, j) * (F15 * aq) ** 2 / refs[j]
        a0 = shell_sum(lambda x, y: av, j) * (F15 * aq) ** 2 / refs[j]
        for species, value in (("qcd", qq), ("alp1", aa), ("tot", qq + aa)):
            expected[f"L_{species}_pns_{suffix}_over_KSVZ15"] = value
        for species, value in (("alp1", a0), ("tot", qq + a0)):
            expected[f"L_{species}_pns_{suffix}_vac_alp_over_KSVZ15"] = value
    for k, val in expected.items():
        close(row[k], val, f"{key}/{k}")

    for i, (k, s) in enumerate(((-0.3, 1), (0.3, 1), (0, 0.25))):
        test = row["sensitivity"][i]
        close(test["kappa"], k, key + " kappa")
        close(test["peak_ratio"], g2(q(*PEAK, k, s), a(*PEAK, k, s)), key + " varied peak")
        qq = shell_sum(lambda x, y: q(x, y, k, s)) * (F15 / fa) ** 2 / refs[0]
        aa = shell_sum(lambda x, y: a(x, y, k, s)) * (F15 * aq) ** 2 / refs[0]
        vector(
            [test["L_qcd_nonp"], test["L_alp1_nonp"], test["L_tot_nonp"]],
            [qq, aa, qq + aa],
            key + " variation",
        )

    # Distinct normalization from arXiv:2410.19902v2 Eqs. (14)-(15).
    ss = row["SSSW"]
    luminosities = [scale**2 / fa**2 for scale in (5e7, 1.1e8, 1.5e8)]
    vector(
        [
            ss["L_over_Lnu_at_f_limit_endpoints"][0],
            ss["L_over_Lnu"],
            ss["L_over_Lnu_at_f_limit_endpoints"][1],
        ],
        luminosities,
        key + " shift breaking",
    )
    close(ss["L_erg_per_s"], 5.5e52 * luminosities[1], key + " separate shift-breaking luminosity")
    require(ss["above_central_f_lower_limit"] == (fa > 1.1e8), key + " central limit")
    if key in ("B2", "B3"):
        require(5e7 < fa < 1.1e8 and 53 < 5.7e9 / fa < 126, key + " threshold comparison")
    if aq:
        print(
            f"{key}: vacuum {g2(qv, av):.3f}, peak (fixed A) {g2(qp, av):.3f}, "
            f"peak (both) {g2(qp, ap):.3f}, conservative {g2(qv, av, r):.3f}, "
            f"separate shift breaking {luminosities[1]:.2f}"
        )


def check_lp_certificate(audit):
    """Reconstruct the one formerly unresolved fan with exact integer arithmetic."""
    d = audit["divisor"]
    require((audit["trial"], d) == (232, 9), "expected audit of trial 232, divisor 9")
    moves = json.loads((ROOT / "toric_paths.json").read_text())[232]
    rays = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)]
    cones = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    for move in moves:
        r = len(rays)
        if len(move) == 1:
            a, b, c = cones.pop(move[0])
            face = a, b, c
            cones.extend(((r, b, c), (a, r, c), (a, b, r)))
        else:
            a, b = face = move
            split = []
            for cone in cones:
                if a in cone and b in cone:
                    (other,) = set(cone) - {a, b}
                    split.extend(((a, r, other), (r, b, other)))
                else:
                    split.append(cone)
            cones = split
        rays.append(tuple(sum(rays[i][j] for i in face) for j in range(3)))
    walls = {}
    for cone in cones:
        for k, opposite in enumerate(cone):
            ab = tuple(sorted(set(cone) - {opposite}))
            walls.setdefault(ab, []).append(opposite)
    basis = [j for j in range(len(rays)) if j not in cones[0]]
    mat = []
    # For the linear objective -t_dd, use v_d t_dd + sum_j v_j t_dj = 0
    # along a nonzero component of v_d, without any floating-point division.
    coord = next(i for i, x in enumerate(rays[d]) if x)
    den = rays[d][coord]
    num = [0] * len(basis)
    for (a, b), (c, e) in walls.items():
        u, v = rays[a], rays[b]
        w = [i + j for i, j in zip(rays[c], rays[e])]
        for i, j in ((0, 1), (0, 2), (1, 2)):
            det = u[i] * v[j] - u[j] * v[i]
            if det:
                break
        require(det != 0, "independent wall rays")
        r = (w[i] * v[j] - w[j] * v[i]) // det
        s = (u[i] * w[j] - u[j] * w[i]) // det
        require([r * h + s * k for h, k in zip(u, v)] == w, "exact integral wall coefficients")
        values = {a: -r, b: -s, c: 1, e: 1}
        row = [values.get(j, 0) for j in basis]
        mat.append(row)
        if d in (a, b):
            vj = rays[b if a == d else a][coord]
            num = [h + vj * coeff for h, coeff in zip(num, row)]
    x, y = audit["primal"], audit["dual"]
    require(len(y) == len(mat) and len(x) == len(basis), "LP dimensions")
    require(all(type(v) is int for v in x + y), "integer witnesses")

    def dot(u, v):
        return sum(i * j for i, j in zip(u, v))

    require(min(dot(r, x) for r in mat) >= 1, "primal feasibility")
    require(min(y) >= 0 and [den * dot(r, y) for r in zip(*mat)] == num, "dual feasibility")
    require(den * sum(y) == dot(num, x) and sum(y) == audit["minimum"] == 100, "LP objective agreement")
    print("Trial 232, divisor 9: integer primal and dual agree at 100.")


def check_claims(rows, part3):
    claim = json.loads((ROOT / "result.json").read_text(encoding="utf-8"))
    require(claim["verdict"] == "partial", "partial status")
    for key in ("B2", "B3"):
        r = rows[key]
        fields = claim["derivative_diagnostics"][key]
        expected = {
            "mass_meV": round(r["m_a_meV"], 1),
            "f_a_GeV": round(r["f_a_GeV"], -5),
            "w_open": round(r["w_open"], 5),
            "QCD_cp_cn_vac": [round(r[s], 5) for s in ("cp_vac", "cn_vac")],
            "ALP1_Cp_Cn_vac": [round(r[s], 5) for s in ("Cp_ALP1_vac", "Cn_ALP1_vac")],
            "vacuum": round(r["g_tot_vac_sq_over_3p6em19"], 3),
            "peak_fixed_ALP1": round(r["g_tot_peak_vac_alp_sq_over_3p6em19"], 3),
            "peak_medium": round(r["g_tot_peak_sq_over_3p6em19"], 3),
            "conservative": round(r["g_tot_worst_medvac_over_3p6em19"], 3),
            "shell_no_np": round(r["L_tot_pns_nonp_over_KSVZ15"], 3),
            "shell_with_np": round(r["L_tot_pns_np_over_KSVZ15"], 3),
        }
        for field, value in expected.items():
            require(fields[field] == value, f"result.json {key} {field}: expected {value}")
        shift = claim["shift_breaking"][key]
        require(shift["L_over_Lnu"] == round(r["SSSW"]["L_over_Lnu"], 2), key + " published shift ratio")
        require(
            shift["endpoint_ratios"] == [round(x, 2) for x in r["SSSW"]["L_over_Lnu_at_f_limit_endpoints"]],
            key + " published shift endpoints",
        )
        require(
            5e7 < r["f_a_GeV"] < 1.1e8 and 53 < r["m_a_meV"] < 126,
            key + " relative to the quoted shift-breaking thresholds",
        )
    lower = part3["benchmarks_below_one"]
    tests = {
        "vacuum": ("g_tot_vac_sq_over_3p6em19", []),
        "conservative": ("g_tot_worst_medvac_over_3p6em19", []),
        "peak_vac_alp": ("g_tot_peak_vac_alp_sq_over_3p6em19", []),
        "peak_medium": ("g_tot_peak_sq_over_3p6em19", [2, 3, 6]),
        "shell_nonp": ("L_tot_pns_nonp_over_KSVZ15", [2, 3, 4, 6]),
        "shell_np": ("L_tot_pns_np_over_KSVZ15", [1, 2, 3, 4, 5, 6]),
        "shell_nonp_vac_alp": ("L_tot_pns_nonp_vac_alp_over_KSVZ15", [2, 3, 4, 6]),
        "shell_np_vac_alp": ("L_tot_pns_np_vac_alp_over_KSVZ15", [1, 2, 3, 4, 6]),
    }
    for test, (column, passed) in tests.items():
        chosen = ["M1-" + k for k in INPUTS if rows[k][column] < 1]
        require(chosen == lower[test] == [f"M1-B{i}" for i in passed], "below one: " + test)
    require(
        lower["SSSW_central"] == [] and all(rows[k]["SSSW"]["L_over_Lnu"] > 1 for k in INPUTS),
        "SSSW central comparison",
    )
    for k in ("B2", "B3"):
        require(rows[k]["Cn_ALP1_vac"] < 0 < rows[k]["Cn_ALP1_peak"], "signed ALP check " + k)


def check_angle_grid(rows):
    """Is the peak classification an artifact of the original tan(beta) step?"""
    changes = {}
    for key in INPUTS:
        fa, w, aq = phase_inputs(key)
        t = angle(w, continuous=True)
        ir = quarks(t)[1]
        q = contract([w * x for x in ir], *PEAK, 1)
        a = contract(ir, *PEAK, 0)
        require(abs(q[0] - q[1]) < 1e-14, key + " continuous isovector zero")
        ratio = M_N**2 / BOUND * (norm2(q) / fa**2 + aq**2 * norm2(a))
        grid = rows[key]["g_tot_peak_sq_over_3p6em19"]
        require((ratio < 1) == (grid < 1), key + " threshold changes with grid")
        changes[key] = abs(ratio - grid)
    largest = max(changes, key=changes.get)
    print(f"Continuous vs grid peak: largest absolute change {changes[largest]:.6g} at {largest}.")
    require(changes[largest] < 0.00017, "reported angle-grid check")


def check_scales(part2, part3):
    """Check the illustrative scales, including the steep E3 exponential."""
    volumes = {8791: 8791**4.7 * 10 ** (-2.1), 10000: 10000**4.7 * 10 ** (-2.1)}
    for n, vol in volumes.items():
        close(part2[f"V_fit_{n}"], vol, f"volume at N={n}")
    for key, mix in zip(INPUTS, part2["axion_benchmarks"]):
        volume = {"B4": volumes[8791], "B5": volumes[10000]}.get(key, 2.5e16)
        ms = 2.435e18 / math.sqrt(4 * math.pi * volume)
        close(mix["volume"], volume, key + " volume")
        close(mix["ms_GeV"], ms, key + " string scale")
        implied = [round((ms / (x * 1e8)) ** 2 / (2 * math.pi), 1) for x in INPUTS[key][:4]]
        require(implied == mix["t_II_implied"], key + " implied t_II")

    def log_ratio(tau):
        return (
            math.log(math.pi * tau / 16)
            + 4 * math.log(2.435e18 / 0.0755)
            - 2 * math.log(2.5e16)
            - 2 * math.pi * tau
        )

    require(abs(log_ratio(part2["tau_E3_equal_QCD"])) < 1e-10, "E3/QCD equality")
    for row in part2["e3_table"]:
        lr = log_ratio(row["tau"])
        require(abs(math.log(row["ratio_to_QCD"]) - lr) < 1e-10, "E3 log ratio")
        require(
            abs(math.log(row["Lambda_E3_4_GeV4"]) - lr - 4 * math.log(0.0755)) < 1e-10, "E3 log amplitude"
        )
    sc = part3["indicative_scales_B2"]
    fa, w, _ = phase_inputs("B2")
    close(sc["omega12_squared_max"], 7.3e-9 * (200 * fa / 5.7e9) ** 2, "kaon estimate")
    close(sc["v_squared_over_ms_squared"], 4 * math.pi * 2.5e16 * (6e7 / 2.435e18) ** 2, "FI estimate")
    close(sc["lambda_for_100_GeV"], 1 / 600000, "Higgs coupling")
    t = angle(w)
    require(
        part3["lepton_mixing_b2"]["delta_mu_max"] == float(f"{(fa / 2e9) ** 2 * (1 + 1 / t**2):.3e}"),
        "lepton estimate",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", nargs="?", type=Path, default=ROOT / "results_data.json")
    args = parser.parse_args()
    data = json.loads(args.data.read_text(encoding="utf-8"))
    part3 = data["part3"]
    phys = part3["SSSW_inputs"]
    require(
        phys["CL_percent"] == 68 and phys["time_s"] == 1 and phys["L_nu_erg_per_s"] == 5.5e52,
        "SSSW stellar normalization",
    )
    require(phys["f_lower_limit_GeV"] == dict(central=1.1e8, plus=4e7, minus=6e7), "SSSW f limit")
    require(phys["m_upper_limit_meV"] == dict(central=53, plus=73, minus=13), "SSSW mass limit")
    settings = part3["conventions"]
    require(tuple(map(tuple, settings["shells"])) == SHELLS, "unchanged shell profile")
    require(settings["rt_uds"] == [-0.2276, 0.229, 0.229], "top-Yukawa inputs")
    refs = [shell_sum(ksvz_vac, j) for j in (0, 1)]
    for j, k in enumerate(("nonp", "np")):
        close(settings["K15_vac_reference_sums"][k], refs[j] / F15**2, "vacuum K15 " + k)
    mixes = {b["label"].split()[0]: b for b in data["part2"]["axion_benchmarks"]}
    rows = {b["label"].replace("M1-B", "B"): b for b in part3["m1_table"]}
    require(list(mixes) == list(INPUTS), "six original benchmarks")
    require(list(rows) == ["KSVZ15", *INPUTS, "M1-Q-only"], "six benchmarks and two controls")
    for key, row in rows.items():
        verify_row(key, row, mixes.get(key), refs)
    check_angle_grid(rows)
    check_scales(data["part2"], part3)
    check_claims(rows, part3)
    if "part1" in data:
        check_lp_certificate(data["part1"]["lp_audit"])
    print("Independent matching, both shell kernels, sensitivity, shift-breaking and claim checks passed.")


if __name__ == "__main__":
    main()
