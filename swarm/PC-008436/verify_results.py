"""Independent checks of the saved evidence. Standard library only.

This program neither integrates the Bloch equations nor imports the simulation
code. It uses complex ratios rather than subtracting angles, checks both tables
and refinement diagnostics, and verifies the gap-bound arithmetic in Sec. 2.3.
The argument for the global symmetry obstruction is in Secs. 1–2 of solution.md.
"""
import cmath
from fractions import Fraction as Q
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
NAMES = ("NP", "TP", "TP2")
CUTS = NAMES[1:]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def close(x, y):
    check(math.isclose(x, y, rel_tol=2e-11, abs_tol=2e-14), f"{x} differs from {y}")


def published(x, y):
    # result.json records the original run. Rebuilding the spectra on another
    # platform can change the last digits, particularly in warm-up residuals.
    check(abs(x-y) < 1e-9, f"reported {y} differs from recalculation {x}")


def sqrt_interval(x):
    """Rational enclosure verified by integer square root."""
    scale = 10**16
    j = math.isqrt(int(x * scale**2))
    lo, hi = Q(j, scale), Q(j+1, scale)
    check(0 <= lo and lo*lo <= x <= hi*hi, "sqrt enclosure")
    return lo, hi


def check_gap_arithmetic():
    # The difference has degree <=4 in x and <=2 in delta. An exact 5 by 3
    # interpolation grid therefore verifies the polynomial identity for all x,delta.
    for x in range(5):
        for delta in range(3):
            c, s2 = x-Q(3, 2), Q(27, 4)-delta
            disc = (c*c+s2)**2 - 8*(c**3-3*c*s2) + 18*(c*c+s2) - 27
            check(disc == (delta-9*x-x*x)**2 - 32*x**3, "discriminant identity")

    # t1, |t2|, q, D^2, claimed bound, Delta0^2, claimed trivial bound.
    M2 = 27 * Q("0.0048")**2
    for t, a, q, D2, top, d02, triv in (
        (Q(1), Q(".15"), Q(".08"), Q(".18"), Q(".60832"), Q("1.2")**2, Q(".84115")),
        (Q(".08"), Q(".0048"), Q(".01"), M2*(Q(".8")**2 + Q(".375")**2),
         Q(".0054547"), M2*Q("1.2")**2, Q(".0099766")),
    ):
        lower, upper = sqrt_interval(2*q)
        sq_lower = sqrt_interval(Q(27, 4) - 9*q - 4*q*upper - q*q)[0]
        bound = 2 * min(t*lower, 2*a*sq_lower - sqrt_interval(D2)[1])
        check(bound >= top > 0, "topological gap bound")
        bound0 = 2 * min(2*t, sqrt_interval(d02)[0] - 3*a*sqrt_interval(Q(3))[1])
        check(bound0 >= triv > 0, "trivial gap bound")
    print("Discriminant identity and four positive 2D gap bounds checked.")


def check_endpoints(study, main):
    p = study["parameters"]
    check(p["nk_FHS"] == 66, "static grid in Sec. 3.3")
    check(p["drive"] == "linear y" and p["detection"] == "y", "polarization")
    for name, expected in (("t", .08), ("t_a", .08), ("a0", 5.16), ("gamma", 0),
                           ("lam_R", 0), ("T1_over_T", 1), ("T2_over_T", .25),
                           ("wavelength_um", 6.7), ("E0_MV_cm", 7.18)):
        close(p[name], expected)
    period_fs = p["wavelength_um"] * 1e9 / 299792458
    close(p["T_fs"], period_fs)
    close(p["omega_au"], 2*math.pi*.024188843265857 / period_fs)
    close(p["E0_au"], p["E0_MV_cm"]*1e8 / 5.14220674763e11)
    m = 3*math.sqrt(3)*0.0048
    for key, ratio, so, stem in (("NP", 1.2, .0048, "NP"), ("TP", .8, .0048, "TP"),
                                 ("TP2", 1.2, .008, "TP2_fixed_lv")):
        info = study["endpoints"][key]
        lv = ratio*m
        close(lv, info["lam_v"])
        close(so, info["lam_so"])
        small = lv - 3*math.sqrt(3)*so
        gap = 2*abs(small)
        close(gap, info["K_gap_au"])
        close(gap*27.211386245988, info["K_gap_eV"])
        close(small, info["valley_masses_up_au"][0])
        close(lv + 3*math.sqrt(3)*so, info["valley_masses_up_au"][1])
        inv = int(small < 0)
        check(inv == info["z2"], "Z2 index")
        for spin, chern, suffix in (("up", -inv, "_info"), ("dn", inv, "_dn_info")):
            z = info[spin]
            check(main[stem+suffix] == z, f"{key} {spin} FHS data")
            close(z["eg_direct_min"], gap)
            close(z["eg_indirect"], gap)
            close(z["chern_fhs"], chern)
            check(z["chern_int"] == chern, f"{key} {spin} Chern number")
    print("Valley gaps, masses and FHS indices agree at NP, TP and TP2.")


def check_other_examples(data, spot):
    """Test the separate same-phase identity and the drive changes in item 3."""
    rm = data["exp1_rice_mele"]
    h = data["exp2_haldane"]
    km = data["exp3_kanemele_qian"]
    spectra = [rm["cw_endpoints"]]
    for sector in ("top_C", "triv_C0"):
        spectra.extend(h[sector][name] for name in ("lin_x", "lin_y"))
    spectra.append(h["top_C"]["ellip_y"])
    spectra.extend(km[name] for name in ("km_TP_inv_cw", "km_NP_inv_cw", "km_TP_ellip_inv_cw"))
    for rows in spectra:
        threshold = 1e-8 * max(r["amp_a"] for r in rows)
        for r in rows:
            if r["amp_a"] > threshold:
                ratio = cmath.rect(1, r["phi_b"]-r["phi_a"])
                error = abs(cmath.phase(ratio * (-1)**(r["n"]+1)))
                close(error, r["err_from_inv_shift"])
                check(error < 1e-8, "CW symmetry residual in Sec. 3.1")
    for r in h["top_C"]["loop_trace"]:
        check(r["chern_int"] == -1 and r["eg_direct_min"] >= .60832, "Haldane path")
    check(h["triv_C0"]["chern_values_seen"] == [0], "trivial detour")
    drive = spot["km_3d_nk_convergence"]
    weak, base, ellip = (drive[name]["96"] for name in
                         ("E0=1.5,eps=0", "E0=7.18,eps=0", "E0=7.18,eps=0.6"))
    for a, b, expected in ((weak, base, (1.54, -.40)), (base, ellip, (1.94, -1.32))):
        for k, val in zip(("p2-1", "p4-3"), expected):
            check(round(cmath.phase(cmath.rect(1, b[k]-a[k])), 2) == val, "drive shift")
    print("Same-phase CW residuals and the four quoted drive changes checked.")


def fields(record):
    out = {k: [complex(*pair) for pair in record["E_y"][k]] for k in NAMES}
    check(all(len(z) == 12 for z in out.values()), "expected twelve harmonics")
    check(all(cmath.isfinite(z) and z != 0 for arr in out.values() for z in arr),
          "undefined phase")
    return out


def ratios(z, target):
    return [a/b for a, b in zip(z[target], z["NP"])]


def check_change(item, source, dest):
    # The argument of the ratio of ratios is the signed circular change.
    a = source[tuple(item["from"])]
    b = dest[tuple(item["to"])]
    for k in CUTS:
        peak = max(abs(cmath.phase(x/y)) for x, y in zip(ratios(a, k), ratios(b, k)))
        close(item["max_change_rad"][k], peak)
    rel = max(abs(x/y - 1) for k in NAMES for x, y in zip(a[k], b[k]))
    close(item["max_relative_field_change"], rel)


def run_id(r):
    return r["nk"], r["steps_per_cycle"]


def formatted_change(value):
    if value >= 1e-3:
        return f"{value:.3g}"
    mantissa, power = f"{value:.2e}".split("e")
    return rf"${mantissa}\times10^{{{int(power)}}}$"


def check_data(study, main, text, summary):
    p = study["parameters"]
    check(p == main["true_inversion_settings"], "inconsistent inversion settings")
    mesh = {run_id(r): fields(r) for r in study["periodic_runs"]}
    direct = {run_id(r): fields(r) for r in study["direct_runs"]}
    check(len(mesh) == len(study["periodic_runs"]), "duplicate grid")
    check(len(direct) == len(study["direct_runs"]), "duplicate warm-up run")
    check(all(r["warmup_cycles"] is None for r in study["periodic_runs"]), "periodic solve")
    check(all(r["warmup_cycles"] == 22 for r in study["direct_runs"]), "warm-up cycles")
    check({(54, 280), (96, 280), (144, 200)} <= set(direct), "missing direct runs")
    # The positive-potential spectra from the original partner tests also
    # anchor two of the three direct fields on the original coarse grid.
    for name in ("NP", "TP"):
        rows = main[f"km_{name}_inv_cw"]
        for z, row in zip(direct[54, 280][name], rows):
            original = cmath.rect(row["amp_a"], row["phi_a"])
            check(abs(z/original - 1) < 1e-7, "different coarse-grid baseline")
    check(all((n, s) in mesh for n in (96, 120, 144) for s in (200, 280)),
          "missing review grid")
    # The comparisons must cover every successive pair, not just small changes.
    expected = {
        "grid_comparisons": len(mesh)-len({s for n, s in mesh}),
        "time_comparisons": len(mesh)-len({n for n, s in mesh}),
        "warmup_vs_periodic": len(direct),
    }
    for key, src in (("grid_comparisons", mesh), ("time_comparisons", mesh),
                     ("warmup_vs_periodic", direct)):
        check(len(study[key]) == len({tuple(c["to"]) for c in study[key]}) == expected[key],
              "missing or duplicate " + key)
        for item in study[key]:
            check_change(item, src, mesh)
            a, b = item["from"], item["to"]
            if key == "grid_comparisons":
                check(a[0] < b[0] and a[1] == b[1], "changed time step in k test")
                check(not any(a[0] < n < b[0] and s == a[1] for n, s in mesh), "skipped mesh")
            elif key == "time_comparisons":
                check(a[0] == b[0] and a[1] < b[1], "changed k grid in time test")
                check(not any(a[1] < s < b[1] and n == a[0] for n, s in mesh), "skipped time step")
            else:
                check(a == b and max(item["max_change_rad"].values()) < 1e-7, "warm-up check")
    key = (p["nk_table"], p["steps_per_cycle"])
    spectra = mesh[key]
    reply = (ROOT / "RESPONSE.md").read_text(encoding="utf-8")
    check(f"{key[0]} × {key[0]} mesh with {key[1]} steps" in reply, "reply resolution")
    for k in CUTS:
        z = ratios(spectra, k)
        angles = [cmath.phase(z[i]) for i in (9, 11)]
        offsets = [abs(cmath.phase(-z[i])) for i in (9, 11)]
        check(f"{angles[0]:+.3f} and {angles[1]:+.3f} rad" in reply, "reply shifts")
        check(f"{offsets[0]:.3f} and {offsets[1]:.3f} rad" in reply, "reply distances")
    for j in (9, 11):
        a, b, c = [cmath.phase(ratios(mesh[n, 200], "TP")[j]) for n in (96, 120, 144)]
        check(f"{a:+.2f}, {b:+.2f} and {c:+.2f} rad" in reply, "review grid sequence")
    tp2 = ratios(mesh[144, 200], "TP2")
    check(f"{cmath.phase(tp2[9]):+.2f} and {cmath.phase(tp2[11]):+.2f} rad" in reply,
          "review fixed-potential values")
    check((summary["nk_per_direction"], summary["steps_per_cycle"]) == key,
          "result.json reference resolution")
    check(summary["highlighted_orders"] == [10, 12], "reviewed orders")
    for axis in ("grid", "time"):
        last = summary[f"last_{axis}_check"]
        check(tuple(last["to"]) == key, f"result.json {axis} resolution")
        actual = next(item for item in study[f"{axis}_comparisons"] if tuple(item["to"]) == key)
        check(actual["from"] == last["from"], f"result.json {axis} comparison")
        for k in CUTS:
            published(actual["max_change_rad"][k], last["max_change_rad"][k])
        published(actual["max_relative_field_change"], last["max_relative_field_change"])
    warm = max(max(r["max_change_rad"].values()) for r in study["warmup_vs_periodic"])
    published(warm, summary["max_warmup_vs_periodic_shift_change_rad"])
    rows = [main["true_inversion_NP_to_TP_cw"], main["true_inversion_fixed_lam_v"]]
    check(all(len(table) == 12 for table in rows), "missing table rows")
    for n in range(1, 13):
        line = f"| {n} |"
        for target, col, field in zip(CUTS, rows, ("dphi_TP_minus_NP", "dphi")):
            row = col[n-1]
            check(row["n"] == n, "order mismatch")
            z = ratios(spectra, target)[n-1]
            phi = cmath.phase(z)
            d, d1 = abs(cmath.phase((-1)**n*z)), abs(cmath.phase((-1)**(n+1)*z))
            close(row[field], phi)
            close(row["amp_NP"], abs(spectra["NP"][n-1]))
            close(row["amp_"+target], abs(spectra[target][n-1]))
            close(row["dist_from_n_pi"], d)
            close(row["dist_from_np1_pi"], d1)
            check(d1 < d, f"{target} n={n} outside the reported pattern")
            if n in (10, 12):
                ix = summary["highlighted_orders"].index(n)
                label = "NP_to_TP" if target == "TP" else "NP_to_TP2_fixed_lambda_v"
                published(phi, summary["phase_shifts_rad"][label][ix])
                published(d1, summary["circular_distances_from_n_plus_1_pi_rad"][label][ix])
                check(f"{phi:+.3f}" in text.split("## 2.")[0], "missing Main Result value")
            line += f" {phi:+.3f} | {d:.3f} | {d1:.3f} |"
        check(line in text, "solution.md is missing " + line)
    sizes = {tuple(c["to"]): c for c in study["grid_comparisons"]}
    for (nk, spc), z in mesh.items():
        vals = [cmath.phase(ratios(z, k)[n-1]) for k in CUTS for n in (10, 12)]
        line = f"| {spc} | {nk} | " + " | ".join(f"{x:+.4f}" for x in vals) + " |"
        change = sizes.get((nk, spc))
        for k in CUTS:
            value = formatted_change(change["max_change_rad"][k]) if change else "—"
            line += f" {value} |"
        check(line in text, "missing convergence entry " + line)
    for k in NAMES:
        lo, hi = mesh[54, 280][k], mesh[336, 280][k]
        differences = [abs(cmath.phase(lo[j]/hi[j])) for j in (9, 11)]
        phrase = f"{differences[0]:.3f} and {differences[1]:.3f} rad at {k}"
        check(phrase in text, "endpoint phase comparison: " + phrase)
    print(f"Checked {len(mesh)} periodic meshes, {len(direct)} direct runs and all reported comparisons.")
    print(f"Verified all 24 phase shifts, 48 distances and endpoint amplitudes at {key}.")
    for k in CUTS:
        r = ratios(spectra, k)
        print(f"NP -> {k}: orders 10 and 12 = {cmath.phase(r[9]):+.6f}, {cmath.phase(r[11]):+.6f} rad")


def main():
    def load(name):
        return json.loads((ROOT / name).read_text(encoding="utf-8"))
    study = load("km_convergence.json")
    data = load("results_data.json")
    km = data["exp3_kanemele_qian"]
    check_gap_arithmetic()
    check_endpoints(study, km)
    check_other_examples(data, load("convergence_spotcheck.json"))
    check_data(study, km, (ROOT / "solution.md").read_text(encoding="utf-8"),
               load("result.json")["band_inversion_check"])


if __name__ == "__main__":
    main()
