#!/usr/bin/env python3
"""Fast independent checks of the saved review examples and comparison tables.

Only the Python standard library is used. These checks do not call the
table generator, a scattering solver or an SDP solver. Run without -O.
"""
from fractions import Fraction as Q
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def nonfinite(s):
    raise ValueError(f"Invalid JSON number: {s}")


def read(name):
    return json.loads((HERE / name).read_text(encoding="utf-8"),
                      parse_constant=nonfinite)


def close(a, b, tol=1e-12):
    assert math.isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b)


def lens_inequalities():
    """Rational certificate for the last inequalities in lens_test.md."""
    p = 15
    scale = 10**6
    comb = math.comb
    central = comb(60, 30)
    C = Q(central, 2**60)
    # W^2 = 40000/3. Use integer square roots as directed roundings.
    w2 = Q(40000, 3)
    A_lo = sum(Q(math.isqrt(scale**2*(40000-3*(100+j)**2)), 200*scale)
               * comb(30, 15+j)**2 for j in range(-15, 16))/central
    # Round the denominator of mu's second term upwards.
    f2 = 100**2 + w2/9
    length_hi = Q(math.isqrt(int(scale**2 * f2))+1, scale)
    assert length_hi**2 >= f2
    mu_lo = 100 + w2/(3*length_hi)
    # 3.14 < pi is sufficient.
    B_hi = 1/(Q(314, 100)**2*(4*p-1)) + Q(3, 4)**(2*p)/(3*C)
    spread2_hi = Q(p**2, 4*p-1) + (w2 / 100)**2 * B_hi
    ratio2_hi = spread2_hi/((mu_lo-115)**2 * Q(3, 4) * A_lo)
    assert A_lo > Q("0.498") and mu_lo > Q("141.47") and B_hi < Q("0.00230")
    assert ratio2_hi < Q("0.42")**2
    assert (Q("0.5431")*Q("1.15")+Q("0.15"))**2 < Q("0.60")
    print("Lens: rational comparison gives s_min/s_max < 0.42 < 0.5431.")
    return ratio2_hi


def examples(d, lens_text):
    ratio2_hi = lens_inequalities()
    r = d["lens"]
    assert r["N_p"] == 231 and r["M"] == 115
    assert r["parseval"]["ratio_upper"]**2 <= ratio2_hi
    assert r["F_infinite_control_max_entry_error"] < 1e-12
    close(r["required_ratio_eta_0.60_eps_0.15"], (math.sqrt(.6)-.15)/1.15)
    assert [s["midpoints"] for s in r["quadrature"]] == [1024, 4096, 16384, 65536]
    for sample in r["quadrature"]:
        close(sample["packet_over_normal"], sample["packet_norm"]/sample["normal_norm"])
        shown = (f"| {sample['midpoints']:,} | {sample['normal_norm']:.8f} | "
                 f"{sample['packet_norm']:.8f} | {sample['packet_over_normal']:.8f} |")
        assert shown in lens_text, shown
    close(r["quadrature"][-1]["packet_over_normal"], .00530273, 5e-9)
    # Work in squared order units. The comparison is exact in rationals.
    geom = d["geometry"]
    W2 = Q(40000, 3)
    b = Q("0.1097")
    low, high = W2*(1-b/2)**2, W2*(1+b/2)**2
    assert 109**2 < low < 110**2 and 121**2 < high < 122**2
    assert 115**2 < W2 < 116**2
    assert 1/W2 < Q("0.00866026")**2
    close(geom["W_over_L"]**2, float(W2))
    w = d["wood"]
    assert w["threshold_absolute_orders"] == list(range(110, 122))
    assert w["distinct_thresholds"] == 12 and w["new_propagating_orders_per_side"] == 24
    close(w["tested_width_from_withdrawn_example"], float(b))
    for end, squared in zip(w["endpoints_in_order_units"], [low, high]):
        close(end, math.sqrt(squared))
    close(w["spacing_over_omega_c"], math.sqrt(3)/200)
    close(w["centered_width_supremum"], 2 - 1.15*math.sqrt(3))
    print("Wood: 12 distinct thresholds and 24 new orders per side.")


def comparator(r, na, mode):
    """Closed forms for eta_max=3, n_b=1."""
    d = r - 1 if mode == "sin" else r*na - 1
    return math.sqrt(3)/(2*d) if d > 0 else None


def compare_optional(got, want):
    if want is None:
        assert got is None
    else:
        close(got, want, 5e-15)


def fmt(value):
    return "—" if value is None else f"{value:.6f}"


def comparisons(data, bench, document):
    table = data["comparison_table"]
    assert [r["R"] for r in table] == [
        1, 1.5, 2, 3, 5, 10, 20, 40, 70, 100, 150, 200, 300, 500, 1000]
    for row in table:
        r = row["R"]
        assert not any("comb" in key.lower() or "cascad" in key.lower() for key in row)
        for mode in ("sin", "c"):
            for na, name in ((.5, "NA05"), (.8, "NA08")):
                compare_optional(row[f"SM_{mode}_{name}"], comparator(r, na, mode))
        b = row["SP_2D_fullNA"]
        compare_optional(b, 6/(2*r-5 + math.sqrt((2*r-5)**2-9)) if r > 4 else None)
        oblique = row["SP_1D_oblique"]
        assert (oblique is None) == (r <= 3)  # for the tested list above
        if oblique is not None:
            assert 0 < oblique < 1
            close(oblique*math.sqrt(1 + r**2/3),
                  math.sqrt((2+oblique)**2 - .25) -
                  .5*math.sqrt((2-oblique)**2 - 1))
            # This must be the first crossing of the concave difference.
            slope = (math.sqrt(1+r*r/3)
                     - (2+oblique)/math.sqrt((2+oblique)**2 - .25)
                     - .5*(2-oblique)/math.sqrt((2-oblique)**2 - 1))
            assert slope > 0
        values = [comparator(r, .5, "sin"), comparator(r, .5, "c"),
                  comparator(r, .8, "c"), oblique, b]
        assert f"| {r} | " + " | ".join(map(fmt, values)) + " |" in document
    assert [row["R"] for row in bench["table_1d"]] == [5, 10, 20]
    for row in bench["table_1d"]:
        assert row["SM_NA"] == .5
        for mode in ("sin", "c"):
            close(row[f"SM_{mode}"], comparator(row["R"], .5, mode))
    b3 = data["R100_3d_bulk_estimate_only"]
    close(200*b3, 2/3*(8*(1+b3/2)**3 - (1-b3/2)**3))
    print(f"Shastri: both velocities and both NAs checked in {len(table)} rows.")
    print("Also checked the three 1D benchmark comparisons and pure-spaceplate roots.")


def finite_thickness(data, document):
    # Evaluate the two sides directly, independently of the root routine.
    by_length = {}
    assert len(data["finite_L_tol_eta1"]) == 12
    for r in data["finite_L_tol_eta1"]:
        b, eps, L = r["bw_upper"], r["eps"], r["L_over_lamc"]
        x1, x2 = 1-b/2, 1+b/2
        kl = 2*math.pi*L
        lhs = math.pi/2 * 100*kl*b - 2*x2*math.asin(2*eps)
        rhs = math.pi/4 * kl * (4*x2*x2-x1*x1) + math.pi*(4*x2+x1)
        close(lhs, rhs)
        # The right minus the left side must cross downwards.
        assert math.pi/4*kl*(4*x2+x1) + 1.5*math.pi + math.asin(2*eps) < 50*math.pi*kl
        by_length.setdefault(L, {})[eps] = b
    assert set(by_length) == {10, 50, 200, 1000}
    for L, d in by_length.items():
        assert f"| {L} | {d[0.]:.7f} | {d[.1]:.7f} | {d[.2]:.7f} |" in document
    print("Finite thickness: checked 12 roots against Eq. (16) and the text.")


def bloch_average(document):
    """Check (13) by summing the open orders in each Bloch sector."""
    W, k1, k2 = 12., 1.4, 2.8
    expected = W*(k2*k2-k1*k1)/4
    # Integrate the two outer portions k1 <= |p| < k2 separately.
    new_exact = W/(2*math.pi)*(k2*k2*math.acos(k1/k2)
                               - k1*math.sqrt(k2*k2-k1*k1))
    limit = math.ceil(k2*W/(2*math.pi)+.5)
    estimates = []
    for size in (64, 512, 4096):
        new, old = [], []
        for i in range(size):
            q = (2*(i+.5)/size - 1)*math.pi/W
            for m in range(-limit, limit+1):
                p = abs(q+2*math.pi*m/W)
                if p < k1:
                    old.append(math.sqrt(k2*k2-p*p)-math.sqrt(k1*k1-p*p))
                elif p < k2:
                    new.append(math.sqrt(k2*k2-p*p))
        estimates.append((math.fsum(old)+math.fsum(new))/size)
    assert abs(estimates[-1]-expected) < 1e-6
    assert abs(math.fsum(new)/size-new_exact) < 2e-4
    assert all(f"{a:.6f}" in document for a in estimates)
    assert f"{new_exact:.6f}" in document
    print("Bloch averages:", ", ".join(f"{x:.6f}" for x in estimates),
          f"against {expected:.6f} including {new_exact:.6f} from new orders.")


def latex_number(x):
    m, e = f"{x:.2e}".split("e")
    return rf"{m}\times10^{{{int(e)}}}"


def scattering_checks(data, document):
    for r in data["pec"]:
        close(abs(r["Q_positive"] + r["Q_bdry"] - r["Q"]), r["err"])
        assert r["err"] < 2e-9
    for r in data["rcwa_conv"][:-1]:
        u = latex_number(r["unit_err"]).replace(r"\times", r"\,")
        v = latex_number(r["recip_err"]).replace(r"\times", r"\,")
        shown = (f"| {r['M_f']} | {r['Nz']} | {r['S_err_vs_ref']:#.3g} | "
                 f"${u}$ | ${v}$ |")
        assert shown in document, shown
    t = data["threshold_checks"]
    assert t["paired_determinant_error"] < 1e-10 and t["vacuum_swap_phase_error"] < 1e-10
    for name in ("mixed_block_norm", "old_block_difference", "new_block_hermitian_error"):
        values = [s[name] for s in t["limits"]]
        assert all(b < a for a, b in zip(values, values[1:]))
    sweep = data["2d_lorentz_wood"]
    assert sweep["bnd_over_2pi"] == sweep["NN2_minus_ND1"] + 2*sweep["Np2"]
    assert sweep["Np2"] - sweep["Np1"] == 2*len(sweep["thresholds"])
    for r in sweep["phase_convergence"]:
        shown = (f"| {r['steps_per_interval']} | {r['turns']:.6f} | "
                 f"{r['max_step_rad']:.4f} |")
        assert shown in document, shown
    assert sweep["phase_convergence"][-1]["max_step_rad"] < 1.
    lo, hi = sweep["endpoints"]
    change = (hi["N_minus"] - lo["N_minus"] + hi["theta_over_pi"] - lo["theta_over_pi"])
    close(change, sweep["index_plus_phase_change"])
    assert abs(sweep["d_arg_over_2pi"]-change) < 4e-5
    assert all(r["S_difference_Fro"] < 1e-9 for r in (lo, hi))
    print("Scattering checks passed for the boundary, grid and phase tests.")


def saved_checks(cert, bench, document):
    assert len(cert["flagship_checks"]) == 12
    assert len(cert["vie_conv_chi15"]) == 7
    for row in cert["vie_conv_chi15"]:
        diff = row["P0"]/cert["vie_conv_chi15"][-1]["P0"]-1
        close(row["P0_rel_err_vs_24x6"], diff)
        tag = "reference" if diff == 0 else f"{diff:+.2%}".replace("-", "−")
        grid = rf"{row['ny']}\times{row['nz']}"
        shown = f"| ${grid}$ | {row['P0']:.4f} | {tag} |"
        assert shown in document, shown
    flags = {}
    for row in cert["flagship_checks"]:
        assert row["dim"] == 3 + 4*row["ny"]*row["nz"]
        key = row["R"], row["ny"], row["nz"], row["b"], row["lossy"]
        assert key not in flags
        flags[key] = row
        info = row["scs_info"]
        if row["status"] == "infeasible":
            assert 0 <= info["res_infeas"] < 1e-6
        elif row["status"] == "optimal":
            assert 0 <= info["res_pri"] < 1e-3
        else:
            raise ValueError(f"Check the solver status for {row}")
    for ny, nz in [(10, 2), (12, 2), (10, 3)]:
        a = flags[6, ny, nz, 0., False]
        b = flags[6, ny, nz, .2, False]
        assert [a["status"], b["status"]] == ["optimal", "infeasible"]
        resid = latex_number(b["scs_info"]["res_infeas"])
        quote = chr(96)
        shown = (rf"| ${ny}\times{nz}$ | {quote}optimal{quote} | "
                 f"{quote}infeasible{quote} | ${resid}$ |")
        assert shown in document, shown
    assert flags[6, 12, 2, .1, False]["status"] == "infeasible"
    assert flags[6, 12, 2, .2, True]["status"] == "optimal"
    assert all(flags[1, n, 2, b, False]["status"] == "optimal"
               for n in [8, 10] for b in [0., .2])
    assert [(r["ny"], r["nz"], r["b20"]) for r in bench["conv_2d"]] == [
        (4, 1, "infeasible"), (6, 2, "infeasible"),
        (8, 2, "optimal"), (10, 2, "optimal")]
    print("Checked the stored 7 forward grids, 12 SCS rows and 4-grid control.")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions when running this verification.")
    document = (HERE / "solution.md").read_text(encoding="utf-8")
    assert read("result.json")["id"] == "PC-004714"
    examples(read("review_examples.json"), (HERE / "lens_test.md").read_text(encoding="utf-8"))
    data = read("theorem1_2_results.json")
    bench = read("sdp_benchmarks.json")
    comparisons(data, bench, document)
    finite_thickness(data, document)
    bloch_average(document)
    scattering_checks(data, document)
    saved_checks(read("sdp_certify_results.json"), bench, document)
    print("All checks passed. The solver results remain numerical.")


if __name__ == "__main__":
    main()
