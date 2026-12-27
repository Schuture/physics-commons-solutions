#!/usr/bin/env python3
"""Fast independent checks of all saved analytical bounds, exhibited devices,
review examples, SDP outputs, and metadata alignment for PC-004714.

Uses only the Python standard library. Does not call the table generator,
a scattering solver, or an SDP solver. Run without -O.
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


def close(a, b, tol=1e-10):
    assert math.isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b)


def lens_inequalities():
    """Rational certificate for the last inequalities in lens_test.md."""
    p = 15
    scale = 10**6
    comb = math.comb
    central = comb(60, 30)
    C = Q(central, 2**60)
    w2 = Q(40000, 3)
    A_lo = sum(Q(math.isqrt(scale**2 * (40000 - 3 * (100 + j)**2)), 200 * scale)
               * comb(30, 15 + j)**2 for j in range(-15, 16)) / central
    f2 = 100**2 + w2 / 9
    length_hi = Q(math.isqrt(int(scale**2 * f2)) + 1, scale)
    assert length_hi**2 >= f2
    mu_lo = 100 + w2 / (3 * length_hi)
    B_hi = 1 / (Q(314, 100)**2 * (4 * p - 1)) + Q(3, 4)**(2 * p) / (3 * C)
    spread2_hi = Q(p**2, 4 * p - 1) + (w2 / 100)**2 * B_hi
    ratio2_hi = spread2_hi / ((mu_lo - 115)**2 * Q(3, 4) * A_lo)
    assert A_lo > Q("0.498") and mu_lo > Q("141.47") and B_hi < Q("0.00230")
    assert ratio2_hi < Q("0.42")**2
    assert (Q("0.5431") * Q("1.15") + Q("0.15"))**2 < Q("0.60")
    print("Lens: rational comparison gives s_min/s_max < 0.42 < 0.5431.")
    return ratio2_hi


def examples(d, lens_text):
    ratio2_hi = lens_inequalities()
    r = d["lens"]
    assert r["N_p"] == 231 and r["M"] == 115
    assert r["parseval"]["ratio_upper"]**2 <= ratio2_hi
    assert r["F_infinite_control_max_entry_error"] < 1e-12
    close(r["required_ratio_eta_0.60_eps_0.15"], (math.sqrt(.6) - .15) / 1.15, 1e-12)
    assert [s["midpoints"] for s in r["quadrature"]] == [1024, 4096, 16384, 65536]
    for sample in r["quadrature"]:
        close(sample["packet_over_normal"], sample["packet_norm"] / sample["normal_norm"], 1e-12)
        shown = (f"| {sample['midpoints']:,} | {sample['normal_norm']:.8f} | "
                 f"{sample['packet_norm']:.8f} | {sample['packet_over_normal']:.8f} |")
        assert shown in lens_text, shown
    close(r["quadrature"][-1]["packet_over_normal"], .00530273, 5e-9)

    geom = d["geometry"]
    W2 = Q(40000, 3)
    b = Q("0.1097")
    low, high = W2 * (1 - b / 2)**2, W2 * (1 + b / 2)**2
    assert 109**2 < low < 110**2 and 121**2 < high < 122**2
    assert 115**2 < W2 < 116**2
    assert 1 / W2 < Q("0.00866026")**2
    close(geom["W_over_L"]**2, float(W2), 1e-12)
    w = d["wood"]
    assert w["threshold_absolute_orders"] == list(range(110, 122))
    assert w["distinct_thresholds"] == 12 and w["new_propagating_orders_per_side"] == 24
    close(w["tested_width_from_withdrawn_example"], float(b), 1e-12)
    for end, squared in zip(w["endpoints_in_order_units"], [low, high]):
        close(end, math.sqrt(squared), 1e-12)
    close(w["spacing_over_omega_c"], math.sqrt(3) / 200, 1e-12)
    close(w["centered_width_supremum"], 2 - 1.15 * math.sqrt(3), 1e-12)
    print("Wood: 12 distinct thresholds and 24 new orders per side.")


def comparator(r, na, mode):
    """Closed forms of Shastri et al. for eta_max=3, n_b=1."""
    d = r - 1 if mode == "sin" else r * na - 1
    return math.sqrt(3) / (2 * d) if d > 0 else None


def compare_optional(got, want, tol=1e-9):
    if want is None:
        assert got is None, (got, want)
    else:
        assert got is not None, (got, want)
        close(got, want, tol)


def fmt(value):
    return "—" if value is None else f"{value:.6f}"


def antideriv_sqrt(h, p):
    if h <= 0.0:
        return 0.0
    p = max(-h, min(h, p))
    return 0.5 * (p * math.sqrt(max(0.0, h * h - p * p)) + h * h * math.asin(p / h))


def int_sqrt_k2_minus_q2(q, k1, k2):
    def F(k):
        s = math.sqrt(max(0.0, k * k - q * q))
        return 0.5 * (k * s - (q * q * math.log(k + s) if q > 0 else 0.0))
    return F(k2) - F(k1)


def thm1_thick_residual_16c(b, R, NA, nmax=2.0, nmin=1.0):
    """Exact Eq. (16c) residual LHS - RHS for 1D / deep sub-lambda."""
    xm, xp = 1.0 - 0.5 * b, 1.0 + 0.5 * b
    lhs = R * NA * xm * math.log(
        (xp + math.sqrt(xp * xp - (NA * xm)**2)) / (xm * (1.0 + math.sqrt(1.0 - NA * NA)))
    )
    rhs = (math.sqrt(max(0.0, (nmax * xp)**2 - (NA * xm)**2))
           - math.sqrt(max(0.0, nmin * nmin - NA * NA)) * xm)
    return lhs - rhs


def thm1_finite_eval(b, qa, R, NA, L_over_lamc, W_over_lamc=0.0,
                     nmax=2.0, nmin=1.0, eta=1.0, eps=0.0, use_1d_dir=False):
    """Independent standard-library evaluation of LHS - RHS in Theorem 1 (Eq. 16)."""
    k1, k2 = 1.0 - 0.5 * b, 1.0 + 0.5 * b
    qb = k1 * NA
    assert 0.0 <= qa < qb
    delta_phi = math.asin(eps / (math.sqrt(eta) - eps)) if eps > 0 else 0.0
    L = 2.0 * math.pi * L_over_lamc
    W = 2.0 * math.pi * W_over_lamc
    lhs = 2.0 * R * L * (int_sqrt_k2_minus_q2(qa, k1, k2) - int_sqrt_k2_minus_q2(qb, k1, k2)) - 4.0 * delta_phi * b
    if use_1d_dir and W_over_lamc == 0.0:
        rhs_spec = 2.0 * L * (
            (antideriv_sqrt(nmax * k2, qb) - antideriv_sqrt(nmax * k2, qa))
            - (antideriv_sqrt(nmin * k1, qb) - antideriv_sqrt(nmin * k1, qa))
        ) + 6.0 * math.pi * (qb - qa)
    else:
        def box_int(h, neumann):
            if h <= 0:
                return 0.0
            ms = [0] if W == 0 else range(
                int(math.floor((-h - qb) * W / (2 * math.pi))) - 1,
                int(math.ceil((h - qa) * W / (2 * math.pi))) + 2,
            )
            tot = 0.0
            for m in ms:
                sh = 0.0 if W == 0 else 2.0 * math.pi * m / W
                a, bb = max(-h, qa + sh), min(h, qb + sh)
                if bb <= a:
                    continue
                if neumann:
                    tot += (L / math.pi) * (antideriv_sqrt(h, bb) - antideriv_sqrt(h, a)) + (bb - a)
                elif h > math.pi / L:
                    he = math.sqrt(h * h - (math.pi / L)**2)
                    a2, b2 = max(-he, a), min(he, bb)
                    if b2 > a2:
                        tot += (L / math.pi) * (antideriv_sqrt(h, b2) - antideriv_sqrt(h, a2)) - (b2 - a2)
            return tot
        rhs_spec = 2.0 * math.pi * (box_int(nmax * k2, True) - box_int(nmin * k1, False) + 2.0 * (qb - qa))
    bdry = 2.0 * math.sqrt(1.0 - eta) * (qb - qa) * math.log((k2 * (k1 + qb)) / (k1 * (k2 + qb)))
    return lhs - rhs_spec - bdry


def comparisons(data, bench, document):
    table = data["comparison_table"]
    assert "R100_3d_bulk_estimate_only" not in data
    assert [r["R"] for r in table] == [
        1, 1.5, 2, 3, 5, 10, 20, 40, 70, 100, 150, 200, 300, 500, 1000]
    for row in table:
        r = row["R"]
        assert not any("comb" in key.lower() or "cascad" in key.lower() or "3d" in key.lower() for key in row)
        for mode in ("sin", "c"):
            for na, name in ((.5, "NA05"), (.8, "NA08")):
                compare_optional(row[f"SM_{mode}_{name}"], comparator(r, na, mode), 5e-14)
        # Independently check Eq. (16c) roots for NA=0.5 and NA=0.8!
        for na, key in ((.5, "Thm1_NA05_subW"), (.8, "Thm1_NA08_subW")):
            b = row[key]
            if b is not None:
                res = thm1_thick_residual_16c(b, r, na)
                assert abs(res) < 1e-10, (r, na, b, res)
                assert thm1_thick_residual_16c(b * 1.0001, r, na) > 0.0
                assert thm1_thick_residual_16c(b * 0.9999, r, na) < 0.0
        # Check W = 0.60 lambda_c non-diffracting condition whenever finite
        b_w6 = row["Thm1_NA05_W060"]
        if b_w6 is not None:
            assert 0.60 * (1.0 + 0.5 * b_w6) * 1.5 <= 1.0 + 1e-12
        values = [row["SM_sin_NA05"], row["SM_c_NA05"], row["Thm1_NA05_subW"],
                  row["Thm1_NA05_W060"], row["SM_c_NA08"], row["Thm1_NA08_subW"]]
        line = f"| {r} | " + " | ".join(map(fmt, values)) + " |"
        assert line in document, line
    assert [row["R"] for row in bench["table_1d"]] == [5, 10, 20]
    for row in bench["table_1d"]:
        assert row["SM_NA"] == .5
        for mode in ("sin", "c"):
            close(row[f"SM_{mode}"], comparator(row["R"], .5, mode), 1e-13)
    print(f"Comparisons: checked all {len(table)} rows of Shastri et al. and Theorem 1 (NA < 1).")


def finite_thickness(data, document):
    rows = data["finite_L_tol_R100"]
    assert len(rows) == 16
    by_L = {}
    for r in rows:
        L, na, eta, eps = r["L_over_lamc"], r["NA"], r["eta"], r["eps"]
        b2 = r["bw_upper_2d_box"]
        b1 = r["bw_upper_1d_dir"]
        assert 0 < b1 <= b2 < 0.05
        # Verify independently that slightly above b2 there exists qa making Eq. (16) positive,
        # and at 0.999*b2 it is <= 0 across a dense qa grid!
        f_grid = [i / 200.0 for i in range(200)] + [0.999, 0.9999]
        qb_hi = (1.0 - 0.5 * (b2 * 1.001)) * na
        ex_hi = max(thm1_finite_eval(b2 * 1.001, f * qb_hi, 100.0, na, L, 0.0, 2.0, 1.0, eta, eps, False)
                    for f in f_grid)
        assert ex_hi > 0.0, (r, ex_hi)
        qb_lo = (1.0 - 0.5 * (b2 * 0.999)) * na
        ex_lo = max(thm1_finite_eval(b2 * 0.999, f * qb_lo, 100.0, na, L, 0.0, 2.0, 1.0, eta, eps, False)
                    for f in f_grid)
        assert ex_lo <= 0.0, (r, ex_lo)
        by_L.setdefault(L, {})[(na, eta, eps)] = b2
    assert set(by_L) == {10, 50, 200, 1000}
    for L in (10, 50, 200, 1000):
        d = by_L[L]
        line = (f"| {L} | {d[(0.5, 1.0, 0.0)]:.6f} | {d[(0.5, 0.7, 0.15)]:.6f} | "
                f"{d[(0.8, 1.0, 0.0)]:.6f} | {d[(0.8, 0.7, 0.15)]:.6f} |")
        assert line in document, line
    print("Finite thickness & tolerance: independently checked 16 Theorem 1 roots at R=100.")


def exhibited_device_checks(dev, document):
    assert len(dev["devices_1d"]) == 3 and len(dev["devices_2d"]) == 3
    for d in dev["devices_1d"]:
        assert d["eps_achieved"] < d["sqrt_eta_over_2"]
        assert (d["eps_explicit_midpoint"] + d["lipschitz_margin_eps"]) < math.sqrt(d["eta_achieved"] - d["lipschitz_margin_eta"]) / 2.0
        assert d["max_unitarity_err"] < 1e-12
        assert d["theorem1_excess_at_b_achieved"] <= 0.0
        assert d["b_achieved"] > 0.0
        b_max = d["theorem1_b_max_1d"]
        if b_max is not None:
            assert d["b_achieved"] < b_max < 0.25
            qb = (1.0 - 0.5 * b_max * 1.001) * d["NA"]
            ex = max(thm1_finite_eval(b_max * 1.001, f * qb, d["R"], d["NA"], d["L_over_lamc"],
                                      0.0, 2.0, 1.0, d["eta_achieved"], d["eps_achieved"], True)
                     for f in [i / 200.0 for i in range(200)])
            assert ex > 0.0
    for d in dev["devices_2d"]:
        assert d["eps_achieved"] < d["sqrt_eta_over_2"]
        assert (d["eps_explicit_midpoint"] + d["lipschitz_margin_eps"]) < math.sqrt(d["eta_achieved"] - d["lipschitz_margin_eta"]) / 2.0
        assert d["max_unitarity_err"] < 1e-8 and d["reciprocity_err"] < 1e-8
        rc = d["rcwa_convergence"]
        assert rc["M4_vs_M12"] < rc["M2_vs_M12"] < rc["M1_vs_M12"]
        assert rc["M8_vs_M12"] < 1e-7 and rc["max_5pt_M8_vs_M12"] < 1e-7
        assert d["diff_vs_1d_y_average"] > 0.10
        lam2 = 1.0 / (1.0 + 0.5 * d["b_achieved"])
        assert d["W_over_lamc"] <= lam2 / (1.0 + d["NA"])
        if d["name"] in ("2D-0", "2D-A"):
            assert d["W_over_lamc"] > lam2 / (2.0 + d["NA"])
            p2 = d["full_stack_p2_fem_check"]
            assert len(p2) == 3
            assert p2[1]["t_RL_err"] / p2[2]["t_RL_err"] > 12.0 and p2[2]["t_RL_err"] < 2e-3
        else:
            assert d["W_over_lamc"] <= lam2 / (2.0 + d["NA"])
        assert d["theorem1_excess_at_b_achieved"] <= 0.0
        b_max = d["theorem1_b_max_2d"]
        if b_max is not None:
            assert d["b_achieved"] < b_max < 0.25
            qb = (1.0 - 0.5 * b_max * 1.001) * d["NA"]
            ex = max(thm1_finite_eval(b_max * 1.001, f * qb, d["R"], d["NA"], d["L_over_lamc"],
                                      d["W_over_lamc"], 2.0, 1.0, d["eta_achieved"], d["eps_achieved"], False)
                     for f in [i / 200.0 for i in range(200)])
            assert ex > 0.0
    for name in ("1D-0", "1D-A", "1D-B", "2D-0", "2D-A", "2D-B"):
        assert f"| {name} |" in document
    assert "0.201962" in document and "0.205622" in document
    print("Exhibited devices: checked 3 1D and 3 2D passive dielectric spaceplates + full-stack P2-FEM checks.")


def device_certificate_checks(cert_dev, dev, document):
    assert cert_dev["precision_bits"] == 128
    devs = cert_dev["devices_1d_certified"]
    assert len(devs) == 3
    by_name = {d["name"]: d for d in dev["devices_1d"]}
    for c in devs:
        d = by_name[c["name"]]
        assert c["eta_cert_den"] == 1000000 and c["eps_cert_den"] == 1000000
        assert 4 * c["eps_cert_num"] ** 2 < c["eta_cert_num"] * 1000000
        # Certified continuum bounds must be strictly conservative relative to discrete grid values
        assert 0.9 < c["eta_cert"] <= d["eta_achieved"]
        assert d["eps_achieved"] <= c["eps_cert"] < 0.10
        assert f"{c['eta_cert']:.6f}" in document and f"{c['eps_cert']:.6f}" in document
    t1 = cert_dev["theorem1_1d_B_certified"]
    assert t1["device"] == "1D-B"
    c1 = t1["cutoff_1d_dirichlet"]
    c2 = t1["cutoff_2d_periodic_box"]
    cok = t1["consistency_at_achieved_b"]
    assert c1["violated"] and c1["lhs_minus_rhs_lo"] > 0.0 and c1["b_test"] <= 0.23
    assert c2["violated"] and c2["lhs_minus_rhs_lo"] > 0.0 and c2["b_test"] <= 0.235
    assert (not cok["violated"]) and cok["lhs_minus_rhs_hi"] < 0.0
    sec = cert_dev["section62_thick_R100_certified"]
    assert (not sec["NA_0.5_bracket"][0]["violated"]) and sec["NA_0.5_bracket"][1]["violated"]
    assert (not sec["NA_0.8_bracket"][0]["violated"]) and sec["NA_0.8_bracket"][1]["violated"]
    assert (not sec["NA_0.5_W0.60_bracket"][0]["violated"]) and sec["NA_0.5_W0.60_bracket"][1]["violated"]
    assert sec["NA_0.8_strictly_below_SM_u1"] is True
    fl = cert_dev["section62_finite_L10_R100_certified"]
    assert fl["NA_0.5_eta0.70_eps0.15"]["violated"] and fl["NA_0.5_eta0.70_eps0.15"]["b_test"] <= 0.023564
    assert fl["NA_0.8_eta0.70_eps0.15"]["violated"] and fl["NA_0.8_eta0.70_eps0.15"]["b_test"] <= 0.011243
    assert "device_certificate.py" in document and "0.235" in document
    print("Continuum certificate: checked 128-bit Taylor-model bounds, Theorem 1 on 1D-B, and all Section 6.2 headline certificates.")


def latex_number(x):
    m, e = f"{x:.2e}".split("e")
    return rf"{m}\times10^{{{int(e)}}}"


def scattering_checks(data, document):
    for r in data["pec"]:
        close(abs(r["Q_positive"] + r["Q_bdry"] - r["Q"]), r["err"], 1e-12)
        assert r["err"] < 2e-9
    for key in ("positive_eps", "negative_eps"):
        rows = data["spacetime_identity"][key]
        assert len(rows) >= 4
        assert all(r["cTrQ_minus_TrY_minus_bdry"] > 0.5 for r in rows)
    eq_rows = data["spacetime_exact_equalities"]
    assert len(eq_rows) == 3
    for r in eq_rows:
        assert max(r["err_A11"], r["err_Q"], r["err_Y"], r["err_Eq11"], r["err_beta05"]) < 1e-6
    p1 = data["proposition1_A8_check"]
    assert abs(p1["a0_residual"]) < 1e-11 and p1["lhs_slope"] < -1.0 and p1["abs_err"] < 1e-7
    assert p1["grad_term"] < 0.0 and p1["disp_term"] < 0.0 and p1["evan_term"] < 0.0
    assert len(data["grazing_vanishing"]) == 5
    for r in data["grazing_vanishing"]:
        ns = r["t_col_norms"]
        assert all(b < a for a, b in zip(ns, ns[1:])) and ns[-1] < ns[0] / 10.0
    for r in data["rcwa_conv"][:-1]:
        u = latex_number(r["unit_err"]).replace(r"\times", r"\,")
        v = latex_number(r["recip_err"]).replace(r"\times", r"\,")
        shown = f"| {r['M_f']} | {r['Nz']} | {r['S_err_vs_ref']:#.3g} | ${u}$ | ${v}$ |"
        assert shown in document, shown
    t = data["threshold_checks"]
    assert t["paired_determinant_error"] < 1e-10 and t["vacuum_swap_phase_error"] < 1e-10
    for name in ("mixed_block_norm", "old_block_difference", "new_block_hermitian_error"):
        values = [s[name] for s in t["limits"]]
        assert all(b < a for a, b in zip(values, values[1:]))
    sweep = data["2d_lorentz_wood"]
    assert sweep["bnd_over_2pi"] == sweep["NN2_minus_ND1"] + 2 * sweep["Np2"]
    assert sweep["Np2"] - sweep["Np1"] == 2 * len(sweep["thresholds"])
    for r in sweep["phase_convergence"]:
        shown = f"| {r['steps_per_interval']} | {r['turns']:.6f} | {r['max_step_rad']:.4f} |"
        assert shown in document, shown
    assert sweep["phase_convergence"][-1]["max_step_rad"] < 1.
    lo, hi = sweep["endpoints"]
    change = hi["N_minus"] - lo["N_minus"] + hi["theta_over_pi"] - lo["theta_over_pi"]
    close(change, sweep["index_plus_phase_change"], 1e-12)
    assert abs(sweep["d_arg_over_2pi"] - change) < 4e-5
    assert all(r["S_difference_Fro"] < 1e-9 for r in (lo, hi))
    print("Scattering checks passed for boundary, space-time identity, grazing, RCWA, and phase tests.")


def saved_checks(cert, bench, document):
    assert len(cert["flagship_checks"]) == 12
    assert len(cert["vie_conv_chi15"]) == 7
    for row in cert["vie_conv_chi15"]:
        diff = row["P0"] / cert["vie_conv_chi15"][-1]["P0"] - 1
        close(row["P0_rel_err_vs_24x6"], diff, 1e-12)
        tag = "reference" if diff == 0 else f"{diff:+.2%}".replace("-", "−")
        grid = rf"{row['ny']}\times{row['nz']}"
        shown = f"| ${grid}$ | {row['P0']:.4f} | {tag} |"
        assert shown in document, shown
    flags = {}
    for row in cert["flagship_checks"]:
        assert row["dim"] == 3 + 4 * row["ny"] * row["nz"]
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
        shown = rf"| ${ny}\times{nz}$ | {quote}optimal{quote} | {quote}infeasible{quote} | ${resid}$ |"
        assert shown in document, shown
    assert flags[6, 12, 2, .1, False]["status"] == "infeasible"
    assert flags[6, 12, 2, .2, True]["status"] == "optimal"
    assert all(flags[1, n, 2, b, False]["status"] == "optimal" for n in [8, 10] for b in [0., .2])
    assert [(r["ny"], r["nz"], r["b20"]) for r in bench["conv_2d"]] == [
        (4, 1, "infeasible"), (6, 2, "infeasible"),
        (8, 2, "optimal"), (10, 2, "optimal")]
    print("Checked the stored 7 forward grids, 12 SCS rows, and 4-grid control.")


def metadata_alignment_checks():
    assert not (HERE / "result.draft.json").exists(), "Stale result.draft.json must be removed"
    res = read("result.json")
    assert res["id"] == "PC-004714" and res["claim_type"] == "partial result"
    res_text = (HERE / "result.json").read_text(encoding="utf-8")
    issue_text = (HERE / "ISSUE.md").read_text(encoding="utf-8")
    readme_text = (HERE / "README.md").read_text(encoding="utf-8")
    resp_text = (HERE / "RESPONSE.md").read_text(encoding="utf-8")
    # Ensure dropped Round-0 / Round-1 claims do not appear in ISSUE.md, README.md, or result.json
    for txt, name in ((issue_text, "ISSUE.md"), (readme_text, "README.md"), (res_text, "result.json")):
        for forbidden in ("0.02444", "0.01539", "0.015386", "4N_p/K", "4*N_p/K", "τ̄"):
            assert forbidden not in txt, f"{forbidden} found in {name}"
    for heading in ("### Problem", "### Which open part does this address?",
                    "### Earlier submissions this builds on", "### Result",
                    "### Claim", "### Checker verdict", "### Materials", "### Sources used"):
        assert heading in issue_text, f"Missing heading {heading} in ISSUE.md"
    assert issue_text.startswith("# [PC-4714] ")
    words = len(resp_text.split())
    assert 150 <= words <= 620, f"RESPONSE.md word count {words}"
    print(f"Metadata alignment passed (ISSUE.md, README.md, result.json, RESPONSE.md={words} words).")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions when running this verification.")
    document = (HERE / "solution.md").read_text(encoding="utf-8")
    metadata_alignment_checks()
    examples(read("review_examples.json"), (HERE / "lens_test.md").read_text(encoding="utf-8"))
    data = read("theorem1_2_results.json")
    bench = read("sdp_benchmarks.json")
    comparisons(data, bench, document)
    finite_thickness(data, document)
    exhibited_device_checks(read("exhibited_devices.json"), document)
    device_certificate_checks(read("device_certificate.json"), read("exhibited_devices.json"), document)
    scattering_checks(data, document)
    saved_checks(read("sdp_certify_results.json"), bench, document)
    print("All checks passed.")


if __name__ == "__main__":
    main()
