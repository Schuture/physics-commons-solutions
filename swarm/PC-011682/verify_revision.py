#!/usr/bin/env python3
"""Independent arithmetic checks on the archived and recalculated results.

Requires only NumPy. Does not import or call the generators. Checks every
discrete assignment and the arithmetic of the stored QKE samples, not
the underlying detector, nuclear or kinetic model. Run without -O.
"""

import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
ETA = {"IH": 1.35, "NH": 1.00}


def read(name):
    return json.loads((DATA / (name + ".json")).read_text())


def close(a, b, tol=1e-10):
    # Tiny dimensional values must not match zero by an absolute tolerance.
    np.testing.assert_allclose(a, b, rtol=tol, atol=0, equal_nan=False)


def extrema(a):
    a = list(a)
    return [min(a), max(a)] if a else None


def check_projection(summary, cells):
    assert len(cells) == summary["n"]
    if not cells:
        assert summary["dM_eV"] is None and summary["U2"] is None and summary["mu"] is None
    else:
        close(extrema(u for m, u, d in cells), summary["U2"])
        close(extrema(d for m, u, d in cells), summary["dM_eV"])
        close(extrema(d / m * 1e-9 for m, u, d in cells), summary["mu"])
    if "M_GeV" in summary and isinstance(summary["M_GeV"], list):
        assert sorted({m for m, _, _ in cells}) == summary["M_GeV"]
    if "by_mass" in summary:
        assert sum(r["n"] for r in summary["by_mass"]) == len(cells)
        for r in summary["by_mass"]:
            check_projection(r, [cell for cell in cells if cell[0] == r["M_GeV"]])


def archived_maps(result):
    d = read("ship_reach")
    assert d["eta_rad"] == 0.50
    assert result["archived_ship_map"]["eta_rad"] == 0.5
    assert (
        result["cuts"] == d["cuts"] == {"CR_rel_max": 0.2, "SNR_Maj_min": 3.0, "SNR_Dir_min": 3.0}
    )
    assert result["archived_ship_map"]["full_grid_extremes_outside_a"]
    with np.load(DATA / "fisher_maps.npz", allow_pickle=False) as f:
        masses, lu, ld = (f["ship_" + s] for s in ("M", "logU2", "logdM"))
        for order in ETA:
            cr, sm, sd = (f["ship_" + p + order] for p in ("", "sm_", "sd_"))
            points = [
                (masses[i], 10.0 ** lu[j], 10.0 ** ld[k])
                for i, j, k in np.ndindex(cr.shape)
                if cr[i, j, k] <= 0.20 and min(sm[i, j, k], sd[i, j, k]) >= 3.0
            ]
            low = [(m, u, x) for m, u, x in points if m <= 1.5 and u <= 1.0e-7]
            tight = [cell for cell in low if order == "NH" or cell[0] != 1.5 or cell[1] <= 3.0e-8]
            for name, cells in [("full", points), ("low", low), ("low_IC19_cap", tight)]:
                check_projection(d[order][name], cells)
                check_projection(result["archived_ship_map"]["by_ordering"][order][name], cells)
            for edge in (1.0e-9, 1.0e-4):
                hits = [(m, u) for m, u, x in points if abs(x / edge - 1) < 1e-10]
                assert all(u > 1.0e-7 for _, u in hits)
                assert len(hits) == len(d[order]["edges"][str(edge)])
                if hits:
                    close([u for _, u in hits], 10.0**-5.5)
            assert (len(low), len(tight)) == ((152, 110) if order == "IH" else (108, 108))
            if order == "NH":
                assert all(m >= 0.75 for m, _, _ in low)
                a = np.minimum(sm, sd)[masses == 0.5][:, lu <= -7.0, :]
                c = read("precision_checks")["nh_half_gev"]
                assert a.size == 377 and np.max(a) < 3
                close(np.max(a), c["max_of_min_SNR"])
            print(
                "Archived",
                order,
                len(low),
                "common cut,",
                len(tight),
                "with IC19 cap,",
                extrema(float(x) for m, u, x in low),
                "eV",
            )
        for order in ETA:
            cr, sm, sd = (f["fcc_" + p + order + "_100"] for p in ("", "sm_", "sd_"))
            i, j, k = np.where((cr <= 0.2) & (np.minimum(sm, sd) >= 3))
            close(extrema(10.0 ** f["fcc_logdM"][k]), [10.0**-6.25, 0.1])
            assert max(f["fcc_M"][i]) == (45.0 if order == "IH" else 30.0)


def phase_diagnostic(result):
    d = read("phase_checks")
    assert d["ordering"] == "IH"
    selected, control = [], {}
    for row in d["rows"]:
        assert row["dM_eV"] == 1e-4
        ys = np.asarray(row["Y"])
        assert len(ys) == 24
        for key, v in [("six", ys[::4]), ("refined", ys)]:
            r = row[key]
            close(np.std(v) / np.abs(v).mean(), r["r"])
            close([v.min(), v.max()], [r["Y_min"], r["Y_max"]])
            assert bool(v.min() < 0 < v.max()) == r["sign_change"]
        if row["M_GeV"] == 1 and 1.45 <= row["eta_rad"] <= 1.60:
            assert row["U2"] == 1e-7
            selected.append(row)
        if row["eta_rad"] == np.pi / 2:
            control[row["M_GeV"], row["U2"]] = row["refined"]["r"]
    assert len(selected) == 17
    assert {r["eta_rad"] for r in selected} == {i / 100.0 for i in range(145, 161)} | {np.pi / 2}
    stress = result["phase_checks"]["IH_stress_test_outside_detector_reach"]
    close(stress["eta_rad"], [r["eta_rad"] for r in selected])
    for k in ("six", "refined"):
        bounds = extrema(r[k]["r"] for r in selected)
        close(d["range_at_1GeV_eta_1p45_to_1p60"][k], bounds)
        close(stress["spread_range"][k], bounds)
        assert bounds[0] > 0.5
    for pair in [(0.5, 1e-7), (1.5, 3e-8)]:
        assert control[pair] > 0.5
    print("IH phase failures", len(selected), "in [1.45,1.60], 24-point range", bounds)


def verify_shifts(row, n=12):
    y = np.array(row["Yx"])
    assert len(y) == n and np.isfinite(y).all()
    v = row["Y0"]
    close(row["mu"], row["dM_eV"] * 1.0e-9 / row["M_GeV"])
    close(row["r_x"], y.std() / abs(y).mean())
    flip = bool(y.min() < 0 < y.max())
    assert row["flip"] == flip
    c = {"x": y.std() / abs(v)}
    for k, (lo, hi) in row["shifts"].items():
        one = k in ("M", "U2")
        if one:
            close(lo, v)
        c[k] = abs(hi - lo) / abs(v) / (1 if one else 2)
    for k, value in c.items():
        close(row["components"][k], value)
    if row["CR_rel"] is None:
        assert row["real"] is None and not row["pass_real"]
        return False
    assert set(c) == {"x", "M", "U2", "dM", "eta", "delta"}
    best = np.linalg.norm([v for k, v in c.items() if k != "delta"])
    real = np.linalg.norm(list(c.values()))
    close([row["best"], row["real"]], [best, real])
    assert row["pass_real"] == bool(real <= 0.5 and not flip)
    return row["pass_real"]


def matched(result):
    info = read("matched_reach")
    assert info["eta_rad"] == ETA
    checks = result["windows"]["a"]
    assert checks["eta_rad"] == {"IH": [1.35], "NH": [1.0]}
    with np.load(DATA / "matched_fisher.npz", allow_pickle=False) as f:
        masses, lu, ld = f["M"], f["logU2"], f["logdM"]
        for label in ("IC19", "IC24"):
            for order in ETA:
                key = label + "_" + order
                cr, sm, sd = (f[key + "_" + s] for s in ("cr", "sm", "sd"))
                accepted = {}
                for i, j, k in np.ndindex(cr.shape):
                    pt = (masses[i], 10.0 ** lu[j], 10.0 ** ld[k])
                    cap = 3.0e-8 if key == "IC19_IH" and pt[0] == 1.5 else 1.0e-7
                    if (
                        cr[i, j, k] <= 0.20
                        and min(sm[i, j, k], sd[i, j, k]) >= 3.0
                        and pt[1] <= cap
                    ):
                        accepted[i, j, k] = pt
                assert set(accepted) == set(zip(*np.where(f[key + "_selected"])))
                check_projection(info[label][order]["window_a_detector"], list(accepted.values()))
                check_projection(
                    checks["matched_detector_only"][label][order], list(accepted.values())
                )
                file = read("cells_" + key)
                assert (file["dataset"], file["eta_rad"], file["n_x"], file["x0"]) == (
                    label,
                    ETA[order],
                    12,
                    0.7,
                )
                assert len(file["rows"]) == len(accepted)
                assert {tuple(x["index"]) for x in file["rows"]} == set(accepted)
                passed = []
                for r in file["rows"]:
                    idx = tuple(r["index"])
                    close(accepted[idx], [r["M_GeV"], r["U2"], r["dM_eV"]])
                    close(cr[idx], r["CR_rel"])
                    assert (r["order"], r["eta_rad"]) == (order, ETA[order])
                    if verify_shifts(r):
                        passed.append(r)
                cells = [accepted[tuple(r["index"])] for r in passed]
                summary = file["summary"]
                check_projection(summary, cells)
                for stat in ("best", "real", "r_x", "Y0"):
                    close(summary[stat], extrema(r[stat] for r in passed))
                if order == "NH":
                    assert all(r["Y0"] < 0 for r in passed)
                if key == "IC19_NH":
                    rejected = [r for r in file["rows"] if not r["pass_real"]]
                    assert len(rejected) == 27
                    assert all(
                        r["M_GeV"] == 1.5
                        and r["components"]["delta"] > 0.60
                        and not r["flip"]
                        and r["best"] < 0.046
                        for r in rejected
                    )
                machine = checks["matched_passing"][key]
                check_projection(machine, cells)
                for stat in ("real", "best", "r_x"):
                    close(machine[stat], summary[stat])
                flips = sum(r["flip"] for r in file["rows"])
                assert flips == machine["flip_count"] == summary["flip_count"]
                assert summary["failed_indices"] == [
                    r["index"] for r in file["rows"] if not r["pass_real"]
                ]
                assert machine["tested"] == len(accepted)
                expected = {
                    "IC19_IH": (118, 118),
                    "IC19_NH": (77, 104),
                    "IC24_IH": (161, 161),
                    "IC24_NH": (94, 94),
                }
                assert (len(passed), len(accepted)) == expected[key]
                print(
                    "Matched",
                    key,
                    len(passed),
                    "/",
                    len(accepted),
                    "extended range",
                    summary["real"],
                )
    examples = read("matched_examples")["rows"]
    for row in examples:
        det = row["detector"]
        assert det["detector_pass"] == (
            det["CR_rel"] <= 0.2 and min(det["SNR_Maj"], det["SNR_Dir"]) >= 3
        )
        if det["detector_pass"]:
            close(det["CR_rel"], row["CR_rel"])
        verify_shifts(row)
    ih = {r["eta_rad"]: r["real"] for r in examples if r["order"] == "IH" and r["dM_eV"] == 1.0e-5}
    nh = {
        r["eta_rad"]: r["real"]
        for r in examples
        if r["order"] == "NH" and r["M_GeV"] == 1.0 and r["U2"] == 3e-8
    }
    for r in result["phase_checks"]["IH_at_measurable_splitting_IC19"]:
        close(ih[r["eta_rad"]], r["real"])
    assert ih[1.35] < 0.5 < min(ih[1.52], ih[np.pi / 2]) and nh[1.0] < 0.5 < nh[0.50]


def xenon(result):
    b = result["windows"]["b"]
    assert b["eta_rad"] == [1.35] and b["ordering"] == "IH"
    assert b["M_GeV"] == [0.75, 1.0] and b["U2"] == 1.0e-7
    rows = read("xenon_check")["rows"]
    assert len(rows) == 5
    for r in rows:
        assert r["residual_meV"] < r["limit_meV"]
        c = {k: abs(hi - lo) / (2 * abs(r["Yc"])) for k, (lo, hi) in r["shifts"].items()}
        for k, v in c.items():
            close(r["components"][k], v)
        close(r["best"], np.hypot(c["lambda"], c["mu_exp"]))
        close(r["extended"], np.linalg.norm(list(c.values())))
        if r["eta_rad"] == 0.5:
            control = result["phase_checks"]["IH_xenon_outside_b_IC19"]
            close([control["s_lambda"], control["extended"]], [c["lambda"], r["extended"]])
            assert round(c["lambda"], 2) == 4.80 and r["extended"] > 0.5
            continue
        assert r["eta_rad"] == 1.35 and r["extended"] <= 0.5 and r["U2"] == 1e-7
        ds = "IC19_hardcoded_0308" if r["dataset"] == "IC19" else "IC24_with_SK"
        ref = b["central_values"][ds][str(r["M_GeV"])]
        close([ref["tot_best"], ref["tot_real"]], [r["best"], r["extended"]], tol=0.001)
        close([ref["mu_c"], ref["dM_c_MeV"]], [r["mu_c"], 1000 * r["mu_c"] * r["M_GeV"]])
    print("Xenon 4 centers and eta=0.50 control verified")


def quadrature():
    rows = read("ship_quadrature")
    assert len(rows) == 18
    with (
        np.load(DATA / "fisher_maps.npz", allow_pickle=False) as a,
        np.load(DATA / "matched_fisher.npz", allow_pickle=False) as b,
        np.load(DATA / "ship_quadrature.npz", allow_pickle=False) as q,
    ):
        m, lu, ld = b["M"], b["logU2"], b["logdM"]
        close(m, a["ship_M"][a["ship_M"] <= 1.5])
        close(lu, a["ship_logU2"][a["ship_logU2"] <= -7.0])
        close(ld, a["ship_logdM"])
        for pre in ("archive", "IC19", "IC24"):
            for order in ETA:
                name = pre + "_" + order
                if pre == "archive":
                    cr, sm, sd = (
                        a["ship_" + t + order][: len(m), : len(lu)] for t in ("", "sm_", "sd_")
                    )
                    ref = (cr <= 0.20) & (sm >= 3) & (sd >= 3)
                else:
                    ref = b[name + "_selected"]
                for np_mom, ntime in [(32, 400), (64, 800), (128, 1600)]:
                    mask = q[f"{name}_{np_mom}"]
                    (note,) = [r for r in rows if r["name"] == name and r["n_p"] == np_mom]
                    assert note["n_true"] == ntime and note["count"] == int(mask.sum())
                    close(extrema(10.0 ** ld[np.where(mask)[2]]), note["dM_eV"])
                    changed = np.argwhere(mask != ref).tolist()
                    assert changed == note["changed_indices"]
                    assert not changed
    print(
        "Independent SHiP quadratures verified, changed counts by map",
        [len(r["changed_indices"]) for r in rows if r["n_p"] == 128],
    )


def stability():
    d = read("bau_stability")
    assert d["n_x"] == 24
    expected = set()
    for label in ("IC19", "IC24"):
        for order in ETA:
            rows = read("cells_" + label + "_" + order)["rows"]
            ok = [r for r in rows if r["pass_real"]]
            fail = [r for r in rows if not r["pass_real"]]
            expected.add((label, order, tuple(max(ok, key=lambda r: r["real"])["index"])))
            if fail:
                expected.add((label, order, tuple(min(fail, key=lambda r: r["real"])["index"])))
            if label == "IC24" and order == "IH":
                expected.add((label, order, tuple(max(rows, key=lambda r: r["dM_eV"])["index"])))
    expected.add(("IC19", "IH", ()))
    for row in d["rows"]:
        r = row["refined"]
        label, order = row["dataset"], r["order"]
        expected.remove((label, order, tuple(row["index"] or ())))
        if row["index"] is None:
            (original,) = [v for v in read("matched_examples")["rows"] if v["eta_rad"] == 1.52]
        else:
            (original,) = [
                v
                for v in read("cells_" + label + "_" + order)["rows"]
                if v["index"] == row["index"]
            ]
        for key in ("M_GeV", "U2", "eta_rad", "dM_eV", "CR_rel"):
            close(original[key], r[key])
        close(original["real"], row["original"])
        assert original["pass_real"] == row["original_pass"]
        verify_shifts(r, n=24)
        y = np.asarray(r["Yx"])[::2]
        s = [v for k, v in r["components"].items() if k != "x"]
        s12 = np.linalg.norm(s + [np.std(y) / abs(r["Y0"])])
        close(s12, row["refined_at_12"])
        close(abs(row["refined_at_12"] - row["original"]), row["solver_change"])
        close(abs(row["refined_at_12"] - r["real"]), row["sampling_change"])
        assert bool(s12 <= 0.50 and not (min(y) < 0 < max(y))) == row["refined_pass_at_12"]
        assert row["original_pass"] == row["refined_pass_at_12"] == r["pass_real"]
    assert not expected
    assert len(d["phase_controls"]) == 6
    for r in d["phase_controls"]:
        (base,) = [
            v
            for v in read("phase_checks")["rows"]
            if all(v[k] == r[k] for k in ("M_GeV", "U2", "dM_eV", "eta_rad"))
        ]
        y = np.array(r["Y"])
        assert len(y) == 24 and np.isfinite(y).all()
        close(r["r24"], y.std() / abs(y).mean())
        close(r["r24_original"], base["refined"]["r"])
        assert min(r["r24"], r["r24_original"]) > 0.5
    assert len(d["solar_controls"]) == 2
    for r in d["solar_controls"]:
        (base,) = [v for v in read("cells_IC19_NH")["rows"] if v["index"] == r["index"]]
        row = r["at_s12_0307"]
        close(r["original"], base["real"])
        for key in ("M_GeV", "U2", "eta_rad", "dM_eV"):
            close(row[key], base[key])
        if r["detector"]["detector_pass"]:
            close(r["detector"]["CR_rel"], row["CR_rel"])
        verify_shifts(row)
    print("Refinements", len(d["rows"]), "unchanged decisions")


def main():
    if not __debug__:
        raise ValueError("Please run with Python assertions enabled")
    result = json.loads((ROOT / "result.json").read_text())
    archived_maps(result)
    quadrature()
    phase_diagnostic(result)
    xenon(result)
    matched(result)
    stability()
    p = read("precision_checks")
    assert len(p["splitting"]["cases"]) == 50 and max(p["splitting"]["maxima"].values()) < 1.0e-11
    assert len(p["detector"]) == 14
    for row in p["detector"]:
        assert len(row["values"]) == 4
        for s in row["values"]:
            assert s["CR_rel"] <= 0.2 and min(s["SNR_Dir"], s["SNR_Maj"]) >= 3.0
    aa = read("audit_algebra")
    assert len(aa["bw_peak_check"]) == 6
    for row in aa["bw_peak_check"]:
        B, R = row["B"], row["R"]
        close(row["kappa_A"], np.sqrt(R))
        close(row["A_CP_max"], B / (2.0 * np.sqrt(R)))
        close(row["kappa_SNR"], R**0.25)
        close(row["SNR2_max_per_incoh_event"], (B**2) / (1.0 + np.sqrt(R)) ** 2)
        assert row["SNR2_max_per_incoh_event"] <= row["B_squared"]
    print("PASS (all grids)")


if __name__ == "__main__":
    main()
