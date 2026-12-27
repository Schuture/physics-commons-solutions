"""Independent checks for PC-011971. No new fits of the nonlinear parameters.

Recompute the two target-model ranges from the archived coefficients and
uncertainties with a scalar persistence test. Check selected complex linear
fits directly against the waveforms by projecting out the nuisance columns
with QR, using a basis referred to t=0. This script does not import either
of the two analysis programs.
"""
import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
DATA = BASE / "data"
SNR = (10, 20, 30, 50, 100, 200, 500, 1000)
TARGETS = ("N2", "N2_mix")
FAMILIES = ("R2", "R45")
T = [i / 2 for i in range(-4, 71)]
END = [min(len(T)-1, max(T.index(30.), i+16)) for i in range(len(T))]


def csv_rows(filename):
    with (OUT / filename).open() as f:
        return list(csv.DictReader(f))


def as_float(s):
    return None if s == "" else float(s)


def pair(seq):
    seq = list(seq)
    finite = [x for x in seq if x is not None]
    return [min(finite) if finite else None, max(finite) if len(finite) == len(seq) else None]


def crossing(beta, rho):
    """Earliest start with no violation in its required window."""
    thr = 1.0/rho
    bad = [i for i, v in enumerate(beta) if v is None or v > thr or not math.isfinite(v)]
    j = 0
    for i, t in enumerate(T[:-1]):
        while j < len(bad) and bad[j] < i:
            j += 1
        if j < len(bad) and bad[j] <= END[i]:
            # The next violation also rules out all earlier grid starts
            # whose persistence window extends through that violation.
            continue
        if i > 0 and beta[i-1] is not None and beta[i-1] > thr and beta[i] > 0:
            return T[i-1] + .5*math.log(thr/beta[i-1])/math.log(beta[i]/beta[i-1])
        return t
    return None


def check(a, b, tol=2.e-9):
    if a is None or b is None:
        assert a is b, (a, b)
        return
    assert math.isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b)


def check_pair(a, b):
    assert len(a) == len(b) == 2
    for x, y in zip(a, b):
        check(x, y)


def complex_c(r):
    return complex(float(r["re_C222"]), float(r["im_C222"]))


def projected_fit(t, y, omega, start):
    """Solve for C222 by partial regression on the peak-referred columns.

    Orthogonalize both the target column and data against all other
    columns. The reciprocal remaining column norm is the radial coefficient
    error at unit noise. No extrapolation factor is applied afterwards.
    """
    k = int(round((start+2)*10))
    B = np.exp(-1j*t[k:, None]*np.array(omega))
    W = np.full(len(B), np.sqrt(.1))
    W[[0, -1]] /= np.sqrt(2.)
    B *= W[:, None]
    nuisance = np.delete(B, 2, axis=1)
    q, _ = np.linalg.qr(nuisance/np.linalg.norm(nuisance, axis=0))
    col = B[:, 2]
    v = col - q @ (q.conj().T @ col)
    yw = y[k:]*W
    d = yw - q @ (q.conj().T @ yw)
    v2 = np.vdot(v, v).real
    return np.vdot(v, d)/v2, 1/np.sqrt(v2)


def independently_load(sid, lev, chi, w):
    with np.load(DATA / f"SXS_BBH_{sid}_{lev}.npz") as z:
        tr, yr = z["t"], z["h_22"]
    mask = tr >= max(35., tr[-1] - 65.)
    if chi > .85 and (tr >= max(65., tr[-1] - 60.)).sum() >= 30:
        mask = tr >= max(65., tr[-1] - 60.)
    u = tr[mask] - tr[mask][0]
    B = np.exp(-1j*np.outer(u, [0, w["2,2,0"], w["3,2,0"]]))
    q, r = np.linalg.qr(B)
    c = np.linalg.solve(r, q.conj().T @ yr[mask])
    se = np.linalg.norm(np.linalg.inv(r)[0])*np.linalg.norm(yr[mask] - B@c)/np.sqrt(len(u)-3)
    if abs(c[0]) >= 5.*se and abs(c[0]) < .005:
        yr = yr - c[0]
    t = np.arange(-20, min(1000, math.floor((tr[-1]-.1)*10+1.e-10))+1)/10
    y = CubicSpline(tr, yr.real)(t) + 1j*CubicSpline(tr, yr.imag)(t)
    return t, y


def check_qr(ranges, cat, refs, tests):
    worst_c = worst_sigma = 0.
    count = 0
    for sid in ("1155", "2477", "2102", "1497", "0176", "0172", "0178"):
        r = ranges[sid]
        w = {k: complex(*v) for k, v in r["frequencies"].items()}
        for lev in [r["hi"], r["lo"]]:
            t, y = independently_load(sid, lev, cat[sid]["chif"], w)
            for group in ("reference", *TARGETS):
                rows = refs[sid, lev] if group == "reference" else tests[sid, lev, group]
                for item in rows:
                    if group == "reference":
                        if item["estimator"] == "legacy":
                            continue
                        n, s = int(item["N_ref"]), float(item["s"])
                    else:
                        n, s = 2, float(item["t0"])
                    oms = [w[f"2,2,{i}"] for i in range(n+1)]
                    if group != "N2":
                        oms += [w["3,2,0"]]
                    c, sig = projected_fit(t, y, oms, s)
                    worst_c = max(worst_c, abs(c - complex_c(item))/max(1., abs(c)))
                    if group != "reference":
                        worst_sigma = max(worst_sigma, abs(sig/float(item["sigma_A_unit"]) - 1))
                    count += 1
    assert worst_c < 1.e-7 and worst_sigma < 1.e-10, (worst_c, worst_sigma)
    return dict(fits=count, max_abs_dC_over_max_one_abs_C=worst_c, max_relative_sigma_error=worst_sigma)


def check_reference_ranges(ranges, cat, refs, targets):
    """Check every level's conditional curves and all joint N2 ranges."""
    check_count = complex_count = 0
    for sid, r in ranges.items():
        assert r["hi"] == cat[sid]["hi_lev"] and r["lo"] == cat[sid]["lo_lev"]
        assert r["frequencies"]["2,-2,0"][0] < 0 < r["frequencies"]["2,2,0"][0]
        groups = defaultdict(list)
        for lev, info in r["levels"].items():
            samples = refs[sid, lev]
            assert len(samples) == 4*29+1
            assert len({(a["N_ref"], a["s"]) for a in samples}) == len(samples)
            for item in samples:
                n, s = int(item["N_ref"]), as_float(item["s"])
                family = "diagnostic"
                if s is None:
                    assert item["estimator"] == "legacy"
                    family = "R2"
                elif n == 2 and 8 <= s <= 18:
                    family = "R2"
                elif n in (4, 5) and 8 <= s <= 16:
                    family = "R45"
                assert item["family"] == family
                check(abs(complex_c(item)), float(item["A222"]))
            pts = [a for a in samples if a["N_ref"] == "2" and a["estimator"] == "point"]
            assert [float(a["s"]) for a in pts] == [i/2 for i in range(12, 41)]
            segs = []
            for j in range(23):
                window = [complex_c(a) for a in pts[j:j+7]]
                mean = sum(window)/7
                segs.append((max(abs(z-mean) for z in window)/abs(mean), j, mean))
            spread, j, mean = min(segs)
            check_pair(info["legacy_window"], [6.+j*.5, 9.+j*.5])
            check(info["legacy_local_complex_spread"], spread)
            check(info["legacy_A"], abs(mean))
            check(abs(complex_c(samples[-1])-mean), 0.)
            for m in TARGETS:
                t = targets[sid, lev, m]
                assert [float(b["t0"]) for b in t] == T
                hat = [float(b["A222"]) for b in t]
                coeff = [complex_c(b) for b in t]
                for z, mag in zip(coeff, hat):
                    check(abs(z), mag)
                normsig = [float(b["norm0"])*float(b["sigma_A_unit"]) for b in t]
                assert min(normsig) > 0
                for item in samples:
                    a = float(item["A222"])
                    beta = [abs(b-a)/scale for b, scale in zip(hat, normsig)]
                    z = complex_c(item)
                    cpx = [abs(b-z)/scale for b, scale in zip(coeff, normsig)]
                    cx = crossing(cpx, 100)
                    check(as_float(item[f"X_complex_{m}_100"]), cx)
                    groups[lev, item["family"], m, "complex"].append(cx)
                    complex_count += 1
                    for snr in SNR:
                        x = crossing(beta, snr)
                        if snr in (50, 100, 500):
                            check(as_float(item[f"X_{m}_{snr}"]), x)
                        groups[lev, item["family"], m, snr].append(x)
                        check_count += 1
            for f, size in zip(FAMILIES, (22, 34)):
                check_pair(info[f]["A"], pair(float(z["A222"]) for z in samples if z["family"] == f))
                for m in TARGETS:
                    check_pair(info[f]["X_complex"][m]["100"], pair(groups[lev, f, m, "complex"]))
                    for snr in SNR:
                        vals = groups[lev, f, m, snr]
                        assert len(vals) == size
                        check_pair(info[f]["X"][m][str(snr)], pair(vals))
        for family in FAMILIES:
            h, l = (r["levels"][r[k]][family] for k in ("hi", "lo"))
            combined = r["joint"][family]
            check_pair(combined["A"], pair(h["A"] + l["A"]))
            for m in TARGETS:
                combined_cpx = groups[r["hi"], family, m, "complex"]+groups[r["lo"], family, m, "complex"]
                check_pair(combined["X_complex"][m]["100"], pair(combined_cpx))
                for snr in SNR:
                    both = groups[r["hi"], family, m, snr]+groups[r["lo"], family, m, snr]
                    check_pair(combined["X"][m][str(snr)], pair(both))
        a, b = r["joint"]["R45"]["A"]
        assert r["R45_within_tolerance"] == ((b-a)/(b+a) <= .10)
    return check_count, complex_count


def split_resolution_effect(ranges, refs, targets):
    """Change only the reference, only the target, or both at fixed order and s.

    Start with both fits on the highest level. The two one-at-a-time
    substitutions are sensitivity diagnostics only. They use magnitudes
    so no common phase origin between levels is needed.
    """
    out = {}
    for sid, r in ranges.items():
        by_family = out[sid] = {}
        for f in FAMILIES:
            pts = [[a for a in refs[sid, lev] if a["family"] == f and a["estimator"] == "point"]
                   for lev in (r["hi"],r["lo"])]
            hi, lo = pts
            assert [(a["N_ref"], a["s"]) for a in hi] == [(a["N_ref"], a["s"]) for a in lo]
            stats = by_family[f] = {}
            for m in TARGETS:
                def calculate(target_level, ref_rows):
                    rows = targets[sid, target_level, m]
                    h = [float(b["A222"]) for b in rows]
                    scale = [float(b["norm0"])*float(b["sigma_A_unit"]) for b in rows]
                    xx = []
                    for ref in ref_rows:
                        a = float(ref["A222"])
                        xx.append(crossing([abs(b-a)/d for b,d in zip(h,scale)],100))
                    return np.asarray(xx, float)
                hh = np.array([float(a[f"X_{m}_100"]) for a in hi])
                ll = np.array([float(a[f"X_{m}_100"]) for a in lo])
                hl = calculate(r["hi"], lo)
                lh = calculate(r["lo"], hi)
                assert np.all(np.isfinite([hh, hl, lh, ll]))
                entry = stats[m] = dict(
                    point_count=len(hi), high_start_span=float(np.ptp(hh)),
                    max_reference_only=float(max(abs(hl-hh))),
                    max_target_only=float(max(abs(lh-hh))),
                    max_both=float(max(abs(ll-hh))),
                )
                check(entry["max_both"], r["resolution_check"][f][m+"_max_dX100"])
    return out


def evidence(ranges, refs):
    """Expose the specific finite comparisons invoked in the text."""
    verdict = {}
    for sid, end in (("1155", 18), ("0178", 20)):
        verdict[sid] = {}
        for lev in (ranges[sid]["hi"], ranges[sid]["lo"]):
            pts = [a for a in refs[sid, lev] if a["N_ref"] == "2" and a["s"]
                   and 8 <= float(a["s"]) <= end]
            A = [float(a["A222"]) for a in pts]
            differences = np.diff(A)
            assert np.min(differences) > 0, (sid, lev)
            verdict[sid][lev] = dict(first=A[0], last=A[-1], s_end=end,
                                     half_steps=len(differences), min_step_increase=float(min(differences)))
    contrast = {}
    for family in FAMILIES:
        all_diffs = []
        for tag in ("hi", "lo"):
            a, b = [refs[sid, ranges[sid][tag]] for sid in ("1155", "2477")]
            diff = []
            for x, y in zip(a, b):
                assert (x["N_ref"], x["s"]) == (y["N_ref"], y["s"])
                if x["family"] == family and x["estimator"] == "point":
                    diff.append(float(x["X_N2_100"]) - float(y["X_N2_100"]))
            all_diffs.extend(diff)
            contrast[f"{family}_matched_{tag}"] = pair(diff)
        contrast[f"{family}_matched_both"] = pair(all_diffs)
        x1, x15 = [ranges[sid]["joint"][family]["X"]["N2"]["100"] for sid in ("1155", "2477")]
        contrast[f"{family}_independent"] = [x1[0]-x15[1], x1[1]-x15[0]]
    return dict(monotone_scans=verdict, X100_q1_minus_q15=contrast)


def check_map(ranges, targets):
    full = json.loads((OUT / "sxs_validity_map.json").read_text())
    assert {row["sid"] for row in full} == set(ranges)
    n = 0
    for row in full:
        sid, lev = row["sid"], row["hi_lev"]
        assert row["t0_grid"] == T
        assert "(2,2,2)" not in row["C_ref"]
        for m in row["curves"]:
            for metric in ("beta_kerr_max", "beta_gof", "beta_agn_max", "beta_nh_max",
                           "beta_A220_abs", "beta_A221_abs"):
                if metric not in row["X_table"][m]:
                    continue
                vals = row["curves"][m][metric]
                for rho in SNR:
                    check(crossing(vals, rho), row["X_table"][m][metric][str(rho)])
                    n += 1
            if m in TARGETS:
                for j, point in enumerate(targets[sid, lev, m]):
                    check(row["norm0"], float(point["norm0"]))
                    for field, key in (("A222_hat", "A222"), ("sig_A222_u1", "sigma_A_unit"),
                                       ("rho_res_fixed_frac", "fixed_res_fraction")):
                        check(row["curves"][m][field][j], float(point[key]), 1.e-7)
    return n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-only", action="store_true", help="skip nonlinear map cross-check")
    args = parser.parse_args()
    cat = {r["sid"]: r for r in json.loads((DATA/"catalog_summary.json").read_text())}
    ranges = json.loads((OUT/"reference_ranges.json").read_text())
    refs, targets = defaultdict(list), defaultdict(list)
    for r in csv_rows("reference_curves.csv"):
        refs[r["sid"], r["lev"]].append(r)
    for r in csv_rows("target_curves.csv"):
        targets[r["sid"], r["lev"], r["model"]].append(r)
    assert len(cat) == len(ranges) == 33 and len(refs) == sum(len(v["levs"]) for v in cat.values())
    report = dict(simulations=len(cat), levels=len(refs), **evidence(ranges, refs))
    report["QR_vs_SVD"] = check_qr(ranges, cat, refs, targets)
    report["scalar_reference_tests"], report["complex_tests_at_100"] = check_reference_ranges(
        ranges, cat, refs, targets)
    report["resolution_effect_X100"] = split_resolution_effect(ranges, refs, targets)
    proj = csv_rows("reference_projection.csv")
    report["max_projection_norm_difference"] = max(float(a["identity_error"]) for a in proj)
    assert report["max_projection_norm_difference"] < 1.e-11
    if not args.reference_only:
        report["map_entries_checked"] = check_map(ranges, targets)
        (OUT/"audit.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k != "resolution_effect_X100"},
                     indent=2, allow_nan=False))
    print("Independent checks passed.")


if __name__ == "__main__":
    main()
