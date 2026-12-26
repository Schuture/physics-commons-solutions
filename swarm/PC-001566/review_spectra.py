#!/usr/bin/env python3
"""Recompute the review tables from saved far fields. No solver runs required.

The default checks the published simulations. --runs PATH instead uses fresh
controls in PATH with the archived baselines. --write writes CSVs in that folder.
All percentages labeled 'change' use the starting or static case as denominator.
No line identification is inferred from a nonzero band integral.
"""
from pathlib import Path
import argparse
import csv
import io
import json
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np

DATA = Path(__file__).resolve().parent / "data"
ARCHIVE = json.loads((DATA / "summary.json").read_text())
STATIC, MOVING, ECHO = "conv_mw_ref_L10", "conv_wmw_11.0", "siA_w25_L10_fp"
CASES = {L: (f"siA_w25_L{L}.0", f"thick{L}_s2_z10", f"thick{L}_s4_z20",
             f"thick{L}_s2_z20", f"thick{L}_s4_z40")
         for L in (20, 50)}
ORDERS = (1, 3, 5, 7, 9)
OMEGA0 = 2*np.pi*299792458 / (2.0e-6)
DEG = np.pi / 180
NEW_NAMES = [name for cases in CASES.values() for name in cases[1:]]


def completed(data=DATA):
    """A control requires its map and metadata. Never skip a published run."""
    names = [k for k in NEW_NAMES if (data / (k+"_summary.json")).exists()]
    maps = [k for k in NEW_NAMES if (data / (k+"_ff.npz")).exists()]
    if maps != names:
        raise ValueError("Incomplete control, map and summary required: " + str(set(maps)^set(names)))
    if data.resolve() == DATA.resolve():
        required = json.loads((data / "review_runs.json").read_text())
        if sorted(names) != sorted(required):
            raise ValueError("Saved runs differ from review_runs.json")
    elif not names:
        raise ValueError("No completed controls in " + str(data))
    return names


def interpretation(side, h, posted=False):
    if side == "R":
        return "prompt_window"
    if h > 3:
        return "window_only"
    return "identified" if posted else "comparison_band"


def integrate_angles(a, theta):
    """Solid angle integration of the azimuthal mean. Last dimension is theta."""
    return np.trapezoid(a*(2*np.pi*np.sin(theta)), theta, axis=-1)


def read_map(name, data=DATA):
    """Keep the q and theta values as stored. Promote to double before integrating."""
    path = data / (name + "_ff.npz")
    with np.load(path) as f:
        d = {k: f[k].astype(float) for k in ("q", "theta_deg", "ST_avg", "SR_avg")}
        for side in ("R", "T"):
            s = d[f"S{side}_avg"]
            # The two principal planes have different labels in older files.
            # The azimuthal average equals one half of their sum in this model.
            np.testing.assert_allclose(s, .5*(f[f"S{side}_H"].astype(float)+f[f"S{side}_E"].astype(float)),
                                       rtol=2e-7, atol=2e-45)
    assert np.array_equal(d["theta_deg"], np.arange(46))
    assert np.all(np.diff(d["q"]) > 0)
    for side in ("R", "T"):
        s = d[f"S{side}_avg"]
        assert s.shape == (len(d["q"]), 46) and np.isfinite(s).all() and np.all(s >= 0)
    return d


def band(d, side, h):
    """A(theta) in J/sr, U in J, and a diagnostic of local frequency contrast."""
    q = d["q"]
    th = d["theta_deg"] * DEG
    a = d[f"S{side}_avg"]
    mask = abs(q-h) <= .45
    wings = (abs(q-h) >= .50) & (abs(q-h) <= .80)
    close = (abs(q-h) > .45) & (abs(q-h) <= .80)
    far = (abs(q-h) >= .55) & (abs(q-h) <= .85)
    spec = integrate_angles(a, th)
    omega = OMEGA0*q[mask]
    profile = np.trapezoid(a[mask], omega, axis=0)
    yield_j = integrate_angles(profile, th)
    u2 = np.trapezoid(spec[mask], omega)
    np.testing.assert_allclose(yield_j, u2, rtol=2e-13, atol=0)
    theta_rms = np.sqrt(integrate_angles(th**2 * profile, th)/yield_j)/DEG
    q_centroid = np.trapezoid(q[mask]*spec[mask], omega) / yield_j
    peak = np.argmax(spec[mask])
    wing = np.argmax(spec[wings])
    return dict(U_J=yield_j, dUdO_0=profile[0], theta_rms_deg=theta_rms,
                theta_peak_deg=d["theta_deg"][np.argmax(profile)], q_centroid=q_centroid,
                q_in=q[mask][peak], q_adj=q[wings][wing],
                I_in_Js=spec[mask][peak], I_adj_Js=spec[wings][wing],
                contrast=spec[mask][peak]/spec[wings][wing],
                contrast_045_080=spec[mask][peak]/spec[close].max(),
                contrast_055_085=spec[mask][peak]/spec[far].max(), profile=profile, theta=th,
                omega=omega, S=a[mask])


def percent(new, base):
    return 100*(new/base-1)


def scalar_changes(base, new):
    return dict(yield_change_pct=percent(new["U_J"], base["U_J"]),
                axis_change_pct=percent(new["dUdO_0"], base["dUdO_0"]),
                rms_change_deg=new["theta_rms_deg"]-base["theta_rms_deg"],
                centroid_change=new["q_centroid"]-base["q_centroid"])


def profile_changes(base, new):
    """Compare on a matched grid, including both spectral and angular dependence."""
    np.testing.assert_array_equal(base["theta"], new["theta"])
    np.testing.assert_array_equal(base["omega"], new["omega"])
    b, a = base["profile"], new["profile"]
    ub, ua = base["U_J"], new["U_J"]
    th = base["theta"]
    change = scalar_changes(base, new)
    angular_tv = .5 * integrate_angles(np.abs(a/ua-b/ub), th)
    angular_l1 = integrate_angles(np.abs(a-b), th)/ub
    joint_l1 = np.trapezoid(integrate_angles(np.abs(new["S"]-base["S"]), th), base["omega"])/ub
    peak_scaled = np.max(np.abs(a-b))/np.max(b)
    assert 0 <= angular_tv <= 1 + 1e-12
    assert abs(ua/ub - 1) <= angular_l1 + 1e-12 <= joint_l1 + 2e-12
    return dict(**change, shape_TV_pct=100*angular_tv, angular_L1_pct=100*angular_l1,
                joint_L1_pct=100*joint_l1, max_angular_diff_over_base_peak_pct=100*peak_scaled)


def quadrature(d, h, nominal):
    """Vary integration of the same T map, with no new Maxwell or SBE samples."""
    q, th = d["q"], nominal["theta"]
    s = d["ST_avg"]
    # The standard integral ends on the first/last saved bins inside B_h.
    # Add two linearly interpolated endpoints to close the edges exactly.
    def boundary(x):
        i = np.searchsorted(q, x)
        assert 0 < i < len(q)
        w = (x-q[i-1])/(q[i]-q[i-1])
        return (1-w)*s[i-1] + w*s[i]
    lo, hi = h-.45, h+.45
    inside = (lo < q) & (q < hi)
    a = np.trapezoid(np.vstack([boundary(lo), s[inside], boundary(hi)]),
                     OMEGA0 * np.r_[lo, q[inside], hi], axis=0)
    u = integrate_angles(a, th)
    p, base = nominal["profile"], nominal["U_J"]
    tv = .5 * integrate_angles(abs(a/u - p/base), th)
    # Independently change only angular quadrature. Standard Simpson 1/3 on
    # [0,42] degrees, Simpson 3/8 on the three remaining 1-degree intervals.
    def simpson(y):
        y = 2*np.pi*y*np.sin(th)
        first = y[0]+y[42]+4*y[1:42:2].sum()+2*y[2:42:2].sum()
        last = y[42]+3*y[43]+3*y[44]+y[45]
        return DEG*(first/3 + last*3/8)
    v = simpson(p)
    return dict(first_bin=nominal["omega"][0]/OMEGA0, last_bin=nominal["omega"][-1]/OMEGA0,
                endpoints_yield_pct=percent(u,base), endpoints_axis_pct=percent(a[0],p[0]),
                endpoints_shape_TV_pct=100*tv, simpson_yield_pct=percent(v,base),
                simpson_rms_change_deg=np.sqrt(simpson(th**2*p)/v)/DEG-nominal["theta_rms_deg"])


def audit_archive(data=DATA):
    """Cross-check archived angle integrals independently in double precision."""
    rows = []
    for name, run in ARCHIVE.items():
        if "hT" not in run or not (data/(name+"_ff.npz")).exists():
            continue
        d = read_map(name, data)
        for side in ("T", "R"):
            for h in ORDERS:
                a = band(d, side, h)
                b = run["h"+side][str(h)]
                rows.append([abs(a[k]/b[k]-1) for k in ("U_J", "dUdO_0", "theta_rms_deg")])
    assert len(rows) == 8 * 2 * len(ORDERS) and np.max(rows) < 1.e-5
    print("Archived map checks (sides x bands)", len(rows),
          "max relative discrepancy in U, axis, rms", np.max(rows, axis=0))
    return np.max(rows, axis=0)


def compare_ten(data=DATA):
    static_map, echo_map = read_map(STATIC, data), read_map(ECHO, data)
    print("10 um. Signed changes from static stride 2, using summary.json")
    rows = []
    ref = ARCHIVE[STATIC]
    for name in (MOVING, ECHO):
        r = ARCHIVE[name]
        for side in ("T", "R"):
            for h in ORDERS:
                b, a = ref["h"+side][str(h)], r["h"+side][str(h)]
                row = dict(side=side, order=h, start=STATIC, end=name,
                           U_start_J=b["U_J"], U_end_J=a["U_J"],
                           axis_start_J_sr=b["dUdO_0"], axis_end_J_sr=a["dUdO_0"],
                           rms_start_deg=b["theta_rms_deg"], rms_end_deg=a["theta_rms_deg"],
                           peak_start_deg=b["theta_peak_deg"], peak_end_deg=a["theta_peak_deg"],
                           **scalar_changes(b, a))
                # Only the echo and static 10 um maps accompanied the archive.
                # Leave profile metrics blank for the run with only scalar summaries.
                extra = {k: "" for k in ("shape_TV_pct", "angular_L1_pct", "joint_L1_pct",
                                         "max_angular_diff_over_base_peak_pct")}
                if name == ECHO:
                    diffs = profile_changes(band(static_map, side, h), band(echo_map, side, h))
                    for key in extra:
                        extra[key] = diffs[key]
                row.update(extra)
                rows.append(row)
                if side == "T":
                    print(f" {name:17} H{h} yield {row['yield_change_pct']:+.5f}%"
                          f"  axis {row['axis_change_pct']:+.5f}%"
                          f"  rms {row['rms_change_deg']:+.5f} deg"
                          + (f"  TV {row['shape_TV_pct']:.4f}%  joint L1 {row['joint_L1_pct']:.4f}%"
                             if name == ECHO else ""))
    return rows


def gather(data=DATA):
    """All numeric band entries are integrals including background."""
    maps, pairs, profiles, integration = [], [], [], []
    available = completed(data)
    for L, cases in CASES.items():
        runs, incident = {}, {}
        for name in cases:
            if name not in ARCHIVE and name not in available:
                print("No measurement for", name)
                continue
            d = read_map(name, DATA if name in ARCHIVE else data)
            s = ARCHIVE[name] if name in ARCHIVE else json.loads((data / f"{name}_summary.json").read_text())
            m = s["meta"]
            assert s["name"] == name
            assert (m["L_um"], m["fp_echo"], m["use_mw"], m["W_mw_um"]) == (L, 0, 1, 11)
            assert (m["w0_um"], m["dr_nm"], m["Nk"], m["M_lin"], m["model"]) == (2.5,100,32,12,"A")
            assert m["sr"] == (2 if name in (cases[1], cases[3]) else 4)
            assert (m["eps_act"], m["eps_ret"], m["E0_Vm"], m["T2_fs"]) == (.001, .0005, 4.32e9, 8)
            assert (m["Nt"], m["dt_as"]) == (ARCHIVE[cases[0]]["meta"]["Nt"], 21.980502)
            assert (m["Nrec"], m["record_stride"], m["Rmax_um"], m["order4_z"]) == (m["Nt"], 1, 10, 1)
            assert (m["fwhm_fs"], m["lam0_um"], m["use_sbe"], m["n_shifts_bwd"]) == (24, 2, 1, 0)
            if name not in ARCHIVE:
                assert (m["t0_fs"], m["T_extra_fs"], m["eps_ret_p"]) == (85, 95, .0005)
                assert (m["aperture_um"], m["tukey_alpha"], m["theta_step_deg"]) == (8.4, .15, 1)
                assert m["dz_nm"] * m["shift_chunk"] == 80
                assert m["n_shifts_fwd"] == ARCHIVE[cases[0]]["meta"]["n_shifts_fwd"]
            if name == cases[4]:
                assert m["dz_nm"] == 40 and m["shift_chunk"] == 2
            elif name in cases[2:]:
                assert m["dz_nm"] == 20 and m["shift_chunk"] == 4
            else:
                assert m["dz_nm"] == 10
            incident[name] = m["E_in_J"]
            print(f"{name}: z step {m['dz_nm']} nm, sr={m['sr']}, T={m['T_frac']:.7f}")
            values = {}
            for side in ("T", "R"):
                for h in ORDERS:
                    b = band(d, side, h)
                    values[side, h] = b
                    old = s["h"+side][str(h)]
                    for key in ("U_J", "dUdO_0", "theta_rms_deg"):
                        np.testing.assert_allclose(b[key], old[key], rtol=1.e-5, atol=0)
                    ids = dict(case=name, L_um=L, sr=m["sr"], dz_nm=m["dz_nm"], side=side, order=h)
                    kind = interpretation(side, h, posted=name in ARCHIVE)
                    maps.append(dict(**ids, interpretation=kind, E_in_J=incident[name],
                                     U_over_incident=b["U_J"]/incident[name],
                                     **{k: v for k, v in b.items() if np.ndim(v) == 0}))
                    if side == "T":
                        if h <= 3:
                            integration.append(dict(**ids, **quadrature(d, h, b)))
                        print(f" H{h}: {b['U_J']:.6g} J  {b['dUdO_0']:.6g} J/sr"
                              f"  rms {b['theta_rms_deg']:.5f} deg  q_peak {b['q_in']:.5f}"
                              f"  local contrast {b['contrast']:.5g}  {kind}")
                    for t, a in zip(d["theta_deg"], b["profile"]):
                        profiles.append(dict(**ids, interpretation=kind, theta_deg=t,
                                             band_J_sr=a, normalized_sr_inv=a/b["U_J"]))
            runs[name] = values
        tests = [("stride_at_z10", cases[0], cases[1]), ("z10_to_z20_at_stride4", cases[0], cases[2]),
                 ("stride_at_z20", cases[2], cases[3]), ("z10_to_z20_at_stride2", cases[1], cases[3])]
        tests.append(("z10_to_z40_at_stride4", cases[0], cases[4]))
        for label, start, end in tests:
            if start not in runs or end not in runs:
                continue
            print(f"{L} um, {label} ({start} -> {end}), percent of starting value")
            for side in ("T", "R"):
                for h in ORDERS:
                    base, new = runs[start][side,h], runs[end][side,h]
                    metrics = profile_changes(base, new)
                    metrics["incident_change_pct"] = percent(incident[end], incident[start])
                    metrics["yield_per_incident_change_pct"] = percent(
                        new["U_J"]/incident[end], base["U_J"]/incident[start])
                    metrics["axis_per_incident_change_pct"] = percent(
                        new["dUdO_0"]/incident[end], base["dUdO_0"]/incident[start])
                    pairs.append(dict(L_um=L, side=side, order=h, test=label, start=start, end=end,
                                      interpretation=interpretation(side,h), **metrics))
                    if side == "T":
                        print(f" H{h} yield {metrics['yield_change_pct']:+.5f}%"
                              f"  axis {metrics['axis_change_pct']:+.5f}%"
                              f"  shape TV {metrics['shape_TV_pct']:.5f}%"
                              f"  rms {metrics['rms_change_deg']:+.5f} deg"
                              f"  joint L1 {metrics['joint_L1_pct']:.5f}%")
    return maps, pairs, profiles, integration


def render_csv(rows):
    f = io.StringIO()
    writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: format(v, ".12g") if isinstance(v, (float, np.floating)) else v
                         for k, v in row.items()})
    return f.getvalue()


def verify_csv(path, rows):
    with path.open() as f:
        saved = list(csv.DictReader(f))
    assert len(saved) == len(rows), path
    for i, (prior, current) in enumerate(zip(saved, rows)):
        assert prior.keys() == current.keys()
        for k, v in current.items():
            if isinstance(v, str):
                assert prior[k] == v, (path, i, k)
            else:
                if not np.isclose(float(prior[k]), v, rtol=1.e-8, atol=1.e-11 if "change" in k else 0):
                    raise AssertionError((path, i, k, prior[k], v))
    print("Checked", path.name, len(rows), "rows")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, default=DATA, help="directory with extracted review controls")
    which = parser.add_mutually_exclusive_group()
    which.add_argument("--write", action="store_true", help="regenerate the CSV tables from the saved maps")
    which.add_argument("--check", action="store_true", help="also verify CSV values")
    args = parser.parse_args()
    audit_archive()
    ten = compare_ten()
    maps, pairs, profiles, integration = gather(args.runs)
    for filename, rows in (("ten_um.csv", ten), ("bands.csv", maps),
                           ("changes.csv", pairs), ("profiles.csv", profiles),
                           ("quadrature.csv", integration)):
        if not rows:
            continue
        path = args.runs / filename
        if args.write:
            path.write_text(render_csv(rows))
        elif args.check:
            verify_csv(path, rows)


if __name__ == "__main__":
    main()
