#!/usr/bin/env python3
"""Numerical and reporting checks for the revised PC-009294 tables.

Run from the revised folder. Optionally pass --original PATH to compare to
the archived, unfiltered summary_points.csv. No MC trajectories are needed.
"""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from analyze import load_runs, retained_points
from run_sweep import build_tasks

HERE = Path(__file__).resolve().parent
KEY = ["N", "dist", "f_R", "f_P", "mmsd"]
SOURCE_SHA256 = "f4a19617f7c6bb7f54fab80db47b9e3ed0cf01db3cd1c85197694958ccc35cd1"
FILTERED_SHA256 = "c36743d6d449b2ef76b6cb9c79d185d18c129cc2558eda3f92322dc369b7e32f"


def read(name):
    return pd.read_csv(HERE / "data" / f"summary_{name}.csv", float_precision="round_trip")


def same(actual, expected, tol=2e-8):
    np.testing.assert_allclose(actual, expected, rtol=tol, atol=tol, equal_nan=True)


def check_cut(points, original):
    raw = (HERE / "data" / "summary_points.csv").read_bytes().replace(b"\r\n", b"\n")
    assert hashlib.sha256(raw).hexdigest() == FILTERED_SHA256
    assert len(points) == 78 and points.n_runs.sum() == 200
    assert not points.duplicated(KEY + ["phi"]).any()
    assert (points.p_swap == 0.20).all()
    assert points.phi.max() == 0.628
    decayed = points.dropna(subset=["tau1"])
    assert len(decayed) == 73 and decayed.n_runs.sum() == 189
    assert (decayed.fs1_min < np.exp(-1)).all()
    assert decayed[["tau1_1e", "aging_ratio", "log10_tau1_se"]].notna().all().all()
    assert (decayed.log10_tau1_se > 0).all()
    for log_col, col in (("log10_tau1", "tau1"), ("log10_tau2", "tau2"),
                         ("log10_tau1_1e", "tau1_1e"), ("log10_tau0", "tau0")):
        same(np.log10(points[col]), points[log_col])
    same(points.log10_tau1 - points.log10_tau0, points.log10_tau1_rel)
    same(points.tau_h2 / points.tau_h1, points.aging_ratio)
    if original:
        raw = original.read_bytes().replace(b"\r\n", b"\n")
        assert hashlib.sha256(raw).hexdigest() == SOURCE_SHA256
        src = pd.read_csv(original, float_precision="round_trip")
        removed = src.loc[src.phi == 0.638]
        assert len(src) == 79 and src.n_runs.sum() == 207
        assert len(removed) == 1 and removed.n_runs.sum() == 7
        assert removed.n_long.item() == 5 and removed.eq_max.item() == 800000
        assert pd.isna(removed.aging_ratio.item())
        pd.testing.assert_frame_equal(src.loc[src.phi != 0.638].reset_index(drop=True),
                                      points, check_exact=True)
        print("Source verified. Exactly one pooled row removed, all other values unchanged.")
        archive = original.parent.parent
        if original.parent.name == "data" and (archive/"run_sweep.py").is_file():
            # Optional source inventory check. Do not run the archived programs.
            listing = (HERE/"data"/"source_files.sha256").read_text().splitlines()
            expected = {Path(name): digest for digest, name in (line.split() for line in listing)}
            actual = {p.relative_to(archive) for p in archive.rglob("*")
                      if p.is_file() and "__pycache__" not in p.parts}
            assert set(expected) == actual
            for name, digest in expected.items():
                assert hashlib.sha256((archive/name).read_bytes()).hexdigest() == digest
            assert not any(p.name.endswith(("_dyn.csv", "_meta.json", "_struct.csv")) for p in actual)
            driver = ast.parse((archive/"run_sweep.py").read_text())
            assert not any(isinstance(v, ast.Constant) and v.value == "pilot" for v in ast.walk(driver))
            print(f"Original {len(expected)}-file inventory matches. No per-run outputs or pilot stage.")

    # Test both exclusion paths, including data that would fail if read first.
    trial = pd.concat([points, points.iloc[[0]].assign(phi=0.638)], ignore_index=True)
    pd.testing.assert_frame_equal(retained_points(trial), points)
    with tempfile.TemporaryDirectory() as directory:
        for i, eq in enumerate([150000, 150000, 300000, 300000, 300000, 800000, 800000]):
            prefix = Path(directory) / f"old{i}"
            prefix.with_name(prefix.name + "_meta.json").write_text(
                json.dumps({"phi": 0.638, "eq_sweeps": eq}))
            prefix.with_name(prefix.name + "_dyn.csv").touch()
        assert not load_runs(directory)
        for stage in ("prod_main", "prod_controls", "prod_fss_dist", "validation", "mmsd_check"):
            tasks = build_tasks(stage, directory)
            assert tasks and all(float(a[a.index("--phi") + 1]) != 0.638 for _, a, _ in tasks)
    print("Retained 78 groups / 200 trajectories, 73 decays / 189 trajectories. Cut guards OK.")


def geometry(points):
    # Reconstruct the stratified diameter moments, BMCSL and periodic k shells.
    for (n, law), sub in points.groupby(["N", "dist"]):
        u = (np.arange(n) + 0.5) / n
        if law == "power3":
            sigma = (1 - u * (1 - 0.44889**2))**(-0.5)
        else:
            sigma = 1 + (u-0.5) * np.sqrt(12) * 0.23
        sigma /= sigma.mean()
        m2, m3 = np.mean(sigma**2), np.mean(sigma**3)
        phi = sub.phi.to_numpy()
        h = 1 - phi
        z = 1/h + 3*phi*m2/(h*h*m3) + phi**2 * m2**3 * (3-phi)/(m3*m3*h**3)
        same(sub.Z_BMCSL, z)
        if n == 512 and law == "power3":
            focus = sub.query("mmsd == 0 and f_R == 0").dropna(subset=["tau1"])
            lengths = (np.pi*n*m3/(6*focus.phi.to_numpy()))**(1/3)
            k = 6.2831853
            limit = int(np.ceil((k+0.8)*lengths.max()/(2*np.pi)))
            axis = np.arange(-limit, limit+1)
            # Include both signs and take the 24 closest vectors, equivalent
            # in magnitude to selecting 12 from one half of the reciprocal grid.
            norm = np.sqrt(sum(g*g for g in np.meshgrid(axis, axis, axis))).ravel()
            means = []
            for box in lengths:
                shell = norm * 2*np.pi/box
                means.append(np.mean(shell[np.argsort(abs(shell-k))[:24]]))
            print(f"Main k1 range {min(means):.6f}–{max(means):.6f}. BMCSL values checked.")


def direct_fit(x, y, target):
    """Independent centered polynomial fit and derivative in physical units."""
    cols = np.argsort(abs(y-target))[:5]
    xx, yy = x[cols], y[cols]
    assert yy.min() <= target <= yy.max()
    q = np.polynomial.Polynomial.fit(xx, yy-target, 2)
    root = brentq(q, xx.min(), xx.max(), xtol=1.e-14)
    return root, root * q.deriv()(root)


def check_slopes(points, table, rel=False):
    clock = "log10_tau1_rel" if rel else "log10_tau1"
    target_col = "log10_rel_star" if rel else "log10_tau_star"
    suff = "_rel" if rel else ""
    by_key = {k: g.sort_values("phi") for k, g in points.groupby(KEY)}
    for row in table.to_dict("records"):
        group = by_key[tuple(row[k] for k in KEY)].dropna(subset=[clock])
        t = row[target_col]
        y = group[clock].to_numpy()
        phi = group.phi.to_numpy()
        assert y.min() <= t <= y.max()
        assert np.all(np.diff(y) > 0)
        left = np.searchsorted(y, t) - 1
        same([row["phi_lo"], row["phi_hi"]], phi[left:left+2])
        same(np.fromstring(row["fit_phi"], sep=" "), np.sort(phi[np.argsort(abs(y-t))[:5]]))
        for metric, col in [("phi", "phi"), ("Z", "Z_exp"), ("Zb", "Z_BMCSL")]:
            x = group[col].to_numpy()
            root, slope = direct_fit(x, y, t)
            same(row[f"m_{metric}{suff}_quad"], slope)
            if not rel or metric != "Zb":
                same(row[f"{metric}_g{suff}_quad"], root)
            if metric != "Zb" and not rel:
                u, v = x[left:left+2]
                dy = y[left+1] - y[left]
                same(row[f"m_{metric}_lin"], u*dy/(v-u) + t-y[left])
        assert row["n_phi"] <= row["n_bracket"] <= row["nboot"]
        assert row["n_Z"] <= row["n_bracket"]
    print(f"Independently checked {len(table)} {target_col} rows, including brackets and roots.")


def repeated_slopes(x, curves, t):
    """Check the slope bootstrap independently by solving on x in [-1,0].

    For each distinct five-point window, solve all right-hand sides at
    once. The rising branch of q(u)=t has derivative sqrt(discriminant).
    """
    curves = curves[(curves.min(axis=1) <= t) & (curves.max(axis=1) >= t)]
    near = np.sort(np.argsort(abs(curves - t), axis=1)[:, :5], axis=1)
    result = []
    for idx in np.unique(near, axis=0):
        chosen = curves[(near == idx).all(axis=1)][:, idx]
        xx = x[idx]
        scale = np.ptp(xx)
        u = (xx - xx.max())/scale
        design = np.column_stack((np.ones_like(u), u, u**2))
        c, b, a = np.linalg.lstsq(design, (chosen-t).T, rcond=None)[0]
        with np.errstate(invalid="ignore", divide="ignore"):
            deriv = np.sqrt(b*b-4*a*c)
            root = -2*c/(b+deriv)
        use = (root >= -1) & (root <= 0)
        result.extend(((xx.max()/scale + root[use])*deriv[use]).tolist())
    return np.array(result)


def error_audit(points, raw, rel):
    """Replay the published seed stream and compare with more draws at 5.5."""
    rng, check_rng = np.random.default_rng(123), np.random.default_rng(9294)
    results = []
    raw_groups = dict(list(raw.groupby(KEY)))
    rel_groups = dict(list(rel.groupby(KEY)))
    for key, group in points.groupby(KEY):
        n, dist, fr, fp, mmsd = key
        group = group.sort_values("phi")
        ok = group.log10_tau1.notna().to_numpy()
        data = group.loc[ok]
        y = data.log10_tau1.to_numpy()
        se = group.log10_tau1_se.fillna(0.0).to_numpy()
        for row in raw_groups[key].itertuples():
            t = row.log10_tau_star
            draws = rng.normal(0, se, (row.nboot, 2, len(se)))
            if (n, dist, fr, mmsd) != (512, "power3", 0, 0) or t not in (5.5, 5.7):
                continue
            sims = y + draws[:, 0, :][:, ok]
            big = y + check_rng.normal(0, se[ok], (20000, len(y)))
            for metric, col in [("phi", "phi"), ("Z", "Z_exp"), ("Zb", "Z_BMCSL")]:
                x = data[col].to_numpy()
                values = repeated_slopes(x, sims, t)
                same(values.std(), getattr(row, "m_" + metric + "_se"))
                assert len(values) == getattr(row, "n_" + metric)
                if metric in ("phi", "Z"):
                    # Independent two-point check. Find the first measured
                    # interval straddling the target in each simulated curve.
                    ms = []
                    for curve in sims:
                        pairs = np.flatnonzero((curve[:-1] <= t) & (curve[1:] >= t))
                        if pairs.size:
                            i = pairs[0]
                            dy = curve[i+1] - curve[i]
                            dx = x[i+1] - x[i]
                            crossing = x[i] + dx * (t - curve[i]) / dy
                            ms.append(crossing * dy / dx)
                    assert len(ms) == row.n_bracket
                    same(np.std(ms), getattr(row, "m_" + metric + "_lin_se"))
                check = repeated_slopes(x, big, t)
                # First-order propagation at the measured points. It holds
                # the local window fixed and lacks the edge cut for draws.
                grad = []
                for dy in 1e-5 * np.eye(len(y)):
                    grad.append((direct_fit(x, y+dy, t)[1] - direct_fit(x, y-dy, t)[1])/2e-5)
                results.append({"target": t, "f_P": fp, "coordinate": metric,
                                "n_used_400": len(values), "se_400": values.std(),
                                "n_used_20000": len(check), "se_20000": check.std(),
                                "se_linearized": np.linalg.norm(se[ok]*grad)})
        for row in rel_groups[key].itertuples():
            rng.normal(0, se, (row.nboot, len(se)))
    frame = pd.DataFrame(results)
    assert len(frame) == 18 and set(raw.nboot) == {400}
    return frame


def pressure_audit(points):
    """Propagate the supplied pressure SE only for the corresponding Z_lin.

    This is a sensitivity calculation. It does not infer missing Z_exp errors.
    Assume that distinct state points are independent. The low/high columns
    allow the within-point correlation of time and pressure to vary in [-1,1].
    """
    main = points.query("N==512 and dist=='power3' and f_R==0 and mmsd==0").dropna(subset=["tau1"])
    rows = []
    for fp, g in main.groupby("f_P"):
        target = 5.5
        g = g.loc[(g.log10_tau1-target).abs().nsmallest(5).index].sort_values("phi")
        x, y = g.Z_lin.to_numpy(), g.log10_tau1.to_numpy()
        sz, sy = g.Z_se.to_numpy(), g.log10_tau1_se.to_numpy()
        m = direct_fit(x, y, target)[1]
        def contributions(h):
            dy, dx = [], []
            for step in h * np.eye(len(x)):
                dx.append((direct_fit(x+step, y, target)[1]-direct_fit(x-step, y, target)[1])/(2*h))
                dy.append((direct_fit(x, y+step, target)[1]-direct_fit(x, y-step, target)[1])/(2*h))
            return np.abs(sy*dy), np.abs(sz*dx)

        a, b = contributions(1.e-5)
        same((a, b), contributions(5.e-6))
        rows.append({"target": target, "f_P": fp, "pressure": "Z_lin",
                     "m_Z_quad": m, "se_time": np.linalg.norm(a),
                     "se_pressure": np.linalg.norm(b),
                     "se_uncorrelated": np.linalg.norm(np.r_[a, b]),
                     "se_lower": np.linalg.norm(a-b), "se_upper": np.linalg.norm(a+b)})
    estimates = pd.DataFrame(rows)
    alternate = read("sensitivity").query("target==5.5 and mmsd==0 and method=='linear_contact'").sort_values("f_P")
    same(estimates.m_Z_quad, alternate.m_Z)
    return estimates


def check_reports(points, raw, rel, model, paired):
    results = json.loads((HERE / "result.json").read_text())
    assert results["verdict"] == "partial"
    doc_names = ("solution.md", "README.md", "ISSUE.md", "issue.md")
    docs = {name: (HERE / name).read_text() for name in doc_names}
    assert docs["ISSUE.md"] == docs["issue.md"], "ISSUE.md and issue.md must stay synchronized"
    response_text = (HERE / "RESPONSE.md").read_text()
    # Guard against stale Round-1 text or withdrawn overbroad claim in main docs.
    for forbidden in ("21.58", "3.53", "no resolved drop", "no consistent reduction"):
        for name, text in docs.items():
            assert forbidden not in text, f"Forbidden stale phrase {forbidden!r} in {name}"
        assert forbidden not in results["claim"], f"Forbidden stale phrase {forbidden!r} in result.json claim"

    texts = list(docs.values()) + [results["claim"].replace("+/-", "±")]
    main = raw.query("N==512 and dist=='power3' and f_R==0 and mmsd==0 and log10_tau_star==5.5")
    main = main.set_index("f_P")
    assert sorted(main.index) == [0., 0.5, 0.8]
    assert len(results["results"]) == 3
    for rec in results["results"]:
        fp = rec["f_P"]
        row = main.loc[fp]
        same(rec["phi_g_pchip"], round(row.phi_g, 4))
        same(rec["phi_g_quad"], round(row.phi_g_quad, 4))
        for k in ("m_phi", "m_Z", "m_Zb"):
            value, se = row[k+"_quad"], row[k+"_se"]
            pct = 100 * (value/main.loc[0, k+"_quad"]-1)
            same(rec[k], round(value, 2))
            same(rec[k+"_pct"], round(pct, 1))
            if k != "m_Zb":
                same(rec[k+"_se"], round(se, 2))
            token = f"{value:.2f}" if k == "m_Zb" else f"{value:.2f} ± {se:.2f}"
            for text in texts:
                assert token in text, token
                if fp != 0:
                    assert f"{pct:+.1f}%" in text
    # Verify archived mmsd=1 control is reported in JSON and primary docs.
    arch_mmsd1 = results["archived_mmsd1_control"]
    for t_str, t_val in (("5.0", 5.0), ("5.3", 5.3)):
        r0 = raw.query("N==512 and dist=='power3' and f_R==0 and f_P==0 and mmsd==0 and log10_tau_star==@t_val").iloc[0]
        r1 = raw.query("N==512 and dist=='power3' and f_R==0 and f_P==0.5 and mmsd==1 and log10_tau_star==@t_val").iloc[0]
        rec = arch_mmsd1["targets"][t_str]
        same(rec["m_phi"], round(r1.m_phi_quad, 2))
        same(rec["m_phi_se"], round(r1.m_phi_se, 2))
        same(rec["m_phi_pct"], round(100 * (r1.m_phi_quad / r0.m_phi_quad - 1), 1))
        same(rec["m_Z"], round(r1.m_Z_quad, 2))
        same(rec["m_Z_se"], round(r1.m_Z_se, 2))
        same(rec["m_Z_pct"], round(100 * (r1.m_Z_quad / r0.m_Z_quad - 1), 1))
        tok_phi = f"{r1.m_phi_quad:.2f} ± {r1.m_phi_se:.2f}"
        for name in ("solution.md", "ISSUE.md", "README.md"):
            assert tok_phi in docs[name], f"Missing archived mmsd=1 token {tok_phi} in {name}"
        assert f"{r1.m_phi_quad:.2f}" in response_text
    upper = results["upper_reference"]
    at_upper = raw.query("N==512 and dist=='power3' and f_R==0 and mmsd==0 and log10_tau_star==5.7")
    at_upper = at_upper.sort_values("f_P")
    same(upper["log10_tau_star"], 5.7)
    same(upper["f_P"], at_upper.f_P)
    for metric in ("m_phi", "m_Z", "m_Zb"):
        values = at_upper[metric+"_quad"]
        same(upper[metric], values.round(2))
        same(upper[metric+"_pct"], (100*(values/values.iloc[0]-1)).round(1))
        if metric+"_se" in upper:
            same(upper[metric+"_se"], at_upper[metric+"_se"].round(2))
    for col in ("n_phi", "n_Z"):
        same(upper["accepted_draws_phi_and_Z"], at_upper[col])
    for row in paired.itertuples():
        same(row.difference, row.restricted - row.baseline)
        same(row.difference_se, np.hypot(row.restricted_se, row.baseline_se))
        same(row.percent, 100*row.difference/row.baseline)
    for fp in main.index:
        s = points.query("N==512 and dist=='power3' and f_R==0 and mmsd==0 and f_P==@fp").dropna(subset=["tau1"])
        m = model.query("N==512 and dist=='power3' and f_R==0 and mmsd==0 and f_P==@fp").iloc[0]
        assert m.n_pts == len(s) == 7
        same([m.phi_min, m.phi_max], [s.phi.min(), s.phi.max()])
        same([m.log10_tau_max, m.log10_rel_max], [s.log10_tau1.max(), s.log10_tau1_rel.max()])
        vft = m.phi_vft_A + m.phi_vft_B/(m.phi_vft_xc - s.phi)
        mct = m.phi_mct_A - m.phi_mct_gamma * np.log10(m.phi_mct_xc - s.phi)
        same(m.phi_vft_rmse, np.mean((vft-s.log10_tau1)**2)**0.5)
        same(m.phi_mct_rmse, np.mean((mct-s.log10_tau1)**2)**0.5)
    assert raw.query("N==512 and dist=='power3' and f_R==0 and f_P==0").log10_tau_star.max() == 5.7
    assert rel.query("N==512 and dist=='power3' and f_R==0 and f_P==0").log10_rel_star.max() == 1.9
    assert not len(paired.query("clock=='relative' and target>1.9"))
    for path in ("fig1_tau_and_angell", "fig2_fragility_vs_taustar",
                 "fig3_decoupling_and_fss", "fig4_eos_and_chi4"):
        assert (HERE / "figures" / (path + ".png")).read_bytes().startswith(b"\x89PNG")
    print("Reported values, percentages, model residuals and target coverage checked.")


def check_endpoints(points):
    """Independently reconstruct the substitutions from the two check tables."""
    base = points.query("N==512 and dist=='power3' and mmsd==0 and f_R==0 and f_P==0")
    base = base.sort_values("phi").set_index("phi", drop=False)
    pts = pd.read_csv(HERE / "data/endpoint_points.csv", float_precision="round_trip")
    slopes = pd.read_csv(HERE / "data/endpoint_slopes.csv", float_precision="round_trip")
    assert len(slopes) == 72 and not slopes.duplicated(["profile", "time", "target"]).any()
    current = pts[pts.profile != "archive"].set_index("profile")
    same(pts.aging_ratio, pts.tau_h2 / pts.tau_h1)
    same(current.aging_ratio_1e, current.tau_h2_1e / current.tau_h1_1e)
    assert current.aging_ratio_1e.notna().all()
    for phi in (0.615, 0.628):
        single = current[(current.phi == phi) & current.seed.notna()]
        assert len(single) == 2
        same(current.loc[f"replace_{phi}", "Z_exp"], single.Z_exp.mean())
    for row in slopes.itertuples():
        if row.profile == "archive":
            use = []
        elif row.profile == "replace_both":
            use = ["replace_0.615", "replace_0.628"]
        elif row.profile.startswith("pair_"):
            use = ["seed_" + seed for seed in row.profile.split("_")[1:]]
        else:
            use = [row.profile]
        clock = {"KWW": "log10_tau1", "1/e": "log10_tau1_1e"}[row.time]
        r = base.copy()
        for key in use:
            v = current.loc[key]
            r.loc[v.phi, [clock, "Z_exp"]] = [v[clock], v.Z_exp]
        assert row.bracketed and r[clock].min() <= row.target <= r[clock].max()
        for metric, x, y in (("phi_quad", r.phi, r[clock]), ("Z_quad", r.Z_exp, r[clock]),
                             ("Zb_quad", r.Z_BMCSL, r[clock]),
                             ("Z_quad_time_only", base.Z_exp, r[clock]),
                             ("Z_quad_pressure_only", r.Z_exp, base[clock])):
            saved = getattr(row, "m_" + metric)
            if np.isnan(saved):
                # The observations can bracket the target even though the
                # smoothed polynomial falls short at the last measured x.
                idx = np.argsort(abs(y.to_numpy() - row.target))[:5]
                xx, yy = x.to_numpy()[idx], y.to_numpy()[idx]
                q = np.polynomial.Polynomial.fit(xx, yy-row.target, 2)
                assert not any(abs(v.imag)<1e-10 and xx.min() <= v.real <= xx.max()
                               for v in q.roots())
            else:
                _, m = direct_fit(x.to_numpy(), y.to_numpy(), row.target)
                same(saved, m)
    print("Checked all 72 endpoint rows, including individual pairings and pressure substitutions.")


def check_mmsd(points):
    """Independently reconstruct the paired step-rule check tables and JSON summary."""
    mpts = pd.read_csv(HERE / "data/mmsd_points.csv", float_precision="round_trip")
    paired = pd.read_csv(HERE / "data/mmsd_paired.csv", float_precision="round_trip")
    slopes = pd.read_csv(HERE / "data/mmsd_slopes.csv", float_precision="round_trip")
    assert not slopes.duplicated(["series", "clock", "target"]).any()

    pooled = {m: mpts.query("profile=='pooled' and mmsd==@m").sort_values("phi") for m in (0, 1)}
    for m in (0, 1):
        assert len(pooled[m]) == 6
        same(pooled[m].phi, [0.50, 0.53, 0.55, 0.57, 0.585, 0.595])
        assert (pooled[m].n_runs == 5).all()
        same(pooled[m].aging_ratio, pooled[m].tau_h2 / pooled[m].tau_h1)
        same(pooled[m].aging_ratio_1e, pooled[m].tau_h2_1e / pooled[m].tau_h1_1e)

    # Check paired means against individual seed differences
    indiv = paired.loc[~paired.seed.isin(["mean", "se"])]
    means = paired.loc[paired.seed == "mean"].set_index("phi")
    for phi, sub in indiv.groupby("phi"):
        assert len(sub) == 5
        same(means.loc[phi, "d_log10_tau1"], (sub["y_mmsd1"] - sub["y_mmsd0"]).mean())

    # Independently check quadratic slopes for new_mmsd0, new_mmsd1, and truncated win5 series
    win5 = [0.50, 0.53, 0.55, 0.57, 0.585]
    arch_1 = points.query("N==512 and dist=='power3' and f_R==0 and f_P==0.5 and mmsd==1").dropna(subset=["tau1"]).sort_values("phi")
    series_map = {
        "new_mmsd0": pooled[0],
        "new_mmsd1": pooled[1],
        "new_mmsd0_win5": pooled[0].loc[pooled[0].phi.isin(win5)],
        "new_mmsd1_win5": pooled[1].loc[pooled[1].phi.isin(win5)],
        "archive_mmsd1_plus_0.595": pd.concat([arch_1, pooled[1].loc[np.isclose(pooled[1].phi, 0.595)]], ignore_index=True).sort_values("phi"),
    }
    checked_rows = 0
    for name, df_s in series_map.items():
        for row in slopes.query("series==@name").itertuples():
            col_y = "log10_tau1" if row.clock == "sweeps" else "log10_tau1_rel"
            y = df_s[col_y].to_numpy(float)
            for metric, col_x in (("phi", "phi"), ("Z", "Z_exp"), ("Zb", "Z_BMCSL")):
                x = df_s[col_x].to_numpy(float)
                root, slope = direct_fit(x, y, row.target)
                same(getattr(row, f"m_{metric}_quad"), slope)
                if metric != "Zb":
                    same(getattr(row, f"{metric}_g_quad"), root)
            checked_rows += 1

    # Verify result.json mmsd_check numbers match tables
    res = json.loads((HERE / "result.json").read_text())["mmsd_check"]
    assert not res["included_in_primary_pool"]
    assert res["n_seeds"] == 5 and res["n_trajectories"] == 60
    for sname in ("new_mmsd0", "new_mmsd1"):
        for t_str, t_val in (("5.0", 5.0), ("5.3", 5.3), ("5.5", 5.5), ("5.7", 5.7)):
            row = slopes.query("series==@sname and clock=='sweeps' and target==@t_val").iloc[0]
            rec = res[sname]["sweeps"][t_str]
            same(rec["m_phi"], round(float(row.m_phi_quad), 2))
            same(rec["m_phi_se"], round(float(row.m_phi_se), 2))
            same(rec["m_Z"], round(float(row.m_Z_quad), 2))
            same(rec["m_Z_se"], round(float(row.m_Z_se), 2))
    assert (HERE / "figures" / "fig6_step_rule_check.png").read_bytes().startswith(b"\x89PNG")
    print(f"Checked paired step-rule tables ({checked_rows} independent slope rows) and JSON summary.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--original", type=Path, help="optional unfiltered summary_points.csv")
    ap.add_argument("--write-errors", action="store_true", help="regenerate summary_errors.csv")
    args = ap.parse_args()
    pts, raw, rel = read("points"), read("fragility"), read("fragility_rel")
    check_cut(pts, args.original)
    geometry(pts)
    check_slopes(pts, raw)
    check_slopes(pts, rel, rel=True)
    for name, table in [("errors", error_audit(pts, raw, rel)),
                        ("pressure_errors", pressure_audit(pts))]:
        print(table.round(5).to_string(index=False))
        if args.write_errors:
            table.to_csv(HERE / "data" / f"summary_{name}.csv", index=False)
        else:
            pd.testing.assert_frame_equal(read(name), table, check_exact=False, rtol=1.e-6, atol=1.e-7)
    check_reports(pts, raw, rel, read("models"), read("comparisons"))
    if (HERE / "data/endpoint_slopes.csv").exists():
        check_endpoints(pts)
    if (HERE / "data/mmsd_slopes.csv").exists():
        check_mmsd(pts)
    print("Revision checks passed.")


if __name__ == "__main__":
    main()
