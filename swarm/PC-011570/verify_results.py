"""Audit the numbers in the revised PC-011570 manuscript, without a full rerun.

The synthetic window errors use the per-mode records, independently of the
method summaries. The main glass data are archived aggregates. Only the small
post-correction example has a configuration and mode records for reanalysis.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import scipy.linalg as la
from scipy.special import ndtr

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"


def read(path):
    return json.loads(path.read_text())


def close(x, y, tol=5e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def pearson(x, y):
    """Correlation of two nonconstant vectors, or None for an undefined r."""
    if np.std(x) <= 1e-10 or np.std(y) <= 1e-10:
        return None
    a, b = x - x.mean(), y - y.mean()
    return float((a @ b) / (la.norm(a)*la.norm(b)))


def check_controls():
    r = read(DATA / "review_checks.json")
    print("§§3.1–3.2. Small checks (recompute using review_checks.py)")
    for case in r["uniform_plants"]:
        print("unit", case["dim"], "D", case["positive_nonunit"],
              "non-unit eigenvalues, residual", case["max_relative_raw_residual"],
              "ranks", list(case["rank_by_cut"].values()))
        assert case["max_relative_raw_residual"] < 1e-13
        assert case["max_abs_weight_error_all_nonunit"] < 1e-13
    for row in r["resonance"]:
        close(row["w_plus"] + row["w_minus"], 1.)
        if row["t"] == .5:
            print("Lambda", row["Lambda"], "w_minus", row["w_minus"],
                  "scaled correction", row["scaled_correction"])
    for s in (.35, .50, .70):
        group = [v for v in r["hosts"] if v["sigma_k"] == s]
        assert [v["seed"] for v in group] == list(range(5))
        ratios = [v["lambda_max_over_med"] for v in group]
        print(f"sigma={s:.2f}  upper bound={1/(1-s):.6f}  "
              f"max/median range {min(ratios):.3f}–{max(ratios):.3f}")
        for k in ("1.5", "2.0", "3.0"):
            rows = [v["cuts"][k] for v in group]
            ranks = [v["rank"] for v in rows]
            ranges = []
            for name in ("integral_d", "integral_v", "direct_d"):
                xs = [v[name] for v in rows]
                ranges.append(f"{name}={min(xs):.5f}–{max(xs):.5f}")
            print(f"  k={k}  {ranks}", *ranges)


def check_subtraction(case, grid, w, y):
    """Rebuild the four acoustic comparisons from the retained fit coefficients."""
    import decomp_methods as dm
    d, n, kD = case["dim"], case["N"], case["k_D"]
    box = (np.sqrt(n)*np.array([1., np.sqrt(3.)/2]) if d == 2 else
           np.full(3, round((n/4.)**(1/3))))
    close(n/np.prod(box), case["rho"])
    sigma = case["sigma_w"]
    def restored(name):
        fit = case["disp_fits"][name]
        assert fit["model"] in ("linear", "bvk")
        a = fit["params"][1] if fit["model"] == "bvk" else 0.
        return dict(fit, fn=lambda q: fit["c"] * q / np.sqrt(1 + a*q*q))
    g = (grid >= case["w_lo"]) & (grid <= case["w_hi"])
    total = dm.kde_spectrum(w, np.ones_like(w), grid, sigma, norm=n)
    truth = dm.kde_spectrum(w, y, grid, sigma, norm=n)
    for tag, key in (("lin", "sub_debye"), ("bvk_iw", "sub_iw_nl"),
                     ("bvk_sq", "sub_nl_cont"), ("bvk_sq", "sub_nl_disc")):
        s, l = restored("s_"+tag), restored("l_"+tag)
        if key == "sub_nl_disc":
            ref = dm.discrete_ph_dos(grid, box, n, s, l, kD, sigma)
        else:
            ref = dm.continuum_ph_dos(grid, d, case["rho"], s, l, kD)
        measured = np.trapezoid((total-ref)[g], grid[g])
        target = np.trapezoid(truth[g], grid[g])
        m = case["methods"][key]
        close([measured, target], [m["int_est"], m["int_true"]])
        if case["N_d"]:
            close(measured/target-1, m["rel_int_err"])


def check_synthetic(path):
    """Use dot products with Gaussian kernels, then integrate independently."""
    sb = read(path / "synthetic_benchmark.json")
    pairs = [r for r in read(DATA / "review_checks.json")["resonance"]
             if r["Lambda"] == 100 and r["t"] > 0]
    assert len(sb["analytical_2x2"]) == len(pairs) == 4
    for row, p in zip(sb["analytical_2x2"], pairs):
        close(row["V_over_w02"], p["t"])
        close(row["A_d_minus"], p["w_minus"])
        close(row["A_d_plus"], p["w_plus"])
        close(row["analytic_d_minus_approx"], .5 + p["t"]/p["Lambda"])
        print("pair: t, w_d-, w_d+, w_v-", *(f"{row[k]:.5f}" for k in
                                              ("V_over_w02", "A_d_minus", "A_d_plus", "A_v_minus")))
    print("§3.3. Synthetic rank, correlation, spectral MAE, integrals and endpoint check")
    deviations = []
    with np.load(path / "synthetic_modes.npz", allow_pickle=False) as arrays:
        assert set(arrays.files) == {c["label"] for c in sb["cases"]}
        for c in sb["cases"]:
            name, n, d, nd = c["label"], c["N"], c["dim"], c["N_d"]
            values = arrays[name]
            assert values.shape == (d*(n-1), len(sb["mode_columns"]))
            v = dict(zip(sb["mode_columns"], values.T))
            w, y = v["omega"], v["true"]
            assert np.all(np.diff(w) >= 0) and w.min() > 0
            close(y.sum(), nd)
            assert y.min() >= 0 and y.max() <= 1.
            assert np.isfinite(values).all()
            lo, hi, sigma = c["w_lo"], c["w_hi"], c["sigma_w"]
            inside = (lo <= w) & (w <= hi)
            grid = np.linspace(.05, 1.65, 161) if d == 2 else np.linspace(.05, 1.85, 181)
            g = grid[(grid >= lo) & (grid <= hi)]
            check_subtraction(c, grid, w, y)
            mixed = (y[inside] > .1) & (y[inside] < .9)
            close(mixed.mean(), c["frac_mixed"])
            # Kernel values per particle and exact window mass per mode.
            K = np.exp(-.5*((g[:, None]-w)/sigma)**2)/(n*sigma*np.sqrt(2*np.pi))
            z = (ndtr((hi-w)/sigma)-ndtr((lo-w)/sigma))/n
            true_curve = (K * y).sum(axis=1)
            truth = np.trapezoid(true_curve, g)
            print(f"{name}  rank={list(c['A_M_Q'].values())[:3]}  I_true={truth:.6f}  "
                  f"median={c['A_lam_ph']:.6f}  max={c['A_lam_max']:.6f}  "
                  f"sampled=[{g[0]:.2f},{g[-1]:.2f}]")
            if not nd:
                assert c["A_lam_max"] <= 1/(1-c["sigma_k"]) + 1e-10
                assert c["A_M_Q"]["1.5"] == 0
                print("   host CR, MF", *(f"{c['methods'][k]['int_est']:.6f}"
                                           for k in ("cr_nl", "sq_mf")))
            assert c["max_conservation_err"] < 1e-10
            print(f"   intermediate weights={mixed.sum()}/{inside.sum()} "
                  f"max true in window={y[inside].max():.6f}")
            v["pr_010"] = (v["PR"] < .10).astype(float)
            keys = ["A_d_15", "A_d_2", "A_v_2", "pr_010"]
            # The full benchmark additionally exports two diagnostic weights.
            if "cr_nl" in v:
                keys.extend(("cr_nl", "sq_mf"))
            else:
                for key in ("cr_nl", "sq_mf"):
                    m = c["methods"][key]
                    close(truth, m["int_true"])
                    if nd:
                        close(m["int_est"]/truth-1, m["rel_int_err"])
                        print(f"   {key} summary: r={m['pearson_r']} error={100*m['rel_int_err']:+.1f}%")
            for key in keys:
                x = v[key]
                assert 0 <= x.min() and x.max() <= 1
                cut = "1.5" if key == "A_d_15" else "2.0"
                if key.startswith("A_"):
                    close(x.sum(), c["A_M_Q"][cut])
                m = c["methods"][key]
                estimate = (K * x).sum(axis=1)
                integral = np.trapezoid(estimate, g)
                mae = np.abs(estimate-true_curve).mean()
                r = pearson(y[inside], x[inside])
                close([truth, integral, mae], [m["int_true"], m["int_est"], m["mae_D"]])
                if r is None:
                    assert m["pearson_r"] is None
                else:
                    close(r, m["pearson_r"])
                if not nd:
                    assert m["rel_int_err"] is None
                    continue
                rel = 100*(integral/truth-1)
                close(rel, 100*m["rel_int_err"])
                if key.startswith("A_d"):
                    exact = 100*((z @ x)/(z @ y)-1)
                    deviations.append(abs(exact-rel))
                    rank = c["A_M_Q"][cut]
                    overlap = c["A_d_overlap_trace"][cut]
                    assert 0 <= overlap <= min(nd, rank) + 1e-9
                    print(f"   {key}: r={r:.6f} maeD={mae:.6f} I={integral:.6f} "
                          f"grid={rel:+.3f}% exact_limits={exact:+.3f}% "
                          f"overlap={overlap:.5f}/{rank}")
                else:
                    print(f"   {key}: r={r if r is not None else 'undefined'} error={rel:+.1f}%")
            if nd and c["gamma_h"] == 1:
                subs = ("sub_debye", "sub_iw_nl", "sub_nl_cont", "sub_nl_disc")
                print("   subtraction (%)", *(f"{k}={100*c['methods'][k]['rel_int_err']:+.1f}" for k in subs))
            if name == "2D_L32_sk035_g100":
                mc = sb["main_curves"]
                close(grid, mc["grid"])
                kg = np.exp(-.5*((grid[:, None]-w)/sigma)**2)/(n*sigma*np.sqrt(2*np.pi))
                for key in ("A_d_15", "A_d_2", "A_v_2", "pr_010"):
                    close(kg @ v[key], mc["D_Q_"+key])
                close(kg @ y, mc["D_true"])
                close(kg.sum(axis=1), mc["D_tot"])
    assert len(deviations) == 14
    print(f"max absolute change, exact limits vs posted grid = {max(deviations):.5f} percentage points")
    print(f"max independent additive residual = {max(c['max_conservation_err'] for c in sb['cases']):.3g}")


# All slices originally displayed in §4.3. Other saved bins enter the
# coverage check. Do not pool in the separate paired tolerance run.
ORIGINAL = {
    (2, "0.70"): {"0.30-0.80", "0.80-1.40", "1.40-2.20", "2.20-3.60"},
    (2, "0.12"): {"0.80-1.40", "1.40-2.20"},
    (3, "0.70"): {"0.45-1.00", "1.00-1.80", "1.80-2.80"},
    (3, "0.18"): {"1.00-1.80", "1.80-2.80"},
}


def glass(d, t="0.70", n=1000):
    return read(DATA / f"glass_{d}d_N{n}_Tp{t}.json")


def refit_peaks(disp, branch):
    """Linear least squares of the archived SQ peaks with their original weights."""
    fit = disp[f"fit_{branch}_odd"]
    q = np.asarray(disp["q_sq"], dtype=float)
    w = np.asarray(disp[f"w_{branch}_sq"], dtype=float)
    s = np.asarray(disp[f"w_{branch}_sq_sem"], dtype=float)
    keep = (q > 0) & (q <= fit["q_max"]) & np.isfinite(w) & (w > 0)
    q, w, s = q[keep], w[keep], s[keep]
    assert len(q) == fit["n_pts"]
    s = np.where(s > 1e-6*w, s, .01*w)
    X = np.column_stack([q, q**3]) if fit["model"] == "odd_cubic" else q[:, None]
    params = la.lstsq(X/s[:, None], w/s)[0]
    close(params, fit["params"], tol=1e-6)
    close(np.mean((w-X @ params)**2)**.5, fit["rmse"], tol=1e-6)
    print(f"   {branch} branch: {len(q)} shells, {q.min():.6f} to {q.max():.6f}")


def check_glasses():
    print("§4. Archived glass comparisons at N=1000")
    old, all_bins, ratios, ratios5 = [], [], [], []
    count = 0
    with (DATA / "glass_spectra.csv").open() as stream:
        csv_rows = list(csv.DictReader(stream))
    assert len(csv_rows) == 6*75
    for dim, temps in ((2, ("0.70", "0.40", "0.12")), (3, ("0.70", "0.45", "0.18"))):
        for t in temps:
            data = glass(dim, t)
            assert data["n_neg_total"] == data["n_shear_unstable"] == 0
            assert data["max_grms"] < 1.e-12
            fit = data["disp"]
            f = fit["fit_s_odd"]
            fl = fit["fit_l_odd"]
            if dim == 3:
                assert fl["model"] == "linear" and fl["n_pts"] == 1
            print(f"{dim}D Tp={t}  n={data['n_cfg']}  cs_el={data['elastic']['cs_el_mean']:.5f}  "
                  f"IW cs,xi={fit['fit_s_iw_bvk']['c']:.5f},{fit['fit_s_iw_bvk']['xi']:.5f}  "
                  f"SQ cs,b={f['params']}  rmse={f['rmse']:.5f}  cl={fl['c']:.5f} ({fl['n_pts']} shells)")
            for branch in ("s", "l"):
                refit_peaks(fit, branch)
            s = data["spectra"]
            g = np.asarray(s["grid"])
            table = [row for row in csv_rows if row["Tp"] == t and int(row["dim"]) == dim]
            assert len(table) == len(g)
            for key, col in (("omega", "grid"), ("D", "D_tot"), ("D_ph_el_Debye", "D_ph_deb_el"),
                             ("D_ph_SQ_cont", "D_ph_nl_odd"), ("D_ph_SQ_disc", "D_ph_nl_disc"),
                             ("D_PR_010", "D_Q_pr_010")):
                close([float(row[key]) for row in table], s[col])
            for k in (2, 3, 5, 8):
                dq = np.array([float(row[f"D_Q_k{k}"]) for row in table])
                dr = np.array([float(row[f"D_rest_k{k}"]) for row in table])
                close(dq, s[f"D_Q_A_d_{k}"])
                close(dq+dr, s["D_tot"])
                assert dr.min() >= -1e-10
            sel = (data["w_lo"] <= g) & (g <= s["w_hi_use"])
            def area(key):
                return np.trapezoid(np.asarray(s[key])[sel], g[sel])
            i = data["integrals"]
            se = data["integrals_sem"]
            close(area("D_tot"), i["tot"])
            for base in ("deb_el", "nl_odd", "nl_disc"):
                close(area("D_tot") - area("D_ph_"+base), i["sub_"+base])
                close(area("D_Q_sub_"+base), i["sub_"+base])
            print("  grid: total, A_d_2, elastic, SQ continuum/discrete",
                  *(f"{z:.6f}" for z in (area("D_tot"), area("D_Q_A_d_2"), i["sub_deb_el"],
                                          i["sub_nl_odd"], i["sub_nl_disc"])))
            norm = data["N"] * data["n_cfg"]
            print(f"  direct: total={data['n_modes_in_win']/norm:.6f}  "
                  f"PR selected={i['pr_010']*norm:.0f}/{data['n_modes_in_win']}",
                  *(f"{k}={i[k]:.6f}±{se[k]:.6f}" for k in
                    ("A_d_2", "cr_nl", "sq_adapt", "sq_mf", "pr_010")))
            assert ORIGINAL.get((dim, t), set()) <= set(data["slice_corr"])
            for sl, row in data["slice_corr"].items():
                tabulated = sl in ORIGINAL.get((dim, t), set())
                count += 1
                for cor in ("A_d_2_vs_cr", "A_d_2_vs_sq_ad"):
                    r = row.get(cor)
                    if r is not None and np.isfinite(r):
                        rec = (r, dim, t, sl, cor)
                        all_bins.append(rec)
                        if tabulated:
                            old.append(rec)
                print(f"    {'original' if tabulated else 'extra':8s} {sl} n={row['n_modes']}",
                      *(f"{row.get(key, float('nan')):.6f}" for key in
                        ("A_d_2_vs_cr", "A_d_2_vs_sq_ad", "A_d_2_vs_A_v_2", "A_d_2_vs_negPR")))
            weights = [i["A_d_"+str(k)] for k in (2, 3, 5, 8)]
            assert np.all(np.diff(weights) <= 0)
            curves = np.array([s[f"D_Q_A_d_{k}"] for k in (2, 3, 5, 8)])
            assert np.all(np.diff(curves, axis=0) <= 1e-10)
            assert np.all(curves >= 0) and np.all(curves <= np.array(s["D_tot"]) + 1e-10)
            ratios.append(weights[0]/weights[3])
            ratios5.append(weights[0]/weights[2])
            print("  cutoff sweep:", *(f"{x:.6f}" for x in weights),
                  f"2/8={ratios[-1]:.6f}  2/5={ratios5[-1]:.6f}")
    assert len(old) == 21 and count == 23 and len(all_bins) == 44
    for group, label in ((old, "Originally tabulated"), (all_bins, "All saved")):
        print(label, len(group), "finite comparisons, endpoints", min(group), max(group))
    print("2/8 range", min(ratios), max(ratios), "2/5 range", min(ratios5), max(ratios5))
    print("§5. Size diagnostics")
    sizes = [glass(2, n=n) for n in (1000, 4000, 8000)]
    for data in sizes:
        f = data["disp"]
        for method, qkey in (("sq", "q_sq"), ("iw", "q")):
            q = np.asarray(f[qkey])
            j = np.argmin(np.abs(q-.22654))
            assert abs(q[j]-.22654) < 1e-5
            print(f"  N={data['N']} {method.upper()}({q[j]:.6f})/q={f['w_s_'+method][j]/q[j]:.6f}")
    w = [.40, .70, 1., 1.31, 1.60]
    for key in ("A_d_5", "A_d_8", "cr_nl"):
        v = []
        for data in sizes[:2]:
            s = data["spectra"]
            assert s["grid"][0] <= min(w) and s["grid"][-1] >= max(w)
            v.append(np.interp(w, s["grid"], s["D_Q_"+key]))
        print("  2D", key, "percent changes", np.round(100*(v[1]/v[0]-1), 2))
    for key in ("sub_nl_odd", "sq_mf", "cr_nl"):
        print("  3D", key, *(glass(3, n=n)["integrals"][key] for n in (1000, 2000)))


def check_example(path):
    """Check the new microscopic example without calling bond_space_weights_dense."""
    import analyze_glass as ag
    case = read(path / "example.json")
    cfg = ag.load_cfg(path / "cfg/cfg_000.bin")
    n, d = cfg["N"], cfg["dim"]
    assert (n, d) == (256, 2)
    H, S, *_ = ag.build_hessian_and_S(cfg)
    # Independently sum the radial forces and energy over all pairs.
    i, j = np.triu_indices(n, 1)
    rvec = cfg["pos"][j]-cfg["pos"][i]
    rvec -= cfg["box"] * np.rint(rvec/cfg["box"])
    r = la.norm(rvec, axis=1)
    u, v = cfg["sig"][i], cfg["sig"][j]
    scale = (u+v)/2 * (1 - .2*abs(u-v))
    xc = 1.25
    active = r < scale*xc
    assert active.sum() == cfg["Nb"]
    z = r[active]/scale[active]
    c0, c2, c4 = -21*xc**-10, 35*xc**-12, -15*xc**-14
    close(np.sum(z**-10 + c0 + c2*z**2 + c4*z**4), cfg["U"])
    deriv = (-10*z**-11 + 2*c2*z + 4*c4*z**3)/scale[active]
    pair_force = rvec[active] * (deriv/r[active])[:, None]
    force = np.zeros_like(cfg["pos"])
    np.add.at(force, i[active], pair_force)
    np.add.at(force, j[active], -pair_force)
    assert np.sqrt(np.mean(force**2)) < 1.e-10
    values, vectors = la.eigh(H.toarray())
    assert max(abs(values[:d])) < 1.e-9 < values[d]
    G = (S.T @ S).toarray()
    lam, Y = la.eigh(G[d:, d:], H[d:, d:].toarray())
    record = case["A_by_sample"][0]
    close(np.median(lam), record["lambda_ref"])
    with np.load(path / "example_modes.npz", allow_pickle=False) as modes:
        w = modes["omega"]
        E = vectors[:, d:d+len(w)]
        close(values[d:d+len(w)], w*w)
        hi = case["spectra"]["w_hi_use"]
        inside = (case["w_lo"] <= w) & (w <= hi)
        assert inside.sum() == case["n_modes_in_win"]
        g = np.asarray(case["spectra"]["grid"])
        sigma = case["sigma_w"]
        K = np.exp(-.5*((g[:, None]-w)/sigma)**2)/(n*sigma*np.sqrt(2*np.pi))
        for k in (2, 3, 5, 8):
            keep = lam > k * np.median(lam)
            assert keep.sum() == record["rank"][str(float(k))]
            basis, _ = la.qr(G[:, d:] @ Y[:, keep], mode="economic")
            x = np.sum((basis.T @ E)**2, axis=0)
            key = f"A_d_{k}"
            close(x, modes[key], tol=1.e-8)
            close(x[inside].sum()/n, case["integrals"][key])
            close(K @ x, case["spectra"]["D_Q_"+key])
            close(K @ x + K @ (1-x), case["spectra"]["D_tot"])
        for name, row in case["slice_corr"].items():
            lo, hi = map(float, name.split("-"))
            choose = (w >= lo) & (w < hi)
            assert int(choose.sum()) == row["n_modes"]
            for col, key in (("cr_norm2", "A_d_2_vs_cr"), ("sq_adapt", "A_d_2_vs_sq_ad")):
                r = pearson(modes["A_d_2"][choose], modes[col][choose])
                if r is None:
                    assert key not in row
                else:
                    close(r, row[key])
    print("§6. Small glass example: energy, force, eigensystem, ranks, weights, "
          "spectra and slice statistics checked.", record["rank"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--synthetic-dir", type=Path, default=DATA,
                        help="directory containing synthetic_benchmark.json and synthetic_modes.npz")
    parser.add_argument("--example-dir", type=Path, default=DATA/"example",
                        help="directory with cfg/, example.json and example_modes.npz")
    args = parser.parse_args()
    print("IW two-population ratio", np.sqrt((.999+.001*.1**-2)/(.999+.001*.1**-4)))
    check_controls()
    check_synthetic(args.synthetic_dir)
    check_glasses()
    check_example(args.example_dir)
    print("Numerical checks passed.")


if __name__ == "__main__":
    main()
