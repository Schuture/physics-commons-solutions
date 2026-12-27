"""Reference sensitivity of the peak-extrapolated (2,2,2) amplitude.

Run from the supplied .npz files, independently of the nonlinear fits.
For each resolution, fit references and test that same resolution. Retain
each complex reference until after the start-time test. Never choose a
reference by how early a target model passes.

R2   = individual N2_mix starts s=8..18 plus the original window estimate
       (sensitivity to the reference within the truncated model).
R45  = individual N4_mix and N5_mix starts s=8..16 (order check).
Both use steps of 0.5 M_f. Extra starts and order 3 are diagnostics.
"""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

import analyze_ringdown_validity as rd
from kerr_qnm import qnm_omega

DATA = Path(rd.DATA_DIR)
OUT = Path(rd.OUT_DIR)
RHO = np.array([10, 20, 30, 50, 100, 200, 500, 1000])
FAMILIES = ("R2", "R45")
PRIMARY = ("N2", "N2_mix")
TESTS = tuple(k for k, v in rd.MODE_SETS.items() if (2, 2, 2) in v)
MIX = (3, 2, 0)
MODES = [(2, 2, n) for n in range(6)] + [MIX, (2, -2, 0)]
A_LIMIT = 0.10  # descriptive relative half-range, not a confidence level


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]))
        writer.writeheader()
        for row in rows:
            writer.writerow(rd.json_safe(row))


def write_json(path, obj):
    path.write_text(json.dumps(rd.json_safe(obj), indent=2, allow_nan=False) + "\n")


def persistent_crossings(t, beta, rho=RHO):
    """Vectorized counterpart of rd.compute_start_time(cap=30, window=8).

    beta[reference, start] -> X[reference, SNR]. The rule uses the
    earliest passing grid node with at least two nodes in the test window,
    then interpolates locally in log(beta). It allows multiple crossings.
    """
    beta = np.atleast_2d(beta)
    thr = 1.0 / np.asarray(rho)
    valid = np.isfinite(beta[:, None, :]) & (beta[:, None, :] <= thr[None, :, None])
    end = np.searchsorted(t, np.maximum(30., t + 8.), side="right")
    prefix = np.pad(np.cumsum(~valid, axis=-1), ((0, 0), (0, 0), (1, 0)))
    ok = (prefix[:, :, end] == prefix[:, :, :-1]) & (end >= np.arange(t.size) + 2)
    i = np.argmax(ok, axis=-1)
    result = np.where(ok.any(axis=-1), t[i], np.nan)
    ref, col = np.nonzero(i > 0)
    ix = i[ref, col]
    a = beta[ref, ix-1]
    b = beta[ref, ix]
    use = (a > thr[col]) & np.isfinite(a) & (b > 0)
    a, b, ix, ref, col = (v[use] for v in (a, b, ix, ref, col))
    frac = (np.log(thr[col]) - np.log(a)) / (np.log(b) - np.log(a))
    result[ref, col] = t[ix-1] + frac * (t[ix] - t[ix-1])
    return result


def limits(values):
    """Use a null upper endpoint if any candidate failed the finite scan."""
    a = np.asarray(values)
    finite = a[np.isfinite(a)]
    if finite.size == 0:
        return [None, None]
    return [float(finite.min()), float(finite.max()) if finite.size == a.size else None]


def half_range(bounds):
    lo, hi = bounds
    return float((hi-lo)/(hi+lo)) if hi+lo > 0 else None


def load_wave(row, lev, dt=0.1, end=100., dc=True):
    path = DATA / f"SXS_BBH_{row['sid']}_{lev}.npz"
    with np.load(path) as d:
        tr, h = d["t"], d["h_22"]
    if dc:
        h, _, _ = rd.estimate_and_remove_dc(tr, h, row["chif"])
    t = np.round(np.arange(-2., min(tr[-1] - .1, end) + 1e-12, dt), 12)
    y = CubicSpline(tr, h)(t)
    mask = t >= 0.
    norm = float(np.sqrt(np.sum(rd.trapz_weights(t[mask]) * abs(y[mask])**2)))
    return t, y, norm


def fit_series(t, y, starts, oms):
    """SVD on columns normalized to the trial start, not the peak.

    Return peak-referred complex C222 and the radial unit-noise Fisher
    error, condition number of sqrt(W) B and fixed-Kerr residual norm.
    In circular white noise each quadrature has the same marginal variance.
    """
    c = np.empty(len(starts), complex)
    sig, cond, res = np.empty((3, len(starts)))
    for j, s in enumerate(starts):
        k = t.searchsorted(s)
        ts = t[k:]
        sw = np.sqrt(rd.trapz_weights(ts))
        b = np.exp(-1j * np.outer(ts - s, oms)) * sw[:, None]
        yw = y[k:] * sw
        u, d, vh = np.linalg.svd(b, full_matrices=False)
        if d[-1] <= np.finfo(float).eps * max(b.shape) * d[0]:
            raise ArithmeticError("Rank deficient design")
        local = vh.conj().T @ ((u.conj().T @ yw) / d)
        c[j] = local[2] * np.exp(1j * oms[2] * s)
        sig[j] = np.linalg.norm(vh[:, 2] / d) * np.exp(-oms[2].imag * s)
        cond[j] = d[0] / d[-1]
        res[j] = np.linalg.norm(yw - b @ local)
    return c, sig, cond, res


def old_choice(starts, cs):
    """Replicate the submitted 3 M_f minimum-spread estimate for comparison."""
    windows = np.lib.stride_tricks.sliding_window_view(cs, 7)
    means = windows.mean(axis=1)
    spreads = abs(windows - means[:, None]).max(axis=1) / np.maximum(abs(means), 1.e-30)
    i = int(np.argmin(spreads))
    return means[i], [float(starts[i]), float(starts[i+6])], float(spreads[i])


def references(t, y, freq, step=0.5):
    s = np.arange(6., 20. + 1.e-10, step)
    series = {}
    for n in (2, 3, 4, 5):
        oms = [freq[(2, 2, k)] for k in range(n+1)] + [freq[MIX]]
        series[n] = fit_series(t, y, s, np.array(oms))
    # Preserve the original estimator's own 0.5 grid in refinement checks.
    k = np.isclose(2*s, np.rint(2*s))
    old, window, spread = old_choice(s[k], series[2][0][k])
    cs = np.r_[np.concatenate([series[n][0] for n in series]), old]
    ns = np.r_[np.repeat(list(series), s.size), -1]
    ss = np.r_[np.tile(s, len(series)), np.nan]
    cond = np.r_[np.concatenate([series[n][2] for n in series]), np.nan]
    masks = {
        "R2": ((ns == 2) & (ss >= 8) & (ss <= 18)) | (ns == -1),
        "R45": (ns >= 4) & (ss >= 8) & (ss <= 16),
    }
    return dict(c=cs, n=ns, s=ss, cond=cond, masks=masks, window=window, spread=spread)


def evaluate(row, lev, freq, tests=TESTS, dt=.1, end=100., start_step=.5, ref_step=.5, dc=True):
    t, y, norm = load_wave(row, lev, dt, end, dc)
    grid = np.arange(-2., 35. + 1.e-10, start_step)
    refs = references(t, y, freq, ref_step)
    results = {}
    for model in tests:
        oms = np.array([freq[md] for md in rd.MODE_SETS[model]])
        c, sig, cond, res = fit_series(t, y, grid, oms)
        scaled = norm * sig
        beta = abs(abs(c) - abs(refs["c"][:, None])) / scaled
        cpx = abs(c - refs["c"][:, None]) / scaled
        results[model] = dict(
            c=c, sig=sig, cond=cond, res=res/norm,
            x=persistent_crossings(grid, beta),
            x_complex=persistent_crossings(grid, cpx),
        )
    return dict(t=t, y=y, norm=norm, refs=refs, grid=grid, tests=results)


def summarize(runs, models=PRIMARY):
    """Pool matched (waveform level, reference level) pairs after testing."""
    by_family = {}
    for family in FAMILIES:
        mag = np.concatenate([abs(r["refs"]["c"][r["refs"]["masks"][family]]) for r in runs])
        item = dict(count=int(mag.size), A=limits(mag), fractional_half_range=half_range(limits(mag)))
        for model in models:
            for key, label in (("x", "X"), ("x_complex", "X_complex")):
                vals = np.concatenate([r["tests"][model][key][r["refs"]["masks"][family]] for r in runs])
                item.setdefault(label, {})[model] = {
                    str(rho): limits(series) for rho, series in zip(RHO, vals.T)
                }
                missing = np.sum(~np.isfinite(vals), axis=0)
                if missing.any():
                    item.setdefault(label+"_failed", {})[model] = {
                        str(rho): int(k) for rho, k in zip(RHO, missing) if k
                    }
        by_family[family] = item
    return by_family


def level_diagnostics(r):
    refs = r["refs"]
    ans = {
        "legacy_A": float(abs(refs["c"][-1])),
        "legacy_window": refs["window"],
        "legacy_local_complex_spread": refs["spread"],
        "orders": {},
    }
    for n in (2, 3, 4, 5):
        k = (refs["n"] == n) & (refs["s"] >= 8.) & (refs["s"] <= (18. if n == 2 else 16.))
        c = refs["c"][k]
        ans["orders"][str(n)] = {
            "A": limits(abs(c)),
            "phase_span_rad": float(np.ptp(np.unwrap(np.angle(c)))),
            "max_design_condition": float(refs["cond"][k].max()),
        }
    return ans


def compare_levels(hi, lo):
    """Compare at fixed (N,s), separately from the moving-window difference."""
    out = {"legacy_fractional_difference": float(abs(1-abs(lo["refs"]["c"][-1]/hi["refs"]["c"][-1])))}
    for family in FAMILIES:
        k = hi["refs"]["masks"][family] & (hi["refs"]["n"] > 0)
        diff = abs(1-abs(lo["refs"]["c"][k]/hi["refs"]["c"][k]))
        item = {"max_fractional_A_difference": float(diff.max())}
        for target in PRIMARY:
            j = list(RHO).index(100)
            delta = abs(hi["tests"][target]["x"][k, j] - lo["tests"][target]["x"][k, j])
            item[target+"_max_dX100"] = limits(delta)[1]
        out[family] = item
    return out


def append_curves(rows, sid, lev, rank, run):
    ref = run["refs"]
    for j, c in enumerate(ref["c"]):
        n = int(ref["n"][j])
        entry = dict(
            sid=sid, lev=lev, resolution_rank=rank, N_ref=2 if n == -1 else n,
            s=ref["s"][j], estimator="legacy" if n == -1 else "point",
            family=next((f for f in FAMILIES if ref["masks"][f][j]), "diagnostic"),
            re_C222=c.real, im_C222=c.imag, A222=abs(c), cond=ref["cond"][j],
        )
        for model in PRIMARY:
            test = run["tests"][model]
            for rho in (50, 100, 500):
                entry[f"X_{model}_{rho}"] = test["x"][j, list(RHO).index(rho)]
            entry[f"X_complex_{model}_100"] = test["x_complex"][j, list(RHO).index(100)]
        rows.append(entry)


def append_test_curves(rows, sid, lev, run):
    for model in PRIMARY:
        test = run["tests"][model]
        for i, t0 in enumerate(run["grid"]):
            c = test["c"][i]
            rows.append(dict(
                sid=sid, lev=lev, model=model, t0=t0, re_C222=c.real, im_C222=c.imag,
                A222=abs(c), norm0=run["norm"], sigma_A_unit=test["sig"][i],
                fixed_res_fraction=test["res"][i],
            ))


def projection(sid, lev, spin, run, freq):
    """Measure both terms and the discrepancy independently at fixed Kerr.

    Only C222 is varied. Hold the submitted C220 and C221 benchmarks fixed.
    Use each reference's actual complex phase on the SAME waveform.
    """
    t, y, norm = run["t"], run["y"], run["norm"]
    oms = np.array([freq[md] for md in rd.MODE_SETS["N2"]])
    lower, _ = rd.lower_references(t, y, spin, float(t[-1]))
    fixed = sum(lower[k] * np.exp(-1j * freq[k] * t) for k in rd.MODE_SETS["N2"][:2])
    e2 = np.exp(-1j * oms[2] * t)
    out = []
    for i, t0 in enumerate(run["grid"]):
        k = t.searchsorted(t0)
        w = rd.trapz_weights(t[k:])
        _, fit, residual, _, _ = rd.varproj_fit(t[k:], y[k:], w, oms, t0)
        res = np.sqrt(w @ abs(residual)**2) / norm
        for family, mask in run["refs"]["masks"].items():
            cs = run["refs"]["c"][mask]
            href = fixed[k:, None] + e2[k:, None]*cs
            absorbed = np.sqrt(w @ abs(fit[:, None] - href)**2) / norm
            total = np.sqrt(w @ abs(y[k:, None] - href)**2) / norm
            test = run["tests"]["N2"]
            beta = abs(abs(test["c"][i]) - abs(cs)) / (norm*test["sig"][i])
            row = dict(sid=sid, lev=lev, t0=t0, family=family, res=res,
                       identity_error=float(np.max(abs(np.hypot(res, absorbed) - total))))
            for label, values in (("projected", absorbed), ("total", total),
                                  ("ratio", absorbed/res), ("power_fraction", (absorbed/total)**2),
                                  ("beta_A222", beta)):
                row[label+"_min"], row[label+"_max"] = limits(values)
            out.append(row)
    return out


def convergence(row, lev, freq, baseline):
    """Repeat BOTH reference and target fits when changing the analysis."""
    out = []
    refined = {md: qnm_omega(*md, row["chif"], guess=w, n_cf=800, n_pad=22)
               for md, w in freq.items() if md != (2, -2, 0)}
    for label, kw in [
        ("baseline", {}), ("dt0.05", {"dt": .05}),
        ("finer_both_grids", {"dt": .05, "start_step": .25, "ref_step": .25}),
        ("end60", {"end": 60.}), ("end80", {"end": 80.}),
        ("end120", {"end": 120.}), ("end140", {"end": 140.}),
        ("unsubtracted", {"dc": False}), ("direct_frequencies", {}),
    ]:
        om = refined if label == "direct_frequencies" else freq
        r = baseline if label == "baseline" else evaluate(row, lev, om, tests=PRIMARY, **kw)
        summary = summarize([r])
        for family in FAMILIES:
            item = summary[family]
            rec = dict(sid=row["sid"], lev=lev, setting=label, family=family, end=r["t"][-1],
                       max_frequency_change=max(abs(w - freq[k]) for k, w in om.items()),
                       A_lo=item["A"][0], A_hi=item["A"][1])
            for model in PRIMARY:
                rec[model+"_lo"], rec[model+"_hi"] = item["X"][model]["100"]
            out.append(rec)
    return out


def spectrum_record(freq):
    return {",".join(map(str, md)): [w.real, w.imag] for md, w in freq.items()}


def main():
    OUT.mkdir(exist_ok=True)
    cat = json.loads((DATA / "catalog_summary.json").read_text())
    print("Computing Kerr frequencies, including n=5 by continuation from spin zero", flush=True)
    rd.build_qnm_splines(MODES)
    rows, target_rows, proj, conv = [], [], [], []
    ranges = {}
    for row in cat:
        sid = row["sid"]
        freq = {md: rd.eval_qnm(md, row["chif"]) for md in MODES}
        levels = [x["lev"] for x in row["levs"]][::-1]
        assert levels[:2] == [row["hi_lev"], row["lo_lev"]]
        runs, info = [], {}
        for rank, lev in enumerate(levels, 1):
            run = evaluate(row, lev, freq, tests=TESTS if rank <= 2 else PRIMARY)
            append_curves(rows, sid, lev, rank, run)
            append_test_curves(target_rows, sid, lev, run)
            info[lev] = dict(**level_diagnostics(run), **summarize([run]))
            if rank <= 2:
                runs.append(run)
            if rank == 1 and sid in ("1155", "0178"):
                proj.extend(projection(sid, lev, row["chif"], run, freq))
            if rank == 1 and sid in ("1155", "2477", "0185", "0305", "1137",
                                     "1122", "1123", "2102", "1497", "0176", "0172", "0178"):
                conv.extend(convergence(row, lev, freq, run))
        joint = summarize(runs, TESTS)
        ranges[sid] = dict(
            hi=levels[0], lo=levels[1], frequencies=spectrum_record(freq),
            levels=info, joint=joint, resolution_check=compare_levels(*runs),
            R45_within_tolerance=joint["R45"]["fractional_half_range"] <= A_LIMIT,
        )
        print(sid, *(f"{f} N2@100 {joint[f]['X']['N2']['100']}" for f in FAMILIES), flush=True)
    write_json(OUT / "reference_ranges.json", ranges)
    write_csv(OUT / "reference_curves.csv", rows)
    write_csv(OUT / "target_curves.csv", target_rows)
    write_csv(OUT / "reference_projection.csv", proj)
    write_csv(OUT / "reference_convergence.csv", conv)
    print(f"{len(rows)} references, including diagnostic fits. "
          f"Max projection identity error {max(r['identity_error'] for r in proj):.3g}")


if __name__ == "__main__":
    main()
