#!/usr/bin/env python3
"""Scientific and transcription checks for the revised PC-011571 data.

Run in a single process. No quench, network access or stored executable needed.
Use --replay DIR to compare independently regenerated mode tables as well.
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[k] = "1"

import argparse
import json
from pathlib import Path
import re
import numpy as np
from scipy.optimize import minimize_scalar
import analyze2d as a
import bond_frequencies as bf
import fit_and_plot as fp
import make_tables as mt
import review_analysis as rv
import run_dispersion as rd

ROOT = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    def invalid(token):
        raise ValueError(f"Invalid JSON token {token} in {path.name}")
    return json.loads(path.read_text(), parse_constant=invalid)


def compare(actual, reference, name="checks"):
    """Allow rounding differences in numerical libraries, never missing entries."""
    if isinstance(reference, dict):
        require(actual.keys() == reference.keys(), f"Different keys at {name}")
        for k in reference:
            compare(actual[k], reference[k], name+"."+k)
    elif isinstance(reference, list):
        require(len(actual) == len(reference), f"Different lengths at {name}")
        for j,(x,y) in enumerate(zip(actual, reference)):
            compare(x, y, name+"["+str(j)+"]")
    elif isinstance(reference, float):
        require(np.isclose(actual, reference, atol=2e-10, rtol=2e-9),
                f"{name}: expected {reference}, got {actual}")
    else:
        require(actual == reference, f"Different value at {name}")


def check_archive(summary, checks):
    """Check reported fits on stored summaries without assuming access to raw draws."""
    orig = checks["original"]
    for tp in rv.TEMPS:
        tag = rv.key(tp)
        en = summary["ensembles"][tag]
        s = summary["subtraction"][tag]
        scale = summary["wsf_collapse"][tp]
        for size, data in scale["curves"].items():
            require(np.all(np.diff(data["w"]) > 0), "Sub-acoustic grid must increase")
            np.testing.assert_allclose(data["w"][-1], .85*data["wT1"])
            count = data["I"][-1]*data["n_cfg"]*(2*int(size)-2)
            sub = summary["ensembles"][f"N{size}_Tp{tp}"]["raw_sub_wT1"]["0.85wT1"]["n"]
            np.testing.assert_allclose(count, sub, atol=1.e-10)
        if tp == "0.08":
            omitted = scale["excluded"]["4000"]
            np.testing.assert_allclose(omitted["end"], .85*en["wT1"])
            require(omitted["start"] > omitted["end"] and orig[tp]["sub_count"] == 0
                    and scale["spread_wsf_half"] is None, "Invalid sub-acoustic size comparison")
        w = np.array(s["w_grid"])
        cnt = np.array(s["I_tot"]) * en["n_cfg"] * (2*en["N"]-2)
        np.testing.assert_allclose(cnt, np.round(cnt), rtol=0, atol=1.e-8)
        require(np.all(np.diff(cnt) >= 0), "Total count is not monotone")
        # Independent regression using the covariance/variance formula.
        D = (en["cT"]**-2 + en["cL"]**-2)/(8*np.pi)
        residual = np.array(s["I_tot"]) - D*w*w
        sel = (w >= 1.1*en["wT1"]) & (w <= .85*en["max_om_complete"]) & (residual > 1.e-6)
        x, y = np.log(w[sel]), np.log(residual[sel])
        x = x - x.mean()
        beta = x @ (y-y.mean()) / (x@x) - 1
        np.testing.assert_allclose(beta, checks["subtraction"][tp]["deb_cont"]["beta"], atol=1.e-10)
        np.testing.assert_array_equal(np.flatnonzero(sel), checks["subtraction"][tp]["deb_cont"]["kept_indices"])
        # Refit the constrained dispersion coefficients from the retained
        # first moments. The linear branch is the zero-dispersion limit.
        for pol, speed in (("0",en["cT"]),("1",en["cL"])):
            fit = s["disp_fit"][pol]
            k, omega, coverage, sizes = np.asarray(fit["pts"]).T
            require(np.all((k <= 1.2) & (coverage >= .72)), "Invalid dispersion input")
            require(set(sizes)=={500,1000,4000}, "Check the sizes entering the dispersion fit")
            coeff = np.linalg.lstsq((speed*k**3)[:,None],speed*k-omega,rcond=None)[0][0]
            np.testing.assert_allclose(coeff, fit["alpha_con"], atol=1.e-12, rtol=0)
        for wt in rv.WEIGHTS:
            z = orig[tp]["fit"][wt]
            require(z["ci95"][0] < z["beta"] < z["ci95"][1], "Bad bootstrap interval")
            require(z["n"] > 0 and 0 < z["wsum"] <= z["n"], "Bad retained weights")
        sweep = summary["bond_tail_sweep"][tag]
        np.testing.assert_allclose([x["lmin"]/sweep[0]["lmin"] for x in sweep], [1,1.25,1.5,2,2.5])
        for f in sweep:
            np.testing.assert_allclose(f["se_alpha_iid"], (f["alpha"]-1)/np.sqrt(f["n"]))
        np.testing.assert_allclose(en["blam_fit"]["alpha"], sweep[0]["alpha"])
    for z in checks["differences"]["0.08 minus 0.14"].values():
        require(z["marginal_overlap"] and z["approx95"][0] < 0 < z["approx95"][1],
                "Second preparation step needs review")
    print("Archive: counts, dispersion fits, cumulative regressions, tail cuts and contrasts agree.")


def force(st):
    """Forces recomputed from the periodic neighbor list."""
    i,j = st["bi"], st["bj"]
    components = []
    for r in (st["brx"], st["bry"]):
        val = r*st["bvp"]
        components.append(np.bincount(i,val,st["N"]) - np.bincount(j,val,st["N"]))
    return np.column_stack(components).ravel()


def check_positions(tables):
    m = tables["minima"]
    worst_force = worst_fd = worst_translation = 0.
    rng = np.random.default_rng(11)
    with np.load(ROOT/"data"/"states.npz", allow_pickle=False) as data:
        for tp in rv.TEMPS:
            samples = rv.by_tp(m, tp)
            coords = data[rv.key(tp)]
            require(len(coords) == len(samples), "Missing coordinates")
            sweeps, base = bf.SETTINGS[tp]
            for i,(p,row) in enumerate(zip(coords,samples)):
                require(row["seed"] == base + 7919*i + 13 and row["sweeps"] == sweeps, "Seed mismatch")
                st = bf.state_from_positions(p)
                np.testing.assert_allclose(st["E"]/st["N"], row["e_IS"], atol=1.e-13, rtol=1.e-12)
                np.testing.assert_allclose(st["frms"], row["frms"], atol=3.e-14, rtol=0)
                worst_force = max(worst_force, st["frms"])
                if i == 0:
                    H,S,_ = a.build_hessian_and_S(st)
                    require(np.max(abs((H-H.T).data), initial=0.)<1.e-10, "Hessian symmetry")
                    trans = np.tile(np.eye(2), (st["N"],1))
                    worst_translation = max(worst_translation, np.linalg.norm(H@trans))
                    require(np.linalg.norm(S@trans)<1.e-10, "Strain of a translation")
                    u = rng.normal(size=(2,st["N"]))
                    u -= u.mean(axis=1)[:,None]
                    # Central difference of the entire force vector in a random direction.
                    h = 1.e-6
                    step = np.vstack([u, np.zeros(st["N"])])*h
                    fd = (force(bf.state_from_positions(p-step))-force(bf.state_from_positions(p+step)))/(2*h)
                    hu = H @ u.T.ravel()
                    worst_fd = max(worst_fd, np.linalg.norm(fd-hu)/np.linalg.norm(hu))
    require(worst_force < 1.e-10, "Poorly minimized configuration")
    require(worst_translation < 1.e-9, "Nonzero translation")
    require(worst_fd < 3.e-5, "Force difference does not match H u")
    require(np.max(m["max_H_res"]) < 1.e-5, "Harmonic residual out of tolerance")
    require(np.max(tables["bond_modes"]["vector_res"]) < 1.e-5, "Bond residual out of tolerance")
    print(f"Coordinates: {len(m)} minima, max rms force {worst_force:.3g}. "
          f"First seeds: max translation norm {worst_translation:.3g}, max relative FD error {worst_fd:.3g}.")


def check_independent_fits(tables, checks):
    """Maximize the weighted likelihood directly, independently of both moment solvers."""
    for name, col in checks["rerun"]["fits"].items():
        for tp in rv.TEMPS:
            h = rv.by_tp(tables["harmonic_modes"],tp)
            low, high = col[tp]["window"]
            w = h["omega"]
            keep = (w >= low) & (w <= high)
            for weight in rv.WEIGHTS:
                alpha = h[weight][keep]
                mu = np.average(np.log(w[keep]), weights=alpha)
                def obj(b):
                    z = ((high**(b+1)-low**(b+1))/(b+1)
                         if abs(b+1)>1.e-8 else np.log(high/low))
                    return np.log(z) - b*mu
                result = minimize_scalar(obj, method="bounded", bounds=(-10,24),
                                         options={"xatol":1.e-10})
                require(result.success, "Likelihood solver failed")
                np.testing.assert_allclose(col[tp][weight]["beta"],result.x,atol=3.e-6)
    print("Subset: direct likelihood maximization agrees for all three weights and windows.")


def check_estimators():
    # The regularized acoustic inverse should work for both dispersion signs.
    for a0 in [-.18, 0., .14]:
        k = np.linspace(0, .8, 233)
        w = 2.13*k*(1-a0*k**2)
        np.testing.assert_allclose(rd.inverse_dispersion_2d(w,2.13,a0),k,atol=1.e-14)
    # A percentile with padding can still leave rank-limited configurations.
    values = np.ones((101,30))
    values[0,:] = 2.
    sample = fp.bond_tail_mle(values.ravel(),101,30)
    require(sample["rank_at_cut"] == 1 and sample["max_kth"] > sample["lmin"],
            "99th percentile treated as a maximum")
    # Check the inclusive empirical-CDF boundary, accounting for the zero-mode cut.
    from make_figures import emp_cdf
    np.testing.assert_allclose(emp_cdf(np.array([0.,.5,.6,.6]), np.ones(4),
                                      np.array([.2,.49,.50,.55,.60]), 4), [0.,0.,.25,.25,.75])
    # The median bootstrap over repeated configurations must match explicit pooling.
    demo = np.array([(0,1.),(0,3.),(1,5.),(2,9.),(2,10.)],
                    dtype=[("sample","i4"),("omega_R","f8")])
    counts = np.random.default_rng(13).multinomial(3, np.ones(3)/3, size=100)
    literal = [np.median(np.repeat(demo["omega_R"], c[demo["sample"]])) for c in counts]
    np.testing.assert_allclose(rv.cluster_median(demo, counts),np.percentile(literal, [2.5,97.5]))
    print("Controls: dispersion signs, right-edge counts, rank-cut counterexample and cluster resampling pass.")


def check_text(checks):
    paper = (ROOT/"solution.md").read_text()
    require(paper == mt.updated_paper(paper,checks), "Rerun make_tables.py --update")
    result = read_json(ROOT/"result.json")
    issue = (ROOT/"issue.md").read_text()
    reply = (ROOT/"RESPONSE.md").read_text()
    require(result["verdict"]=="partial", "Unexpected verdict")
    require(result["title"] in issue.splitlines()[0] and result["title"] in paper.splitlines()[0],
            "Title mismatch")
    require(re.findall(r"^([123])\. ", reply, flags=re.M)==["1","2","3"], "Response numbering")
    require(reply.strip().endswith("/recheck") and len(reply.split()) <= 600, "Response length or tag")
    for text in (paper,issue,reply,json.dumps(result,ensure_ascii=False)):
        for part in ("PhysRevLett.127.248001","PhysRevLett.129.019901","2107.01505"):
            require(part in text, f"Missing reference {part}")
        for tp in rv.TEMPS:
            expected = f"{checks['subtraction'][tp]['deb_cont']['beta']:.2f}"
            require(expected in text, f"Missing contrary estimate {expected}")
    for tp in rv.TEMPS:
        for fit in checks["original"][tp]["fit"].values():
            entry = f"{fit['beta']:.2f} [{fit['ci95'][0]:.2f}, {fit['ci95'][1]:.2f}]"
            require(entry in paper, "Missing "+entry)
        tail = checks["original"][tp]["tail"]
        freq = checks["rerun"]["frequency"][tp]
        b = freq["base"]
        record = result["bond_frequency_check"][rv.TEMPS.index(tp)]
        compare(record, dict(Tp=float(tp), n_regenerated=freq["n_cfg"],
                            omega_T1=checks["original"][tp]["wT1"], lambda_cut=freq["cut"],
                            alpha_original=tail["alpha"], directions=b["n"],
                            omega_R_median=b["omega_R"]["median"],
                            below_in_above=b["omega_R_counts"]), "result.bond_frequency_check")
        for text in (paper,issue,reply):
            for value in (f"{tail['alpha']:.3f}", f"{freq['cut']:.6f}", f"{b['omega_R']['median']:.3f}"):
                require(value in text, "Missing tail or frequency entry "+value)
        require("/".join(map(str,b["omega_R_counts"])) in reply, "Check frequency counts in reply")
        for key in ("superseded_nl_cont","nl_cont"):
            val = f"{checks['subtraction'][tp][key]['beta']:.2f}"
            require(val in reply and val in paper, "Check dispersion comparison "+val)
    for pair, estimates in checks["differences"].items():
        for estimate in estimates.values():
            ci = ("["+mt.joined(estimate["approx95"],2)+"]").replace("-", "−")
            require(ci in paper, "Missing preparation contrast "+ci)
            if pair == "0.08 minus 0.14":
                require(ci in reply, "Missing preparation contrast in reply "+ci)
    figures = re.findall(r"!\[[^]]*\]\(([^)]+)\)", paper)
    require(len(set(figures))==6, "Expected six distinct figures")
    for f in figures:
        require((ROOT/f).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n", "Bad image "+f)
    print("Text: titles, intervals, contrary results, references, computed tables and figure links agree.")


def compare_replay(stored, replay_dir):
    """Compare saved tables with reruns, allowing small numerical-library differences."""
    for field in ("minima","harmonic_modes","bond_modes"):
        actual = np.atleast_1d(np.genfromtxt(replay_dir/(field+".csv"), names=True, delimiter=","))
        for tp in rv.TEMPS:
            old, new = rv.by_tp(stored[field],tp), rv.by_tp(actual,tp)
            old = old[np.isin(old["sample"], new["sample"])]
            require(len(new)>0 and len(old)==len(new), f"Replay row mismatch {field} {tp}")
            np.testing.assert_array_equal(new["sample"],old["sample"])
            if field=="minima":
                np.testing.assert_allclose(new["e_IS"],old["e_IS"],atol=2.e-12,rtol=0)
            elif field=="harmonic_modes":
                np.testing.assert_allclose(new["omega"],old["omega"],atol=2.e-6,rtol=2.e-6)
                for k in rv.WEIGHTS:
                    keep = old["omega"]>1.e-4
                    np.testing.assert_allclose(new[k][keep], old[k][keep], atol=3.e-4,rtol=3.e-4)
            else:
                for k in ("lam","omega_R","Su2","u_band","lambda_band","u_below","lambda_below"):
                    tol = 1.e-5 if k in ("lam","omega_R","Su2") else 2.e-4
                    np.testing.assert_allclose(new[k],old[k],rtol=tol,atol=tol)
    print("Replay: seeds and recomputed frequencies, weights and response tables agree.")


def check_particle_basis(tables, doc):
    """Verify every original-cut selection in displacement space.

    The generalized eigensolver uses S.T S and H + shift I, without forming
    the bond operator, finding b, or applying the response map to b.
    """
    from scipy.sparse import eye
    from scipy.sparse.linalg import eigsh
    rng = np.random.default_rng(2026)
    with np.load(ROOT/"data"/"states.npz", allow_pickle=False) as data:
        for tp in rv.TEMPS:
            points = rv.by_tp(tables["bond_modes"],tp)
            cut = doc["original"][tp]["tail"]["lmin"]
            minima = rv.by_tp(tables["minima"],tp)
            worst_lambda, worst_omega, selected = 0., 0., 0
            for j, pos in enumerate(data[rv.key(tp)]):
                chosen = points[(points["sample"] == j) & (points["lam"] >= cut)]
                st = bf.state_from_positions(pos)
                H, S, _ = a.build_hessian_and_S(st)
                B = H + minima[j]["shift"]*eye(H.shape[0],format="csr")
                start = a.project_trans(rng.standard_normal(H.shape[0]),st["N"])
                lam, U = eigsh(S.T@S, k=len(chosen)+3, M=B, which="LA", v0=start, tol=1.e-10)
                ix = np.argsort(-lam)
                ix = ix[lam[ix] >= cut]
                require(len(ix)==len(chosen), f"Different particle-basis count for {tp}, sample {j}")
                selected += len(ix)
                if not len(ix):
                    continue
                U = a.project_trans(U[:,ix],st["N"])
                U /= np.linalg.norm(U,axis=0)
                omega = np.sqrt((U*(H@U)).sum(axis=0))
                worst_lambda = max(worst_lambda,np.max(abs(lam[ix]-chosen["lam"])))
                worst_omega = max(worst_omega,np.max(abs(omega-chosen["omega_R"])))
            print(f"Particle basis, Tp={tp}, n={selected}, max |dlam|={worst_lambda:.3g}, "
                  f"max |domega|={worst_omega:.3g}", flush=True)
            require(worst_lambda < 1.e-6 and worst_omega < 1.e-6, "Particle-basis check failed")


def check_export(directory, count):
    """Compare both constructions at the same positions, even after requenching."""
    err = {}
    def track(k, x):
        err[k] = max(err.get(k,0.),float(np.max(np.abs(x),initial=0)))
    for tp in rv.TEMPS:
        for j in range(count):
            st = a.load_state(directory / f"{rv.key(tp)}_s{j:04d}.bin")
            s = bf.state_from_positions(np.stack([st[k] for k in ("x","y","sig")]))
            for k in ("E","p","sxx","sxy","syy","born","frms","Nb"):
                track(k,st[k]-s[k])
            H0,S0,X0 = a.build_hessian_and_S(st)
            H,S,X = a.build_hessian_and_S(s)
            track("H", (H0-H).data)
            track("StS",(S0.T@S0 - S.T@S).data)
            track("Xi",X0-X)
    print("C++ pair export vs coordinate reconstruction, maximum absolute discrepancies:", err)
    require(err["Nb"]==0 and max(err.values()) < 1.e-8,"Check the C++ pair export or coordinate reconstruction")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, help="Compare an optional independent reconstruction")
    parser.add_argument("--particle-basis", action="store_true",
                        help="Solve the generalized eigenproblem for all saved minima")
    parser.add_argument("--bins", type=Path, help="Cross-check the C++ pair export in a regenerated batch")
    args = parser.parse_args()
    summary = read_json(ROOT/"summary_results.json")
    expected = read_json(ROOT/"review_checks.json")
    tables = rv.read_tables(ROOT/"data")
    checks = rv.original_analysis(summary)
    checks["rerun"] = rv.rerun_analysis(tables, checks["original"])
    compare(checks, expected)
    check_archive(summary, checks)
    check_positions(tables)
    check_independent_fits(tables,checks)
    check_estimators()
    check_text(checks)
    if args.bins:
        check_export(args.bins, checks["rerun"]["frequency"]["0.50"]["n_cfg"])
    if args.particle_basis:
        check_particle_basis(tables, checks)
    if args.replay:
        compare_replay(tables,args.replay)
    print("All numerical and transcription checks passed.")


if __name__ == "__main__":
    main()

