#!/usr/bin/env python3
"""Independent numerical cross-check of the two reviewed results.

This file imports no solver routines. The band calculation uses singular
generalized eigenproblems, retaining the oscillator variable. The temporal
calculation uses electric displacement as a state, an uncentred cell for
spectra, and Taylor scaling and squaring. Run after solve_pc012516.py.
"""
import csv
import json
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.linalg import eig
from scipy.optimize import brentq

BASE = Path(__file__).resolve().parent
I4 = np.eye(4)


def require(test, message):
    if not np.all(test):
        raise ArithmeticError(message)


def verify_tables(data, summary):
    """Check the human-readable tables against the machine-readable records."""
    cases = data["part2_hopfield_dichotomy"]["cases"]
    phased = data["part1_zak_quantization"]["lorentz"]
    matter = data["matter_gap_T4"]
    count = {}
    for name, records in (
        ("table_zak_comparison.csv", phased),
        ("table_matter_thresholds.csv", matter["fixed_w"]),
        ("table_matter_edges.csv", matter["fixed_g"]),
        ("table_hopfield_dichotomy.csv", [x for rows in cases.values() for x in rows]),
        ("table_temporal_tai_loss_disorder.csv", data["part3_temporal_tai"]["rows"]),
        ("table_4x4_robustness_phase_diagram.csv", data["part3_combined_4x4_phase_diagram"]),
    ):
        with (BASE / name).open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        require(len(rows) == len(records), name + " row count")
        count[name] = len(rows)
        for row, rec in zip(rows, records):
            for key, expected in rec.items():
                actual = row[key]
                if isinstance(expected, float):
                    require(float(actual) == expected, name + " " + key)
                else:
                    require(actual == (str(expected) if expected is not None else ""), name + " " + key)
    for subset, reference in (
        (summary["band_1_T4"]["rows"], [r for r in phased if r["series"] == "main"]),
        (summary["matter_gap_T4"]["fixed_w"], matter["fixed_w"]),
        (summary["matter_gap_T4"]["fixed_g"], matter["fixed_g"]),
        (summary["photon_example_T6"]["rows"], cases["Clean_photon_incomp_T6"])
    ):
        for item in subset:
            require(any(item.items() <= r.items() for r in reference), "inconsistent summary")
    require(summary["matter_gap_T4"]["numerical_landmarks"] == matter["landmarks"],
            "inconsistent landmarks")
    sweep = [r for r in phased if r["series"] in {"main", "sweep"} and r["g"] > 0]
    peak = max(sweep, key=lambda r: r["d_H_pi"])
    require(summary["band_1_T4"]["max_d_H_pi"] == peak["d_H_pi"] and
            summary["band_1_T4"]["max_d_H_at_g"] == peak["g"], "magnetic maximum")
    return count


def augmented_phases(g, m=14, n=160):
    """Compute two Wilson loops with first-order material coupling retained.

    For K_E use [D^2 D^2; I -F], and for K_H use [D^2 D; D -F].
    The right-hand matrix is diag(I,0). Projected vectors in the first
    block alone enter the overlap. At a pole F is not inverted.
    """
    harmonics = np.arange(-m, m+1)
    n_harm = len(harmonics)
    G = np.pi / 2
    J = harmonics[:, None] - harmonics[None, :]
    # Explicit square-wave coefficients for the equal-duration cell.
    W = np.zeros_like(J, dtype=float)
    odd = J % 2 == 1
    W[odd] = -4 * np.sin(.5*np.pi*J[odd]) / (np.pi * J[odd])
    np.fill_diagonal(W, 4.25)
    I = np.eye(n_harm)
    weight = np.diag(np.r_[np.ones(n_harm), np.zeros(n_harm)])

    def material(z):
        d = z + harmonics*G
        return W - np.diag(d**2 + 1j*g*d)

    def frame(z, magnetic, previous):
        d = z + harmonics*G
        D, D2 = np.diag(d), np.diag(d*d)
        K = np.block([[D2, D if magnetic else D2],
                      [D if magnetic else I, -material(z)]])
        vals, left, right = eig(K, weight, left=True, right=True, check_finite=False)
        keep = np.flatnonzero(np.isfinite(vals))
        vals = vals[keep]
        R = right[:n_harm, keep]
        R /= np.linalg.norm(R, axis=0)
        if previous is None:
            ids = np.flatnonzero((vals.real > .02) & (abs(vals.imag) < 2.))
            i = ids[np.argsort(vals[ids].real)[1]]
        else:
            # Independent tracker: largest overlap of unit right columns.
            i = int(np.argmax(abs(previous.conj() @ R)))
        r = R[:, i]
        l = left[:n_harm, keep[i]].conj()
        sep = np.min(abs(vals[i] - np.delete(vals, i)))
        require(sep > .1, "augmented band too close to another finite root")
        return vals[i], l/(l@r), r, float(sep)

    def wilson(path):
        links = [a[1] @ b[2] for a, b in zip(path[:-1], path[1:])]
        links.append(path[-1][1][:-1] @ path[0][2][1:])
        require(np.min(abs(np.array(links))) > .5, "augmented loop lost continuity")
        return float(-np.angle(np.prod(links))/np.pi)

    zs = G * (np.arange(n)/n - .5) - 1j*g/4
    paths = [[], []]
    for z in zs:
        for magnetic, path in enumerate(paths):
            path.append(frame(z, magnetic, path[-1][2] if path else None))
    out = dict(g=g, theta_E_pi=wilson(paths[0]), theta_H_pi=wilson(paths[1]),
               max_pair_error=float(max(abs(a[0]-b[0]) for a, b in zip(*paths))))
    require(out["max_pair_error"] < 1.e-9, "augmented spectra disagree")

    if g == 0:
        # Check why the similarity based on D cannot relate the two
        # frames globally on the lossless contour.
        val, _, h, _ = paths[1][n//2]
        require(abs(val) < 1.e-10 and abs(h[m]) > 1-1.e-10, "lossless zero harmonic")
        out["zone_centre"] = dict(abs_w2=float(abs(val)),
                                  abs_zero_harmonic=float(abs(h[m])),
                                  norm_Dh=float(np.linalg.norm(G * harmonics * h)))
        # Detect a sign change of det(F) by bisection. Evaluate the
        # selected finite eigenline directly at both lossless oscillator poles.
        def signed(z):
            return np.linalg.slogdet(material(z).real)[0]
        pole = brentq(signed, 0., G/2, xtol=1.e-14)
        tests = []
        for z in (-pole, pole):
            before = np.flatnonzero(zs.real < z)[-1]
            a, b = (frame(z, j, path[before][2]) for j, path in enumerate(paths))
            residual = np.linalg.svd(material(z), compute_uv=False)[-1]
            tests.append(dict(Omega=float(z), sigma_min_F=float(residual),
                              w2=float(a[0].real), pair_error=float(abs(a[0]-b[0])),
                              separation=a[3], hTh=float(abs(b[2] @ b[2]))))
            require(residual < 1.e-10 and abs(a[0]-b[0]) < 1.e-9, "pole check")
        out["lossless_pole_checks"] = tests
    return out


def verify_phases(rows):
    """Check all main-grid phases against the augmented pencils."""
    checks = []
    for row in rows:
        if row["series"] != "main":
            continue
        p = augmented_phases(row["g"], row["M"], row["N_omega"])
        errors = [abs((p[k] - row[k] + 1.) % 2. - 1.) for k in ("theta_E_pi", "theta_H_pi")]
        p["max_phase_discrepancy_pi"] = max(errors)
        require(max(errors) < 1.e-9, f"augmented phase mismatch at g={row['g']}")
        delayed = next(r for r in rows if r["g"] == row["g"] and r["series"] == "delayed")
        for k in ("theta_E_pi", "theta_H_pi"):
            require(abs(abs((delayed[k]-row[k]+1) % 2 - 1)-1) < 1.e-10, "origin shift")
        require(row["d_H_pi"] < 1.e-6, "magnetic phase outside tolerance")
        require(row["min_w2_separation"] > .2, "sampled eigenvalue separation")
        require(row["max_H_transpose_residual"] < 1.e-12, "transpose symmetry")
        require(row["max_map_residual"] < 1.e-8, "field map")
        checks.append(p)
    require(len(checks) == 6, "missing comparison")
    sweep = [r for r in rows if r["series"] in {"main", "sweep"} and r["g"] > 0.]
    require(sorted(round(100*r["g"]) for r in sweep) == list(range(2, 26)), "sweep coverage")
    for r in sweep:
        require(r["seam_ok"] and r["d_H_pi"] < 8.e-9, "sweep closure or magnetic phase")
        require(r["max_pair_error"] < 1.e-12 and r["min_w2_separation"] > .21,
                "sweep eigenpair continuation")
        require(r["min_abs_hTh"] > .79 and r["max_H_transpose_residual"] < 1.e-14,
                "sweep transpose check")
    for r in rows:
        if r["connection_error_pi"] is not None:
            require(r["connection_error_pi"] < 1.e-6, "field connection integral")
        if not r["seam_ok"]:
            require(r["series"] == "real" and r["seam_w2_error"] > .1, "unexpected mismatch")
            require(r["theta_E_pi"] is None and r["theta_H_pi"] is None, "open-loop phase")
    return checks


def segment(w, g, w0, duration):
    """Propagate (E+p, i*eta0*H, p, Pi). No calls to matrix exponentials."""
    w, g = np.broadcast_arrays(w, g)
    A = np.zeros(w.shape + (4, 4), dtype=np.result_type(w, g, float))
    A[..., 0, 1] = w
    A[..., 1, 0] = -w
    A[..., 1, 2] = w
    A[..., 2, 3] = 1.
    A[..., 3, 0] = 1.
    A[..., 3, 2] = -1.-w0**2
    A[..., 3, 3] = -g
    A *= duration / 64.
    require(np.max(abs(A).sum(axis=-1)) <= 1., "Taylor scale")
    Y = I4
    for k in range(20, 0, -1):
        Y = I4 + (A @ Y)/k
    for _ in range(6):
        Y = Y @ Y
    return Y


def period(w, g):
    # Uncentred spectral cell. Invertible segment matrices relate it to either
    # centred cell by similarity, even with loss.
    return segment(w, g, 2.5, 2.) @ segment(w, g, 1.5, 2.)


def radii(w, g):
    ev = np.linalg.eigvals(period(w, g))
    order = np.argsort(abs(ev.imag), axis=-1)
    pair = np.take_along_axis(ev, order, axis=-1)
    r, s, z, _ = np.moveaxis(pair, -1, 0)
    return np.maximum(-r.real, -s.real), abs(z), ((r-s)**2).real


def negative_roots(w, g):
    v = np.linalg.eigvals(period(w, g))
    return np.sum((abs(v.imag) < 1.e-10) & (v.real < 0), axis=-1)


def test_slices(fixed):
    """Retest all rows. Sample each proposed open subinterval, avoiding ties."""
    w, gg, gc, rc = (np.array([r[k] for r in fixed])
                     for k in ("w", "g_grow", "g_close", "r_gap_at_close"))
    gd = np.array([r["g_dom"] if r["g_dom"] is not None else r["g_close"] for r in fixed])
    # Differentiate the companion radius numerically. This avoids cancellation
    # in the closely spaced real pair immediately next to the lossless edges.
    h = 1.e-5
    f_prop = -(np.log(radii(w, h)[1]) - np.log(radii(w, -h)[1])) / (4*h)
    slope_error = np.max(abs(1.-f_prop-np.array([r["f_gap"] for r in fixed])))
    require(slope_error < 1.e-7, "weak loss coefficients")
    overtake = gd < gc
    require((gg > 0.) & (gg < gd) & (gd <= gc), "order of thresholds")
    grow_err = np.max(abs(np.linalg.det(period(w, gg) + I4)))
    rd, qd, _ = radii(w[overtake], gd[overtake])
    dom_err = np.max(abs(rd-qd))
    # Vanishing p and p' at the proposed repeated root, checked in another basis.
    M = period(w, gc)
    A = M + rc[:, None, None] * I4
    close_err = np.max(abs(np.linalg.det(A)))
    dp = sum(np.linalg.det(np.delete(np.delete(A, j, axis=1), j, axis=2)) for j in range(4))
    liouville_err = np.max(abs(np.linalg.det(M)-np.exp(-4*gc)))
    require(max(grow_err, close_err, np.max(abs(dp)), liouville_err) < 1.e-10, "threshold residuals")
    require(dom_err < 1.e-7, "dominance residual")
    require(negative_roots(w, gc - 1.e-7) == 2, "lower side of local boundary")
    require(negative_roots(w, gc + 1.e-7) == 0, "upper side of local boundary")

    ncheck = 0
    mind = np.inf
    for lower, upper, growth, lead in [(np.zeros_like(gg), gg, True, True),
                                       (gg, gd, False, True), (gd, gc, False, False)]:
        use = upper > lower
        # 64 interior checks per nonempty segment. Split batches for low memory.
        for ids in np.array_split(np.flatnonzero(use), 8):
            u = (np.arange(64) + .5)/64
            gs = lower[ids, None]*(1.-u) + upper[ids, None]*u
            rad, q, split = radii(w[ids, None], gs)
            require(split > 0., "pair not real and split")
            require((rad > 1.) == growth, "growth on a claimed subinterval")
            require((rad > q) == lead, "dominance on a claimed subinterval")
            if lead:
                mask = ~overtake[ids]
                if np.any(mask):
                    mind = min(mind, np.min((rad-q)[mask]))
            ncheck += gs.size

    # New brackets via bisection on the *number* of real roots. Avoid using
    # the published grid or the quartic discriminant calculation.
    repeats = []
    for wi in [.615, .622, .7, .749, .79, .8, .82, .83]:
        row = next(r for r in fixed if r["w"] == wi)
        left, right = 0., .4
        for _ in range(43):
            mid = (left+right)/2.
            if negative_roots(wi, mid) == 2:
                left = mid
            else:
                right = mid
        close = .5*(left+right)
        def margin(x):
            a, b, _ = radii(wi, x)
            return a-b
        growth = brentq(lambda g: radii(wi, g)[0]-1, 0, left-1.e-8)
        dom = brentq(margin, 0, left-1.e-8) if margin(left-1.e-8) < 0 else None
        item = dict(w=wi, g_grow=float(growth), g_dom=dom, g_close=float(close))
        for key, val in item.items():
            if val is None:
                require(row[key] is None, "overtaking status differs")
            else:
                require(abs(val-row[key]) < 1.e-9, "independent roots differ")
        repeats.append(item)
    return dict(w_rows=len(w), dominance_crossings=int(overtake.sum()),
                max_damping_slope_error=float(slope_error),
                growth_det_residual=float(grow_err), dominance_radius_residual=float(dom_err),
                close_polynomial_residual=float(close_err), close_derivative_residual=float(max(abs(dp))),
                liouville_residual=float(liouville_err), interior_samples=ncheck,
                minimum_sampled_margin_without_overtaking=float(mind),
                independently_bracketed=repeats)


def test_moving(rows, loc):
    lo, hi, g, wd = (np.array([r[k] for r in rows])
                     for k in ("w_lower", "w_upper", "g", "w_dominance_lower"))
    step = np.minimum(1.e-6, .1*(hi-lo))
    for x in [lo+step, hi-step, .5*(lo+hi)]:
        require(negative_roots(x, g) == 2, "interior of moving gap")
    for x in [lo-step, hi+step]:
        require(negative_roots(x, g) == 0, "exterior of moving gap")
    # Verify lower boundary of dominance as a radius equality where interior.
    ix = wd > lo
    r, q, _ = radii(wd[ix], g[ix])
    dom_error = np.max(abs(r-q))
    require(dom_error < 1.e-7, "moving dominance boundary")
    npoints = 0
    for item in rows:
        a, b, y = item["w_lower"], item["w_upper"], item["g"]
        x = a + (b-a)*(np.arange(24)+.5)/24
        r, q, split = radii(x, y)
        require(split > 0., "moving real pair")
        require((r > q) == (x > item["w_dominance_lower"]), "moving dominance")
        if item["w_growth_lower"] is not None:
            low, high = item["w_growth_lower"], item["w_growth_upper"]
            require((r > 1.) == ((x > low) & (x < high)), "moving growth region")
            require(abs(np.linalg.det(period(np.array([low, high]), y) + I4)) < 1.e-10,
                    "moving growth boundaries")
        else:
            require(r < 1., "unexpected amplification on moving interval")
        npoints += x.size

    meet = loc["moving_edges_meet"]
    A = period(meet["w"], meet["g"]) + meet["radius"] * I4
    sv = np.linalg.svd(A, compute_uv=False)
    require(sv[1] > 1.e-2 and sv[2] < 1.e-11, "coincident moving edges")
    peak = loc["growth_maximum"]
    x, y = peak["w"], peak["g"]
    # Independently check stationarity of det(M+I) using a complex step.
    h = 1.e-12
    diff = np.linalg.det(period(x+1j*h, y) + I4).imag/h
    require(abs(diff) < 1.e-6 and abs(np.linalg.det(period(x, y)+I4)) < 1.e-10,
            "maximum-growth condition")
    require(np.linalg.det(period(np.array([x-.001, x+.001]), y)+I4) > 0,
            "neighbours of stationary point")
    require(np.linalg.det(period(x, y-1.e-5)+I4) < 0 < np.linalg.det(period(x, y+1.e-5)+I4),
            "growth above and below maximum")
    d = loc["dominance_meets_close"]
    a = np.exp(d["g"]) * period(d["w"], d["g"]) + I4
    dp = sum(np.linalg.det(np.delete(np.delete(a, j, 0), j, 1)) for j in range(4))
    require(abs(np.linalg.det(a)) < 1.e-10 and abs(dp) < 1.e-10, "equal radii at coalescence")
    return dict(loss_rows=len(g), interior_samples=npoints, moving_dom_error=float(dom_error),
                peak_determinant_derivative=float(diff), edge_meeting_singular_values=sv.tolist(),
                coalescence_scaled_derivative=float(dp))


def verify_exit_projection(cases):
    """Reproduce the T=4 projected signs and phases in displacement coordinates."""
    def phase(v):
        # v[0] is displacement, so the stated projection uses v[0]-v[2].
        e, ht = v[0]-v[2], v[1]
        return np.angle((e+1j*ht) * np.conj(e-1j*ht))

    def discrepancy(first, second):
        return abs(np.angle(np.exp(1j*(first-second))))

    rows = cases["Matter_incomp_T4"] + cases["Matter_incomp_T4_0749"]
    finite, limiting = [], []
    for row in rows:
        w, g = row["w_mid"], row["g"]
        require(w == row["w_c"], "matter interface momentum")
        U1, U2 = (segment(w, g, w0, 1.) for w0 in (1.5, 2.5))
        m1, m2 = U2 @ U1 @ U1 @ U2, U1 @ U2 @ U2 @ U1
        v = np.array([2., 1., 1., 1.])/2
        for n in range(1, 41):
            v = m1 @ v
            if n in (5, 10, 20, 40):
                finite.append(discrepancy(phase(v), row[f"phi_N{n}"]))
        for j, m in enumerate((m1, m2), 1):
            lam, R = np.linalg.eig(m)
            i, k = np.argsort(abs(lam))[-2:]
            unique = abs(lam[k]) > abs(lam[i])+1.e-10
            require(unique == row["is_real_dom"], "leading mode at T=4")
            if unique:
                require(abs(lam[k].imag) < 1.e-10, "nonreal unique mode")
                angle = phase(R[:, k])
                limiting.append(discrepancy(angle, row[f"phi_inf_{j}"]))
                require(np.sign(np.sin(angle)) == row[f"sgn_phi_{j}"], "exit-phase sign")
            else:
                require(row[f"phi_inf_{j}"] is None and row[f"sgn_phi_{j}"] is None,
                        "single-mode readout assigned after dominance loss")
    require(max(finite+limiting) < 1.e-8, "projection in displacement coordinates")
    return dict(momentum_loss_rows=len(rows), finite_phase_count=len(finite),
                leading_phase_count=len(limiting), max_finite_error_rad=float(max(finite)),
                max_limiting_error_rad=float(max(limiting)))



def verify_photon_example(rows):
    errors = []
    for row in rows:
        for w, prefix in [(row["w_mid"], "fixed_"), (row["w_c"], "iface_gen_")]:
            U1 = segment(w, row["g"], 1.5, 1.5)
            U2 = segment(w, row["g"], 2.5, 1.5)
            psi = np.array([2., 1., 1., 1.])/2
            norms = [1.]
            for mat in [U2 @ U1 @ U1 @ U2, U1 @ U2 @ U2 @ U1]:
                for _ in range(20):
                    psi = mat @ psi
                    norms.append(np.linalg.norm(psi - np.array([psi[2], 0., 0., 0.])))
            for k, v in [("contrast_min", norms[20]/max(1., min(norms[21:]))),
                         ("contrast_end", norms[20]/max(1., norms[40])),
                         ("post_floor", min(norms[21:])/norms[20])]:
                errors.append(abs(v-row[prefix+k]))
    require(max(errors) < 1.e-9, "photon example mismatch")
    return float(max(errors))


def main():
    data = json.loads((BASE / "results_pc012516.json").read_text())
    summary = json.loads((BASE / "result.json").read_text())
    m = data["matter_gap_T4"]
    checks = {"table_counts": verify_tables(data, summary)}
    print("JSON and CSV records agree.")
    checks["phases"] = verify_phases(data["part1_zak_quantization"]["lorentz"])
    print("Paired Wilson loops reproduced with the augmented pencils.")
    checks["thresholds"] = test_slices(m["fixed_w"])
    print("Fixed-momentum thresholds and interval samples verified.")
    checks["moving"] = test_moving(m["fixed_g"], m["landmarks"])
    print("Moving edges and distinct growth and dominance boundaries verified.")
    cases = data["part2_hopfield_dichotomy"]["cases"]
    checks["matter_exit"] = verify_exit_projection(cases)
    print("Matter-like finite and single-mode exit phases verified.")
    checks["interface_max_error"] = verify_photon_example(cases["Clean_photon_incomp_T6"])
    with (BASE / "verification.json").open("w") as stream:
        json.dump(checks, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print("Photonic interface contrasts verified. Wrote verification.json.")


if __name__ == "__main__":
    main()
