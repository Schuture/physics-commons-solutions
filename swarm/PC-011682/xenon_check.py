#!/usr/bin/env python3
"""Recompute the two fixed-eta xenon benchmarks and the eta=0.50 control.

This diagnostic uses the stated conditional error budget, with no BAU input.
It also evaluates the finite-splitting amplitude at the inferred center.
"""

import numpy as np
import bau_propagation as bp
import bb_inversion as bb
import hnl_rates as hr
import revision_checks as rev
from window_reach import save


def point(M, eta, label):
    U2 = 1.0e-7
    phase = hr.NUFIT60["IH"]["delta"]
    Ue2 = float(U2 * hr.flavor_fractions_leading("IH", eta)[0])
    m, V = hr.light_masses_and_pmns("IH", eta)
    mbb = np.dot(m, V[0] ** 2)
    # For IH only: w_e = c13 (sqrt(m1)*c12 + i sqrt(m2)*s12*exp(i*eta)).
    we = np.sqrt(m[0]) * V[0, 0] + 1j * np.sqrt(m[1]) * V[0, 1]
    phi = np.angle(we**2 / mbb)
    x = float((-phi / 2.0) % np.pi)

    def coefficients(**changes):
        A0, A, Ap = bb.A_and_Ap(M, "136Xe", **changes)
        return abs(1 - A / A0), 0.5 * M * M * abs(Ap / A0)

    def center(c1, c2):
        return float(c1 * abs(mbb) / (c2 * Ue2))

    c1, c2 = coefficients()
    mu = center(c1, c2)
    limit = float(bb.mbar_limit_from_T12(3.8e28, "136Xe"))
    t = float(limit / (abs(mbb) * c1))
    assert 0 < t < 1
    max_angle = float(np.arcsin(t))
    centers = [
        center(*coefficients(M0_override=M0, g1_pp_override=g))
        for M0 in (2.0, 2.7, 3.5)
        for g in (0.17, 0.36)
    ]
    nme = float(0.5 * np.ptp(centers) / np.mean(centers))

    def evaluate(ratio=mu, rw=x, delta=phase):
        return rev.yb_solve("IH", M, ratio, rw, U2, eta, delta=delta)

    yc = evaluate()
    shifts = {
        "lambda": [evaluate(rw=x + sign * 0.5 * max_angle) for sign in (-1, 1)],
        "mu_exp": [evaluate(ratio=mu * (1 + sign * t)) for sign in (-1, 1)],
        "mu_NME": [evaluate(ratio=mu * (1 + sign * nme)) for sign in (-1, 1)],
        "delta": [evaluate(delta=phase + sign * np.deg2rad(15.0)) for sign in (-1, 1)],
    }
    errors = {k: 0.5 * abs(hi - lo) / abs(yc) for k, (lo, hi) in shifts.items()}
    best = float(np.hypot(errors["lambda"], errors["mu_exp"]))
    ext = float(np.linalg.norm(list(errors.values())))
    y = hr.im_w_from_U2("IH", M, U2, mu, x)
    residual, _ = hr.bb_mbar_and_T12("IH", M, mu, x, y, eta, isotope="136Xe")
    return dict(
        dataset=label,
        M_GeV=M,
        U2=U2,
        Ue2=Ue2,
        eta_rad=eta,
        delta_rad=float(phase),
        center_x_rad=x,
        phi_rad=float(phi),
        mu_c=mu,
        dM_c_MeV=1.0e3 * M * mu,
        limit_meV=1.0e12 * limit,
        residual_meV=float(1.0e12 * residual),
        lambda_max_deg=float(np.rad2deg(max_angle)),
        mu_exp_rel=t,
        mu_NME_rel=nme,
        NME_centers=centers,
        Yc=yc,
        shifts=shifts,
        components=errors,
        best=best,
        extended=ext,
    )


def main():
    rows = []
    try:
        for label, inputs in [("IC19", rev.IC19_HARDCODED), ("IC24", rev.NUFIT60_IC24_SK)]:
            rev.set_nufit(inputs)
            for M, eta in [(0.75, 1.35), (1.0, 1.35)] + ([(1.0, 0.5)] if label == "IC19" else []):
                # Keep distinct benchmarks independent of previous rate-cache state.
                bp._RATE_CACHE.clear()
                r = point(M, eta, label)
                rows.append(r)
                print(
                    label,
                    M,
                    eta,
                    r["Yc"],
                    r["best"],
                    r["extended"],
                    r["components"],
                    "residual in meV",
                    r["residual_meV"],
                    flush=True,
                )
    finally:
        rev.set_nufit(rev.IC19_HARDCODED)
        bp._RATE_CACHE.clear()
    save("xenon_check.json", dict(isotope="136Xe", T_lower_years=3.8e28, rows=rows))


if __name__ == "__main__":
    main()
