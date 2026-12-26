"""Alternative discretizations and consistency checks, separate from production.

Re-run after run_revision.py, bounce_check.py and loop_response.py.
The determinant check uses log-radius transfer matrices and the single
asymptotic subtraction in Dunne & Kirsten hep-th/0607066, Eq. (1.9).
"""

from __future__ import annotations
from dataclasses import replace
import json
import washout as w
import numpy as np
from dr_xsm import match_xsm_3d
from two_step import critical, matched
from run_revision import DATA, F2, OFF, write
from sphaleron_3d import solve_sphaleron_bvp, solve_sphaleron_cheb
from bounce_3d import solve_bounce_2field
from scipy.interpolate import CubicSpline
from scipy.special import zeta
from scipy.optimize import brentq
from scipy.integrate import simpson


def read(key):
    return json.loads((DATA / (key + ".json")).read_text())


def masses():
    """Recombine the hard log and the temporal scale difference. All
    temporal couplings drop out of the logarithmic slope. Check both
    the additive constants and the slopes independently of mass_log_terms.
    """
    # Five-point derivative to calculate c from zeta, rather than using
    # the stored decimal in the thermal map.
    d = 0.0004
    deriv = (
        zeta(2 - 2 * d, 1) - 8 * zeta(2 - d, 1) + 8 * zeta(2 + d, 1) - zeta(2 + 2 * d, 1)
    ) / (12 * d)
    c = 0.5 * (np.log(8 * np.pi / 9) + deriv / zeta(2.0, 1) - 2 * np.euler_gamma)
    rows = []

    def check_at(M, T):
        bare = match_xsm_3d(replace(OFF, M_S=M), T)
        G, Y, A, B, L = [bare[k] for k in ("g3_sq", "gp3_sq", "a2_3", "b4_3", "lam3_hard")]
        h, hp = bare["h3"], bare["hp3"]
        # Get the LO hypercharge coupling from its independently evolved
        # inverse rather than using the returned hard-matched gp3_sq.
        from dr_xsm import GP_0, MZ_POLE

        yp = 1 / (1 / GP_0**2 - (41.0 / 3) * np.log(np.pi * T / MZ_POLE) / (16 * np.pi**2))
        hpp_sq = bare["g2_4d"] * yp * T * T / 4
        C = (
            (51 * G * G - 5 * Y * Y - 18 * G * Y) / 16
            + 3 * (3 * G + Y) * L
            - 12 * L * L
            - 0.5 * A * A
        )
        D = 6 * h * (2 * G - h) - 2 * hp * hp - 3 * hpp_sq - 0.75 * G * G
        E = A * (3 * G + Y - 2 * A) - 6 * B * B
        gap = []
        for ratio in [0.5, 1.0, 2.0]:
            new = match_xsm_3d(replace(F2, M_S=M, lambda3_over_T=ratio), T)
            hard = np.log(3.0 / ratio) + c
            dh = (C * hard + D * (np.log(3) + c)) / (4 * np.pi) ** 2
            ds = E * hard / (4 * np.pi) ** 2
            gap += [new["m3_sq"] - bare["m3_sq"] - dh, new["muS3_sq"] - bare["muS3_sq"] - ds]
        if max(abs(np.array(gap))) > 1.0e-7:
            raise RuntimeError("mass matching coefficients or scale slope")
        rows.append(dict(M_S=M, T=T, max_abs_mass2_error=max(abs(np.array(gap)))))

    for M, T in [(215.0, 123.475), (218.0, 124.0), (218.1, 100.0), (214.5, 132.0)]:
        check_at(M, T)
    # Check the signed coexistence root with the potential difference.
    model = replace(F2, M_S=215.0)

    def dv(t):
        p = matched(model, t)
        return p.V_hat(0.0, np.sqrt(-p.y_S / p.x_S)) - p.V_hat(np.sqrt(-p.y / p.x), 0.0)

    tc = brentq(dv, 120.0, 125.0)
    return dict(
        c=c,
        mass2_checks=rows,
        direct_degeneracy_215=tc,
        difference_Tc=tc - critical(model)["T_c"],
    )


def path_bounce(p):
    # Original path-deformation solver in rho=g3^2*r units. Require
    # successful refinement, no fallback to the one-dimensional path.
    for n in (25, 12, 16):
        b = solve_bounce_2field(p, max_deform=n, tol_bvp=2.0e-8, compute_neg_modes=True)
        if (
            b.method.endswith("solve_bvp")
            and abs(b.derrick_rel) < 1.0e-6
            and b.res_norm < 1.0e-7
            and b.n_neg == 1
        ):
            return b
    raise RuntimeError("alternate path solve failed")


def transfer(fn, m2, R, n, L=256, r0=1.0e-5):
    """Log-radius propagation for the regular radial solution.

    For t=log r and u=sqrt(r) f(t), f''=k^2 f with k^2=nu^2+r^2 M^2.
    Propagate f'/f and log f with exact transfer across each constant
    midpoint cell. Compare to a second channel with the asymptotic mass.
    """
    x, dx = np.linspace(np.log(r0), np.log(R), n + 1, retstep=True)
    r = np.exp((x[1:] + x[:-1]) * 0.5)
    W = r[:, None] ** 2 * np.stack((fn(r), np.full_like(r, m2)), axis=-1)
    nu = np.arange(L + 1) + 0.5
    nu2 = nu**2
    P = np.stack([nu, nu])
    tot = np.zeros_like(nu)
    for a in W:
        k2 = nu2 + a[:, None]
        k = np.sqrt(np.abs(k2))
        t = k * dx
        co = np.cosh(t)
        si = np.sinh(t) / np.maximum(k, 1.0e-100)
        if k2[0, 0] <= 0:
            neg = k2 <= 0
            co[neg] = np.cos(t[neg])
            si[neg] = dx * np.sinc(t[neg] / np.pi)
        den = co + P * si
        P = (k2 * si + P * co) / den
        tot += np.log1p((den[0] - den[1]) / den[1])
    # In D=1/2 ln det the DK (1.9) counterterm is 1/2 int r U(r) dr
    # per partial wave. No separate tadpole is added in this formula.
    terms = nu * tot - 0.5 * dx * np.sum(W[:, 0] - W[:, 1])

    def summed(cut):
        idx = np.arange(int(0.6 * cut), cut + 1)
        c = np.polynomial.polynomial.polyfit((cut / nu[idx]) ** 2, terms[idx] * nu[idx] ** 2, 3)
        tail = sum(v * cut ** (2 * i) * zeta(2 + 2 * i, cut + 1.5) for i, v in enumerate(c))
        return terms[: cut + 1].sum() + tail

    return dict(radial_steps=n, L=L, D=summed(L), D_half_L=summed(L // 2))


def alternative_dets(m, T, reference, *, check_bubble=True):
    p = matched(m, T)
    # Adaptive BVP profiles replace the spectral sphaleron and z-bounce.
    r = solve_sphaleron_bvp(p, R_max=36.0, tol=2.0e-9)
    h = CubicSpline(r.xi, r.h)
    mass = lambda z: p.y_S / r.v_phi**2 + 0.5 * p.x_HS * h(z) ** 2
    s0 = p.y_S / r.v_phi**2 + 0.5 * p.x_HS

    def test(f, mi, R, goal):
        rows = [transfer(f, mi, R, n) for n in (4096, 8192)]
        improved = (4 * rows[-1]["D"] - rows[-2]["D"]) / 3.0
        if abs(improved - goal) > 0.001:
            raise RuntimeError("determinants disagree")
        return dict(mesh=rows, extrapolated=improved, reference=goal, difference=improved - goal)

    s_check = test(mass, s0, 36.0, reference["sph"]["D"])
    checks = dict(M_S=m.M_S, T=T, sph=s_check, S_sph=r.S_3D, virial_sph=r.derrick_rel)
    if check_bubble:
        b = path_bounce(p)
        phi = CubicSpline(b.rho, b.phi)
        sig = CubicSpline(b.rho, b.sig)
        mass_b = lambda rho: p.y_S + 3 * p.x_S * sig(rho) ** 2 + 0.5 * p.x_HS * phi(rho) ** 2
        b_check = test(mass_b, -2 * p.y_S, b.rho[-1], reference["bubble"]["D"])
        checks.update(B=b.S3, virial_bubble=b.derrick_rel, n_neg=b.n_neg, SS_bubble=b_check)
    return checks


def direct_washout(m, Tn):
    """No E(x) or y(T) spline. Uniform mesh in temperature on the
    contributing region, composite GL in the far tail. Re-solve the
    sphaleron at every point. Compare to the full transformed integral.
    """

    def f(T):
        p = matched(m, T)
        res = solve_sphaleron_cheb(p, N=60, R_max=26.0, tol=1.0e-10)
        if not (abs(res.derrick_rel) < 1.0e-7 and res.res_norm < 1.0e-7):
            raise RuntimeError("direct sphaleron check")
        # Write Friedmann and Gamma/T^3/(T*H) separately to check units.
        H = np.sqrt((8 * np.pi / 3) * (np.pi**2 / 30) * 107.75 * T**4) / 1.22e19
        rate = T**4 * np.exp(-res.S_3D)
        return (39 / 2) * (rate / T**3) / (T * H)

    t = np.linspace(Tn - 16.0, Tn, 257)
    values = np.array([f(T) for T in t])
    nodes, weights = np.polynomial.legendre.leggauss(10)
    edges = [0.3 * Tn, Tn - 35.0, Tn - 24.0, Tn - 16.0]
    low = 0.0
    for lo, hi in zip(edges, edges[1:]):
        half = (hi - lo) / 2
        low += half * sum(wt * f(lo + half * (1 + z)) for z, wt in zip(nodes, weights))
    ans = {str(16.0 * k / 256): low + simpson(values[::k], x=t[::k]) for k in (16, 8, 4, 2, 1)}
    ref = w.gauss(m, Tn)["LO"]
    if abs(ans["0.0625"] / ref - 1.0) > 1.0e-6:
        raise RuntimeError("direct uniform temperature check")
    return dict(M_S=m.M_S, T_n=Tn, W_by_step_GeV=ans, tail=low, W_GL=ref)


def main():
    det = read("singlet_loop")
    r = det["F2"]["det"]
    m = replace(F2, M_S=r["M_S"])
    out = dict(matching=masses(), F2=alternative_dets(m, r["T"], r["series"][-1]))
    print("matched", out["F2"], flush=True)
    for M in (214.5, 215.0):
        h = det["posted_" + str(M)]
        out["posted_" + str(M)] = alternative_dets(
            replace(OFF, M_S=M), h["T"], h["series"][-1], check_bubble=False
        )
    a = next(c for c in read("bounce_check") if c["M_S"] == 215.0)
    alt = path_bounce(matched(replace(F2, M_S=215.0), a["T_min"]))
    out["minimum_215"] = dict(
        T=a["T_min"], B=alt.S3, reference=a["B_min"], virial=alt.derrick_rel, n_neg=alt.n_neg
    )
    out["direct_W"] = [direct_washout(m, r["T"])]
    for c in read("controls")["posted_Tn"][:3]:
        out["direct_W"].append(direct_washout(replace(OFF, M_S=c["M_S"]), c["T_n"]))
        print(out["direct_W"][-1], flush=True)
    write("crosschecks", out)


if __name__ == "__main__":
    main()
