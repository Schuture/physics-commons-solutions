"""Reproducible multigrid 2D static PDE verification of the finite-ell S^1/Z_2
orbifold w=2 coalescence barrier Delta tilde_mu_bar(beta, ell).

Compares:
  - Coalesced w=2 string on the fixed plane w=0: half of a charge-2 (m=2)
    periodic monopole chain on the covering circle of period L_cov = 2*ell.
  - Midpoint bulk w=2 string at w0 = ell/2: a charge-1 (m=1) periodic
    monopole chain of period L = ell.

At matched rho_IR >> 2*ell, the exact asymptotic relation is
  Delta tilde_mu_bar(beta, ell) = 4*pi*(B_2(beta)/2 - B_1(beta)) - 4*pi*ln(2)/ell + O(exp(-m_W*ell)).
Writes ./data/barrier_finite_ell.json.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize, brentq
from scipy.interpolate import RegularGridInterpolator


def make_stretched_rho(rho_IR, Nr, rho_core=3.0, frac_core=0.5):
    if rho_IR <= rho_core * 2.0:
        return np.linspace(0.0, rho_IR, Nr)
    def f(c):
        return np.sinh(c * frac_core) / np.sinh(c) - rho_core / rho_IR
    c = brentq(f, 1e-4, 20.0)
    return rho_IR * np.sinh(c * np.linspace(0.0, 1.0, Nr)) / np.sinh(c)


def prolong(rho_c, w_c, fields_c, rho_f, w_f):
    Rf, Wf = np.meshgrid(rho_f, w_f, indexing="ij")
    pts = np.stack([np.clip(Rf, rho_c[0], rho_c[-1]), np.clip(Wf, w_c[0], w_c[-1])], axis=-1)
    return tuple(
        RegularGridInterpolator((rho_c, w_c), arr, method="linear", bounds_error=False, fill_value=None)(pts)
        for arr in fields_c
    )


def solve_once(m, L, beta, rho_IR, Nr, Nw, maxiter=4500, gtol=1e-6, init_state=None):
    rho = make_stretched_rho(rho_IR, Nr, rho_core=min(3.5, 0.4 * L), frac_core=0.5)
    w = np.linspace(0.0, 0.5 * L, Nw)
    dr = np.diff(rho)[:, None]
    dw = w[1] - w[0]
    rc = 0.5 * (rho[:-1] + rho[1:])[:, None]
    dr_t = np.zeros((Nr, 1))
    dr_t[0, 0] = 0.5 * dr[0, 0]
    dr_t[1:-1, 0] = 0.5 * (dr[:-1, 0] + dr[1:, 0])
    dr_t[-1, 0] = 0.5 * dr[-1, 0]

    if init_state is not None:
        p1, p2, a1, a2, Aw, Ar = prolong(*init_state, rho, w)
    else:
        R, W = np.meshgrid(rho, w, indexing="ij")
        r = np.sqrt(R**2 + W**2 + 1e-30)
        xs = np.maximum(r, 1e-4)
        H = np.where(r < 1e-4, r / 3.0, 1.0 / np.tanh(xs) - 1.0 / xs)
        if beta > 1.5:
            H = np.tanh(0.55 * beta * r)
        K = np.where(r < 1e-4, 1.0 - r**2 / 6.0, xs / np.sinh(np.minimum(xs, 50.0)))
        th0 = np.arctan2(R, W) if m == 1 else np.arctan2(R**2, W * np.sqrt(R**2 + 0.5))
        th_inf = 0.5 * np.pi * (1.0 - 2.0 * W / L)
        blend = 1.0 - np.exp(-(R / (0.35 * L))**2)
        th = (1.0 - blend) * th0 + blend * th_inf
        p1 = H * np.cos(th)
        p2 = H * np.sin(th)
        a1 = (1.0 - blend) * m * (np.cos(th0)**2 + K * np.sin(th0)**2) + blend * (m * 2.0 * W / L) * np.cos(th_inf)
        a2 = (1.0 - blend) * m * ((1.0 - K) * np.sin(th0) * np.cos(th0)) + blend * (m * 2.0 * W / L) * np.sin(th_inf)
        Aw = (1.0 - blend) * (R * (1.0 - K) / (r**2 + 1e-12)) + blend * (np.pi / L)
        Ar = (1.0 - blend) * (-W * (1.0 - K) / (r**2 + 1e-12))

    ww = np.ones((1, Nw))
    ww[0, 0] = 0.5
    ww[0, -1] = 0.5
    rho_n = rho[:, None]
    W_r = 2.0 * np.pi * rc * dr * dw * ww
    W_ar = W_r / (rc**2)
    W_w = 2.0 * np.pi * rho_n * dr_t * dw
    W_aw = np.where(rho_n > 0, W_w / np.maximum(rho_n**2, 1e-30), 0.0)
    W_pl = 2.0 * np.pi * rc * dr * dw
    W_n = 2.0 * np.pi * rho_n * dr_t * dw * ww
    W_c = np.where(rho_n > 0, W_n / np.maximum(rho_n**2, 1e-30), 0.0)
    th_e = 0.5 * np.pi * (1.0 - 2.0 * w / L)

    def apply_bc(p1, p2, a1, a2, Aw, Ar):
        p2[0, :] = 0.0; p1[0, :] = p1[1, :]
        a1[0, :] = float(m); a2[0, :] = 0.0; Aw[0, :] = 0.0; Ar[0, :] = 0.0
        p1[:, 0] = 0.0; p2[:, 0] = p2[:, 1]
        a1[:, 0] = a1[:, 1]; a2[:, 0] = 0.0; Aw[:, 0] = Aw[:, 1]; Ar[:, 0] = 0.0
        p2[:, -1] = 0.0; p1[:, -1] = p1[:, -2]
        a1[:, -1] = float(m); a2[:, -1] = 0.0; Aw[:, -1] = Aw[:, -2]; Ar[:, -1] = 0.0
        p1[-1, :] = np.cos(th_e); p2[-1, :] = np.sin(th_e)
        a1[-1, :] = (m * 2.0 * w / L) * np.cos(th_e)
        a2[-1, :] = (m * 2.0 * w / L) * np.sin(th_e)
        Aw[-1, :] = np.pi / L; Ar[-1, :] = 0.0
        p1[0, 0] = 0.0; p2[0, 0] = 0.0

    def eg(p1, p2, a1, a2, Aw, Ar):
        tr = -Ar[:-1, :] * dr; ct, st = np.cos(tr), np.sin(tr)
        rp1 = p1[:-1, :] * ct - p2[:-1, :] * st; rp2 = p1[:-1, :] * st + p2[:-1, :] * ct
        dp1r = (p1[1:, :] - rp1) / dr; dp2r = (p2[1:, :] - rp2) / dr
        ra1 = a1[:-1, :] * ct - a2[:-1, :] * st; ra2 = a1[:-1, :] * st + a2[:-1, :] * ct
        da1r = (a1[1:, :] - ra1) / dr; da2r = (a2[1:, :] - ra2) / dr
        tw = -Aw[:, :-1] * dw; cw, sw = np.cos(tw), np.sin(tw)
        wp1 = p1[:, :-1] * cw - p2[:, :-1] * sw; wp2 = p1[:, :-1] * sw + p2[:, :-1] * cw
        dp1w = (p1[:, 1:] - wp1) / dw; dp2w = (p2[:, 1:] - wp2) / dw
        wa1 = a1[:, :-1] * cw - a2[:, :-1] * sw; wa2 = a1[:, :-1] * sw + a2[:, :-1] * cw
        da1w = (a1[:, 1:] - wa1) / dw; da2w = (a2[:, 1:] - wa2) / dw
        Fwr = (Ar[:-1, 1:] - Ar[:-1, :-1]) / dw - (Aw[1:, :-1] - Aw[:-1, :-1]) / dr
        cr = a1 * p2 - a2 * p1; p2m1 = p1**2 + p2**2 - 1.0
        E = (np.sum(W_r * (dp1r**2 + dp2r**2)) + np.sum(W_ar * (da1r**2 + da2r**2))
             + np.sum(W_w * (dp1w**2 + dp2w**2)) + np.sum(W_aw * (da1w**2 + da2w**2))
             + np.sum(W_pl * Fwr**2) + np.sum(W_c * cr**2) + np.sum(W_n * (0.25 * beta**2) * p2m1**2))
        gp1 = np.zeros_like(p1); gp2 = np.zeros_like(p2)
        ga1 = np.zeros_like(a1); ga2 = np.zeros_like(a2)
        gAw = np.zeros_like(Aw); gAr = np.zeros_like(Ar)
        c = 2.0 * W_r / dr; gp1[1:, :] += c * dp1r; gp2[1:, :] += c * dp2r
        gp1[:-1, :] -= c * (dp1r * ct + dp2r * st); gp2[:-1, :] -= c * (-dp1r * st + dp2r * ct)
        gAr[:-1, :] += 2.0 * W_r * (-dp1r * rp2 + dp2r * rp1)
        c = 2.0 * W_ar / dr; ga1[1:, :] += c * da1r; ga2[1:, :] += c * da2r
        ga1[:-1, :] -= c * (da1r * ct + da2r * st); ga2[:-1, :] -= c * (-da1r * st + da2r * ct)
        gAr[:-1, :] += 2.0 * W_ar * (-da1r * ra2 + da2r * ra1)
        c = 2.0 * W_w / dw; gp1[:, 1:] += c * dp1w; gp2[:, 1:] += c * dp2w
        gp1[:, :-1] -= c * (dp1w * cw + dp2w * sw); gp2[:, :-1] -= c * (-dp1w * sw + dp2w * cw)
        gAw[:, :-1] += 2.0 * W_w * (-dp1w * wp2 + dp2w * wp1)
        c = 2.0 * W_aw / dw; ga1[:, 1:] += c * da1w; ga2[:, 1:] += c * da2w
        ga1[:, :-1] -= c * (da1w * cw + da2w * sw); ga2[:, :-1] -= c * (-da1w * sw + da2w * cw)
        gAw[:, :-1] += 2.0 * W_aw * (-da1w * wa2 + da2w * wa1)
        cf = 2.0 * W_pl * Fwr
        gAr[:-1, 1:] += cf / dw; gAr[:-1, :-1] -= cf / dw
        gAw[1:, :-1] -= cf / dr; gAw[:-1, :-1] += cf / dr
        cc = 2.0 * W_c * cr; gp2 += cc * a1; gp1 -= cc * a2; ga1 += cc * p2; ga2 -= cc * p1
        cv = W_n * (beta**2) * p2m1; gp1 += cv * p1; gp2 += cv * p2
        return E, (gp1, gp2, ga1, ga2, gAw, gAr)

    sh = (Nr, Nw); ns = Nr * Nw
    def pack(vs): return np.concatenate([v.ravel() for v in vs])
    def unpack(x): return tuple(x[k * ns:(k + 1) * ns].reshape(sh) for k in range(6))

    def obj(x):
        vs = list(unpack(x)); apply_bc(*vs); E, gs = eg(*vs)
        gp1, gp2, ga1, ga2, gAw, gAr = [g.copy() for g in gs]
        gp1[1, :] += gp1[0, :]; gp1[0, :] = 0; gp2[0, :] = 0
        ga1[0, :] = 0; ga2[0, :] = 0; gAw[0, :] = 0; gAr[0, :] = 0
        gp2[:, 1] += gp2[:, 0]; gp2[:, 0] = 0; gp1[:, 0] = 0
        ga1[:, 1] += ga1[:, 0]; ga1[:, 0] = 0; ga2[:, 0] = 0
        gAw[:, 1] += gAw[:, 0]; gAw[:, 0] = 0; gAr[:, 0] = 0
        gp1[:, -2] += gp1[:, -1]; gp1[:, -1] = 0; gp2[:, -1] = 0
        ga1[:, -1] = 0; ga2[:, -1] = 0
        gAw[:, -2] += gAw[:, -1]; gAw[:, -1] = 0; gAr[:, -1] = 0
        for g in (gp1, gp2, ga1, ga2, gAw, gAr):
            g[-1, :] = 0
        return E, pack((gp1, gp2, ga1, ga2, gAw, gAr))

    apply_bc(p1, p2, a1, a2, Aw, Ar)
    res = minimize(obj, pack((p1, p2, a1, a2, Aw, Ar)), method="L-BFGS-B", jac=True,
                   options={"maxiter": maxiter, "ftol": 1e-14, "gtol": gtol, "maxcor": 20})
    fields = list(unpack(res.x)); apply_bc(*fields)
    return float(res.fun), int(res.nit), float(np.max(np.abs(res.jac))), (rho, w, tuple(fields))


def mg(m, L, beta, rho_IR, Nr, Nw):
    st = None
    for (nr, nw, mi) in [(Nr // 2, Nw // 2, 2500), (Nr, Nw, 5000)]:
        E, nit, g, st = solve_once(m, L, beta, rho_IR, nr, nw, maxiter=mi, gtol=1e-6, init_state=st)
    return E, nit, g


if __name__ == "__main__":
    DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    with open(os.path.join(DATA, "b_curves.json")) as f:
        bc = json.load(f)
    b1 = next(r["B1"] for r in bc["b1"] if r["beta"] == 1.0)
    b2 = next(r["B2"] for r in bc["b2"] if r["beta"] == 1.0)
    bar_inf = 4.0 * np.pi * (0.5 * b2 - b1)

    rows = []
    print(f"=== Finite-ell S^1/Z_2 w=2 Barrier (beta=1.0, bar_inf={bar_inf:.6f}) ===")
    for ell in [6.0, 8.0, 12.0]:
        rho_IR = max(3.5 * 2.0 * ell, 42.0)
        E_mid, n1, g1 = mg(1, ell, 1.0, rho_IR, 160, 64)
        E_m2_cov, n2, g2 = mg(2, 2.0 * ell, 1.0, rho_IR, 160, 80)
        E_fp = 0.5 * E_m2_cov
        dmu_num = E_fp - E_mid
        shift = 4.0 * np.pi * np.log(2.0) / ell
        dmu_an = bar_inf - shift
        rows.append({
            "beta": 1.0, "ell": ell, "rho_IR": rho_IR,
            "E_mid": E_mid, "grad_mid": g1, "nit_mid": n1,
            "E_fp_m2": E_fp, "grad_m2": g2, "nit_m2": n2,
            "dmu_bar_2d": dmu_num, "dmu_bar_inf": bar_inf,
            "image_shift_4pi_ln2_over_ell": shift,
            "dmu_bar_asym": dmu_an,
            "diff_2d_minus_asym": dmu_num - dmu_an,
        })
        print(f"  ell={ell:4.1f} rho_IR={rho_IR:5.1f}: E_mid={E_mid:.5f} (g={g1:.1e}), E_fp_m2={E_fp:.5f} (g={g2:.1e}) | 2D={dmu_num:.5f} vs asym={dmu_an:.5f} (diff={dmu_num-dmu_an:+.5f})")
        sys.stdout.flush()

    out = {"beta": 1.0, "B1": b1, "B2": b2, "dmu_bar_inf": bar_inf, "rows": rows}
    with open(os.path.join(DATA, "barrier_finite_ell.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("BARRIER_FINITE_ELL DONE")
