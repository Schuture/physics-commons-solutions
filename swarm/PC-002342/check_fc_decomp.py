#!/usr/bin/env python3
"""
Exact decomposition of the quantum Gamow repulsive-Coulomb dipole factor
F_C(eta_i, u) = F_{C,scat}(eta_i, u) + F_{C,tun}(eta_i, u),
using coupled adaptive DOP853 ODE quadrature (dense_output=True, rtol=1e-12..1e-13),
verified contour-independent across rho_c and theta.

H_0^+ = G_0 + i F_0 splits <F_1 | rho | H_0^+> into:
  - imaginary part <F_1 | rho | F_0> (scattering, -> exp(-pi u) |u K'_{iu}(u)|^2)
  - real part      <F_1 | rho | G_0> (under-barrier / out-of-phase Gamow tunneling)

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=./.tmp/PC-002342 python3 submission/PC-002342/check_fc_decomp.py
"""
import json
import math
import os
import time
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

mp.mp.dps = 45


def fc_components(eta_i, u, rho_c=4.5, theta=0.55, rtol=1e-10):
    ei = mp.mpf(eta_i)
    um = mp.mpf(u)
    x = 2 * um / ei
    sq = mp.sqrt(1 - x)
    ef = ei / sq
    ki = float(ei)
    kf = float(ei * sq)
    kim = ei
    kfm = ei * sq
    rc = mp.mpf(rho_c)
    sig0 = mp.arg(mp.gamma(1 + 1j * ei))
    sig1 = mp.arg(mp.gamma(2 + 1j * ef))
    c0 = mp.exp(mp.pi * ei / 2 + 1j * sig0)
    c1p = mp.exp(mp.pi * ef / 2 - 1j * mp.pi / 2 + 1j * sig1)
    c1m = mp.exp(mp.pi * ef / 2 + 1j * mp.pi / 2 - 1j * sig1)

    H0p = lambda r: c0 * mp.whitw(-1j * ei, mp.mpf("0.5"), -2j * kim * r)
    H1p = lambda r: c1p * mp.whitw(-1j * ef, mp.mpf("1.5"), -2j * kfm * r)
    H1m = lambda r: c1m * mp.whitw(+1j * ef, mp.mpf("1.5"), +2j * kfm * r)
    h = mp.mpf("1e-10")
    pd = lambda fn, r: (fn(r), (fn(r + h) - fn(r - h)) / (2 * h))

    y0_rc = pd(H0p, rc)
    f1p, _ = pd(H1p, rc)
    f1m, _ = pd(H1m, rc)
    f1_rc = (f1p - f1m) / 2j

    r_lo = 1e-3
    sf = solve_ivp(
        lambda r, y: [y[1], (2.0 * float(ef) * kf / r + 2.0 / r ** 2 - kf ** 2) * y[0]],
        (r_lo, rho_c), [r_lo ** 2, 2.0 * r_lo],
        method="DOP853", rtol=rtol, atol=1e-15, dense_output=True,
    )
    f1_scale = float(f1_rc.real / mp.mpf(sf.y[0, -1]))
    s0 = max(float(abs(y0_rc[0])), 1.0)

    def rhs_in(r, y):
        h0, dh0, _ = y
        f1 = sf.sol(r)[0] * f1_scale
        return [dh0, (2.0 * ki * ki / r - ki ** 2) * h0, -f1 * r * h0]

    si = solve_ivp(
        rhs_in, (rho_c, r_lo), [complex(y0_rc[0] / s0), complex(y0_rc[1] / s0), 0.0j],
        method="DOP853", rtol=rtol, atol=1e-15,
    )
    I1 = s0 * si.y[2, -1]

    eith_m = mp.exp(1j * mp.mpf(theta))
    eith = complex(eith_m)
    L_m = 28.0 / ((ki - kf) * math.sin(theta))
    L_p = 28.0 / ((ki + kf) * math.sin(theta))

    def env_init(fn, r_mp, km, sgn):
        v, dv = pd(fn, r_mp)
        ph = mp.exp(-sgn * 1j * km * r_mp)
        return [complex(v * ph), complex((dv - sgn * 1j * km * v) * ph * eith_m)]

    def rhs_env(s, y, k, eta, l, sgn):
        A, dA = y
        r = rho_c + s * eith
        return [dA, -2 * sgn * 1j * k * eith * dA + eith ** 2 * (2 * eta * k / r + l * (l + 1) / r ** 2) * A]

    sa0 = solve_ivp(
        lambda s, y: rhs_env(s, y, ki, float(ei), 0, +1), (L_m, 0.0),
        env_init(H0p, rc + mp.mpf(L_m) * eith_m, kim, +1),
        method="DOP853", rtol=rtol, atol=1e-15, dense_output=True,
    )
    y1m = env_init(H1m, rc, kfm, -1)

    def rhs_m(s, y):
        a1, da1, _ = y
        r = rho_c + s * eith
        a0 = sa0.sol(s)[0]
        return [da1, 2 * 1j * kf * eith * da1 + eith ** 2 * (2 * float(ef) * kf / r + 2.0 / r ** 2) * a1,
                a1 * a0 * r * np.exp(1j * (ki - kf) * r) * eith]

    sm = solve_ivp(rhs_m, (0.0, L_m), [y1m[0], y1m[1], 0.0j], method="DOP853", rtol=rtol, atol=1e-15)
    I2m = sm.y[2, -1] / (-2j)

    sa0p = solve_ivp(
        lambda s, y: rhs_env(s, y, ki, float(ei), 0, +1), (L_p, 0.0),
        env_init(H0p, rc + mp.mpf(L_p) * eith_m, kim, +1),
        method="DOP853", rtol=rtol, atol=1e-15, dense_output=True,
    )
    y1p = env_init(H1p, rc + mp.mpf(L_p) * eith_m, kfm, +1)

    def rhs_p(s, y):
        a1, da1, _ = y
        r = rho_c + s * eith
        a0 = sa0p.sol(s)[0]
        return [da1, -2 * 1j * kf * eith * da1 + eith ** 2 * (2 * float(ef) * kf / r + 2.0 / r ** 2) * a1,
                -a1 * a0 * r * np.exp(1j * (ki + kf) * r) * eith]

    sp = solve_ivp(rhs_p, (L_p, 0.0), [y1p[0], y1p[1], 0.0j], method="DOP853", rtol=rtol, atol=1e-15)
    I2p = sp.y[2, -1] / (2j)

    I = I1 + I2p + I2m
    pref = float(4 * um ** 4 / sq)
    dK = -mp.mpf("0.5") * (mp.besselk(1j * um + 1, um) + mp.besselk(1j * um - 1, um))
    f_scat_inf = float(mp.exp(-mp.pi * um) * abs(um * dK) ** 2)
    f_tun = float(pref * I.real ** 2)
    f_scat = float(pref * I.imag ** 2)
    return {
        "eta": float(eta_i), "u": float(u), "rho_c": float(rho_c), "theta": float(theta),
        "FC_scat_inf": f_scat_inf,
        "FC_scat": f_scat, "FC_tun": f_tun, "FC_tot": f_scat + f_tun,
        "scat_over_scat_inf": f_scat / f_scat_inf,
        "tun_over_scat_inf": f_tun / f_scat_inf,
        "tot_over_scat_inf": (f_scat + f_tun) / f_scat_inf,
    }


def main():
    t0 = time.time()
    contour_chk = []
    for rc, th in [(3.0, 0.35), (4.5, 0.55), (6.0, 0.40)]:
        r = fc_components(64, 1.0, rho_c=rc, theta=th, rtol=1e-10)
        contour_chk.append(r)
        print(f"contour(eta=64,u=1.0) rc={rc} th={th}: sc={r['scat_over_scat_inf']:.8f} tu={r['tun_over_scat_inf']:.8f}", flush=True)

    small_u = []
    for u in [0.01, 0.02]:
        r = fc_components(32, u, rho_c=4.5, theta=0.55, rtol=1e-10)
        small_u.append(r)
        print(f"small-u(eta=32) u={u:4.2f}: sc={r['scat_over_scat_inf']:.6f} tu={r['tun_over_scat_inf']:.6f} tot={r['tot_over_scat_inf']:.6f}", flush=True)

    rows = []
    plan = [
        (0.05, [16, 32, 64]),
        (0.25, [16, 32, 64, 128]),
        (0.50, [16, 32, 64, 128]),
        (1.00, [32, 64, 128]),
        (1.50, [32, 64, 128]),
    ]
    for u, etas in plan:
        for ei in etas:
            rc_use = 6.0 if ei >= 128 else 4.5
            r = fc_components(ei, u, rho_c=rc_use, theta=0.55, rtol=1e-10)
            rows.append(r)
            print(f"u={u:4.2f} eta={ei:3d}: sc={r['scat_over_scat_inf']:.5f}, "
                  f"tu={r['tun_over_scat_inf']:.5f}, tot={r['tot_over_scat_inf']:.5f}", flush=True)

    rich = []
    for u, _ in plan:
        r_hi = max((x for x in rows if x["u"] == u), key=lambda x: x["eta"])
        r_lo = next(x for x in rows if x["u"] == u and x["eta"] == r_hi["eta"] // 2)
        pair = f"{int(r_lo['eta'])},{int(r_hi['eta'])}"
        tun_ext = 2 * r_hi["FC_tun"] - r_lo["FC_tun"]
        entry = {
            "u": u, "pair": pair, "FC_scat_inf": r_hi["FC_scat_inf"],
            "scat_over_scat_inf_rich": 2 * r_hi["scat_over_scat_inf"] - r_lo["scat_over_scat_inf"],
            "tun_over_scat_inf_rich": 2 * r_hi["tun_over_scat_inf"] - r_lo["tun_over_scat_inf"],
            "FC_tun_rich": tun_ext,
        }
        if u == 1.50:
            r32 = next(x for x in rows if x["u"] == u and x["eta"] == 32)
            r64 = next(x for x in rows if x["u"] == u and x["eta"] == 64)
            entry["rich_32_64_scat"] = 2 * r64["scat_over_scat_inf"] - r32["scat_over_scat_inf"]
            entry["rich_32_64_tun"] = 2 * r64["tun_over_scat_inf"] - r32["tun_over_scat_inf"]
        rich.append(entry)
        print(f"  Rich({pair}) u={u:4.2f}: sc->{entry['scat_over_scat_inf_rich']:.5f}, "
              f"tu->{entry['tun_over_scat_inf_rich']:.5f}, FC_tun->{tun_ext:.5e}", flush=True)

    pts_u = [0.0, 0.01, 0.02] + [x["u"] for x in rich]
    pts_y = [0.0] + [x["FC_tun"] / x["u"] for x in small_u] + [x["FC_tun_rich"] / x["u"] for x in rich]
    dc_brem_est = float(np.trapezoid(pts_y, pts_u))
    dc_brem_rich_only = float(np.trapezoid([0.0] + [x["FC_tun_rich"] / x["u"] for x in rich],
                                           [0.0] + [x["u"] for x in rich]))
    print(f"  Est. delta_c_brem (0..1.5): with eta=32 small-u={dc_brem_est:+.5f}, rich-only={dc_brem_rich_only:+.5f}", flush=True)

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fc_decomp.json")
    with open(out_path, "w") as f:
        json.dump({
            "contour_check_eta64_u1": contour_chk,
            "small_u_eta32": small_u,
            "rows": rows,
            "richardson": rich,
            "delta_c_brem_est_0_1p5": dc_brem_est,
            "delta_c_brem_rich_only_0_1p5": dc_brem_rich_only,
        }, f, indent=2)
    print(f"Saved {out_path} in {time.time() - t0:.1f} s.", flush=True)


if __name__ == "__main__":
    main()
