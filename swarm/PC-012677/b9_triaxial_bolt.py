#!/usr/bin/env python3
"""
Smooth triaxial Taub-Bolt-dS (CP^2 \\ B^4) instantons in Bianchi IX minisuperspace.

Metric (proper Euclidean time s):
  ds_E^2 = ds^2 + (1/4) [ L1^2 sigma_1^2 + L2^2 sigma_2^2 + r^2 sigma_3^2 ],
  L1 = L(s) * exp(+sqrt(3) * bm(s) / 2),  L2 = L(s) * exp(-sqrt(3) * bm(s) / 2),
  volume = L^2 * r,  a = (L^2 * r)^{1/3},  bp = (1/3) * ln(L^2 / r^2).

Exact 3-curvature potential:
  -L^2 r R^{(3)} / 2 = 4 (L^2 / r) sinh^2(sqrt(3) bm) - 4 r cosh(sqrt(3) bm) + r^3 / L^2.

Linearized bm EOM near the bolt s = 0 (r = s + O(s^3), L = L0 + O(s^2)):
  s^2 bm'' + s bm' - 16 bm = O(s^2 bm),  indicial roots k = +-4.
Smooth solution (L1(0) = L2(0) = L0, C^inf in bolt polar coord z = s e^{i psi/2}):
  bm(s) = C s^4 + b6 s^6 + b8 s^8 + O(s^{10}),
  L(s)  = L0 + L2 s^2 + L4 s^4 + O(s^6),
  r(s)  = s + r3 s^3 + r5 s^5 + O(s^7),
  phi(s)= phi_sp + phi2 s^2 + phi4 s^4 + O(s^6),
with exact coefficients verified symbolically in derive_tri_bolt.py:
  L2 = (4 - L0^2 V0) / (4 L0),  r3 = -2 / (3 L0^2),  phi2 = Vp0 / 4,
  b6 = C (3 L0^2 V0 + 2) / (15 L0^2),
  L4 = -(3 L0^4 Vp0^2 - 16 L0^2 V0 + 88) / (192 L0^3),
  phi4 = Vp0 (6 L0^2 V0 + 3 L0^2 Vp0 c - 16) / (192 L0^2),
  r5 = (6 L0^4 V0^2 - 3 L0^4 Vp0^2 - 96 L0^2 V0 + 424) / (480 L0^4),
  b8 = C (2 L0^4 V0^2 + L0^4 Vp0^2 - 6 L0^2 V0 + 36) / (60 L0^4).

Exact on-shell action:
  I_E_tot / (4 pi^2) = int_0^{s_f} [ L^2 r V - 4 r cosh(s3 bm) + 4 (L^2/r) sinh^2(s3 bm) + r^3/L^2 ] ds - L0^2 / 2,
  W_Bolt = -2 * Re(I_E_tot / (4 pi^2)) = -2 * Re(I_E_bulk) + Re(L0^2).
"""
import json
import time
import numpy as np
from scipy.integrate import solve_ivp

S3 = np.sqrt(3.0)


def bolt_series_state(s, p0, phi_sp, C, c_val):
    L0 = np.sqrt(complex(p0))
    V0 = np.exp(c_val * phi_sp)
    Vp0 = c_val * V0
    L2 = (4.0 - L0**2 * V0) / (4.0 * L0)
    r3 = -2.0 / (3.0 * L0**2)
    phi2 = Vp0 / 4.0
    L4 = -(3.0 * L0**4 * Vp0**2 - 16.0 * L0**2 * V0 + 88.0) / (192.0 * L0**3)
    phi4 = Vp0 * (6.0 * L0**2 * V0 + 3.0 * L0**2 * Vp0 * c_val - 16.0) / (192.0 * L0**2)
    r5 = (6.0 * L0**4 * V0**2 - 3.0 * L0**4 * Vp0**2 - 96.0 * L0**2 * V0 + 424.0) / (480.0 * L0**4)
    b6 = C * (3.0 * L0**2 * V0 + 2.0) / (15.0 * L0**2)
    b8 = C * (2.0 * L0**4 * V0**2 + L0**4 * Vp0**2 - 6.0 * L0**2 * V0 + 36.0) / (60.0 * L0**4)

    s2 = s * s
    s4 = s2 * s2
    ll = L0 + L2 * s2 + L4 * s4
    lp = 2.0 * L2 * s + 4.0 * L4 * s * s2
    rr = s + r3 * s * s2 + r5 * s * s4
    rp = 1.0 + 3.0 * r3 * s2 + 5.0 * r5 * s4
    ph = phi_sp + phi2 * s2 + phi4 * s4
    php = 2.0 * phi2 * s + 4.0 * phi4 * s * s2
    bm = C * s4 + b6 * s4 * s2 + b8 * s4 * s4
    bmp = 4.0 * C * s * s2 + 6.0 * b6 * s * s4 + 8.0 * b8 * s * s4 * s2
    Ie = (L0**2 * V0 - 4.0) * 0.5 * s2
    return np.array([ll, lp, rr, rp, ph, php, bm, bmp, Ie], dtype=np.complex128), L0


def integrate_tri_bolt(p0, phi_sp, C, sf, c_val, mode="E_L", s0=1e-3, rtol=1e-12, atol=1e-14):
    if mode == "E_L":
        path = [0.0, complex(sf.real, 0.0), sf]
    elif mode == "E_L_bend":
        mid = complex(sf.real * 0.6, sf.imag * 0.25)
        path = [0.0, mid, complex(sf.real, sf.imag * 0.5), sf]
    elif mode == "direct":
        path = [0.0, sf]
    else:
        raise ValueError(f"Unknown mode {mode}")

    s_init = s0 * (path[1] / abs(path[1]))
    y, L0 = bolt_series_state(s_init, p0, phi_sp, C, c_val)
    segs = [(s_init, path[1])] + [(path[i], path[i + 1]) for i in range(1, len(path) - 1)]
    for za, zb in segs:
        dz = zb - za
        if abs(dz) == 0.0:
            continue

        def rhs(_, st):
            ll, lp, rr, rp, ph, php, bm, bmp, _ = st
            if abs(bm.real) > 12.0 or abs(ll) < 1e-8 or abs(rr) < 1e-8 or abs((c_val * ph).real) > 30.0:
                return np.full(9, np.nan, dtype=np.complex128)
            Va = np.exp(c_val * ph)
            sh1 = np.sinh(S3 * bm)
            ch1 = np.cosh(S3 * bm)
            sh2 = np.sinh(2.0 * S3 * bm)
            # U_bolt = 4 (L^2/r) sinh^2(s3 bm) - 4 r cosh(s3 bm) + r^3/L^2
            U_L = 8.0 * (ll / rr) * sh1 * sh1 - 2.0 * rr**3 / ll**3
            U_r = -4.0 * (ll**2 / rr**2) * sh1 * sh1 - 4.0 * ch1 + 3.0 * rr**2 / ll**2
            U_bm = 4.0 * S3 * (ll**2 / rr) * sh2 - 4.0 * S3 * rr * sh1
            # Exact Euler-Lagrange:
            # -2 r L'' - 2 L r'' = L r (phi'^2 + (3/2) bm'^2 + 2 V) + U_L
            # -2 L L'' = L^2 (0.5 phi'^2 + 0.75 bm'^2 + V) + lp^2 + U_r
            kin = 0.5 * php**2 + 0.75 * bmp**2
            lpp = -(lp**2 + ll**2 * (kin + Va) + U_r) / (2.0 * ll)
            rpp = -(2.0 * lp * rp + 2.0 * rr * lpp + ll * rr * (2.0 * kin + 2.0 * Va) + U_L) / (2.0 * ll)
            phpp = -(2.0 * lp / ll + rp / rr) * php + c_val * Va
            bmpp = -(2.0 * lp / ll + rp / rr) * bmp + (2.0 / (3.0 * ll**2 * rr)) * U_bm
            dIe = ll**2 * rr * Va + 4.0 * (ll**2 / rr) * sh1 * sh1 - 4.0 * rr * ch1 + rr**3 / ll**2
            return dz * np.array([lp, lpp, rp, rpp, php, phpp, bmp, bmpp, dIe], dtype=np.complex128)

        sol = solve_ivp(rhs, (0.0, 1.0), y, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success or not np.all(np.isfinite(sol.y[:, -1])):
            return None
        y = sol.y[:, -1]
    return y, p0, L0


def constraint_err(y, c_val):
    ll, lp, rr, rp, ph, php, bm, bmp, _ = y
    sh1 = np.sinh(S3 * bm)
    ch1 = np.cosh(S3 * bm)
    U_b = 4.0 * (ll**2 / rr) * sh1 * sh1 - 4.0 * rr * ch1 + rr**3 / ll**2
    lhs = -rr * lp**2 - 2.0 * ll * lp * rp + ll**2 * rr * (0.5 * php**2 + 0.75 * bmp**2)
    rhs = ll**2 * rr * np.exp(c_val * ph) + U_b
    return float(abs(lhs - rhs) / max(1.0, abs(lhs), abs(rhs)))


def shoot_tri_bolt(b_t, chi_t, bp_t, bm_t, c_val, guess, mode="E_L", s0=1e-3, rtol=1e-12, atol=1e-14):
    """Solve for smooth triaxial Taub-Bolt-dS.
    If c_val != 0: 4 unknowns (p0, phi_sp, C, sf) matching (a=b_t, phi=chi_t, bp=bp_t, bm=bm_t).
    If c_val == 0: 3 unknowns (p0, C, sf) with phi_sp fixed to 0, matching (a=b_t, bp=bp_t, bm=bm_t).
    """
    pure_lam = (c_val == 0.0)
    z = np.array([complex(guess[0]), complex(guess[2]), complex(guess[3])], dtype=np.complex128) if pure_lam else np.array([complex(g) for g in guess], dtype=np.complex128)

    def unpack(zv):
        if pure_lam:
            return zv[0], 0.0j, zv[1], zv[2]
        return zv[0], zv[1], zv[2], zv[3]

    def res(zv):
        p0, phi_sp, C, sf = unpack(zv)
        if p0.real <= 0.05 or sf.real <= 0.05 or sf.imag <= 0.05:
            return None, None
        out = integrate_tri_bolt(p0, phi_sp, C, sf, c_val, mode=mode, s0=s0, rtol=rtol, atol=atol)
        if out is None:
            return None, None
        y, p0_v, _ = out
        ll, _, rr, _, ph, _, bm, _, _ = y
        p_f = ll**2
        q_f = rr**2
        a_f = (p_f**2 * q_f) ** (1.0 / 6.0)
        bp_f = np.log(p_f / q_f) / 3.0
        if pure_lam:
            rv = np.array([(a_f - b_t) / b_t, bp_f - bp_t, bm - bm_t], dtype=np.complex128)
        else:
            rv = np.array([(a_f - b_t) / b_t, ph - chi_t, bp_f - bp_t, bm - bm_t], dtype=np.complex128)
        return rv, (y, p0_v)

    r, payload = res(z)
    n = len(z)
    for _ in range(35):
        if r is None:
            return None
        nrm = float(np.linalg.norm(r))
        if nrm < 1e-12:
            break
        J = np.zeros((n, n), dtype=np.complex128)
        ok = True
        for k in range(n):
            h = 1e-7 * max(1.0, abs(z[k]))
            zp = z.copy()
            zp[k] += h
            rp, _ = res(zp)
            if rp is None:
                ok = False
                break
            J[:, k] = (rp - r) / h
        if not ok:
            break
        try:
            dz = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError:
            break
        lam = 1.0
        acc = False
        while lam >= 1e-3:
            zn = z + lam * dz
            rn, pn = res(zn)
            if rn is not None and np.linalg.norm(rn) < nrm:
                z, r, payload = zn, rn, pn
                acc = True
                break
            lam *= 0.5
        if not acc:
            break
    if r is None or float(np.linalg.norm(r)) > 1e-8:
        return None
    y, p0 = payload
    p0_u, phi_u, C_u, sf_u = unpack(z)
    Ie = y[-1]
    W = float(-2.0 * Ie.real + p0.real)
    cerr = constraint_err(y, c_val)
    return {
        "c": float(c_val), "b": float(b_t), "chi": float(chi_t),
        "bp": float(bp_t), "bm": float(bm_t),
        "W_Bolt": W, "ImS": float(4.0 * np.pi**2 * Ie.real - 2.0 * np.pi**2 * p0.real),
        "p0": [float(p0_u.real), float(p0_u.imag)],
        "phi_sp": [float(phi_u.real), float(phi_u.imag)],
        "C": [float(C_u.real), float(C_u.imag)],
        "sf": [float(sf_u.real), float(sf_u.imag)],
        "res": float(np.linalg.norm(r)),
        "cerr": cerr,
        "s0": float(s0), "mode": mode,
    }


def main():
    t0 = time.time()
    out = {}

    # Seed from exact pure-Lambda biaxial Bolt at b=100, bp=0:
    # W_Bolt(0) = 34/9 = 3.777778, L0^2 = p0 ~ 3.333 + 0.943j (actually solve from guess)
    print("=== 1. Pure-Lambda (c=0, V=1) Triaxial Bolt, b=100, bp=0 (W_NUT_iso = 6.0000) ===")
    g_pl = [complex(3.3333, 0.9428), 0j, 0j, complex(2.6, 8.5)]
    pl_seed0 = shoot_tri_bolt(100.0, 0.0, 0.0, 0.0, 0.0, g_pl)
    if pl_seed0 is None:
        # Try exact biaxial Bolt p0 from actionBolt root: at q=100, p=100, p0 = 10/3 + i*(2*sqrt(2)/3)
        g_pl = [complex(10.0 / 3.0, 2.0 * np.sqrt(2.0) / 3.0), 0j, 0j, complex(3.1, 4.6)]
        pl_seed0 = shoot_tri_bolt(100.0, 0.0, 0.0, 0.0, 0.0, g_pl)
    if pl_seed0 is None:
        # Pull seed from existing precision_and_bolt_results.json if present
        import os
        if os.path.exists("precision_and_bolt_results.json"):
            d = json.load(open("precision_and_bolt_results.json"))
            for row in d.get("biaxial_bolt_sr", {}).get("c_0.3333", []):
                if abs(row["bp"]) < 1e-12:
                    g_pl = [complex(*row["p0"]), 0j, 0j, complex(*row["sf"])]
                    pl_seed0 = shoot_tri_bolt(100.0, 0.0, 0.0, 0.0, 0.0, g_pl)
                    break
    assert pl_seed0 is not None, "Could not seed pure-Lambda Bolt"

    pl_rows = []
    g = [complex(*pl_seed0["p0"]), 0j, 0j, complex(*pl_seed0["sf"])]
    for bm in [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]:
        r = shoot_tri_bolt(100.0, 0.0, 0.0, bm, 0.0, g)
        if r is None:
            r = shoot_tri_bolt(100.0, 0.0, 0.0, bm, 0.0, g, mode="E_L_bend")
        if r is None:
            print(f"  bm={bm:.2f}: FAILED")
            break
        g = [complex(*r["p0"]), 0j, complex(*r["C"]), complex(*r["sf"])]
        pl_rows.append(r)
        print(f"  bm={bm:.2f}: W_Bolt={r['W_Bolt']:+.8f}, C={r['C'][0]:+.6f}{r['C'][1]:+.6f}j, p0={r['p0'][0]:.4f}{r['p0'][1]:+.4f}j, res={r['res']:.1e}, cerr={r['cerr']:.1e}")
    out["pure_lambda_bp0"] = pl_rows

    print("\n=== 2. Slow-roll c=1/3 Triaxial Bolt, b=100, chi=-0.5, bp=0 (W_NUT_iso = 4.0412) ===")
    g_sr = [complex(2.3480, 1.0189), complex(0.826, -0.554), 0j, complex(3.1, 4.6)]
    sr_seed = shoot_tri_bolt(100.0, -0.5, 0.0, 0.0, 1.0 / 3.0, g_sr)
    if sr_seed is None:
        g_sr = [complex(*pl_seed0["p0"]), complex(0.826, -0.554), 0j, complex(*pl_seed0["sf"])]
        sr_seed = shoot_tri_bolt(100.0, -0.5, 0.0, 0.0, 1.0 / 3.0, g_sr)
    assert sr_seed is not None, "Could not seed c=1/3 Bolt"

    sr_rows = []
    g = [complex(*sr_seed["p0"]), complex(*sr_seed["phi_sp"]), 0j, complex(*sr_seed["sf"])]
    for bm in [0.0, 0.05, 0.10, 0.15, 0.18, 0.20, 0.22, 0.25, 0.30, 0.40, 0.50, 0.60]:
        r = shoot_tri_bolt(100.0, -0.5, 0.0, bm, 1.0 / 3.0, g)
        if r is None:
            r = shoot_tri_bolt(100.0, -0.5, 0.0, bm, 1.0 / 3.0, g, mode="E_L_bend")
        if r is None:
            print(f"  bm={bm:.2f}: FAILED")
            break
        g = [complex(*r["p0"]), complex(*r["phi_sp"]), complex(*r["C"]), complex(*r["sf"])]
        sr_rows.append(r)
        print(f"  bm={bm:.2f}: W_Bolt={r['W_Bolt']:+.8f}, C={r['C'][0]:+.6f}{r['C'][1]:+.6f}j, p0={r['p0'][0]:.4f}{r['p0'][1]:+.4f}j, res={r['res']:.1e}, cerr={r['cerr']:.1e}")
    out["c13_bp0"] = sr_rows

    print("\n=== 3. Convergence & Contour Invariance Check at c=1/3, bp=0, bm=0.20 ===")
    row_020 = [x for x in sr_rows if abs(x["bm"] - 0.20) < 1e-12][0]
    g020 = [complex(*row_020["p0"]), complex(*row_020["phi_sp"]), complex(*row_020["C"]), complex(*row_020["sf"])]
    conv = []
    for s0 in [1e-2, 1e-3, 1e-4]:
        rc = shoot_tri_bolt(100.0, -0.5, 0.0, 0.20, 1.0 / 3.0, g020, s0=s0, rtol=1e-13, atol=1e-15)
        conv.append(rc)
        print(f"  s0={s0:.0e} (E_L):      W_Bolt={rc['W_Bolt']:+.10f}, res={rc['res']:.1e}, cerr={rc['cerr']:.1e}")
    rb = shoot_tri_bolt(100.0, -0.5, 0.0, 0.20, 1.0 / 3.0, g020, mode="E_L_bend", s0=1e-3, rtol=1e-13, atol=1e-15)
    print(f"  s0=1e-3 (E_L_bend): W_Bolt={rb['W_Bolt']:+.10f}, res={rb['res']:.1e}, cerr={rb['cerr']:.1e}, dW={abs(rb['W_Bolt']-conv[1]['W_Bolt']):.2e}")
    out["conv_bm020"] = {"s0_scan": conv, "contour_bend": rb}

    print("\n=== 4. Additional bp Slices (c=1/3, bp = +0.20, +0.50, -0.10) ===")
    slices = {}
    for bp_t in [0.20, 0.50, -0.10]:
        gb = [complex(*sr_seed["p0"]), complex(*sr_seed["phi_sp"]), 0j, complex(*sr_seed["sf"])]
        # step smoothly from bp=0 to bp_t
        steps = np.linspace(0.0, bp_t, max(3, int(abs(bp_t) / 0.05) + 1))[1:]
        ok_bp = True
        for bstep in steps:
            rs = shoot_tri_bolt(100.0, -0.5, float(bstep), 0.0, 1.0 / 3.0, gb)
            if rs is None:
                ok_bp = False
                break
            gb = [complex(*rs["p0"]), complex(*rs["phi_sp"]), 0j, complex(*rs["sf"])]
        if not ok_bp:
            print(f"  bp={bp_t:+.2f}: failed seeding bm=0")
            continue
        brows = []
        for bm in [0.0, 0.10, 0.20, 0.30, 0.40]:
            r = shoot_tri_bolt(100.0, -0.5, bp_t, bm, 1.0 / 3.0, gb)
            if r is None:
                r = shoot_tri_bolt(100.0, -0.5, bp_t, bm, 1.0 / 3.0, gb, mode="E_L_bend")
            if r is None:
                print(f"  bp={bp_t:+.2f}, bm={bm:.2f}: FAILED")
                break
            gb = [complex(*r["p0"]), complex(*r["phi_sp"]), complex(*r["C"]), complex(*r["sf"])]
            brows.append(r)
            print(f"  bp={bp_t:+.2f}, bm={bm:.2f}: W_Bolt={r['W_Bolt']:+.8f}, C={r['C'][0]:+.5f}{r['C'][1]:+.5f}j, cerr={r['cerr']:.1e}")
        slices[f"bp_{bp_t:+.2f}"] = brows
    out["c13_bp_slices"] = slices

    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open("triaxial_bolt_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved triaxial_bolt_results.json in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
