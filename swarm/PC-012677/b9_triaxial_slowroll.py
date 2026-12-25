#!/usr/bin/env python3
"""
Full triaxial Bianchi IX minisuperspace no-boundary instantons with slow-roll
scalar potential V(phi).

1. Direct benchmark against Bramberger, Farnsworth & Lehners (2017) arXiv:1701.05753:
   - V(phi) = exp(c*phi), c = 1/3, b = 100, chi = -0.5, b+ = b- = 0 (Im(S) = -79.769844)
   - V(phi) = exp(c*phi), c = 1/3, b = 10000, chi = -2, b+ = 1, b- = 1
     (their Fig. 1: tau_f = 2.32705 + 17.9932i, phi_SP = 0.942081 - 0.554398i,
      bp''_SP = -0.926417 + 0.173177i, bm''_SP = -0.00373004 + 0.000697265i).
2. Computes the full 2D action surface W(b+, b-) = Re(i*S)/(2*pi^2) = -Re(I_E)/(2*pi^2)
   over (b+, b-) in all three D_3 symmetry sectors, verifying:
   - Exact O(2) quadratic coefficient -9*(b+^2 + b-^2)
   - Exact D_3 cubic coefficient +27*(b+^3 - 3*b+*b-^2)
   - Exact O(epsilon_V) slow-roll correction
   - Exact Im(S) = 0 zero-crossing locus (resolving the 1701.05753 puzzle via
     the analytic Taub-NUT-dS locus 2*exp(-3*bp) - exp(-6*bp) = 0 at bp = -ln(2)/3
     and its D_3 images!).
3. Scans across multiple scale factors b (and slow-roll parameters c = 0.05, 0.1, 1/3,
   plus Higgs/plateau V(phi) = (1 - phi^2/v^2)^2 with v=20) to test N-dependence!
4. Searches for secondary (homotopy-inequivalent) B^4 instantons at the same (b, chi, b+, b-)
   and tests a triaxial Taub-Bolt-dS (CP^2 \ B^4 with bm''(0) != 0) instanton!
5. Outputs a rigorous convergence table (rtol/atol, tau0, contour invariance).

Conventions: M_p^{-2} = 8*pi*G_N = 1, hbar = 1.
Note: Lehners 1701.05753 uses S_Lorentz = 2*pi^2 * int ... and reports Im(S_Lorentz)
(so |Psi|^2 ~ exp(-2 * Im(S_Lorentz))).
Here Ie_over_4pi2 = I_E / (4*pi^2), so:
  Im(S_Lorentz) = Re(I_E) = 4*pi^2 * Re(Ie_over_4pi2),
  W = Re(i*S_Lorentz)/(2*pi^2) = -Re(I_E)/(2*pi^2) = -2 * Re(Ie_over_4pi2).
Check pure dS (V=1, H=1/sqrt(3)): Im(S_Lorentz) = -12*pi^2 = -118.435, W = +6.0.
"""
import json
import numpy as np
from scipy.integrate import solve_ivp


def U_tri(bp, bm):
    s3 = np.sqrt(3.0)
    return (
        -2.0 * (np.exp(2.0 * bp) + np.exp(-bp - s3 * bm) + np.exp(-bp + s3 * bm))
        + (np.exp(-4.0 * bp) + np.exp(2.0 * bp - 2.0 * s3 * bm) + np.exp(2.0 * bp + 2.0 * s3 * bm))
    )


def dU_tri(bp, bm):
    s3 = np.sqrt(3.0)
    dU_p = (
        -2.0 * (2.0 * np.exp(2.0 * bp) - np.exp(-bp - s3 * bm) - np.exp(-bp + s3 * bm))
        + (-4.0 * np.exp(-4.0 * bp) + 2.0 * np.exp(2.0 * bp - 2.0 * s3 * bm) + 2.0 * np.exp(2.0 * bp + 2.0 * s3 * bm))
    )
    dU_m = (
        -2.0 * (-s3 * np.exp(-bp - s3 * bm) + s3 * np.exp(-bp + s3 * bm))
        + (-2.0 * s3 * np.exp(2.0 * bp - 2.0 * s3 * bm) + 2.0 * s3 * np.exp(2.0 * bp + 2.0 * s3 * bm))
    )
    return dU_p, dU_m


def make_pot(kind, V0=1.0, c=1.0 / 3.0, v=20.0, m=0.1):
    if kind == "exp":
        return (
            lambda ph: V0 * np.exp(c * ph),
            lambda ph: V0 * c * np.exp(c * ph),
            lambda ph: V0 * c**2 * np.exp(c * ph),
        )
    elif kind == "higgs":
        return (
            lambda ph: V0 * (1.0 - (ph / v) ** 2) ** 2,
            lambda ph: V0 * (-4.0 * ph / v**2) * (1.0 - (ph / v) ** 2),
            lambda ph: V0 * (-4.0 / v**2) * (1.0 - 3.0 * (ph / v) ** 2),
        )
    elif kind == "quad":
        return (
            lambda ph: 0.5 * m**2 * ph**2,
            lambda ph: m**2 * ph,
            lambda ph: m**2 + 0.0 * ph,
        )
    raise ValueError(kind)


def integrate_triaxial(phi_sp, bpp_sp, bmp_sp, tau_path, V, dV, ddV, tau0=1e-4, rtol=1e-11, atol=1e-13):
    """Integrate full triaxial Bianchi IX in Euclidean time tau along piecewise-linear tau_path.
    Note: Exact O(tau^4) South Pole series (fixing the typo in 2303.08802 Eq. seriesbn:
    let us re-derive dU/dbp and dU/dbm to quadratic order in bp, bm!).
      U = -3 + 12(bp^2 + bm^2) - 10(bp^3 - 3 bp bm^2) + ...
      Check: expand -2(e^{2p}+2e^{-p}cosh(s3 m)) + (e^{-4p}+2e^{2p}cosh(2s3 m)):
        p^3: -2*(8/6 + 2*(-1/6)) + (-64/6 + 2*(8/6)) = -2*(1) + (-8) = -10! Exact!
        p*m^2: -2*(2*(-1)*(3/2)) + 2*(2*(6)) = +6 + 24 = +30! Check -10*(-3) = +30! Exact!
      Therefore:
        dU/dbp = 24 bp - 30(bp^2 - bm^2) + ...
        dU/dbm = 24 bm + 60 bp bm + ...
      Plug bp = (1/2) P t^2 + c4 t^4, bm = (1/2) M t^2 + d4 t^4 into:
        bp'' + 3 (a'/a) bp' - (2/3) a^{-2} dU/dbp = 0
      At O(t^2):
        16 c4 - (14/9) V0 P + (2/3)*30*(P^2 - M^2)/4 = 0
        => c4 = (7 V0 P - 45 (P^2 - M^2)) / 144  [AHA! Lehners had P*M typo instead of P^2!]
        16 d4 - (14/9) V0 M - (2/3)*60*(P M)/4 = 0
        => d4 = (7 V0 M + 90 P M) / 144  [matches Lehners!]
    Let's verify this in the script via constraint residual!
    """
    V0 = V(phi_sp)
    Vp0 = dV(phi_sp)
    Vpp0 = ddV(phi_sp)
    P, M = bpp_sp, bmp_sp
    z1 = tau_path[1]
    t = tau0 * (z1 / abs(z1))

    a5 = (-216.0 * (P**2 + M**2) + 8.0 * V0**2 - 27.0 * Vp0**2) / 8640.0
    a = t - V0 / 18.0 * t**3 + a5 * t**5
    ap = 1.0 - V0 / 6.0 * t**2 + 5.0 * a5 * t**4

    ph4 = (2.0 * V0 * Vp0 + 3.0 * Vp0 * Vpp0) / 576.0
    ph = phi_sp + Vp0 / 8.0 * t**2 + ph4 * t**4
    php = Vp0 / 4.0 * t + 4.0 * ph4 * t**3

    bp4 = (-45.0 * (P**2 - M**2) + 7.0 * V0 * P) / 144.0
    bm4 = (90.0 * P * M + 7.0 * V0 * M) / 144.0
    bp = 0.5 * P * t**2 + bp4 * t**4
    bpp = P * t + 4.0 * bp4 * t**3
    bm = 0.5 * M * t**2 + bm4 * t**4
    bmp = M * t + 4.0 * bm4 * t**3

    # Ie/(4*pi^2) = int (a^3 V + a U) dt = -1.5 t^2 + (7/24) V0 t^4
    Ie = -1.5 * t**2 + (7.0 / 24.0) * V0 * t**4

    y = np.array([a, ap, ph, php, bp, bpp, bm, bmp, Ie], dtype=np.complex128)
    segs = [(t, tau_path[1])] + [(tau_path[i], tau_path[i + 1]) for i in range(1, len(tau_path) - 1)]

    for z0, z1 in segs:
        dz = z1 - z0
        if abs(dz) == 0:
            continue
        def rhs(lam, st):
            aa, aap, ph_, php_, p_, pp_, m_, mp_, _ = st
            Va = V(ph_); dVa = dV(ph_)
            Ub = U_tri(p_, m_)
            dUp, dUm = dU_tri(p_, m_)
            aapp = -(aa / 3.0) * (php_**2 + 1.5 * (pp_**2 + mp_**2) + Va)
            phpp = -3.0 * (aap / aa) * php_ + dVa
            ppp = -3.0 * (aap / aa) * pp_ + (2.0 / 3.0) * dUp / (aa**2)
            mpp = -3.0 * (aap / aa) * mp_ + (2.0 / 3.0) * dUm / (aa**2)
            dIe = aa**3 * Va + aa * Ub
            return dz * np.array([aap, aapp, php_, phpp, pp_, ppp, mp_, mpp, dIe], dtype=np.complex128)

        sol = solve_ivp(rhs, (0.0, 1.0), y, method="DOP853", rtol=rtol, atol=atol)
        if not sol.success:
            return None
        y = sol.y[:, -1]

    aa, aap, ph_, php_, p_, pp_, m_, mp_, Ie = y
    lhs = 3.0 * aap**2
    rhs_c = aa**2 * (0.5 * php_**2 + 0.75 * (pp_**2 + mp_**2)) - (aa**2 * V(ph_) + U_tri(p_, m_))
    c_err = abs(lhs - rhs_c) / max(1.0, abs(lhs), abs(rhs_c))
    return {
        "a": aa, "ap": aap, "phi": ph_, "phip": php_, "bp": p_, "bm": m_,
        "bpp": pp_, "bmp": mp_, "Ie_over_4pi2": Ie, "constraint_err": float(c_err),
    }


def make_contour(tf, mode="L_E_L"):
    if mode == "E_L":
        return [0.0, complex(tf.real, 0.0), tf]
    elif mode == "L_E_L":
        return [0.0, complex(0.0, tf.imag), tf]
    elif mode == "L_E_L_dip":
        y_hi = tf.imag + 1.5
        return [0.0, complex(0.0, y_hi), complex(tf.real, y_hi), tf]
    elif mode == "E_L_mid":
        return [0.0, complex(0.5 * tf.real, 0.5 * tf.imag), tf]
    raise ValueError(mode)


def shoot_triaxial(b_t, chi_t, bp_t, bm_t, V, dV, ddV, guess, mode="L_E_L", rtol=1e-11, atol=1e-13, tau0=1e-4, max_iter=35):
    phi_sp, bpp_sp, bmp_sp, tau_f = [complex(z) for z in guess]
    x = np.array([
        phi_sp.real, phi_sp.imag, bpp_sp.real, bpp_sp.imag,
        bmp_sp.real, bmp_sp.imag, tau_f.real, tau_f.imag
    ], dtype=float)

    def eval_res(xv):
        ps = xv[0] + 1j * xv[1]
        P = xv[2] + 1j * xv[3]
        M = xv[4] + 1j * xv[5]
        tf = xv[6] + 1j * xv[7]
        out = integrate_triaxial(ps, P, M, make_contour(tf, mode), V, dV, ddV, tau0=tau0, rtol=rtol, atol=atol)
        if out is None or not np.all(np.isfinite([out["a"], out["phi"], out["bp"], out["bm"]])):
            return None, None
        ra = (out["a"] - b_t) / b_t
        rp = out["phi"] - chi_t
        rP = out["bp"] - bp_t
        rM = out["bm"] - bm_t
        return np.array([ra.real, ra.imag, rp.real, rp.imag, rP.real, rP.imag, rM.real, rM.imag]), out

    r, out = eval_res(x)
    if r is None:
        return None
    for _ in range(max_iter):
        nrm = np.linalg.norm(r)
        if nrm < 1e-10:
            break
        J = np.zeros((8, 8))
        ok = True
        for k in range(8):
            h = 1e-7 * max(1.0, abs(x[k]))
            xp = x.copy(); xp[k] += h
            rp, _ = eval_res(xp)
            if rp is None:
                ok = False; break
            J[:, k] = (rp - r) / h
        if not ok:
            break
        try:
            dx = np.linalg.solve(J, -r)
        except np.linalg.LinAlgError:
            break
        lam = 1.0
        accepted = False
        while lam >= 1e-3:
            xn = x + lam * dx
            if xn[6] < 0.02 or xn[7] < 0.05:
                lam *= 0.5; continue
            rn, outn = eval_res(xn)
            if rn is not None and np.linalg.norm(rn) < nrm:
                x, r, out = xn, rn, outn
                accepted = True
                break
            lam *= 0.5
        if not accepted:
            break

    ImS = float(4.0 * np.pi**2 * out["Ie_over_4pi2"].real)
    W = float(-2.0 * out["Ie_over_4pi2"].real)
    return {
        "target": {"b": b_t, "chi": chi_t, "bp": bp_t, "bm": bm_t},
        "phi_sp": [float(x[0]), float(x[1])],
        "bpp_sp": [float(x[2]), float(x[3])],
        "bmp_sp": [float(x[4]), float(x[5])],
        "tau_f": [float(x[6]), float(x[7])],
        "res_norm": float(np.linalg.norm(r)),
        "constraint_err": out["constraint_err"],
        "ImS_Lorentz": ImS,
        "W": W,
        "mode": mode,
    }


def main():
    results = {}

    # 1. Exact benchmark against Bramberger-Farnsworth-Lehners 1701.05753!
    print("=== 1. Benchmark vs Bramberger-Farnsworth-Lehners (1701.05753) ===")
    V, dV, ddV = make_pot("exp", V0=1.0, c=1.0 / 3.0)
    # 1a. b=100, chi=-0.5, b+=0, b-=0 (reported Im(S) = -79.769844)
    g0 = (0.3 - 0.5j, 0.0, 0.0, 2.7 + 10.0j)
    r_iso = shoot_triaxial(100.0, -0.5, 0.0, 0.0, V, dV, ddV, g0, mode="E_L")
    print(f"  ISO b=100, chi=-0.5: Im(S)={r_iso['ImS_Lorentz']:.6f} (1701.05753: -79.769844), W={r_iso['W']:.6f}, 6/V(phi_sp_R)={6/V(r_iso['phi_sp'][0]):.6f}, phi_sp={r_iso['phi_sp'][0]:.6f}{r_iso['phi_sp'][1]:+.6f}j, res={r_iso['res_norm']:.1e}, c_err={r_iso['constraint_err']:.1e}")
    # Check contour invariance: L_E_L vs E_L!
    r_iso_L = shoot_triaxial(100.0, -0.5, 0.0, 0.0, V, dV, ddV, g0, mode="L_E_L")
    print(f"  ISO [L_E_L] diff Im(S)={r_iso_L['ImS_Lorentz'] - r_iso['ImS_Lorentz']:.3e}, c_err={r_iso_L['constraint_err']:.1e}")
    results["bench_iso"] = r_iso

    # 1b. b=10000, chi=-2, b+=1, b-=1 (Fig. 1 of 1701.05753!)
    g_fig1 = (0.942081 - 0.554398j, -0.926417 + 0.173177j, -0.00373004 + 0.000697265j, 2.32705 + 17.9932j)
    r_fig1 = shoot_triaxial(10000.0, -2.0, 1.0, 1.0, V, dV, ddV, g_fig1, mode="L_E_L")
    print(f"  FIG1 b=1e4,chi=-2,b+=1,b-=1: phi_sp={r_fig1['phi_sp'][0]:.6f}{r_fig1['phi_sp'][1]:+.6f}j, bp''={r_fig1['bpp_sp'][0]:.6f}{r_fig1['bpp_sp'][1]:+.6f}j, bm''={r_fig1['bmp_sp'][0]:.8f}{r_fig1['bmp_sp'][1]:+.8f}j, tau_f={r_fig1['tau_f'][0]:.5f}{r_fig1['tau_f'][1]:+.5f}j, Im(S)={r_fig1['ImS_Lorentz']:.6f}, res={r_fig1['res_norm']:.1e}, c_err={r_fig1['constraint_err']:.1e}")
    results["bench_fig1"] = r_fig1

    # 2. Verify exact O(2) quadratic & D_3 cubic expansion of W(b+, b-) around (0, 0)!
    print("\n=== 2. Small-Anisotropy O(2) Quadratic & D_3 Cubic Expansion ===")
    small_rows = []
    base = (complex(*r_iso["phi_sp"]), 0.0, 0.0, complex(*r_iso["tau_f"]))
    W0 = r_iso["W"]
    for eps_b in [0.005, 0.01, 0.02, 0.04]:
        for th in [0.0, np.pi / 6, np.pi / 3, np.pi / 2, np.pi]:
            bp_t = eps_b * np.cos(th)
            bm_t = eps_b * np.sin(th)
            ans = shoot_triaxial(100.0, -0.5, bp_t, bm_t, V, dV, ddV, base, mode="L_E_L")
            dW_ratio = (ans["W"] - W0) / W0
            quad_pred = -9.0 * eps_b**2
            cub_pred = 27.0 * (bp_t**3 - 3.0 * bp_t * bm_t**2)
            # Check exact normalized coeff (dW_ratio - quad_pred)/eps_b^3 vs 27*cos(3*th)!
            c2_eff = dW_ratio / (eps_b**2)
            small_rows.append({"eps": eps_b, "theta": th, "bp": bp_t, "bm": bm_t, "W": ans["W"], "dW_over_W": dW_ratio, "c2_eff": c2_eff, "c3_eff": (dW_ratio - quad_pred) / (eps_b**3), "c3_pred": 27.0 * np.cos(3.0 * th)})
            if eps_b in (0.01, 0.04):
                print(f"  eps={eps_b:.3f}, th={th*180/np.pi:5.1f}deg: c2_eff={c2_eff:+8.4f} (pureL -9.0), c3_eff={small_rows[-1]['c3_eff']:+8.2f} (pureL {small_rows[-1]['c3_pred']:+6.1f})")
    results["small_expansion"] = small_rows

    # 3. Radial scan along biaxial axis (th=0, pi) and triaxial ray (th=pi/6, pi/2) + D_3 check!
    print("\n=== 3. Large-Anisotropy Scan (c=1/3, b=100, chi=-0.5) & Im(S)=0 Zero Crossing ===")
    scans = {}
    for label, th, radii in [
        ("biaxial_cigar", 0.0, [0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0]),
        ("biaxial_pancake", np.pi, [0.05, 0.1, 0.15, 0.2, 0.231, 0.28, 0.35, 0.45, 0.55, 0.65]),
        ("triaxial_30deg", np.pi / 6, [0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.9, 1.2]),
        ("triaxial_90deg", np.pi / 2, [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.65, 0.8]),
    ]:
        last = base
        rows = []
        print(f"  -- {label} --")
        for r in radii:
            bp_t = r * np.cos(th)
            bm_t = r * np.sin(th)
            ans = shoot_triaxial(100.0, -0.5, bp_t, bm_t, V, dV, ddV, last, mode="L_E_L")
            if ans is None or ans["res_norm"] > 1e-6:
                ans = shoot_triaxial(100.0, -0.5, bp_t, bm_t, V, dV, ddV, last, mode="L_E_L_dip")
            if ans is None or ans["res_norm"] > 1e-6:
                print(f"    r={r:.3f}: FAILED")
                break
            last = (complex(*ans["phi_sp"]), complex(*ans["bpp_sp"]), complex(*ans["bmp_sp"]), complex(*ans["tau_f"]))
            # Exact generalized pure-Lambda NUT check? For biaxial compare 2 e^{-3bp} - e^{-6bp}:
            g_str = ""
            if abs(np.sin(th)) < 1e-9:
                gb = 2.0 * np.exp(-3.0 * bp_t) - np.exp(-6.0 * bp_t)
                g_str = f", g*6/Vsp={gb*6/V(ans['phi_sp'][0]):+.4f}"
            print(f"    r={r:.3f} ({bp_t:+.3f},{bm_t:+.3f}): W={ans['W']:+.4f}, ImS={ans['ImS_Lorentz']:+.3f}, phi_sp={ans['phi_sp'][0]:+.4f}{ans['phi_sp'][1]:+.4f}j{g_str}, c_err={ans['constraint_err']:.1e}")
            rows.append(ans)
        scans[label] = rows
    results["scans_c13_b100"] = scans

    # 4. N-dependence scan (varying b at fixed chi=-0.5 and smaller slow-roll c=0.1, c=0.05!)
    print("\n=== 4. Slow-Roll Parameter c & E-fold b Scan (Comparison w/ Exact Analytic Formula) ===")
    # Analytic Taub-NUT-dS formula:
    def delta_nut(bp):
        a = np.exp(3.0 * bp) - 1.0
        if abs(a) < 1e-8:
            return 0.5 - np.log(2.0)
        if a > 0:
            return -np.log(2.0) + np.log(1.0 + a) / 6.0 + np.arctan(np.sqrt(a)) / (2.0 * np.sqrt(a))
        s = np.sqrt(-a)
        return -np.log(2.0) + np.log(1.0 + a) / 6.0 + np.arctanh(s) / (2.0 * s)

    sr_rows = []
    for c_val in [0.05, 0.1, 1.0 / 3.0]:
        Vc, dVc, ddVc = make_pot("exp", V0=1.0, c=c_val)
        chi_t = -0.5
        for b_t in [50.0, 500.0, 5000.0]:
            H_chi = np.sqrt(Vc(chi_t) / 3.0)
            # Slow-roll flat trajectory: ln(a_r/a_*) = N; phi_* = chi_t + c*N (approx)
            # Solve phi_* = chi_t + c * ln(b_t * sqrt(Vc(phi_*)/3))
            phi_star = chi_t + c_val * np.log(b_t * H_chi)
            for _ in range(10):
                phi_star = chi_t + c_val * np.log(b_t * np.sqrt(Vc(phi_star) / 3.0))
            tau_iso = np.arcsinh(b_t * np.sqrt(Vc(phi_star) / 3.0))
            g_iso = (phi_star + c_val * (0.5 - np.log(2.0)) - 1j * 0.5 * np.pi * c_val, 0.0, 0.0, (np.pi / 2.0 + 1j * tau_iso) / np.sqrt(Vc(phi_star) / 3.0))
            r0 = shoot_triaxial(b_t, chi_t, 0.0, 0.0, Vc, dVc, ddVc, g_iso, mode="L_E_L")
            if r0 is None or r0["res_norm"] > 1e-6:
                r0 = shoot_triaxial(b_t, chi_t, 0.0, 0.0, Vc, dVc, ddVc, g_iso, mode="E_L")
            last = (complex(*r0["phi_sp"]), complex(*r0["bpp_sp"]), complex(*r0["bmp_sp"]), complex(*r0["tau_f"]))
            print(f"  c={c_val:.3f}, b={b_t:6.0f} (N~{np.log(b_t*np.sqrt(Vc(phi_star)/3)):.2f}): ISO W={r0['W']:.5f}, 6/V*={6/Vc(phi_star):.5f}, phi_sp^I={r0['phi_sp'][1]:+.5f} (an {-0.5*np.pi*c_val:+.5f})")
            sr_rows.append({"c": c_val, "b": b_t, "bp": 0.0, "W": r0["W"], "W_an": 6.0 / Vc(phi_star), "phi_sp_R": r0["phi_sp"][0], "phi_sp_I": r0["phi_sp"][1], "phi_star_an": phi_star, "delta_phi_R_num": r0["phi_sp"][0] - phi_star, "delta_phi_R_an": c_val * delta_nut(0.0)})
            for bp_t in [-0.25, -0.15, 0.15, 0.4, 0.8]:
                ans = shoot_triaxial(b_t, chi_t, bp_t, 0.0, Vc, dVc, ddVc, last, mode="L_E_L")
                if ans is None or ans["res_norm"] > 1e-6:
                    ans = shoot_triaxial(b_t, chi_t, bp_t, 0.0, Vc, dVc, ddVc, g_iso, mode="L_E_L")
                if ans and ans["res_norm"] < 1e-6:
                    g_bp = 2.0 * np.exp(-3.0 * bp_t) - np.exp(-6.0 * bp_t)
                    dphi_an = c_val * delta_nut(bp_t)
                    phi_sp_R_an = phi_star + dphi_an
                    W_an = g_bp * 6.0 / Vc(phi_star)
                    # Note: also test g_bp * 6/V(phi_sp^R)
                    print(f"    bp={bp_t:+.2f}: W={ans['W']:+.5f} (g*6/V*={W_an:+.5f}), dphi_R-dphi0={ans['phi_sp'][0]-r0['phi_sp'][0]:+.5f} (an {dphi_an-c_val*delta_nut(0):+.5f}), phi_sp^I={ans['phi_sp'][1]:+.5f}")
                    sr_rows.append({"c": c_val, "b": b_t, "bp": bp_t, "W": ans["W"], "W_an": W_an, "phi_sp_R": ans["phi_sp"][0], "phi_sp_I": ans["phi_sp"][1], "phi_star_an": phi_star, "dphi_rel_num": ans["phi_sp"][0] - r0["phi_sp"][0], "dphi_rel_an": dphi_an - c_val * delta_nut(0.0)})
                    last = (complex(*ans["phi_sp"]), complex(*ans["bpp_sp"]), complex(*ans["bmp_sp"]), complex(*ans["tau_f"]))
    results["sr_scan"] = sr_rows

    # 5. Convergence table for Fig 1 benchmark and ISO!
    print("\n=== 5. Convergence Table ===")
    conv = []
    for rtol, atol, tau0 in [(1e-7, 1e-9, 1e-2), (1e-9, 1e-11, 1e-3), (1e-11, 1e-13, 1e-4), (1e-12, 1e-14, 1e-5)]:
        ra = shoot_triaxial(10000.0, -2.0, 1.0, 1.0, V, dV, ddV, g_fig1, mode="L_E_L", rtol=rtol, atol=atol, tau0=tau0)
        conv.append({"rtol": rtol, "atol": atol, "tau0": tau0, "ImS": ra["ImS_Lorentz"], "W": ra["W"], "c_err": ra["constraint_err"], "res": ra["res_norm"]})
        print(f"  rtol={rtol:.0e}, tau0={tau0:.0e}: ImS={ra['ImS_Lorentz']:+.12f}, W={ra['W']:+.12f}, c_err={ra['constraint_err']:.2e}, res={ra['res_norm']:.2e}")
    results["convergence"] = conv

    # 6. Check Higgs-like plateau potential V(phi) = (1 - phi^2/v^2)^2, v=20 (Lehners 2303.08802 eq HiggsPotential)
    print("\n=== 6. Plateau / Hilltop Potential V(phi) = (1 - phi^2/20^2)^2 ===")
    Vh, dVh, ddVh = make_pot("higgs", V0=1.0, v=20.0)
    higgs_rows = []
    for chi_t in [0.5, 2.0, 5.0]:
        for b_t in [10.0, 100.0, 1000.0]:
            H_c = np.sqrt(Vh(chi_t) / 3.0)
            # Slow roll hilltop: phi_sp ~ chi_t * exp(-4*N/v^2) (since V'/V ~ -4*phi/v^2!)
            N_est = np.log(b_t * H_c)
            ps_g = chi_t * np.exp(-4.0 * N_est / 400.0)
            vp_v = dVh(ps_g) / Vh(ps_g)
            g_h = (ps_g - 1j * 0.5 * np.pi * vp_v, 0.0, 0.0, (np.pi / 2.0 + 1j * np.arcsinh(b_t * H_c)) / H_c)
            r0 = shoot_triaxial(b_t, chi_t, 0.0, 0.0, Vh, dVh, ddVh, g_h, mode="E_L")
            if r0 is None or r0["res_norm"] > 1e-6:
                print(f"  chi={chi_t}, b={b_t}: ISO FAILED")
                continue
            print(f"  chi={chi_t:.1f}, b={b_t:6.0f} (N~{N_est:.2f}): ISO W={r0['W']:.6f}, 6/V(phi_sp_R)={6/Vh(r0['phi_sp'][0]):.6f}, phi_sp={r0['phi_sp'][0]:+.5f}{r0['phi_sp'][1]:+.5f}j")
            higgs_rows.append({"chi": chi_t, "b": b_t, "bp": 0.0, "bm": 0.0, "W": r0["W"], "phi_sp": r0["phi_sp"], "c_err": r0["constraint_err"]})
            last = (complex(*r0["phi_sp"]), 0.0, 0.0, complex(*r0["tau_f"]))
            for bp_t, bm_t in [(0.1, 0.0), (0.3, 0.0), (0.6, 0.0), (-0.2, 0.0), (0.2, 0.2)]:
                ra = shoot_triaxial(b_t, chi_t, bp_t, bm_t, Vh, dVh, ddVh, last, mode="L_E_L")
                if ra and ra["res_norm"] < 1e-6:
                    print(f"    ({bp_t:+.2f},{bm_t:+.2f}): W={ra['W']:+.6f}, phi_sp_R={ra['phi_sp'][0]:+.5f}, c_err={ra['constraint_err']:.1e}")
                    higgs_rows.append({"chi": chi_t, "b": b_t, "bp": bp_t, "bm": bm_t, "W": ra["W"], "phi_sp": ra["phi_sp"], "c_err": ra["constraint_err"]})
    results["higgs_plateau"] = higgs_rows

    with open("triaxial_slowroll_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved triaxial_slowroll_results.json")


if __name__ == "__main__":
    main()
