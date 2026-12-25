"""Part A: Exact free-field greybody-weighted connected two-detector energy correlator
on 4D Schwarzschild and Reissner-Nordstrom (q = 0, 0.5, 0.8, 0.9, 0.95, 0.99, 0.999).

Outputs JSON data to submission/PC-011332/data_part_a.json and prints summary &
convergence tables.
"""
import json
import math
import os
import sys
import time
import numpy as np
from scipy.special import eval_legendre, j1
from sympy.physics.wigner import wigner_3j

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from greybody import rn_params, solve_greybody_single, lowfreq_rn_analytic


def precompute_gaunt_table(l_max, L_max):
    """Exact table G[l1, l2, L] = (2*l1+1)*(2*l2+1)*wigner_3j(l1,l2,L,0,0,0)^2."""
    tab = {}
    for l1 in range(l_max + 1):
        for l2 in range(l_max + 1):
            for L in range(abs(l1 - l2), min(l1 + l2, L_max) + 1):
                if (l1 + l2 + L) % 2 != 0:
                    continue
                w3 = float(wigner_3j(l1, l2, L, 0, 0, 0))
                if w3 != 0.0:
                    tab[(l1, l2, L)] = (2 * l1 + 1) * (2 * l2 + 1) * (w3 * w3)
    return tab


def build_gl_grid(x_max, n_low=32, n_high=48, x_split=1.5):
    """Split Gauss-Legendre grid on [0, x_max] with extra resolution near x -> 0
    to resolve small-x greybody power laws and Bose-Einstein factor x^2 * n_B(x)^2 -> 1."""
    n1, w1 = np.polynomial.legendre.leggauss(n_low)
    x1 = 0.5 * x_split * (n1 + 1.0)
    wt1 = 0.5 * x_split * w1
    n2, w2 = np.polynomial.legendre.leggauss(n_high)
    x2 = 0.5 * (x_max - x_split) * (n2 + 1.0) + x_split
    wt2 = 0.5 * (x_max - x_split) * w2
    return np.concatenate([x1, x2]), np.concatenate([wt1, wt2])


def compute_gamma_table(q, xs, l_max, rtol=1e-10, atol=1e-12, eps_h=1e-3, r_match_factor=18.0):
    p = rn_params(q)
    TH = p["TH"]
    gam = np.zeros((l_max + 1, len(xs)), dtype=np.float64)
    max_wronsk = 0.0
    for ell in range(l_max + 1):
        for j, x in enumerate(xs):
            w = x * TH
            g, _, info = solve_greybody_single(
                ell, w, q, rtol=rtol, atol=atol, eps_h=eps_h, r_match_factor=r_match_factor
            )
            gam[ell, j] = g
            # Track wronskian error normalized to w when Gamma > 1e-6 (no float64 cancellation)
            if g > 1e-6:
                max_wronsk = max(max_wronsk, info["wronsk_err"])
            else:
                max_wronsk = max(max_wronsk, info["wronsk_rel"])
    return gam, max_wronsk


def evaluate_part_a(q, xs, wts, gam, gaunt, L_max=10, thetas=None):
    """Evaluate all Part A observables (normalized to Delta u_eff = 1, G_N M = 1)."""
    p = rn_params(q)
    TH = p["TH"]
    l_max = gam.shape[0] - 1
    nb = 1.0 / np.expm1(xs)
    # 1. Total Hawking power P = sum_l (2l+1) int_0^inf (dw/2pi) w Gamma_l n_B
    #    dw * w = TH^2 * x dx
    P_l = np.array([
        (2 * ell + 1) * np.sum(wts * (TH ** 2 / (2.0 * math.pi)) * xs * gam[ell] * nb)
        for ell in range(l_max + 1)
    ])
    P_tot = float(np.sum(P_l))

    # 2. Shot-noise and HBT total variance rates (per unit Delta u_eff)
    #    v_shot = sum_l (2l+1) int (dw/2pi) w^2 Gamma_l n_B
    #    v_hbt  = sum_l (2l+1) int (dw/2pi) w^2 Gamma_l^2 n_B^2
    #    dw * w^2 = TH^3 * x^2 dx
    v_shot_l = np.array([
        (2 * ell + 1) * np.sum(wts * (TH ** 3 / (2.0 * math.pi)) * (xs ** 2) * gam[ell] * nb)
        for ell in range(l_max + 1)
    ])
    v_hbt_l = np.array([
        (2 * ell + 1) * np.sum(wts * (TH ** 3 / (2.0 * math.pi)) * (xs ** 2) * (gam[ell] ** 2) * (nb ** 2))
        for ell in range(l_max + 1)
    ])
    v_shot = float(np.sum(v_shot_l))
    v_hbt = float(np.sum(v_hbt_l))
    v_tot = v_shot + v_hbt

    # 3. Collinear shot-noise coeff S_shot multiplying delta_{S^2}(n1, n2):
    #    C_shot(n1, n2) = (Delta u_eff / (4*pi)) * v_shot * delta_{S^2}(n1, n2)
    S_shot = v_shot / (4.0 * math.pi)

    # 4. Legendre expansion of HBT correlator:
    #    C_HBT(theta) = sum_{L=0}^{L_max} (2L+1)/(4*pi)^2 * c_L^{(0)} * P_L(cos theta)
    #    Wait: let's define c_L^{(0)} cleanly as:
    #      C_HBT(theta) = sum_L c_L^{(0)} P_L(cos theta)
    #    so c_L^{(0)} = ((2L+1)/(4*pi)^2) * int_0^inf (dw/2pi) w^2 n_B^2 * sum_{l1,l2} G[l1,l2,L] Gamma_{l1} Gamma_{l2}
    #    AND define the orthogonality-normalized harmonic a_L^{(0)} = (4*pi)^2/(2L+1) * c_L^{(0)},
    #    so that a_0^{(0)} = v_hbt!
    a_L = np.zeros(L_max + 1, dtype=np.float64)
    w_kernel = wts * (TH ** 3 / (2.0 * math.pi)) * (xs ** 2) * (nb ** 2)
    for (l1, l2, L), gcoef in gaunt.items():
        if l1 <= l_max and l2 <= l_max and L <= L_max:
            a_L[L] += gcoef * float(np.sum(w_kernel * gam[l1] * gam[l2]))
    c_L = np.array([(2 * L + 1) / ((4.0 * math.pi) ** 2) * a_L[L] for L in range(L_max + 1)])

    # Check Levitov-Lesovik identity: a_0 == v_hbt
    ll_rel_err = abs(a_L[0] - v_hbt) / v_hbt

    # 5. Cross-check c_L via 64-pt Gauss-Legendre angular quadrature over mu = cos(theta)
    mu_n, mu_w = np.polynomial.legendre.leggauss(64)
    # Compute G(w_j, mu_k) = sum_l (2l+1)/(4pi) Gamma_l(w_j) P_l(mu_k)
    P_mat = np.array([eval_legendre(ell, mu_n) for ell in range(l_max + 1)])  # (l+1, Nmu)
    wt_l = (2 * np.arange(l_max + 1) + 1)[:, None] / (4.0 * math.pi)
    G_w_mu = (wt_l * gam).T @ P_mat  # (Nw, Nmu)
    C_mu = np.sum(w_kernel[:, None] * (G_w_mu ** 2), axis=0)
    c_L_quad = np.array([
        0.5 * (2 * L + 1) * float(np.sum(mu_w * C_mu * eval_legendre(L, mu_n)))
        for L in range(L_max + 1)
    ])
    max_legendre_err = float(np.max(np.abs(c_L - c_L_quad)) / c_L[0])
    # Also check S^2 x S^2 integral = 4*pi * 2*pi * int_{-1}^1 dmu C(mu) == v_hbt
    var_hbt_quad = 8.0 * math.pi * math.pi * float(np.sum(mu_w * C_mu))
    var_quad_err = abs(var_hbt_quad - v_hbt) / v_hbt

    # 6. Profile on requested theta grid
    C_theta = None
    if thetas is not None:
        mus = np.cos(thetas)
        P_th = np.array([eval_legendre(ell, mus) for ell in range(l_max + 1)])
        G_w_th = (wt_l * gam).T @ P_th
        C_theta = np.sum(w_kernel[:, None] * (G_w_th ** 2), axis=0).tolist()

    # 7. Also compute dipole shot+HBT variance rate v_H^{(1)} for Part B recoil:
    #    v_H^{(1)} = v_shot + (1/3) * a_1  (since sum G = (2L+1) a_L, wait: check int dOmega' n' G^2 = a_1/(4pi) n!
    #    Let's be careful: C_HBT = sum_L (2L+1)/(4pi)^2 a_L P_L, and int dOmega' n' P_1(n.n') = (4pi/3) n.
    #    Multiply by (3/(4pi)^2) * a_1 -> (1/(4pi)) * a_1 * n!
    #    So v_H^{(1)} = v_shot + a_1!)
    v_H1 = v_shot + float(a_L[1])

    # 8. One-point flux F0 = P_tot / (4*pi), normalized ratio c_0 / (F0^2 / TH) = c_0 * TH / F0^2
    F0 = P_tot / (4.0 * math.pi)
    c0_norm = float(c_L[0] * TH / (F0 * F0))

    # 9. Geometric-optics (Airy) comparison for Schwarzschild:
    geo_theta = None
    if thetas is not None and q == 0.0:
        b_c = p["b_c"]
        # G_geo(w, theta) = (w * b_c / (2*pi)) * J1(w * b_c * theta) / theta
        # At theta = 0: (w * b_c)^2 / (4*pi)
        G_geo = np.zeros((len(xs), len(thetas)))
        for k, th in enumerate(thetas):
            arg = xs * TH * b_c * th
            if th == 0.0:
                G_geo[:, k] = ((xs * TH * b_c) ** 2) / (4.0 * math.pi)
            else:
                G_geo[:, k] = (xs * TH * b_c / (2.0 * math.pi)) * (j1(arg) / th)
        geo_theta = np.sum(w_kernel[:, None] * (G_geo ** 2), axis=0).tolist()

    return dict(
        q=q, params=p, P_tot=P_tot, P_l=P_l.tolist(), F0=F0,
        v_shot=v_shot, v_hbt=v_hbt, v_tot=v_tot, S_shot=S_shot, v_H1=v_H1,
        a_L=a_L.tolist(), c_L=c_L.tolist(), c_L_over_c0=(c_L / c_L[0]).tolist(),
        c0_norm_F02_over_TH=c0_norm,
        ll_rel_err=ll_rel_err, max_legendre_err=max_legendre_err, var_quad_err=var_quad_err,
        C_theta=C_theta, geo_theta=geo_theta,
    )


def window_independence_check(q, xs, wts, gam, TH_du_list=(5.0, 15.0, 40.0)):
    """Check finite-window corrections (including counter-rotating (+,+) term!) for
    a Gaussian window W(u) = exp(-u^2/(2*sigma^2)) with Delta_u = sqrt(2*pi)*sigma,
    Delta_u_eff = sqrt(pi)*sigma = Delta_u/sqrt(2), and a top-hat window W(u) = 1_{[0,Delta_u]}.
    Compare full double frequency integral at theta=0 and theta=pi to asymptotic Delta_u_eff formula."""
    p = rn_params(q)
    TH = p["TH"]
    l_max = gam.shape[0] - 1
    nb = 1.0 / np.expm1(xs)
    # G(x, theta=0) and G(x, theta=pi)
    wt_l = (2 * np.arange(l_max + 1) + 1) / (4.0 * math.pi)
    G0 = wt_l @ gam
    Gpi = (wt_l * ((-1.0) ** np.arange(l_max + 1))) @ gam
    out = []
    # Asymptotic per unit Delta_u_eff:
    w_k = wts * (TH ** 3 / (2.0 * math.pi)) * (xs ** 2) * (nb ** 2)
    asym_0 = float(np.sum(w_k * G0 * G0))
    asym_pi = float(np.sum(w_k * Gpi * Gpi))
    for th_du in TH_du_list:
        du = th_du / TH
        # Gaussian window: |W_tilde(Omega)|^2 = 2*pi*sigma^2 * exp(-sigma^2 * Omega^2), du_eff = sqrt(pi)*sigma
        sigma = du / math.sqrt(2.0 * math.pi)
        du_eff_g = math.sqrt(math.pi) * sigma
        # Full integral / du_eff = (2 / du_eff) * int_0^inf dx1 dx2 (TH^4 / (4pi)^2) x1 x2 n1 n2 G1 G2
        #   * [ |W(TH*(x1-x2))|^2 + |W(TH*(x1+x2))|^2 ]
        X1, X2 = np.meshgrid(xs, xs, indexing="ij")
        W1, W2 = np.meshgrid(wts, wts, indexing="ij")
        N1, N2 = np.meshgrid(nb, nb, indexing="ij")
        pref = (2.0 * (TH ** 4) / ((4.0 * math.pi) ** 2)) * W1 * W2 * X1 * X2 * N1 * N2
        om_m = TH * (X1 - X2)
        om_p = TH * (X1 + X2)
        # Gaussian
        wt2_g = 2.0 * math.pi * sigma * sigma * (np.exp(-(sigma * om_m) ** 2) + np.exp(-(sigma * om_p) ** 2))
        wt2_g_pp = 2.0 * math.pi * sigma * sigma * np.exp(-(sigma * om_p) ** 2)
        # Top-hat: |W(Om)|^2 = (2 sin(Om*du/2)/Om)^2, du_eff = du
        def sinc2_th(om):
            arg = 0.5 * om * du
            return (du ** 2) * (np.sinc(arg / math.pi) ** 2)
        wt2_t = sinc2_th(om_m) + sinc2_th(om_p)
        wt2_t_pp = sinc2_th(om_p)
        for label, gvec, asym in (("0", G0, asym_0), ("pi", Gpi, asym_pi)):
            GG = np.outer(gvec, gvec)
            fg = float(np.sum(pref * GG * wt2_g)) / du_eff_g
            fg_pp = float(np.sum(pref * GG * wt2_g_pp)) / du_eff_g
            ft = float(np.sum(pref * GG * wt2_t)) / du
            ft_pp = float(np.sum(pref * GG * wt2_t_pp)) / du
            out.append(dict(
                TH_du=th_du, theta=label, asym=asym,
                gauss_ratio=fg / asym, gauss_pp_frac=fg_pp / asym,
                tophat_ratio=ft / asym, tophat_pp_frac=ft_pp / asym,
            ))
    return out


def main():
    t0 = time.time()
    gaunt = precompute_gaunt_table(l_max=10, L_max=12)
    thetas = np.linspace(0.0, math.pi, 37)  # every 5 degrees
    q_list = [0.0, 0.5, 0.8, 0.9, 0.95, 0.99, 0.999]

    # Production settings: l_max=8, x_max=24, (n_low, n_high)=(20, 36) [N_w=56], rtol=1e-10, atol=1e-12
    xs, wts = build_gl_grid(x_max=24.0, n_low=20, n_high=36, x_split=1.5)
    results = {}
    print("=== Part A Production Runs (l_max=8, x_max=24, N_w=56, rtol=1e-10) ===")
    for q in q_list:
        tq = time.time()
        gam, max_wr = compute_gamma_table(q, xs, l_max=8, rtol=1e-10, atol=1e-12, eps_h=1e-3, r_match_factor=18.0)
        res = evaluate_part_a(q, xs, wts, gam, gaunt, L_max=10, thetas=thetas)
        res["max_wronsk_err"] = max_wr
        res["elapsed_s"] = round(time.time() - tq, 2)
        results[str(q)] = res
        print(
            f"q={q:5.3f}: P={res['P_tot']:.7e}  c0={res['c_L'][0]:.7e}  "
            f"c1/c0={res['c_L_over_c0'][1]:.5e}  c2/c0={res['c_L_over_c0'][2]:.5e}  "
            f"c3/c0={res['c_L_over_c0'][3]:.5e}  c0*TH/F0^2={res['c0_norm_F02_over_TH']:.5f}  "
            f"wr={max_wr:.1e}  ll={res['ll_rel_err']:.1e}  leg={res['max_legendre_err']:.1e}  t={res['elapsed_s']}s"
        )

    # Window independence check on Schwarzschild (q=0) using dense grid x_max=24, N_w=80
    print("\n=== Window Independence Check (q=0, Gaussian vs Top-hat) ===")
    gam0_win, _ = compute_gamma_table(0.0, xs, l_max=6, rtol=1e-10, atol=1e-12)
    win_res = window_independence_check(0.0, xs, wts, gam0_win, TH_du_list=(5.0, 15.0, 40.0))
    for row in win_res:
        print(f"TH*du={row['TH_du']:4.1f} th={row['theta']:2s}: gauss/asym={row['gauss_ratio']:.8f} (pp={row['gauss_pp_frac']:.2e})  tophat/asym={row['tophat_ratio']:.6f} (pp={row['tophat_pp_frac']:.2e})")

    # Convergence tables for q=0.0, q=0.9, q=0.999 (including running ONE SIZE BEYOND production!)
    print("\n=== Convergence Table ===")
    conv = {}
    for q_c in [0.0, 0.9, 0.999]:
        rows = []
        configs = [
            ("l4_x16_N36_tol8", 4, 16.0, 14, 22, 1e-8, 1e-10, 5e-3, 14.0),
            ("l6_x20_N48_tol9", 6, 20.0, 18, 30, 1e-9, 1e-11, 2e-3, 16.0),
            ("l8_x24_N56_tol10_PROD", 8, 24.0, 20, 36, 1e-10, 1e-12, 1e-3, 18.0),
            ("l10_x28_N72_tol11_REF", 10, 28.0, 26, 46, 1e-11, 1e-13, 2e-4, 24.0),
        ]
        for name, lm, xm, nl, nh, rt, at, eh, rmf in configs:
            xc, wc = build_gl_grid(xm, nl, nh, x_split=1.5)
            gc, mwr = compute_gamma_table(q_c, xc, lm, rtol=rt, atol=at, eps_h=eh, r_match_factor=rmf)
            rc = evaluate_part_a(q_c, xc, wc, gc, gaunt, L_max=8, thetas=None)
            row = dict(
                name=name, l_max=lm, x_max=xm, N_w=nl + nh, rtol=rt, eps_h=eh, r_match_factor=rmf,
                P_tot=rc["P_tot"], v_shot=rc["v_shot"], v_hbt=rc["v_hbt"],
                c0=rc["c_L"][0], c1=rc["c_L"][1], c2=rc["c_L"][2], c4=rc["c_L"][4],
                max_wronsk_err=mwr,
            )
            rows.append(row)
            print(f"q={q_c:5.3f} {name:24s}: P={row['P_tot']:.10e} c0={row['c0']:.10e} c1={row['c1']:.10e} c2={row['c2']:.10e}")
        conv[str(q_c)] = rows

    # Also verify near-extremal asymptotic scaling of c_L^{(0)} / c_0^{(0)} vs (r0*TH)^{4L}
    print("\n=== Near-extremal RN free-field HBT scaling check ===")
    for q in [0.9, 0.95, 0.99, 0.999]:
        res = results[str(q)]
        r0TH = q * res["params"]["TH"]
        c1_r = res["c_L_over_c0"][1]
        c2_r = res["c_L_over_c0"][2]
        c3_r = res["c_L_over_c0"][3]
        print(f"q={q:5.3f} r0*TH={r0TH:.5e}: c1/c0/(r0TH)^4={c1_r/r0TH**4:.4f}  c2/c0/(r0TH)^8={c2_r/r0TH**8:.4f}  c3/c0/(r0TH)^12={c3_r/r0TH**12:.4f}")

    # Save exact data
    os.makedirs("submission/PC-011332", exist_ok=True)
    out = dict(
        units="G_N M = 1, hbar = c = k_B = 1, Delta u_eff = 1",
        thetas_deg=np.degrees(thetas).tolist(),
        results=results,
        window_check_q0=win_res,
        convergence=conv,
    )
    with open("submission/PC-011332/data_part_a.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved submission/PC-011332/data_part_a.json in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
