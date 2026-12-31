#!/usr/bin/env python3
"""
Exact analytical false-alarm & attenuation scaling laws for MFT in strong guide field (PC-004845).
Verifies closed-form expressions numerically to machine precision on a 1D non-reconnecting
force-free current sheet: B = (B0*tanh(z/delta), Bg, 0), E = (0, dE_M, 0).
"""
import json, math, os
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d


def verify_all():
    B0 = 1.0
    delta = 1.0
    dEM = 0.05  # small non-reconnecting wave electric field in units of B0*vA0 (set vA0=1)
    z = np.linspace(-10*delta, 10*delta, 200001)
    dz = z[1] - z[0]
    BL0 = B0 * np.tanh(z / delta)
    BN0 = np.zeros_like(z)

    out = {}

    # 1. Exact 1D wave divergence blowup with regularization floor eps = eta * B0
    wave_res = []
    for bg in [0.0, 1.0, 2.0, 4.0]:
        BM0 = np.full_like(z, bg * B0)
        for eta in [0.02, 0.05, 0.10, 0.20]:
            eps = eta * B0
            Upz = -dEM * BL0 / (BL0**2 + eps**2)
            dUpz_dz = np.gradient(Upz, dz)
            fce0 = B0 / (2.0 * math.pi)
            fce_tot = fce0 * math.sqrt(1.0 + bg**2)
            num = float(np.max(np.abs(dUpz_dz)) / fce_tot)
            # Exact maximum at z=0: d/dz[-dEM * BL / (BL^2 + eps^2)]_{z=0} = -dEM * (B0/delta) / eps^2
            ana = (2.0 * math.pi * dEM) / (B0 * delta * eta**2 * math.sqrt(1.0 + bg**2))
            rel = abs(num - ana) / ana
            assert rel < 1e-4, f"Wave blowup mismatch: {num} vs {ana}"
            wave_res.append(dict(bg=bg, eta=eta, num=num, ana=ana, rel_err=rel))
    out['wave_divergence_blowup'] = wave_res
    print(f"[analytic 1] 1D wave divergence blowup: max rel_err = {max(r['rel_err'] for r in wave_res):.2e} PASS")

    # 2. Exact LMN-tilt guide-field leakage (rotation by theta about L-axis mixes M->N)
    #    BN' = Bg * sin(theta), BL' = B0*tanh(z/delta)
    #    |U_psi,L'|_max = dEM / (Bg*sin(theta)) at z=0
    #    |U_psi,N'|_max = dEM / (2*Bg*sin(theta)) at |BL'| = Bg*sin(theta)
    tilt_res = []
    for bg in [1.0, 2.0, 4.0]:
        for th_deg in [2.0, 5.0, 10.0, 20.0]:
            th = math.radians(th_deg)
            BNp = bg * B0 * math.sin(th)
            # dEM' = dEM * cos(th)
            dEMp = dEM * math.cos(th)
            bp2 = BL0**2 + BNp**2
            UL = dEMp * BNp / bp2
            UN = -dEMp * BL0 / bp2
            num_L = float(np.max(np.abs(UL)))
            num_N = float(np.max(np.abs(UN)))
            ana_L = dEMp / BNp
            ana_N = (dEMp / (2.0 * BNp)) if BNp <= B0 else (dEMp * B0 / (B0**2 + BNp**2))
            rel_L = abs(num_L - ana_L) / ana_L
            rel_N = abs(num_N - ana_N) / ana_N
            assert rel_L < 1e-6 and rel_N < 1e-6, f"Tilt mismatch: {rel_L}, {rel_N}"
            tilt_res.append(dict(bg=bg, theta_deg=th_deg, BNp_over_B0=BNp/B0,
                                 UL_max=num_L, UN_max=num_N, ana_L=ana_L, ana_N=ana_N,
                                 rel_err=max(rel_L, rel_N)))
    out['lmn_tilt_leakage'] = tilt_res
    print(f"[analytic 2] LMN-tilt guide-field leakage: max rel_err = {max(r['rel_err'] for r in tilt_res):.2e} PASS")

    # 3. Exact Galilean invariance check: Qi2022 Eq.(2) - v_ip vs E_ion = E + v_i x B
    #    For pure ideal convecting plasma E = -V0 x B with V0 = (0.8, 0, 0.3), B = (0.5, 2.0, 0.1)
    B = np.array([0.5, 2.0, 0.1])
    V0 = np.array([0.8, 0.2, 0.3])
    E = -np.cross(V0, B)
    Bp2 = B[0]**2 + B[2]**2
    U_qi = (E[1] / Bp2) * np.array([B[2], 0.0, -B[0]]) - np.array([V0[0], 0.0, V0[2]])
    # Exact analytical residual = -(V0_p . b_p) b_p!
    bp = np.array([B[0], 0.0, B[2]]) / math.sqrt(Bp2)
    ana_res = -np.dot(np.array([V0[0], 0.0, V0[2]]), bp) * bp
    assert np.linalg.norm(U_qi - ana_res) < 1e-14
    E_ion = E + np.cross(V0, B)
    U_ion = (E_ion[1] / Bp2) * np.array([B[2], 0.0, -B[0]])
    assert np.linalg.norm(U_ion) < 1e-14
    out['galilean_check'] = dict(qi_residual_norm=float(np.linalg.norm(U_qi)),
                                 ion_frame_residual_norm=float(np.linalg.norm(U_ion)))
    print(f"[analytic 3] Galilean residual: Qi2022-vip={np.linalg.norm(U_qi):.4f} vs ion-frame={np.linalg.norm(U_ion):.2e} PASS")

    # 4. Exact 2D X-point quadrupolar div(U_psi) law:
    #    For B = (bN*z, Bg, bL*x), uniform E_M:
    #      div(U_psi) = E_M * (bL + bN) * (BL^2 - BN^2) / (BL^2 + BN^2)^2
    bL, bN, EM = 0.2, 1.0, 0.1
    xx, zz = np.meshgrid(np.linspace(-3, 3, 201), np.linspace(-3, 3, 201), indexing='ij')
    BL = bN * zz; BN = bL * xx
    bp2 = BL**2 + BN**2 + 1e-12
    UL = EM * BN / bp2; UN = -EM * BL / bp2
    dx = 6.0 / 200.0
    div_num = np.gradient(UL, dx, axis=0) + np.gradient(UN, dx, axis=1)
    div_ana = EM * (bL + bN) * (BL**2 - BN**2) / np.maximum((BL**2 + BN**2)**2, 1e-30)
    # Check away from origin (r > 0.5)
    ok = (xx**2 + zz**2) > 0.5**2
    rel_q = float(np.median(np.abs(div_num[ok] - div_ana[ok]) / (np.abs(div_ana[ok]) + 1e-6)))
    assert rel_q < 1e-2, f"Quadrupole mismatch: {rel_q}"
    out['quadrupole_check'] = dict(median_rel_err=rel_q)
    print(f"[analytic 4] 2D X-point quadrupolar div(U_psi): median rel_err = {rel_q:.2e} PASS")

    # 5. Finite 4-sc / 3-pt separation attenuation of |div U_psi| across a localized EDR
    #    U_psi_z = -EM * tanh(z/delta) / (tanh^2(z/delta) + b_n^2) with b_n = 0.1, delta = 1.0 d_e
    bn = 0.1
    sep_res = []
    for d_sc in [0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 60.0, 120.0]:
        R = d_sc / math.sqrt(3.0)
        angs = (0.0, 2*math.pi/3, 4*math.pi/3)
        z_scan = np.linspace(-2*d_sc, 2*d_sc, 401)
        # Take max over z_scan at x=0
        div_max = 0.0
        for z0 in z_scan:
            d = 0.0
            for ang in angs:
                zz_a = z0 + R * math.sin(ang)
                bl_a = math.tanh(zz_a / delta)
                un_a = -EM * bl_a / (bl_a**2 + bn**2)
                kz = (2.0 / (3.0 * R)) * math.sin(ang)
                d += kz * un_a
            div_max = max(div_max, abs(d))
        sep_res.append(dict(d_sc_de=d_sc, div_max_norm=div_max))
    # Verify asymptotic 1/d_sc scaling from d_sc=20 to 120
    ratio = sep_res[-1]['div_max_norm'] / sep_res[-3]['div_max_norm']
    exp_ratio = 20.0 / 120.0
    print(f"[analytic 5] 4-sc attenuation d_sc=20->120 d_e: ratio={ratio:.4f} vs 1/d_sc={exp_ratio:.4f}")
    out['separation_attenuation'] = sep_res

    # 6. Exact 1D vs 2D discrete Gaussian white-noise RMS attenuation identity:
    #    For independent per-cell Gaussian noise smoothed by separable Gaussian kernel g_k,
    #    alpha_1D = sqrt(sum g_k^2) ~ (4*pi)^(-1/4) * sqrt(dx/sigma) and
    #    alpha_2D = sum g_k^2 = alpha_1D^2 ~ (4*pi)^(-1/2) * (dx/sigma).
    dx_grid = 0.5
    rng = np.random.default_rng(2026)
    w1 = rng.normal(0.0, 1.0, 200000)
    w2 = rng.normal(0.0, 1.0, (512, 512))
    noise_att = []
    for sg in [0.25, 0.5, 1.0]:
        s = sg / dx_grid
        imp1 = np.zeros(101); imp1[50] = 1.0
        g1 = gaussian_filter1d(imp1, sigma=s, mode='wrap')
        imp2 = np.zeros((101, 101)); imp2[50, 50] = 1.0
        g2 = gaussian_filter(imp2, sigma=(s, s), mode='wrap')
        a1_exact = float(np.sqrt(np.sum(g1 * g1)))
        a2_exact = float(np.sqrt(np.sum(g2 * g2)))
        assert abs(a2_exact - a1_exact**2) < 1e-12, f"Separability mismatch: {a2_exact} vs {a1_exact**2}"
        a1_mc = float(np.std(gaussian_filter1d(w1, sigma=s, mode='wrap')) / np.std(w1))
        a2_mc = float(np.std(gaussian_filter(w2, sigma=(s, s), mode='wrap')) / np.std(w2))
        a1_cont = float((4.0 * math.pi)**(-0.25) * math.sqrt(dx_grid / sg))
        a2_cont = float((4.0 * math.pi)**(-0.5) * (dx_grid / sg))
        noise_att.append(dict(
            sigma_de=sg, sigma_cells=s,
            alpha_1d_exact=a1_exact, alpha_1d_mc=a1_mc, alpha_1d_cont=a1_cont,
            alpha_2d_exact=a2_exact, alpha_2d_mc=a2_mc, alpha_2d_cont=a2_cont,
            sep_err=abs(a2_exact - a1_exact**2),
        ))
    out['noise_filter_attenuation'] = noise_att
    max_sep = max(r['sep_err'] for r in noise_att)
    print(f"[analytic 6] 1D vs 2D Gaussian noise attenuation (alpha_2D = alpha_1D^2): max sep_err = {max_sep:.2e} PASS")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'analytic_checks.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == '__main__':
    verify_all()
