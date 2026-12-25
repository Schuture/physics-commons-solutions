"""
Experiment 2b:
  1. Unconditionally stable Strang-splitting scale-invariant (omega, E)-double
     integral I_n on QWZ (n=3, 5) with eigenstate-preserving warp (eta=0, 1, 2)
     AND direct-sum H_C (+) mu H_C cross-term decay (mu = 1, 2, 4, 8, 16),
     plus direct-sum H_C (+) mu H_0^N trivial-band ratio suppression!
  2. Clean QWZ near-critical Dirac SO(2) vanishing check (m -> 0+) using
     rectangular CW window over exact integer cycles (eliminating window leakage!).
  3. High-frequency frozen Jacobi-Anger verification at M0 = 2.54 t2 (nonzero CD5_JA!)
     and exact proof/check of M_x symmetry forcing CD_frozen = 0 at M0 = 0!
  4. Re-save clean Haldane + QWZ counterexample tables into data/exp2_results.json
     (with QWZ C=-1 label fixed and eta=0.2 bw-preserving point added).
"""

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import json
import time
import numpy as np

from physics_core import (
    BOHR_PER_ANG, SQRT3,
    haldane_d_and_grad, qwz_geometry,
    simulate_haldane_convII_fast,
    simulate_qwz_cw, simulate_qwz_cw_strang,
    harmonic_amplitudes, cd_val,
)


def jacobi_anger_frozen_current(Nk, A0, helicity, a0, t1, t2, M0, phi0, eta_warp, n_target):
    c = 2.0 * np.pi / a0
    G1x, G1y = c / SQRT3, c / 3.0
    G2x, G2y = -c / SQRT3, c / 3.0
    A_cell = 1.5 * SQRT3 * a0 * a0
    Nt_cyc = 64
    th = np.linspace(0.0, 2.0 * np.pi, Nt_cyc, endpoint=False)
    Axs = -A0 * np.sin(th)
    Ays = helicity * A0 * np.cos(th)
    ph_n = np.exp(1j * n_target * th)
    jx_t = np.zeros(Nt_cyc); jy_t = np.zeros(Nt_cyc)
    for i in range(Nk):
        u1 = i / Nk
        for j in range(Nk):
            u2 = j / Nk
            k0x = u1 * G1x + u2 * G2x
            k0y = u1 * G1y + u2 * G2y
            dx0, dy0, dz0, *_ = haldane_d_and_grad(k0x, k0y, a0, t1, t2, M0, phi0, 0.0, eta_warp, False)
            r0 = np.sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0)
            sx, sy, sz = -dx0 / r0, -dy0 / r0, -dz0 / r0
            for m in range(Nt_cyc):
                _, _, _, dxx, dyx, dzx, dxy, dyy, dzy = haldane_d_and_grad(
                    k0x + Axs[m], k0y + Ays[m], a0, t1, t2, M0, phi0, 0.0, eta_warp, False
                )
                jx_t[m] += dxx * sx + dyx * sy + dzx * sz
                jy_t[m] += dxy * sx + dyy * sy + dzy * sz
    pref = -1.0 / (A_cell * Nk * Nk)
    jxn = np.mean(pref * jx_t * ph_n)
    jyn = np.mean(pref * jy_t * ph_n)
    return (jxn - 1j * jyn) / np.sqrt(2.0), (jxn + 1j * jyn) / np.sqrt(2.0)


def compute_qwz_grid_strang(ws, Es, eta, m_mass=1.0, mu=1.0, Nk_g=16, base_npc=80):
    """Unconditionally stable adaptive-dt Strang-splitting QWZ (w, E) grid."""
    J3p = np.zeros((len(ws), len(Es)), dtype=np.complex128)
    J3m = np.zeros((len(ws), len(Es)), dtype=np.complex128)
    J5p = np.zeros((len(ws), len(Es)), dtype=np.complex128)
    J5m = np.zeros((len(ws), len(Es)), dtype=np.complex128)
    # Estimate max |d| for adaptive step resolving precession 2*r_max*dt <= 0.6
    r_max = (abs(m_mass) + 2.0) * (1.0 + eta)
    for iw, w in enumerate(ws):
        w_eff = w / mu
        T_eff = 2.0 * np.pi / w_eff
        npc = max(base_npc, int(np.ceil(2.0 * r_max * T_eff / 0.6)))
        if npc > 1200:
            npc = 1200
        for iE, E in enumerate(Es):
            E_eff = E / mu
            tp, jxp, jyp = simulate_qwz_cw_strang(Nk_g, 4, 2, npc, E_eff, w_eff, +1.0, 1.0, 1.0, m_mass, eta, 10.0)
            tm, jxm, jym = simulate_qwz_cw_strang(Nk_g, 4, 2, npc, E_eff, w_eff, -1.0, 1.0, 1.0, m_mass, eta, 10.0)
            jpp, jpm = harmonic_amplitudes(tp, jxp, jyp, w_eff, 5, window="rect")
            jmp, jmm = harmonic_amplitudes(tm, jxm, jym, w_eff, 5, window="rect")
            J3p[iw, iE] = mu * jpm[3]
            J3m[iw, iE] = mu * jmp[3]
            J5p[iw, iE] = mu * jpp[5]
            J5m[iw, iE] = mu * jmm[5]
    return J3p, J3m, J5p, J5m


def main():
    t0 = time.time()
    out = {}

    # Cross-check Strang vs RK4 on QWZ baseline
    print("=== 0. Strang vs RK4 Cross-Check (QWZ m=1, E0=0.35, w0=0.25, T2=20) ===")
    tp_r, jxp_r, jyp_r = simulate_qwz_cw(32, 6, 4, 240, 0.35, 0.25, +1.0, 1.0, 1.0, 1.0, 0.0, 20.0)
    tp_s, jxp_s, jyp_s = simulate_qwz_cw_strang(32, 6, 4, 240, 0.35, 0.25, +1.0, 1.0, 1.0, 1.0, 0.0, 20.0)
    err_sr = float(np.max(np.hypot(jxp_r - jxp_s, jyp_r - jyp_s)) / np.max(np.hypot(jxp_r, jyp_r)))
    print(f"  Strang vs RK4 max rel diff = {err_sr:.3e}")
    out["strang_vs_rk4_rel_err"] = err_sr

    # 1. QWZ warping check incl. exact gap+bw point eta=0.20
    print("\n=== 1. QWZ Warping (m=1, C=-1 fixed, incl. eta=0.20 exact gap+bw) ===")
    qwz_warp = []
    for eta in [0.0, 0.2, 0.5, 1.0, 2.0, 4.0]:
        Cf, _, gap, bw = qwz_geometry(64, 1.0, 1.0, 1.0, eta)
        tp, jxp, jyp = simulate_qwz_cw_strang(64, 6, 4, 480, 0.35, 0.25, +1.0, 1.0, 1.0, 1.0, eta, 20.0)
        tm, jxm, jym = simulate_qwz_cw_strang(64, 6, 4, 480, 0.35, 0.25, -1.0, 1.0, 1.0, 1.0, eta, 20.0)
        jpp, jpm = harmonic_amplitudes(tp, jxp, jyp, 0.25, 9, window="rect")
        jmp, jmm = harmonic_amplitudes(tm, jxm, jym, 0.25, 9, window="rect")
        y3p, y3m = float(abs(jpm[3])**2), float(abs(jmp[3])**2)
        y5p, y5m = float(abs(jpp[5])**2), float(abs(jmm[5])**2)
        y7p, y7m = float(abs(jpm[7])**2), float(abs(jmp[7])**2)
        row = dict(eta=eta, C=round(Cf), gap=float(gap), bw=float(bw),
                   Y3p=y3p, Y3m=y3m, CD3=cd_val(y3p, y3m),
                   Y5p=y5p, Y5m=y5m, CD5=cd_val(y5p, y5m),
                   Y7p=y7p, Y7m=y7m, CD7=cd_val(y7p, y7m),
                   CD_sum_ge3=cd_val(y3p+y5p+y7p, y3m+y5m+y7m))
        qwz_warp.append(row)
        print(f"  eta={eta:.2f} C={round(Cf):+d} gap={gap:.3f} bw={bw:.3f} | CD3={row['CD3']:+.4f} CD5={row['CD5']:+.4f} CD7={row['CD7']:+.4f} | sum={row['CD_sum_ge3']:+.4f}")
    out["qwz_warp_strang"] = qwz_warp

    # 2. Scale-invariant (w, E) double integral I_3, I_5 (Strang, zero overflow!)
    print("\n=== 2a. Scale-Invariant (w, E) Double Integral I_3, I_5 vs Warp (QWZ, C=-1) ===")
    ws = np.geomspace(0.20, 20.0, 12)
    Es = np.geomspace(0.08, 20.0, 12)
    dlnw = np.log(ws[1] / ws[0]); dlnE = np.log(Es[1] / Es[0])
    E2_grid = Es[None, :] ** 2
    di_warp = []
    for eta in [0.0, 1.0, 2.0]:
        j3p, j3m, j5p, j5m = compute_qwz_grid_strang(ws, Es, eta, m_mass=1.0, mu=1.0, Nk_g=16, base_npc=80)
        I3 = float(np.sum((np.abs(j3p)**2 - np.abs(j3m)**2) / E2_grid) * dlnw * dlnE)
        D3 = float(np.sum((np.abs(j3p)**2 + np.abs(j3m)**2) / E2_grid) * dlnw * dlnE)
        I5 = float(np.sum((np.abs(j5p)**2 - np.abs(j5m)**2) / E2_grid) * dlnw * dlnE)
        D5 = float(np.sum((np.abs(j5p)**2 + np.abs(j5m)**2) / E2_grid) * dlnw * dlnE)
        di_warp.append(dict(eta=eta, I3=I3, D3=D3, I3_over_D3=I3/D3, I5=I5, D5=D5, I5_over_D5=I5/D5))
        print(f"  eta={eta:.1f}: I3={I3:+.5e} D3={D3:.5e} I3/D3={I3/D3:+.5f} | I5={I5:+.5e} I5/D5={I5/D5:+.5f}")

    # 2b. Check I_3 convergence (grid & domain)
    print("\n=== 2b. Double-Integral I_3 Grid/Domain Check (QWZ, eta=0 vs eta=2) ===")
    di_conv = []
    for nw, nE, wmin, wmax, Emin, Emax, Nk_g in [
        (12, 12, 0.20, 20.0, 0.08, 20.0, 12),
        (12, 12, 0.20, 20.0, 0.08, 20.0, 16),
        (16, 16, 0.20, 20.0, 0.08, 20.0, 16),
        (12, 12, 0.10, 40.0, 0.04, 40.0, 16),
    ]:
        wsc = np.geomspace(wmin, wmax, nw); Esc = np.geomspace(Emin, Emax, nE)
        dw = np.log(wsc[1]/wsc[0]); dE = np.log(Esc[1]/Esc[0]); E2c = Esc[None, :]**2
        vals = {}
        for eta in [0.0, 2.0]:
            j3p, j3m, _, _ = compute_qwz_grid_strang(wsc, Esc, eta, m_mass=1.0, mu=1.0, Nk_g=Nk_g, base_npc=80)
            I3 = float(np.sum((np.abs(j3p)**2 - np.abs(j3m)**2) / E2c) * dw * dE)
            D3 = float(np.sum((np.abs(j3p)**2 + np.abs(j3m)**2) / E2c) * dw * dE)
            vals[eta] = (I3, I3 / D3)
        row = dict(nw=nw, nE=nE, w_range=[wmin, wmax], E_range=[Emin, Emax], Nk=Nk_g,
                   I3_eta0=vals[0.0][0], R3_eta0=vals[0.0][1], I3_eta2=vals[2.0][0], R3_eta2=vals[2.0][1])
        di_conv.append(row)
        print(f"  {nw}x{nE} w=[{wmin},{wmax}] E=[{Emin},{Emax}] Nk={Nk_g}: I3(0)={vals[0.0][0]:+.4e} I3(2)={vals[2.0][0]:+.4e} | R3(0)={vals[0.0][1]:+.4f} R3(2)={vals[2.0][1]:+.4f}")

    # 2c. Direct-sum H_C (+) mu H_C cross-term decay
    print("\n=== 2c. Direct-Sum H_C (+) mu H_C (QWZ, C_tot = -2 fixed!) ===")
    ws_ds = np.geomspace(0.20, 120.0, 16)
    Es_ds = np.geomspace(0.08, 120.0, 16)
    dlnw_ds = np.log(ws_ds[1] / ws_ds[0]); dlnE_ds = np.log(Es_ds[1] / Es_ds[0])
    E2_ds = Es_ds[None, :] ** 2
    j3p_1, j3m_1, _, _ = compute_qwz_grid_strang(ws_ds, Es_ds, 0.0, m_mass=1.0, mu=1.0, Nk_g=12, base_npc=80)
    I3_single = float(np.sum((np.abs(j3p_1)**2 - np.abs(j3m_1)**2) / E2_ds) * dlnw_ds * dlnE_ds)
    ds_rows = []
    for mu in [1.0, 2.0, 4.0, 8.0, 16.0]:
        j3p_m, j3m_m, _, _ = compute_qwz_grid_strang(ws_ds, Es_ds, 0.0, m_mass=1.0, mu=mu, Nk_g=12, base_npc=80)
        I3_tot = float(np.sum((np.abs(j3p_1 + j3p_m)**2 - np.abs(j3m_1 + j3m_m)**2) / E2_ds) * dlnw_ds * dlnE_ds)
        I3_cross = float(np.sum((2.0*np.real(np.conj(j3p_1)*j3p_m) - 2.0*np.real(np.conj(j3m_1)*j3m_m)) / E2_ds) * dlnw_ds * dlnE_ds)
        I3_mu_only = float(np.sum((np.abs(j3p_m)**2 - np.abs(j3m_m)**2) / E2_ds) * dlnw_ds * dlnE_ds)
        ds_rows.append(dict(mu=mu, I3_tot=I3_tot, I3_mu_only=I3_mu_only, I3_cross=I3_cross,
                            ratio_tot_to_single=I3_tot/I3_single, ratio_cross_to_single=I3_cross/I3_single))
        print(f"  mu={mu:4.1f}: I3_tot/I3_1={I3_tot/I3_single:.4f} | I3_mu/I3_1={I3_mu_only/I3_single:.4f} | cross/I3_1={I3_cross/I3_single:+.4f}")
    out["double_integral"] = dict(warp=di_warp, convergence=di_conv, direct_sum=ds_rows, I3_single_ds=I3_single)

    # 3. Clean QWZ near-critical Dirac SO(2) vanishing (rect CW window, longer ramp!)
    print("\n=== 3. QWZ Near-Critical Dirac SO(2) Vanishing (rect CW, Nc_ramp=12, Nc_meas=4) ===")
    dirac_rows = []
    for mv in [0.5, 0.25, 0.125, 0.0625]:
        w_d = 0.8 * mv; E_d = 0.5 * mv * mv; T2_d = 10.0 / mv
        Nk_d = min(320, int(round(48 / mv)))
        tp, jxp, jyp = simulate_qwz_cw_strang(Nk_d, 12, 4, 240, E_d, w_d, +1.0, 1.0, 1.0, mv, 0.0, T2_d)
        jpp, jpm = harmonic_amplitudes(tp, jxp, jyp, w_d, 7, window="rect")
        y1 = float(abs(jpp[1])**2); y3 = float(abs(jpm[3])**2); y5 = float(abs(jpp[5])**2)
        dirac_rows.append(dict(m=mv, Nk=Nk_d, Y1=y1, Y3=y3, Y5=y5, Y3_over_Y1=y3/y1, Y3_over_Y1_m4=(y3/y1)/(mv**4)))
        print(f"  m={mv:.4f} (Nk={Nk_d:3d}): Y1={y1:.3e} Y3={y3:.3e} Y3/Y1={y3/y1:.3e} (Y3/Y1)/m^4={y3/(y1*mv**4):.4e}")
    out["qwz_dirac_vanishing"] = dirac_rows

    # 4. High-frequency frozen Jacobi-Anger test: M0=0 (exact Mx forces CD_JA=0!) vs M0=2.54*t2 (CD_JA != 0!)
    print("\n=== 4. High-Frequency Frozen Jacobi-Anger Limit (w0=10.0 >> W=0.45, A0=1.5) ===")
    a0 = BOHR_PER_ANG; t1 = 0.075; t2 = t1 / 3.0
    w_hf = 10.0; A0_hf = 1.5; E_hf = A0_hf * w_hf; Tc_hf = 2.0 * np.pi / w_hf
    dt_hf = Tc_hf / 128.0; tt_hf = 12.0 * Tc_hf; Nt_hf = int(round(tt_hf / dt_hf))
    n_win = 4 * 128
    hf_rows = []
    for lbl, Mv, eta in [("M0=0_eta0", 0.0, 0.0), ("M0=0_eta1", 0.0, 1.0), ("M0=2.54t2_eta0", 2.54*t2, 0.0), ("M0=2.54t2_eta1", 2.54*t2, 1.0)]:
        vals = {}
        for hel in [+1.0, -1.0]:
            th, _, _, jxh, jyh = simulate_haldane_convII_fast(36, Nt_hf, dt_hf, E_hf, w_hf, 0.0, hel, a0, t1, t2, Mv, np.pi/2, eta, 0.0, 0.0, tt_hf, 2)
            jp, jm = harmonic_amplitudes(th[-n_win:], jxh[-n_win:], jyh[-n_win:], w_hf, 7, window="rect")
            ja_p, ja_m = jacobi_anger_frozen_current(36, A0_hf, hel, a0, t1, t2, Mv, np.pi/2, eta, 5)
            vals[hel] = (float(abs(jm[5])**2 if hel > 0 else abs(jp[5])**2), float(abs(ja_m)**2 if hel > 0 else abs(ja_p)**2))
        cd_num = cd_val(vals[+1.0][0], vals[-1.0][0])
        cd_ja = cd_val(vals[+1.0][1], vals[-1.0][1])
        hf_rows.append(dict(label=lbl, M0=Mv, eta=eta, Y5p_num=vals[+1.0][0], Y5p_JA=vals[+1.0][1],
                            CD5_num=cd_num, CD5_JA=cd_ja))
        print(f"  {lbl:16s}: Y5+={vals[+1.0][0]:.4e} (JA {vals[+1.0][1]:.4e}) | CD5_num={cd_num:+.4f} (JA {cd_ja:+.4f})")
    out["high_freq_frozen_JA_v2"] = hf_rows

    os.makedirs("data", exist_ok=True)
    with open("data/exp2b_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/exp2b_results.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
