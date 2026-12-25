"""
Experiment 3: Full convergence tables (Nk, dt, T2, pulse duration Nc, CW vs
Gaussian, unitary decomposition Nk/dt, QWZ Nk/n_per_cyc, double-integral
(Nw, NE) domain & resolution), running one resolution beyond relied-on values.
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
    BOHR_PER_ANG,
    simulate_haldane_convII_fast,
    simulate_haldane_unitary_decomp,
    simulate_qwz_cw,
    harmonic_amplitudes, cd_val,
)


def haldane_metrics(Nk, dt, T2, Nc_fwhm, t_total_cyc, M0, phi0, eta_warp,
                    a0=BOHR_PER_ANG, t1=0.075, t2=0.025, E0=0.0045, omega0=0.014, env_type=0):
    T_cyc = 2.0 * np.pi / omega0
    t_total = t_total_cyc * T_cyc
    Nt = int(round(t_total / dt))
    t, _, _, jxp, jyp = simulate_haldane_convII_fast(
        Nk, Nt, dt, E0, omega0, Nc_fwhm, +1.0, a0, t1, t2, M0, phi0, eta_warp, T2, 0.0, t_total, env_type
    )
    _, _, _, jxm, jym = simulate_haldane_convII_fast(
        Nk, Nt, dt, E0, omega0, Nc_fwhm, -1.0, a0, t1, t2, M0, phi0, eta_warp, T2, 0.0, t_total, env_type
    )
    if env_type == 2:
        n_win = int(round(6.0 * T_cyc / dt))
        t = t[-n_win:]; jxp = jxp[-n_win:]; jyp = jyp[-n_win:]; jxm = jxm[-n_win:]; jym = jym[-n_win:]
    jpp, jpm = harmonic_amplitudes(t, jxp, jyp, omega0, 15)
    jmp, jmm = harmonic_amplitudes(t, jxm, jym, omega0, 15)
    y1p, y1m = float(abs(jpp[1])**2), float(abs(jmm[1])**2)
    y5p, y5m = float(abs(jpm[5])**2), float(abs(jmp[5])**2)
    y7p, y7m = float(abs(jpp[7])**2), float(abs(jmm[7])**2)
    y11p, y11m = float(abs(jpm[11])**2), float(abs(jmp[11])**2)
    ytot_p = sum(abs(jpp[n])**2 + abs(jpm[n])**2 for n in range(2, 16))
    ytot_m = sum(abs(jmm[n])**2 + abs(jmp[n])**2 for n in range(2, 16))
    return dict(
        Nk=Nk, dt=dt, T2=T2, Nc=Nc_fwhm, t_total_cyc=t_total_cyc, env_type=env_type,
        CD1=cd_val(y1p, y1m), CD5=cd_val(y5p, y5m), CD7=cd_val(y7p, y7m),
        CD11=cd_val(y11p, y11m), sum_ge2=cd_val(ytot_p, ytot_m),
        Y5p=y5p, Y7p=y7p, Y11p=y11p,
    )


def main():
    t0 = time.time()
    out = {}
    t1 = 0.075; t2 = t1 / 3.0

    # 1. Haldane Nk convergence (M0=0, phi=pi/2, eta=0; relied-on Nk=64, extend to 160!)
    print("=== 1. Haldane Nk Convergence (M0=0, phi=pi/2, eta=0, dt=0.5, T2=220) ===")
    nk_rows = []
    for Nk in [24, 36, 48, 64, 96, 128, 160]:
        r = haldane_metrics(Nk, 0.5, 220.0, 14.0, 32.0, 0.0, np.pi / 2, 0.0)
        nk_rows.append(r)
        print(f"  Nk={Nk:3d}: CD1={r['CD1']:+.6f} CD5={r['CD5']:+.6f} CD7={r['CD7']:+.6f} CD11={r['CD11']:+.6f} sum={r['sum_ge2']:+.6f} Y5+={r['Y5p']:.6e}")
    out["haldane_Nk_M0_eta0"] = nk_rows

    # 2. Haldane dt convergence (M0=0, phi=pi/2, eta=0; relied-on dt=0.5, extend to 0.125!)
    print("\n=== 2. Haldane dt Convergence (M0=0, phi=pi/2, eta=0, Nk=48, T2=220) ===")
    dt_rows = []
    for dt in [2.0, 1.0, 0.5, 0.25, 0.125]:
        r = haldane_metrics(48, dt, 220.0, 14.0, 32.0, 0.0, np.pi / 2, 0.0)
        dt_rows.append(r)
        print(f"  dt={dt:.3f}: CD1={r['CD1']:+.6f} CD5={r['CD5']:+.6f} CD7={r['CD7']:+.6f} CD11={r['CD11']:+.6f} sum={r['sum_ge2']:+.6f} Y5+={r['Y5p']:.6e}")
    out["haldane_dt_M0_eta0"] = dt_rows

    # 3. Haldane T2 sensitivity (showing no-go holds across all T2 including unitary T2=inf!)
    print("\n=== 3. Haldane T2 Dependence (M0=0, phi=pi/2, eta=0 vs eta=2, Nk=48, dt=0.5) ===")
    t2_rows = []
    for T2 in [110.0, 220.0, 440.0, 880.0, 0.0]:
        r0 = haldane_metrics(48, 0.5, T2, 14.0, 32.0, 0.0, np.pi / 2, 0.0)
        r2 = haldane_metrics(48, 0.5, T2, 14.0, 32.0, 0.0, np.pi / 2, 2.0)
        t2_rows.append(dict(T2=T2, eta0=r0, eta2=r2))
        print(f"  T2={T2:5.1f}: eta0 CD5={r0['CD5']:+.4f} CD7={r0['CD7']:+.4f} sum={r0['sum_ge2']:+.4f} | eta2 CD5={r2['CD5']:+.4f} CD7={r2['CD7']:+.4f} sum={r2['sum_ge2']:+.4f}")
    out["haldane_T2_warp_comparison"] = t2_rows

    # 4. Pulse duration Nc and Gaussian vs CW comparison
    print("\n=== 4. Haldane Pulse Duration Nc & CW Comparison (M0=0, phi=pi/2, Nk=48, dt=0.5, T2=220) ===")
    nc_rows = []
    for Nc, tt_c, et in [(10.0, 26.0, 0), (14.0, 32.0, 0), (20.0, 42.0, 0), (0.0, 16.0, 2)]:
        r = haldane_metrics(48, 0.5, 220.0, Nc, tt_c, 0.0, np.pi / 2, 0.0, env_type=et)
        nc_rows.append(r)
        lbl = f"CW(16c)" if et == 2 else f"Gauss(Nc={int(Nc)})"
        print(f"  {lbl:14s}: CD5={r['CD5']:+.4f} CD7={r['CD7']:+.4f} CD11={r['CD11']:+.4f} sum={r['sum_ge2']:+.4f}")
    out["haldane_pulse_duration"] = nc_rows

    # 5. Exact decomposition convergence (dt and Nk)
    print("\n=== 5. Exact Decomposition Convergence (E0=0.015, w0=0.014, C=-1) ===")
    w0 = 0.014; Tc = 2.0 * np.pi / w0
    dec_rows = []
    for Nk_d, dt_d in [(24, 0.25), (48, 0.25), (96, 0.25), (144, 0.25)]:
        Nt_d = int(round(6.0 * Tc / dt_d))
        _, Ct, nerr, jex, jey, jtx, jty, jdx, jdy = simulate_haldane_unitary_decomp(
            Nk_d, Nt_d, dt_d, 0.015, w0, +1.0, BOHR_PER_ANG, t1, t2, 0.0, np.pi / 2, 0.0
        )
        rel_split = float(np.max(np.hypot(jex - (jtx + jdx), jey - (jty + jdy))) / np.max(np.hypot(jex, jey)))
        err_C = float(np.max(np.abs(Ct - Ct[0])))
        dec_rows.append(dict(Nk=Nk_d, dt=dt_d, C0=float(Ct[0]), max_err_C=err_C, max_norm_err=float(nerr), rel_err_split=rel_split))
        print(f"  Nk={Nk_d:3d}, dt={dt_d:.3f}: C0={Ct[0]:+.10f}, max|dC|={err_C:.3e}, max|(|s|-1)|={nerr:.3e}, rel_split={rel_split:.3e}")
    out["decomp_convergence"] = dec_rows

    # 6. QWZ convergence (Nk and n_per_cyc, m=1, eta=0, E0=0.35, w0=0.25, T2=20)
    print("\n=== 6. QWZ Convergence (m=1, E0=0.35, w0=0.25, T2=20, CW) ===")
    qwz_nk = []
    for Nk_q in [32, 48, 64, 96, 128]:
        tp, jxp, jyp = simulate_qwz_cw(Nk_q, 6, 4, 240, 0.35, 0.25, +1.0, 1.0, 1.0, 1.0, 0.0, 20.0)
        tm, jxm, jym = simulate_qwz_cw(Nk_q, 6, 4, 240, 0.35, 0.25, -1.0, 1.0, 1.0, 1.0, 0.0, 20.0)
        jpp, jpm = harmonic_amplitudes(tp, jxp, jyp, 0.25, 9)
        jmp, jmm = harmonic_amplitudes(tm, jxm, jym, 0.25, 9)
        row = dict(Nk=Nk_q, CD3=cd_val(abs(jpm[3])**2, abs(jmp[3])**2), CD5=cd_val(abs(jpp[5])**2, abs(jmm[5])**2),
                   CD7=cd_val(abs(jpm[7])**2, abs(jmp[7])**2), Y3p=float(abs(jpm[3])**2))
        qwz_nk.append(row)
        print(f"  Nk={Nk_q:3d}: CD3={row['CD3']:+.6f} CD5={row['CD5']:+.6f} CD7={row['CD7']:+.6f} Y3+={row['Y3p']:.6e}")
    qwz_dt = []
    for npc in [120, 240, 480, 960]:
        tp, jxp, jyp = simulate_qwz_cw(64, 6, 4, npc, 0.35, 0.25, +1.0, 1.0, 1.0, 1.0, 0.0, 20.0)
        tm, jxm, jym = simulate_qwz_cw(64, 6, 4, npc, 0.35, 0.25, -1.0, 1.0, 1.0, 1.0, 0.0, 20.0)
        jpp, jpm = harmonic_amplitudes(tp, jxp, jyp, 0.25, 9)
        jmp, jmm = harmonic_amplitudes(tm, jxm, jym, 0.25, 9)
        row = dict(n_per_cyc=npc, CD3=cd_val(abs(jpm[3])**2, abs(jmp[3])**2), CD5=cd_val(abs(jpp[5])**2, abs(jmm[5])**2),
                   CD7=cd_val(abs(jpm[7])**2, abs(jmp[7])**2), Y3p=float(abs(jpm[3])**2))
        qwz_dt.append(row)
        print(f"  npc={npc:3d}: CD3={row['CD3']:+.6f} CD5={row['CD5']:+.6f} CD7={row['CD7']:+.6f} Y3+={row['Y3p']:.6e}")
    out["qwz_convergence"] = dict(Nk=qwz_nk, n_per_cyc=qwz_dt)

    os.makedirs("data", exist_ok=True)
    with open("data/exp3_convergence.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/exp3_convergence.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
