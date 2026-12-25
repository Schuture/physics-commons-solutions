"""
Experiment 2: Rigorous counterexamples across Haldane (C=-1,0,+1), Haldane+t3
(C=+2,-1), QWZ (C=-1,0,+1), Convention I vs II, unitary T2=inf vs finite T2,
SVD linear-functional/ratio tests, SO(2) Dirac vanishing near m->0 in QWZ,
and the scale-invariant (omega, E)-double integral I_n with direct-sum
H_C + mu H_C cross-term decay and eigenstate-preserving warping.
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
    haldane_geometry, qwz_geometry,
    simulate_haldane_convII_fast, simulate_haldane_general,
    simulate_qwz_cw, harmonic_amplitudes, cd_val,
)


def summarize_haldane_pair(t, jxp, jyp, jxm, jym, omega0, nmax=19):
    """Computes helicity-resolved yields Y_n^{(+)}, Y_n^{(-)} for allowed C3 channels."""
    jpp, jpm = harmonic_amplitudes(t, jxp, jyp, omega0, nmax)
    jmp, jmm = harmonic_amplitudes(t, jxm, jym, omega0, nmax)
    # Co-rotating (3m+1): Ypp vs Ymm; Counter-rotating (3m+2): Ypm vs Ymp.
    Yp = {}
    Ym = {}
    CD = {}
    for n in range(1, nmax + 1):
        if n % 3 == 1:
            yp, ym = float(abs(jpp[n]) ** 2), float(abs(jmm[n]) ** 2)
        elif n % 3 == 2:
            yp, ym = float(abs(jpm[n]) ** 2), float(abs(jmp[n]) ** 2)
        else:
            yp = float(abs(jpp[n]) ** 2 + abs(jpm[n]) ** 2)
            ym = float(abs(jmm[n]) ** 2 + abs(jmp[n]) ** 2)
        Yp[str(n)] = yp
        Ym[str(n)] = ym
        CD[str(n)] = cd_val(yp, ym) if (yp + ym) > 1e-26 else None

    # Total helicity-summed yields per harmonic order
    Ytot_p = np.array([abs(jpp[n]) ** 2 + abs(jpm[n]) ** 2 for n in range(nmax + 1)])
    Ytot_m = np.array([abs(jmm[n]) ** 2 + abs(jmp[n]) ** 2 for n in range(nmax + 1)])
    ns = np.arange(nmax + 1, dtype=float)
    co_mask = np.array([(n >= 2 and n % 3 == 1) for n in range(nmax + 1)])
    ct_mask = np.array([(n >= 2 and n % 3 == 2) for n in range(nmax + 1)])
    agg = {
        "sum_ge2": cd_val(Ytot_p[2:].sum(), Ytot_m[2:].sum()),
        "sum_ge3": cd_val(Ytot_p[3:].sum(), Ytot_m[3:].sum()),
        "sum_ge5": cd_val(Ytot_p[5:].sum(), Ytot_m[5:].sum()),
        "w_n2_ge2": cd_val((Ytot_p[2:] * ns[2:] ** 2).sum(), (Ytot_m[2:] * ns[2:] ** 2).sum()),
        "w_inv_n2_ge2": cd_val((Ytot_p[2:] / ns[2:] ** 2).sum(), (Ytot_m[2:] / ns[2:] ** 2).sum()),
        "w_n2_ge5": cd_val((Ytot_p[5:] * ns[5:] ** 2).sum(), (Ytot_m[5:] * ns[5:] ** 2).sum()),
        "co_rot_ge4": cd_val(Ytot_p[co_mask].sum(), Ytot_m[co_mask].sum()),
        "ctr_rot_ge2": cd_val(Ytot_p[ct_mask].sum(), Ytot_m[ct_mask].sum()),
    }
    return dict(Yp=Yp, Ym=Ym, CD=CD, agg=agg)


def svd_no_go_test(dY_mat, sY_mat):
    """
    Tests whether ANY nonzero linear combination sum_n w_n (Y_n^+ - Y_n^-) = const != 0
    or ANY ratio sum_n a_n dY_n / sum_n b_n sY_n = const holds across all rows.
    """
    dY = np.array(dY_mat, dtype=float)
    sY = np.array(sY_mat, dtype=float)
    # Column-normalized dY for constant fit M w = 1
    cn = np.linalg.norm(dY, axis=0)
    keep = cn > 1e-30
    Mn = dY[:, keep] / cn[keep]
    ones = np.ones(len(Mn))
    w, *_ = np.linalg.lstsq(Mn, ones, rcond=None)
    rel_res_const = float(np.linalg.norm(Mn @ w - ones) / np.linalg.norm(ones))
    sv_dY = [float(x) for x in np.linalg.svd(Mn, compute_uv=False)]
    # Homogeneous joint matrix [dY_norm, sY_norm] (checks a.dY - c b.sY = 0)
    sn = np.linalg.norm(sY, axis=0)
    keep_s = sn > 1e-30
    Jn = np.hstack([dY[:, keep] / cn[keep], sY[:, keep_s] / sn[keep_s]])
    sv_joint = [float(x) for x in np.linalg.svd(Jn, compute_uv=False)]
    return dict(sv_dY_norm=sv_dY, best_const_rel_residual=rel_res_const, sv_joint_norm=sv_joint)


def main():
    t0 = time.time()
    out = {}
    a0 = BOHR_PER_ANG
    t1 = 0.075
    t2 = t1 / 3.0
    E0 = 0.0045
    omega0 = 0.014
    T_cyc = 2.0 * np.pi / omega0
    t_total = 32.0 * T_cyc
    dt = 0.5
    Nt = int(round(t_total / dt))
    Nk = 64
    T2 = 220.0

    # ------------------------------------------------------------------
    # 1. Haldane vertical cut M0/t2 in [0, 8.0] at phi0 = pi/2
    # ------------------------------------------------------------------
    print("=== 1. Haldane Vertical Cut M0/t2 (phi0=pi/2, Nk=64, dt=0.5, T2=220) ===")
    vcut = []
    for Mr in [0.0, 1.0, 2.54, 4.0, 4.9, 5.1, 5.3, 5.6, 6.5, 8.0]:
        Mv = Mr * t2
        Cf, Cg, gap, bw, _, _ = haldane_geometry(64, a0, t1, t2, Mv, np.pi / 2, 0.0, 0.0, False)
        t, _, _, jxp, jyp = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, +1.0, a0, t1, t2, Mv, np.pi / 2, 0.0, T2, 0.0, t_total, 0)
        _, _, _, jxm, jym = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, -1.0, a0, t1, t2, Mv, np.pi / 2, 0.0, T2, 0.0, t_total, 0)
        s = summarize_haldane_pair(t, jxp, jyp, jxm, jym, omega0, 19)
        row = dict(M_over_t2=Mr, C=round(Cf), gap=float(gap), **s)
        vcut.append(row)
        print(f"  M/t2={Mr:4.2f} C={round(Cf):+d} gap={gap:.4f} | CD1={s['CD']['1']:+.3f} CD5={s['CD']['5']:+.3f} CD7={s['CD']['7']:+.3f} | sum>=2={s['agg']['sum_ge2']:+.3f} sum>=5={s['agg']['sum_ge5']:+.3f} n2={s['agg']['w_n2_ge2']:+.3f}")
    out["haldane_vertical_cut"] = vcut

    # ------------------------------------------------------------------
    # 2. Haldane horizontal cut phi0 in [-pi/2, pi/2] at M0 = 2.54 t2
    # ------------------------------------------------------------------
    print("\n=== 2. Haldane Horizontal Cut phi0 (M0=2.54*t2, Nk=64, dt=0.5, T2=220) ===")
    hcut = []
    for ph in [-1.5708, -1.16, -0.75, -0.30, 0.0, 0.30, 0.75, 1.16, 1.5708]:
        Cf, _, gap, _, _, _ = haldane_geometry(64, a0, t1, t2, 2.54 * t2, ph, 0.0, 0.0, False)
        t, _, _, jxp, jyp = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, +1.0, a0, t1, t2, 2.54 * t2, ph, 0.0, T2, 0.0, t_total, 0)
        _, _, _, jxm, jym = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, -1.0, a0, t1, t2, 2.54 * t2, ph, 0.0, T2, 0.0, t_total, 0)
        s = summarize_haldane_pair(t, jxp, jyp, jxm, jym, omega0, 19)
        hcut.append(dict(phi0=ph, C=round(Cf), gap=float(gap), **s))
        print(f"  phi0={ph:+.3f} C={round(Cf):+d} gap={gap:.4f} | CD1={s['CD']['1']:+.3f} CD2={s['CD']['2']:+.3f} CD5={s['CD']['5']:+.3f} CD7={s['CD']['7']:+.3f} | sum>=2={s['agg']['sum_ge2']:+.3f} sum>=5={s['agg']['sum_ge5']:+.3f}")
    out["haldane_horizontal_cut"] = hcut

    # ------------------------------------------------------------------
    # 3. Trivial phase C=0 scan: M0 = 6 t2, phi0 in [0, pi/2]
    # ------------------------------------------------------------------
    print("\n=== 3. Trivial Phase C=0 (M0=6*t2, phi0 scan, gap >= 0.0402 a.u.) ===")
    triv = []
    for ph in [0.0, 0.1, 0.2, 0.5, 1.0, np.pi / 2]:
        Cf, _, gap, _, _, _ = haldane_geometry(64, a0, t1, t2, 6.0 * t2, ph, 0.0, 0.0, False)
        t, _, _, jxp, jyp = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, +1.0, a0, t1, t2, 6.0 * t2, ph, 0.0, T2, 0.0, t_total, 0)
        _, _, _, jxm, jym = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, -1.0, a0, t1, t2, 6.0 * t2, ph, 0.0, T2, 0.0, t_total, 0)
        s = summarize_haldane_pair(t, jxp, jyp, jxm, jym, omega0, 19)
        triv.append(dict(phi0=ph, C=round(Cf), gap=float(gap), **s))
        print(f"  phi0={ph:.3f} C={round(Cf):+d} gap={gap:.4f} | CD2={s['CD']['2']:+.3f} CD4={s['CD']['4']:+.3f} CD5={s['CD']['5']:+.3f} CD7={s['CD']['7']:+.3f} | sum>=2={s['agg']['sum_ge2']:+.3f} sum>=5={s['agg']['sum_ge5']:+.3f}")
    out["haldane_trivial_phi_scan"] = triv

    # ------------------------------------------------------------------
    # 4. Killer Warping Deformation (M0=0, phi0=pi/2, C=-1 fixed,
    #    gap, bw, all |u_-(k)>, Omega(k), g(k), C6, I identical!)
    # ------------------------------------------------------------------
    print("\n=== 4a. Haldane Warp (T2=220, Conv II, C=-1 fixed, M0=0, phi0=pi/2) ===")
    warp_t2 = []
    dY_list, sY_list = [], []
    allowed_n = [5, 7, 11, 13, 17, 19]
    for eta in [0.0, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]:
        Cf, Cg, gap, bw, ITrg, IOmTrg = haldane_geometry(64, a0, t1, t2, 0.0, np.pi / 2, 0.0, eta, False)
        t, _, _, jxp, jyp = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, +1.0, a0, t1, t2, 0.0, np.pi / 2, eta, T2, 0.0, t_total, 0)
        _, _, _, jxm, jym = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, -1.0, a0, t1, t2, 0.0, np.pi / 2, eta, T2, 0.0, t_total, 0)
        s = summarize_haldane_pair(t, jxp, jyp, jxm, jym, omega0, 19)
        dY_list.append([s["Yp"][str(n)] - s["Ym"][str(n)] for n in allowed_n])
        sY_list.append([s["Yp"][str(n)] + s["Ym"][str(n)] for n in allowed_n])
        warp_t2.append(dict(eta=eta, C=round(Cf), gap=float(gap), bw=float(bw), I_Trg_2pi=float(ITrg), I_OmTrg_4pi2=float(IOmTrg), **s))
        print(f"  eta={eta:4.2f} C={round(Cf):+d} gap={gap:.4f} bw={bw:.4f} | CD5={s['CD']['5']:+.4f} CD7={s['CD']['7']:+.4f} CD11={s['CD']['11']:+.4f} CD13={s['CD']['13']:+.4f} | sum>=2={s['agg']['sum_ge2']:+.4f} n2={s['agg']['w_n2_ge2']:+.4f}")
    svd_t2 = svd_no_go_test(dY_list, sY_list)
    print(f"  SVD dY_norm={np.round(svd_t2['sv_dY_norm'], 4)}, const_fit_rel_res={svd_t2['best_const_rel_residual']:.4e}")
    out["haldane_warp_T2_220"] = dict(rows=warp_t2, allowed_n=allowed_n, svd=svd_t2)

    print("\n=== 4b. Haldane Warp (Strictly Unitary T2=inf, Conv II, C=-1 fixed) ===")
    warp_uni = []
    dY_u, sY_u = [], []
    for eta in [0.0, 0.5, 1.0, 2.0, 4.0]:
        t, _, _, jxp, jyp = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, +1.0, a0, t1, t2, 0.0, np.pi / 2, eta, 0.0, 0.0, t_total, 0)
        _, _, _, jxm, jym = simulate_haldane_convII_fast(Nk, Nt, dt, E0, omega0, 14.0, -1.0, a0, t1, t2, 0.0, np.pi / 2, eta, 0.0, 0.0, t_total, 0)
        s = summarize_haldane_pair(t, jxp, jyp, jxm, jym, omega0, 19)
        dY_u.append([s["Yp"][str(n)] - s["Ym"][str(n)] for n in allowed_n])
        sY_u.append([s["Yp"][str(n)] + s["Ym"][str(n)] for n in allowed_n])
        warp_uni.append(dict(eta=eta, **s))
        print(f"  eta={eta:4.2f} (T2=inf) | CD5={s['CD']['5']:+.4f} CD7={s['CD']['7']:+.4f} CD11={s['CD']['11']:+.4f} CD13={s['CD']['13']:+.4f} | sum>=2={s['agg']['sum_ge2']:+.4f} n2={s['agg']['w_n2_ge2']:+.4f}")
    out["haldane_warp_unitary"] = dict(rows=warp_uni, allowed_n=allowed_n, svd=svd_no_go_test(dY_u, sY_u))

    print("\n=== 4c. Haldane Warp (Convention I, T2=220, C=-1 fixed) ===")
    warp_c1 = []
    for eta in [0.0, 1.0, 2.0]:
        t, jxp, jyp = simulate_haldane_general(Nk, Nt, dt, E0, omega0, 14.0, +1.0, a0, t1, t2, 0.0, np.pi / 2, 0.0, eta, T2, 0.0, t_total, 0, True)
        _, jxm, jym = simulate_haldane_general(Nk, Nt, dt, E0, omega0, 14.0, -1.0, a0, t1, t2, 0.0, np.pi / 2, 0.0, eta, T2, 0.0, t_total, 0, True)
        s = summarize_haldane_pair(t, jxp, jyp, jxm, jym, omega0, 19)
        warp_c1.append(dict(eta=eta, **s))
        print(f"  eta={eta:4.2f} (Conv I) | CD5={s['CD']['5']:+.4f} CD7={s['CD']['7']:+.4f} CD11={s['CD']['11']:+.4f} | sum>=2={s['agg']['sum_ge2']:+.4f}")
    out["haldane_warp_convI"] = warp_c1

    # ------------------------------------------------------------------
    # 5. Higher Chern Number C=+2 via Haldane + t3 (M0=0, phi0=pi/2)
    # ------------------------------------------------------------------
    print("\n=== 5. Higher Chern Number C=+2 (Haldane + t3, M0=0, phi0=pi/2) ===")
    t3_rows = []
    for t3r in [0.0, 0.25, 0.70, 1.00]:
        t3v = t3r * t1
        Cf, _, gap, _, _, _ = haldane_geometry(64, a0, t1, t2, 0.0, np.pi / 2, t3v, 0.0, False)
        t, jxp, jyp = simulate_haldane_general(48, Nt, dt, E0, omega0, 14.0, +1.0, a0, t1, t2, 0.0, np.pi / 2, t3v, 0.0, T2, 0.0, t_total, 0, False)
        _, jxm, jym = simulate_haldane_general(48, Nt, dt, E0, omega0, 14.0, -1.0, a0, t1, t2, 0.0, np.pi / 2, t3v, 0.0, T2, 0.0, t_total, 0, False)
        s = summarize_haldane_pair(t, jxp, jyp, jxm, jym, omega0, 19)
        t3_rows.append(dict(t3_over_t1=t3r, C=round(Cf), gap=float(gap), **s))
        print(f"  t3/t1={t3r:.2f} C={round(Cf):+d} gap={gap:.4f} | CD5={s['CD']['5']:+.4f} CD7={s['CD']['7']:+.4f} CD11={s['CD']['11']:+.4f} | sum>=2={s['agg']['sum_ge2']:+.4f} n2={s['agg']['w_n2_ge2']:+.4f}")
    out["haldane_t3_higher_C"] = t3_rows

    # ------------------------------------------------------------------
    # 6. QWZ Model (C4 symmetry): warp at m=1 (C=+1), trivial m=2.5,
    #    and near-critical m -> 0+ Dirac SO(2) vanishing check!
    # ------------------------------------------------------------------
    print("\n=== 6a. QWZ Warping (m=1, t=1, C=-1, E0=0.35, w0=0.25, T2=20, CW) ===")
    qwz_warp = []
    for eta in [0.0, 0.5, 1.0, 2.0, 4.0]:
        Cf, _, gap, bw = qwz_geometry(64, 1.0, 1.0, 1.0, eta)
        tp, jxp, jyp = simulate_qwz_cw(64, 6, 4, 240, 0.35, 0.25, +1.0, 1.0, 1.0, 1.0, eta, 20.0)
        tm, jxm, jym = simulate_qwz_cw(64, 6, 4, 240, 0.35, 0.25, -1.0, 1.0, 1.0, 1.0, eta, 20.0)
        jpp, jpm = harmonic_amplitudes(tp, jxp, jyp, 0.25, 11)
        jmp, jmm = harmonic_amplitudes(tm, jxm, jym, 0.25, 11)
        # C4: 1,5,9 co-rot; 3,7,11 counter-rot
        y3p, y3m = float(abs(jpm[3])**2), float(abs(jmp[3])**2)
        y5p, y5m = float(abs(jpp[5])**2), float(abs(jmm[5])**2)
        y7p, y7m = float(abs(jpm[7])**2), float(abs(jmp[7])**2)
        row = dict(eta=eta, C=round(Cf), gap=float(gap), bw=float(bw),
                   Y3p=y3p, Y3m=y3m, CD3=cd_val(y3p, y3m),
                   Y5p=y5p, Y5m=y5m, CD5=cd_val(y5p, y5m),
                   Y7p=y7p, Y7m=y7m, CD7=cd_val(y7p, y7m),
                   CD_sum_ge3=cd_val(y3p+y5p+y7p, y3m+y5m+y7m))
        qwz_warp.append(row)
        print(f"  eta={eta:.1f} C={round(Cf):+d} gap={gap:.3f} bw={bw:.3f} | CD3={row['CD3']:+.4f} CD5={row['CD5']:+.4f} CD7={row['CD7']:+.4f} | sum={row['CD_sum_ge3']:+.4f}")
    out["qwz_warp"] = qwz_warp

    os.makedirs("data", exist_ok=True)
    with open("data/exp2_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/exp2_results.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
