#!/usr/bin/env python3
"""
Extended sensitivity and robustness checks for PC-008020:
  - Check A1: Equal-physical-temperature Emery FLEX trajectory T = 15.0 -> 5.5 meV at p = 0.26
  - Check A2: LaNiO2 U_d scan across the ARPES m*/m_DFT = 2-3 range at equal physical T = 9.363 meV,
              plus hartree_diff double-counting check at equal physical T
  - Check B1: 3D d-s FLEX coupling scan at U_d/t_d = 3.0 and 7.5 (x = 0.20, 0.26)
  - Check B2: Lower-temperature 3D d-s FLEX controls at beta*|t_d| = 30 (U_d/t_d = 4.5, x = 0.20, 0.26)
  - Check C:  Interacting 3D FLEX self-energy in the VUV-ARPES k_z-broadening simulation (x = 0.20)
  - Check D:  2x2 Ni4O8 ED two-hole binding energy Delta_B = E0(6) + E0(4) - 2*E0(5) vs. Delta_pd

Writes extended_checks.json in this folder.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 run_extended_checks.py [--jobs 2]
"""
import argparse
import json
import os
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from flex_engine import make_wn_pos, run_flex_generic
from ed_engine import solve_hubbard_ed, build_emery_2x2_hole_tmat
from run_all import (
    SUN2025_EV,
    T_SUN,
    _sun_3d_arrays,
    extract_luttinger_mdc,
    run_batch,
    run_3d_ds_flex_point,
    run_3d_ds_control_point,
    run_emery_flex_point,
)


def run_interacting_arpes_x020():
    """Evaluate 128^2x64 VUV-ARPES k_z-broadened MDC counts using interacting 3D FLEX Sigma_dd(k, w->0)."""
    Nxy, Nz, Nw, beta = 24, 12, 256, 20.0
    ed, es, v2, em, ep, wdm, wdp, d_form = _sun_3d_arrays(Nxy, Nz, scale_V=1.0, dEds=0.0)
    wn_pos = make_wn_pos(Nw, beta)

    def build(mu, Sig_pos):
        z = 1j * wn_pos[None, None, None, :] + mu
        inv_gs0 = z - es[..., None]
        denom0 = z - ed[..., None] - v2[..., None] / inv_gs0
        G0_dd, G_dd = 1.0 / denom0, 1.0 / (denom0 - Sig_pos)
        fm = 1.0 / (np.exp(np.clip(beta * (em - mu), -500, 500)) + 1.0)
        fp = 1.0 / (np.exp(np.clip(beta * (ep - mu), -500, 500)) + 1.0)
        nd0 = 2.0 * float(np.mean(fm * wdm + fp * wdp))
        ns0 = 2.0 * float(np.mean(fm * (1.0 - wdm) + fp * (1.0 - wdp)))
        dG = G_dd - G0_dd
        nd = nd0 + (4.0 / beta) * float(np.mean(np.sum(np.real(dG), axis=-1)))
        ns = ns0 + (4.0 / beta) * float(np.mean(np.sum(np.real((v2[..., None] / (inv_gs0 ** 2)) * dG), axis=-1)))
        return G_dd, nd + ns, dict(nd=nd, ns=ns)

    r = run_flex_generic(build, U=4.5, beta=beta, target_n_tot=0.80, d_form_k=d_form, k_shape=(Nxy, Nxy, Nz), Nw=Nw)
    mu_eV = r["mu"] * T_SUN
    im0 = np.imag(r["Sigma"][..., 0]) * T_SUN
    im1 = np.imag(r["Sigma"][..., 1]) * T_SUN
    im_zero = np.minimum(-0.005, 1.5 * im0 - 0.5 * im1)
    re0 = np.real(r["Sigma"][..., 0]) * T_SUN

    def periodic_pad(arr):
        a = np.concatenate([arr, arr[0:1, :, :]], axis=0)
        a = np.concatenate([a, a[:, 0:1, :]], axis=1)
        a = np.concatenate([a, a[:, :, 0:1]], axis=2)
        return a

    kxy_c = np.linspace(0.0, 2.0 * np.pi, Nxy + 1)
    kz_c = np.linspace(0.0, 2.0 * np.pi, Nz + 1)
    ire = RegularGridInterpolator((kxy_c, kxy_c, kz_c), periodic_pad(re0))
    iim = RegularGridInterpolator((kxy_c, kxy_c, kz_c), periodic_pad(im_zero))

    nxy, nz = 128, 64
    kxy = (np.arange(nxy) + 0.5) * (2.0 * np.pi / nxy)
    kz = (np.arange(nz) + 0.5) * (2.0 * np.pi / nz)
    KX, KY, KZ = np.meshgrid(kxy, kxy, kz, indexing="ij")
    pts = np.stack([KX, KY, KZ], axis=-1)
    re_f = ire(pts)
    im_f = iim(pts)

    cx, cy, cz = np.cos(KX), np.cos(KY), np.cos(KZ)
    c2x, c2y = np.cos(2.0 * KX), np.cos(2.0 * KY)
    p = SUN2025_EV
    ed_f = 2.0 * p["td100"] * (cx + cy) + 4.0 * p["td110"] * cx * cy + 2.0 * p["td200"] * (c2x + c2y)
    es_f = (
        p["Eds"]
        + 2.0 * p["ts100"] * (cx + cy) + 2.0 * p["ts001"] * cz
        + 4.0 * p["ts110"] * cx * cy + 4.0 * p["ts101"] * (cx + cy) * cz
        + 8.0 * p["ts111"] * cx * cy * cz
    )
    v2_f = ((2.0 * p["tds100"] * (cx - cy) + 2.0 * p["tds200"] * (c2x - c2y)) ** 2) * 2.0 * (1.0 + cz)

    z = mu_eV + 1j * 0.025
    G_int = 1.0 / (z - ed_f - (re_f + 1j * im_f) - v2_f / (z - es_f))
    Ad_int = -np.imag(G_int) / np.pi

    arpes_int = {}
    for kz0_f in [0.0, 0.5, 1.0]:
        kz0 = kz0_f * np.pi
        for lam_A in [4.0, 6.0]:
            dkz = 3.39 / lam_A
            dk = np.angle(np.exp(1j * (kz - kz0)))
            w_kz = (dkz / np.pi) / (dk ** 2 + dkz ** 2)
            for sh in [-2 * np.pi, 2 * np.pi]:
                w_kz += (dkz / np.pi) / ((dk + sh) ** 2 + dkz ** 2)
            w_kz /= w_kz.sum()
            arpes_int[f"kz0={kz0_f:.1f}pi_lam={lam_A:.0f}A"] = extract_luttinger_mdc(
                np.tensordot(Ad_int, w_kz, axes=([2], [0])), kxy
            )

    return dict(
        x=0.20,
        U_d_over_t_d=4.5,
        beta_t_d=20.0,
        gamma_AN_eV=float(-im_zero[Nxy // 2, 0, 0]),
        gamma_R_eV=float(-im_zero[Nxy // 2, 0, Nz // 2]),
        gamma_N_eV=float(-im_zero[Nxy // 4, Nxy // 4, 0]),
        arpes_interacting=arpes_int,
    )


def main():
    parser = argparse.ArgumentParser(description="Run extended sensitivity checks for PC-008020.")
    parser.add_argument("--jobs", type=int, default=1, help="Number of worker processes (default: 1).")
    args = parser.parse_args()
    jobs = max(1, int(args.jobs))
    t0 = time.time()

    here = os.path.dirname(os.path.abspath(__file__))
    summary = json.load(open(os.path.join(here, "summary_results.json")))
    T_cu = summary["mechanism_i"]["exact_T_eV"]["CaCuO2"]
    out = {}

    print(f"=== [A1] EQUAL-PHYSICAL-T EMERY TRAJECTORY AT p = 0.26 (jobs={jobs}) ===")
    t_grid = [(15.0, 512), (12.0, 512), (T_cu * 1e3, 512), (7.0, 1024), (5.5, 1024)]
    a1_tasks = []
    for T_meV, Nw in t_grid:
        if abs(T_meV - T_cu * 1e3) < 1e-6:
            continue
        T = T_meV * 1e-3
        a1_tasks.append((run_emery_flex_point, (2.69, 2.432, T, 0.26), dict(t_pd=1.20, t_pp=0.53, Nx=48, Nw=Nw)))
        a1_tasks.append((run_emery_flex_point, (4.39, 1.659, T, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=Nw)))
        a1_tasks.append((run_emery_flex_point, (4.39, 1.7019, T, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=Nw)))
    a1_res = run_batch(a1_tasks, jobs=jobs)
    a1_rows = []
    ptr = 0
    for T_meV, Nw in t_grid:
        if abs(T_meV - T_cu * 1e3) < 1e-6:
            rcu = summary["mechanism_i"]["bn2020_cacuo2"][4]
            rni_c = summary["mechanism_i"]["bn2020_lanio2_cal_eqT"][4]
            rni_m = summary["mechanism_i"]["bn2020_lanio2_cal_eqT_matched"][1]
        else:
            rcu, rni_c, rni_m = a1_res[ptr:ptr + 3]
            ptr += 3
        a1_rows.append(dict(
            T_meV=float(T_meV), Nw=Nw,
            cu=rcu, ni_cal=rni_c, ni_eqT_matched=rni_m,
            pct_cal=(rni_c["lam_d"] / rcu["lam_d"] - 1.0) * 100.0,
            pct_eqT_matched=(rni_m["lam_d"] / rcu["lam_d"] - 1.0) * 100.0,
        ))
    out["emery_eqT_trajectory_p026"] = a1_rows

    print("=== [A2] LaNiO2 U_d SCAN AND hartree_diff CHECK AT EQUAL PHYSICAL T = 9.363 meV ===")
    U_list = [1.50, 1.659, 1.7019, 1.85, 2.00, 2.20, 2.432]
    a2_tasks = []
    for U in U_list:
        if U not in (1.659, 1.7019, 2.432):
            a2_tasks.append((run_emery_flex_point, (4.39, U, T_cu, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512)))
        a2_tasks.append((run_emery_flex_point, (4.39, U, T_cu, 0.20), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512)))
    # Plus hartree_diff check at equal physical T = T_cu, p = 0.26
    a2_tasks.append((run_emery_flex_point, (4.39, 1.659, T_cu, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512, dc_mode="hartree_diff")))
    a2_tasks.append((run_emery_flex_point, (4.39, 2.432, T_cu, 0.26), dict(t_pd=1.23, t_pp=0.59, Nx=48, Nw=512, dc_mode="hartree_diff")))
    a2_res = run_batch(a2_tasks, jobs=jobs)

    lam_cu_26 = summary["mechanism_i"]["bn2020_cacuo2"][4]["lam_d"]
    reused_26 = {
        1.659: summary["mechanism_i"]["bn2020_lanio2_cal_eqT"][4],
        1.7019: summary["mechanism_i"]["bn2020_lanio2_cal_eqT_matched"][1],
        2.432: summary["mechanism_i"]["bn2020_lanio2_sameU_eqT"][4],
    }
    a2_rows = []
    ptr = 0
    for U in U_list:
        if U in reused_26:
            r26 = reused_26[U]
        else:
            r26 = a2_res[ptr]
            ptr += 1
        r20 = a2_res[ptr]
        ptr += 1
        a2_rows.append(dict(
            U_d=U, p026=r26, p020=r20,
            pct_vs_cu_p026=(r26["lam_d"] / lam_cu_26 - 1.0) * 100.0,
        ))
    cu_hd = summary["mechanism_i"]["dc_check_p026"]["cu_hdiff"]
    ni_cal_hd, ni_sU_hd = a2_res[ptr], a2_res[ptr + 1]
    out["emery_Ud_scan_eqT"] = a2_rows
    out["emery_dc_check_eqT_p026"] = dict(
        cu_hdiff=cu_hd,
        ni_cal_eqT_hdiff=ni_cal_hd,
        ni_sameU_eqT_hdiff=ni_sU_hd,
        pct_cal=(ni_cal_hd["lam_d"] / cu_hd["lam_d"] - 1.0) * 100.0,
        pct_sameU=(ni_sU_hd["lam_d"] / cu_hd["lam_d"] - 1.0) * 100.0,
    )

    print("=== [B1 & B2] 3D d-s FLEX U_d = 3.0, 7.5 SCAN AND LOWER-T beta = 30 CONTROLS ===")
    b1_pairs = [(3.0, 0.20), (3.0, 0.26), (7.5, 0.20), (7.5, 0.26)]
    b1_tasks = []
    for U, x in b1_pairs:
        b1_tasks.append((run_3d_ds_flex_point, (U, 20.0, x), dict(Nxy=24, Nz=12, Nw=256, scale_V=1.0)))
        b1_tasks.append((run_3d_ds_flex_point, (U, 20.0, x), dict(Nxy=24, Nz=12, Nw=256, scale_V=0.0)))
        b1_tasks.append((run_3d_ds_control_point, (U, 20.0, x), dict(mode="alpha_branch", Nxy=24, Nz=12, Nw=256)))
        b1_tasks.append((run_3d_ds_control_point, (U, 20.0, x), dict(mode="lower_band", Nxy=24, Nz=12, Nw=256)))
    b2_xs = [0.20, 0.26]
    for x in b2_xs:
        b1_tasks.append((run_3d_ds_flex_point, (4.5, 30.0, x), dict(Nxy=24, Nz=12, Nw=512, scale_V=1.0)))
        b1_tasks.append((run_3d_ds_flex_point, (4.5, 30.0, x), dict(Nxy=24, Nz=12, Nw=512, scale_V=0.0)))
        b1_tasks.append((run_3d_ds_control_point, (4.5, 30.0, x), dict(mode="alpha_branch", Nxy=24, Nz=12, Nw=512)))
        b1_tasks.append((run_3d_ds_control_point, (4.5, 30.0, x), dict(mode="lower_band", Nxy=24, Nz=12, Nw=512)))
    b_res = run_batch(b1_tasks, jobs=jobs)

    # Interacting-alpha-filling controls for B1 and B2
    b_int_tasks = []
    for i, (U, x) in enumerate(b1_pairs):
        ne_a_int = b_res[4 * i]["ne_a_lutt"]
        b_int_tasks.append((run_3d_ds_control_point, (U, 20.0, x), dict(mode="alpha_branch", Nxy=24, Nz=12, Nw=256, target_n=ne_a_int)))
        b_int_tasks.append((run_3d_ds_control_point, (U, 20.0, x), dict(mode="no_beta", Nxy=24, Nz=12, Nw=256, target_n=ne_a_int)))
    for i, x in enumerate(b2_xs):
        ne_a_int = b_res[16 + 4 * i]["ne_a_lutt"]
        b_int_tasks.append((run_3d_ds_control_point, (4.5, 30.0, x), dict(mode="alpha_branch", Nxy=24, Nz=12, Nw=512, target_n=ne_a_int)))
    b_int_res = run_batch(b_int_tasks, jobs=jobs)

    out["ds3d_Ud_scan"] = [
        dict(
            U_d=U, x=x,
            v1=b_res[4 * i], v0=b_res[4 * i + 1],
            alpha_branch=b_res[4 * i + 2], lower_band=b_res[4 * i + 3],
            alpha_branch_int=b_int_res[2 * i], no_beta_int=b_int_res[2 * i + 1],
        )
        for i, (U, x) in enumerate(b1_pairs)
    ]
    out["ds3d_beta30"] = [
        dict(
            U_d=4.5, beta=30.0, x=x,
            v1=b_res[16 + 4 * i], v0=b_res[16 + 4 * i + 1],
            alpha_branch=b_res[16 + 4 * i + 2], lower_band=b_res[16 + 4 * i + 3],
            alpha_branch_int=b_int_res[8 + i],
        )
        for i, x in enumerate(b2_xs)
    ]

    print("=== [C] INTERACTING FLEX SELF-ENERGY IN VUV-ARPES SIMULATION (x = 0.20) ===")
    out["arpes_interacting_flex_x020"] = run_interacting_arpes_x020()

    print("=== [D] 2x2 Ni4O8 ED TWO-HOLE BINDING ENERGY Delta_B(Delta_pd) ===")
    ed_bind = {}
    for U_p, V_pd, tag in [(0.0, 0.0, "Up0_Vpd0"), (3.0, 1.0, "Up3_Vpd1")]:
        U_v = np.array([8.0] * 4 + [U_p] * 8)
        V_p = []
        if V_pd > 0:
            for x in range(2):
                for y in range(2):
                    d = x + 2 * y
                    for ox in [4 + x + 2 * y, 4 + ((x - 1) % 2) + 2 * y]:
                        V_p.append((d, ox, V_pd))
                    for oy in [8 + x + 2 * y, 8 + x + 2 * ((y - 1) % 2)]:
                        V_p.append((d, oy, V_pd))
        rows = []
        for Dpd in [2.7, 3.5, 4.4, 5.5, 7.0, 9.0]:
            H = build_emery_2x2_hole_tmat(Dpd, 1.3, 0.6)
            e4 = solve_hubbard_ed(H, U_v, V_p, 2, 2)["E0"]
            e5 = solve_hubbard_ed(H, U_v, V_p, 3, 2)["E0"]
            e6 = solve_hubbard_ed(H, U_v, V_p, 3, 3)["E0"]
            rows.append(dict(Dpd=Dpd, E4=e4, E5=e5, E6=e6, Delta_B=e6 + e4 - 2.0 * e5))
        ed_bind[tag] = rows
    out["ed_ni4o8_binding_energy"] = ed_bind

    out["runtime_sec"] = time.time() - t0
    out["jobs_used"] = jobs
    out_path = os.path.join(here, "extended_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} in {out['runtime_sec']:.1f}s.")


if __name__ == "__main__":
    main()
