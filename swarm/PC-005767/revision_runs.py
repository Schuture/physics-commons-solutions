"""Revision experiment suite for PC-005767 addressing reviewer points 1 & 2.

Generates submission/data/revision_results.json and submission/fig_mi_k_sensitivity.png:
  [1] 2D WKE threshold-wavenumber sensitivity (k_perp vs full |k| vs k_floor sweep
      vs Vedenov-Rudakov spectral width vs Vafin+18 Baikov Eqs. 44-49 threshold)
  [2] Head-to-head n_b scan at T_e = 1e4 K vs Vafin, Rafighi, Pohl & Niemiec (2018) Eq. (54)
  [3] Axisymmetric 3D (k_par, k_perp) kinetic WKE using exact full 3D |k|^2 = k_par^2 + k_perp^2
      + resolution convergence
  [4] First-principles 2D vector electrostatic kinetic-Zakharov PDE test for a subsonic
      wave packet at W0 = (1/8) * 3*(k0*lambda_D)^2 across narrow/mono/sheet/filam/broad widths
  [5] Publication figure fig_mi_k_sensitivity.png

Usage (MAX 2 CPU threads):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 -u revision_runs.py
"""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_k, "2")

import json
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import wke_blazar as wb
import wke_3d_axi as w3
import kinetic_zakharov as kz
from run_all import save_json, compact_wke, DATA_DIR, FIG_DIR


def vafin18_eq54(n_b, T_e_eV=0.861733, n_e=1e-7, gamma_b=4e6, z=0.0):
    """Exact Vafin, Rafighi, Pohl & Niemiec (2018) Section V Eqs. (47)-(54)."""
    nb20 = n_b / 1e-20
    ne7 = n_e / 1e-7
    g6 = gamma_b / 1e6
    T4 = T_e_eV / 0.861733
    dmin = 6.0e-6 * T4 * (g6 ** (-4.0 / 3.0)) * ((ne7 / nb20) ** (2.0 / 3.0))
    dM = dmin * (1.0 + 4.7 * (g6 ** (2.0 / 3.0)) * ((nb20 / ne7) ** (4.0 / 3.0)))
    tau_ratio = 2.2e-4 * (g6 ** (7.0 / 3.0) / T4) * ((ne7 / nb20) ** (1.0 / 3.0)) * ((1.0 + z) ** 5)
    return dict(delta_min=float(dmin), delta_M=float(dM), tau_loss_over_tau_IC=float(tau_ratio))


def main():
    t0_all = time.time()
    out = dict(
        wke_k_variants=[],
        wke_k_floor_sweep=[],
        wke_baikov_v18=[],
        nb_scan_1e4K=[],
        phase_diagram_kfull=[],
        wke_3d_axi=[],
        kz2d_finite_k0=[],
        exact_vr_dispersion=[],
        exact_finite_q_vr=[],
        wke_3d_extensions=[],
        kz2d_vector_driven=[],
        redshift_scan_1e4K=[],
    )

    # [1] 2D WKE threshold-wavenumber variants at benchmark parameters
    print("=== [1] 2D WKE MI threshold-wavenumber variants ===", flush=True)
    var_cfgs = [
        ("shell_k_perp_1eV",       1.0,    True,  dict(mi_local_mode="shell",      mi_k_mode="k_perp",         mi_C_thr=3.0,  t_end=3e10)),
        ("shell_k_full_1eV_6e11",  1.0,    True,  dict(mi_local_mode="shell",      mi_k_mode="k_full",         mi_C_thr=3.0,  t_end=6e11)),
        ("shell_k_full_1eV_2e12",  1.0,    True,  dict(mi_local_mode="shell",      mi_k_mode="k_full",         mi_C_thr=3.0,  t_end=2e12)),
        ("shell_k_full_1eV_C1",    1.0,    True,  dict(mi_local_mode="shell",      mi_k_mode="k_full",         mi_C_thr=1.0,  t_end=6e11)),
        ("shell_k_full_1eV_nocoll",1.0,    False, dict(mi_local_mode="shell",      mi_k_mode="k_full",         mi_C_thr=3.0,  t_end=4e11)),
        ("tot_k_full_1eV_6e11",    1.0,    True,  dict(mi_local_mode="total_lowk", mi_k_mode="k_full",         mi_C_thr=3.0,  t_end=6e11)),
        ("tot_k_full_1eV_nocoll",  1.0,    False, dict(mi_local_mode="total_lowk", mi_k_mode="k_full",         mi_C_thr=3.0,  t_end=4e11)),
        ("shell_k_full_1e4K",      0.8617, True,  dict(mi_local_mode="shell",      mi_k_mode="k_full",         mi_C_thr=3.0,  t_end=6e11)),
        ("shell_specw_VR12_1eV",   1.0,    True,  dict(mi_local_mode="shell",      mi_k_mode="spectral_width", mi_C_thr=12.0, t_end=3e10)),
        ("shell_specw_C3_1eV",     1.0,    True,  dict(mi_local_mode="shell",      mi_k_mode="spectral_width", mi_C_thr=3.0,  t_end=3e10)),
    ]
    for label, Te, coll, kw in var_cfgs:
        r = wb.run_wke(T_e_eV=Te, with_coll=coll, with_nld=True, with_mi=True,
                       nld_model="exact_kinetic", mi_thr_mode="subsonic", N=360, tol=5e-3, max_steps=60000, **kw)
        c = compact_wke(r, label)
        out["wke_k_variants"].append(c)
        print(f"  {label:24s}: W_sat={c['W_sat']:.4e} W_c={c['W_cond_sat']:.3e} W_r={c['W_res_sat']:.3e} tau/IC={c['tau_rel_over_tau_IC']:.3e} mi={c['mi_on_frac']:.3f} bal={c['energy_bal_err']:+.1e}", flush=True)
    save_json("revision_results.json", out)

    # [1b] Smooth floor sweep k_floor * c / omega_pe in [0, 1]
    print("=== [1b] k_floor sweep (k_MI = sqrt(k_floor^2 + k_perp^2)) ===", flush=True)
    for kf, tend in [(0.0, 3e10), (0.003, 3e10), (0.01, 3e10), (0.03, 5e10), (0.05, 8e10),
                     (0.10, 2e11), (0.20, 4e11), (0.50, 6e11), (1.00, 6e11)]:
        r = wb.run_wke(T_e_eV=1.0, with_coll=True, with_nld=True, with_mi=True,
                       nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0,
                       mi_local_mode="shell", mi_k_mode="k_floor", mi_k_floor=kf,
                       N=360, tol=5e-3, t_end=tend, max_steps=60000)
        c = compact_wke(r, f"kfloor_{kf:g}")
        c["k_floor"] = kf
        out["wke_k_floor_sweep"].append(c)
        print(f"  k_floor={kf:5.3f}: W_sat={c['W_sat']:.4e} W_r={c['W_res_sat']:.3e} tau/IC={c['tau_rel_over_tau_IC']:.3e} mi={c['mi_on_frac']:.3f} bal={c['energy_bal_err']:+.1e}", flush=True)
    save_json("revision_results.json", out)

    # [1c] Vafin+18 Baikov (1977) Eqs. (44)-(49) comparison runs
    print("=== [1c] Vafin+18 Baikov (1977) Eqs. (44)-(49) comparison ===", flush=True)
    baikov_cfgs = [
        ("MI_only_baikov_res_1e4K",  0.8617, False, "total_lowk", "baikov_v18_res", 3e10),
        ("NLD+MI_baikov_res_tot_1e4K",0.8617,True,  "total_lowk", "baikov_v18_res", 6e11),
        ("NLD+MI_baikov_all_tot_1e4K",0.8617,True,  "total_lowk", "baikov_v18",     3e10),
        ("NLD+MI_baikov_all_sh_1e4K", 0.8617,True,  "shell",      "baikov_v18",     3e10),
        ("NLD+MI_baikov_all_sh_1eV",  1.0,   True,  "shell",      "baikov_v18",     3e10),
    ]
    for label, Te, wnld, lmode, kmode, tend in baikov_cfgs:
        r = wb.run_wke(T_e_eV=Te, with_coll=True, with_nld=wnld, with_mi=True,
                       nld_model="exact_kinetic", mi_thr_mode="subsonic",
                       mi_local_mode=lmode, mi_k_mode=kmode,
                       N=360, tol=5e-3, t_end=tend, max_steps=60000)
        c = compact_wke(r, label)
        c["vafin18_z0"] = vafin18_eq54(3e-22, T_e_eV=Te, z=0.0)
        out["wke_baikov_v18"].append(c)
        print(f"  {label:27s}: W_sat={c['W_sat']:.4e} W_r={c['W_res_sat']:.3e} tau/IC={c['tau_rel_over_tau_IC']:.3e} mi={c['mi_on_frac']:.3f} bal={c['energy_bal_err']:+.1e}", flush=True)
    save_json("revision_results.json", out)

    # [2] n_b scan at T_e = 1e4 K comparing k_perp, k_full, baikov, NLD_only, and Vafin+18 Eq. (54)
    print("=== [2] n_b scan at T_e = 1e4 K vs Vafin+18 Eq. (54) ===", flush=True)
    nb_grid = [3e-23, 1e-22, 3e-22, 1e-21, 3e-21, 1e-20]
    for nb in nb_grid:
        scale_t = 3e-22 / nb
        row = dict(n_b=nb, vafin18_z0=vafin18_eq54(nb, T_e_eV=0.861733, z=0.0),
                   vafin18_z02=vafin18_eq54(nb, T_e_eV=0.861733, z=0.2))
        for mtag, kw in [
            ("nld_only",   dict(with_mi=False, mi_k_mode="k_perp",    t_end=min(6e11, 4e11 * scale_t))),
            ("sub_kperp",  dict(with_mi=True,  mi_k_mode="k_perp",    t_end=min(8e10, 3e10 * scale_t))),
            ("sub_kfull",  dict(with_mi=True,  mi_k_mode="k_full",    t_end=min(6e11, 4e11 * scale_t))),
            ("baikov_all", dict(with_mi=True,  mi_k_mode="baikov_v18",t_end=min(8e10, 3e10 * scale_t))),
        ]:
            r = wb.run_wke(T_e_eV=0.861733, n_b=nb, with_coll=True, with_nld=True,
                           nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0,
                           mi_local_mode="shell", N=280, tol=5e-3, max_steps=50000, **kw)
            c = compact_wke(r, mtag)
            row[mtag] = dict(W_sat=c["W_sat"], W_res_sat=c["W_res_sat"],
                             tau_rel_over_tau_IC=c["tau_rel_over_tau_IC"],
                             mi_on_frac=c["mi_on_frac"], energy_bal_err=c["energy_bal_err"])
        out["nb_scan_1e4K"].append(row)
        print(f"  nb={nb:.0e}: V18(z=0)={row['vafin18_z0']['tau_loss_over_tau_IC']:.3e} | k_perp={row['sub_kperp']['tau_rel_over_tau_IC']:.3e} | k_full={row['sub_kfull']['tau_rel_over_tau_IC']:.3e} | baikov={row['baikov_all']['tau_rel_over_tau_IC']:.3e} | nld={row['nld_only']['tau_rel_over_tau_IC']:.3e}", flush=True)
    save_json("revision_results.json", out)

    # [2b] Full 30-point (n_b, T_e) phase diagram for fixed-k_par full |k| (matching D6 grid)
    print("=== [2b] 30-point (n_b, T_e) phase diagram for fixed-k_par full |k| ===", flush=True)
    for Te in [0.3, 0.8617, 1.0, 5.0, 8.0]:
        for nb in [3e-23, 1e-22, 3e-22, 1e-21, 3e-21, 1e-20]:
            scale_t = 3e-22 / nb
            r = wb.run_wke(T_e_eV=Te, n_b=nb, with_coll=True, with_nld=True, with_mi=True,
                           nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0,
                           mi_local_mode="shell", mi_k_mode="k_full",
                           N=240, tol=1e-2, t_end=min(6e11, 4e11 * scale_t), max_steps=40000)
            c = compact_wke(r, f"kfull_Te{Te:g}_nb{nb:.0e}")
            out["phase_diagram_kfull"].append(c)
        save_json("revision_results.json", out)
        sub_te = [x["tau_rel_over_tau_IC"] for x in out["phase_diagram_kfull"] if x["T_e_eV"] == Te]
        print(f"  Te={Te:6g} eV: tau/IC = {[round(v, 3) if v < 10 else round(v, 1) for v in sub_te]}", flush=True)

    # [3] Axisymmetric 3D (k_par, k_perp) kinetic WKE suite (exact full 3D |k|)
    print("=== [3] Axisymmetric 3D (k_par, k_perp) kinetic WKE ===", flush=True)
    axi_cfgs = [
        ("3D_NLD_only_nocoll_1eV",      dict(T_e_eV=1.0,    with_coll=False, with_mi=False, n_kpar=28, n_kperp=40, t_end=3e11)),
        ("3D_NLD_only_nocoll_34x48",    dict(T_e_eV=1.0,    with_coll=False, with_mi=False, n_kpar=34, n_kperp=48, t_end=3e11)),
        ("3D_NLD_only_coll_1eV",        dict(T_e_eV=1.0,    with_coll=True,  with_mi=False, n_kpar=28, n_kperp=40, t_end=6e11)),
        ("3D_NLD_only_coll_34x48",      dict(T_e_eV=1.0,    with_coll=True,  with_mi=False, n_kpar=34, n_kperp=48, t_end=6e11)),
        ("3D_NLD_MI_shell_22x32",       dict(T_e_eV=1.0,    with_coll=True,  with_mi=True,  mi_mode="shell_3d", n_kpar=22, n_kperp=32, t_end=3e10)),
        ("3D_NLD_MI_shell_28x40",       dict(T_e_eV=1.0,    with_coll=True,  with_mi=True,  mi_mode="shell_3d", n_kpar=28, n_kperp=40, t_end=3e10)),
        ("3D_NLD_MI_shell_34x48",       dict(T_e_eV=1.0,    with_coll=True,  with_mi=True,  mi_mode="shell_3d", n_kpar=34, n_kperp=48, t_end=3e10)),
        ("3D_NLD_MI_tot_22x32",         dict(T_e_eV=1.0,    with_coll=True,  with_mi=True,  mi_mode="tot_3d",   n_kpar=22, n_kperp=32, t_end=3e10)),
        ("3D_NLD_MI_tot_28x40",         dict(T_e_eV=1.0,    with_coll=True,  with_mi=True,  mi_mode="tot_3d",   n_kpar=28, n_kperp=40, t_end=3e10)),
        ("3D_NLD_MI_tot_34x48",         dict(T_e_eV=1.0,    with_coll=True,  with_mi=True,  mi_mode="tot_3d",   n_kpar=34, n_kperp=48, t_end=3e10)),
        ("3D_NLD_MI_shell_1e4K",        dict(T_e_eV=0.8617, with_coll=True,  with_mi=True,  mi_mode="shell_3d", n_kpar=28, n_kperp=40, t_end=3e10)),
        ("3D_NLD_MI_tot_1e4K",          dict(T_e_eV=0.8617, with_coll=True,  with_mi=True,  mi_mode="tot_3d",   n_kpar=28, n_kperp=40, t_end=3e10)),
        ("3D_NLD_MI_shell_0p3eV",       dict(T_e_eV=0.3,    with_coll=True,  with_mi=True,  mi_mode="shell_3d", n_kpar=28, n_kperp=40, t_end=3e10)),
        ("3D_NLD_MI_shell_5eV",         dict(T_e_eV=5.0,    with_coll=True,  with_mi=True,  mi_mode="shell_3d", n_kpar=28, n_kperp=40, t_end=3e10)),
    ]
    for label, kw in axi_cfgs:
        r = w3.run_wke_3d_axi(**kw)
        r["label"] = label
        out["wke_3d_axi"].append(r)
        save_json("revision_results.json", out)
        print(f"  {label:24s}: W_sat={r['W_sat']:.4e} W_r={r['W_res_sat']:.3e} tau/IC={r['tau_rel_over_tau_IC']:.3e} mi={r['mi_on_frac']:.3f} f(|k|<0.01)={r['f_kmag_lt_0p01']:.3f} bal={r['energy_bal_err']:+.1e} [{r['elapsed_s']}s]", flush=True)

    # [4] 2D vector electrostatic KZ finite-k0 packet check (W0 = 6e-6 = (1/8)*3*k0^2)
    print("=== [4] 2D Vector KZ finite-k0 packet width check ===", flush=True)
    kz_cfgs = [
        ("vector_narrow",       dict(kind="vector", dkx=4e-4, dky=4e-4, noise_frac=1e-4, dt=200.0, t_end=3.0e6)),
        ("vector_narrow_dt100", dict(kind="vector", dkx=4e-4, dky=4e-4, noise_frac=1e-4, dt=100.0, t_end=3.0e6)),
        ("vector_mono",         dict(kind="vector", dkx=0.0,  dky=0.0,  noise_frac=1e-2, dt=200.0, t_end=3.0e6)),
        ("vector_sheet",        dict(kind="vector", dkx=0.0,  dky=4e-3, noise_frac=1e-4, dt=200.0, t_end=3.0e6)),
        ("vector_filam",        dict(kind="vector", dkx=4e-3, dky=0.0,  noise_frac=1e-4, dt=200.0, t_end=3.0e6)),
        ("vector_broad",        dict(kind="vector", dkx=4e-3, dky=4e-3, noise_frac=1e-4, Nx=64, Ny=64, dt=200.0, t_end=3.0e6)),
        ("vector_narrow_96x96", dict(kind="vector", dkx=4e-4, dky=4e-4, noise_frac=1e-4, Nx=96, Ny=96, dt=200.0, t_end=3.0e6)),
        ("vector_broad_96x96",  dict(kind="vector", dkx=4e-3, dky=4e-3, noise_frac=1e-4, Nx=96, Ny=96, dt=200.0, t_end=3.0e6)),
    ]
    for label, kw in kz_cfgs:
        kw_call = dict(Nx=64, Ny=64)
        kw_call.update(kw)
        r = kz.run_kz_2d_vector_packet(W0=6e-6, k0x=4e-3, **kw_call)
        r["label"] = label
        out["kz2d_finite_k0"].append(r)
        save_json("revision_results.json", out)
        print(f"  {label:20s}: peak|E|^2/W0 {r['t0']['peak_ratio']:.2f}->{r['peak_ratio_max']:.2f} (end {r['tf']['peak_ratio']:.2f}) f_hi {r['t0']['f_hi']:.2e}->{r['tf']['f_hi']:.3e} W_drift={r['W_drift_rel']:.1e} [{r['elapsed_s']}s]", flush=True)

    # [5] Generate figures fig_mi_k_sensitivity.png and updated 4-panel fig_phase_diagram.png
    print("=== [5] Generating fig_mi_k_sensitivity.png and 4-panel fig_phase_diagram.png ===", flush=True)
    make_revision_figure(out)
    make_phase_diagram_4panel(out)

    # [6] Exact complex kinetic Vedenov-Rudakov dispersion relation at finite k0
    print("=== [6] Exact complex kinetic Vedenov-Rudakov dispersion ===", flush=True)
    out["exact_vr_dispersion"] = wb.exact_vedenov_rudakov_threshold(
        k0_over_wpc_list=(0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 15.0),
        sig_over_wpc=0.1, T_e_eV=1.0, tau_T=1.0,
    )
    out["exact_finite_q_vr"] = wb.exact_finite_q_vr_growth(
        k0_over_wpc_list=(0.0, 1.0), mults=(1.2, 1.5, 2.0, 4.0, 10.0),
        sig_over_wpc=0.1, T_e_eV=1.0, tau_T=1.0,
    )
    save_json("revision_results.json", out)

    # [7] Axisymmetric 3D WKE extensions (variance VR12, 3D Baikov, direct Alawashra+24 Eq. B1 growth)
    print("=== [7] Axisymmetric 3D WKE extensions ===", flush=True)
    ext_cfgs = [
        ("3D_var_VR12_1eV",      dict(T_e_eV=1.0,    with_coll=True, with_mi=True, mi_mode="var_3d_VR12",   growth_model="vafin19",     n_kpar=28, n_kperp=40, t_end=3e10)),
        ("3D_baikov_res_1e4K",   dict(T_e_eV=0.8617, with_coll=True, with_mi=True, mi_mode="baikov_3d_res", growth_model="vafin19",     n_kpar=28, n_kperp=40, t_end=6e11)),
        ("3D_A24_shell_1e4K",    dict(T_e_eV=0.8617, with_coll=True, with_mi=True, mi_mode="shell_3d",      growth_model="alawashra24", n_kpar=28, n_kperp=40, t_end=3e10)),
        ("3D_A24_tot_1e4K",      dict(T_e_eV=0.8617, with_coll=True, with_mi=True, mi_mode="tot_3d",        growth_model="alawashra24", n_kpar=28, n_kperp=40, t_end=3e10)),
    ]
    for label, kw in ext_cfgs:
        r = w3.run_wke_3d_axi(**kw)
        r["label"] = label
        out["wke_3d_extensions"].append(r)
        save_json("revision_results.json", out)
        print(f"  {label:20s}: W_sat={r['W_sat']:.4e} W_res={r['W_res_sat']:.3e} tau/IC={r['tau_rel_over_tau_IC']:.3e} mi={r['mi_on_frac']:.3f} bal={r['energy_bal_err']:+.1e} [{r['elapsed_s']}s]", flush=True)

    # [8] First-principles DRIVEN 2D vector electrostatic (E = -grad psi) kinetic-Zakharov PDEs
    print("=== [8] Driven 2D vector electrostatic kinetic-Zakharov PDEs ===", flush=True)
    Lsub = 16.0 * 2.0 * np.pi / 0.010
    vec_cfgs = [
        ("2D_vec_128_collapse",  dict(Nx=128, Ny=128, Lx=1005.3, Ly=1005.3, dt=2.0,  t_end=5.0e4, kind="vector", ion_mode="kinetic", gamma0=1.5e-4, k_res=0.05,  dk_par=0.015, W0_init=5e-5, snap_every=500)),
        ("2D_vec_sub_dt15",      dict(Nx=128, Ny=128, Lx=Lsub,   Ly=Lsub,   dt=15.0, t_end=2.4e5, kind="vector", ion_mode="kinetic", gamma0=2.0e-5, k_res=0.010, dk_par=0.001, W0_init=2e-5, snap_every=400)),
        ("2D_vec_sub_dt10_conv", dict(Nx=128, Ny=128, Lx=Lsub,   Ly=Lsub,   dt=10.0, t_end=2.4e5, kind="vector", ion_mode="kinetic", gamma0=2.0e-5, k_res=0.010, dk_par=0.001, W0_init=2e-5, snap_every=600)),
        ("2D_vec_sub_static",    dict(Nx=128, Ny=128, Lx=Lsub,   Ly=Lsub,   dt=15.0, t_end=2.4e5, kind="vector", ion_mode="static",  gamma0=2.0e-5, k_res=0.010, dk_par=0.001, W0_init=2e-5, snap_every=400)),
    ]
    for label, kw in vec_cfgs:
        r = kz.run_kz_2d_vector_driven(**kw)
        r["label"] = label
        out["kz2d_vector_driven"].append(r)
        save_json("revision_results.json", out)
        print(f"  {label:20s}: W_sat={r['W_sat']:.3e} W_end={r['W_end']:.3e} f_c={r['f_cond_end']:.3f} f_kxlo={r['f_kxlo_end']:.3f} f_h={r['f_high_end']:.3f} maxE2={r['max_E2_peak']:.3e} minN={r['min_N_peak']:.3e} ll={r['ll_fraction']:.3f} bal={r['plasmon_balance_rel_err']:+.2e} [{r['elapsed_s']}s]", flush=True)

    make_vector_kz_figure(out)

    # [9] Cosmological redshift scaling scan z in [0, 1.5] vs Vafin+18 Eq. (54) ~ 0.02 (1+z)^5
    print("=== [9] Redshift scaling scan (n_e(z) = 1e-7*(1+z)^3, tau_IC(z) = tau_IC0*(1+z)^-4) ===", flush=True)
    for z in [0.0, 0.2, 0.5, 1.0, 1.5]:
        zp1 = 1.0 + z
        ne_z = 1e-7 * (zp1 ** 3)
        tau_IC_z = (1e20 / 4e6) / (zp1 ** 4)
        row = dict(z=z, n_e=ne_z, tau_IC_z=tau_IC_z,
                   vafin18_eq54=vafin18_eq54(3e-22, T_e_eV=0.861733, n_e=1e-7, gamma_b=4e6, z=z))
        for mtag, kw in [
            ("sub_kperp",  dict(with_mi=True,  mi_k_mode="k_perp",    t_end=min(1.5e11, 3e10 * zp1**2))),
            ("sub_kfull",  dict(with_mi=True,  mi_k_mode="k_full",    t_end=6e11)),
            ("baikov_all", dict(with_mi=True,  mi_k_mode="baikov_v18",t_end=min(1.5e11, 3e10 * zp1**2))),
            ("nld_only",   dict(with_mi=False, mi_k_mode="k_perp",    t_end=6e11)),
        ]:
            r = wb.run_wke(T_e_eV=0.861733, n_e=ne_z, n_b=3e-22, gamma_b=4e6, with_coll=True, with_nld=True,
                           nld_model="exact_kinetic", mi_thr_mode="subsonic", mi_C_thr=3.0,
                           mi_local_mode="shell", N=280, tol=5e-3, max_steps=50000, **kw)
            c = compact_wke(r, mtag)
            row[mtag] = dict(W_sat=c["W_sat"], W_res_sat=c["W_res_sat"],
                             tau_rel=c["tau_rel"], tau_rel_over_tau_IC_z=float(c["tau_rel"] / tau_IC_z),
                             mi_on_frac=c["mi_on_frac"], energy_bal_err=c["energy_bal_err"])
        # Axisymmetric 3D exact |k| global check
        r3 = w3.run_wke_3d_axi(T_e_eV=0.861733, n_e=ne_z, n_b=3e-22, gamma_b=4e6,
                               with_coll=True, with_mi=True, mi_mode="tot_3d",
                               n_kpar=24, n_kperp=34, t_end=min(1.2e11, 3e10 * zp1**2))
        row["axi_3d_tot"] = dict(W_sat=r3["W_sat"], W_res_sat=r3["W_res_sat"],
                                 tau_rel=r3["tau_rel"], tau_rel_over_tau_IC_z=float(r3["tau_rel"] / tau_IC_z),
                                 mi_on_frac=r3["mi_on_frac"], energy_bal_err=r3["energy_bal_err"])
        out["redshift_scan_1e4K"].append(row)
        save_json("revision_results.json", out)
        print(f"  z={z:3.1f}: V18={row['vafin18_eq54']['tau_loss_over_tau_IC']:.3e} | 2D_kperp={row['sub_kperp']['tau_rel_over_tau_IC_z']:.3e} | 3D_tot={row['axi_3d_tot']['tau_rel_over_tau_IC_z']:.3e} | 2D_kfull={row['sub_kfull']['tau_rel_over_tau_IC_z']:.3e} | baikov={row['baikov_all']['tau_rel_over_tau_IC_z']:.3e}", flush=True)

    print(f"\n[DONE] revision_runs.py elapsed: {time.time() - t0_all:.1f} s", flush=True)


def make_revision_figure(out):
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))

    # Panel (a): k_floor sweep showing smooth transition from k_perp (3D proxy) to full |k|
    ax = axes[0, 0]
    sw = out["wke_k_floor_sweep"]
    kfs = [max(x["k_floor"], 1e-3) for x in sw]
    taus = [x["tau_rel_over_tau_IC"] for x in sw]
    wsats = [x["W_sat"] for x in sw]
    ax.loglog(kfs, taus, "bo-", lw=1.8, ms=5, label=r"2D WKE $\tau_{\rm rel}/\tau_{\rm IC}$ ($k_{\rm MI}=\sqrt{k_{\rm floor}^2+k_\perp^2}$)")
    # Mark 3D axi exact |k| (finest 34x48 shell + 28x40 tot)
    r3_sh = next(x for x in out["wke_3d_axi"] if x["label"] == "3D_NLD_MI_shell_34x48")
    r3_tot = next(x for x in out["wke_3d_axi"] if x["label"] == "3D_NLD_MI_tot_28x40")
    ax.axhline(r3_sh["tau_rel_over_tau_IC"], color="g", ls="--", lw=1.4, label=fr"3D axi exact $|\mathbf{{k}}|$ shell 34x48 ({r3_sh['tau_rel_over_tau_IC']:.2e})")
    ax.axhline(r3_tot["tau_rel_over_tau_IC"], color="teal", ls=":", lw=1.4, label=fr"3D axi exact $|\mathbf{{k}}|$ tot 28x40 ({r3_tot['tau_rel_over_tau_IC']:.2e})")
    ax.axhline(1.0, color="k", ls="-", lw=0.9, alpha=0.6, label=r"$\tau_{\rm rel} = \tau_{\rm IC}$")
    ax.axhline(0.018, color="r", ls="-.", lw=1.2, label=r"Vafin+18 Eq. (54) ($z=0$, $\simeq 0.02$)")
    ax.set_xlabel(r"Effective parallel floor $k_{\rm floor} c / \omega_{pe}$ (leftmost $= 0$: $k_\perp$ only)")
    ax.set_ylabel(r"$\tau_{\rm rel} / \tau_{\rm IC}$")
    ax.set_title(r"(a) MI Threshold-Wavenumber Dependence ($T_e=1\,\mathrm{eV}$)")
    ax.legend(fontsize=7.2, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (b): Axisymmetric 3D radial |k| energy distribution (NLD-only vs NLD+MI)
    ax = axes[0, 1]
    for lbl, name, sty in [
        ("3D_NLD_only_nocoll_1eV", "3D NLD only (no coll.)", "C1--"),
        ("3D_NLD_only_coll_1eV",   "3D NLD only (coll.)",    "C0-"),
        ("3D_NLD_MI_shell_34x48",  r"3D NLD+MI (exact $|\mathbf{k}|$ shell 34x48)", "C2-"),
        ("3D_NLD_MI_tot_28x40",    r"3D NLD+MI (exact $|\mathbf{k}|$ tot 28x40)",   "C3-"),
    ]:
        r = next(x for x in out["wke_3d_axi"] if x["label"] == lbl)
        ax.loglog(r["kmag_centers"], np.maximum(r["w_radial"], 1e-18), sty, lw=1.6, label=name)
    ax.axvline(1.0, color="gray", ls=":", lw=1.0, label=r"$|\mathbf{k}|=\omega_{pe}/c$")
    ax.set_xlabel(r"Full 3D wavenumber $|\mathbf{k}| c / \omega_{pe}$")
    ax.set_ylabel(r"Radial shell energy $w(|\mathbf{k}|) / U_b$")
    ax.set_title(r"(b) Axisymmetric 3D $(k_\parallel, k_\perp)$ WKE Spectra")
    ax.set_ylim(1e-11, 5e-2)
    ax.legend(fontsize=7.3, loc="upper center", framealpha=0.92)
    ax.grid(True, which="both", alpha=0.25)

    # Panel (c): 2D Vector KZ PDE check at W0 = (1/8) * 3*(k0*lamD)^2
    ax = axes[1, 0]
    for lbl, name, sty in [
        ("vector_narrow", r"Narrow ($\Delta k = 0.1 k_0$): collapses", "C3-"),
        ("vector_mono",   r"Monochromatic ($\Delta k = 0$): grows",    "C0-"),
        ("vector_filam",  r"Filament ($\Delta k_\parallel=k_0, \Delta k_\perp=0$)", "C1--"),
        ("vector_sheet",  r"Sheet ($\Delta k_\parallel=0, \Delta k_\perp=k_0$)",    "C2--"),
        ("vector_broad",  r"Broad ($\Delta k = k_0$): stable",         "k:"),
    ]:
        r = next(x for x in out["kz2d_finite_k0"] if x["label"] == lbl)
        ax.semilogy(np.array(r["ts"]) * 1e-6, r["peak_ratio_ts"], sty, lw=1.6, label=name)
    ax.set_xlabel(r"$\omega_{pe} t\;[10^6]$")
    ax.set_ylabel(r"Peak intensity $\max|\mathbf{E}|^2 / W_0$")
    ax.set_title(r"(c) 2D Vector Kinetic-Zakharov ($W_0 = \frac{1}{8}\cdot 3k_0^2\lambda_D^2$)")
    ax.legend(fontsize=7.3, loc="upper left")
    ax.grid(True, which="both", alpha=0.25)

    # Panel (d): Head-to-head n_b scan at T_e = 1e4 K vs Vafin+18 Eq. (54)
    ax = axes[1, 1]
    sc = out["nb_scan_1e4K"]
    nbs = [x["n_b"] for x in sc]
    ax.loglog(nbs, [x["vafin18_z0"]["tau_loss_over_tau_IC"] for x in sc], "r--", lw=1.8, label=r"Vafin+18 Eq. (54) $z=0$ ($\propto n_b^{-1/3}$)")
    ax.loglog(nbs, [x["vafin18_z02"]["tau_loss_over_tau_IC"] for x in sc], "r:", lw=1.5, label=r"Vafin+18 Eq. (54) $z=0.2$")
    ax.loglog(nbs, [x["sub_kperp"]["tau_rel_over_tau_IC"] for x in sc], "go-", lw=1.6, ms=5, label=r"2D NLD+MI ($k_\perp$ / 3D proxy)")
    ax.loglog(nbs, [x["sub_kfull"]["tau_rel_over_tau_IC"] for x in sc], "bs-", lw=1.6, ms=5, label=r"2D NLD+MI (fixed-$k_\parallel$ full $|\mathbf{k}|$)")
    ax.loglog(nbs, [x["baikov_all"]["tau_rel_over_tau_IC"] for x in sc], "m^-", lw=1.4, ms=5, label=r"2D NLD+Baikov MI (Eqs. 44-48)")
    ax.loglog(nbs, [x["nld_only"]["tau_rel_over_tau_IC"] for x in sc], "k.--", lw=1.2, alpha=0.7, label="2D NLD only (exact kin.)")
    r3_1e4 = next(x for x in out["wke_3d_axi"] if x["label"] == "3D_NLD_MI_shell_1e4K")
    ax.plot([3e-22], [r3_1e4["tau_rel_over_tau_IC"]], "g*", ms=11, label=r"3D axi exact $|\mathbf{k}|$ ($10^4\,\mathrm{K}$)")
    ax.axhline(1.0, color="gray", ls="-", lw=0.8)
    ax.set_xlabel(r"Beam density $n_b\;[\mathrm{cm}^{-3}]$")
    ax.set_ylabel(r"$\tau_{\rm rel} / \tau_{\rm IC}$")
    ax.set_title(r"(d) Comparison vs Vafin+18 Eq. (54) ($T_e=10^4\,\mathrm{K}$)")
    ax.set_ylim(1e-6, 1e3)
    ax.legend(fontsize=6.7, loc="lower left", ncol=1, framealpha=0.92)
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig_mi_k_sensitivity.png"), dpi=160)
    plt.close(fig)
    print(f"[saved] {os.path.join(FIG_DIR, 'fig_mi_k_sensitivity.png')}", flush=True)


def make_phase_diagram_4panel(out):
    wke_path = os.path.join(DATA_DIR, "wke_results.json")
    if not os.path.exists(wke_path) or not out.get("phase_diagram_kfull"):
        return
    dw = json.load(open(wke_path))
    pd = dw["phase_diagram"]
    pd_kf = out["phase_diagram_kfull"]
    Tes = sorted(list({x["T_e_eV"] for x in pd}))
    nbs = sorted(list({x["n_b"] for x in pd}))
    fig, axes = plt.subplots(1, 4, figsize=(15.5, 3.8))
    panels = [
        ("NLD_only",       pd,    "NLD Only"),
        ("NLD+MI_sub_sh",  pd,    r"NLD+MI Sub ($k_\perp$ / 3D proxy)"),
        ("kfull",          pd_kf, r"NLD+MI Sub (fixed-$k_\parallel$ $|\mathbf{k}|$)"),
        ("NLD+MI_sup",     pd,    "NLD+MI Supersonic"),
    ]
    for ax, (mtag, src, title) in zip(axes, panels):
        Z = np.zeros((len(Tes), len(nbs)))
        raw = np.zeros((len(Tes), len(nbs)))
        for x in src:
            if mtag == "kfull" or x.get("model") == mtag:
                i = Tes.index(x["T_e_eV"])
                j = nbs.index(x["n_b"])
                raw[i, j] = x["tau_rel_over_tau_IC"]
                Z[i, j] = np.log10(np.clip(raw[i, j], 1e-6, 1e4))
        im = ax.imshow(Z, origin="lower", aspect="auto", cmap="RdYlBu", vmin=-5, vmax=4)
        ax.set_xticks(range(len(nbs)))
        ax.set_xticklabels([f"{b:.0e}" for b in nbs], rotation=45, fontsize=7)
        ax.set_yticks(range(len(Tes)))
        ax.set_yticklabels([f"{t:g}" for t in Tes], fontsize=8)
        ax.set_xlabel(r"$n_b\,[\mathrm{cm}^{-3}]$")
        if ax is axes[0]:
            ax.set_ylabel(r"$T_e\,[\mathrm{eV}]$")
        ax.set_title(title + "\n" + r"$\log_{10}(\tau_{\rm rel}/\tau_{\rm IC})$", fontsize=9.5)
        for i in range(len(Tes)):
            for j in range(len(nbs)):
                txt = ">4" if raw[i, j] >= 1e4 else f"{np.log10(max(raw[i, j], 1e-8)):.1f}"
                ax.text(j, i, txt, ha="center", va="center", fontsize=6.5, color="k")
        fig.colorbar(im, ax=ax, shrink=0.82)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig_phase_diagram.png"), dpi=160)
    plt.close(fig)
    print(f"[saved] {os.path.join(FIG_DIR, 'fig_phase_diagram.png')}", flush=True)


def make_vector_kz_figure(out):
    vd = out.get("kz2d_vector_driven", [])
    if not vd:
        return
    r_col = next((x for x in vd if x["label"] == "2D_vec_128_collapse"), None)
    r_sub = next((x for x in vd if x["label"] == "2D_vec_sub_dt15"), None)
    r_sub10 = next((x for x in vd if x["label"] == "2D_vec_sub_dt10_conv"), None)
    kz2_old_path = os.path.join(DATA_DIR, "kz2d_results.json")
    r_scal = json.load(open(kz2_old_path))[0] if os.path.exists(kz2_old_path) else None

    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.0))
    if r_sub is not None:
        ax = axes[0]
        ts = np.array(r_sub["ts"]) * 1e-5
        ax.semilogy(ts, r_sub["W_tot_ts"], "k-", lw=1.8, label=r"$W_{\rm tot}$")
        ax.semilogy(ts, np.maximum(r_sub["W_cond_ts"], 1e-9), "b-", lw=1.5, label=r"$W_{\rm cond}\,(|\mathbf{k}|<0.85k_{\rm res})$")
        ax.semilogy(ts, np.maximum(r_sub["W_kxlo_ts"], 1e-9), "c--", lw=1.4, label=r"$W(k_\parallel<0.5k_{\rm res})$")
        ax.semilogy(ts, np.maximum(r_sub["W_high_ts"], 1e-9), "r-", lw=1.5, label=r"$W_{\rm high}\,(|\mathbf{k}|\geq 1.5k_{\rm res})$")
        ax.axhline(1.0 / kz.MU_PROTON, color="gray", ls="--", lw=1.0, label=r"$m_e/m_p$")
        ax.axhline(3.0 * 0.010**2, color="m", ls=":", lw=1.1, label=r"$3(k_{\rm res}\lambda_D)^2$")
        if r_sub10 is not None:
            ax.semilogy(np.array(r_sub10["ts"]) * 1e-5, r_sub10["W_tot_ts"], "k:", lw=1.2, alpha=0.7, label=r"$W_{\rm tot}$ ($\Delta\tau=10$)")
        ax.set_xlabel(r"$\omega_{pe} t\;[10^5]$")
        ax.set_ylabel(r"Energy / $(n_e T_e)$")
        ax.set_title(r"(a) Subsonic 2D Vector KZ ($k_{\rm res}=0.010$)")
        ax.set_ylim(8e-8, 2e-3)
        ax.legend(fontsize=6.6, loc="lower left", ncol=2, framealpha=0.92)
        ax.grid(True, which="both", alpha=0.25)

    if r_col is not None:
        ax = axes[1]
        ax.semilogy(np.array(r_col["ts"]) * 1e-4, r_col["Emax2_ts"], "r-", lw=1.6, label=r"Vector $\mathbf{E}=-\nabla\psi$ ($128^2$)")
        if r_scal is not None:
            ax.semilogy(np.array(r_scal["ts"]) * 1e-4, r_scal["Emax2_ts"], "b--", lw=1.5, label=r"Scalar envelope ($128^2$)")
        ax.set_xlabel(r"$\omega_{pe} t\;[10^4]$")
        ax.set_ylabel(r"Peak $\max|\mathbf{E}|^2 / (n_e T_e)$")
        ax.set_title(r"(b) 2D Collapse: Vector vs. Scalar ($k_{\rm res}=0.05$)")
        ax.legend(fontsize=7.5, loc="lower right", framealpha=0.92)
        ax.grid(True, which="both", alpha=0.25)

        ax = axes[2]
        ax.loglog(r_col["k_centers"], np.maximum(r_col["spec_avg"], 1e-18), "r-", lw=1.6, label=r"Vector $k_{\rm res}=0.05$ (58% LL)")
        if r_scal is not None:
            ax.loglog(r_scal["k_centers"], np.maximum(r_scal["spec_avg"], 1e-18), "b--", lw=1.5, label=r"Scalar $k_{\rm res}=0.05$ (32% LL)")
        if r_sub is not None:
            ax.loglog(r_sub["k_centers"], np.maximum(r_sub["spec_avg"], 1e-18), "g-", lw=1.6, label=r"Vector subsonic $k_{\rm res}=0.01$")
        ax.axvline(0.05, color="r", ls=":", lw=0.8, alpha=0.6)
        ax.axvline(0.01, color="g", ls=":", lw=0.8, alpha=0.6)
        ax.set_xlabel(r"$|\mathbf{k}|\lambda_D$")
        ax.set_ylabel(r"Isotropic shell spectrum / $(n_e T_e)$")
        ax.set_title("(c) Time-Averaged 2D Vector Spectra")
        ax.set_ylim(1e-9, 1e-2)
        ax.legend(fontsize=7.0, loc="lower left", framealpha=0.92)
        ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig_kz2d_vector.png"), dpi=160)
    plt.close(fig)
    print(f"[saved] {os.path.join(FIG_DIR, 'fig_kz2d_vector.png')}", flush=True)


if __name__ == "__main__":
    main()
