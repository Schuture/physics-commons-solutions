#!/usr/bin/env python3
"""Fixed, zero-aliasing, smooth-tail Mg2IrH6 (0 GPa) dynamical Eliashberg suite.

Safeguards:
  1. Disjoint exact-weight bin-averaged DOS across valence/conduction/upper segments
     (band gap empty), preserving the exact 19 valence electrons per primitive cell.
  2. High-frequency bosonic grid up to nu_max = 60 Ha (1633 eV, max|V - W(60)| <= 0.0044 eV)
     with continuous 1/nu^2 asymptotic decay to V_bare above 60 Ha, eliminating sparse-IR
     tau = 0 ringing (verified across wmax_ir = 12, 25 Ha and eps_ir = 1e-10, 1e-11).
  3. Uses peak-resolved 19-electron DOS profiles only: Sanna et al. (2024) sharp DFT DOS
     (N_F = 1.897 st/eV/spin, occ = 18.995 e-), a Bozier-N_F-matched peak-resolved 19e- DOS
     (N_F = 1.675 st/eV/spin, mu = 0.634, occ = 19.000 e-), and broader 19e- peak-width
     sensitivity profiles (sig = 0.10, 0.15 eV). The coarsely digitized figure curve in
     bozier_Mg2IrH6_0GPa_dos_clean.npz is used ONLY above +5.5 eV to splice the empty tail.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.interpolate import CubicSpline, RegularGridInterpolator
from scipy.ndimage import gaussian_filter

from run_mg2irh6 import make_spliced_dos, make_broadened_19e_dos_eV, make_bozier_nf_dos_eV
from run_mg2irh6_clean import build_exact_binned_grid, make_segs
from mg2irh6_model_rpa import build_mg2irh6_dyn_kernel
from full_bw_eliashberg import (
    FullBandwidthEliashberg,
    build_energy_grid,
    HA_TO_EV,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def interp_W_band_aligned(ew, W_eV, e_dst_eV, smooth_px=1.5):
    """Interpolate Bozier static W(e, e') onto e_dst_eV within continuous band blocks
    (valence e < -2.5 eV and conduction+upper e >= -2.5 eV) separately.

    Prevents spurious W = 0 leakage across the slight DFT band-edge offset between
    bozier_Mg2IrH6_0GPa_W.npz ([-12.156, -4.368] and [-1.050, +15.0] eV) and Sanna's DOS
    ([-12.40, -4.01] and [-1.09, +6.0] eV), which otherwise empties valence-edge states
    when chi_C is included. Mild 1.5-pixel (0.10 eV) intra-block Gaussian filtering removes
    8-bit colormap staircasing while preserving W(0,0) = 0.378 eV.
    """
    W_sym = 0.5 * (W_eV + W_eV.T)
    diag = np.diag(W_sym)
    idx_v = np.where((ew < -2.5) & (diag > 1e-4))[0]
    idx_c = np.where((ew >= -2.5) & (diag > 1e-4))[0]
    ev_src, ec_src = ew[idx_v], ew[idx_c]
    if smooth_px > 0:
        W_vv = gaussian_filter(W_sym[np.ix_(idx_v, idx_v)], sigma=smooth_px, mode="nearest")
        W_vc = gaussian_filter(W_sym[np.ix_(idx_v, idx_c)], sigma=smooth_px, mode="nearest")
        W_cc = gaussian_filter(W_sym[np.ix_(idx_c, idx_c)], sigma=smooth_px, mode="nearest")
    else:
        W_vv = W_sym[np.ix_(idx_v, idx_v)]
        W_vc = W_sym[np.ix_(idx_v, idx_c)]
        W_cc = W_sym[np.ix_(idx_c, idx_c)]
    r_vv = RegularGridInterpolator((ev_src, ev_src), W_vv, bounds_error=False, fill_value=None)
    r_vc = RegularGridInterpolator((ev_src, ec_src), W_vc, bounds_error=False, fill_value=None)
    r_cv = RegularGridInterpolator((ec_src, ev_src), W_vc.T, bounds_error=False, fill_value=None)
    r_cc = RegularGridInterpolator((ec_src, ec_src), W_cc, bounds_error=False, fill_value=None)

    e_map = np.where(
        e_dst_eV < -2.5,
        np.clip(e_dst_eV, ev_src[0], ev_src[-1]),
        np.clip(e_dst_eV, ec_src[0], ec_src[-1]),
    )
    iv = np.where(e_dst_eV < -2.5)[0]
    ic = np.where(e_dst_eV >= -2.5)[0]
    out = np.empty((len(e_dst_eV), len(e_dst_eV)), dtype=float)
    for (ia, ib, rgi) in [(iv, iv, r_vv), (iv, ic, r_vc), (ic, iv, r_cv), (ic, ic, r_cc)]:
        if len(ia) and len(ib):
            e1, e2 = np.meshgrid(e_map[ia], e_map[ib], indexing="ij")
            out[np.ix_(ia, ib)] = rgi(np.stack([e1, e2], axis=-1))
    return 0.5 * (out + out.T) / HA_TO_EV


def make_W_func_mg_tail(e_dst_eV, W_stat_Ha, m_b, eps_inf, model="two_comp_rpa",
                        include_local_field=False, q_mode="energy_dep", w_pc_eV=None, smear_q_eV=0.5):
    nu_grid = np.concatenate([[0.0], np.geomspace(0.002, 60.0, 38)])
    W_nu, V_bare, info = build_mg2irh6_dyn_kernel(
        e_dst_eV, W_stat_Ha, nu_grid,
        m_b=m_b, eps_inf=eps_inf, e_gap_eV=3.1,
        model=model, include_local_field=include_local_field,
        w_pc_eV=w_pc_eV, q_mode=q_mode, smear_q_eV=smear_q_eV,
    )
    info["max_V_minus_W60_eV"] = float(np.max(np.abs(V_bare - W_nu[-1])) * HA_TO_EV)
    nu0 = 0.02
    cs = CubicSpline(np.log1p(nu_grid / nu0), W_nu, axis=0, bc_type="natural")
    nu_max = float(nu_grid[-1])
    W_last = W_nu[-1]

    def W_func(nu_Ha):
        nu_Ha = np.asarray(nu_Ha, dtype=float)
        out = cs(np.log1p(np.minimum(nu_Ha, nu_max) / nu0))
        if np.any(nu_Ha == 0.0):
            out[nu_Ha == 0.0] = W_nu[0]
        hi = nu_Ha > nu_max
        if np.any(hi):
            out[hi] = V_bare[None] + (W_last - V_bare)[None] * (nu_max / nu_Ha[hi, None, None]) ** 2
        return out

    return W_func, V_bare, info


def run_modes(solver, modes, T_lo=5.0, T_hi=280.0, verbose=True):
    res = {}
    for label, pm, nm, ms in modes:
        tc, info = solver.find_tc(pm, nm, mu_star_val=ms, T_lo=T_lo, T_hi=T_hi, tol_K=0.1)
        res[label] = {"Tc_K": round(tc, 2), **info}
        if verbose:
            print(
                f"    {label:14s}: Tc={tc:6.2f} K | dSw={info.get('dSw',0):+.3f} "
                f"(ph={info.get('dSw_ph',0):+.3f}, c={info.get('dSw_c',0):+.3f}) "
                f"dSe={info.get('dSe',0):+.3f} it={info.get('n_norm_iter',0)} "
                f"err={info.get('norm_err',0):.1e} muF={info.get('mu_F_eV',0):+.2f}",
                flush=True,
            )
    return res


_SHARED = {}


def _run_one_config(cfg):
    cname, mod, mb, eps_i, lf, wpc, ph_t, dos_t, m_run = cfg
    S = _SHARED
    N_use = S["dos_grids"][dos_t]["N_Ha"]
    NF_use = S["dos_grids"][dos_t]["NF_Ha"]
    ph_dat = S["har"] if ph_t == "har" else S["anh"]
    Wf, Vb, info = make_W_func_mg_tail(
        S["e_eV"], S["W_stat_Ha"], mb, eps_i, model=mod,
        include_local_field=lf, q_mode="energy_dep", w_pc_eV=wpc,
    )
    info["NF_spin_eV"] = round(float(NF_use / HA_TO_EV), 4)
    info["occ_elec"] = S["dos_grids"][dos_t]["occ"]
    info["mu_stat"] = round(float(NF_use * S["W_stat_ef_Ha"]), 4)
    s = FullBandwidthEliashberg(
        S["e_Ha"], S["w_Ha"], N_use, ph_dat["w_meV"], ph_dat["a2f"],
        Wf, Vb, N_F_Ha=NF_use, wmax_ir=12.0, eps_ir=1e-10,
    )
    r = run_modes(s, m_run, T_lo=5.0, T_hi=280.0, verbose=False)
    return cname, {"info": info, "ph": ph_t, "dos": dos_t, "modes": r}


def _run_fine_job(ft):
    rkey, ef_Ha, wf_Ha, Nf_Ha, ef_eV, occ_f, W_sf, NF_f, m_c = ft
    har = _SHARED["har"]
    Wf_f, Vf_f, _ = make_W_func_mg_tail(ef_eV, W_sf, 2.5, 5.0, model="two_comp_rpa", q_mode="energy_dep")
    sf = FullBandwidthEliashberg(
        ef_Ha, wf_Ha, Nf_Ha, har["w_meV"], har["a2f"],
        Wf_f, Vf_f, N_F_Ha=NF_f, wmax_ir=25.0, eps_ir=1e-11,
    )
    return rkey, {"Ne": int(len(ef_eV)), "occ": occ_f, "modes": run_modes(sf, m_c, T_lo=5.0, T_hi=280.0, verbose=False)}


def main():
    t0 = time.time()
    n_workers = int(os.environ.get("N_WORKERS", "1"))
    har = np.load(os.path.join(DATA_DIR, "Mg2IrH6_har_a2f.npz"))
    anh = np.load(os.path.join(DATA_DIR, "Mg2IrH6_anh_a2f.npz"))
    boz_W = np.load(os.path.join(DATA_DIR, "bozier_Mg2IrH6_0GPa_W.npz"))
    boz_dos = np.load(os.path.join(DATA_DIR, "bozier_Mg2IrH6_0GPa_dos_clean.npz"))
    sanna_dos = np.load(os.path.join(DATA_DIR, "sanna_Mg2IrH6_dos.npz"))

    e_ref_full = np.linspace(-12.5, 15.0, 27501)
    N_sanna_ref_eV = make_spliced_dos(e_ref_full, sanna_dos, boz_dos, restore_t2g=True) / HA_TO_EV
    N_bozNF_ref_eV, sig_bozNF = make_bozier_nf_dos_eV(e_ref_full, sanna_dos, boz_dos, target_nf_spin=1.675)
    N_b010_ref_eV = make_broadened_19e_dos_eV(e_ref_full, sanna_dos, boz_dos, sig_eV=0.10, restore_t2g=True)
    N_b015_ref_eV = make_broadened_19e_dos_eV(e_ref_full, sanna_dos, boz_dos, sig_eV=0.15, restore_t2g=True)

    dos_fns = {
        "sanna":    lambda e: np.interp(e, e_ref_full, N_sanna_ref_eV, left=0.0, right=0.0),
        "bozNF":    lambda e: np.interp(e, e_ref_full, N_bozNF_ref_eV, left=0.0, right=0.0),
        "broad010": lambda e: np.interp(e, e_ref_full, N_b010_ref_eV, left=0.0, right=0.0),
        "broad015": lambda e: np.interp(e, e_ref_full, N_b015_ref_eV, left=0.0, right=0.0),
    }

    e_Ha, w_Ha, _ = build_exact_binned_grid(make_segs("std"), dos_fns["sanna"])
    e_eV = e_Ha * HA_TO_EV
    m_occ = e_eV <= 0.0
    W_stat_Ha = interp_W_band_aligned(boz_W["e_eV"], boz_W["W_eV"], e_eV, smooth_px=1.5)
    ef_i = int(np.argmin(np.abs(e_eV)))
    W_stat_ef_Ha = float(W_stat_Ha[ef_i, ef_i])

    dos_grids = {}
    for dname, fn in dos_fns.items():
        _, _, N_Ha = build_exact_binned_grid(make_segs("std"), fn)
        NF_Ha = float(fn(np.array([0.0]))[0] * HA_TO_EV)
        occ = round(float(2.0 * np.sum(w_Ha[m_occ] * N_Ha[m_occ])), 5)
        pk = round(float(np.max(fn(e_ref_full[(e_ref_full > -0.5) & (e_ref_full < 0.5)]))), 4)
        dos_grids[dname] = {"N_Ha": N_Ha, "NF_Ha": NF_Ha, "occ": occ, "peak_spin_eV": pk}
        print(
            f"DOS [{dname:8s}]: Ne={len(e_eV)}, occ={occ:.5f}, "
            f"NF={NF_Ha/HA_TO_EV:.4f} st/eV/spin, peak={pk:.4f} st/eV/spin, "
            f"mu={NF_Ha*W_stat_ef_Ha:.4f}",
            flush=True,
        )

    results = {
        "fix_note": (
            "Exact-weight disjoint bin-averaged 19e- peak-resolved DOS (Ne=120 std / 180 fine) "
            "+ band-aligned intra-block W interpolation (1.5px colormap de-quantization, no gap-edge "
            "zero leakage) + smooth hypot q_min cutoff + nu_max=60 Ha + continuous 1/nu^2 tail + "
            "eps_ir=1e-10..1e-11; faulty flat-plateau Bozier figure DOS removed and replaced with "
            "peak-resolved 19e- Bozier-NF-matched DOS (NF=1.675 st/eV/spin, sig_bozNF="
            f"{sig_bozNF:.4f} eV)."
        ),
        "grid_std_Ne": int(len(e_eV)),
        "sig_bozNF_eV": round(sig_bozNF, 5),
        "dos_diag": {
            k: {
                "occ": v["occ"],
                "NF_spin_eV": round(float(v["NF_Ha"] / HA_TO_EV), 4),
                "peak_spin_eV": v["peak_spin_eV"],
                "mu_stat": round(float(v["NF_Ha"] * W_stat_ef_Ha), 4),
            }
            for k, v in dos_grids.items()
        },
        "sweep": {},
    }

    # Static baselines (cDOS + Sanna + peak-resolved Bozier-NF)
    e_c, w_c = build_energy_grid(-2.0, 2.0, n_fine=40, n_coarse=40, ef_win_eV=0.5)
    N_F_boz_ref = 1.675 * HA_TO_EV
    s_cdos = FullBandwidthEliashberg(
        e_c, w_c, np.full_like(e_c, N_F_boz_ref), har["w_meV"], har["a2f"],
        lambda nu: np.full((len(nu), len(e_c), len(e_c)), 0.16 / N_F_boz_ref),
        np.full((len(e_c), len(e_c)), 0.16 / N_F_boz_ref),
        N_F_Ha=N_F_boz_ref, wmax_ir=2.0, eps_ir=1e-10,
    )
    tc_cdos, _ = s_cdos.find_tc("mu_star", "stat_no_chi", mu_star_val=0.16, T_lo=50.0, T_hi=220.0, tol_K=0.1)
    results["cDOS_mu016_Tc_K"] = round(tc_cdos, 2)
    print(f"\n=== Mg2IrH6 1. Static baselines (cDOS mu*=0.16: {tc_cdos:.2f} K) ===", flush=True)

    for dkey, rkey in [("sanna", "static_sanna"), ("bozNF", "static_bozNF")]:
        print(f"  [{rkey}]", flush=True)
        s_st = FullBandwidthEliashberg(
            e_Ha, w_Ha, dos_grids[dkey]["N_Ha"], har["w_meV"], har["a2f"],
            lambda nu: np.broadcast_to(W_stat_Ha, (len(nu), len(e_eV), len(e_eV))).copy(),
            W_stat_Ha, N_F_Ha=dos_grids[dkey]["NF_Ha"], wmax_ir=2.0, eps_ir=1e-10,
        )
        results[rkey] = run_modes(
            s_st,
            [
                ("ph_only", "ph_only", "ph", None),
                ("mu*_0.16", "mu_star", "stat_no_chi", 0.16),
                ("stat_no_chi", "stat", "stat_no_chi", None),
                ("stat_w_chi", "stat", "stat_w_chi", None),
            ],
            T_lo=20.0, T_hi=220.0,
        )

    modes_all = [
        ("stat_no_chi", "stat", "stat_no_chi", None),
        ("stat_w_chi",  "stat", "stat_w_chi",  None),
        ("dyn_pair",    "dyn",  "ph",          None),
        ("dyn_pair_Z",  "dyn",  "dyn_Z",       None),
        ("dyn_G0W0",    "dyn",  "dyn_G0W0",    None),
        ("dyn_full",    "dyn",  "dyn_full",    None),
        ("dyn_chi_sub", "dyn",  "dyn_chi_sub", None),
        ("dyn_qp_disp", "dyn",  "dyn_qp_disp", None),
        ("dyn_chi_qp",  "dyn",  "dyn_chi_qp",  None),
    ]
    modes_core = [m for m in modes_all if m[0] in (
        "stat_no_chi", "stat_w_chi", "dyn_pair", "dyn_pair_Z",
        "dyn_full", "dyn_chi_sub", "dyn_qp_disp", "dyn_chi_qp",
    )]

    configs = [
        ("A_mb2.5_eps3",          "two_comp_rpa", 2.5, 3.0, False, None, "har", "sanna",    modes_core),
        ("A_mb2.5_eps5",          "two_comp_rpa", 2.5, 5.0, False, None, "har", "sanna",    modes_all),
        ("A_mb2.5_eps8",          "two_comp_rpa", 2.5, 8.0, False, None, "har", "sanna",    modes_core),
        ("A_mb2.5_eps5_LF",       "two_comp_rpa", 2.5, 5.0, True,  None, "har", "sanna",    modes_core),
        ("A_mb2.5_eps5_anh",      "two_comp_rpa", 2.5, 5.0, False, None, "anh", "sanna",    modes_core),
        ("A_mb2.5_eps5_bozNF",    "two_comp_rpa", 2.5, 5.0, False, None, "har", "bozNF",    modes_all),
        ("A_mb2.5_eps5_broad010", "two_comp_rpa", 2.5, 5.0, False, None, "har", "broad010", modes_core),
        ("A_mb2.5_eps5_broad015", "two_comp_rpa", 2.5, 5.0, False, None, "har", "broad015", modes_core),
        ("B_mb2.5_eps5",          "eff_ueg",      2.5, 5.0, False, None, "har", "sanna",    modes_all),
        ("B_mb2.5_eps5_bozNF",    "eff_ueg",      2.5, 5.0, False, None, "har", "bozNF",    modes_core),
        ("C_wpc0.8",              "two_pole_gpp", 2.5, 5.0, False, 0.8,  "har", "sanna",    modes_core),
        ("C_wpc1.5",              "two_pole_gpp", 2.5, 5.0, False, 1.5,  "har", "sanna",    modes_all),
        ("C_wpc2.5",              "two_pole_gpp", 2.5, 5.0, False, 2.5,  "har", "sanna",    modes_core),
        ("C_wpc4.0",              "two_pole_gpp", 2.5, 5.0, False, 4.0,  "har", "sanna",    modes_core),
    ]

    _SHARED.clear()
    _SHARED.update({
        "e_Ha": e_Ha, "w_Ha": w_Ha, "e_eV": e_eV,
        "W_stat_Ha": W_stat_Ha, "W_stat_ef_Ha": W_stat_ef_Ha,
        "dos_grids": dos_grids,
        "har": {"w_meV": har["w_meV"], "a2f": har["a2f"]},
        "anh": {"w_meV": anh["w_meV"], "a2f": anh["a2f"]},
    })

    print(f"\n=== Mg2IrH6 2. Dynamical model sweep ({len(configs)} configs, workers={n_workers}) ===", flush=True)
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            out_list = list(ex.map(_run_one_config, configs))
    else:
        out_list = []
        for c in configs:
            cname_c, entry_c = _run_one_config(c)
            out_list.append((cname_c, entry_c))
            m_c = entry_c["modes"]
            print(f"  done [{cname_c:21s}] full={m_c['dyn_full']['Tc_K']:5.2f} qp_disp={m_c['dyn_qp_disp']['Tc_K']:5.2f} chi_qp={m_c['dyn_chi_qp']['Tc_K']:6.2f}", flush=True)

    for cname, entry in out_list:
        results["sweep"][cname] = entry
        m = entry["modes"]
        sn, sw, df, dc = m["stat_no_chi"]["Tc_K"], m["stat_w_chi"]["Tc_K"], m["dyn_full"]["Tc_K"], m["dyn_chi_sub"]["Tc_K"]
        dq, do = m["dyn_qp_disp"]["Tc_K"], m["dyn_chi_qp"]["Tc_K"]
        print(
            f"  [{cname:21s}] dos={entry['dos']:8s} stat={sn:5.2f} stat_chi={sw:5.2f} "
            f"dyn_full={df:5.2f} ({100*(df-sn)/sn:+5.1f}%/{100*(df-sw)/sw:+5.1f}%) "
            f"chi_sub={dc:5.2f} ({100*(dc-sn)/sn:+5.1f}%) "
            f"qp_disp={dq:5.2f} ({100*(dq-sn)/sn:+5.1f}%) "
            f"chi_qp={do:6.2f} ({100*(do-sn)/sn:+5.1f}%)",
            flush=True,
        )

    print(f"\n=== Mg2IrH6 3. Fine convergence tests (Ne=180, wmax=25 Ha, eps=1e-11) ===", flush=True)
    fine_tasks = []
    for dkey, rkey in [("sanna", "convergence_fine"), ("bozNF", "convergence_fine_bozNF")]:
        ef_Ha, wf_Ha, Nf_Ha = build_exact_binned_grid(make_segs("fine"), dos_fns[dkey])
        ef_eV = ef_Ha * HA_TO_EV
        mf = ef_eV <= 0.0
        occ_f = round(float(2.0 * np.sum(wf_Ha[mf] * Nf_Ha[mf])), 5)
        W_sf = interp_W_band_aligned(boz_W["e_eV"], boz_W["W_eV"], ef_eV, smooth_px=1.5)
        fine_tasks.append((rkey, ef_Ha, wf_Ha, Nf_Ha, ef_eV, occ_f, W_sf, dos_grids[dkey]["NF_Ha"], modes_core))

    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=min(n_workers, len(fine_tasks))) as ex:
            fine_out = list(ex.map(_run_fine_job, fine_tasks))
    else:
        fine_out = [_run_fine_job(ft) for ft in fine_tasks]

    for rkey, entry in fine_out:
        results[rkey] = entry
        m = entry["modes"]
        sn, sw, df, dc = m["stat_no_chi"]["Tc_K"], m["stat_w_chi"]["Tc_K"], m["dyn_full"]["Tc_K"], m["dyn_chi_sub"]["Tc_K"]
        dq, do = m["dyn_qp_disp"]["Tc_K"], m["dyn_chi_qp"]["Tc_K"]
        print(
            f"  FINE [{rkey:22s}] Ne={entry['Ne']} occ={entry['occ']:.5f} "
            f"stat={sn:5.2f} dyn_full={df:5.2f} ({100*(df-sn)/sn:+5.1f}%) "
            f"chi_sub={dc:5.2f} ({100*(dc-sn)/sn:+5.1f}%) "
            f"qp_disp={dq:5.2f} ({100*(dq-sn)/sn:+5.1f}%) "
            f"chi_qp={do:6.2f} ({100*(do-sn)/sn:+5.1f}%)",
            flush=True,
        )

    # 4. Self-energy anatomy & m*_el crossover scan on A_mb2.5_eps5 (Sanna & bozNF) and B_mb2.5_eps5
    print("\n=== Mg2IrH6 4. Self-energy anatomy & m*_el crossover scan ===", flush=True)
    def _slope0(e_arr, y_arr, hw_eV=0.02):
        hw = hw_eV / HA_TO_EV
        return float((np.interp(hw, e_arr, y_arr) - np.interp(-hw, e_arr, y_arr)) / (2.0 * hw))

    anatomy = {}
    for aname, mod, dkey in [("A_mb2.5_eps5", "two_comp_rpa", "sanna"), ("A_mb2.5_eps5_bozNF", "two_comp_rpa", "bozNF"), ("B_mb2.5_eps5", "eff_ueg", "sanna")]:
        Wf_a, Vb_a, _ = make_W_func_mg_tail(e_eV, W_stat_Ha, 2.5, 5.0, model=mod, q_mode="energy_dep")
        sa = FullBandwidthEliashberg(
            e_Ha, w_Ha, dos_grids[dkey]["N_Ha"], har["w_meV"], har["a2f"],
            Wf_a, Vb_a, N_F_Ha=dos_grids[dkey]["NF_Ha"], wmax_ir=12.0, eps_ir=1e-10,
        )
        ir = sa._build_ir(40.0)
        dWC_tau, Wph_tau, V_inst = sa._kernels_tau(ir, "dyn")
        Sigma, G, mu_F, info = sa.solve_normal(ir, "dyn_full", Wph_tau, dWC_tau, V_inst, W_stat_mat=sa.W_stat)
        n_e = sa._calc_n_e(ir, G, Sigma[-1].real, mu_F)
        w1, w2 = ir["wnF"][0], ir["wnF"][1]
        S_ph = sa._sigma_from_G(ir, G, n_e, Wph_tau, None, None, keep_chi=True)
        chi_c_0 = (Sigma - S_ph)[0].real - ((Sigma - S_ph)[1].real - (Sigma - S_ph)[0].real) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
        sig_x = -(V_inst @ (sa.wtN * n_e))
        sig_sex = -(sa.W_stat @ (sa.wtN * n_e))
        mv = e_eV < -2.5
        mc = ~mv
        sig_x_v = -(V_inst[:, mv] @ (sa.wtN[mv] * n_e[mv]))
        sig_x_c = -(V_inst[:, mc] @ (sa.wtN[mc] * n_e[mc]))
        anatomy[aname] = {
            "Z_c": round(float(1.0 - info["dSw_c"]), 4),
            "d_chi_c_de": round(_slope0(sa.e, chi_c_0), 4),
            "mstar_el": round(float((1.0 - info["dSw_c"]) / (1.0 + _slope0(sa.e, chi_c_0))), 4),
            "d_sig_x_de": round(_slope0(sa.e, sig_x), 4),
            "d_sig_x_val_de": round(_slope0(sa.e, sig_x_v), 4),
            "d_sig_x_cond_de": round(_slope0(sa.e, sig_x_c), 4),
            "d_chi_corr_de": round(_slope0(sa.e, chi_c_0 - sig_x), 4),
            "d_sig_sex_de": round(_slope0(sa.e, sig_sex), 4),
            "d_chi_minus_sex_de": round(_slope0(sa.e, chi_c_0 - sig_sex), 4),
        }
    results["chi_anatomy"] = anatomy

    results["mstar_el_scan"] = {}
    Wf_s, Vb_s, _ = make_W_func_mg_tail(e_eV, W_stat_Ha, 2.5, 5.0, model="two_comp_rpa", q_mode="energy_dep")
    for cname_s, dkey in [("A_mb2.5_eps5", "sanna"), ("A_mb2.5_eps5_bozNF", "bozNF")]:
        sn_ref = results["sweep"][cname_s]["modes"]["stat_no_chi"]["Tc_K"]
        scan_rows = []
        for ms_t in [0.50, 0.60, 0.70, 0.75, 0.80, 0.90, 1.00, 1.20]:
            s_ms = FullBandwidthEliashberg(
                e_Ha, w_Ha, dos_grids[dkey]["N_Ha"], har["w_meV"], har["a2f"],
                Wf_s, Vb_s, N_F_Ha=dos_grids[dkey]["NF_Ha"],
                wmax_ir=12.0, eps_ir=1e-10, mstar_el_target=ms_t,
            )
            tc_ms, info_ms = s_ms.find_tc("dyn", "dyn_chi_mstar", T_lo=5.0, T_hi=280.0, tol_K=0.1)
            scan_rows.append({
                "mstar_el_target": ms_t,
                "Tc_K": round(tc_ms, 2),
                "pct_vs_stat_no_chi": round(100.0 * (tc_ms - sn_ref) / sn_ref, 2),
                "dSw_c": round(info_ms["dSw_c"], 4),
                "dSe": round(info_ms["dSe"], 4),
                "mstar_el": round(info_ms["mstar_el"], 4),
            })
            print(f"  [{cname_s}] m*_el={ms_t:.2f}: Tc={tc_ms:6.2f} K ({100*(tc_ms-sn_ref)/sn_ref:+5.1f}%)", flush=True)
        results["mstar_el_scan"][cname_s] = scan_rows

    results["elapsed_total_s"] = round(time.time() - t0, 1)
    out_path = os.path.join(DATA_DIR, "mg2irh6_fixed_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nDone Mg2IrH6 FIXED in {results['elapsed_total_s']} s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
