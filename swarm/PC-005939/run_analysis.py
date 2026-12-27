"""Master reproducible analysis script for PC-005939:
Exact flux-conserving 6-term attribution of the 2014 EUV coronal-hole vs PFSS open-flux discrepancy
across Carrington Rotations CR 2151-2158 (June-December 2014) using matched SDO/HMI, SDO/AIA 193 A,
ADAPT-GONG, PSI 3D thermodynamic MHD (MAS-T) & polytropic MHD (MAS-P), PSI CHD, and NASA OMNI2 data.

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 submission/PC-005939/run_analysis.py
"""

import json
import os
import struct
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from io_solar import (
    WB_PER_G_RSUN2,
    MAS_B0_GAUSS,
    make_uniform_grid,
    read_hdf4_sds,
    load_mas_br_r0,
    load_hmi_synoptic,
    load_adapt_gong,
    load_aia193_synoptic,
    balance_monopole,
    compute_omni_omf,
)
from pfss_solver import (
    sht_forward_br,
    pfss_synthesize_3d,
    pfss_source_surface_flux,
    trace_pfss_grid,
    trace_mas_grid,
    mas_outer_open_flux,
    run_analytic_pfss_tests,
)
from euv_masks import (
    correct_limb_brightening,
    periodic_connected_components,
    periodic_dilate,
    ezseg_dual_threshold,
    compute_euv_ch_flux_estimator,
)

DATA_DIR = "./.tmp/PC-005939/data"
OUT_DIR = "./submission/PC-005939"
CRS = list(range(2151, 2159))
RSS_LIST = [1.6, 1.9, 2.2, 2.5, 2.8, 3.1]  # exact 6 source-surface heights of Heinemann+24


def load_mas_cube(prefix):
    """Load staggered 3D PSI MAS (br002, bt002, bp002) HDF4 cubes and verify discrete div B = 0."""
    br3, sc_r = read_hdf4_sds(f"{prefix}br002.hdf")
    bt3, sc_t = read_hdf4_sds(f"{prefix}bt002.hdf")
    bp3, sc_p = read_hdf4_sds(f"{prefix}bp002.hdf")
    # Compute Yee-mesh div B diagnostic on interior cells
    r_f, r_c = sc_r[2], sc_t[2]
    t_f, t_c = sc_t[1], sc_r[1]
    p_f, p_c = sc_p[0], sc_r[0]
    ip, it, ir = slice(1, len(p_c) - 1), slice(2, len(t_c) - 2), slice(5, len(r_c) - 5)
    dr = r_f[6 : len(r_c) - 4] - r_f[5 : len(r_c) - 5]
    dt = t_f[3 : len(t_c) - 1] - t_f[2 : len(t_c) - 2]
    dp = p_f[2 : len(p_c)] - p_f[1 : len(p_c) - 1]
    rc = r_c[ir][None, None, :]
    tc = t_c[it][None, :, None]
    d_r = (r_f[6 : len(r_c) - 4] ** 2 * br3[ip, it, 6 : len(r_c) - 4] - r_f[5 : len(r_c) - 5] ** 2 * br3[ip, it, 5 : len(r_c) - 5]) / (rc ** 2 * dr[None, None, :])
    d_t = (np.sin(t_f[3 : len(t_c) - 1])[None, :, None] * bt3[ip, 3 : len(t_c) - 1, ir] - np.sin(t_f[2 : len(t_c) - 2])[None, :, None] * bt3[ip, 2 : len(t_c) - 2, ir]) / (rc * np.sin(tc) * dt[None, :, None])
    d_p = (bp3[2 : len(p_c), it, ir] - bp3[1 : len(p_c) - 1, it, ir]) / (rc * np.sin(tc) * dp[:, None, None])
    divB = np.abs(d_r + d_t + d_p) / (np.abs(d_r) + np.abs(d_t) + np.abs(d_p) + 1e-12)
    return {
        "br3": br3, "sc_r": sc_r,
        "bt3": bt3, "sc_t": sc_t,
        "bp3": bp3, "sc_p": sc_p,
        "divB_median_rel": float(np.median(divB)),
        "divB_p99_rel": float(np.percentile(divB, 99)),
    }


def flux_in_mask(br, weights, mask, signed=False):
    """Integrate B_r (or |B_r|) over boolean mask in 10^14 Wb."""
    if not np.any(mask):
        return 0.0
    if signed:
        return float(np.sum(br[mask] * weights[mask]) * WB_PER_G_RSUN2 / 1e14)
    return float(np.sum(np.abs(br[mask]) * weights[mask]) * WB_PER_G_RSUN2 / 1e14)


def decompose_gap(br, weights, th, aia_corr, i_qs, ch_mask, ch_lbl, n_holes,
                  pfss_open, mas_open, phi_ss_exact, phi_mas_outer, halo_px=5):
    """Exact, flux-conserving decomposition of Phi_PFSS_foot - Phi_EUV AND Phi_MAS_foot - Phi_EUV.

    Mathematical identity (holds to machine precision on footpoint fluxes, with Gauss-law residual
    epsilon_Gauss = |Phi_foot - Phi_SS| / Phi_SS reported explicitly):
      Phi_PFSS_foot - Phi_EUV
        = dPhi_est_within_mask
        + dPhi_missed_polar          (M^c & O_P & O_M & |lat| > 60 deg)
        + dPhi_missed_AR_bright      (M^c & O_P & O_M & |lat| <= 60 deg & [I > I_QS or |Br| > 25 G])
        + dPhi_missed_edge_corridor  (M^c & O_P & O_M & |lat| <= 60 deg & remaining intermediate/quiet)
        + dPhi_PFSS_false_open_out   (M^c & O_P & O_M^c)

    Sub-decompositions also computed:
      - Inside EUV mask: open-flux in M, closed-loop flux in M (PFSS & MAS), signed net flux per hole
        split into open vs closed contributions (connecting directly to Heinemann+26 high loops).
      - Missed intermediate/quiet split into CH-boundary halo (within 5 deg of M) vs detached corridors.
      - PFSS false-closed error (O_P^c & O_M), split into inside-M vs outside-M.
      - Exact EUV vs MAS-T decomposition (independent of PFSS!).
    """
    lat_deg = np.abs(90.0 - np.rad2deg(th))[:, None]
    is_polar = np.broadcast_to(lat_deg > 60.0, br.shape)
    is_ar_bright = (~is_polar) & ((aia_corr > i_qs) | (np.abs(br) > 25.0))
    is_ar_bright_euv_only = (~is_polar) & (aia_corr > i_qs)
    is_ar_strongB = (~is_polar) & (np.abs(br) > 25.0)
    is_halo = periodic_dilate(ch_mask, radius_px=halo_px) & (~ch_mask)

    est = compute_euv_ch_flux_estimator(br, weights, ch_lbl, n_holes)
    phi_euv = est["phi_euv_1e14Wb"]
    phi_pfss_foot = flux_in_mask(br, weights, pfss_open)
    phi_mas_foot = flux_in_mask(br, weights, mas_open)

    M = ch_mask
    Mc = ~ch_mask
    OP = pfss_open
    OM = mas_open

    # Exact disjoint partition of OP:
    # 1) M & OP
    phi_M_OP = flux_in_mask(br, weights, M & OP)
    dPhi_est = phi_M_OP - phi_euv  # exact within-mask estimator residual (cancellation vs closed-loop net flux)

    # Also compute exact breakdown of Phi_EUV = sum_i |Phi_{i,open} + Phi_{i,closed}|
    phi_M_OP_signed_sum = 0.0
    phi_M_closed_net_same_sign = 0.0
    phi_M_OP_cancel = 0.0
    for c in range(1, n_holes + 1):
        cm = (ch_lbl == c)
        f_tot = flux_in_mask(br, weights, cm, signed=True)
        f_op_s = flux_in_mask(br, weights, cm & OP, signed=True)
        f_op_u = flux_in_mask(br, weights, cm & OP, signed=False)
        f_cl_s = flux_in_mask(br, weights, cm & (~OP), signed=True)
        sgn = 1.0 if f_tot >= 0 else -1.0
        phi_M_OP_signed_sum += sgn * f_op_s
        phi_M_closed_net_same_sign += sgn * f_cl_s
        phi_M_OP_cancel += f_op_u - sgn * f_op_s
    # Exact check: phi_M_OP - phi_euv == phi_M_OP_cancel - phi_M_closed_net_same_sign

    # 2) Mc & OP & OM (genuinely open, confirmed by 3D MAS-T, missed by EUV mask)
    missed_conf = Mc & OP & OM
    dPhi_missed_polar = flux_in_mask(br, weights, missed_conf & is_polar)
    dPhi_missed_AR_bright = flux_in_mask(br, weights, missed_conf & is_ar_bright)
    dPhi_missed_AR_euv_only = flux_in_mask(br, weights, missed_conf & is_ar_bright_euv_only)
    dPhi_missed_AR_strongB = flux_in_mask(br, weights, missed_conf & is_ar_strongB)
    missed_rem = missed_conf & (~is_polar) & (~is_ar_bright)
    dPhi_missed_edge_halo = flux_in_mask(br, weights, missed_rem & is_halo)
    dPhi_missed_detached = flux_in_mask(br, weights, missed_rem & (~is_halo))
    dPhi_missed_edge_corridor = dPhi_missed_edge_halo + dPhi_missed_detached
    dPhi_missed_total_conf = dPhi_missed_polar + dPhi_missed_AR_bright + dPhi_missed_edge_corridor

    # 3) Mc & OP & (~OM): PFSS false-open outside EUV mask (and total PFSS false-open)
    dPhi_pfss_false_open_out = flux_in_mask(br, weights, Mc & OP & (~OM))
    dPhi_pfss_false_open_in = flux_in_mask(br, weights, M & OP & (~OM))
    dPhi_pfss_false_open_all = dPhi_pfss_false_open_out + dPhi_pfss_false_open_in

    # 4) (~OP) & OM: PFSS false-closed (open in 3D MAS-T, closed in PFSS)
    dPhi_pfss_false_closed_in = flux_in_mask(br, weights, M & (~OP) & OM)
    dPhi_pfss_false_closed_out = flux_in_mask(br, weights, Mc & (~OP) & OM)
    dPhi_pfss_false_closed_all = dPhi_pfss_false_closed_in + dPhi_pfss_false_closed_out

    # Identity closure check for PFSS_foot - EUV:
    gap_pfss = phi_pfss_foot - phi_euv
    sum_terms = dPhi_est + dPhi_missed_total_conf + dPhi_pfss_false_open_out
    identity_err = abs(gap_pfss - sum_terms)

    # Also exact EUV vs MAS-T decomposition (pure 3D MHD ground truth, no PFSS!)
    phi_M_OM = flux_in_mask(br, weights, M & OM)
    mas_missed = Mc & OM
    mas_missed_polar = flux_in_mask(br, weights, mas_missed & is_polar)
    mas_missed_AR_bright = flux_in_mask(br, weights, mas_missed & is_ar_bright)
    mas_missed_rem = mas_missed & (~is_polar) & (~is_ar_bright)
    mas_missed_halo = flux_in_mask(br, weights, mas_missed_rem & is_halo)
    mas_missed_detached = flux_in_mask(br, weights, mas_missed_rem & (~is_halo))

    # Open-field topology overlap (flux-weighted IoU between PFSS and MAS-T)
    phi_inter_PM = flux_in_mask(br, weights, OP & OM)
    phi_union_PM = flux_in_mask(br, weights, OP | OM)
    # Also EUV-vs-MAS flux-weighted recall/precision
    return {
        "phi_euv": phi_euv,
        "phi_euv_uns": est["phi_euv_unsigned_1e14Wb"],
        "euv_area_frac": est["area_frac"],
        "euv_n_holes": est["n_holes"],
        "phi_pfss_ss": float(phi_ss_exact),
        "phi_pfss_foot": phi_pfss_foot,
        "pfss_gauss_rel_err": float(abs(phi_pfss_foot - phi_ss_exact) / (phi_ss_exact + 1e-30)),
        "phi_mas_outer": float(phi_mas_outer),
        "phi_mas_foot": phi_mas_foot,
        "mas_gauss_rel_err": float(abs(phi_mas_foot - phi_mas_outer) / (phi_mas_outer + 1e-30)),
        "ratio_euv_to_pfss_ss": float(phi_euv / (phi_ss_exact + 1e-30)),
        "ratio_euv_to_pfss_foot": float(phi_euv / (phi_pfss_foot + 1e-30)),
        "ratio_euv_to_mas_outer": float(phi_euv / (phi_mas_outer + 1e-30)),
        "ratio_pfss_to_mas": float(phi_ss_exact / (phi_mas_outer + 1e-30)),
        # Exact 6-term decomposition of gap_pfss = phi_pfss_foot - phi_euv:
        "gap_pfss_minus_euv": gap_pfss,
        "dPhi_est_within_mask": dPhi_est,
        "dPhi_est_open_cancel": phi_M_OP_cancel,
        "dPhi_est_closed_net_same_sign": phi_M_closed_net_same_sign,
        "dPhi_missed_polar": dPhi_missed_polar,
        "dPhi_missed_AR_bright": dPhi_missed_AR_bright,
        "dPhi_missed_AR_euv_only": dPhi_missed_AR_euv_only,
        "dPhi_missed_AR_strongB": dPhi_missed_AR_strongB,
        "dPhi_missed_edge_halo": dPhi_missed_edge_halo,
        "dPhi_missed_detached": dPhi_missed_detached,
        "dPhi_missed_edge_corridor": dPhi_missed_edge_corridor,
        "dPhi_missed_total_conf": dPhi_missed_total_conf,
        "dPhi_pfss_false_open_out": dPhi_pfss_false_open_out,
        "dPhi_pfss_false_open_in": dPhi_pfss_false_open_in,
        "dPhi_pfss_false_open_all": dPhi_pfss_false_open_all,
        "dPhi_pfss_false_closed_in": dPhi_pfss_false_closed_in,
        "dPhi_pfss_false_closed_out": dPhi_pfss_false_closed_out,
        "dPhi_pfss_false_closed_all": dPhi_pfss_false_closed_all,
        "identity_closure_err": identity_err,
        # Pure MAS-T decomposition of phi_mas_foot - phi_euv:
        "gap_mas_minus_euv": phi_mas_foot - phi_euv,
        "mas_dPhi_est": phi_M_OM - phi_euv,
        "mas_missed_polar": mas_missed_polar,
        "mas_missed_AR_bright": mas_missed_AR_bright,
        "mas_missed_halo": mas_missed_halo,
        "mas_missed_detached": mas_missed_detached,
        # Flux-weighted topological agreement
        "pfss_mas_flux_iou": float(phi_inter_PM / (phi_union_PM + 1e-30)),
        "pfss_open_inside_euv_frac": float(phi_M_OP / (phi_pfss_foot + 1e-30)),
        "mas_open_inside_euv_frac": float(phi_M_OM / (phi_mas_foot + 1e-30)),
    }


def solve_pfss_on_grid(br, th, ph, weights, rss, lmax=90, nr=96, ds=0.01, cached_sht=None):
    """Run spectral PFSS + field-line tracing on balanced br(theta, phi)."""
    dmu = weights[:, 0] / (2.0 * np.pi / len(ph))
    if cached_sht is None:
        a_lm, P, dP = sht_forward_br(br, th, dmu, lmax)
    else:
        a_lm, P, dP = cached_sht
    phi_ss, Br_ss = pfss_source_surface_flux(a_lm, P, th, dmu, len(ph), rss)
    r_grid = np.geomspace(1.0, rss, nr)
    Br, Bt, Bp = pfss_synthesize_3d(a_lm, P, dP, th, ph, r_grid, rss)
    status, rmax = trace_pfss_grid(Br, Bt, Bp, r_grid, th, ph, rss, ds=ds)
    return {
        "phi_ss": float(phi_ss),
        "status": status,
        "rmax": rmax,
        "open": (status == 1) | (status == -1),
        "unresolved_frac": float(np.mean(status == 2)),
    }


def run_convergence_study():
    """Full convergence study on CR 2155 (peak surge + AR 12192) across l_max, grid size, RK4 ds, and MAS R_open."""
    print("\n================ STEP B: CONVERGENCE STUDY (CR 2155, R_ss=2.5) ================")
    cr = 2155
    rss = 2.5
    mas = load_mas_cube(f"{DATA_DIR}/cr{cr}_mast_")
    phi_mas_20, mas_mono, r_mas_20 = mas_outer_open_flux(mas["br3"], mas["sc_r"][0], mas["sc_t"][1], mas["sc_r"][2], 20.0)

    # 1. l_max convergence on 180x360 (relying on l_max=90, running 2 sizes beyond: 120, 150)
    th, ph, w = make_uniform_grid(180, 360)
    br_raw = load_mas_br_r0(f"{DATA_DIR}/cr{cr}_mast_br_r0.hdf", th, ph)
    br, _ = balance_monopole(br_raw, w)
    aia_raw, meta_aia = load_aia193_synoptic(f"{DATA_DIR}/cr{cr}_aia193.fits", th, ph)
    aia_c, i_qs, _ = correct_limb_brightening(aia_raw, th, float(meta_aia.get("B0_ROT", 6.73)))
    ch_mask, ch_lbl, n_h = ezseg_dual_threshold(aia_c, i_qs, w, seed_frac=0.32, outer_frac=0.52)
    st_mas, _ = trace_mas_grid(
        mas["br3"], mas["sc_r"][0], mas["sc_r"][1], mas["sc_r"][2],
        mas["bt3"], mas["sc_t"][0], mas["sc_t"][1], mas["sc_t"][2],
        mas["bp3"], mas["sc_p"][0], mas["sc_p"][1], mas["sc_p"][2],
        th, ph, r_open=20.0, ds=0.01,
    )
    mas_open = (st_mas == 1) | (st_mas == -1)

    lmax_table = []
    for lmax in [30, 45, 60, 90, 120, 150]:
        t0 = time.time()
        pf = solve_pfss_on_grid(br, th, ph, w, rss, lmax=lmax, nr=96, ds=0.01)
        dec = decompose_gap(br, w, th, aia_c, i_qs, ch_mask, ch_lbl, n_h, pf["open"], mas_open, pf["phi_ss"], phi_mas_20)
        row = {
            "lmax": lmax,
            "phi_ss": dec["phi_pfss_ss"],
            "phi_foot": dec["phi_pfss_foot"],
            "gauss_err": dec["pfss_gauss_rel_err"],
            "ratio_euv_pfss": dec["ratio_euv_to_pfss_ss"],
            "missed_polar": dec["dPhi_missed_polar"],
            "missed_AR_bright": dec["dPhi_missed_AR_bright"],
            "missed_edge_corridor": dec["dPhi_missed_edge_corridor"],
            "pfss_false_open_out": dec["dPhi_pfss_false_open_out"],
            "pfss_mas_iou": dec["pfss_mas_flux_iou"],
            "time_s": round(time.time() - t0, 2),
        }
        lmax_table.append(row)
        print(f"  lmax={lmax:3d}: Phi_SS={row['phi_ss']:.4f}, Phi_foot={row['phi_foot']:.4f} (err={100*row['gauss_err']:.2f}%), EUV/PFSS={row['ratio_euv_pfss']:.4f}, missed_pol={row['missed_polar']:.3f}, missed_AR={row['missed_AR_bright']:.3f}, false_open={row['pfss_false_open_out']:.3f} ({row['time_s']}s)")

    # 2. Grid resolution convergence (90x180, 180x360, 360x720 -> one size beyond 180x360!) at lmax=90
    grid_table = []
    for nt, nph, hpx in [(90, 180, 3), (180, 360, 5), (360, 720, 10)]:
        t0 = time.time()
        th_g, ph_g, w_g = make_uniform_grid(nt, nph)
        br_g, _ = balance_monopole(load_mas_br_r0(f"{DATA_DIR}/cr{cr}_mast_br_r0.hdf", th_g, ph_g), w_g)
        aia_g, meta_g = load_aia193_synoptic(f"{DATA_DIR}/cr{cr}_aia193.fits", th_g, ph_g)
        aia_cg, i_qsg, _ = correct_limb_brightening(aia_g, th_g, float(meta_g.get("B0_ROT", 6.73)))
        ch_mg, ch_lg, nh_g = ezseg_dual_threshold(aia_cg, i_qsg, w_g, seed_frac=0.32, outer_frac=0.52)
        pf_g = solve_pfss_on_grid(br_g, th_g, ph_g, w_g, rss, lmax=min(90, nt - 1), nr=96, ds=0.01)
        st_mg, _ = trace_mas_grid(
            mas["br3"], mas["sc_r"][0], mas["sc_r"][1], mas["sc_r"][2],
            mas["bt3"], mas["sc_t"][0], mas["sc_t"][1], mas["sc_t"][2],
            mas["bp3"], mas["sc_p"][0], mas["sc_p"][1], mas["sc_p"][2],
            th_g, ph_g, r_open=20.0, ds=0.01,
        )
        mo_g = (st_mg == 1) | (st_mg == -1)
        dec = decompose_gap(br_g, w_g, th_g, aia_cg, i_qsg, ch_mg, ch_lg, nh_g, pf_g["open"], mo_g, pf_g["phi_ss"], phi_mas_20, halo_px=hpx)
        row = {
            "grid": f"{nt}x{nph}",
            "phi_euv": dec["phi_euv"],
            "phi_pfss_ss": dec["phi_pfss_ss"],
            "phi_pfss_foot": dec["phi_pfss_foot"],
            "pfss_gauss_err": dec["pfss_gauss_rel_err"],
            "phi_mas_outer": dec["phi_mas_outer"],
            "phi_mas_foot": dec["phi_mas_foot"],
            "mas_gauss_err": dec["mas_gauss_rel_err"],
            "ratio_euv_pfss": dec["ratio_euv_to_pfss_ss"],
            "missed_polar": dec["dPhi_missed_polar"],
            "missed_AR_bright": dec["dPhi_missed_AR_bright"],
            "missed_edge_corridor": dec["dPhi_missed_edge_corridor"],
            "pfss_false_open_out": dec["dPhi_pfss_false_open_out"],
            "time_s": round(time.time() - t0, 2),
        }
        grid_table.append(row)
        print(f"  grid={row['grid']:7s}: EUV={row['phi_euv']:.4f}, PFSS_SS={row['phi_pfss_ss']:.4f}, PFSS_ft={row['phi_pfss_foot']:.4f} ({100*row['pfss_gauss_err']:.2f}%), MAS_ft={row['phi_mas_foot']:.4f} ({100*row['mas_gauss_err']:.2f}%), pol={row['missed_polar']:.3f}, AR={row['missed_AR_bright']:.3f}, false_op={row['pfss_false_open_out']:.3f} ({row['time_s']}s)")

    # 3. RK4 step size convergence ds in {0.02, 0.01, 0.005} for BOTH PFSS & MAS-T (180x360, lmax=90)
    ds_table = []
    dmu = w[:, 0] / (2.0 * np.pi / 360)
    cached_sht = sht_forward_br(br, th, dmu, 90)
    for ds in [0.02, 0.01, 0.005]:
        pf_d = solve_pfss_on_grid(br, th, ph, w, rss, lmax=90, nr=96, ds=ds, cached_sht=cached_sht)
        st_md, _ = trace_mas_grid(
            mas["br3"], mas["sc_r"][0], mas["sc_r"][1], mas["sc_r"][2],
            mas["bt3"], mas["sc_t"][0], mas["sc_t"][1], mas["sc_t"][2],
            mas["bp3"], mas["sc_p"][0], mas["sc_p"][1], mas["sc_p"][2],
            th, ph, r_open=20.0, ds=ds,
        )
        pf_ft = flux_in_mask(br, w, pf_d["open"])
        ms_ft = flux_in_mask(br, w, (st_md == 1) | (st_md == -1))
        row = {
            "ds": ds,
            "pfss_foot": pf_ft,
            "pfss_gauss_err": abs(pf_ft - pf_d["phi_ss"]) / pf_d["phi_ss"],
            "mas_foot": ms_ft,
            "mas_gauss_err": abs(ms_ft - phi_mas_20) / phi_mas_20,
        }
        ds_table.append(row)
        print(f"  ds={ds:.3f}: PFSS_foot={pf_ft:.4f} ({100*row['pfss_gauss_err']:.2f}%), MAS_foot={ms_ft:.4f} ({100*row['mas_gauss_err']:.2f}%)")

    # 4. MAS-T outer radius convergence R_open in {10, 15, 20, 25} R_sun
    ropen_table = []
    for r_op in [10.0, 15.0, 20.0, 25.0]:
        phi_out, mono, r_act = mas_outer_open_flux(mas["br3"], mas["sc_r"][0], mas["sc_t"][1], mas["sc_r"][2], r_op)
        st_mr, _ = trace_mas_grid(
            mas["br3"], mas["sc_r"][0], mas["sc_r"][1], mas["sc_r"][2],
            mas["bt3"], mas["sc_t"][0], mas["sc_t"][1], mas["sc_t"][2],
            mas["bp3"], mas["sc_p"][0], mas["sc_p"][1], mas["sc_p"][2],
            th, ph, r_open=r_op, ds=0.01,
        )
        ms_ft = flux_in_mask(br, w, (st_mr == 1) | (st_mr == -1))
        ropen_table.append({"r_open": r_op, "r_shell": r_act, "phi_outer": phi_out, "phi_foot": ms_ft, "gauss_err": abs(ms_ft - phi_out) / phi_out, "mono_ratio": mono})
        print(f"  MAS R_open={r_op:4.1f}: Phi_outer={phi_out:.4f}, Phi_foot={ms_ft:.4f} (err={100*abs(ms_ft-phi_out)/phi_out:.2f}%)")

    return {
        "cr": cr, "rss": rss,
        "mas_divB_median_rel": mas["divB_median_rel"],
        "mas_divB_p99_rel": mas["divB_p99_rel"],
        "lmax_convergence": lmax_table,
        "grid_convergence": grid_table,
        "ds_convergence": ds_table,
        "mas_ropen_convergence": ropen_table,
    }


def read_chd_mask_on_grid(path, th, ph):
    """Read PSI official CHD CHMAP HDF4 binary mask onto (th, ph)."""
    buf = open(path, "rb").read()
    dds, pos = [], 4
    while pos != 0 and pos < len(buf):
        ndd, next_off = struct.unpack(">HI", buf[pos : pos + 6]); pos += 6
        for _ in range(ndd):
            tag, ref, off, length = struct.unpack(">HHII", buf[pos : pos + 12]); pos += 12
            if tag != 1: dds.append((tag, ref, off, length))
        pos = next_off
    by_tag = {}
    for t, r, o, l in dds: by_tag.setdefault(t, []).append((r, o, l))
    sdds = []
    for r, o, l in by_tag[701]:
        rk = struct.unpack(">H", buf[o : o + 2])[0]
        dm = struct.unpack(f">{rk}I", buf[o + 2 : o + 2 + 4 * rk])
        sdds.append((r, rk, dm))
    best_sd = max(by_tag[702], key=lambda x: x[2])
    best_sdd = max(sdds, key=lambda x: np.prod(x[2]))
    dims = best_sdd[2]
    n = int(np.prod(dims))
    dt = {1: ">u1", 2: ">i2", 4: ">f4", 8: ">f8"}[best_sd[2] // n]
    raw = np.frombuffer(buf[best_sd[1] : best_sd[1] + best_sd[2]], dtype=dt).reshape(dims).astype(np.float64)
    ny, nx = raw.shape
    y_s = np.linspace(-1.0 + 1.0 / ny, 1.0 - 1.0 / ny, ny)
    x_s = np.linspace(np.pi / nx, 2.0 * np.pi - np.pi / nx, nx)
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    SINLAT = np.sin(0.5 * np.pi - TH)
    m = RegularGridInterpolator((y_s, x_s), ((raw >= 1) & (raw <= 9)).astype(float), method="nearest", bounds_error=False, fill_value=0.0)(np.stack([SINLAT, PH], axis=-1)) > 0.5
    return m


def run_full_2014_analysis():
    t_all = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    cr_meta = json.load(open(f"{DATA_DIR}/cr_meta.json"))

    # STEP A: Analytic limiting-case tests
    print("================ STEP A: ANALYTIC PFSS LIMITING-CASE TESTS ================")
    analytic = {}
    for nt, nph in [(90, 180), (180, 360), (360, 720)]:
        analytic[f"{nt}x{nph}"] = run_analytic_pfss_tests(rss=2.5, nt=nt, nph=nph, lmax=30)
        r = analytic[f"{nt}x{nph}"]
        print(f"  {nt}x{nph}: dip_GL_err={r['dipole_max_err_GL']:.2e}, dip_unif_Br={r['dipole_max_err_Br_uniform']:.2e}, quad_err={r['quadrupole_l2m1_max_err_uniform']:.2e}, phi_ss_err={r['dipole_phi_ss_rel_err']:.2e}, phi_foot_err={100*r['dipole_phi_foot_rel_err']:.3f}%, th_c={r['dipole_th_c_num_deg']:.2f} vs {r['dipole_th_c_exact_deg']:.2f}")
    json.dump(analytic, open(f"{OUT_DIR}/analytic_validation.json", "w"), indent=2)

    # STEP B: Convergence study
    conv = run_convergence_study()
    json.dump(conv, open(f"{OUT_DIR}/convergence.json", "w"), indent=2)

    # STEP C: OMNI2 1 AU OMF for CR 2151-2158
    omni = compute_omni_omf([f"{DATA_DIR}/omni2_2014.dat", f"{DATA_DIR}/omni2_2015.dat"], cr_meta, transit_lag_days=4.0)

    # STEP D: Full 8-rotation CR 2151-2158 flux budget across all 6 R_ss, 3 EUV mask regimes,
    #         4 magnetogram products, MAS-T vs MAS-P, PSI CHD direct check, and AR 12192 case study!
    print("\n================ STEP D: CR 2151-2158 FULL 6-TERM FLUX BUDGET ================")
    th, ph, w = make_uniform_grid(180, 360)
    dmu = w[:, 0] / (2.0 * np.pi / 360)
    lat_deg_1d = 90.0 - np.rad2deg(th)
    lon_deg_1d = np.rad2deg(ph)

    budget_all = {}
    calib_all = {}
    mhd_comp = {}
    euv_thresh_sweep = {}
    ar12192_report = {}

    for cr in CRS:
        t_cr = time.time()
        print(f"\n--- CR {cr} ({cr_meta[str(cr)]['t_start'][:10]} to {cr_meta[str(cr)]['t_stop'][:10]}) ---")
        # Load MAS-HMI boundary & MAS-T 3D cube
        br_mas_raw = load_mas_br_r0(f"{DATA_DIR}/cr{cr}_mast_br_r0.hdf", th, ph)
        br_mas, mono_mas_br0 = balance_monopole(br_mas_raw, w)
        mas = load_mas_cube(f"{DATA_DIR}/cr{cr}_mast_")
        phi_mas_20, mono_mas_20, r_mas_20 = mas_outer_open_flux(mas["br3"], mas["sc_r"][0], mas["sc_t"][1], mas["sc_r"][2], 20.0)
        st_mas, rmax_mas = trace_mas_grid(
            mas["br3"], mas["sc_r"][0], mas["sc_r"][1], mas["sc_r"][2],
            mas["bt3"], mas["sc_t"][0], mas["sc_t"][1], mas["sc_t"][2],
            mas["bp3"], mas["sc_p"][0], mas["sc_p"][1], mas["sc_p"][2],
            th, ph, r_open=20.0, ds=0.01,
        )
        mas_open = (st_mas == 1) | (st_mas == -1)

        # Load AIA 193 & build 3 calibrated EZSEG masks (strict, nominal, relaxed) + raw un-LB-corrected
        aia_raw, meta_aia = load_aia193_synoptic(f"{DATA_DIR}/cr{cr}_aia193.fits", th, ph)
        b0_deg = float(meta_aia.get("B0_ROT", 0.0))
        aia_c, i_qs, _ = correct_limb_brightening(aia_raw, th, b0_deg, beta=0.85)
        aia_nolb, i_qs_nolb, _ = correct_limb_brightening(aia_raw, th, b0_deg, beta=0.0)

        masks = {}
        for mname, src_img, iq, sf, of in [
            ("strict_028_048", aia_c, i_qs, 0.28, 0.48),
            ("nominal_032_052", aia_c, i_qs, 0.32, 0.52),
            ("relaxed_036_058", aia_c, i_qs, 0.36, 0.58),
            ("noLB_035_055", aia_nolb, i_qs_nolb, 0.35, 0.55),
        ]:
            mk, lb, nh = ezseg_dual_threshold(src_img, iq, w, seed_frac=sf, outer_frac=of)
            masks[mname] = (mk, lb, nh)

        # On CR 2153, ALSO include PSI official CHD 5950 mask directly!
        if cr == 2153:
            mk_chd = read_chd_mask_on_grid(f"{DATA_DIR}/chd_chm_5950.hdf", th, ph)
            lb_chd, nh_chd = periodic_connected_components(mk_chd)
            masks["psi_chd_official_5950"] = (mk_chd, lb_chd, nh_chd)

        # Precompute SHT once for MAS-HMI (lmax=90) and solve PFSS across ALL 6 R_ss!
        cached_sht = sht_forward_br(br_mas, th, dmu, lmax=90)
        pfss_by_rss = {}
        for rss in RSS_LIST:
            pfss_by_rss[rss] = solve_pfss_on_grid(br_mas, th, ph, w, rss, lmax=90, nr=96, ds=0.01, cached_sht=cached_sht)

        # Store full decomposition for nominal mask across all 6 R_ss, plus all masks at R_ss=2.5 and R_ss-mean!
        cr_entry = {
            "cr": cr,
            "t_start": cr_meta[str(cr)]["t_start"],
            "t_stop": cr_meta[str(cr)]["t_stop"],
            "b0_deg": b0_deg,
            "omni": omni[cr],
            "mas_divB_median_rel": mas["divB_median_rel"],
            "mas_phi_outer_20Rs": phi_mas_20,
            "mas_phi_foot": flux_in_mask(br_mas, w, mas_open),
            "mas_mono_ratio_20Rs": mono_mas_20,
            "mas_br0_raw_mono_ratio": mono_mas_br0,
            "by_rss_nominal": {},
            "by_mask_rss25": {},
            "heinemann_avg6_nominal": {},
        }
        mk_nom, lb_nom, nh_nom = masks["nominal_032_052"]
        for rss in RSS_LIST:
            dec = decompose_gap(br_mas, w, th, aia_c, i_qs, mk_nom, lb_nom, nh_nom,
                                pfss_by_rss[rss]["open"], mas_open, pfss_by_rss[rss]["phi_ss"], phi_mas_20)
            cr_entry["by_rss_nominal"][f"{rss:.1f}"] = dec

        # Compute Heinemann+24 6-height average for nominal mask
        avg_keys = [
            "phi_euv", "phi_pfss_ss", "phi_pfss_foot", "phi_mas_outer", "phi_mas_foot",
            "gap_pfss_minus_euv", "dPhi_est_within_mask", "dPhi_est_open_cancel", "dPhi_est_closed_net_same_sign",
            "dPhi_missed_polar", "dPhi_missed_AR_bright", "dPhi_missed_AR_euv_only", "dPhi_missed_AR_strongB",
            "dPhi_missed_edge_halo", "dPhi_missed_detached", "dPhi_missed_edge_corridor", "dPhi_missed_total_conf",
            "dPhi_pfss_false_open_out", "dPhi_pfss_false_open_all", "dPhi_pfss_false_closed_in",
            "dPhi_pfss_false_closed_out", "dPhi_pfss_false_closed_all",
            "gap_mas_minus_euv", "mas_dPhi_est", "mas_missed_polar", "mas_missed_AR_bright",
            "mas_missed_halo", "mas_missed_detached", "pfss_mas_flux_iou",
        ]
        for k in avg_keys:
            cr_entry["heinemann_avg6_nominal"][k] = float(np.mean([cr_entry["by_rss_nominal"][f"{r:.1f}"][k] for r in RSS_LIST]))
        cr_entry["heinemann_avg6_nominal"]["ratio_euv_to_pfss_avg6"] = (
            cr_entry["heinemann_avg6_nominal"]["phi_euv"] / cr_entry["heinemann_avg6_nominal"]["phi_pfss_ss"]
        )
        cr_entry["heinemann_avg6_nominal"]["ratio_euv_to_omni20h"] = (
            cr_entry["heinemann_avg6_nominal"]["phi_euv"] / omni[cr]["omf_20h_1e14Wb"]
        )
        cr_entry["heinemann_avg6_nominal"]["ratio_pfss_avg6_to_omni20h"] = (
            cr_entry["heinemann_avg6_nominal"]["phi_pfss_ss"] / omni[cr]["omf_20h_1e14Wb"]
        )

        # All EUV masks at R_ss=2.5
        for mname, (mk, lb, nh) in masks.items():
            cr_entry["by_mask_rss25"][mname] = decompose_gap(
                br_mas, w, th, aia_c, i_qs, mk, lb, nh,
                pfss_by_rss[2.5]["open"], mas_open, pfss_by_rss[2.5]["phi_ss"], phi_mas_20
            )

        # Continuous EUV brightness threshold sweep on CR 2153, 2155, 2156 (as in Iijima 2025!)
        if cr in (2153, 2155, 2156):
            sw = []
            for frac in [0.25, 0.35, 0.45, 0.55, 0.65, 0.80, 1.00, 1.50, 2.50, 100.0]:
                mk_s = np.isfinite(aia_c) & (aia_c < frac * i_qs)
                lb_s, nh_s = periodic_connected_components(mk_s)
                est_s = compute_euv_ch_flux_estimator(br_mas, w, lb_s, nh_s)
                sw.append({
                    "I_over_Iqs": frac,
                    "area_frac": est_s["area_frac"],
                    "phi_euv": est_s["phi_euv_1e14Wb"],
                    "frac_of_pfss25_open_captured": flux_in_mask(br_mas, w, mk_s & pfss_by_rss[2.5]["open"]) / flux_in_mask(br_mas, w, pfss_by_rss[2.5]["open"]),
                    "frac_of_mast_open_captured": flux_in_mask(br_mas, w, mk_s & mas_open) / flux_in_mask(br_mas, w, mas_open),
                    "ratio_euv_to_pfss25": est_s["phi_euv_1e14Wb"] / pfss_by_rss[2.5]["phi_ss"],
                })
            euv_thresh_sweep[str(cr)] = sw

        # Closed-loop apex height distribution inside EUV CHs (Heinemann+26 test!)
        in_ch_closed_pf25 = mk_nom & (~pfss_by_rss[2.5]["open"])
        in_ch_closed_mas = mk_nom & (~mas_open)
        cr_entry["inside_ch_topology_rss25"] = {
            "euv_ch_total_uns_flux": flux_in_mask(br_mas, w, mk_nom),
            "pfss25_open_flux_in_ch": flux_in_mask(br_mas, w, mk_nom & pfss_by_rss[2.5]["open"]),
            "pfss25_closed_flux_in_ch": flux_in_mask(br_mas, w, in_ch_closed_pf25),
            "pfss25_high_loops_gt1p3Rs_flux_in_ch": flux_in_mask(br_mas, w, in_ch_closed_pf25 & (pfss_by_rss[2.5]["rmax"] > 1.3)),
            "mas_open_flux_in_ch": flux_in_mask(br_mas, w, mk_nom & mas_open),
            "mas_closed_flux_in_ch": flux_in_mask(br_mas, w, in_ch_closed_mas),
            "pfss25_closed_but_mas_open_in_ch": flux_in_mask(br_mas, w, mk_nom & (~pfss_by_rss[2.5]["open"]) & mas_open),
        }

        budget_all[str(cr)] = cr_entry

        # Print crisp summary line for this CR
        d25 = cr_entry["by_rss_nominal"]["2.5"]
        avg6 = cr_entry["heinemann_avg6_nominal"]
        print(
            f"  OMF20h={omni[cr]['omf_20h_1e14Wb']:.2f} | MAS-T={phi_mas_20:.2f} (ft {cr_entry['mas_phi_foot']:.2f}, err {100*d25['mas_gauss_rel_err']:.2f}%) "
            f"| PFSS2.5={d25['phi_pfss_ss']:.2f} (avg6 {avg6['phi_pfss_ss']:.2f}) | EUV={d25['phi_euv']:.2f} "
            f"| EUV/PFSS2.5={100*d25['ratio_euv_to_pfss_ss']:.1f}% (avg6 {100*avg6['ratio_euv_to_pfss_avg6']:.1f}%)"
        )
        print(
            f"  R_ss=2.5 gap={d25['gap_pfss_minus_euv']:.2f}: est={d25['dPhi_est_within_mask']:+.2f}, "
            f"missed_pol={d25['dPhi_missed_polar']:.2f}, missed_AR/br={d25['dPhi_missed_AR_bright']:.2f}, "
            f"missed_edge={d25['dPhi_missed_edge_corridor']:.2f}, PFSS_false_open={d25['dPhi_pfss_false_open_out']:.2f} "
            f"(PFSS_false_closed_all={d25['dPhi_pfss_false_closed_all']:.2f}, IoU={d25['pfss_mas_flux_iou']:.3f})"
        )

        # Cross-magnetogram calibration audit across ALL 4 products at R_ss=2.5 (and 6-height avg for SS flux!)
        hmi_mr_raw, _ = load_hmi_synoptic(f"{DATA_DIR}/cr{cr}_hmi_mr.fits", th, ph)
        hmi_mr, mono_mr = balance_monopole(hmi_mr_raw, w)
        hmi_vec_raw, _ = load_hmi_synoptic(f"{DATA_DIR}/cr{cr}_hmi_vecB.fits", th, ph)
        hmi_vec, mono_vec = balance_monopole(hmi_vec_raw, w)
        adapt_12, fluxscal, _ = load_adapt_gong(f"{DATA_DIR}/cr{cr}_adapt.fts.gz", th, ph)
        adapt_mean_raw = adapt_12.mean(axis=0)
        adapt_mean, mono_ad = balance_monopole(adapt_mean_raw, w)
        adapt_unscaled = adapt_mean / fluxscal

        cal_cr = {}
        for pname, pbr, pmono in [
            ("MAS_HMI_polfil", br_mas, mono_mas_br0),
            ("HMI_LOS_Mr_720s", hmi_mr, mono_mr),
            ("HMI_Vector_Br", hmi_vec, mono_vec),
            ("ADAPT_GONG_raw", adapt_mean, mono_ad),
            ("ADAPT_GONG_unscaled", adapt_unscaled, mono_ad),
        ]:
            a_p, P_p, _ = sht_forward_br(pbr, th, dmu, lmax=90)
            phi_ss_25, _ = pfss_source_surface_flux(a_p, P_p, th, dmu, 360, 2.5)
            phi_ss_avg6 = float(np.mean([pfss_source_surface_flux(a_p, P_p, th, dmu, 360, r)[0] for r in RSS_LIST]))
            est_p = compute_euv_ch_flux_estimator(pbr, w, lb_nom, nh_nom)
            # Also dipole strength |g1| and polar flux |lat|>60 deg
            g10 = float(3.0 * np.sum(pbr * np.cos(th)[:, None] * w) / (4.0 * np.pi))
            pol_uns = flux_in_mask(pbr, w, np.broadcast_to(np.abs(lat_deg_1d)[:, None] > 60.0, pbr.shape))
            tot_uns = float(np.sum(np.abs(pbr) * w) * WB_PER_G_RSUN2 / 1e14)
            cal_cr[pname] = {
                "raw_monopole_ratio": float(pmono),
                "total_unsigned_phot_flux": tot_uns,
                "polar_gt60_unsigned_flux": pol_uns,
                "axial_dipole_g10_G": g10,
                "phi_euv": est_p["phi_euv_1e14Wb"],
                "phi_pfss_25": float(phi_ss_25),
                "phi_pfss_avg6": phi_ss_avg6,
                "ratio_euv_to_pfss25": float(est_p["phi_euv_1e14Wb"] / (phi_ss_25 + 1e-30)),
                "ratio_euv_to_pfss_avg6": float(est_p["phi_euv_1e14Wb"] / (phi_ss_avg6 + 1e-30)),
            }

        # ADAPT 12-realization ensemble spread on CR 2155 & 2156
        if cr in (2155, 2156):
            ens_euv, ens_pf25, ens_rat = [], [], []
            for k in range(adapt_12.shape[0]):
                bk, _ = balance_monopole(adapt_12[k], w)
                ak, Pk, _ = sht_forward_br(bk, th, dmu, lmax=90)
                p25, _ = pfss_source_surface_flux(ak, Pk, th, dmu, 360, 2.5)
                ep = compute_euv_ch_flux_estimator(bk, w, lb_nom, nh_nom)["phi_euv_1e14Wb"]
                ens_euv.append(ep); ens_pf25.append(p25); ens_rat.append(ep / p25)
            cal_cr["ADAPT_12_ensemble_spread"] = {
                "phi_euv_mean": float(np.mean(ens_euv)), "phi_euv_std": float(np.std(ens_euv, ddof=1)),
                "phi_pfss25_mean": float(np.mean(ens_pf25)), "phi_pfss25_std": float(np.std(ens_pf25, ddof=1)),
                "ratio_mean": float(np.mean(ens_rat)), "ratio_std": float(np.std(ens_rat, ddof=1)),
            }
        calib_all[str(cr)] = cal_cr

        # Polytropic MAS-P vs Thermodynamic MAS-T comparison on CR 2155 & 2156, and GONG MAS-T vs HMI MAS-T on CR 2154!
        if cr in (2155, 2156):
            masp = load_mas_cube(f"{DATA_DIR}/cr{cr}_masp_")
            phi_mp_20, _, _ = mas_outer_open_flux(masp["br3"], masp["sc_r"][0], masp["sc_t"][1], masp["sc_r"][2], 20.0)
            st_mp, _ = trace_mas_grid(
                masp["br3"], masp["sc_r"][0], masp["sc_r"][1], masp["sc_r"][2],
                masp["bt3"], masp["sc_t"][0], masp["sc_t"][1], masp["sc_t"][2],
                masp["bp3"], masp["sc_p"][0], masp["sc_p"][1], masp["sc_p"][2],
                th, ph, r_open=20.0, ds=0.01,
            )
            mp_open = (st_mp == 1) | (st_mp == -1)
            dec_mp = decompose_gap(br_mas, w, th, aia_c, i_qs, mk_nom, lb_nom, nh_nom,
                                   pfss_by_rss[2.5]["open"], mp_open, pfss_by_rss[2.5]["phi_ss"], phi_mp_20)
            mhd_comp[f"CR{cr}_MAST_vs_MASP"] = {
                "mast_phi_outer": phi_mas_20, "masp_phi_outer": phi_mp_20,
                "mast_masp_flux_iou": float(flux_in_mask(br_mas, w, mas_open & mp_open) / (flux_in_mask(br_mas, w, mas_open | mp_open) + 1e-30)),
                "masp_decomp_at_rss25": dec_mp,
            }
            print(f"  MAS-P check: Phi_MASP={phi_mp_20:.2f} vs MAS-T={phi_mas_20:.2f}, MAS-T/MAS-P IoU={mhd_comp[f'CR{cr}_MAST_vs_MASP']['mast_masp_flux_iou']:.3f}")

        if cr == 2154 and os.path.exists(f"{DATA_DIR}/cr2154_gong_mast_br002.hdf"):
            gmas = load_mas_cube(f"{DATA_DIR}/cr2154_gong_mast_")
            br_gmas, _ = balance_monopole(load_mas_br_r0(f"{DATA_DIR}/cr2154_gong_mast_br_r0.hdf", th, ph), w)
            phi_gm_20, _, _ = mas_outer_open_flux(gmas["br3"], gmas["sc_r"][0], gmas["sc_t"][1], gmas["sc_r"][2], 20.0)
            st_gm, _ = trace_mas_grid(
                gmas["br3"], gmas["sc_r"][0], gmas["sc_r"][1], gmas["sc_r"][2],
                gmas["bt3"], gmas["sc_t"][0], gmas["sc_t"][1], gmas["sc_t"][2],
                gmas["bp3"], gmas["sc_p"][0], gmas["sc_p"][1], gmas["sc_p"][2],
                th, ph, r_open=20.0, ds=0.01,
            )
            gm_open = (st_gm == 1) | (st_gm == -1)
            pf_gm = solve_pfss_on_grid(br_gmas, th, ph, w, 2.5, lmax=90, nr=96, ds=0.01)
            mhd_comp["CR2154_HMI_MAST_vs_GONG_MAST"] = {
                "hmi_mast_outer": phi_mas_20, "gong_mast_outer": phi_gm_20,
                "gong_decomp_rss25": decompose_gap(br_gmas, w, th, aia_c, i_qs, mk_nom, lb_nom, nh_nom, pf_gm["open"], gm_open, pf_gm["phi_ss"], phi_gm_20),
            }

        # Focused regional dissection for CR 2152 (min), 2155 (AR 12192 emergence), 2156 (AR 12192 peak), 2157 (plateau)
        if cr in (2152, 2155, 2156, 2157):
            # Locate strongest southern active region (AR 12192 in CR2155-2156: lat in [-30, 0], lon in [200, 300])
            LAT2, LON2 = np.meshgrid(lat_deg_1d, lon_deg_1d, indexing="ij")
            ar_box = (LAT2 >= -35.0) & (LAT2 <= 5.0) & (LON2 >= 210.0) & (LON2 <= 290.0)
            s_pole_belt = LAT2 <= -45.0
            n_pole_belt = LAT2 >= 45.0
            low_mid_nonAR = (np.abs(LAT2) < 45.0) & (~ar_box)
            ar12192_report[str(cr)] = {
                "ar12192_box_peak_absBr_G": float(np.max(np.abs(br_mas[ar_box]))),
                "ar12192_box_pfss25_open": flux_in_mask(br_mas, w, ar_box & pfss_by_rss[2.5]["open"]),
                "ar12192_box_mast_open": flux_in_mask(br_mas, w, ar_box & mas_open),
                "ar12192_box_euv_missed_mast_open": flux_in_mask(br_mas, w, ar_box & (~mk_nom) & mas_open),
                "south_gt45_pfss25_open": flux_in_mask(br_mas, w, s_pole_belt & pfss_by_rss[2.5]["open"]),
                "south_gt45_mast_open": flux_in_mask(br_mas, w, s_pole_belt & mas_open),
                "south_gt45_euv_in_open_mast": flux_in_mask(br_mas, w, s_pole_belt & mk_nom & mas_open),
                "south_gt45_euv_missed_mast": flux_in_mask(br_mas, w, s_pole_belt & (~mk_nom) & mas_open),
                "north_gt45_pfss25_open": flux_in_mask(br_mas, w, n_pole_belt & pfss_by_rss[2.5]["open"]),
                "north_gt45_mast_open": flux_in_mask(br_mas, w, n_pole_belt & mas_open),
                "north_gt45_euv_missed_mast": flux_in_mask(br_mas, w, n_pole_belt & (~mk_nom) & mas_open),
                "lowmid_other_pfss25_open": flux_in_mask(br_mas, w, low_mid_nonAR & pfss_by_rss[2.5]["open"]),
                "lowmid_other_mast_open": flux_in_mask(br_mas, w, low_mid_nonAR & mas_open),
                "lowmid_other_euv_missed_mast": flux_in_mask(br_mas, w, low_mid_nonAR & (~mk_nom) & mas_open),
            }
        print(f"  CR {cr} completed in {time.time() - t_cr:.1f}s")

    # Save all structured JSON outputs
    json.dump(budget_all, open(f"{OUT_DIR}/flux_budget_2014.json", "w"), indent=2)
    json.dump(calib_all, open(f"{OUT_DIR}/calibration_2014.json", "w"), indent=2)
    json.dump(mhd_comp, open(f"{OUT_DIR}/mhd_sensitivity.json", "w"), indent=2)
    json.dump(euv_thresh_sweep, open(f"{OUT_DIR}/euv_threshold_sweep.json", "w"), indent=2)
    json.dump(ar12192_report, open(f"{OUT_DIR}/regional_surge_2014.json", "w"), indent=2)
    print(f"\nALL DONE in {time.time() - t_all:.1f}s! Saved outputs to {OUT_DIR}/")


if __name__ == "__main__":
    run_full_2014_analysis()
