"""Stage 1: Mean-field Kerr nonlinearity in the 2D Lin-Yi-Xue (2023) quantum walk.

Runs sweeps for:
  1A. Hermitian (gx=gy=0) pure gap+ chiral edge wavepacket (even x+y sublattice):
      directionality/chirality, edge survival P_edge(t, g), escape time t*(g),
      band/bulk projection, norm conservation, long-time T=1000 decay laws, and
      both focusing/defocusing signs (g > 0 and g < 0).
  1B. Wavepacket width scaling (sigma_y = 2, 4, 8): tests peak-phase phi_0 vs total power g.
  1C. Non-Hermitian directional edge flow (gx=gy=0.1 and gx=0, gy=0.1):
      - Local site injection at (0,0) (exact Fig. 4f of arXiv:2212.00387):
        passive loss (bare Kerr) vs gain-compensated feedforward Kerr.
      - Pure gap+ and suppressed gap- edge wavepackets under normalized feedforward Kerr.
  1D. Bin-wise Kerr vs site-wise cross-Kerr comparison.
  1E. Spatial convergence check (Lx=31 vs 41 vs 51, Ly=301 vs 601).

Saves compact JSON summaries to data/meanfield_results.json
and selected time series to data/meanfield_timeseries.npz.
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from lyx_model import (
    apply_U_linear_inplace,
    build_exact_band_edge_wavepacket,
    make_phase_p,
    project_onto_edge_subspace,
    x_coords,
)

DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

GAP_PLUS_E0 = 0.848062079
GAP_MINUS_E0 = -0.848062079
VY_GAP_PLUS_0 = -0.666622  # verified from lyx_model.py


def project_even_sublattice(psi: np.ndarray, xs: np.ndarray, ys: np.ndarray) -> np.ndarray:
    """Restrict state to conserved bipartite sublattice (x + y) % 2 == 0 and renormalize."""
    mask = ((xs[:, None] + ys[None, :]) % 2) == 0
    out = np.where(mask[:, :, None], psi, 0.0)
    nrm = np.linalg.norm(out)
    if nrm == 0.0:
        raise ValueError("Empty projection onto even sublattice")
    return out / nrm


def unwrap_mean_y(prob_y: np.ndarray, ys: np.ndarray, prev_y: float | None) -> float:
    """Circular-safe mean y displacement for PBC y (accurate as long as width << Ly)."""
    ly = len(ys)
    if prev_y is None:
        return float(np.sum(prob_y * ys))
    dy = ys - prev_y
    dy = (dy + 0.5 * ly) % ly - 0.5 * ly
    return float(prev_y + np.sum(prob_y * dy))


def apply_kerr(psi: np.ndarray, g: float, cross_kerr: bool = False, normalized: bool = False) -> np.ndarray:
    if g == 0.0:
        return psi
    if normalized:
        norm2 = float(np.sum(np.abs(psi) ** 2))
        scale = g / max(norm2, 1e-300)
    else:
        scale = g
    if cross_kerr:
        intens = (np.abs(psi[:, :, 0]) ** 2 + np.abs(psi[:, :, 1]) ** 2)[:, :, None]
        return psi * np.exp(1j * scale * intens)
    return psi * np.exp(1j * scale * (np.abs(psi) ** 2))


def run_evolution(
    psi0: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    g: float,
    T: int,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    passive: bool = False,
    normalized_kerr: bool = False,
    cross_kerr: bool = False,
    record_proj_steps: tuple[int, ...] = (),
    record_every: int = 1,
    edge_w: int = 2,
    vy_ref: float = VY_GAP_PLUS_0,
    store_profile_steps: tuple[int, ...] = (),
) -> dict:
    phase_p = make_phase_p(xs, alpha0=1.0 / 3.0, domain_wall=True)
    psi = psi0.copy()
    edge_mask = np.abs(xs) <= edge_w
    edge_mask1 = np.abs(xs) <= 1
    edge_mask3 = np.abs(xs) <= 3
    ly = len(ys)

    ts = []
    P_edge = []
    P_edge1 = []
    P_edge3 = []
    P_neg = []  # edge probability y < y0_init (backward for gap- or forward for gap+)
    P_pos = []
    y_cm_all = []
    y_cm_edge = []
    x_cm_all = []
    ipr = []
    peak_i = []
    raw_norm2 = []
    projections = {}
    profiles = {}

    y0_init = float(np.sum(np.sum(np.abs(psi) ** 2, axis=(0, 2)) * ys) / np.sum(np.abs(psi) ** 2))
    prev_y_all = y0_init
    prev_y_edge = y0_init

    for t in range(T + 1):
        p_xy = np.abs(psi[:, :, 0]) ** 2 + np.abs(psi[:, :, 1]) ** 2
        n2 = float(p_xy.sum())
        pn = p_xy / max(n2, 1e-300)
        pe = float(pn[edge_mask, :].sum())
        pe1 = float(pn[edge_mask1, :].sum())
        pe3 = float(pn[edge_mask3, :].sum())
        prob_y = pn.sum(axis=0)
        prob_x = pn.sum(axis=1)
        yc = unwrap_mean_y(prob_y, ys, prev_y_all)
        prev_y_all = yc

        if pe > 1e-12:
            py_e = pn[edge_mask, :].sum(axis=0) / pe
            ye = unwrap_mean_y(py_e, ys, prev_y_edge)
            prev_y_edge = ye
            # Displacement relative to y0_init (circular)
            dy0 = (ys - y0_init + 0.5 * ly) % ly - 0.5 * ly
            pneg = float(pn[edge_mask, :][:, dy0 < -1.0].sum())
            ppos = float(pn[edge_mask, :][:, dy0 > 1.0].sum())
        else:
            ye = prev_y_edge
            pneg = 0.0
            ppos = 0.0

        if t % record_every == 0 or t == T:
            ts.append(t)
            P_edge.append(pe)
            P_edge1.append(pe1)
            P_edge3.append(pe3)
            P_neg.append(pneg)
            P_pos.append(ppos)
            y_cm_all.append(yc)
            y_cm_edge.append(ye)
            x_cm_all.append(float(np.sum(prob_x * xs)))
            ipr.append(float(np.sum(pn ** 2)))
            peak_i.append(float(np.max(np.abs(psi) ** 2)) / (n2 if normalized_kerr else 1.0))
            raw_norm2.append(n2)

        if t in record_proj_steps:
            projections[str(t)] = project_onto_edge_subspace(psi, xs)
        if t in store_profile_steps:
            profiles[str(t)] = pn.astype(np.float32)

        if t < T:
            psi = apply_kerr(psi, g, cross_kerr=cross_kerr, normalized=normalized_kerr)
            psi = apply_U_linear_inplace(
                psi, phase_p, gamma_x=gamma_x, gamma_y=gamma_y,
                pbc_x=False, pbc_y=True, passive=passive,
            )

    ts_arr = np.array(ts)
    pe_arr = np.array(P_edge)
    y_arr = np.array(y_cm_all)
    ye_arr = np.array(y_cm_edge)

    def first_below(thr: float) -> int | None:
        idx = np.where(pe_arr < thr)[0]
        return int(ts_arr[idx[0]]) if len(idx) > 0 else None

    v_mean_all = float((y_arr[-1] - y_arr[0]) / T)
    v_mean_edge = float((ye_arr[-1] - ye_arr[0]) / T)
    # Late-time velocity over second half
    half = len(ts_arr) // 2
    v_late_all = float((y_arr[-1] - y_arr[half]) / max(ts_arr[-1] - ts_arr[half], 1))
    v_late_edge = float((ye_arr[-1] - ye_arr[half]) / max(ts_arr[-1] - ts_arr[half], 1))

    # Estimate exponential decay rate of P_edge over [T//4, T] if decaying
    t_fit = ts_arr[len(ts_arr) // 4 :]
    p_fit = np.clip(pe_arr[len(ts_arr) // 4 :], 1e-12, 1.0)
    slope_log = float(np.polyfit(t_fit, np.log(p_fit), 1)[0])
    # Fit power-law slope in log-log over [max(20, T//10), T]
    mask_pl = ts_arr >= max(20, T // 10)
    slope_pl = float(np.polyfit(np.log(ts_arr[mask_pl]), np.log(np.clip(pe_arr[mask_pl], 1e-12, 1.0)), 1)[0])

    return {
        "ts": ts_arr,
        "P_edge": pe_arr,
        "P_edge1": np.array(P_edge1),
        "P_edge3": np.array(P_edge3),
        "P_neg": np.array(P_neg),
        "P_pos": np.array(P_pos),
        "y_cm_all": y_arr,
        "y_cm_edge": ye_arr,
        "x_cm_all": np.array(x_cm_all),
        "ipr": np.array(ipr),
        "peak_i": np.array(peak_i),
        "raw_norm2": np.array(raw_norm2),
        "summary": {
            "g": float(g),
            "T": int(T),
            "P_edge_final": float(pe_arr[-1]),
            "P_edge1_final": float(P_edge1[-1]),
            "P_edge3_final": float(P_edge3[-1]),
            "P_edge_min": float(pe_arr.min()),
            "P_neg_final": float(P_neg[-1]),
            "P_pos_final": float(P_pos[-1]),
            "t_star_90": first_below(0.90),
            "t_star_80": first_below(0.80),
            "t_star_50": first_below(0.50),
            "t_star_20": first_below(0.20),
            "v_mean_all": v_mean_all,
            "v_late_all": v_late_all,
            "v_mean_edge": v_mean_edge,
            "v_late_edge": v_late_edge,
            "chirality_all": float(v_mean_all / vy_ref),
            "chirality_late_all": float(v_late_all / vy_ref),
            "chirality_late_edge": float(v_late_edge / vy_ref),
            "y_cm_final": float(y_arr[-1]),
            "x_cm_final": float(x_cm_all[-1]),
            "ipr_init": float(ipr[0]),
            "ipr_final": float(ipr[-1]),
            "ipr_max": float(np.max(ipr)),
            "peak_init": float(peak_i[0]),
            "peak_final": float(peak_i[-1]),
            "peak_max": float(np.max(peak_i)),
            "norm_err_max": float(np.max(np.abs(np.array(raw_norm2) - raw_norm2[0]))),
            "log_decay_slope": slope_log,
            "powerlaw_slope": slope_pl,
            "raw_norm2_final": float(raw_norm2[-1]),
            "projections": projections,
        },
        "profiles": profiles,
    }


def main():
    t0 = time.time()
    out = {"model": "Lin-Yi-Xue (2023) arXiv:2212.00387 U = M_y S_y P C M_x S_x C, alpha0=1/3 DW at x=0"}

    # --- 1A: Hermitian pure gap+ wavepacket (sigma_y=4.0, even sublattice) ---
    print("=== 1A: Hermitian gap+ chiral edge wavepacket sweep ===")
    nx_h, ly, T = 20, 321, 400  # Lx=41, Ly=321 (> 0.67 * 400 = 268 so zero wrap-around!)
    psi_raw, xs, ys, _ = build_exact_band_edge_wavepacket(
        nx_h, ly, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=GAP_PLUS_E0, gamma_x=0.0, gamma_y=0.0
    )
    psi0 = project_even_sublattice(psi_raw, xs, ys)
    peak0 = float(np.max(np.abs(psi0) ** 2))
    proj0 = project_onto_edge_subspace(psi0, xs)
    print(f"Lx={len(xs)}, Ly={ly}, peak|psi0|^2={peak0:.6f}, proj0={ {k: round(v, 6) for k, v in proj0.items()} }")
    out["1A_setup"] = {"Lx": len(xs), "Ly": ly, "T": T, "sigma_y": 4.0, "peak0": peak0, "proj0": proj0}

    phi_grid = [
        -12.0, -8.0, -6.0, -4.0, -3.0, -2.5, -2.0, -1.75, -1.5, -1.25, -1.0,
        -0.8, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1,
        0.0,
        0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 6.0, 8.0, 12.0,
    ]
    res_1A = []
    ts_store = {}
    selected_phis = {-4.0, -2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 8.0}
    for phi in phi_grid:
        g = phi / peak0
        r = run_evolution(
            psi0, xs, ys, g=g, T=T,
            record_proj_steps=(0, 100, 200, 400) if phi in selected_phis else (400,),
        )
        s = r["summary"]
        s["phi0"] = float(phi)
        res_1A.append(s)
        if phi in selected_phis:
            tag = f"1A_phi_{phi:+.1f}".replace("+", "p").replace("-", "m").replace(".", "d")
            ts_store[f"{tag}_ts"] = r["ts"]
            ts_store[f"{tag}_Pedge"] = r["P_edge"]
            ts_store[f"{tag}_ycm"] = r["y_cm_all"]
            ts_store[f"{tag}_yedge"] = r["y_cm_edge"]
            ts_store[f"{tag}_ipr"] = r["ipr"]
            ts_store[f"{tag}_peak"] = r["peak_i"]
        print(
            f"  phi0={phi:+5.2f} (g={g:+6.2f}): P_edge={s['P_edge_final']:.4f} "
            f"(t90={s['t_star_90']}, t80={s['t_star_80']}, t50={s['t_star_50']}), "
            f"C_all={s['chirality_all']:+.3f}, C_late={s['chirality_late_edge']:+.3f}, "
            f"P-={s['P_neg_final']:.3f}, P+={s['P_pos_final']:.3f}, "
            f"bulk={s['projections']['400']['bulk']:.4f}, gm={s['projections']['400']['gap_minus']:.4f}"
        )
    out["1A_hermitian_sweep"] = res_1A

    # Fine long-time T=1000 runs for selected phi0 (Lx=41, Ly=721 so zero wrap-around)
    print("\n=== 1A-long: T=1000 long-time decay runs (Lx=41, Ly=721) ===")
    ly_long = 721
    psi_l_raw, xs_l, ys_l, _ = build_exact_band_edge_wavepacket(
        20, ly_long, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=GAP_PLUS_E0
    )
    psi_l0 = project_even_sublattice(psi_l_raw, xs_l, ys_l)
    peak_l0 = float(np.max(np.abs(psi_l0) ** 2))
    long_phis = [0.0, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0, -0.5, -1.0, -1.5, -2.0]
    res_long = []
    for phi in long_phis:
        g = phi / peak_l0
        r = run_evolution(psi_l0, xs_l, ys_l, g=g, T=1000, record_every=5, record_proj_steps=(500, 1000))
        s = r["summary"]
        s["phi0"] = float(phi)
        res_long.append(s)
        tag = f"1Along_phi_{phi:+.1f}".replace("+", "p").replace("-", "m").replace(".", "d")
        ts_store[f"{tag}_ts"] = r["ts"]
        ts_store[f"{tag}_Pedge"] = r["P_edge"]
        ts_store[f"{tag}_ycm"] = r["y_cm_all"]
        ts_store[f"{tag}_peak"] = r["peak_i"]
        print(
            f"  phi0={phi:+4.1f}: P_edge(1000)={s['P_edge_final']:.4f}, t80={s['t_star_80']}, t50={s['t_star_50']}, "
            f"C_all={s['chirality_all']:+.3f}, log_slope={s['log_decay_slope']:+.5f}, pl_slope={s['powerlaw_slope']:+.3f}, "
            f"bulk={s['projections']['1000']['bulk']:.4f}, gm={s['projections']['1000']['gap_minus']:.4f}"
        )
    out["1A_long_T1000"] = res_long

    # --- 1B: Width scaling (sigma_y = 2.0, 4.0, 8.0) ---
    print("\n=== 1B: Wavepacket width scaling (sigma_y = 2, 4, 8; T=300) ===")
    res_1B = []
    for sig in [2.0, 4.0, 8.0]:
        p_raw, xs_b, ys_b, _ = build_exact_band_edge_wavepacket(
            20, 261, ky0=0.0, sigma_y=sig, y0=0.0, target_E=GAP_PLUS_E0
        )
        p0 = project_even_sublattice(p_raw, xs_b, ys_b)
        pk = float(np.max(np.abs(p0) ** 2))
        for phi in [0.5, 1.0, 1.5, 2.0, 3.0, -1.0, -2.0]:
            g = phi / pk
            r = run_evolution(p0, xs_b, ys_b, g=g, T=300, record_proj_steps=(300,))
            s = r["summary"]
            s["sigma_y"] = sig
            s["phi0"] = float(phi)
            res_1B.append(s)
            print(
                f"  sig={sig:.1f} pk={pk:.4f} phi0={phi:+4.1f} (g={g:+5.1f}): "
                f"P_edge={s['P_edge_final']:.4f}, t80={s['t_star_80']}, C_all={s['chirality_all']:+.3f}, "
                f"bulk={s['projections']['300']['bulk']:.4f}"
            )
    out["1B_width_scaling"] = res_1B

    # --- 1C: Non-Hermitian directional edge flow ---
    print("\n=== 1C-i: Local site injection at (0,0) (Lin-Yi-Xue 2023 Fig. 4f), T=200 ===")
    nx_h_c, ly_c, T_c = 22, 241, 200  # Lx=45, Ly=241
    xs_c = x_coords(nx_h_c)
    ys_c = np.arange(-(ly_c // 2), ly_c - (ly_c // 2), dtype=int)
    psi_loc = np.zeros((len(xs_c), ly_c, 2), dtype=np.complex128)
    ix0 = int(np.where(xs_c == 0)[0][0])
    iy0 = int(np.where(ys_c == 0)[0][0])
    psi_loc[ix0, iy0, 0] = 1.0 / np.sqrt(2.0)
    psi_loc[ix0, iy0, 1] = 1j / np.sqrt(2.0)
    pk_loc = float(np.max(np.abs(psi_loc) ** 2))  # 0.5

    res_1C_loc = []
    for (gx, gy, mode_name, passive, norm_k) in [
        (0.0, 0.0, "hermitian", False, False),
        (0.1, 0.0, "nh_gx0.1_norm", False, True),
        (0.1, 0.1, "nh_passive_bare", True, False),
        (0.1, 0.1, "nh_balanced_norm", False, True),
        (0.0, 0.1, "nh_gy0.1_norm", False, True),
    ]:
        for phi in [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, -1.0, -2.0]:
            g = phi / pk_loc
            r = run_evolution(
                psi_loc, xs_c, ys_c, g=g, T=T_c,
                gamma_x=gx, gamma_y=gy, passive=passive, normalized_kerr=norm_k,
                record_proj_steps=(200,) if phi in (0.0, 1.0, 2.0, -2.0) else (),
                vy_ref=VY_GAP_PLUS_0,
            )
            s = r["summary"]
            s["mode"] = mode_name
            s["gamma_x"] = gx
            s["gamma_y"] = gy
            s["passive"] = passive
            s["normalized_kerr"] = norm_k
            s["phi0"] = float(phi)
            res_1C_loc.append(s)
            if phi in (0.0, 0.5, 1.0, 2.0, 3.0, -1.0, -2.0):
                print(
                    f"  {mode_name:18s} phi0={phi:+5.2f}: P_edge={s['P_edge_final']:.4f} "
                    f"(P-={s['P_neg_final']:.3f}, P+={s['P_pos_final']:.3f}), "
                    f"v_all={s['v_mean_all']:+.3f}, y_cm={s['y_cm_final']:+.1f}, "
                    f"x_cm={s['x_cm_final']:+.2f}, ipr={s['ipr_final']:.4f}, norm2={s['raw_norm2_final']:.2e}"
                )
    out["1C_local_injection"] = res_1C_loc

    print("\n=== 1C-ii: Pure gap+ (favored -y) and gap- (suppressed +y) wavepackets with gx=gy=0.1 (normalized Kerr), T=300 ===")
    res_1C_wp = []
    for branch, Et, vref in [("gap_plus", GAP_PLUS_E0, VY_GAP_PLUS_0), ("gap_minus", GAP_MINUS_E0, -VY_GAP_PLUS_0)]:
        p_raw, xs_w, ys_w, _ = build_exact_band_edge_wavepacket(
            20, 261, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=Et, gamma_x=0.0, gamma_y=0.0
        )
        p0 = project_even_sublattice(p_raw, xs_w, ys_w)
        pk = float(np.max(np.abs(p0) ** 2))
        for phi in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, -1.0, -2.0, -3.0]:
            g = phi / pk
            r = run_evolution(
                p0, xs_w, ys_w, g=g, T=300,
                gamma_x=0.1, gamma_y=0.1, passive=False, normalized_kerr=True,
                record_proj_steps=(150, 300),
                vy_ref=vref,
            )
            s = r["summary"]
            s["branch"] = branch
            s["phi0"] = float(phi)
            res_1C_wp.append(s)
            print(
                f"  {branch:9s} phi0={phi:+4.1f}: P_edge={s['P_edge_final']:.4f} (t80={s['t_star_80']}), "
                f"C_all={s['chirality_all']:+.3f}, C_late={s['chirality_late_edge']:+.3f}, "
                f"P-={s['P_neg_final']:.3f}, P+={s['P_pos_final']:.3f}, "
                f"gp={s['projections']['300']['gap_plus']:.3f}, gm={s['projections']['300']['gap_minus']:.3f}, "
                f"bulk={s['projections']['300']['bulk']:.3f}"
            )
    out["1C_nonhermitian_wavepacket"] = res_1C_wp

    # Also test passive bare Kerr on pure gap+ wavepacket at gx=gy=0.1 (using passive M_j')
    res_1C_wp_passive = []
    p_raw, xs_w, ys_w, _ = build_exact_band_edge_wavepacket(
        20, 261, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=GAP_PLUS_E0
    )
    p0 = project_even_sublattice(p_raw, xs_w, ys_w)
    pk = float(np.max(np.abs(p0) ** 2))
    print("\n=== 1C-iii: Passive loss (M_j') bare Kerr on gap+ wavepacket (gx=gy=0.1), T=200 ===")
    for phi in [0.0, 1.0, 2.0, 3.0, 4.0]:
        g = phi / pk
        r = run_evolution(
            p0, xs_w, ys_w, g=g, T=200,
            gamma_x=0.1, gamma_y=0.1, passive=True, normalized_kerr=False,
            record_proj_steps=(200,),
        )
        s = r["summary"]
        s["phi0"] = float(phi)
        res_1C_wp_passive.append(s)
        print(
            f"  passive phi0={phi:+4.1f}: P_edge={s['P_edge_final']:.4f}, C_all={s['chirality_all']:+.3f}, "
            f"C_late={s['chirality_late_edge']:+.3f}, raw_norm2={s['raw_norm2_final']:.3e}, "
            f"bulk={s['projections']['200']['bulk']:.3f}"
        )
    out["1C_passive_wavepacket"] = res_1C_wp_passive

    # --- 1D: Bin-wise Kerr vs site-wise cross-Kerr ---
    print("\n=== 1D: Bin-wise vs site-wise cross-Kerr (Hermitian gap+, T=400) ===")
    res_1D = []
    pk_site = float(np.max(np.abs(psi0[:, :, 0]) ** 2 + np.abs(psi0[:, :, 1]) ** 2))
    for phi in [0.5, 1.0, 1.5, 2.0, 3.0, -1.0, -2.0]:
        g_cross = phi / pk_site
        r = run_evolution(psi0, xs, ys, g=g_cross, T=T, cross_kerr=True, record_proj_steps=(400,))
        s = r["summary"]
        s["phi0_site"] = float(phi)
        s["cross_kerr"] = True
        res_1D.append(s)
        print(
            f"  cross-Kerr phi0_site={phi:+4.1f} (g={g_cross:+5.2f}): P_edge={s['P_edge_final']:.4f}, "
            f"t80={s['t_star_80']}, C_all={s['chirality_all']:+.3f}, bulk={s['projections']['400']['bulk']:.4f}"
        )
    out["1D_cross_kerr"] = res_1D

    # --- 1E: Spatial convergence check ---
    print("\n=== 1E: Finite-size convergence check (Hermitian gap+, phi0=1.5 and 2.5, T=300) ===")
    res_1E = []
    for (nxh, ly_e) in [(15, 241), (20, 261), (25, 321)]:
        pr, xse, yse, _ = build_exact_band_edge_wavepacket(nxh, ly_e, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=GAP_PLUS_E0)
        pe0 = project_even_sublattice(pr, xse, yse)
        pke = float(np.max(np.abs(pe0) ** 2))
        for phi in [1.5, 2.5]:
            r = run_evolution(pe0, xse, yse, g=phi / pke, T=300)
            s = r["summary"]
            s["Lx"] = len(xse)
            s["Ly"] = ly_e
            s["phi0"] = phi
            res_1E.append(s)
            print(f"  ({len(xse)}x{ly_e}) phi0={phi}: P_edge={s['P_edge_final']:.6f}, C_all={s['chirality_all']:+.6f}, t80={s['t_star_80']}")
    out["1E_convergence"] = res_1E

    # Also test unprojected wavepacket (both sublattices) at same phi0 to verify exact 2x power factor
    print("\n=== 1F: Unprojected vs even-sublattice exact peak-phase invariance check ===")
    pk_unproj = float(np.max(np.abs(psi_raw) ** 2))
    r_u = run_evolution(psi_raw, xs, ys, g=1.5 / pk_unproj, T=300)
    r_e = run_evolution(psi0, xs, ys, g=1.5 / peak0, T=300)
    out["1F_sublattice_check"] = {
        "pk_unproj": pk_unproj,
        "pk_even": peak0,
        "ratio_pk": peak0 / pk_unproj,
        "unproj_P_edge": r_u["summary"]["P_edge_final"],
        "even_P_edge": r_e["summary"]["P_edge_final"],
        "unproj_C_all": r_u["summary"]["chirality_all"],
        "even_C_all": r_e["summary"]["chirality_all"],
    }
    print(" ", out["1F_sublattice_check"])

    # Also test 1D linear limit (alpha0=0) check: no edge confinement, free ballistic spreading
    print("\n=== 1G: Zero-flux (alpha0=0) linear control check (T=40) ===")
    phase_0 = make_phase_p(xs, alpha0=0.0, domain_wall=False)
    psi_c = np.zeros_like(psi0)
    psi_c[len(xs) // 2, len(ys) // 2, 0] = 1.0 / np.sqrt(2.0)
    psi_c[len(xs) // 2, len(ys) // 2, 1] = 1j / np.sqrt(2.0)
    for _ in range(40):
        psi_c = apply_U_linear_inplace(psi_c, phase_0, pbc_x=False, pbc_y=True)
    pc = np.sum(np.abs(psi_c) ** 2, axis=2)
    out["1G_zero_flux_control"] = {
        "P_edge_alpha0_T40": float(pc[np.abs(xs) <= 2, :].sum()),
        "x_std": float(np.sqrt((pc.sum(axis=1) * xs ** 2).sum())),
        "y_std": float(np.sqrt((pc.sum(axis=0) * ys ** 2).sum())),
        "norm2": float(pc.sum()),
    }
    print(" ", out["1G_zero_flux_control"])

    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open(DATA_DIR / "meanfield_results.json", "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(DATA_DIR / "meanfield_timeseries.npz", **ts_store)
    print(f"\nSaved meanfield_results.json and meanfield_timeseries.npz in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
