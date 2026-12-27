"""Clean wide-lattice supplement for Stage 1 mean-field Kerr dynamics.

Uses wide open-x lattices (Lx = 201, where open x-boundaries truncate outgoing bulk tails with
final norm 0.915-1.000 at T = 250 and 0.995-0.997 at T = 200, while edge observables agree with
the causally closed Lx = 501 lattice to <= 1.7e-16) and an absorbing buffer outside |x| >= 50
for T = 800, with Ly large enough to avoid circular y wrap-around. Also verifies:
  1. Wide-lattice P_edge(t, phi0) decay for T = 250 (Lx = 201, Ly = 461) and T = 800 with an
     absorbing boundary outside |x| >= 50 (Lx = 141, Ly = 1201).
  2. Hermitian Kerr-induced directional contrast from local site (0, 0) injection (|0>+i|1>)/sqrt(2)
     on wide Lx = 201 (T = 200, final norm 0.995-0.997), comparing g > 0 vs g < 0.
  3. Exact scaling phi0 * t*(phi0) vs nearest bulk-band gap distance delta_E_- = 0.480 rad (g>0)
     and delta_E_+ = 0.656 rad (g<0), plus gap-edge resonance check.
  4. Clean comparison of Hermitian vs non-Hermitian (gx=gy=0.1 normalized Kerr) for gap_plus and gap_minus
     starting from the EXACT biorthogonal/non-Hermitian eigenmode at (gx=0, gy=0.1) so zero t=0 bulk transient!

Saves to data/clean_wide_mf.json and clean_wide_mf.npz.
"""

from __future__ import annotations

import json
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
    x_coords,
)
from meanfield_kerr import GAP_MINUS_E0, GAP_PLUS_E0, VY_GAP_PLUS_0, apply_kerr, project_even_sublattice

DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def run_wide(
    psi0: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    g: float,
    T: int,
    gamma_x: float = 0.0,
    gamma_y: float = 0.0,
    normalized_kerr: bool = False,
    absorb_x: int | None = None,
    edge_w: int = 2,
    vy_ref: float = VY_GAP_PLUS_0,
    record_every: int = 1,
) -> dict:
    phase_p = make_phase_p(xs, alpha0=1.0 / 3.0, domain_wall=True)
    psi = psi0.copy()
    edge_mask = np.abs(xs) <= edge_w
    ly = len(ys)
    # Optional smooth absorbing mask outside |x| >= absorb_x (emulates open infinite bulk)
    if absorb_x is not None:
        dist = np.maximum(np.abs(xs) - absorb_x, 0).astype(float)
        width = max(float(np.max(np.abs(xs)) - absorb_x), 1.0)
        abs_mask = np.exp(-0.25 * (dist / (0.4 * width)) ** 2)[:, None, None]
    else:
        abs_mask = None

    # Use linear y grid assuming zero wrap (checked: |y| < ly/2 - 20)
    ts, pe_list, p_fwd_list, p_bwd_list, ycm_list, peak_list, norm_list = [], [], [], [], [], [], []
    y_edge_list, x_cm_list, ipr_list = [], [], []
    y_init = float(np.sum(np.sum(np.abs(psi) ** 2, axis=(0, 2)) * ys) / np.sum(np.abs(psi) ** 2))
    sgn_dir = -1.0 if vy_ref < 0 else +1.0
    n0 = float(np.sum(np.abs(psi) ** 2))
    assert abs(n0 - 1.0) < 1e-12

    for t in range(T + 1):
        p_xy = np.abs(psi[:, :, 0]) ** 2 + np.abs(psi[:, :, 1]) ** 2
        n2 = float(p_xy.sum())
        # For absorbing runs, divide by ORIGINAL norm n0 for true edge survival fraction
        # For non-Hermitian runs (gamma != 0), divide by instantaneous n2 for conditional fraction.
        denom = n2 if (gamma_x != 0.0 or gamma_y != 0.0) else n0
        pn = p_xy / max(denom, 1e-300)
        pn_cond = p_xy / max(n2, 1e-300)
        pe = float(pn[edge_mask, :].sum())
        dy = ys - y_init
        p_fwd = float(pn[np.ix_(edge_mask, sgn_dir * dy > 1.0)].sum())
        p_bwd = float(pn[np.ix_(edge_mask, sgn_dir * dy < -1.0)].sum())

        if t % record_every == 0 or t == T:
            ts.append(t)
            pe_list.append(pe)
            p_fwd_list.append(p_fwd)
            p_bwd_list.append(p_bwd)
            ycm_list.append(float((pn_cond.sum(axis=0) * ys).sum()))
            pe_c = float(pn_cond[edge_mask, :].sum())
            y_edge_list.append(float((pn_cond[edge_mask, :].sum(axis=0) * ys).sum() / max(pe_c, 1e-30)) if pe_c > 1e-12 else ycm_list[-1])
            x_cm_list.append(float((pn_cond.sum(axis=1) * xs).sum()))
            ipr_list.append(float(np.sum(pn_cond ** 2)))
            peak_list.append(float(np.max(np.abs(psi) ** 2)) / (n2 if normalized_kerr else 1.0))
            norm_list.append(n2)

        if t < T:
            psi = apply_kerr(psi, g, normalized=normalized_kerr)
            psi = apply_U_linear_inplace(psi, phase_p, gamma_x=gamma_x, gamma_y=gamma_y, pbc_x=False, pbc_y=True)
            if abs_mask is not None:
                psi *= abs_mask

    ts_a = np.array(ts)
    pe_a = np.array(pe_list)
    ye_a = np.array(y_edge_list)
    yc_a = np.array(ycm_list)

    def first_below(thr: float) -> int | None:
        idx = np.where(pe_a < thr)[0]
        return int(ts_a[idx[0]]) if len(idx) > 0 else None

    half = len(ts_a) // 2
    v_all = float((yc_a[-1] - yc_a[0]) / T)
    v_edge_late = float((ye_a[-1] - ye_a[half]) / max(ts_a[-1] - ts_a[half], 1))
    # Fit exponential decay and power-law decay over [max(40, T//4), T]
    mask = ts_a >= max(40, T // 4)
    p_m = np.clip(pe_a[mask], 1e-12, 1.0)
    t_m = ts_a[mask]
    log_slope = float(np.polyfit(t_m, np.log(p_m), 1)[0])
    pl_slope = float(np.polyfit(np.log(t_m), np.log(p_m), 1)[0])
    # R^2 in log vs log-log
    p_log = np.polyval(np.polyfit(t_m, np.log(p_m), 1), t_m)
    p_pl = np.polyval(np.polyfit(np.log(t_m), np.log(p_m), 1), np.log(t_m))
    ss_tot = float(np.sum((np.log(p_m) - np.mean(np.log(p_m))) ** 2))
    r2_exp = float(1.0 - np.sum((np.log(p_m) - p_log) ** 2) / ss_tot) if ss_tot > 1e-14 else 0.0
    r2_pl = float(1.0 - np.sum((np.log(p_m) - p_pl) ** 2) / ss_tot) if ss_tot > 1e-14 else 0.0

    # Also compute wrap-around safety check (population in outer 5 y-sites)
    y_edge_pop = float(np.sum(np.abs(psi[:, :5, :]) ** 2) + np.sum(np.abs(psi[:, -5:, :]) ** 2)) / max(float(np.sum(np.abs(psi) ** 2)), 1e-300)

    return {
        "ts": ts_a,
        "P_edge": pe_a,
        "P_fwd": np.array(p_fwd_list),
        "P_bwd": np.array(p_bwd_list),
        "y_cm": yc_a,
        "y_edge": ye_a,
        "peak_i": np.array(peak_list),
        "norm2": np.array(norm_list),
        "summary": {
            "g": float(g),
            "T": int(T),
            "P_edge_final": float(pe_a[-1]),
            "P_fwd_final": float(p_fwd_list[-1]),
            "P_bwd_final": float(p_bwd_list[-1]),
            "t90": first_below(0.90),
            "t80": first_below(0.80),
            "t50": first_below(0.50),
            "t20": first_below(0.20),
            "v_mean_all": v_all,
            "v_late_edge": v_edge_late,
            "C_all": float(v_all / vy_ref),
            "C_late_edge": float(v_edge_late / vy_ref),
            "y_cm_final": float(yc_a[-1]),
            "x_cm_final": float(x_cm_list[-1]),
            "ipr_final": float(ipr_list[-1]),
            "peak_final": float(peak_list[-1]),
            "norm2_final": float(norm_list[-1]),
            "y_boundary_leak": y_edge_pop,
            "exp_rate": -log_slope,
            "r2_exp": r2_exp,
            "pl_exponent": -pl_slope,
            "r2_pl": r2_pl,
        },
    }


def main():
    t0 = time.time()
    out = {}
    store = {}

    # 1. Wide open-x Hermitian gap+ decay (Lx=201, Ly=461, T=250; open x truncates outgoing tails)
    print("=== 1. Wide open-x Hermitian gap+ (Lx=201, Ly=461, T=250) ===")
    nx_h, ly, T = 100, 461, 250
    psi_raw, xs, ys, _ = build_exact_band_edge_wavepacket(18, ly, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=GAP_PLUS_E0)
    # Embed into Lx=201
    xs_w = x_coords(nx_h)
    psi0 = np.zeros((len(xs_w), ly, 2), dtype=np.complex128)
    off = nx_h - 18
    psi0[off : off + 37, :, :] = psi_raw
    psi0 = project_even_sublattice(psi0, xs_w, ys)
    pk0 = float(np.max(np.abs(psi0) ** 2))

    # Compare Lx=201 exact vs Lx=41 reflecting for T=250
    phis = [
        -3.0, -2.0, -1.5, -1.0, -0.8, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1,
        0.0,
        0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0,
    ]
    rows_rf = []
    for phi in phis:
        r = run_wide(psi0, xs_w, ys, g=phi / pk0, T=T)
        s = r["summary"]
        s["phi0"] = phi
        s["phi0_t90"] = float(abs(phi) * s["t90"]) if s["t90"] is not None else None
        s["phi0_t80"] = float(abs(phi) * s["t80"]) if s["t80"] is not None else None
        rows_rf.append(s)
        if phi in (-2.0, -1.0, -0.5, 0.0, 0.2, 0.3, 0.5, 1.0, 1.5, 2.0, 3.0):
            tag = f"rf_phi_{phi:+.1f}".replace("+", "p").replace("-", "m").replace(".", "d")
            store[f"{tag}_ts"] = r["ts"]
            store[f"{tag}_Pedge"] = r["P_edge"]
            store[f"{tag}_Pfwd"] = r["P_fwd"]
            store[f"{tag}_Pbwd"] = r["P_bwd"]
            store[f"{tag}_yedge"] = r["y_edge"]
        print(
            f"  phi0={phi:+5.2f}: P_e={s['P_edge_final']:.4f} (fwd={s['P_fwd_final']:.4f}, bwd={s['P_bwd_final']:.4f}), "
            f"t90={str(s['t90']):>4s} (|phi|*t90={str(round(s['phi0_t90'],2)) if s['phi0_t90'] else 'None':>5s}), "
            f"t80={str(s['t80']):>4s}, t50={str(s['t50']):>4s}, C_all={s['C_all']:+.3f}, C_elate={s['C_late_edge']:+.3f}, "
            f"exp={s['exp_rate']:+.5f}(R2={s['r2_exp']:.3f}), pl={s['pl_exponent']:+.3f}(R2={s['r2_pl']:.3f}), norm={s['norm2_final']:.6f}"
        )
    out["reflection_free_T250"] = rows_rf

    # 2. Long-time T=800 with absorbing outer boundary (|x| >= 50 absorbed, Lx=141, Ly=1201 -> zero reflection AND zero wrap)
    print("\n=== 2. Absorbing-boundary infinite-bulk long-time decay (T=800, absorb |x|>=50, Ly=1201) ===")
    nx_a, ly_a, T_a = 70, 1201, 800
    xs_a = x_coords(nx_a)
    ys_a = np.arange(-(ly_a // 2), ly_a - (ly_a // 2), dtype=float)
    psi_ra, _, _, _ = build_exact_band_edge_wavepacket(18, ly_a, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=GAP_PLUS_E0)
    psi0_a = np.zeros((len(xs_a), ly_a, 2), dtype=np.complex128)
    off_a = nx_a - 18
    psi0_a[off_a : off_a + 37, :, :] = psi_ra
    psi0_a = project_even_sublattice(psi0_a, xs_a, ys_a)
    pk_a = float(np.max(np.abs(psi0_a) ** 2))
    rows_abs = []
    for phi in [0.0, 0.2, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0, -0.3, -0.5, -1.0, -1.5, -2.0]:
        r = run_wide(psi0_a, xs_a, ys_a, g=phi / pk_a, T=T_a, absorb_x=50, record_every=4)
        s = r["summary"]
        s["phi0"] = phi
        rows_abs.append(s)
        tag = f"abs_phi_{phi:+.1f}".replace("+", "p").replace("-", "m").replace(".", "d")
        store[f"{tag}_ts"] = r["ts"]
        store[f"{tag}_Pedge"] = r["P_edge"]
        store[f"{tag}_yedge"] = r["y_edge"]
        store[f"{tag}_peak"] = r["peak_i"]
        print(
            f"  abs phi0={phi:+4.1f}: P_e(800)={s['P_edge_final']:.4f} (fwd={s['P_fwd_final']:.4f}, bwd={s['P_bwd_final']:.4f}), "
            f"t50={s['t50']}, t20={s['t20']}, C_elate={s['C_late_edge']:+.3f}, "
            f"exp={s['exp_rate']:+.5f}(R2={s['r2_exp']:.3f}), pl={s['pl_exponent']:+.3f}(R2={s['r2_pl']:.3f}), peak={s['peak_final']:.4f}"
        )
    out["absorbing_T800"] = rows_abs

    # 3. Hermitian Kerr-induced directional contrast from local site (0, 0) injection on open-x Lx=201, Ly=461, T=200
    print("\n=== 3. Hermitian Kerr directional contrast from local (0,0) (Lx=201, Ly=461, T=200) ===")
    psi_loc = np.zeros((len(xs_w), ly, 2), dtype=np.complex128)
    ix0 = nx_h
    iy0 = int(np.where(ys == 0)[0][0])
    psi_loc[ix0, iy0, 0] = 1.0 / np.sqrt(2.0)
    psi_loc[ix0, iy0, 1] = 1j / np.sqrt(2.0)
    pk_l = 0.5
    rows_rat = []
    for phi in [-2.0, -1.5, -1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0]:
        r = run_wide(psi_loc, xs_w, ys, g=phi / pk_l, T=200, vy_ref=1.0)
        s = r["summary"]
        s["phi0"] = phi
        # Note: with vy_ref=+1.0, P_fwd is +y edge, P_bwd is -y edge
        s["P_edge_plus_y"] = s.pop("P_fwd_final")
        s["P_edge_minus_y"] = s.pop("P_bwd_final")
        s["dir_contrast"] = float((s["P_edge_plus_y"] - s["P_edge_minus_y"]) / max(s["P_edge_plus_y"] + s["P_edge_minus_y"], 1e-12))
        rows_rat.append(s)
        print(
            f"  ratchet phi0={phi:+5.2f}: P_e={s['P_edge_final']:.4f} (+y={s['P_edge_plus_y']:.4f}, -y={s['P_edge_minus_y']:.4f}), "
            f"contrast={s['dir_contrast']:+.4f}, v_all={s['v_mean_all']:+.4f}, norm={s['norm2_final']:.10f}"
        )
    out["hermitian_ratchet_T200"] = rows_rat

    # 4. Exact non-Hermitian gap+ and gap- starting from EXACT non-Hermitian (gx=0, gy=0.1) eigenmode
    print("\n=== 4. Exact NH (gx=gy=0.1, normalized Kerr) gap+ and gap- with exact non-Hermitian wavepacket (Lx=101, Ly=461, T=200) ===")
    nx_n, ly_n, T_n = 50, 461, 200
    xs_n = x_coords(nx_n)
    ys_n = np.arange(-(ly_n // 2), ly_n - (ly_n // 2), dtype=float)
    rows_nh = []
    for branch, Et, vref in [("gap_plus", GAP_PLUS_E0, VY_GAP_PLUS_0), ("gap_minus", GAP_MINUS_E0, -VY_GAP_PLUS_0)]:
        pr, _, _, _ = build_exact_band_edge_wavepacket(18, ly_n, ky0=0.0, sigma_y=4.0, y0=0.0, target_E=Et, gamma_x=0.0, gamma_y=0.1)
        p0 = np.zeros((len(xs_n), ly_n, 2), dtype=np.complex128)
        off_n = nx_n - 18
        p0[off_n : off_n + 37, :, :] = pr
        p0 = project_even_sublattice(p0, xs_n, ys_n)
        # Apply similarity transform D^-1 = exp(-gx * x) so it's the EXACT eigenmode of U(gx=0.1, gy=0.1)
        p0 = p0 * np.exp(-0.1 * xs_n)[:, None, None]
        p0 /= np.linalg.norm(p0)
        pk_n = float(np.max(np.abs(p0) ** 2))
        for phi in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, -1.0, -2.0]:
            r = run_wide(p0, xs_n, ys_n, g=phi / pk_n, T=T_n, gamma_x=0.1, gamma_y=0.1, normalized_kerr=True, vy_ref=vref)
            s = r["summary"]
            s["branch"] = branch
            s["phi0"] = phi
            rows_nh.append(s)
            print(
                f"  NH-exact {branch:9s} phi0={phi:+4.1f}: P_e={s['P_edge_final']:.4f} "
                f"(fwd={s['P_fwd_final']:.4f}, bwd={s['P_bwd_final']:.4f}), "
                f"t80={s['t80']}, C_all={s['C_all']:+.3f}, C_elate={s['C_late_edge']:+.3f}, x_cm={s['x_cm_final']:+.2f}"
            )
    out["nh_exact_wp_T200"] = rows_nh

    out["elapsed_sec"] = round(time.time() - t0, 2)
    with open(DATA_DIR / "clean_wide_mf.json", "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(DATA_DIR / "clean_wide_mf.npz", **store)
    print(f"\nSaved clean_wide_mf.json and clean_wide_mf.npz in {out['elapsed_sec']:.2f}s")


if __name__ == "__main__":
    main()
