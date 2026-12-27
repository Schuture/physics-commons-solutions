"""
Reproducible Mode 1-3 and pure-1D-axial pore-pressure ablations for PC-007924.
Tests:
  (A) Static exact 2D axisymmetric Darcy decomposition of converged PERC and noPerc
      solitons across window lengths Lw/R = 16, 24, 32:
        - Mode 1 (dilation only: S_1 = max(S, 0))
        - Mode 2 (same-x radial balance only: S_2 = S - S_bar)
        - Mode 3 (full 2D compaction-dilation dipole: S_3 = S)
        - Pure 1D axial mode (S_bar only, k_r = 0)
  (B) Dynamical coupled PDE ablations (darcy_mode = 2d, 1d_axial, mode1_dil, mode2_rad)
      for both PERC and noPerc at the baseline (tw=2.0, L=0.2 m, km=100, R=5.15 mm).
Writes ablation_table.csv and ablation_summary.json next to this script.
"""
import csv
import json
import os
import sys
import time
import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import spsolve

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import sim_soliton as m


def build_mlap_and_vol(Nx, Nr, dx, dr):
    rf = np.linspace(0.0, 1.0, Nr + 1)
    Npsi = Nx * Nr
    rows, cols, vals = [], [], []
    vol = np.zeros(Npsi)
    for i in range(Nx):
        for j in range(Nr):
            idx = i * Nr + j
            vol[idx] = (rf[j + 1] ** 2 - rf[j] ** 2) * dx
            diag = 0.0
            for ii in (i - 1, i + 1):
                c = (rf[j + 1] ** 2 - rf[j] ** 2) / dx
                if 0 <= ii < Nx:
                    rows.append(idx); cols.append(ii * Nr + j); vals.append(-c); diag += c
                else:
                    diag += 2.0 * c
            for jj, rff in ((j - 1, rf[j]), (j + 1, rf[j + 1])):
                if 0 <= jj < Nr:
                    c = 2.0 * rff * dx / dr
                    rows.append(idx); cols.append(i * Nr + jj); vals.append(-c); diag += c
            rows.append(idx); cols.append(idx); vals.append(diag)
    return csc_matrix((vals, (rows, cols)), shape=(Npsi, Npsi)), vol


def run_static_decomposition():
    rows = []
    for use_perc, t_end in [(True, 6.0), (False, 11.0)]:
        variant = "PERC" if use_perc else "noPerc"
        for Lw_R in [16.0, 24.0, 32.0]:
            Nx = int(round(Lw_R * 3))
            Nr = 10
            res = m.run_1p5d(
                tw_bar_ratio=2.0, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5,
                Nx=Nx, Nr=Nr, Lw_R=Lw_R, t_end=t_end, dt_max=0.04,
                use_perc=use_perc, eps_mu=1e-2, verbose=False,
            )
            x, r, tw, psi, d, p = res["x"], res["r"], res["tw"], res["psi"], res["d"], res["params"]
            dx = x[1] - x[0]; dr = r[1] - r[0]
            rf = np.linspace(0.0, 1.0, Nr + 1)
            w_r = rf[1:] ** 2 - rf[:-1] ** 2
            M_lap, vol = build_mlap_and_vol(Nx, Nr, dx, dr)
            C_D = p["C_D"]
            S = d["S_sc"]
            S_bar = S @ w_r
            P_perc = d["P_perc"][:, None] if use_perc else np.zeros((Nx, 1))
            xc = float(x[np.argmax(tw)])

            # Verify exact recovery of full 2D psi
            psi_check = (spsolve(M_lap, vol * S.ravel()) / C_D).reshape(Nx, Nr)
            err_check = float(np.max(np.abs(psi_check - psi)))

            for mode_name, Sm, add_perc in [
                ("mode1_dilation_only", np.maximum(S, 0.0), False),
                ("mode2_radial_only", S - S_bar[:, None], False),
                ("mode3_full_2d", S, use_perc),
                ("pure_1d_axial", np.repeat(S_bar[:, None], Nr, axis=1), use_perc),
            ]:
                pm = (spsolve(M_lap, vol * Sm.ravel()) / C_D).reshape(Nx, Nr)
                pp = pm + P_perc if add_perc else pm
                ix = int(np.argmax(pp[:, -1]))
                wall_max = float(pp[ix, -1])
                axis_at_pk = float(pp[ix, 0])
                min_all = float(pp.min())
                w50_p = float(np.sum(pp[:, -1] > 0.5 * wall_max) * dx) if wall_max > 0 else 0.0
                row = dict(
                    study="static_darcy_decomp",
                    variant=variant,
                    mode=mode_name,
                    Lw_R=Lw_R,
                    xc=round(xc, 2),
                    wall_max=round(wall_max, 2),
                    axis_at_pk=round(axis_at_pk, 2),
                    min_all=round(min_all, 2),
                    w50_pressure=round(w50_p, 2),
                    psi_recovery_err=float(f"{err_check:.2e}"),
                )
                rows.append(row)
                print(
                    f"  [static {variant:6s} Lw={Lw_R:4.1f}] {mode_name:20s}: "
                    f"wall_max={wall_max:7.2f}, axis@pk={axis_at_pk:+7.2f}, "
                    f"min={min_all:+7.2f}, w50_p={w50_p:5.2f}R"
                )
    return rows


def run_dynamical_ablations():
    rows = []
    profiles = {}
    for use_perc, t_end in [(True, 7.6), (False, 10.0)]:
        variant = "PERC" if use_perc else "noPerc"
        for mode in ["2d", "1d_axial", "mode1_dil", "mode2_rad"]:
            res = m.run_1p5d(
                tw_bar_ratio=2.0, L_pipe=0.2, kap_mult=100.0, gf=0.5, g0=0.5,
                Nx=48, Nr=10, Lw_R=16.0, t_end=t_end, dt_max=0.04,
                use_perc=use_perc, eps_mu=1e-2, darcy_mode=mode, verbose=False,
            )
            h = res["hist"]
            x, tw, psi = res["x"], res["tw"], res["psi"]
            mk = (h[:, 0] >= 3.0) & (h[:, 1] > -16.0 + 4.0)
            if mk.sum() < 3:
                mk = np.ones(len(h), dtype=bool)
            c = float(-np.polyfit(h[mk, 0], h[mk, 1], 1)[0]) if mk.sum() >= 3 else float("nan")
            um = float(h[mk, 3].mean())
            tw_m = float(h[mk, 4].mean())
            w50_m = float(h[mk, 5].mean())
            w10_m = float(h[mk, 6].mean())
            row = dict(
                study="dynamic_pde_ablation",
                variant=variant,
                mode=mode,
                Lw_R=16.0,
                t_end_reached=round(float(h[-1, 0]), 2),
                stopped_early=int(res["stopped_early"]),
                u=round(um, 4),
                c=round(c, 4),
                c_over_u=round(c / max(um, 1e-6), 3),
                tw_max=round(tw_m, 2),
                w50=round(w50_m, 3),
                w10=round(w10_m, 3),
                psi_min=round(float(psi.min()), 2),
                psi_max=round(float(psi.max()), 2),
            )
            rows.append(row)
            profiles[f"{variant}_{mode}"] = dict(
                x=[round(float(v), 4) for v in x],
                tw=[round(float(v), 4) for v in tw],
                xc=round(float(x[np.argmax(tw)]), 4),
            )
            print(
                f"  [dynamic {variant:6s}] {mode:10s}: t={h[-1,0]:5.2f}, u={um:.3f}, c={c:+.3f}, "
                f"tw={tw_m:5.1f}, w50={w50_m:5.2f}R, w10={w10_m:5.2f}R, psi=[{psi.min():+.1f},{psi.max():+.1f}]"
            )
    return rows, profiles


def main():
    t0 = time.time()
    print("=== (A) Static exact 2D axisymmetric Darcy Mode 1-3 + 1D-axial decomposition ===")
    static_rows = run_static_decomposition()
    print("\n=== (B) Dynamical coupled PDE Mode 1-3 + 1D-axial ablations ===")
    dyn_rows, profiles = run_dynamical_ablations()

    # Write flat CSV with union of fields
    all_rows = static_rows + dyn_rows
    fieldnames = []
    for r in all_rows:
        for k in r.keys():
            if k not in fieldnames:
                fieldnames.append(k)
    csv_path = os.path.join(HERE, "ablation_table.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(all_rows)

    json_path = os.path.join(HERE, "ablation_summary.json")
    with open(json_path, "w") as f:
        json.dump(dict(static_decomposition=static_rows, dynamic_ablations=dyn_rows, dynamic_profiles=profiles), f, indent=2)
    print(f"\nWrote {csv_path} ({len(all_rows)} rows) and {json_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
