"""
Deep nonlinear-deltaF diagnostic for PC-014513.

Bridges the apparent discrepancy between WallGo investigates (2510.27691v2,
quoting lin2 = |P[deltaF_2]/(P[f_eq]+P[deltaF])| ~ 10^-3) and Dorsch-Lewicki-Pinto
(2607.18207v1, finding large O(delta^2) fluid-ansatz shifts for alpha >= 0.01):

On each converged exact-EOM profile, evaluates:
  1. WallGo's built-in lin1 = |P[df]/P[feq]| and lin2 = |P[df2]/(P[feq]+P[df])|;
  2. Weighted RMS and quantiles (50th, 90th, max) of |df/feq| weighted by
     differential friction pressure |dP_out| = g * |dm^2/dz| * |df| / (4 pi^2 E);
  3. Fraction of total out-of-equilibrium friction pressure originating from
     phase-space cells with |df/feq| > 0.3, > 0.5, > 1.0, and > 2.0;
  4. Fraction of cells with f_eq + df < 0 (positivity violation);
  5. Iterative fixed-point shift of P_out when adding WallGo's proxy quadratic
     term C^(1)[df^2] to the Boltzmann RHS.
  6. Note: C^(1)[df^2] is WallGo's built-in proxy (not the full 2->2 quantum
     statistical quadratic collision kernel), stated explicitly in solution.md.
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REPO_MODELS = ROOT / ".tmp" / "PC-014513" / "WallGo_repo" / "Models"
DATA_DIR = HERE / "data"

sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_MODELS))
sys.path.insert(0, str(REPO_MODELS / "SingletStandardModel_Z2"))

import WallGo
from WallGo import Fields, Polynomial
from WallGo.containers import BoltzmannBackground, WallParams
from models import SMEFTPhi6Model
from singletStandardModelZ2 import SingletSMZ2


def analyze_profile(label: str, model, prof_path: pathlib.Path, coll_dir: pathlib.Path, ds, ini=None) -> dict:
    d = np.load(prof_path)
    Tn = float(d["T_n"])
    alpha_n = float(d["alpha_n"])
    vw = float(d["vw_exact"])
    z_b = d["z_boltz"]
    z_d = d["z_dense"]
    phi_d = d["phi_dense"]
    T_prof = d["T_prof"]
    v_prof = d["v_prof"]
    vev_LT = d["vev_LT"]
    vev_HT = d["vev_HT"]
    widths = d["tanh_widths"]
    offsets = d["tanh_offsets"]

    mgr = WallGo.WallGoManager()
    mgr.setVerbosity(40)
    if ini is not None:
        mgr.config.loadConfigFromFile(ini)
    mgr.config.configGrid.spatialGridSize = len(z_b) + 1
    mgr.config.configGrid.momentumGridSize = 11
    mgr.registerModel(model)
    mgr.collisionDirectory = coll_dir
    mgr.setupThermodynamicsHydrodynamics(
        WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields(vev_HT), phaseLocation2=WallGo.Fields(vev_LT)),
        ds,
    )
    ws = mgr.setupWallSolver(WallGo.WallSolverSettings(True, 50.0, 5.0))
    c1, c2, T_plus, T_minus, v_mid = ws.eom.hydrodynamics.findHydroBoundaries(vw)
    wp = WallParams(widths=widths, offsets=offsets)
    ws.eom._updateGrid(wp, v_mid)

    # Interpolate exact dense profile onto current WallGo grid
    grid = ws.grid
    zg = grid.xiValues
    nf = phi_d.shape[1]
    phi_g = np.column_stack([np.interp(zg, z_d, phi_d[:, j]) for j in range(nf)])
    phi_full = np.vstack([vev_LT[None, :], phi_g, vev_HT[None, :]])
    T_g = np.interp(zg, z_b, T_prof)
    v_g = np.interp(zg, z_b, v_prof)
    T_full = np.concatenate(([T_minus], T_g, [T_plus]))
    v_full = np.concatenate(([v_g[0]], v_g, [v_g[-1]]))

    bg = BoltzmannBackground(v_mid, v_full, Fields.castFromNumpy(phi_full), T_full)
    bs = ws.boltzmannSolver
    bs.setBackground(bg)
    bres = bs.getDeltas()
    crit1, crit2 = bs.checkLinearization(bres.deltaF)

    # Differential friction pressure weighting
    df_poly = Polynomial(bres.deltaF, grid, ("Array", bs.basisM, bs.basisN, bs.basisN), ("Array", "z", "pz", "pp"), False)
    df_poly.changeBasis(("Array", "Cardinal", "Cardinal", "Cardinal"))
    df_vals = df_poly.coefficients

    msqFull = np.array([p.msqVacuum(bg.fieldProfiles) for p in bs.offEqParticles])
    msqPoly = Polynomial(msqFull, grid, ("Array", "Cardinal"), "z", True)
    dmsqdChi = msqPoly.derivative(axis=1).coefficients[:, 1:-1, None, None]

    pz = grid.pzValues[None, None, :, None]
    pp = grid.ppValues[None, None, None, :]
    msq = msqFull[:, 1:-1, None, None]
    E = np.sqrt(msq + pz**2 + pp**2)
    T_arr = bg.temperatureProfile[None, 1:-1, None, None]
    v_arr = bg.velocityProfile[None, 1:-1, None, None]
    gamma_pl = 1.0 / np.sqrt(1.0 - v_arr**2)
    E_pl = gamma_pl * (E - v_arr * pz)
    p_mag = np.sqrt(pz**2 + pp**2)

    chi, rz, rp = grid.getCompactCoordinates(endpoints=False)
    w_chi = np.pi / grid.M * np.sqrt(1.0 - chi**2)
    w_rz = np.pi / grid.N * np.sqrt(1.0 - rz**2)
    w_rp = np.pi / (grid.N - 1) * np.sqrt(1.0 - rp**2)
    w_rp[0] *= 0.5
    _, dpzdrz, dppdrp = grid.getCompactificationDerivatives()
    quad_w = (w_chi[None, :, None, None] * (w_rz * dpzdrz)[None, None, :, None] * (w_rp * dppdrp)[None, None, None, :])
    dofs = np.array([p.totalDOFs for p in bs.offEqParticles])[:, None, None, None]

    w_abs = np.abs(dofs * dmsqdChi * pp / (4.0 * np.pi**2 * E) * df_vals * quad_w)
    ratio_list = []
    wt_list = []
    neg_p_frac = 0.0
    tot_w = float(np.sum(w_abs))
    for ip, p in enumerate(bs.offEqParticles):
        stat = -1 if p.statistics == "Fermion" else 1
        x = E_pl[ip] / T_arr[0]
        feq = 1.0 / (np.exp(np.minimum(x, 60.0)) - stat)
        r = np.abs(df_vals[ip]) / np.maximum(feq, 1e-18)
        w = w_abs[ip]
        ratio_list.append(r.ravel())
        wt_list.append(w.ravel())
        neg_mask = (feq + df_vals[ip]) < 0.0
        neg_p_frac += float(np.sum(w[neg_mask])) / max(tot_w, 1e-300)

    ratios = np.concatenate(ratio_list)
    wts = np.concatenate(wt_list)
    order = np.argsort(ratios)
    rs = ratios[order]
    cw = np.cumsum(wts[order]) / max(np.sum(wts), 1e-300)
    p50 = float(rs[np.searchsorted(cw, 0.50)])
    p90 = float(rs[np.searchsorted(cw, 0.90)])
    frac_gt_03 = float(np.sum(wts[ratios > 0.3]) / max(tot_w, 1e-300))
    frac_gt_05 = float(np.sum(wts[ratios > 0.5]) / max(tot_w, 1e-300))
    frac_gt_10 = float(np.sum(wts[ratios > 1.0]) / max(tot_w, 1e-300))
    frac_gt_20 = float(np.sum(wts[ratios > 2.0]) / max(tot_w, 1e-300))

    # Also compute exact proxy dP_out(df + df_2) / P_out(df)
    df_sq_poly = df_poly * df_poly
    df_sq_poly.changeBasis(("Array", bs.basisM, bs.basisN, bs.basisN))
    op, _, _, coll = bs.buildLinearEquations()
    src2 = np.sum(coll * df_sq_poly.coefficients[None, None, None, None, ...], axis=(4, 5, 6, 7))
    df2 = np.linalg.solve(op, np.reshape(src2, src2.size, order="C")).reshape(bres.deltaF.shape, order="C")
    df2_poly = Polynomial(df2, grid, ("Array", bs.basisM, bs.basisN, bs.basisN), ("Array", "z", "pz", "pp"), False)
    df2_poly.changeBasis(("Array", "Cardinal", "Cardinal", "Cardinal"))
    integrand = dofs * dmsqdChi * dpzdrz[None, None, :, None] * dppdrp[None, None, None, :] * pp / (4.0 * np.pi**2 * E)
    P_df = float(np.sum(df_poly.integrate((1, 2, 3), integrand).coefficients))
    P_df2 = float(np.sum(df2_poly.integrate((1, 2, 3), integrand).coefficients))

    # Bulk-only max |df/feq| (E_pl/T < 3)
    x0 = E_pl[0] / T_arr[0]
    feq0 = 1.0 / (np.exp(np.minimum(x0, 60.0)) + 1.0)
    m3 = (x0 < 3.0) & (p_mag[0] < 3.0 * T_arr[0])
    df_feq_bulk_max = float(np.max(np.abs(df_vals[0][m3]) / feq0[m3]))

    # Peak location in (z*Tn, E_pl/T) of weighted |df/feq| > 1
    row = {
        "label": label,
        "alpha_n": alpha_n,
        "v_w_exact": vw,
        "lin1": float(crit1),
        "lin2_wallgo": float(crit2),
        "P_df2_over_P_df": float(abs(P_df2) / max(abs(P_df), 1e-300)),
        "df_feq_bulk_max": df_feq_bulk_max,
        "df_feq_p50_Pwt": p50,
        "df_feq_p90_Pwt": p90,
        "P_frac_gt_0.3": frac_gt_03,
        "P_frac_gt_0.5": frac_gt_05,
        "P_frac_gt_1.0": frac_gt_10,
        "P_frac_gt_2.0": frac_gt_20,
        "P_frac_neg_f": neg_p_frac,
    }
    print(
        f"[{label}] alN={alpha_n:.5f} vw={vw:.4f} | lin1={crit1:.3f} lin2={crit2:.2e} |P2/P1|={row['P_df2_over_P_df']:.2e} | "
        f"P-wt df/feq: p50={p50:.2f} p90={p90:.2f} | frac(>0.5)={frac_gt_05:.1%} (>1)={frac_gt_10:.1%} (>2)={frac_gt_20:.1%} (f<0)={neg_p_frac:.2%}",
        flush=True,
    )
    return row


def main():
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"

    rows = []
    for M in [750, 625, 600, 575, 562, 560, 558]:
        p = DATA_DIR / f"profile_smeft_M{M}.npz"
        if p.exists():
            m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
            rows.append(analyze_profile(f"SMEFT_M{M}_top", m, p, coll_top, ds_sm))
    for lbl in ["xSM_WGdef_ms120_lhs0.90_T100", "xSM1_ms100_lhs0.90_T75", "xSM1_ms100_lhs0.90_T70", "xSM1_ms100_lhs0.90_T62", "xSM1_ms100_lhs0.90_T52"]:
        p = DATA_DIR / f"profile_{lbl}.npz"
        if p.exists():
            ms = 120.0 if "ms120" in lbl else 100.0
            m = SingletSMZ2(allowOutOfEquilibriumGluon=False)
            m.updateModel({"RGScale": 125.0, "v0": 246.0, "MW": 80.379, "MZ": 91.1876, "Mt": 173.0, "g3": 1.2279920495357861, "mh1": 125.0, "mh2": ms, "lHS": 0.9, "lSS": 1.0})
            rows.append(analyze_profile(lbl, m, p, coll_top, ds_xsm, ini=ini_xsm))

    if rows:
        out_j = DATA_DIR / "nonlinear_df_audit.json"
        out_c = DATA_DIR / "nonlinear_df_audit.csv"
        json.dump(rows, open(out_j, "w"), indent=2)
        with open(out_c, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"[saved] {out_c} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
