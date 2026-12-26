"""
Extra Segment 3 runs on 1 core (keeps total swarm load <= 3 cores):
  1. Fast independent FD quadrature convergence check (n_pts = 801, 1601, 3201) on saved profiles.
  2. Full Pauli-bound & |delta f| / |delta f / f_tot| / |delta f / f_sym| audit on all saved profiles.
  3. Z2-xSM (xSM_WGdef_ms120_lhs0.90_T100) convergence table (M=20,30,45,60; tol; mfp; N=21).
  4. High-alpha_n & peak-shift N=21 checks for SMEFT (M=650, M=575 at M_grid=20).
  5. Extra physical probes:
       - SMEFT M=560 (alpha_n=0.1227) with top+W (M_grid=20, m_th=0) to test W-friction stabilization.
       - LightHiggs mH=70, mH=50 at N=15, M_grid=20 (StandardModel/CollisionOutput_N15).
  6. Clean Cubic-Quartic Tn=0.97Tc diagnostic (why lam_final=0.025 & fd=3.13e-2).

Writes to separate files (pauli_df_audit.*, fd_quad_conv.*, convergence_xsm.*, extra_probes.*)
and appends M650/M575 N=21 rows to convergence_N.* (not touched by running tasks).
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
import warnings

import numpy as np
import scipy.interpolate

warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REPO_MODELS = ROOT / ".tmp" / "PC-014513" / "WallGo_repo" / "Models"
DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_MODELS))
sys.path.insert(0, str(REPO_MODELS / "SingletStandardModel_Z2"))
sys.path.insert(0, str(REPO_MODELS / "StandardModel"))

import WallGo
from WallGo import Fields, Polynomial
from WallGo.containers import BoltzmannBackground, WallParams
from exact_eom_solver import compute_dVout, _eval_R_rms_trapz
from models import SMEFTPhi6Model, CubicQuarticTestModel
from run_benchmarks import SMEFT_TN_TABLE, run_pair, save_rows
from singletStandardModelZ2 import SingletSMZ2
from standardModel import StandardModel


def load_json(name: str) -> list[dict]:
    p = DATA_DIR / f"{name}.json"
    return json.load(open(p)) if p.exists() else []


def upsert_row(rows: list[dict], new_row: dict, key: str = "label") -> list[dict]:
    lbl = new_row[key]
    for i, r in enumerate(rows):
        if r.get(key) == lbl:
            rows[i] = new_row
            return rows
    rows.append(new_row)
    return rows


def setup_bg_from_npz(label: str, model, prof_path: pathlib.Path, coll_dir: pathlib.Path, ds, ini=None):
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
    return ws, d, bg, T_plus, T_minus, alpha_n, vw


def step1_fd_quad_and_pauli():
    print("\n=== STEP 1: FD QUADRATURE CONVERGENCE & PAULI / |df| AUDIT ===", flush=True)
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"

    targets = []
    for M in [750, 625, 600, 575, 562]:
        p = DATA_DIR / f"profile_smeft_M{M}.npz"
        if p.exists():
            targets.append((f"SMEFT_M{M}_top", SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False), p, ds_sm, None))
    for lbl in ["xSM_WGdef_ms120_lhs0.90_T100", "xSM1_ms100_lhs0.90_T75", "xSM1_ms100_lhs0.90_T70", "xSM1_ms100_lhs0.90_T62", "xSM1_ms100_lhs0.90_T52"]:
        p = DATA_DIR / f"profile_{lbl}.npz"
        if p.exists():
            ms = 120.0 if "ms120" in lbl else 100.0
            m = SingletSMZ2(allowOutOfEquilibriumGluon=False)
            m.updateModel({"RGScale": 125.0, "v0": 246.0, "MW": 80.379, "MZ": 91.1876, "Mt": 173.0, "g3": 1.2279920495357861, "mh1": 125.0, "mh2": ms, "lHS": 0.9, "lSS": 1.0})
            targets.append((lbl, m, p, ds_xsm, ini_xsm))

    fd_rows = []
    pauli_rows = []
    for label, model, prof_path, ds, ini in targets:
        ws, d, bg, T_plus, T_minus, alpha_n, vw = setup_bg_from_npz(label, model, prof_path, coll_top, ds, ini=ini)
        bs = ws.boltzmannSolver
        bs.setBackground(bg)
        bres = bs.getDeltas()
        grid = ws.grid

        # FD quadrature check on subset of key profiles
        if label in ("SMEFT_M600_top", "SMEFT_M562_top", "xSM_WGdef_ms120_lhs0.90_T100"):
            z_d = d["z_dense"]
            phi_d = d["phi_dense"]
            dphi_d = d["dphi_dense"]
            z_b = d["z_boltz"]
            T_prof = d["T_prof"]
            D00 = d["Delta00"]
            Tn = float(d["T_n"])
            # Local gradient width from dphi_dense
            nf = phi_d.shape[1]
            vnorm = np.linalg.norm(d["vev_HT"] - d["vev_LT"])
            max_grad = float(np.max(np.linalg.norm(dphi_d, axis=1)))
            L_eff = vnorm / max(2.0 * max_grad, 1e-30)
            z_max = min(20.0 * L_eff, float(z_d[-1]))
            T_pad = np.concatenate(([T_minus], T_prof, [T_plus]))
            z_pad = np.concatenate(([-max(z_max, abs(z_b[0]) * 1.1) - 1e-6], z_b, [max(z_max, abs(z_b[-1]) * 1.1) + 1e-6]))
            row_fd = {"label": label, "alpha_n": alpha_n, "L_eff_T": float(L_eff * Tn), "z_max_over_L": float(z_max / L_eff)}
            for n_pts in [801, 1601, 3201]:
                z_u = np.linspace(-z_max, z_max, n_pts)
                dz = z_u[1] - z_u[0]
                phi_u = np.column_stack([scipy.interpolate.CubicSpline(z_d, phi_d[:, j])(z_u) for j in range(nf)])
                T_u = scipy.interpolate.PchipInterpolator(z_pad, T_pad)(z_u[1:-1])
                D_u = np.zeros((D00.shape[0], n_pts - 2))
                for ip in range(D00.shape[0]):
                    D_pad = np.concatenate(([0.0], D00[ip], [0.0]))
                    vals = scipy.interpolate.PchipInterpolator(z_pad, D_pad)(z_u[1:-1])
                    vals[(z_u[1:-1] <= z_pad[0]) | (z_u[1:-1] >= z_pad[-1])] = 0.0
                    D_u[ip] = vals
                d2phi_fd = (phi_u[2:] - 2.0 * phi_u[1:-1] + phi_u[:-2]) / dz**2
                dVdPhi = np.asarray(ws.eom.thermo.effectivePotential.derivField(Fields.castFromNumpy(phi_u[1:-1]), T_u), dtype=float)
                if dVdPhi.ndim == 1:
                    dVdPhi = dVdPhi[:, None]
                dVout = compute_dVout(ws.eom, phi_u[1:-1], D_u)
                R_fd = -d2phi_fd + dVdPhi + dVout
                rms = _eval_R_rms_trapz(z_u[1:-1], R_fd, d2phi_fd, dVdPhi, dVout)
                row_fd[f"fd_rms_{n_pts}"] = float(np.max(rms))
                row_fd[f"dz_over_L_{n_pts}"] = float(dz / L_eff)
            fd_rows.append(row_fd)
            print(f"[FD] {label}: 801={row_fd['fd_rms_801']:.3e}, 1601={row_fd['fd_rms_1601']:.3e}, 3201={row_fd['fd_rms_3201']:.3e}", flush=True)

        # Pauli / |df| / |df/f_tot| / |df/f_sym| audit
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
        chi, rz, rp = grid.getCompactCoordinates(endpoints=False)
        w_chi = np.pi / grid.M * np.sqrt(1.0 - chi**2)
        w_rz = np.pi / grid.N * np.sqrt(1.0 - rz**2)
        w_rp = np.pi / (grid.N - 1) * np.sqrt(1.0 - rp**2)
        w_rp[0] *= 0.5
        _, dpzdrz, dppdrp = grid.getCompactificationDerivatives()
        quad_w = (w_chi[None, :, None, None] * (w_rz * dpzdrz)[None, None, :, None] * (w_rp * dppdrp)[None, None, None, :])
        dofs = np.array([p.totalDOFs for p in bs.offEqParticles])[:, None, None, None]
        w_abs = np.abs(dofs * dmsqdChi * pp / (4.0 * np.pi**2 * E) * df_vals * quad_w)
        tot_w = float(np.sum(w_abs))

        # Top quark (species 0) Pauli check & pressure-weighted diagnostics
        p0 = bs.offEqParticles[0]
        stat = -1 if p0.statistics == "Fermion" else 1
        x = E_pl[0] / T_arr[0]
        feq = 1.0 / (np.exp(np.minimum(x, 60.0)) - stat)
        ftot = feq + df_vals[0]
        x_sym = E[0] / T_arr[0]
        fsym = 1.0 / (np.exp(np.minimum(x_sym, 60.0)) - stat)
        w0 = w_abs[0]
        wt_norm = w0 / max(float(np.sum(w0)), 1e-300)

        p_row = {
            "label": label,
            "alpha_n": alpha_n,
            "v_w_exact": vw,
            "min_ftot": float(np.min(ftot)),
            "max_ftot": float(np.max(ftot)),
            "max_abs_df": float(np.max(np.abs(df_vals[0]))),
            "Pwt_abs_df": float(np.sum(wt_norm * np.abs(df_vals[0]))),
            "Pwt_df_over_ftot": float(np.sum(wt_norm * np.abs(df_vals[0]) / np.maximum(np.abs(ftot), 1e-18))),
            "Pwt_df_over_fsym": float(np.sum(wt_norm * np.abs(df_vals[0]) / np.maximum(fsym, 1e-18))),
            "P_frac_neg_f": float(np.sum(w0[ftot < 0.0]) / max(tot_w, 1e-300)),
            "P_frac_gt_1_feq": float(np.sum(w0[(np.abs(df_vals[0]) / np.maximum(feq, 1e-18)) > 1.0]) / max(tot_w, 1e-300)),
            "P_frac_gt_2_feq": float(np.sum(w0[(np.abs(df_vals[0]) / np.maximum(feq, 1e-18)) > 2.0]) / max(tot_w, 1e-300)),
        }
        pauli_rows.append(p_row)
        print(
            f"[Pauli] {label}: min_f={p_row['min_ftot']:.4f} max_f={p_row['max_ftot']:.4f} "
            f"max|df|={p_row['max_abs_df']:.4f} Pwt|df|={p_row['Pwt_abs_df']:.4f} "
            f"Pwt|df/ftot|={p_row['Pwt_df_over_ftot']:.3f} Pwt|df/fsym|={p_row['Pwt_df_over_fsym']:.3f}",
            flush=True,
        )

    save_rows("fd_quad_conv", fd_rows)
    save_rows("pauli_df_audit", pauli_rows)


def step2_xsm_convergence():
    print("\n=== STEP 2: Z2-xSM (WGdef T=100) CONVERGENCE ===", flush=True)
    coll_11 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])

    rows = load_json("convergence_xsm")
    configs = [
        ("conv_xSM_M20",     20, 11, coll_11,  50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        ("conv_xSM_M30",     30, 11, coll_11,  50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        ("conv_xSM_M45",     45, 11, coll_11,  50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        ("conv_xSM_M60",     60, 11, coll_11,  50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        ("conv_xSM_tol1e-4", 30, 11, coll_11,  50.0, 20.0, 1e-4, 2e-3, 1e-3, 0.65),
        ("conv_xSM_tol1e-6", 30, 11, coll_11,  50.0, 20.0, 1e-6, 5e-4, 2e-4, 0.65),
        ("conv_xSM_mfp25",   30, 11, coll_11,  25.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        ("conv_xSM_mfp100",  30, 11, coll_11, 100.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        ("conv_xSM_N21_M20", 20, 21, coll_21,  50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
    ]
    for label, M_g, N_g, cdir, mfp, zf, btol, otol, vtol, relx in configs:
        if any(r.get("label") == label and r.get("ok_exact") for r in rows):
            continue
        model = SingletSMZ2(allowOutOfEquilibriumGluon=False)
        model.updateModel({
            "RGScale": 125.0, "v0": 246.0, "MW": 80.379, "MZ": 91.1876, "Mt": 173.0,
            "g3": 1.2279920495357861, "mh1": 125.0, "mh2": 120.0, "lHS": 0.90, "lSS": 1.0,
        })
        try:
            r = run_pair(
                label=label, model=model,
                phase_info=WallGo.PhaseInfo(temperature=100.0, phaseLocation1=WallGo.Fields([0.0, 110.0]), phaseLocation2=WallGo.Fields([200.0, 0.0])),
                deriv_settings=ds_xsm, collision_dir=cdir,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=M_g, N_grid=N_g, include_off_eq=True, mfp_scale=mfp,
                bvp_tol=btol, z_max_factor=zf, outer_tol=otol, vw_tol=vtol,
                relaxation=relx, config_ini=ini_xsm, try_detonation=False,
            )
        except Exception as e:
            r = {"label": label, "error": str(e)}
            print(f"[{label}] ERR: {e}", flush=True)
        rows = upsert_row(rows, r)
        save_rows("convergence_xsm", rows)


def step3_high_alpha_N21():
    print("\n=== STEP 3: SMEFT N=21 AT M=650 (PEAK) & M=575 (STRONG) ===", flush=True)
    coll_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
    rows = load_json("convergence_N")
    for M, relx in [(650, 0.55), (575, 0.50)]:
        label = f"convN_SM{M}_N21_M20"
        if any(r.get("label") == label and r.get("ok_exact") for r in rows):
            continue
        Tc, Tn, phin = SMEFT_TN_TABLE[M]
        m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
        try:
            r = run_pair(
                label=label, model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds_sm, collision_dir=coll_21,
                yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                M_grid=20, N_grid=21, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=relx,
            )
        except Exception as e:
            r = {"label": label, "error": str(e)}
            print(f"[{label}] ERR: {e}", flush=True)
        r["M_cutoff"] = M
        rows = upsert_row(rows, r)
        save_rows("convergence_N", rows)


def step4_extra_probes():
    print("\n=== STEP 4: EXTRA PROBES (M560 top+W, LH N=15, CQ 0.97Tc) ===", flush=True)
    coll_ew_11 = REPO_MODELS / "StandardModel" / "CollisionOutput_N11"
    coll_ew_15 = REPO_MODELS / "StandardModel" / "CollisionOutput_N15"
    ini_lh = REPO_MODELS / "StandardModel" / "standardModelConfig.ini"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
    ds_lh = WallGo.VeffDerivativeSettings(temperatureVariationScale=0.75, fieldValueVariationScale=[50.0])
    rows = load_json("extra_probes")

    # SMEFT M=560 top+W (alpha_n = 0.12267, runaway in top-only)
    lbl = "SMEFT_M560_topW_mth0_M20"
    if not any(r.get("label") == lbl and r.get("ok_exact") for r in rows):
        Tc, Tn, phin = SMEFT_TN_TABLE[560]
        m = SMEFTPhi6Model(cutoff_M=560, particle_mode="top_W", include_thermal_mass_in_boltz=False)
        try:
            r = run_pair(
                label=lbl, model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds_sm, collision_dir=coll_ew_11,
                yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                M_grid=20, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=2e-3, vw_tol=1e-3, relaxation=0.60,
            )
        except Exception as e:
            r = {"label": lbl, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        r["M_cutoff"] = 560
        rows = upsert_row(rows, r)
        save_rows("extra_probes", rows)

    # Also SMEFT M=562 top-only N=11 M=20 exact apples-to-apples? We already have conv_SM562_M20!
    # Check LightHiggs mH=70 & mH=50 at N=15, M_grid=20
    for mH, Tn in [(70.0, 102.344), (50.0, 83.4251)]:
        lbl = f"LH_mH{int(mH)}_N15_M20"
        if any(r.get("label") == lbl and r.get("ok_exact") for r in rows):
            continue
        model = StandardModel()
        model.updateModel({"v0": 246.0, "mW": 80.4, "mZ": 91.2, "mt": 174.0, "g3": 1.2279920495357861, "mH": mH})
        try:
            r = run_pair(
                label=lbl, model=model,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([Tn])),
                deriv_settings=ds_lh, collision_dir=coll_ew_15,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=20, N_grid=15, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=2e-3, vw_tol=1e-3, relaxation=0.65,
                config_ini=ini_lh,
            )
        except Exception as e:
            r = {"label": lbl, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        r["mH"] = mH
        rows = upsert_row(rows, r)
        save_rows("extra_probes", rows)

    # SMEFT M=575 top+W? Skip here unless needed (task-348 is already running it!).
    # Check Cubic-Quartic Tn=0.97Tc with M=30, relaxed bvp_tol=2e-5, outer_tol=5e-4, relaxation=0.50
    lbl = "CQ_Tn0.97Tc_recheck"
    if not any(r.get("label") == lbl and r.get("ok_exact") for r in rows):
        m = CubicQuarticTestModel()
        Tc, phic, Lc = m.Tc_and_phic()
        p_cq = m.modelParameters
        Tn = 0.97 * Tc
        phi_min = (3.0 * p_cq["E"] * Tn + np.sqrt(max(0.0, 9.0 * p_cq["E"]**2 * Tn**2 - 8.0 * p_cq["lam"] * p_cq["D"] * (Tn**2 - p_cq["T0"]**2)))) / (2.0 * p_cq["lam"])
        try:
            r = run_pair(
                label=lbl, model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([float(phi_min)])),
                deriv_settings=ds_sm, collision_dir=None,
                yt=0.99, gs=1.228,
                M_grid=30, N_grid=11, include_off_eq=False, mfp_scale=20.0,
                bvp_tol=2e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=2e-4,
                relaxation=0.50, try_detonation=False,
            )
        except Exception as e:
            r = {"label": lbl, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        r["Tn_over_Tc"] = 0.97
        rows = upsert_row(rows, r)
        save_rows("extra_probes", rows)


def main():
    step1_fd_quad_and_pauli()
    step2_xsm_convergence()
    step3_high_alpha_N21()
    step4_extra_probes()
    print("\n=== ALL EXTRA RUNS COMPLETE ===", flush=True)


if __name__ == "__main__":
    main()
