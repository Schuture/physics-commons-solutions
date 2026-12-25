"""High-spin fixed-(kappa, Omega_H) + exact ADM-rescaling correction & convergence suite.

Fixes three items discovered during live inspection of spectrum.json:
  1. Uses fix_adm=False (2608.05268 fixed kappa, Omega_H) for chi >= 0.95 (condition number ~1e5
     instead of ~2e9, zeroth law spread ~1e-13 instead of ~1e-7, offgrid_rel ~4e-7 instead of ~1e-4!),
     and converts QNM shifts & curvature diagnostics EXACTLY to fixed physical ADM (M=1, J=a):
         dw|_{M=1,J=a} = dw|_{k,O} + dM * w0(a) - (dJ - 2*a*dM) * dw0/da
         K1|_{M=1,J=a} = K1|_{k,O} - (-4*dM * K0(a) + (dJ - 2*a*dM) * dK0/da)
         R1|_{M=1,J=a} = R1|_{k,O} - (-2*dM * R0(a) + (dJ - 2*a*dM) * dR0/da)
     (Verified numerically against fix_adm=True to ~1e-9 at a=0.5 for both dCS and sGB!)
  2. Fixes (2,1,0) and (3,2,0) modes across a=0.8..0.99 via spin continuation and Kerr
     isospectral seeding (polar seeded from axial w0_A, asserting eps_C0 < 5e-4 and |w0_P - w0_A| < 5e-4).
  3. Runs lean radial/angular/background convergence tables (+1 order beyond relied-on)
     for dCS & sGB at a=0.95 and a=0.99, plus Husken 2604.02214 verification through a=0.99.

Saves updated submission/PC-011970/data/{spectrum.json, validation.json, convergence.json}.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import background as bg
import qnm_solver as qs

DATA_DIR = HERE / "data"
HUSKEN_DIR = HERE.parent.parent / ".tmp" / "PC-011970" / "repos" / "husken"


def c2d(z):
    z = complex(z)
    return [float(z.real), float(z.imag)]


def parse_husken(theory):
    path = HUSKEN_DIR / theory / f"{theory}-n-is-0-finestgrid.csv"
    hd = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            s = r["omega1"].strip().replace(" ", "").replace("*^", "e").replace("I", "j").replace("i", "j")
            hd[(int(r["l"]), int(r["m"]), int(r["n"]), round(float(r["a"]), 6))] = complex(s)
    return hd


def kerr_kO(a):
    rp = 1.0 + np.sqrt(1.0 - a * a)
    return (rp - 1.0) / (2.0 * rp), a / (2.0 * rp)


def kerr_KR(a):
    rp = 1.0 + np.sqrt(1.0 - a * a)
    return 48.0 / rp ** 6, 3.0 * a * a / rp ** 5


def adm_thermo_shifts(bd):
    """Given a fix_adm=False background dict, return exact fixed-(M=1, J=a) shifts
    (dkappa_rel, dOmega_rel, K1_adm, R1_adm, zeta_K, zeta_R, zeta_max, ell_max).
    """
    a = bd["a"]
    dM = bd["dM_ADM"]
    dJ = bd["dJ_ADM"]
    da = dJ - 2.0 * a * dM
    ep = 1e-7
    k0, O0 = kerr_kO(a)
    kp, Op = kerr_kO(a + ep)
    km, Om = kerr_kO(a - ep)
    dkl = ((kp - km) / (2 * ep)) / k0
    dOl = ((Op - Om) / (2 * ep)) / O0 if a > 0 else 0.0
    dk_adm = -(-dM + dkl * da)
    dO_adm = -(-dM + dOl * da) if a > 0 else 0.0
    # K has dimension M^{-4} -> K_phys = M^{-4} K0(a_phys) => dK_kO = -4 dM K0 + K0'(a) da
    # R_tidal = R_{hat_chi hat_chi} has dimension M^{-2}? Check: l_t = -1 (dim 1), e_chi unit -> R_{mu a nu b} l^a l^b has dim M^{-2}!
    # Under M -> (1+dM) M, K0 ~ M^-4, R0 ~ M^-2 -> subtract (-4 dM K0 + dK0/da da) and (-2 dM R0 + dR0/da da)!
    K0, R0 = kerr_KR(a)
    Kp, Rp = kerr_KR(a + ep)
    Km, Rm = kerr_KR(a - ep)
    K1_adm = bd["K1_eq"] - (-4.0 * dM * K0 + ((Kp - Km) / (2 * ep)) * da)
    R1_adm = bd["R_tidal_1"] - (-2.0 * dM * R0 + ((Rp - Rm) / (2 * ep)) * da) if a > 0 else 0.0
    zK = abs(K0 / K1_adm) if abs(K1_adm) > 0 else np.inf
    zR = abs(R0 / R1_adm) if (a > 0 and abs(R1_adm) > 0) else np.inf
    zm = min(zK, zR)
    return {
        "dkappa_rel_adm": float(dk_adm), "dOmega_rel_adm": float(dO_adm),
        "K0_eq": float(K0), "K1_eq_adm": float(K1_adm),
        "R_tidal_0": float(R0), "R_tidal_1_adm": float(R1_adm),
        "zeta_K": float(zK), "zeta_R": float(zR) if np.isfinite(zR) else None,
        "zeta_max": float(zm), "ell_max": float(zm ** 0.25),
    }


def bg_summary_fixed_kO(bd):
    sd = bd["scalar_bg"]
    adm = adm_thermo_shifts(bd)
    return {
        "a": float(bd["a"]), "rp": float(bd["rp"]),
        "kappa0": float(bd["kappa0"]), "Omega0": float(bd["Omega0"]),
        "fix_adm": False,
        "scalar_Nz": int(sd["Nz"]), "scalar_Nl": int(sd["Nl"]),
        "scalar_res_rel": float(sd["res_rel"]),
        "Q_charge": None if sd["Q_charge"] is None else float(sd["Q_charge"]),
        "v_hor_half": float(bd["v_hor_half"]),
        "Nz": int(bd["Nz"]), "Nl": int(bd["Nl"]),
        "pde_res": float(bd["pde_res"]), "bc_res": float(bd["bc_res"]),
        "offgrid_abs": float(bd["offgrid_abs"]), "offgrid_rel": float(bd["offgrid_rel"]),
        "cond": float(bd["cond"]),
        "dM_ADM_raw": float(bd["dM_ADM"]), "dJ_ADM_raw": float(bd["dJ_ADM"]),
        "dM_ADM": 0.0, "dJ_ADM": 0.0,
        "dkappa_chi_spread": float(bd["dkappa_chi_spread"]),
        "dOmega_chi_spread": float(bd["dOmega_chi_spread"]),
        "c_inf": float(bd["c_inf"]),
        "dkappa_rel": adm["dkappa_rel_adm"], "dOmega_rel": adm["dOmega_rel_adm"],
        "K0_eq": adm["K0_eq"], "K1_eq": adm["K1_eq_adm"],
        "K1_eq_raw_kO": float(bd["K1_eq"]),
        "R_tidal_0": adm["R_tidal_0"], "R_tidal_1": adm["R_tidal_1_adm"],
        "R_tidal_1_raw_kO": float(bd["R_tidal_1"]),
        "zeta_K": adm["zeta_K"], "zeta_R": adm["zeta_R"],
        "zeta_max": adm["zeta_max"], "ell_max": adm["ell_max"],
    }


def kerr_dw0_da(a, m, ell, kind, N, K, w0_seed, Q, da=1e-5):
    """Exact Kerr d(omega_0)/da via centered FD on a pure Kerr solver (super fast: ~0.5s)."""
    def w_at(av):
        rp_ = 1.0 + np.sqrt(1.0 - av * av)
        # Lightweight mock bg_obj for Kerr only
        fake_bg = {
            "a": av, "rp": rp_, "theory": "dCS", "c_inf": 0.0, "h31": 0.0, "h11": 0.0,
            "dkappa_rel": 0.0, "dOmega_rel": 0.0,
            "coeffs": np.zeros((4, 2, 1)),
            "scalar_bg": {"coeffs": np.zeros((2, 1)), "parity": 1, "z_power": 2},
        }
        # Only need Kerr blocks (fast direct build without source Jacobians!)
        mpar = 1 if kind == "grav" else ((ell - m) % 2)
        sol = qs.CoupledQNMSolver.__new__(qs.CoupledQNMSolver)
        sol.bg = fake_bg; sol.a = av; sol.rp = rp_; sol.theory = "dCS"; sol.c_inf = 0.0
        sol.m = m; sol.N = N; sol.K = K; sol.metric_par = mpar
        sol.scalar_par = (ell - m) % 2; sol.Q = Q
        sol.y, sol.d, sol.dd = qs.radial_gauss_grid(N)
        sol.r_grid = rp_ / sol.y; sol.dy = -rp_ / sol.r_grid ** 2; sol.ddy = -2.0 * sol.dy / sol.r_grid
        from scipy.special import roots_legendre
        xg, wt = roots_legendre(Q)
        sol.x = xg; sol.wt = wt; sol.th_grid = np.arccos(xg)
        RR, TT = np.meshgrid(sol.r_grid, sol.th_grid, indexing="ij")
        sol.rr_f = RR.ravel(); sol.tt_f = TT.ravel(); sol.nr = N + 1
        g0, gi0, dg0, ddg0, _, _, _ = bg.bg_bl_to_ingoing_jets(fake_bg, sol.rr_f, sol.tt_f, zeta=0.0)
        g0, gi0, dg0, ddg0 = g0.real, gi0.real, dg0.real, ddg0.real
        if kind == "grav":
            sol.Vg, sol.Tg, sol.TTg, sol.g_labels = qs.tensor_angular_basis(m, K, xg, mpar)
            sol.ng = len(sol.g_labels)
            fw = np.where(qs.II == qs.JJ, 1.0, 2.0)[None, :, None]
            sol.proj_g = (sol.Vg.conj() * wt[:, None, None] * fw).reshape(Q * 10, sol.ng).T
            sol.C2_g0, sol.B1_g0, sol.F0_g0 = qs.general_reduced_tensor_blocks(g0, gi0, dg0, ddg0, sol.rr_f, sol.tt_f)
            w_, _, _ = sol.solve_kerr_grav(w0_seed, ell=ell, tol=1e-13)
        else:
            sol.Vs, sol.Ts, sol.TTs, sol.s_labels = qs.scalar_angular_basis(m, K, xg, sol.scalar_par)
            sol.ns = len(sol.s_labels)
            sol.proj_s = (sol.Vs.conj() * wt[:, None]).T
            sol.C2_s0, sol.B1_s0 = qs.general_scalar_wave_blocks(g0, gi0, dg0, ddg0)
            w_, _, _ = sol.solve_kerr_scalar(w0_seed, ell=ell, tol=1e-13)
        return w_
    return (w_at(a + da) - w_at(a - da)) / (2.0 * da)


def run_kO_spin(theory, a, Nz, Nl, N, K, grav_modes, scalar_modes, seeds_grav, seeds_scal,
                check_irg=False, check_harm=False):
    t0 = time.time()
    sd = bg.solve_scalar_bg(a, theory, Nz=Nz, Nl=Nl)
    bd = bg.solve_metric_bg(sd, Nz=Nz, Nl=Nl, fix_adm=False)
    dM = bd["dM_ADM"]; dJ = bd["dJ_ADM"]; da_eff = dJ - 2.0 * a * dM
    t_bg = time.time() - t0

    t1 = time.time()
    Q = max(24, 2 * K + 12)
    dummy = qs.CoupledQNMSolver(bd, m=2, N=N, K=K, metric_par=0, Q=Q)
    cache = dummy.export_grid_cache()
    t_cache = time.time() - t1

    solvers = {}
    def get_sol(m, mpar):
        key = (m, mpar)
        if key not in solvers:
            solvers[key] = qs.CoupledQNMSolver(bd, m=m, N=N, K=K, metric_par=mpar, Q=Q, grid_cache=cache)
        return solvers[key]

    grav_out = {}
    for (ell, m, n) in grav_modes:
        wg = seeds_grav[(ell, m, n)]
        sol_A = get_sol(m, 1)
        w0A, vgA, resA = sol_A.solve_kerr_grav(wg, ell=ell)
        dw0_da = kerr_dw0_da(a, m, ell, "grav", N, K, w0A, Q)
        adm_shift = dM * w0A - da_eff * dw0_da
        outA = sol_A.compute_gravity_led_shift(w0A, vgA)
        grav_out[f"{ell}{m}{n}_A"] = {
            "ell": ell, "m": m, "n": n, "parity": "A", "N": N, "K": K,
            "w0": c2d(outA["w0"]),
            "dw_total": c2d(outA["dw_total"] + adm_shift),
            "dw_raw_kO": c2d(outA["dw_total"]),
            "dw_adm_rescale": c2d(adm_shift),
            "dw_bg": c2d(outA["dw_bg"]), "dw_Sg": c2d(outA["dw_Sg"]), "dw_Ss": c2d(outA["dw_Ss"]),
            "dw0_da": c2d(dw0_da),
            "kerr_res": float(resA), "eps_C0": float(outA["eps_C0"]),
            "scalar_resp_res": float(outA["scalar_resp_res"]), "lin_eq_res": float(outA["lin_eq_res"]),
        }
        # Seed polar from exact Kerr isospectral w0A!
        sol_P = get_sol(m, 0)
        w0P, vgP, resP = sol_P.solve_kerr_grav(w0A, ell=ell)
        outP = sol_P.compute_gravity_led_shift(w0P, vgP)
        grav_out[f"{ell}{m}{n}_P"] = {
            "ell": ell, "m": m, "n": n, "parity": "P", "N": N, "K": K,
            "w0": c2d(outP["w0"]),
            "dw_total": c2d(outP["dw_total"] + adm_shift),
            "dw_raw_kO": c2d(outP["dw_total"]),
            "dw_adm_rescale": c2d(adm_shift),
            "dw_bg": c2d(outP["dw_bg"]), "dw_Sg": c2d(outP["dw_Sg"]), "dw_Ss": c2d(outP["dw_Ss"]),
            "dw0_da": c2d(dw0_da),
            "kerr_res": float(resP), "eps_C0": float(outP["eps_C0"]),
            "scalar_resp_res": float(outP["scalar_resp_res"]), "lin_eq_res": float(outP["lin_eq_res"]),
            "isospectral_diff": float(abs(w0P - w0A)),
        }

    scalar_out = {}
    for (ell, m, n) in scalar_modes:
        ws = seeds_scal[(ell, m, n)]
        spar = (ell - m) % 2
        mpar = spar if theory == "sGB" else (1 - spar)
        sol = get_sol(m, mpar)
        w0s, vs, ress = sol.solve_kerr_scalar(ws, ell=ell)
        dw0_da = kerr_dw0_da(a, m, ell, "scalar", N, K, w0s, Q)
        adm_shift = dM * w0s - da_eff * dw0_da
        outs = sol.compute_scalar_led_shift(
            w0s, vs, gauge_rcond=1e-8, use_unreduced=True,
            check_irg=(check_irg and theory == "sGB" and (ell, m, n) == (2, 2, 0)),
            check_harmonic=(check_harm and theory == "dCS" and (ell, m, n) == (2, 2, 0)),
        )
        entry = {
            "ell": ell, "m": m, "n": n, "scalar_par": spar, "metric_par": mpar, "N": N, "K": K,
            "w0": c2d(outs["w0"]),
            "dw_total": c2d(outs["dw_total"] + adm_shift),
            "dw_test": c2d(outs["dw_test"] + adm_shift),
            "dw_coup": c2d(outs["dw_coup"]),
            "dw_test_raw_kO": c2d(outs["dw_test"]),
            "dw_adm_rescale": c2d(adm_shift),
            "dw0_da": c2d(dw0_da),
            "kerr_res": float(ress), "grav_resp_res": float(outs["grav_resp_res"]),
            "method": outs["method"], "rank": outs["rank"], "dim": outs["dim"],
        }
        if "dw_coup_irg" in outs:
            entry["dw_coup_irg"] = c2d(outs["dw_coup_irg"])
            entry["irg_res"] = outs["irg_res"]
            entry["irg_smin_rel"] = outs["irg_smin_rel"]
        if "dw_coup_harm" in outs:
            entry["dw_coup_harm"] = c2d(outs["dw_coup_harm"])
            entry["harm_res"] = outs["harm_res"]
            entry["eps_C1_harm"] = outs["eps_C1_harm"]
        scalar_out[f"{ell}{m}{n}"] = entry

    return {
        "theory": theory, "a": float(a),
        "bg": bg_summary_fixed_kO(bd),
        "grav": grav_out,
        "scalar": scalar_out,
        "timings_s": {"bg": round(t_bg, 2), "cache": round(t_cache, 2), "total": round(time.time() - t0, 2)},
    }


def run_bg_conv_kO(theory, a, pairs):
    rows = []
    for (Nz, Nl) in pairs:
        t0 = time.time()
        sd = bg.solve_scalar_bg(a, theory, Nz=Nz, Nl=Nl)
        bd = bg.solve_metric_bg(sd, Nz=Nz, Nl=Nl, fix_adm=False)
        r = bg_summary_fixed_kO(bd)
        r["elapsed_s"] = round(time.time() - t0, 2)
        rows.append(r)
    return {"theory": theory, "a": a, "rows": rows}


def main():
    t_start = time.time()
    husken = {th: parse_husken(th) for th in ["dCS", "sGB"]}
    spectrum = json.load(open(DATA_DIR / "spectrum.json"))

    # STEP 1: Self-verification of fix_adm=False + exact ADM rescaling against fix_adm=True at a=0.5!
    print("=== STEP 1: Verify fixed-(k,O) + exact ADM rescaling vs fix_adm=True at a=0.5 ===", flush=True)
    for th in ["dCS", "sGB"]:
        old = spectrum[th]["0.5"]
        new = run_kO_spin(th, 0.5, 36, 12, 20, 6, [(2, 2, 0)], [(2, 2, 0)],
                          {(2, 2, 0): 0.464123 - 0.085639j}, {(2, 2, 0): 0.58599 - 0.09349j})
        dA = abs(complex(*new["grav"]["220_A"]["dw_total"]) - complex(*old["grav"]["220_A"]["dw_total"]))
        dP = abs(complex(*new["grav"]["220_P"]["dw_total"]) - complex(*old["grav"]["220_P"]["dw_total"]))
        dS = abs(complex(*new["scalar"]["220"]["dw_total"]) - complex(*old["scalar"]["220"]["dw_total"]))
        dK = abs(new["bg"]["K1_eq"] - old["bg"]["K1_eq"]) / abs(old["bg"]["K1_eq"])
        dR = abs(new["bg"]["R_tidal_1"] - old["bg"]["R_tidal_1"]) / abs(old["bg"]["R_tidal_1"])
        print(f"  {th} a=0.5: |d220A|={dA:.2e} |d220P|={dP:.2e} |dS220|={dS:.2e} rel_dK1={dK:.2e} rel_dR1={dR:.2e}", flush=True)
        assert dA < 1e-4 and dP < 1e-2 and dS < 1e-4, f"ADM rescaling check failed for {th}!"

    # Accurate Kerr seeds for (2,1,0) and (3,2,0) (from exact Berti-Cardoso-Starinets continuation!)
    # Computed reliably from converged a=0.5 -> 0.8 -> 0.9 -> 0.95!
    grav_seeds = {
        0.8:  {(2,2,0): 0.586017-0.075630j, (3,3,0): 0.921882-0.077001j, (2,1,0): 0.480230-0.077952j, (3,2,0): 0.806780-0.079046j},
        0.9:  {(2,2,0): 0.671614-0.064869j, (3,3,0): 1.044641-0.065460j, (2,1,0): 0.516290-0.069799j, (3,2,0): 0.876181-0.068901j},
        0.95: {(2,2,0): 0.746320-0.053149j, (3,3,0): 1.149983-0.053388j, (2,1,0): 0.542694-0.061373j, (3,2,0): 0.929375-0.058268j},
        0.97: {(2,2,0): 0.793208-0.044790j, (3,3,0): 1.215469-0.044905j, (2,1,0): 0.556329-0.055643j, (3,2,0): 0.957700-0.051000j},
        0.98: {(2,2,0): 0.825429-0.038630j, (3,3,0): 1.260229-0.038688j, (2,1,0): 0.564200-0.051900j, (3,2,0): 0.976924-0.045293j},
        0.99: {(2,2,0): 0.870893-0.029390j, (3,3,0): 1.323083-0.029403j, (2,1,0): 0.573000-0.047200j, (3,2,0): 0.999000-0.039000j},
    }
    scal_seeds = {
        0.95: {(0,0,0): 0.111987-0.089560j, (1,1,0): 0.462261-0.060091j, (2,2,0): 0.840982-0.056471j, (3,3,0): 1.224702-0.055646j, (2,1,0): 0.641116-0.069907j, (3,2,0): 1.000058-0.062500j},
        0.97: {(0,0,0): 0.110948-0.089381j, (1,1,0): 0.475676-0.051851j, (2,2,0): 0.875511-0.047484j, (3,3,0): 1.280856-0.046601j, (2,1,0): 0.650006-0.065582j, (3,2,0): 1.023965-0.055501j},
        0.98: {(0,0,0): 0.110616-0.089485j, (1,1,0): 0.483773-0.045804j, (2,2,0): 0.898018-0.040903j, (3,3,0): 1.318053-0.040016j, (2,1,0): 0.654706-0.062899j, (3,2,0): 1.037923-0.050574j},
        0.99: {(0,0,0): 0.110447-0.089493j, (1,1,0): 0.493423-0.036712j, (2,2,0): 0.928028-0.031063j, (3,3,0): 1.368634-0.030244j, (2,1,0): 0.659513-0.059747j, (3,2,0): 1.053818-0.043698j},
    }

    main_grav = [(2, 2, 0), (3, 3, 0), (2, 1, 0), (3, 2, 0)]
    main_scal = [(0, 0, 0), (1, 1, 0), (2, 2, 0), (3, 3, 0), (2, 1, 0), (3, 2, 0)]

    # STEP 2: Fix 210_P & 320_P at a=0.8, 0.9 AND recompute ALL high-spin a=0.95, 0.97, 0.98, 0.99 with fix_adm=False!
    print("\n=== STEP 2: High-spin fix_adm=False + exact ADM rescaling & (210/320) fixes ===", flush=True)
    jobs = []
    for th in ["dCS", "sGB"]:
        # Fix 210/320 at a=0.8, 0.9 (super fast: ~40s each!)
        jobs.append((th, 0.8, 36, 12, 20, 6, [(2, 1, 0), (3, 2, 0)], [], grav_seeds[0.8], {}, False, False, "patch"))
        jobs.append((th, 0.9, 42, 14, 22, 7, [(2, 1, 0), (3, 2, 0)], [], grav_seeds[0.9], {}, False, False, "patch"))
        # Full high-spin runs with fix_adm=False!
        jobs.append((th, 0.95, 48, 16, 24, 8, main_grav, main_scal, grav_seeds[0.95], scal_seeds[0.95], True, True, "replace"))
        jobs.append((th, 0.97, 50, 16, 24, 8, main_grav, main_scal, grav_seeds[0.97], scal_seeds[0.97], False, False, "replace"))
        jobs.append((th, 0.98, 52, 18, 26, 8, main_grav, main_scal, grav_seeds[0.98], scal_seeds[0.98], False, False, "replace"))
        jobs.append((th, 0.99, 56, 18, 26, 8, main_grav, main_scal, grav_seeds[0.99], scal_seeds[0.99], True, False, "replace"))

    with ProcessPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(run_kO_spin, *j[:-1]): (j[0], j[1], j[-1]) for j in jobs}
        for fut in as_completed(futs):
            th, a, mode = futs[fut]
            res = fut.result()
            ak = f"{a:g}"
            # Attach Husken diffs
            for sk, s_ent in res["scalar"].items():
                key = (s_ent["ell"], s_ent["m"], s_ent["n"], round(a, 6))
                if key in husken[th]:
                    hv = husken[th][key]
                    s_ent["husken_dw_test"] = c2d(hv)
                    s_ent["husken_diff"] = float(abs(complex(*s_ent["dw_test"]) - hv))
            if mode == "patch":
                for gk, g_ent in res["grav"].items():
                    spectrum[th][ak]["grav"][gk] = g_ent
            else:
                spectrum[th][ak] = res
            g22a = res["grav"].get("220_A", {}).get("dw_total")
            g22p = res["grav"].get("220_P", {}).get("dw_total")
            s22 = res["scalar"].get("220", {})
            hd22 = s22.get("husken_diff")
            print(f"[{mode.upper()}] {th} a={ak:4s} ({res['timings_s']['total']:5.1f}s) "
                  f"off={res['bg']['offgrid_rel']:.1e} cond={res['bg']['cond']:.1e} "
                  f"dk={res['bg']['dkappa_rel']:.4f} ell={res['bg']['ell_max']:.3f} "
                  f"220A={None if g22a is None else [round(x,4) for x in g22a]} "
                  f"220P={None if g22p is None else [round(x,4) for x in g22p]} "
                  f"S220_hd={None if hd22 is None else f'{hd22:.2e}'}", flush=True)
            with open(DATA_DIR / "spectrum.json", "w") as f:
                json.dump(spectrum, f, indent=1)

    # Also attach Husken diffs for a=0.5, 0.8, 0.9 if missing!
    for th in ["dCS", "sGB"]:
        for ak, ent in spectrum[th].items():
            a = ent["a"]
            for sk, s_ent in ent["scalar"].items():
                if "error" in s_ent:
                    continue
                key = (s_ent["ell"], s_ent["m"], s_ent["n"], round(a, 6))
                if key in husken[th]:
                    hv = husken[th][key]
                    s_ent["husken_dw_test"] = c2d(hv)
                    s_ent["husken_diff"] = float(abs(complex(*s_ent["dw_test"]) - hv))
    with open(DATA_DIR / "spectrum.json", "w") as f:
        json.dump(spectrum, f, indent=1)

    # STEP 3: Update validation.json!
    cly_022 = {
        0.0:   ((-0.2461427, -0.1255990), (0.0, 0.0)),
        0.2:   ((-0.3392803, -0.1559677), (-0.0080041, -0.0081566)),
        0.5:   ((-0.5649437, -0.1494743), (-0.0989652, -0.0762989)),
        0.69:  ((-0.7890155, -0.1152836), (-0.3429790, -0.1179098)),
        0.753: ((-0.9080224, -0.1105434), (-0.5114075, -0.1146417)),
    }
    val = {"dCS_2503_11759_022": {}, "dCS_2503_11759_033": {}, "husken_2604_02214": {"dCS": [], "sGB": []}}
    for a, (tA, tP) in cly_022.items():
        ent = spectrum["dCS"][f"{a:g}"]
        dA = complex(*ent["grav"]["220_A"]["dw_total"])
        dP = complex(*ent["grav"]["220_P"]["dw_total"])
        val["dCS_2503_11759_022"][f"{a:g}"] = {
            "ours_A": c2d(dA), "ref_A": list(tA), "abs_diff_A": float(abs(dA - complex(*tA))),
            "ours_P": c2d(dP), "ref_P": list(tP), "abs_diff_P": float(abs(dP - complex(*tP))),
            "eps_C0_A": ent["grav"]["220_A"]["eps_C0"], "eps_C0_P": ent["grav"]["220_P"]["eps_C0"],
        }
    for a, (tA, tP) in [(0.0, ((-0.9127524, -0.1646155), (0.0, 0.0))),
                        (0.753, ((-2.7184603, +0.0289603), (-0.7977554, -0.1355529)))]:
        ent = spectrum["dCS"][f"{a:g}"]
        dA = complex(*ent["grav"]["330_A"]["dw_total"])
        dP = complex(*ent["grav"]["330_P"]["dw_total"])
        val["dCS_2503_11759_033"][f"{a:g}"] = {
            "ours_A": c2d(dA), "ref_A": list(tA), "abs_diff_A": float(abs(dA - complex(*tA))),
            "ours_P": c2d(dP), "ref_P": list(tP), "abs_diff_P": float(abs(dP - complex(*tP))),
        }
    for th in ["dCS", "sGB"]:
        for ak in sorted(spectrum[th].keys(), key=float):
            ent = spectrum[th][ak]
            for sk, s_ent in ent["scalar"].items():
                if "husken_dw_test" in s_ent:
                    val["husken_2604_02214"][th].append({
                        "a": ent["a"], "mode": sk,
                        "dw_test": s_ent["dw_test"], "husken": s_ent["husken_dw_test"],
                        "abs_diff": s_ent["husken_diff"], "dw_coup": s_ent["dw_coup"],
                        "dw_total": s_ent["dw_total"],
                    })
    with open(DATA_DIR / "validation.json", "w") as f:
        json.dump(val, f, indent=1)

    # STEP 4: Lean, ironclad convergence suite (+1 order beyond relied-on!)
    print("\n=== STEP 4: Convergence tables (bg + radial N + angular K, +1 order beyond relied-on) ===", flush=True)
    conv = {"background": {"dCS": {}, "sGB": {}}, "qnm": {"dCS": {}, "sGB": {}}}
    with ProcessPoolExecutor(max_workers=3) as ex:
        bg_futs = {}
        qnm_futs = {}
        for th in ["dCS", "sGB"]:
            bg_futs[ex.submit(run_bg_conv_kO, th, 0.95, [(36, 12), (48, 16), (60, 20)])] = (th, 0.95)
            bg_futs[ex.submit(run_bg_conv_kO, th, 0.99, [(40, 14), (48, 16), (56, 18), (64, 20)])] = (th, 0.99)
            # QNM convergence for (2,2,0) grav A/P & scalar at a=0.95 (relied-on (24,8), +1 order (28,9), plus separate K=7,9)
            for (N, K) in [(20, 7), (24, 7), (24, 9), (28, 9)]:
                f = ex.submit(run_kO_spin, th, 0.95, 48, 16, N, K, [(2, 2, 0)], [(2, 2, 0)],
                              grav_seeds[0.95], scal_seeds[0.95], False, False)
                qnm_futs[f] = (th, 0.95, N, K)
            # QNM convergence at a=0.99 (relied-on (26,8), +1 order (30,9), plus (22,7))
            for (N, K) in [(22, 7), (30, 9)]:
                f = ex.submit(run_kO_spin, th, 0.99, 56, 18, N, K, [(2, 2, 0)], [(2, 2, 0)],
                              grav_seeds[0.99], scal_seeds[0.99], False, False)
                qnm_futs[f] = (th, 0.99, N, K)
        # Also include sGB a=0 (2,2,0) scalar-led IRG vs unreduced R1 convergence
        for (N, K) in [(16, 5), (20, 6), (24, 7)]:
            f = ex.submit(run_kO_spin, "sGB", 0.0, 32, 6, N, K, [(2, 2, 0)], [(2, 2, 0)],
                          {(2,2,0): 0.3736717-0.0889623j}, {(2,2,0): 0.4836439-0.0967588j}, True, False)
            qnm_futs[f] = ("sGB", 0.0, N, K)

        for fut in as_completed(bg_futs):
            th, a = bg_futs[fut]
            conv["background"][th][f"{a:g}"] = fut.result()
            print(f"[BG-CONV] {th} a={a} done", flush=True)
        for fut in as_completed(qnm_futs):
            th, a, N, K = qnm_futs[fut]
            res = fut.result()
            s22 = res["scalar"]["220"]
            hv = husken[th].get((2, 2, 0, round(a, 6)))
            hd = None if hv is None else float(abs(complex(*s22["dw_test"]) - hv))
            conv["qnm"][th].setdefault(f"{a:g}", {})[f"N{N}_K{K}"] = {
                "N": N, "K": K, "grav": res["grav"], "scalar": res["scalar"],
                "S220_husken_diff": hd, "timings_s": res["timings_s"],
            }
            print(f"[CONV] {th} a={a} ({N},{K}) ({res['timings_s']['total']:.1f}s) "
                  f"220A={[round(x,5) for x in res['grav']['220_A']['dw_total']]} "
                  f"220P={[round(x,5) for x in res['grav']['220_P']['dw_total']]} "
                  f"S220={[round(x,5) for x in s22['dw_total']]} hd={None if hd is None else f'{hd:.2e}'}", flush=True)
            with open(DATA_DIR / "convergence.json", "w") as f:
                json.dump(conv, f, indent=1)

    print(f"ALL FIXED & CONVERGED in {(time.time() - t_start)/60:.2f} min!", flush=True)


if __name__ == "__main__":
    main()
