"""Production suite for PC-011970: coupled O(zeta) metric-scalar QNMs of rapidly rotating
black holes (chi = a/M up to 0.99) in shift-symmetric sGB (equiv. EdGB at O(zeta)) and dCS gravity.

Resource policy: <= 3 worker processes, OMP/OPENBLAS/MKL=1 per worker.
Outputs small JSON files under submission/PC-011970/data/:
  - validation.json      : benchmarks vs 2610.16054, 2503.11759, 2412.09377, Husken 2604.02214
  - spectrum.json        : full background regularity + EFT validity + coupled grav & scalar QNMs
  - convergence.json     : radial (N), angular (K), and background (Nz, Nl) convergence tables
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
DATA_DIR.mkdir(exist_ok=True)
HUSKEN_DIR = HERE.parent.parent / ".tmp" / "PC-011970" / "repos" / "husken"


def c2d(z):
    z = complex(z)
    return [float(z.real), float(z.imag)]


def load_husken_csv(theory):
    path = HUSKEN_DIR / theory / f"{theory}-n-is-0-finestgrid.csv"
    out = {}
    if not path.exists():
        return out
    with open(path, newline="") as f:
        rdr = csv.DictReader(f)
        for row in rdr:
            l = int(row["l"]); m = int(row["m"]); n = int(row["n"])
            a = round(float(row["a"]), 6)
            s = row["omega1"].strip().replace(" ", "").replace("*I", "j").replace("I", "j")
            try:
                val = complex(s)
            except ValueError:
                continue
            out[(l, m, n, a)] = val
    return out


# Accurate Kerr fundamental (n=0) QNM initial guesses (M=1, exact to ~1e-3 or better)
# Generated from known Berti-Cardoso-Starinets tables + smooth interpolation in a.
KERR_GRAV_SEEDS = {
    (2, 2, 0): {
        0.0: 0.3736717 - 0.0889623j, 0.2: 0.4021453 - 0.0883112j, 0.4: 0.4398417 - 0.0868823j,
        0.5: 0.4641230 - 0.0856388j, 0.6: 0.4940447 - 0.0837651j, 0.69: 0.527688 - 0.081242j,
        0.753: 0.558411 - 0.078450j, 0.8: 0.586017 - 0.075630j, 0.9: 0.671614 - 0.064869j,
        0.95: 0.746324 - 0.053156j, 0.97: 0.79050 - 0.04456j, 0.98: 0.81990 - 0.03810j,
        0.99: 0.87089 - 0.02939j,
    },
    (3, 3, 0): {
        0.0: 0.5994433 - 0.0927030j, 0.2: 0.64253 - 0.09204j, 0.4: 0.69918 - 0.09060j,
        0.5: 0.73558 - 0.08935j, 0.6: 0.78012 - 0.08748j, 0.69: 0.83050 - 0.08495j,
        0.753: 0.87495 - 0.08230j, 0.8: 0.91445 - 0.07962j, 0.9: 1.03656 - 0.06955j,
        0.95: 1.14266 - 0.05744j, 0.97: 1.20465 - 0.04804j, 0.98: 1.24565 - 0.04080j,
        0.99: 1.30750 - 0.02995j,
    },
    (2, 1, 0): {
        0.0: 0.3736717 - 0.0889623j, 0.2: 0.38702 - 0.08871j, 0.4: 0.40275 - 0.08816j,
        0.5: 0.41177 - 0.08776j, 0.6: 0.42180 - 0.08724j, 0.69: 0.43178 - 0.08667j,
        0.753: 0.43944 - 0.08619j, 0.8: 0.44556 - 0.08578j, 0.9: 0.46064 - 0.08474j,
        0.95: 0.46924 - 0.08415j, 0.97: 0.47292 - 0.08391j, 0.98: 0.47482 - 0.08379j,
        0.99: 0.47676 - 0.08368j,
    },
    (3, 2, 0): {
        0.0: 0.5994433 - 0.0927030j, 0.2: 0.62582 - 0.09234j, 0.4: 0.65846 - 0.09148j,
        0.5: 0.67818 - 0.09079j, 0.6: 0.70093 - 0.08982j, 0.69: 0.72489 - 0.08862j,
        0.753: 0.74435 - 0.08749j, 0.8: 0.76042 - 0.08642j, 0.9: 0.80279 - 0.08280j,
        0.95: 0.82952 - 0.07960j, 0.97: 0.84159 - 0.07778j, 0.98: 0.84798 - 0.07668j,
        0.99: 0.85463 - 0.07542j,
    },
}

KERR_SCALAR_SEEDS = {
    (0, 0, 0): {
        0.0: 0.1104549 - 0.1048957j, 0.5: 0.11127 - 0.10306j, 0.8: 0.11294 - 0.09896j,
        0.9: 0.11359 - 0.09567j, 0.95: 0.11369 - 0.09297j, 0.97: 0.11349 - 0.09160j,
        0.98: 0.11328 - 0.09085j, 0.99: 0.11295 - 0.09004j,
    },
    (1, 1, 0): {
        0.0: 0.2929361 - 0.0976600j, 0.5: 0.34475 - 0.09438j, 0.8: 0.40605 - 0.08700j,
        0.9: 0.44042 - 0.07966j, 0.95: 0.46489 - 0.07060j, 0.97: 0.47657 - 0.06285j,
        0.98: 0.48283 - 0.05638j, 0.99: 0.48920 - 0.04538j,
    },
    (2, 2, 0): {
        0.0: 0.4836439 - 0.0967588j, 0.4: 0.56081 - 0.09464j, 0.5: 0.58599 - 0.09349j,
        0.6: 0.61614 - 0.09172j, 0.8: 0.70372 - 0.08378j, 0.9: 0.78196 - 0.07219j,
        0.95: 0.84452 - 0.05851j, 0.97: 0.87948 - 0.04804j, 0.98: 0.90163 - 0.04020j,
        0.99: 0.93018 - 0.02944j,
    },
    (3, 3, 0): {
        0.0: 0.6753662 - 0.0964996j, 0.5: 0.81174 - 0.09320j, 0.8: 0.97818 - 0.08301j,
        0.9: 1.09480 - 0.07152j, 0.95: 1.18971 - 0.05793j, 0.97: 1.24420 - 0.04788j,
        0.98: 1.27970 - 0.04031j, 0.99: 1.32670 - 0.02975j,
    },
    (3, 2, 0): {
        0.0: 0.6753662 - 0.0964996j, 0.4: 0.73309 - 0.09525j, 0.6: 0.77456 - 0.09356j,
        0.8: 0.83232 - 0.09020j, 0.9: 0.87329 - 0.08677j, 0.95: 0.89923 - 0.08371j,
        0.97: 0.91103 - 0.08188j, 0.98: 0.91731 - 0.08074j, 0.99: 0.92389 - 0.07938j,
    },
    (2, 1, 0): {
        0.0: 0.4836439 - 0.0967588j, 0.5: 0.52040 - 0.09551j, 0.8: 0.55221 - 0.09354j,
        0.9: 0.56660 - 0.09242j, 0.95: 0.57489 - 0.09169j, 0.97: 0.57848 - 0.09137j,
        0.98: 0.58034 - 0.09120j, 0.99: 0.58225 - 0.09102j,
    },
}


def seed_interp(table, mode, a):
    d = table[mode]
    if a in d:
        return d[a]
    xs = sorted(d.keys())
    return np.interp(a, xs, [d[x].real for x in xs]) + 1j * np.interp(a, xs, [d[x].imag for x in xs])


def bg_params_for_spin(a):
    if a <= 0.8:
        return 36, 12
    if a <= 0.901:
        return 42, 14
    if a <= 0.951:
        return 48, 16
    if a <= 0.971:
        return 56, 18
    if a <= 0.981:
        return 62, 20
    return 70, 22


def qnm_params_for_spin(a):
    if a <= 0.8:
        return 20, 6
    if a <= 0.901:
        return 22, 7
    if a <= 0.951:
        return 26, 8
    if a <= 0.971:
        return 28, 9
    if a <= 0.981:
        return 30, 9
    return 32, 10


def bg_summary(bd):
    sd = bd["scalar_bg"]
    return {
        "a": float(bd["a"]),
        "rp": float(bd["rp"]),
        "kappa0": float(bd["kappa0"]),
        "Omega0": float(bd["Omega0"]),
        "scalar_Nz": int(sd["Nz"]),
        "scalar_Nl": int(sd["Nl"]),
        "scalar_res_rel": float(sd["res_rel"]),
        "Q_charge": None if sd["Q_charge"] is None else float(sd["Q_charge"]),
        "v_hor_half": float(bd["v_hor_half"]),
        "Nz": int(bd["Nz"]),
        "Nl": int(bd["Nl"]),
        "pde_res": float(bd["pde_res"]),
        "bc_res": float(bd["bc_res"]),
        "offgrid_rel": float(bd["offgrid_rel"]),
        "dM_ADM": float(bd["dM_ADM"]),
        "dJ_ADM": float(bd["dJ_ADM"]),
        "dkappa_rel": float(bd["dkappa_rel"]),
        "dkappa_chi_spread": float(bd["dkappa_chi_spread"]),
        "dOmega_rel": float(bd["dOmega_rel"]),
        "dOmega_chi_spread": float(bd["dOmega_chi_spread"]),
        "c_inf": float(bd["c_inf"]),
        "K0_eq": float(bd["K0_eq"]),
        "K1_eq": float(bd["K1_eq"]),
        "R_tidal_0": float(bd["R_tidal_0"]),
        "R_tidal_1": float(bd["R_tidal_1"]),
        "zeta_K": float(bd["zeta_K"]),
        "zeta_R": float(bd["zeta_R"]) if np.isfinite(bd["zeta_R"]) else None,
        "zeta_max": float(bd["zeta_max"]),
        "ell_max": float(bd["ell_max"]),
    }


def _solve_scalar_robust(sol, wg, ell):
    try:
        return sol.solve_kerr_scalar(wg, ell=ell)
    except RuntimeError:
        return sol.solve_kerr_scalar(wg * 1.002, ell=ell, maxit=30)


def _solve_grav_robust(sol, wg, ell):
    try:
        return sol.solve_kerr_grav(wg, ell=ell)
    except RuntimeError:
        return sol.solve_kerr_grav(wg * 1.002, ell=ell, maxit=30)


def run_spin_job(theory, a, grav_modes, scalar_modes, Nz=None, Nl=None, N=None, K=None,
                 check_irg=False, check_harm=False):
    t0 = time.time()
    if Nz is None or Nl is None:
        Nz, Nl = bg_params_for_spin(a)
    if N is None or K is None:
        N, K = qnm_params_for_spin(a)

    sd = bg.solve_scalar_bg(a, theory, Nz=Nz, Nl=Nl)
    bd = bg.solve_metric_bg(sd, Nz=Nz, Nl=Nl, fix_adm=True)
    t_bg = time.time() - t0

    # Build ONE cached grid per (theory, a, N, K) — reused across ALL m, parities, and modes!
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
        wg = seed_interp(KERR_GRAV_SEEDS, (ell, m, n), a)
        for mpar, pname in [(1, "A"), (0, "P")]:
            sol = get_sol(m, mpar)
            try:
                w0, vg, res0 = _solve_grav_robust(sol, wg, ell)
                out = sol.compute_gravity_led_shift(w0, vg)
                grav_out[f"{ell}{m}{n}_{pname}"] = {
                    "ell": ell, "m": m, "n": n, "parity": pname, "N": N, "K": K,
                    "w0": c2d(out["w0"]), "dw_total": c2d(out["dw_total"]),
                    "dw_bg": c2d(out["dw_bg"]), "dw_Sg": c2d(out["dw_Sg"]), "dw_Ss": c2d(out["dw_Ss"]),
                    "kerr_res": float(res0), "eps_C0": float(out["eps_C0"]),
                    "scalar_resp_res": float(out["scalar_resp_res"]),
                    "lin_eq_res": float(out["lin_eq_res"]),
                }
            except Exception as e:
                grav_out[f"{ell}{m}{n}_{pname}"] = {"error": str(e)}

    scalar_out = {}
    for (ell, m, n) in scalar_modes:
        ws = seed_interp(KERR_SCALAR_SEEDS, (ell, m, n), a)
        # scalar_par = (ell - m) % 2; for sGB metric_par=scalar_par, for dCS metric_par=1-scalar_par
        spar = (ell - m) % 2
        mpar = spar if theory == "sGB" else (1 - spar)
        sol = get_sol(m, mpar)
        try:
            w0s, vs, ress = _solve_scalar_robust(sol, ws, ell)
            outs = sol.compute_scalar_led_shift(
                w0s, vs, gauge_rcond=1e-8, use_unreduced=True,
                check_irg=(check_irg and theory == "sGB"),
                check_harmonic=(check_harm and theory == "dCS"),
            )
            entry = {
                "ell": ell, "m": m, "n": n, "scalar_par": spar, "metric_par": mpar,
                "N": N, "K": K,
                "w0": c2d(outs["w0"]), "dw_total": c2d(outs["dw_total"]),
                "dw_test": c2d(outs["dw_test"]), "dw_coup": c2d(outs["dw_coup"]),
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
        except Exception as e:
            scalar_out[f"{ell}{m}{n}"] = {"error": str(e)}

    return {
        "theory": theory, "a": float(a),
        "bg": bg_summary(bd),
        "grav": grav_out,
        "scalar": scalar_out,
        "timings_s": {"bg": round(t_bg, 2), "cache": round(t_cache, 2), "total": round(time.time() - t0, 2)},
    }


def run_bg_conv_job(theory, a, pairs):
    rows = []
    for (Nz, Nl) in pairs:
        t0 = time.time()
        sd = bg.solve_scalar_bg(a, theory, Nz=Nz, Nl=Nl)
        bd = bg.solve_metric_bg(sd, Nz=Nz, Nl=Nl, fix_adm=True)
        r = bg_summary(bd)
        r["elapsed_s"] = round(time.time() - t0, 2)
        rows.append(r)
    return {"theory": theory, "a": a, "rows": rows}


def run_all():
    t_start = time.time()
    husken = {th: load_husken_csv(th) for th in ["dCS", "sGB"]}

    # 1. Production spin sweep (covers validation spins AND high-spin regime chi >= 0.95!)
    # Include a=0.0, 0.2, 0.4, 0.5, 0.6, 0.753, 0.8, 0.9, 0.95, 0.97, 0.98, 0.99
    # Full mode list for main spins [0.0, 0.5, 0.8, 0.9, 0.95, 0.97, 0.98, 0.99]
    main_spins = [0.0, 0.5, 0.8, 0.9, 0.95, 0.97, 0.98, 0.99]
    main_grav = [(2, 2, 0), (3, 3, 0), (2, 1, 0), (3, 2, 0)]
    main_scal = [(0, 0, 0), (1, 1, 0), (2, 2, 0), (3, 3, 0), (2, 1, 0), (3, 2, 0)]

    # Extra literature validation spins (leaner mode list!)
    val_jobs = [
        ("dCS", 0.2, [(2, 2, 0)], []),
        ("dCS", 0.69, [(2, 2, 0)], []),
        ("dCS", 0.753, [(2, 2, 0), (3, 3, 0)], []),
        ("sGB", 0.4, [(2, 2, 0)], [(2, 2, 0), (3, 2, 0)]),
        ("sGB", 0.6, [(2, 2, 0)], [(2, 2, 0), (3, 2, 0)]),
    ]

    jobs = []
    for th in ["dCS", "sGB"]:
        for a in main_spins:
            jobs.append((th, a, main_grav, main_scal, None, None, None, None,
                         (a in [0.0, 0.5, 0.95]), (a in [0.5, 0.95])))
    for (th, a, gm, sm) in val_jobs:
        jobs.append((th, a, gm, sm, None, None, None, None, False, False))

    print(f"Launching {len(jobs)} spin jobs with max_workers=3...", flush=True)
    spectrum = {"dCS": {}, "sGB": {}}
    with ProcessPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(run_spin_job, *j): (j[0], j[1]) for j in jobs}
        for fut in as_completed(futs):
            th, a = futs[fut]
            res = fut.result()
            spectrum[th][f"{a:g}"] = res
            g22a = res["grav"].get("220_A", {})
            g22p = res["grav"].get("220_P", {})
            s22 = res["scalar"].get("220", {})
            print(f"[DONE] {th} a={a:<5g} ({res['timings_s']['total']:5.1f}s) "
                  f"off={res['bg']['offgrid_rel']:.1e} ell_max={res['bg']['ell_max']:.3f} "
                  f"220A={g22a.get('dw_total')} 220P={g22p.get('dw_total')} "
                  f"S220={s22.get('dw_total')}", flush=True)

            # Attach Husken comparisons incrementally
            for k_s, s_ent in res["scalar"].items():
                if "error" in s_ent:
                    continue
                key = (s_ent["ell"], s_ent["m"], s_ent["n"], round(a, 6))
                if key in husken[th]:
                    hv = husken[th][key]
                    s_ent["husken_dw_test"] = c2d(hv)
                    dw_t = complex(*s_ent["dw_test"])
                    s_ent["husken_diff"] = float(abs(dw_t - hv))

            # Incremental checkpoint save
            with open(DATA_DIR / "spectrum.json", "w") as f:
                json.dump(spectrum, f, indent=1)

    # 2. Build validation summary JSON against published tables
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
        for ak, ent in spectrum[th].items():
            for sk, s_ent in ent["scalar"].items():
                if "husken_dw_test" in s_ent:
                    val["husken_2604_02214"][th].append({
                        "a": ent["a"], "mode": sk,
                        "dw_test": s_ent["dw_test"], "husken": s_ent["husken_dw_test"],
                        "abs_diff": s_ent["husken_diff"], "dw_coup": s_ent["dw_coup"],
                    })
    with open(DATA_DIR / "validation.json", "w") as f:
        json.dump(val, f, indent=1)

    # 3. Convergence tables: radial (N), angular (K), and background (Nz, Nl)
    # Run ONE order beyond the relied-on order!
    print("Launching convergence suite with max_workers=3...", flush=True)
    conv_jobs = []
    # Background convergence at a=0.95 and a=0.99
    bg_conv_futs = {}
    qnm_conv_futs = {}
    with ProcessPoolExecutor(max_workers=3) as ex:
        for th in ["dCS", "sGB"]:
            bg_conv_futs[ex.submit(run_bg_conv_job, th, 0.95, [(36, 12), (48, 16), (60, 20)])] = (th, 0.95)
            bg_conv_futs[ex.submit(run_bg_conv_job, th, 0.99, [(48, 16), (60, 18), (70, 22), (80, 24)])] = (th, 0.99)
        # QNM convergence at a=0.95 (relied-on (26,8), +1 order (30,9)) and a=0.99 (relied-on (32,10), +1 order (36,11))
        for th in ["dCS", "sGB"]:
            for (N, K) in [(18, 6), (22, 7), (26, 8), (30, 9), (26, 7), (26, 9)]:
                f = ex.submit(run_spin_job, th, 0.95, [(2, 2, 0), (3, 3, 0), (2, 1, 0)], [(2, 2, 0), (3, 3, 0)],
                              48, 16, N, K, (th == "sGB" and N == 26 and K == 8), (th == "dCS" and N == 26 and K == 8))
                qnm_conv_futs[f] = (th, 0.95, N, K)
            for (N, K) in [(24, 8), (28, 9), (32, 10), (36, 11)]:
                f = ex.submit(run_spin_job, th, 0.99, [(2, 2, 0), (3, 3, 0)], [(2, 2, 0), (3, 3, 0)],
                              70, 22, N, K, False, False)
                qnm_conv_futs[f] = (th, 0.99, N, K)
        # Also sGB a=0 (2,2,0) scalar-led IRG vs Full Rmat convergence
        for (N, K) in [(16, 5), (20, 6), (24, 7)]:
            f = ex.submit(run_spin_job, "sGB", 0.0, [(2, 2, 0)], [(2, 2, 0), (3, 2, 0)],
                          32, 6, N, K, True, False)
            qnm_conv_futs[f] = ("sGB", 0.0, N, K)

        conv = {"background": {"dCS": {}, "sGB": {}}, "qnm": {"dCS": {}, "sGB": {}}}
        for fut in as_completed(bg_conv_futs):
            th, a = bg_conv_futs[fut]
            conv["background"][th][f"{a:g}"] = fut.result()
            print(f"[BG-CONV] {th} a={a} done", flush=True)
        for fut in as_completed(qnm_conv_futs):
            th, a, N, K = qnm_conv_futs[fut]
            res = fut.result()
            conv["qnm"][th].setdefault(f"{a:g}", {})[f"N{N}_K{K}"] = {
                "N": N, "K": K, "grav": res["grav"], "scalar": res["scalar"],
                "timings_s": res["timings_s"],
            }
            print(f"[QNM-CONV] {th} a={a} ({N},{K}) ({res['timings_s']['total']:.1f}s) "
                  f"220A={res['grav'].get('220_A',{}).get('dw_total')} "
                  f"S220={res['scalar'].get('220',{}).get('dw_total')}", flush=True)
            with open(DATA_DIR / "convergence.json", "w") as f:
                json.dump(conv, f, indent=1)

    print(f"ALL DONE in {(time.time() - t_start)/60:.2f} min!", flush=True)


if __name__ == "__main__":
    run_all()
