"""
Reproducible convergence and initial-guess sensitivity audit for BM4
(m_s, l_hs, l_s) = (100 GeV, 0.87, 1.0) and BM5 (100 GeV, 0.88, 1.0)
in WallGo 1.1.2.

Demonstrates:
  1. Why N=7, M=30 with truncationOption="AUTO" shows a discontinuous sign flip
     at BM4 between initial wall-width guesses L_w T_n = 2.0/2.72 and 3.5/5.0
     (WallGo freezes Grid3Scales to the initial guess; at N=7 only 6 p_z modes
     exist and AUTO fits a slope to the last 2 modes, abruptly zeroing modes 4-5
     for guess <= 2.72 while keeping them for guess >= 3.5).
  2. Convergence across N = 5, 7, 9, 11, M = 30, 40, truncationOption in
     {"AUTO", "NONE", "THIRD"}, and guesses in {2.0, L_w T_n, 3.5, 5.0}:
     - BM4 converges monotonically to a guess-independent steady deflagration/hybrid
       (v_w = 0.7097 +/- 0.0125 at N=11, M=30, NONE; 0.7095-0.7133 with AUTO),
       with positive pressure at both v_w = 0.74 and v_J = 0.7517, while retaining
       a negative-pressure detonation branch for v_w > v_J.
     - BM5 remains ESolutionType.RUNAWAY across N = 5, 7, 9, 11 and all guesses
       and truncation options, though P(v_J) approaches zero from below at N=11.

Usage (after building qcd_asym_N{5,7,9,11} with build_collisions.py):
  OMP_NUM_THREADS=1 python3 -u verify_bm4_convergence.py [--coll-dir .tmp/collisions]
"""

from __future__ import annotations

import argparse
import json
import logging
import pathlib
import sys
import time
from typing import Any, Dict, List

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import WallGo
from WallGo import Polynomial
import xsm_model as xm


def load_bms() -> Dict[str, Dict[str, Any]]:
    cache = json.loads((HERE / "benchmarks_cache.json").read_text())
    return {b["name"]: b for b in cache["bms"]}


def init_manager(bm: Dict[str, Any], lon: bool = False) -> WallGo.WallGoManager:
    inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
    model = xm.XSMModel(
        include_gluon=False,
        include_W=False,
        thermal_mass_in_liouville=lon,
        thermal_mass_T=bm["Tn"],
        thermal_mass_mode="asymptotic",
        daisy_resum=bool(bm["daisy_resum"]),
    )
    model.updateModel(inp, T_n=bm["Tn"])
    mgr = WallGo.WallGoManager()
    mgr.setVerbosity(logging.ERROR)
    cfg = mgr.config
    cfg.configGrid.ratioPointsWall = 0.5
    cfg.configGrid.smoothing = 0.1
    cfg.configHydrodynamics.tmin = 0.01
    cfg.configHydrodynamics.tmax = 10.0
    cfg.configHydrodynamics.relativeTol = 1e-6
    cfg.configHydrodynamics.absoluteTol = 1e-10
    cfg.configThermodynamics.tmin = 0.8
    cfg.configThermodynamics.tmax = 1.2
    cfg.configThermodynamics.phaseTracerTol = 1e-6
    cfg.configThermodynamics.interpolationDegree = 1
    cfg.configBoltzmannSolver.collisionMultiplier = 1.0
    cfg.configBoltzmannSolver.basisM = "Cardinal"
    cfg.configBoltzmannSolver.basisN = "Chebyshev"
    mgr.registerModel(model)
    phase_info = WallGo.PhaseInfo(
        temperature=bm["Tn"],
        phaseLocation1=WallGo.Fields(np.array([0.0, bm["w_s"]])),
        phaseLocation2=WallGo.Fields(np.array([bm["v_h"], 0.0])),
    )
    deriv_settings = WallGo.VeffDerivativeSettings(
        temperatureVariationScale=max(2.0, 0.1 * bm["Tn"]),
        fieldValueVariationScale=[
            max(2.0, 0.05 * bm["v_h"]),
            max(2.0, 0.05 * bm["w_s"]),
        ],
    )
    mgr.setupThermodynamicsHydrodynamics(phase_info, deriv_settings)
    return mgr


def configure_ws(
    mgr: WallGo.WallGoManager,
    coll_dir: pathlib.Path,
    N: int,
    M: int,
    guess: float,
    rtol: float = 1e-3,
    err_tol: float = 1e-3,
    max_iter: int = 35,
    trunc: str = "AUTO",
) -> WallGo.WallSolverSettings:
    cfg = mgr.config
    cfg.configGrid.spatialGridSize = M
    cfg.configGrid.momentumGridSize = N
    cfg.configEOM.errTol = err_tol
    cfg.configEOM.pressRelErrTol = rtol
    cfg.configEOM.maxIterations = max_iter
    cfg.configEOM.conserveEnergyMomentum = True
    cfg.configEOM.forceImproveConvergence = False
    cfg.configBoltzmannSolver.truncationOption = trunc
    mgr.setPathToCollisionData(coll_dir)
    return WallGo.WallSolverSettings(
        bIncludeOffEquilibrium=True,
        meanFreePathScale=50.0,
        wallThicknessGuess=guess,
    )


def eval_fixed_vw(
    mgr: WallGo.WallGoManager,
    bm: Dict[str, Any],
    coll_dir: pathlib.Path,
    vw: float,
    N: int,
    M: int,
    guess: float,
    rtol: float = 1e-3,
    trunc: str = "AUTO",
) -> Dict[str, Any]:
    ws = configure_ws(mgr, coll_dir, N, M, guess, rtol=rtol, trunc=trunc)
    solver = mgr.setupWallSolver(ws)
    Tn = bm["Tn"]
    wp = WallGo.WallParams(widths=np.full(2, guess / Tn), offsets=np.zeros(2))
    P, wp, bres, bbg, hres, em30, em33 = solver.eom.wallPressure(
        vw, wp, atol=1e-8, rtol=rtol
    )
    eom = solver.eom
    Tp, Tm = hres.temperaturePlus, hres.temperatureMinus
    vevLowT = eom.thermo.freeEnergyLow(
        max(
            min(Tm, eom.thermo.freeEnergyLow.interpolationRangeMax()),
            eom.thermo.freeEnergyLow.interpolationRangeMin(),
        )
    ).fieldsAtMinimum
    vevHighT = eom.thermo.freeEnergyHigh(
        max(
            min(Tp, eom.thermo.freeEnergyHigh.interpolationRangeMax()),
            eom.thermo.freeEnergyHigh.interpolationRangeMin(),
        )
    ).fieldsAtMinimum
    fields, dPhidz = eom.wallProfile(eom.grid.xiValues, vevLowT, vevHighT, wp)
    dVdPhi = eom.thermo.effectivePotential.derivField(
        fields, bbg.temperatureProfile[1:-1]
    )
    dzdchi, _, _ = eom.grid.getCompactificationDerivatives()
    P_eq = float(
        Polynomial(np.sum(np.array(dVdPhi * dPhidz), axis=1), eom.grid).integrate(
            weight=-dzdchi
        )
    )
    dVout = (
        np.sum(
            [
                pt.totalDOFs
                * pt.msqDerivative(fields)
                * bres.Deltas.Delta00.coefficients[i, :, None]
                for i, pt in enumerate(eom.particles)
            ],
            axis=0,
        )
        / 2.0
    )
    P_out = float(
        Polynomial(np.sum(np.array(dVout * dPhidz), axis=1), eom.grid).integrate(
            weight=-dzdchi
        )
    )
    return {
        "N": N,
        "M": M,
        "trunc": trunc,
        "vw": float(vw),
        "guess": float(guess),
        "P": float(P),
        "P_eq": P_eq,
        "P_out": P_out,
        "P_over_dVeff": float(P / bm["Delta_V_eff"]),
        "Lh_Tn": float(wp.widths[0] * Tn),
        "Ls_Tn": float(wp.widths[1] * Tn),
        "delta_s": float(wp.offsets[1]),
        "trunc_err": float(bres.truncationError),
        "truncated_tail": [bool(x) for x in bres.truncatedTail],
        "converged": bool(eom.successWallPressure and eom.successTemperatureProfile),
    }


def solve_deflag(
    mgr: WallGo.WallGoManager,
    bm: Dict[str, Any],
    coll_dir: pathlib.Path,
    N: int,
    M: int,
    guess: float,
    rtol: float = 1e-3,
    err_tol: float = 1e-3,
    trunc: str = "AUTO",
) -> Dict[str, Any]:
    ws = configure_ws(
        mgr, coll_dir, N, M, guess, rtol=rtol, err_tol=err_tol, trunc=trunc
    )
    r = mgr.solveWall(ws)
    Tn = bm["Tn"]
    br = getattr(r, "boltzmannResults", None)
    return {
        "N": N,
        "M": M,
        "trunc": trunc,
        "guess": float(guess),
        "type": r.solutionType.name,
        "vw": float(r.wallVelocity) if r.wallVelocity is not None else None,
        "err": float(r.wallVelocityError) if r.wallVelocityError is not None else None,
        "success": bool(r.success),
        "widths_Tn": (
            [float(w * Tn) for w in r.wallWidths]
            if getattr(r, "wallWidths", None) is not None
            else None
        ),
        "delta_s": (
            float(r.wallOffsets[1])
            if getattr(r, "wallOffsets", None) is not None
            else None
        ),
        "trunc_err": float(br.truncationError) if br is not None else None,
        "truncated_tail": [bool(x) for x in br.truncatedTail] if br is not None else None,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--coll-dir", default=".tmp/collisions")
    ap.add_argument("--Ns", nargs="+", type=int, default=[5, 7, 9, 11])
    ap.add_argument("--M", type=int, default=30)
    ap.add_argument("--include-extras", action="store_true",
                    help="Also run BM4 detonation branch, Lon=True, and tight errTol=2e-4 checks")
    ap.add_argument("--shipped-wallgo-dir", default="",
                    help="Optional path to WallGo/Models/SingletStandardModel_Z2 for Debye N=11/N=21 check")
    ap.add_argument("--out", default=str(HERE / "bm4_convergence_audit.json"))
    args = ap.parse_args()

    t0 = time.time()
    coll_root = pathlib.Path(args.coll_dir)
    bms = load_bms()
    out: Dict[str, Any] = {"BM4": {}, "BM5": {}}

    bm4 = bms["BM4_xSM_100_0.87"]
    mgr4 = init_manager(bm4)
    vJ4 = float(mgr4.hydrodynamics.vJ)
    out["BM4"]["v_J"] = vJ4
    out["BM4"]["fixed_vw"] = []
    out["BM4"]["solveWall"] = []
    print(f"=== BM4 (100, 0.87, 1.0), Tn={bm4['Tn']:.4f}, v_J={vJ4:.6f} ===", flush=True)
    for N in args.Ns:
        cdir = coll_root / f"qcd_asym_N{N}"
        if not cdir.exists():
            print(f"  SKIP N={N} ({cdir} missing)", flush=True)
            continue
        for trunc in ["AUTO", "NONE"]:
            for g in [2.0, bm4["L_w_Tn"], 3.5, 5.0]:
                for vw in [0.74, vJ4]:
                    pt = eval_fixed_vw(mgr4, bm4, cdir, vw, N, args.M, g, trunc=trunc)
                    out["BM4"]["fixed_vw"].append(pt)
                sr = solve_deflag(mgr4, bm4, cdir, N, args.M, g, trunc=trunc)
                out["BM4"]["solveWall"].append(sr)
                print(
                    f"  BM4 N={N:2d} M={args.M} tr={trunc:4s} g={g:4.2f} -> "
                    f"{sr['type']:12s} vw={sr['vw']} err={sr['err']}",
                    flush=True,
                )

    if args.include_extras:
        det_rows = []
        for N in [n for n in args.Ns if n >= 9]:
            cdir = coll_root / f"qcd_asym_N{N}"
            if not cdir.exists():
                continue
            for vw in [0.78, 0.85, 0.92, 0.96, 0.99]:
                det_rows.append(eval_fixed_vw(mgr4, bm4, cdir, vw, N, args.M, bm4["L_w_Tn"], trunc="AUTO"))
        out["BM4"]["detonation_branch"] = det_rows

        mgr4_lon = init_manager(bm4, lon=True)
        lon_rows = []
        for N in [n for n in args.Ns if n >= 9]:
            cdir = coll_root / f"qcd_asym_N{N}"
            if not cdir.exists():
                continue
            for g in [bm4["L_w_Tn"], 5.0]:
                lon_rows.append(solve_deflag(mgr4_lon, bm4, cdir, N, args.M, g, trunc="AUTO"))
        out["BM4"]["asymptotic_Lon"] = lon_rows

        if (coll_root / "qcd_asym_N9").exists():
            out["BM4"]["tight_tol_N9"] = [
                solve_deflag(mgr4, bm4, coll_root / "qcd_asym_N9", 9, args.M, g, rtol=1e-3, err_tol=2e-4, trunc="AUTO")
                for g in [2.0, bm4["L_w_Tn"], 3.5, 5.0]
            ]

    bm5 = bms["BM5_xSM_100_0.88"]
    mgr5 = init_manager(bm5)
    vJ5 = float(mgr5.hydrodynamics.vJ)
    out["BM5"]["v_J"] = vJ5
    out["BM5"]["fixed_vJ"] = []
    out["BM5"]["solveWall"] = []
    print(f"\n=== BM5 (100, 0.88, 1.0), Tn={bm5['Tn']:.4f}, v_J={vJ5:.6f} ===", flush=True)
    for N in args.Ns:
        cdir = coll_root / f"qcd_asym_N{N}"
        if not cdir.exists():
            continue
        for trunc in ["AUTO", "NONE"]:
            for g in [2.0, bm5["L_w_Tn"], 3.5, 5.0]:
                pt = eval_fixed_vw(mgr5, bm5, cdir, vJ5, N, args.M, g, trunc=trunc)
                out["BM5"]["fixed_vJ"].append(pt)
                print(
                    f"  BM5 N={N:2d} M={args.M} tr={trunc:4s} g={g:4.2f} -> "
                    f"P(vJ)={pt['P']:+10.3e} ({pt['P_over_dVeff']:+.4f}) tail={pt['truncated_tail']}",
                    flush=True,
                )
            sr = solve_deflag(mgr5, bm5, cdir, N, args.M, bm5["L_w_Tn"], trunc=trunc)
            out["BM5"]["solveWall"].append(sr)

    if args.shipped_wallgo_dir:
        base = pathlib.Path(args.shipped_wallgo_dir)
        class _LowerTop(xm.XSMModel):
            def _define_particles(self) -> None:
                self.clearParticles()
                self.addParticle(WallGo.Particle(
                    "top", index=0,
                    msqVacuum=lambda f: 0.5 * self.modelParameters["yt"] ** 2 * f.getField(0) ** 2,
                    msqDerivative=lambda f: self.modelParameters["yt"] ** 2 * np.transpose([f.getField(0), 0.0 * f.getField(1)]),
                    statistics="Fermion", totalDOFs=12,
                ))
        deb_out: Dict[str, Any] = {}
        for bname, bm in [("BM4", bm4), ("BM5", bm5)]:
            inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
            mdl = _LowerTop(include_gluon=False, include_W=False, thermal_mass_in_liouville=False,
                            thermal_mass_T=bm["Tn"], thermal_mass_mode="asymptotic", daisy_resum=bool(bm["daisy_resum"]))
            mdl.updateModel(inp, T_n=bm["Tn"])
            mgr_d = WallGo.WallGoManager()
            mgr_d.setVerbosity(logging.ERROR)
            mgr_d.config.configGrid.ratioPointsWall = 0.5
            mgr_d.config.configGrid.smoothing = 0.1
            mgr_d.config.configHydrodynamics.tmin, mgr_d.config.configHydrodynamics.tmax = 0.01, 10.0
            mgr_d.config.configThermodynamics.tmin, mgr_d.config.configThermodynamics.tmax = 0.8, 1.2
            mgr_d.config.configThermodynamics.phaseTracerTol = 1e-6
            mgr_d.config.configThermodynamics.interpolationDegree = 1
            mgr_d.registerModel(mdl)
            mgr_d.setupThermodynamicsHydrodynamics(
                WallGo.PhaseInfo(
                    temperature=bm["Tn"],
                    phaseLocation1=WallGo.Fields(np.array([0.0, bm["w_s"]])),
                    phaseLocation2=WallGo.Fields(np.array([bm["v_h"], 0.0])),
                ),
                WallGo.VeffDerivativeSettings(
                    temperatureVariationScale=max(2.0, 0.1 * bm["Tn"]),
                    fieldValueVariationScale=[max(2.0, 0.05 * bm["v_h"]), max(2.0, 0.05 * bm["w_s"])],
                ),
            )
            vJd = float(mgr_d.hydrodynamics.vJ)
            rows = []
            for N, sub, M_use in [(11, "CollisionOutput_N11", 18), (21, "CollisionOutput_N21", 18)]:
                cdir = base / sub
                if cdir.exists():
                    for trunc in ["AUTO", "NONE"]:
                        rows.append(eval_fixed_vw(mgr_d, bm, cdir, vJd, N, M_use, bm["L_w_Tn"], rtol=2e-3, trunc=trunc))
            deb_out[bname] = rows
        out["shipped_debye_N11_N21"] = deb_out

    out["wall_time_s"] = time.time() - t0
    pathlib.Path(args.out).write_text(json.dumps(out, indent=2))
    print(f"\nSaved -> {args.out} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
