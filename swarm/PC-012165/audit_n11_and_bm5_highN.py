"""
Reproducible N=11 audit for all six Z2-xSM benchmarks (specifically completing
N=11 runs for BM1_xSM_120_0.90 and BM2_xSM_100_0.80 alongside BM1_WallGo_Tn100,
BM3, BM4, BM5) and higher-N (N=13, 15, ...) convergence audit for BM5
(m_s, l_hs, l_s) = (100 GeV, 0.88, 1.0) under asymptotic QCD screening
(top quark only out of equilibrium, 2->2 QCD collisions).

Usage:
  OMP_NUM_THREADS=2 python3 -u audit_n11_and_bm5_highN.py --mode n11_all --coll-dir .tmp/collisions
  OMP_NUM_THREADS=2 python3 -u audit_n11_and_bm5_highN.py --mode bm5_highN --Ns 11 13 15 --coll-dir .tmp/collisions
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
import xsm_model as xm
import verify_bm4_convergence as vbc


def run_n11_all(coll_dir: pathlib.Path, M: int, out_path: pathlib.Path) -> Dict[str, Any]:
    t0 = time.time()
    bms = vbc.load_bms()
    cdir = coll_dir / "qcd_asym_N11"
    assert cdir.exists(), f"Missing {cdir}"

    out: Dict[str, Any] = {"N": 11, "M": M, "benchmarks": {}}
    order = [
        "BM1_WallGo_Tn100",
        "BM1_xSM_120_0.90",
        "BM2_xSM_100_0.80",
        "BM3_xSM_100_0.85",
        "BM4_xSM_100_0.87",
        "BM5_xSM_100_0.88",
    ]
    for name in order:
        bm = bms[name]
        mgr = vbc.init_manager(bm, lon=False)
        vJ = float(mgr.hydrodynamics.vJ)
        v_lte = float(mgr.wallSpeedLTE())
        guesses = [2.0, round(bm["L_w_Tn"], 4), 3.5, 5.0]
        # Avoid near-duplicate guesses
        uniq_guesses: List[float] = []
        for g in guesses:
            if all(abs(g - u) > 0.15 for u in uniq_guesses):
                uniq_guesses.append(g)

        print(
            f"\n=== {name} (mh2={bm['mh2']}, lHS={bm['lHS']}, Tn={bm['Tn']:.4f}, vJ={vJ:.5f}, vLTE={v_lte:.4f}) ===",
            flush=True,
        )
        bm_res: Dict[str, Any] = {
            "Tn": bm["Tn"],
            "L_w_Tn": bm["L_w_Tn"],
            "v_J": vJ,
            "v_lte": v_lte,
            "Delta_V_eff": bm["Delta_V_eff"],
            "solveWall": [],
            "fixed_vJ": [],
        }
        for trunc in ["AUTO", "NONE"]:
            for g in uniq_guesses:
                # For speed, evaluate fixed v_J on all guesses for BM4/BM5, and on nominal+5.0 for BM1-BM3
                if name in ("BM4_xSM_100_0.87", "BM5_xSM_100_0.88") or g in (uniq_guesses[1], uniq_guesses[-1]):
                    pt = vbc.eval_fixed_vw(mgr, bm, cdir, vJ, 11, M, g, rtol=1e-3, trunc=trunc)
                    bm_res["fixed_vJ"].append(pt)
                sr = vbc.solve_deflag(mgr, bm, cdir, 11, M, g, rtol=1e-3, err_tol=1e-3, trunc=trunc)
                bm_res["solveWall"].append(sr)
                print(
                    f"  N=11 M={M} tr={trunc:4s} g={g:5.2f} -> {sr['type']:12s} "
                    f"vw={sr['vw']} err={sr['err']} widths={sr['widths_Tn']} trE={sr['trunc_err']}",
                    flush=True,
                )
        out["benchmarks"][name] = bm_res

    out["wall_time_s"] = time.time() - t0
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved N=11 all-benchmark audit -> {out_path} in {out['wall_time_s']:.1f}s", flush=True)
    return out


def run_bm5_highN(
    coll_dir: pathlib.Path,
    Ns: List[int],
    Ms: List[int],
    out_path: pathlib.Path,
    shipped_dir: str = "",
) -> Dict[str, Any]:
    t0 = time.time()
    bms = vbc.load_bms()
    bm5 = bms["BM5_xSM_100_0.88"]
    mgr5 = vbc.init_manager(bm5, lon=False)
    vJ5 = float(mgr5.hydrodynamics.vJ)

    out: Dict[str, Any] = {
        "benchmark": "BM5_xSM_100_0.88",
        "Tn": bm5["Tn"],
        "L_w_Tn": bm5["L_w_Tn"],
        "v_J": vJ5,
        "Delta_V_eff": bm5["Delta_V_eff"],
        "asymptotic_fixed_vJ": [],
        "asymptotic_solveWall": [],
        "asymptotic_detonation_branch": [],
    }
    print(f"=== BM5 high-N audit: Tn={bm5['Tn']:.4f}, v_J={vJ5:.6f}, dV_eff={bm5['Delta_V_eff']:.4e} ===", flush=True)

    for N in Ns:
        cdir = coll_dir / f"qcd_asym_N{N}"
        if not cdir.exists():
            print(f"  SKIP N={N}: {cdir} missing", flush=True)
            continue
        for M in Ms:
            guesses = [2.0, bm5["L_w_Tn"], 3.5, 5.0] if M == Ms[0] else [bm5["L_w_Tn"], 5.0]
            for trunc in ["AUTO", "NONE", "THIRD"]:
                if trunc == "THIRD" and M != Ms[0]:
                    continue
                g_list = guesses if trunc != "THIRD" else [bm5["L_w_Tn"], 5.0]
                for g in g_list:
                    pt = vbc.eval_fixed_vw(mgr5, bm5, cdir, vJ5, N, M, g, rtol=1e-3, trunc=trunc)
                    out["asymptotic_fixed_vJ"].append(pt)
                    print(
                        f"  BM5 N={N:2d} M={M:2d} tr={trunc:5s} g={g:4.2f} -> "
                        f"P(vJ)={pt['P']:+10.3e} ({pt['P_over_dVeff']:+.4f}) "
                        f"Peq={pt['P_eq']:+10.3e} Pout={pt['P_out']:+10.3e} "
                        f"trE={pt['trunc_err']:.4f} tail={pt['truncated_tail']} "
                        f"L=({pt['Lh_Tn']:.2f},{pt['Ls_Tn']:.2f})",
                        flush=True,
                    )
                if trunc in ("AUTO", "NONE") and M == Ms[0]:
                    # Run solveWall for nominal and 5.0 guesses (and all guesses if P(vJ) > 0!)
                    any_pos = any(
                        r["P"] > 0.0
                        for r in out["asymptotic_fixed_vJ"]
                        if r["N"] == N and r["M"] == M and r["trunc"] == trunc
                    )
                    s_guesses = guesses if any_pos else [bm5["L_w_Tn"], 5.0]
                    for g in s_guesses:
                        sr = vbc.solve_deflag(mgr5, bm5, cdir, N, M, g, rtol=1e-3, err_tol=1e-3, trunc=trunc)
                        out["asymptotic_solveWall"].append(sr)
                        print(
                            f"    solveWall N={N:2d} M={M:2d} tr={trunc:4s} g={g:4.2f} -> "
                            f"{sr['type']:12s} vw={sr['vw']} err={sr['err']} widths={sr['widths_Tn']}",
                            flush=True,
                        )
        # Also evaluate detonation branch at highest N if needed
        if N == max(Ns):
            for vw in [0.82, 0.90, 0.96, 0.99]:
                pt = vbc.eval_fixed_vw(mgr5, bm5, cdir, vw, N, Ms[0], bm5["L_w_Tn"], rtol=1e-3, trunc="NONE")
                out["asymptotic_detonation_branch"].append(pt)

    if shipped_dir:
        base = pathlib.Path(shipped_dir)
        class _LowerTop(xm.XSMModel):
            def _define_particles(self) -> None:
                self.clearParticles()
                self.addParticle(
                    WallGo.Particle(
                        "top",
                        index=0,
                        msqVacuum=lambda f: 0.5 * self.modelParameters["yt"] ** 2 * f.getField(0) ** 2,
                        msqDerivative=lambda f: self.modelParameters["yt"] ** 2
                        * np.transpose([f.getField(0), 0.0 * f.getField(1)]),
                        statistics="Fermion",
                        totalDOFs=12,
                    )
                )

        inp = xm.standard_sm_inputs(bm5["mh2"], bm5["lHS"], bm5["lSS"])
        mdl = _LowerTop(
            include_gluon=False,
            include_W=False,
            thermal_mass_in_liouville=False,
            thermal_mass_T=bm5["Tn"],
            thermal_mass_mode="asymptotic",
            daisy_resum=bool(bm5["daisy_resum"]),
        )
        mdl.updateModel(inp, T_n=bm5["Tn"])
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
                temperature=bm5["Tn"],
                phaseLocation1=WallGo.Fields(np.array([0.0, bm5["w_s"]])),
                phaseLocation2=WallGo.Fields(np.array([bm5["v_h"], 0.0])),
            ),
            WallGo.VeffDerivativeSettings(
                temperatureVariationScale=max(2.0, 0.1 * bm5["Tn"]),
                fieldValueVariationScale=[max(2.0, 0.05 * bm5["v_h"]), max(2.0, 0.05 * bm5["w_s"])],
            ),
        )
        vJd = float(mgr_d.hydrodynamics.vJ)
        deb_rows = []
        for N, sub, M_list in [(11, "CollisionOutput_N11", [18, 30]), (21, "CollisionOutput_N21", [18, 24])]:
            cdir = base / sub
            if cdir.exists():
                for M_use in M_list:
                    for trunc in ["AUTO", "NONE"]:
                        for g in [bm5["L_w_Tn"], 5.0]:
                            pt = vbc.eval_fixed_vw(mgr_d, bm5, cdir, vJd, N, M_use, g, rtol=1e-3, trunc=trunc)
                            deb_rows.append(pt)
                            print(
                                f"  BM5 Debye N={N:2d} M={M_use:2d} tr={trunc:4s} g={g:4.2f} -> "
                                f"P(vJ)={pt['P']:+10.3e} ({pt['P_over_dVeff']:+.4f}) trE={pt['trunc_err']:.4f}",
                                flush=True,
                            )
        out["shipped_debye"] = deb_rows

    out["wall_time_s"] = time.time() - t0
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved BM5 high-N audit -> {out_path} in {out['wall_time_s']:.1f}s", flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["n11_all", "bm5_highN"], required=True)
    ap.add_argument("--coll-dir", default=".tmp/collisions")
    ap.add_argument("--Ns", nargs="+", type=int, default=[11, 13, 15])
    ap.add_argument("--Ms", nargs="+", type=int, default=[30])
    ap.add_argument("--M", type=int, default=30)
    ap.add_argument("--shipped-wallgo-dir", default="")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    coll_dir = pathlib.Path(args.coll_dir)
    out_path = pathlib.Path(args.out)
    if args.mode == "n11_all":
        run_n11_all(coll_dir, args.M, out_path)
    else:
        run_bm5_highN(coll_dir, args.Ns, args.Ms, out_path, args.shipped_wallgo_dir)


if __name__ == "__main__":
    main()
