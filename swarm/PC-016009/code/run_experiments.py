#!/usr/bin/env python3
"""End-to-end experiment launcher for PC-016009 (cGENIE worbe2, 36x36x8).

Encodes the complete restart chain for both the original submission runs and
the review-revision runs (extended dt/2 sensitivity & freshwater-compensation diagnostics,
multi-millennial 278 ppm ON control, gradual SRM phase-out, and slow-ramp /
constant 2xCO2 runs started from the drifting scl_fwf=0.65 278 ppm control).

Usage:
    python3 run_experiments.py --runs-dir /path/to/runs --group core
    python3 run_experiments.py --runs-dir /path/to/runs --group revision
    python3 run_experiments.py --runs-dir /path/to/runs --group all

Environment variables (or CLI flags):
    CGENIE_ROOT : path to derpycode/cgenie.muffin (commit 41e7e3d0cf194c76eb06b51cf2e1c1ef34bbf3de)
    CGENIE_EXE  : path to compiled genie.exe (defaults to $CGENIE_ROOT/genie-main/genie.exe)
"""
import argparse
import os
import sys
from concurrent.futures import ThreadPoolExecutor

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)
import cgenie_runner as cg


def const_forcings(years, co2_ppm, solar_wm2):
    return [(y, co2_ppm, 0.0, 0.0, solar_wm2) for y in range(1, years + 5)]


def solar_ramp_forcings(total_years, ramp_years, co2_ppm, s_start=1322.3, s_end=1368.0):
    rows = []
    for y in range(1, total_years + 5):
        frac = min(1.0, (y - 1) / float(ramp_years)) if ramp_years > 0 else 1.0
        rows.append((y, co2_ppm, 0.0, 0.0, s_start + frac * (s_end - s_start)))
    return rows


def co2_ramp_forcings(total_years, ramp_years, co2_start=278.0, co2_end=556.0, solar_wm2=1368.0):
    rows = []
    for y in range(1, total_years + 5):
        frac = min(1.0, (y - 1) / float(ramp_years)) if ramp_years > 0 else 1.0
        rows.append((y, co2_start + frac * (co2_end - co2_start), 0.0, 0.0, solar_wm2))
    return rows


# Declarative DAG of all experiments and their exact restart parents & parameters.
EXPERIMENTS = {
    # --- Stage 0: Pre-industrial spin-ups (cold start, scl_fwf=1.00) ---
    "spin_pi": dict(
        group="core", parent=None, years=2000, co2_ppm=278.0, scl_fwf=1.00, itstp_yr=10,
    ),
    "spin_off": dict(
        group="original_extra", parent=None, years=2000, co2_ppm=278.0, scl_fwf=1.00,
        hosing_sv=0.25, nyears_hosing=400, itstp_yr=10,
    ),

    # --- Stage 1: Monostable scl_fwf=1.00 controls (from spin_pi) ---
    "test_4xco2": dict(
        group="original_extra", parent="spin_pi", years=200, co2_ppm=1112.0, scl_fwf=1.00, itstp_yr=20,
    ),
    "test_4xco2_srm": dict(
        group="original_extra", parent="spin_pi", years=200, co2_ppm=1112.0, scl_fwf=1.00,
        forcings_rows=const_forcings(200, 1112.0, 1322.3), itstp_yr=20,
    ),
    "co2_8x_fwf1": dict(
        group="original_extra", parent="spin_pi", years=400, co2_ppm=2224.0, scl_fwf=1.00, itstp_yr=40,
    ),
    "co2_16x_fwf1": dict(
        group="original_extra", parent="spin_pi", years=400, co2_ppm=4448.0, scl_fwf=1.00, itstp_yr=40,
    ),
    "co2_4x_fwf1_off": dict(
        group="original_extra", parent="spin_pi", years=500, co2_ppm=1112.0, scl_fwf=1.00,
        hosing_sv=0.30, nyears_hosing=150, itstp_yr=25,
    ),

    # --- Stage 1b: Bistability mapping across scl_fwf = 0.70, 0.65, 0.40 (from spin_pi) ---
    "fwf_0p7_on": dict(
        group="original_extra", parent="spin_pi", years=500, co2_ppm=278.0, scl_fwf=0.70, itstp_yr=50,
    ),
    "fwf_0p7_on_long": dict(
        group="revision", parent="spin_pi", years=1800, co2_ppm=278.0, scl_fwf=0.70, itstp_yr=20,
    ),
    "fwf_0p7_off": dict(
        group="original_extra", parent="spin_pi", years=500, co2_ppm=278.0, scl_fwf=0.70,
        hosing_sv=0.30, nyears_hosing=150, itstp_yr=25,
    ),
    "fwf_0p7_off_ext": dict(
        group="original_extra", parent="fwf_0p7_off", years=1000, co2_ppm=278.0, scl_fwf=0.70, itstp_yr=50,
    ),
    "fwf_0p7_4x": dict(
        group="original_extra", parent="spin_pi", years=500, co2_ppm=1112.0, scl_fwf=0.70, itstp_yr=25,
    ),
    "fwf_0p65_on": dict(
        # yr-600 restart goldstein/rst.1 md5: 594925371322cd873f207f1eec09f502
        group="core", parent="spin_pi", years=600, co2_ppm=278.0, scl_fwf=0.65, itstp_yr=50,
    ),
    "ctrl_0p65_on_ext": dict(
        group="original_extra", parent="fwf_0p65_on", years=600, co2_ppm=278.0, scl_fwf=0.65, itstp_yr=20,
    ),
    "fwf_0p65_off": dict(
        group="original_extra", parent="spin_pi", years=600, co2_ppm=278.0, scl_fwf=0.65,
        hosing_sv=0.30, nyears_hosing=150, itstp_yr=30,
    ),
    "ctrl_0p65_off_ext": dict(
        group="original_extra", parent="fwf_0p65_off", years=600, co2_ppm=278.0, scl_fwf=0.65, itstp_yr=20,
    ),
    "fwf_0p4_on": dict(
        group="original_extra", parent="spin_pi", years=500, co2_ppm=278.0, scl_fwf=0.40, itstp_yr=50,
    ),
    "fwf_0p4_off": dict(
        group="original_extra", parent="spin_pi", years=500, co2_ppm=278.0, scl_fwf=0.40,
        hosing_sv=0.30, nyears_hosing=150, itstp_yr=25,
    ),

    # --- Stage 1c: Original CO2 steps from spin_pi (scl_fwf 1.00 -> 0.65) ---
    "fwf_0p65_2x": dict(
        group="original_extra", parent="spin_pi", years=450, co2_ppm=556.0, scl_fwf=0.65, itstp_yr=10,
    ),
    "ctrl_0p65_2x_ext": dict(
        group="original_extra", parent="fwf_0p65_2x", years=1000, co2_ppm=556.0, scl_fwf=0.65, itstp_yr=20,
    ),
    "fwf_0p65_3x": dict(
        group="original_extra", parent="spin_pi", years=450, co2_ppm=834.0, scl_fwf=0.65, itstp_yr=10,
    ),
    "fwf_0p65_4x": dict(
        group="original_extra", parent="spin_pi", years=450, co2_ppm=1112.0, scl_fwf=0.65, itstp_yr=10,
    ),
    "ctrl_0p65_4x_ext": dict(
        group="original_extra", parent="fwf_0p65_4x", years=1000, co2_ppm=1112.0, scl_fwf=0.65, itstp_yr=10,
    ),

    # --- Stage 2: SRM-masked 4xCO2 control & matched CO2 step (from fwf_0p65_on yr 600) ---
    "srm_0p65_4x_eq": dict(
        # yr-400 restart goldstein/rst.1 md5: ade5bb1257c69ab0659569bb680e941b
        group="core", parent="fwf_0p65_on", years=400, co2_ppm=1112.0, scl_fwf=0.65,
        forcings_rows=const_forcings(400, 1112.0, 1322.3), itstp_yr=20,
    ),
    "srm_0p65_4x_eq_ext": dict(
        group="revision", parent="srm_0p65_4x_eq", years=1200, co2_ppm=1112.0, scl_fwf=0.65,
        forcings_rows=const_forcings(1200, 1112.0, 1322.3), itstp_yr=20,
    ),
    "pc09_0p65_4x_co2step": dict(
        group="core", parent="fwf_0p65_on", years=800, co2_ppm=1112.0, scl_fwf=0.65,
        forcings_rows=const_forcings(800, 1112.0, 1368.0), itstp_yr=10,
    ),

    # --- Stage 3: Abrupt SRM termination, gradual phase-out, & dt/2 checks (from srm_0p65_4x_eq) ---
    "pc09_0p65_4x_tau0": dict(
        group="core", parent="srm_0p65_4x_eq", years=1200, co2_ppm=1112.0, scl_fwf=0.65,
        forcings_rows=const_forcings(1200, 1112.0, 1368.0), itstp_yr=10, nyear=96,
    ),
    "pc09_0p65_4x_tau500": dict(
        group="revision", parent="srm_0p65_4x_eq", years=1400, co2_ppm=1112.0, scl_fwf=0.65,
        forcings_rows=solar_ramp_forcings(1400, 500, 1112.0, 1322.3, 1368.0), itstp_yr=10, nyear=96,
    ),
    "conv_0p65_4x_tau0_dt2": dict(
        group="revision", parent="srm_0p65_4x_eq", years=1200, co2_ppm=1112.0, scl_fwf=0.65,
        forcings_rows=const_forcings(1200, 1112.0, 1368.0), itstp_yr=10, nyear=192,
    ),
    "conv_0p65_4x_tau0_dt2_ext": dict(
        group="revision", parent="conv_0p65_4x_tau0_dt2", years=1400, co2_ppm=1112.0, scl_fwf=0.65,
        forcings_rows=const_forcings(1400, 1112.0, 1368.0), itstp_yr=10, nyear=192,
    ),
    "diag_dt_atm_only": dict(
        group="revision", parent="srm_0p65_4x_eq", years=200, co2_ppm=1112.0, scl_fwf=0.65,
        forcings_rows=const_forcings(200, 1112.0, 1368.0), itstp_yr=10, nyear=96, kocn_loop=10, ndta=10,
    ),
    "diag_dt2_matchfwf": dict(
        group="revision", parent="srm_0p65_4x_eq", years=200, co2_ppm=1112.0, scl_fwf=0.53,
        forcings_rows=const_forcings(200, 1112.0, 1368.0), itstp_yr=10, nyear=192,
    ),
    "diag_dt2_matchfwf_ext": dict(
        group="revision", parent="diag_dt2_matchfwf", years=600, co2_ppm=1112.0, scl_fwf=0.53,
        forcings_rows=const_forcings(600, 1112.0, 1368.0), itstp_yr=10, nyear=192,
    ),

    # --- Stage 4: Multi-millennial 278 ppm ON control & slow-ramp / constant 2xCO2 ---
    "ctrl_0p65_on_ext_3400": dict(
        group="revision", parent="fwf_0p65_on", years=3400, co2_ppm=278.0, scl_fwf=0.65, itstp_yr=20,
    ),
    "ctrl_0p65_on_ext_5600": dict(
        group="revision", parent="ctrl_0p65_on_ext_3400", years=1600, co2_ppm=278.0, scl_fwf=0.65, itstp_yr=20,
    ),
    "ramp_0p65_co2_slow_2x": dict(
        group="revision", parent="ctrl_0p65_on_ext_3400", years=1800, co2_ppm=278.0, scl_fwf=0.65,
        forcings_rows=co2_ramp_forcings(1800, 800, 278.0, 556.0, 1368.0), itstp_yr=10, nyear=96,
    ),
    "eq_0p65_2x_from_on": dict(
        group="revision", parent="ctrl_0p65_on_ext_3400", years=1400, co2_ppm=556.0, scl_fwf=0.65,
        itstp_yr=10, nyear=96,
    ),
}


def resolve_closure(selected):
    """Include all transitive restart parents in topological order."""
    ordered = []
    seen = set()

    def visit(name):
        if name in seen:
            return
        parent = EXPERIMENTS[name]["parent"]
        if parent is not None:
            visit(parent)
        seen.add(name)
        ordered.append(name)

    for n in selected:
        visit(n)
    return ordered


def run_one(name, runs_dir, cgenie_root, genie_exe, force=False):
    cfg = EXPERIMENTS[name]
    run_dir = os.path.join(runs_dir, name)
    rst = os.path.join(run_dir, "goldstein", "rst.1")
    if os.path.exists(rst) and not force:
        print(f"[SKIP] {name}", flush=True)
        return
    kwargs = {k: v for k, v in cfg.items() if k not in ("group", "parent")}
    restart_dir = os.path.join(runs_dir, cfg["parent"]) if cfg["parent"] else None
    print(f"[START] {name} (parent={cfg['parent']}, yr={cfg['years']}, nyear={cfg.get('nyear', 96)})", flush=True)
    cg.setup_run(
        run_dir,
        restart_dir=restart_dir,
        cgenie_root=cgenie_root,
        genie_exe=genie_exe,
        **kwargs,
    )
    dt = cg.run_case(run_dir)
    ops = cg.load_opsit(run_dir)
    air = cg.load_airt(run_dir)
    print(
        f"[DONE] {name} ({dt:.1f}s) | yr={ops[-1,0]:.0f} AMOC={ops[0,4]:.4f}->{ops[-1,4]:.4f} "
        f"amin={ops[-1,3]:.4f} T={air[-1,1]:.3f}/{air[-1,2]:.3f}",
        flush=True,
    )


def main():
    ap = argparse.ArgumentParser(description="Launch cGENIE PC-016009 experiment DAG.")
    ap.add_argument("--runs-dir", default=os.path.abspath("runs"))
    ap.add_argument("--cgenie-root", default=cg.DEFAULT_CGENIE_ROOT)
    ap.add_argument("--genie-exe", default=None)
    ap.add_argument("--group", choices=["core", "revision", "all"], default="all")
    ap.add_argument("--only", nargs="*", default=None, help="Explicit experiment names to run (with parents).")
    ap.add_argument("--workers", type=int, default=2, help="Max concurrent cGENIE processes.")
    ap.add_argument("--force", action="store_true", help="Rerun even if goldstein/rst.1 exists.")
    ap.add_argument("--dry-run", action="store_true", help="Print the restart DAG and exit.")
    args = ap.parse_args()

    if args.only:
        targets = args.only
    elif args.group == "core":
        targets = [k for k, v in EXPERIMENTS.items() if v["group"] == "core"]
    elif args.group == "revision":
        targets = [k for k, v in EXPERIMENTS.items() if v["group"] in ("core", "revision")]
    else:
        targets = list(EXPERIMENTS.keys())

    plan = resolve_closure(targets)
    if args.dry_run:
        print(f"Execution plan ({len(plan)} runs):")
        for name in plan:
            c = EXPERIMENTS[name]
            print(f"  {name:26s} <- {str(c['parent']):24s} | yr={c['years']:4d} fwf={c['scl_fwf']:.2f} "
                  f"co2={c['co2_ppm']:6.1f} nyear={c.get('nyear', 96)}")
        return

    os.makedirs(args.runs_dir, exist_ok=True)
    completed = set()
    remaining = list(plan)
    while remaining:
        ready = [
            n for n in remaining
            if EXPERIMENTS[n]["parent"] is None or EXPERIMENTS[n]["parent"] in completed
        ]
        if not ready:
            raise RuntimeError(f"Circular dependency among {remaining}")
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = [
                ex.submit(run_one, n, args.runs_dir, args.cgenie_root, args.genie_exe, args.force)
                for n in ready
            ]
            for f in futs:
                f.result()
        for n in ready:
            completed.add(n)
            remaining.remove(n)


if __name__ == "__main__":
    main()
