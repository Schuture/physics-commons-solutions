#!/usr/bin/env python3
"""
run_fine_confirm.py

Runs:
  1. 'bisect_fine_5': Tightly bisected fine-mesh (161x73, mpx=mpz=4) phase boundaries
     (bracket width <= 0.05 MPa/K, i.e. +-0.025 MPa/K) for the 5 core families
     (R_free, G_free, R_pin, G_pin, R_fix), saved into data/p5_conv/.
  2. 'bisect_fine_P': Fine-mesh (161x73) phase boundaries (bracket <= 0.10 MPa/K) for
     periodic-Cartesian controls (P_free, P_pin), saved into data/p5_conv/.
  3. 'finest': 201x89 finest-mesh spatial convergence for R_free, R_pin, R_fix, G_free,
     G_pin at gamma=-2.5 MPa/K, saved into data/p5_conv/.
  4. 'confirm_core': Lean high-impact fine-mesh (161x73) confirmation suite (data/p6_fine_confirm/):
       - R_driven(v_OP(t)) equivalence (NNR & deep-LM frames from fine G_free/G_pin)
       - Constant-velocity R_driven(U_OP) non-monotonicity check
       - G_2pl pure 2-plate thickness sweep (h_OP = 50, 90, 140, 260 km)
       - Interplate coupling eta_c (5e19, 1e20, 1e21 Pa s, lm=20) for R_free & G_free
       - OP yield stress sy_op (20, 50, 100 MPa) & rigid craton (G_pin_rig, R_pin_rig, G_free_rig, R_free_rig)
       - Transient step switches (P->S at 10 Myr, S->P at 22 Myr) in G, R_pin, R_fix
  5. 'confirm_extra': Additional fine-mesh (161x73) continuous eta_trail and physical ablations
     (age50, age120, ph410, wk660, sy150, lm10, lm100, ff0).

Usage:
  python3 code/run_fine_confirm.py <bisect_fine_5|bisect_fine_P|finest|confirm_core|confirm_extra|all> [--workers 2]
"""
import argparse
import json
import os
import sys

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_ROOT = os.path.abspath(os.path.join(HERE, "..", "data"))
sys.path.insert(0, HERE)
import subduction_sim as sim
import run_suite as rs

FINE_KW = dict(n_corridor=161, n_outer=80, nz=73, mpx=4, mpz=4)
FINEST_KW = dict(n_corridor=201, n_outer=100, nz=89, mpx=4, mpz=4)
ULTRA_KW = dict(n_corridor=251, n_outer=125, nz=113, mpx=4, mpz=4)


def run_bisect_fine(fams, workers: int, target_width: float = 0.065):
    """Bisect fine-mesh (161x73) phase boundaries to <= target_width MPa/K (<= +-0.032 MPa/K)."""
    p5_dir = os.path.join(DATA_ROOT, "p5_conv")
    os.makedirs(p5_dir, exist_ok=True)
    seed_dirs_base = [os.path.join(DATA_ROOT, "p1_main"), os.path.join(DATA_ROOT, "p1b_bisect")]

    extra = {}
    for fam in fams:
        # Check if p5_conv already has a valid bracket (e.g. from grid_fine_* at -2.5 and -2.0)
        existing = rs.load_family_curve(fam, [p5_dir], 161)
        if rs.find_bracket(existing, 0.35) is not None:
            continue
        pts_base = rs.load_family_curve(fam, seed_dirs_base, 121)
        br = rs.find_bracket(pts_base, 0.35)
        if br:
            gc = 0.5 * (br[0] + br[2])
            # Shift slightly warmer (+0.10) based on fine-mesh trend, span 0.40 MPa/K
            c0 = round((gc + 0.10) * 20.0) / 20.0
            extra[fam] = [round(c0 - 0.25, 4), round(c0 + 0.15, 4)]
        else:
            extra[fam] = [-2.5, -3.5]

    rs.run_bisect_phase(
        "p5_conv", fams, FINE_KW,
        target_width=target_width, workers=workers,
        seed_dirs=[], prefix="fine_", extra_gammas=extra,
    )


def run_bisect_finest(fams, workers: int, target_width: float = 0.065):
    """Bisect 201x89 (finest) phase boundaries to <= target_width MPa/K in data/p5_conv/."""
    p5_dir = os.path.join(DATA_ROOT, "p5_conv")
    os.makedirs(p5_dir, exist_ok=True)
    # Smart initial seed brackets informed by 161x73 + 201x89 gamma=-2.5 and -2.25 diagnostics
    default_seeds = {
        "R_free": [-2.3125, -2.25],
        "R_pin":  [-3.15, -2.95],
        "R_fix":  [-3.60, -3.40],
        "G_free": [-2.25, -2.00],
        "G_pin":  [-2.95, -2.75],
    }
    extra = {}
    for fam in fams:
        existing = rs.load_family_curve(fam, [p5_dir], 201)
        if rs.find_bracket(existing, 0.35) is not None:
            continue
        if fam in default_seeds:
            extra[fam] = default_seeds[fam]
    rs.run_bisect_phase(
        "p5_conv", fams, FINEST_KW,
        target_width=target_width, workers=workers,
        seed_dirs=[], prefix="finest_", extra_gammas=extra,
    )


def run_bisect_ultra_box(workers: int, target_width: float = 0.10):
    """5th-level (251x113) regional-box bisection to quantify mesh drift beyond 201x89."""
    p5_dir = os.path.join(DATA_ROOT, "p5_conv")
    os.makedirs(p5_dir, exist_ok=True)
    extra = {
        "R_free": [-2.20, -2.00],
        "R_pin":  [-3.05, -2.85],
        "R_fix":  [-3.85, -3.65],
    }
    rs.run_bisect_phase(
        "p5_conv", ["R_free", "R_pin", "R_fix"], ULTRA_KW,
        target_width=target_width, workers=workers,
        seed_dirs=[], prefix="ultra_", extra_gammas=extra,
    )


def run_finest(workers: int):
    """Run finest 201x89 spatial convergence for all 5 main families at gamma=-2.5 MPa/K."""
    p5_dir = os.path.join(DATA_ROOT, "p5_conv")
    tasks = []
    for fam in ("R_free", "R_pin", "R_fix", "G_free", "G_pin"):
        cid = f"grid_finest_{fam}_gm2p5"
        cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=-2.5, tag="grid_finest",
                            **rs.FAMILIES[fam], **FINEST_KW)
        tasks.append((cfg, os.path.join(p5_dir, f"{cid}.json"), None))
    print(f"=== Running finest 201x89 convergence ({len(tasks)} runs) ===", flush=True)
    rs.run_batch(tasks, p5_dir, workers)


def _find_best_fine_gamma_window():
    """Choose gamma_660 strictly inside the fine-mesh G_free -> G_pin switch window."""
    p5_dir = os.path.join(DATA_ROOT, "p5_conv")
    br_gf = rs.find_bracket(rs.load_family_curve("G_free", [p5_dir], 161), 0.35)
    br_gp = rs.find_bracket(rs.load_family_curve("G_pin", [p5_dir], 161), 0.35)
    if br_gf and br_gp:
        gf = 0.5 * (br_gf[0] + br_gf[2])
        gp = 0.5 * (br_gp[0] + br_gp[2])
        g_mid = round(0.5 * (gf + gp) * 10.0) / 10.0
        return g_mid, gf, gp
    return -2.7, -2.35, -3.15


def _load_history_vop(json_path: str, frame: str = "nnr"):
    d = json.load(open(json_path))
    key = "v_op_nnr" if frame == "nnr" else "v_op_lm"
    return [(h["t_myr"], h[key]) for h in d["history"]]


def _find_or_run_fine_sources(gammas, out_dir, workers):
    p5_dir = os.path.join(DATA_ROOT, "p5_conv")
    src_tasks = []
    src_paths = {}
    for fam in ("G_free", "G_pin"):
        for g in gammas:
            # Check if any matching file already exists in p5_conv (either fine_ or grid_fine_)
            found = None
            for cand in [
                os.path.join(p5_dir, f"fine_{fam}_{rs.g_tag(g)}.json"),
                os.path.join(p5_dir, f"grid_fine_{fam}_{rs.g_tag(g)}.json"),
                os.path.join(out_dir, f"fine_{fam}_{rs.g_tag(g)}.json"),
            ]:
                if os.path.isfile(cand):
                    found = cand
                    break
            if found:
                src_paths[(fam, g)] = found
            else:
                cid = f"fine_{fam}_{rs.g_tag(g)}"
                out_p = os.path.join(out_dir, f"{cid}.json")
                src_paths[(fam, g)] = out_p
                cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=g, tag="fine_equiv_src",
                                    **rs.FAMILIES[fam], **FINE_KW)
                src_tasks.append((cfg, out_p, None))
    if src_tasks:
        print(f"  Running {len(src_tasks)} fine source runs for equivalence...", flush=True)
        rs.run_batch(src_tasks, out_dir, workers)
    return src_paths


def run_confirm_core(workers: int):
    """Lean, high-impact fine-mesh (161x73) confirmation of Reviewer-3 secondary findings."""
    out_dir = os.path.join(DATA_ROOT, "p6_fine_confirm")
    os.makedirs(out_dir, exist_ok=True)
    g_mid, gf, gp = _find_best_fine_gamma_window()
    g_warm = -2.0
    g_ref = -2.5
    g_cold = round((gp - 0.3) * 10.0) / 10.0
    print(f"=== p6_fine_confirm CORE (161x73): g_mid={g_mid}, gf={gf:.3f}, gp={gp:.3f}, g_cold={g_cold} ===", flush=True)

    # 0. Ensure source fine runs exist at g_warm (-2.0), g_ref (-2.5), g_mid
    eq_gammas = sorted(set([g_warm, g_ref, g_mid]))
    src_paths = _find_or_run_fine_sources(eq_gammas, out_dir, workers)

    tasks = []
    # 1. Exact R_driven(v_OP(t)) equivalence (fast box runs! NNR for all 6 + deep-LM for g_ref)
    for fam in ("G_free", "G_pin"):
        for g in eq_gammas:
            sp = src_paths[(fam, g)]
            frames = [("nnr", "NNR"), ("lm", "LM")] if g == g_ref else [("nnr", "NNR")]
            for frame, ftag in frames:
                vhist = _load_history_vop(sp, frame)
                cid = f"fine_eq_Rdrv{ftag}_{fam}_{rs.g_tag(g)}"
                cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="driven", eta_trail=4e23,
                                    gamma_660_MPaK=g, driven_hist=vhist,
                                    tag=f"fine_equiv_{frame}", **FINE_KW)
                tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    # 2. Constant-velocity R_driven(U_OP) non-monotonicity check at g_cold (fast box runs!)
    for u_op, utag in [(-3.0, "m3"), (-2.0, "m2"), (-1.0, "m1"), (0.0, "0"), (1.0, "p1"), (2.0, "p2")]:
        cid = f"fine_R_drv{utag}_{rs.g_tag(g_cold)}"
        cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="driven", op_bc_vel_cmyr=u_op,
                            eta_trail=4e23, gamma_660_MPaK=g_cold, tag="fine_driven", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    # 3. G_2pl pure 2-plate thickness sweep at g_mid (4 global runs)
    for hop in (50.0, 90.0, 140.0, 260.0):
        cid = f"fine_G2pl_h{int(hop)}_{rs.g_tag(g_mid)}"
        cfg = sim.SimConfig(case_id=cid, geom="annulus", topology="two_plate",
                            gamma_660_MPaK=g_mid, h_op_km=hop, tag="fine_2pl_hop", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    # 4. Interplate coupling eta_c (lm=20, gamma=g_mid) for R_free & G_free (3 box + 3 global)
    for fam, kw in [
        ("R_free", dict(geom="box", topology="corridor", eta_trail=4e19)),
        ("G_free", dict(geom="annulus", topology="corridor", eta_trail=4e19)),
    ]:
        for ec, ectag in [(5e19, "5e19"), (1e20, "1e20"), (1e21, "1e21")]:
            cid = f"fine_coup_{fam}_lm20_{rs.g_tag(g_mid)}_ec{ectag}"
            cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=g_mid, eta_lm_jump=20.0,
                                eta_crust=ec, tag="fine_coupling", **kw, **FINE_KW)
            tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    # 5. OP yield stress sy_op (20, 50, 100 MPa) at g_mid (3 box + 3 global)
    for fam in ("G_pin", "R_pin"):
        for sy in (20.0, 50.0, 100.0):
            cid = f"fine_syop_{fam}_{rs.g_tag(g_mid)}_sy{int(sy)}"
            cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=g_mid, sy_op_MPa=sy,
                                tag="fine_sy_op", **rs.FAMILIES[fam], **FINE_KW)
            tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    # 6. Rigid unyielding craton (f_op_visc=10, eta_max=4e24, sy_op=1e6 MPa) at g_cold (2 box + 2 global)
    for fam, et in [("G_free", 4e19), ("G_pin", 4e24), ("R_free", 4e19), ("R_pin", 4e24)]:
        geom = "annulus" if fam.startswith("G") else "box"
        cid = f"fine_{fam}_rig_{rs.g_tag(g_cold)}"
        cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc="none", eta_trail=et,
                            gamma_660_MPaK=g_cold, f_op_visc=10.0, eta_max=4e24,
                            sy_op_MPa=1e6, tag="fine_rigid_op", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    # 7. Transient step switches at g_mid (4 box + 2 global)
    for lbl, geom, bc0, et0, bc1, et1 in [
        ("G",    "annulus", "none",  4e23, "none", 4e19),
        ("Rpin", "box",     "none",  4e23, "none", 4e19),
        ("Rfix", "box",     "fixed", 4e23, "none", 4e19),
    ]:
        cid = f"fine_sw_P2S_{lbl}_{rs.g_tag(g_mid)}"
        cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc=bc0, eta_trail=et0,
                            gamma_660_MPaK=g_mid, t_end_myr=60.0,
                            switch_time_myr=10.0, switch_op_bc=bc1, switch_eta_trail=et1,
                            tag="fine_switch_P2S", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for lbl, geom, bc1, et1 in [
        ("G",    "annulus", "none",  4e23),
        ("Rpin", "box",     "none",  4e23),
        ("Rfix", "box",     "fixed", 4e23),
    ]:
        cid = f"fine_sw_S2P_{lbl}_{rs.g_tag(g_mid)}"
        cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc="none", eta_trail=4e19,
                            gamma_660_MPaK=g_mid, t_end_myr=65.0,
                            switch_time_myr=22.0, switch_op_bc=bc1, switch_eta_trail=et1,
                            tag="fine_switch_S2P", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    print(f"=== Running p6_fine_confirm CORE ({len(tasks)} fine runs) ===", flush=True)
    rs.run_batch(tasks, out_dir, workers)


def run_confirm_extra(workers: int):
    """Additional fine-mesh (161x73) continuous eta_trail & physical ablations."""
    out_dir = os.path.join(DATA_ROOT, "p6_fine_confirm")
    os.makedirs(out_dir, exist_ok=True)
    g_mid, gf, gp = _find_best_fine_gamma_window()
    tasks = []

    # Continuous eta_trail at g_mid
    for fam, geom in [("G", "annulus"), ("R", "box")]:
        for et, etag in [(2e20, "2e20"), (1e21, "1e21"), (5e21, "5e21"), (3e22, "3e22")]:
            cid = f"fine_{fam}_et{etag}_{rs.g_tag(g_mid)}"
            cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc="none", eta_trail=et,
                                gamma_660_MPaK=g_mid, tag="fine_eta_trail", **FINE_KW)
            tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    # Key physical ablations on fine mesh at g_mid
    abl_specs = [
        ("age120", dict(age_sp_myr=120.0, gamma_660_MPaK=g_mid)),
        ("wk660",  dict(eta_weak_660=0.1, gamma_660_MPaK=g_mid)),
        ("ph410",  dict(use_410=True, gamma_660_MPaK=g_mid)),
        ("sy150",  dict(sy_mantle_MPa=150.0, sy_op_MPa=150.0, gamma_660_MPaK=g_mid)),
        ("ff0",    dict(far_field_age_myr=0.0, gamma_660_MPaK=g_mid)),
    ]
    for atag, akw in abl_specs:
        fams_abl = ("G_free", "G_pin") if atag == "ff0" else ("R_free", "R_pin", "R_fix", "G_free", "G_pin")
        for fam in fams_abl:
            cid = f"fine_abl_{atag}_{fam}"
            cfg = sim.SimConfig(case_id=cid, tag=f"fine_abl_{atag}", **rs.FAMILIES[fam], **akw, **FINE_KW)
            tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    print(f"=== Running p6_fine_confirm EXTRA ({len(tasks)} fine runs) ===", flush=True)
    rs.run_batch(tasks, out_dir, workers)


def run_confirm_fast(workers: int):
    """Ultra-lean fine-mesh (161x73) confirmation Batch 1 (~7-8 min on 2 cores):
      - R_driven(v_OP(t)) equivalence (6 fast box runs reusing p5_conv G_free/G_pin at -2.0 and -2.5)
      - R_driven(U_OP) constant-velocity sweep (-3, -1, +1, +2 cm/yr at -3.5)
      - G_2pl thickness sweep (h_OP = 50, 140, 260 km at -2.5)
      - OP yield stress sy_op=20 MPa (G_pin, R_pin at -2.5) & rigid craton (G_pin_rig, R_pin_rig at -3.5)
    """
    out_dir = os.path.join(DATA_ROOT, "p6_fine_confirm")
    os.makedirs(out_dir, exist_ok=True)
    src_paths = _find_or_run_fine_sources([-2.0, -2.5], out_dir, workers)
    tasks = []

    for fam in ("G_free", "G_pin"):
        for g in (-2.0, -2.5):
            sp = src_paths[(fam, g)]
            frames = [("nnr", "NNR"), ("lm", "LM")] if g == -2.5 else [("nnr", "NNR")]
            for frame, ftag in frames:
                vhist = _load_history_vop(sp, frame)
                cid = f"fine_eq_Rdrv{ftag}_{fam}_{rs.g_tag(g)}"
                cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="driven", eta_trail=4e23,
                                    gamma_660_MPaK=g, driven_hist=vhist,
                                    tag=f"fine_equiv_{frame}", **FINE_KW)
                tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for u_op, utag in [(-3.0, "m3"), (-1.0, "m1"), (1.0, "p1"), (2.0, "p2")]:
        cid = f"fine_R_drv{utag}_gm3p5"
        cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="driven", op_bc_vel_cmyr=u_op,
                            eta_trail=4e23, gamma_660_MPaK=-3.5, tag="fine_driven", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for hop in (50.0, 140.0, 260.0):
        cid = f"fine_G2pl_h{int(hop)}_gm2p5"
        cfg = sim.SimConfig(case_id=cid, geom="annulus", topology="two_plate",
                            gamma_660_MPaK=-2.5, h_op_km=hop, tag="fine_2pl_hop", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for fam in ("G_pin", "R_pin"):
        cid = f"fine_syop_{fam}_gm2p5_sy20"
        cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=-2.5, sy_op_MPa=20.0,
                            tag="fine_sy_op", **rs.FAMILIES[fam], **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for fam, et in [("G_pin", 4e24), ("R_pin", 4e24)]:
        geom = "annulus" if fam.startswith("G") else "box"
        cid = f"fine_{fam}_rig_gm3p5"
        cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc="none", eta_trail=et,
                            gamma_660_MPaK=-3.5, f_op_visc=10.0, eta_max=4e24,
                            sy_op_MPa=1e6, tag="fine_rigid_op", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    print(f"=== Running p6_fine_confirm FAST-1 ({len(tasks)} fine runs) ===", flush=True)
    rs.run_batch(tasks, out_dir, workers)


def run_confirm_fast2(workers: int):
    """Fine-mesh (161x73) confirmation Batch 2 (~5-6 min on 2 cores):
      - Interplate coupling eta_c (5e19, 1e20, 1e21 Pa s, lm=20) for R_free & G_free at -2.5
      - Transient step switches (P->S at 10 Myr, S->P at 22 Myr) in G, R_pin, R_fix at -2.5
    """
    out_dir = os.path.join(DATA_ROOT, "p6_fine_confirm")
    os.makedirs(out_dir, exist_ok=True)
    tasks = []

    for fam, kw, ecs in [
        ("R_free", dict(geom="box", topology="corridor", eta_trail=4e19), [(5e19, "5e19"), (1e20, "1e20"), (1e21, "1e21")]),
        ("G_free", dict(geom="annulus", topology="corridor", eta_trail=4e19), [(5e19, "5e19"), (1e21, "1e21")]),
    ]:
        for ec, ectag in ecs:
            cid = f"fine_coup_{fam}_lm20_gm2p5_ec{ectag}"
            cfg = sim.SimConfig(case_id=cid, gamma_660_MPaK=-2.5, eta_lm_jump=20.0,
                                eta_crust=ec, tag="fine_coupling", **kw, **FINE_KW)
            tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for lbl, geom, bc0, et0, bc1, et1 in [
        ("G",    "annulus", "none",  4e23, "none", 4e19),
        ("Rpin", "box",     "none",  4e23, "none", 4e19),
        ("Rfix", "box",     "fixed", 4e23, "none", 4e19),
    ]:
        cid = f"fine_sw_P2S_{lbl}_gm2p5"
        cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc=bc0, eta_trail=et0,
                            gamma_660_MPaK=-2.5, t_end_myr=60.0,
                            switch_time_myr=10.0, switch_op_bc=bc1, switch_eta_trail=et1,
                            tag="fine_switch_P2S", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))
    for lbl, geom, bc1, et1 in [
        ("G",    "annulus", "none",  4e23),
        ("Rpin", "box",     "none",  4e23),
        ("Rfix", "box",     "fixed", 4e23),
    ]:
        cid = f"fine_sw_S2P_{lbl}_gm2p5"
        cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc="none", eta_trail=4e19,
                            gamma_660_MPaK=-2.5, t_end_myr=65.0,
                            switch_time_myr=22.0, switch_op_bc=bc1, switch_eta_trail=et1,
                            tag="fine_switch_S2P", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    print(f"=== Running p6_fine_confirm FAST-2 ({len(tasks)} fine runs) ===", flush=True)
    rs.run_batch(tasks, out_dir, workers)


def run_confirm_surgical(workers: int):
    """Surgical fine-mesh (161x73) confirmation suite (~4.5 min on 2 cores):
      1. Exact R_driven(v_OP(t)) equivalence (6 fast box runs reusing p5_conv fine G_free/G_pin at -2.0 and -2.5)
      2. Pure 2-plate globe G_2pl thickness sweep (h_OP = 50, 260 km at -2.5 MPa/K)
      3. Rigid unyielding craton (G_pin_rig vs R_pin_rig at -3.5 MPa/K)
      4. Constant-velocity R_driven(U_OP = -3, +1, +2 cm/yr at -3.5 MPa/K)
    """
    out_dir = os.path.join(DATA_ROOT, "p6_fine_confirm")
    os.makedirs(out_dir, exist_ok=True)
    src_paths = _find_or_run_fine_sources([-2.0, -2.5], out_dir, workers)
    tasks = []

    for fam in ("G_free", "G_pin"):
        for g in (-2.0, -2.5):
            sp = src_paths[(fam, g)]
            frames = [("nnr", "NNR"), ("lm", "LM")] if g == -2.5 else [("nnr", "NNR")]
            for frame, ftag in frames:
                vhist = _load_history_vop(sp, frame)
                cid = f"fine_eq_Rdrv{ftag}_{fam}_{rs.g_tag(g)}"
                cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="driven", eta_trail=4e23,
                                    gamma_660_MPaK=g, driven_hist=vhist,
                                    tag=f"fine_equiv_{frame}", **FINE_KW)
                tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for u_op, utag in [(-3.0, "m3"), (1.0, "p1"), (2.0, "p2")]:
        cid = f"fine_R_drv{utag}_gm3p5"
        cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="driven", op_bc_vel_cmyr=u_op,
                            eta_trail=4e23, gamma_660_MPaK=-3.5, tag="fine_driven", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for hop in (50.0, 260.0):
        cid = f"fine_G2pl_h{int(hop)}_gm2p5"
        cfg = sim.SimConfig(case_id=cid, geom="annulus", topology="two_plate",
                            gamma_660_MPaK=-2.5, h_op_km=hop, tag="fine_2pl_hop", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for fam, et in [("G_pin", 4e24), ("R_pin", 4e24)]:
        geom = "annulus" if fam.startswith("G") else "box"
        cid = f"fine_{fam}_rig_gm3p5"
        cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc="none", eta_trail=et,
                            gamma_660_MPaK=-3.5, f_op_visc=10.0, eta_max=4e24,
                            sy_op_MPa=1e6, tag="fine_rigid_op", **FINE_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    print(f"=== Running p6_fine_confirm SURGICAL ({len(tasks)} fine runs) ===", flush=True)
    rs.run_batch(tasks, out_dir, workers)


def run_confirm_finest_surgical(workers: int):
    """Surgical 201x89 (finest-mesh) confirmation of key mechanistic checks (data/p6_fine_confirm/):
      1. Exact R_driven(v_OP(t)) equivalence (4 box runs reusing 201x89 G_free(-2.0, -2.5) and G_pin(-2.5))
      2. Pure 2-plate globe G_2pl thickness sweep (h_OP = 50, 260 km at -2.5 MPa/K)
      3. Rigid unyielding craton (G_pin_rig vs R_pin_rig at -3.5 MPa/K)
    """
    p5_dir = os.path.join(DATA_ROOT, "p5_conv")
    out_dir = os.path.join(DATA_ROOT, "p6_fine_confirm")
    os.makedirs(out_dir, exist_ok=True)
    tasks = []

    src_map = {
        ("G_free", -2.0): os.path.join(p5_dir, "finest_G_free_gm2p0.json"),
        ("G_free", -2.5): os.path.join(p5_dir, "grid_finest_G_free_gm2p5.json"),
        ("G_pin",  -2.5): os.path.join(p5_dir, "grid_finest_G_pin_gm2p5.json"),
    }
    for (fam, g), sp in src_map.items():
        if not os.path.isfile(sp):
            continue
        frames = [("nnr", "NNR"), ("lm", "LM")] if (fam == "G_pin" and g == -2.5) else [("nnr", "NNR")]
        for frame, ftag in frames:
            vhist = _load_history_vop(sp, frame)
            cid = f"finest_eq_Rdrv{ftag}_{fam}_{rs.g_tag(g)}"
            cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="driven", eta_trail=4e23,
                                gamma_660_MPaK=g, driven_hist=vhist,
                                tag=f"finest_equiv_{frame}", **FINEST_KW)
            tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for hop in (50.0, 260.0):
        cid = f"finest_G2pl_h{int(hop)}_gm2p5"
        cfg = sim.SimConfig(case_id=cid, geom="annulus", topology="two_plate",
                            gamma_660_MPaK=-2.5, h_op_km=hop, tag="finest_2pl_hop", **FINEST_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for fam, et in [("G_pin", 4e24), ("R_pin", 4e24)]:
        geom = "annulus" if fam.startswith("G") else "box"
        cid = f"finest_{fam}_rig_gm3p5"
        cfg = sim.SimConfig(case_id=cid, geom=geom, op_bc="none", eta_trail=et,
                            gamma_660_MPaK=-3.5, f_op_visc=10.0, eta_max=4e24,
                            sy_op_MPa=1e6, tag="finest_rigid_op", **FINEST_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    for u_op, utag in [(-3.0, "m3"), (1.0, "p1"), (2.0, "p2")]:
        cid = f"finest_R_drv{utag}_gm3p5"
        cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="driven", op_bc_vel_cmyr=u_op,
                            eta_trail=4e23, gamma_660_MPaK=-3.5, tag="finest_driven", **FINEST_KW)
        tasks.append((cfg, os.path.join(out_dir, f"{cid}.json"), None))

    print(f"=== Running p6_fine_confirm FINEST-SURGICAL ({len(tasks)} runs on 201x89) ===", flush=True)
    rs.run_batch(tasks, out_dir, workers)


def run_drift_control_hc50(workers: int):
    """Controlled mesh-drift diagnostic: double-thickness crust h_crust=50 km for R_free at gamma=-2.0
    across 121x57, 161x73, 201x89 (tests whether resolving h_crust eliminates |v_OP| mesh drift)."""
    p5_dir = os.path.join(DATA_ROOT, "p5_conv")
    os.makedirs(p5_dir, exist_ok=True)
    grids = [
        ("base",   dict(n_corridor=121, n_outer=60,  nz=57, mpx=3, mpz=3)),
        ("fine",   dict(n_corridor=161, n_outer=80,  nz=73, mpx=4, mpz=4)),
        ("finest", dict(n_corridor=201, n_outer=100, nz=89, mpx=4, mpz=4)),
    ]
    tasks = []
    for gname, gkw in grids:
        cid = f"ctrl_hc50_{gname}_R_free_gm2p0"
        cfg = sim.SimConfig(case_id=cid, geom="box", op_bc="none", eta_trail=4e19,
                            gamma_660_MPaK=-2.0, h_crust_km=50.0, tag="ctrl_hc50", **gkw)
        tasks.append((cfg, os.path.join(p5_dir, f"{cid}.json"), None))
    print(f"=== Running h_crust=50 km mesh-drift control ({len(tasks)} runs) ===", flush=True)
    rs.run_batch(tasks, p5_dir, workers)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=[
        "bisect_fine_5", "bisect_fine_P", "finest",
        "bisect_finest_box", "bisect_finest_global", "bisect_finest_5",
        "bisect_ultra_box",
        "confirm_surgical", "confirm_finest_surgical", "drift_control_hc50", "confirm_fast", "confirm_fast2", "confirm_core", "confirm_extra", "all"
    ])
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    if args.stage == "bisect_fine_5":
        run_bisect_fine(["R_free", "G_free", "R_pin", "G_pin", "R_fix"], args.workers, target_width=0.065)
    elif args.stage == "bisect_fine_P":
        run_bisect_fine(["P_free", "P_pin"], args.workers, target_width=0.10)
    elif args.stage == "finest":
        run_finest(args.workers)
    elif args.stage == "bisect_finest_box":
        run_bisect_finest(["R_free", "R_pin", "R_fix"], args.workers, target_width=0.065)
    elif args.stage == "bisect_finest_global":
        run_bisect_finest(["G_free", "G_pin"], args.workers, target_width=0.065)
    elif args.stage == "bisect_finest_5":
        run_bisect_finest(["R_free", "R_pin", "R_fix", "G_free", "G_pin"], args.workers, target_width=0.065)
    elif args.stage == "bisect_ultra_box":
        run_bisect_ultra_box(args.workers, target_width=0.10)
    elif args.stage == "confirm_surgical":
        run_confirm_surgical(args.workers)
    elif args.stage == "confirm_finest_surgical":
        run_confirm_finest_surgical(args.workers)
    elif args.stage == "drift_control_hc50":
        run_drift_control_hc50(args.workers)
    elif args.stage == "confirm_fast":
        run_confirm_fast(args.workers)
    elif args.stage == "confirm_fast2":
        run_confirm_fast2(args.workers)
    elif args.stage == "confirm_core":
        run_confirm_core(args.workers)
    elif args.stage == "confirm_extra":
        run_confirm_extra(args.workers)
    elif args.stage == "all":
        run_bisect_fine(["R_free", "G_free", "R_pin", "G_pin", "R_fix"], args.workers, target_width=0.065)
        run_finest(args.workers)
        run_bisect_finest(["R_free", "R_pin", "R_fix", "G_free", "G_pin"], args.workers, target_width=0.065)
        run_bisect_ultra_box(args.workers, target_width=0.10)
        run_confirm_surgical(args.workers)
        run_confirm_finest_surgical(args.workers)
        run_drift_control_hc50(args.workers)


if __name__ == "__main__":
    main()
