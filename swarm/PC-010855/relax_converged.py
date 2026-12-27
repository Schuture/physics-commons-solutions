#!/usr/bin/env python3
"""
Surgical prioritized MACE-OFF23(small) relaxation runner for PC-010855.
Resumes seamlessly from existing .tmp/cache_005 and .tmp/cache_001 checkpoints.
Priority order (stage=surgical):
  P0: Remaining COD/PV18/X23 structures in touch_gt05 (+ all COD glycine/paracetamol & gallic acid monohydrate)
      with 001 also computed ONLY for COD glycine, COD paracetamol (Form I), and gallic acid monohydrate.
  P1: All remaining non-bt_ix structures in touch_gt05 that participate in same-labelled, near-identical,
      or disagreement pairs (and their partners) -> 005.
  P2: All remaining non-bt_ix structures in touch_gt05 (distinct-only proxies + partners) -> 005.
  P3: All remaining bt_ix (iodine) structures in touch_gt05 -> 005 (with bounded fallbacks to detect PES collapse).
  P4: Remaining PV18 + X23 + COD (already <=0.05) -> 005 (full fresh verification of all 140 ref/control pairs).
"""
import argparse
import hashlib
import json
import os
import sys
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import spglib
import torch

torch.set_num_threads(1)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from ase import Atoms
from ase.filters import FrechetCellFilter
from ase.optimize import FIRE, LBFGS
from mace.calculators import mace_off
from decision_rules import disagreements, near_distinct
from geom_metrics import cell_params, niggli_cell, parse_structure, _transform_struct

EV_TO_KJ = 96.48533212

KEY_001_SUBSTRS = (
    "cod/2105696.cif", "cod/4504969.cif", "cod/2105697.cif", "cod/2105698.cif",
    "cod/2105699.cif", "cod/2105700.cif",
    "cod/2007205.cif", "cod/2102013.cif", "cod/2300455.cif",
    "xxi/xxi-expt.cif", "xxi/xxi-vaneijck-1.cif",
)


def path_hash(orig_path: str) -> str:
    return hashlib.sha1(orig_path.encode("utf-8")).hexdigest()[:16]


def try_primitive(cell, fracs, species):
    if len(species) < 80:
        return None
    uniq = sorted(set(species))
    nums = [uniq.index(x) + 1 for x in species]
    prim = spglib.find_primitive((cell, fracs, nums), symprec=1e-3)
    if prim is None or len(prim[2]) >= len(species):
        return None
    Hp, fp, np_nums = prim
    if np.linalg.det(Hp) < 0:
        Hp = -Hp
        fp = (-fp) % 1.0
    M = np.rint(cell @ np.linalg.inv(Hp)).astype(int)
    detM = abs(round(np.linalg.det(M)))
    if detM < 2 or detM * len(np_nums) != len(species):
        return None
    if np.max(np.abs(M @ Hp - cell)) > 1e-2:
        return None
    sp_p = [uniq[i - 1] for i in np_nums]
    exp = _transform_struct({"cell": Hp, "fracs": fp % 1.0, "species": sp_p}, M)
    if len(exp["species"]) != len(species):
        return None
    return Hp, fp % 1.0, sp_p, M


def run_opt_loop(at, fcf, opt, target, max_steps, vol0, min_vol_ratio=0.45, max_vol_ratio=2.8,
                 f_explode=200.0, stall_window=60):
    best_f = float("inf")
    best_step = 0
    best_state = None
    steps_taken = 0
    status = "max_steps"

    gen = opt.irun(fmax=0.0, steps=max_steps)
    while True:
        try:
            _ = next(gen)
        except StopIteration:
            break
        except Exception as exc:
            status = f"opt_err:{type(exc).__name__}"
            break

        step = int(opt.nsteps)
        steps_taken = step
        try:
            e = float(at.get_potential_energy())
            f_at_arr = at.get_forces()
            f_fcf_arr = fcf.get_forces()
        except Exception as exc:
            status = f"calc_err:{type(exc).__name__}"
            break

        if not (np.isfinite(e) and np.all(np.isfinite(f_at_arr)) and np.all(np.isfinite(f_fcf_arr))):
            status = "nan_energy_force"
            break

        vol = float(at.get_volume())
        f_at = float(np.max(np.linalg.norm(f_at_arr, axis=1)))
        f_fcf = float(np.max(np.linalg.norm(f_fcf_arr, axis=1)))
        f_both = max(f_at, f_fcf)

        if f_both < best_f:
            best_f = f_both
            best_step = step
            best_state = (at.get_cell().array.copy(), at.get_scaled_positions().copy() % 1.0,
                          e, f_at, f_fcf, step)

        if f_at <= target and f_fcf <= target:
            status = "converged"
            break

        if step >= 3 and (f_at > f_explode or vol < min_vol_ratio * vol0 or vol > max_vol_ratio * vol0):
            status = f"diverged(V={vol:.1f}/{vol0:.1f},f={f_at:.1f})"
            break

        if stall_window and (step - best_step) >= stall_window and best_f < target * 2.5:
            status = "stalled_near_target"
            break

    if status != "converged" and best_state is not None:
        return {
            "status": status, "steps": steps_taken,
            "cell": best_state[0], "fracs": best_state[1],
            "e_ev": best_state[2], "fmax_at": best_state[3], "fmax_fcf": best_state[4],
        }
    return {
        "status": status, "steps": steps_taken,
        "cell": at.get_cell().array.copy(),
        "fracs": at.get_scaled_positions().copy() % 1.0,
        "e_ev": float(at.get_potential_energy()),
        "fmax_at": float(np.max(np.linalg.norm(at.get_forces(), axis=1))),
        "fmax_fcf": float(np.max(np.linalg.norm(fcf.get_forces(), axis=1))),
    }


def relax_with_fallbacks(calc, cell0, species, fracs0, target, max_steps=300, stage="005",
                         calc64=None, is_ix=False):
    at0 = Atoms(symbols=species, scaled_positions=fracs0, cell=cell0, pbc=True)
    vol0 = float(at0.get_volume())
    at0.calc = calc
    e_init_kj = float(at0.get_potential_energy()) * EV_TO_KJ

    at = Atoms(symbols=species, scaled_positions=fracs0, cell=cell0, pbc=True)
    at.calc = calc
    fcf = FrechetCellFilter(at)
    opt = LBFGS(fcf, logfile=None)
    m1 = 220 if is_ix else max_steps
    stall = 60 if stage == "001" else 0
    res = run_opt_loop(at, fcf, opt, target=target, max_steps=m1, vol0=vol0, stall_window=stall)
    method = "lbfgs"

    if res["status"] not in ("converged", "stalled_near_target"):
        at = Atoms(symbols=species, scaled_positions=fracs0, cell=cell0, pbc=True)
        at.calc = calc
        fcf = FrechetCellFilter(at)
        opt = LBFGS(fcf, maxstep=0.05, damping=0.5, logfile=None)
        m2 = 220 if is_ix else 300
        res2 = run_opt_loop(at, fcf, opt, target=target, max_steps=m2, vol0=vol0, stall_window=stall)
        if res2["status"] == "converged" or max(res2["fmax_at"], res2["fmax_fcf"]) < max(res["fmax_at"], res["fmax_fcf"]):
            res = res2
            method = "lbfgs_damped"

    if res["status"] not in ("converged", "stalled_near_target") and not is_ix:
        at = Atoms(symbols=species, scaled_positions=fracs0, cell=cell0, pbc=True)
        at.calc = calc
        fcf = FrechetCellFilter(at)
        opt_f = FIRE(fcf, dt=0.05, maxstep=0.05, logfile=None)
        res3 = run_opt_loop(at, fcf, opt_f, target=target, max_steps=200, vol0=vol0, stall_window=0)
        if res3["status"] == "converged" or max(res3["fmax_at"], res3["fmax_fcf"]) < max(res["fmax_at"], res["fmax_fcf"]):
            res = res3
            method = "fire"

    if res["status"] != "converged" and calc64 is not None and max(res["fmax_at"], res["fmax_fcf"]) < 0.08:
        at = Atoms(symbols=species, scaled_positions=res["fracs"], cell=res["cell"], pbc=True)
        at.calc = calc64
        fcf = FrechetCellFilter(at)
        opt64 = LBFGS(fcf, maxstep=0.05, logfile=None)
        res64 = run_opt_loop(at, fcf, opt64, target=target, max_steps=100, vol0=vol0, stall_window=40)
        if res64["status"] == "converged" or max(res64["fmax_at"], res64["fmax_fcf"]) < max(res["fmax_at"], res["fmax_fcf"]):
            at32 = Atoms(symbols=species, scaled_positions=res64["fracs"], cell=res64["cell"], pbc=True)
            at32.calc = calc
            fcf32 = FrechetCellFilter(at32)
            res = {
                "status": res64["status"],
                "steps": res["steps"] + res64["steps"],
                "cell": res64["cell"], "fracs": res64["fracs"],
                "e_ev": float(at32.get_potential_energy()),
                "fmax_at": float(np.max(np.linalg.norm(at32.get_forces(), axis=1))),
                "fmax_fcf": float(np.max(np.linalg.norm(fcf32.get_forces(), axis=1))),
            }
            method = method + "+f64polish"

    res["e_init_kj"] = e_init_kj
    res["e_min_kj"] = res["e_ev"] * EV_TO_KJ
    res["method"] = method
    return res


def finalize_and_save(cfile, op, rel, res, species_conv, Z_conv, N_conv, e_init_kj, total_steps,
                      niggli_used, prim_M, calc32, calc64, elapsed):
    cell_out = res["cell"]
    fracs_out = res["fracs"] % 1.0
    species_out = species_conv
    e_min_f32_kj = res["e_min_kj"]
    fmax_at = res["fmax_at"]
    fmax_fcf = res["fmax_fcf"]

    if prim_M is not None:
        exp = _transform_struct({"cell": cell_out, "fracs": fracs_out, "species": res["prim_species"]}, prim_M)
        cell_out = exp["cell"]
        fracs_out = exp["fracs"] % 1.0
        species_out = list(exp["species"])
        at32 = Atoms(symbols=species_out, scaled_positions=fracs_out, cell=cell_out, pbc=True)
        at32.calc = calc32
        e_min_f32_kj = float(at32.get_potential_energy()) * EV_TO_KJ
        e_init_kj = e_init_kj * (len(species_out) / len(res["prim_species"]))

    e_min_f64_kj = float("nan")
    if calc64 is not None:
        try:
            at64 = Atoms(symbols=species_out, scaled_positions=fracs_out, cell=cell_out, pbc=True)
            at64.calc = calc64
            e_min_f64_kj = float(at64.get_potential_energy()) * EV_TO_KJ
        except Exception:
            pass

    np.savez(
        cfile,
        path=op, rel_path=rel,
        cell=cell_out, fracs=fracs_out, species=np.array(species_out),
        Z=int(Z_conv), N=int(len(species_out)),
        e_init_kj=float(e_init_kj),
        e_min_kj=float(e_min_f32_kj),
        e_min_f64_kj=float(e_min_f64_kj),
        fmax_at=float(fmax_at), fmax_fcf=float(fmax_fcf),
        steps=int(total_steps), stage_steps=int(res["steps"]),
        status=str(res["status"]), method=str(res["method"]),
        niggli_used=bool(niggli_used),
        prim_used=bool(prim_M is not None),
        elapsed_s=float(elapsed),
    )


def build_surgical_list(bench_path: Path, data_dir: Path):
    d = json.loads(bench_path.read_text(encoding="utf-8"))
    pairs = d["pairs"]
    old_f = {}
    comp = {}
    for p in pairs:
        old_f[p["path_a"]] = p["energy"]["fmax_a"]; comp[p["path_a"]] = p["compound"]
        old_f[p["path_b"]] = p["energy"]["fmax_b"]; comp[p["path_b"]] = p["compound"]

    gt05 = {p for p, f in old_f.items() if f > 0.05}
    touch_gt05 = set()
    ref140_p = set()
    imp_touch = set()
    for p in pairs:
        a, b = p["path_a"], p["path_b"]
        is_ref = p["tier"] in ("cod_vt_same", "cod_poly_diff", "pv18_poly_diff", "pv18_dupe_audit", "x23_expt_vs_dft")
        if is_ref:
            ref140_p.add(a); ref140_p.add(b)
        if a in gt05 or b in gt05:
            touch_gt05.add(a); touch_gt05.add(b)
            if p["label"] == 1 or is_ref or near_distinct(p) or any(disagreements(p).values()):
                imp_touch.add(a); imp_touch.add(b)

    items = []
    for op in sorted(old_f):
        rel = op.removeprefix("work/PC-010855/")
        fp = data_dir / rel
        is_key001 = any(rel.endswith(s) for s in KEY_001_SUBSTRS)
        is_ix = (comp[op] == "bt_ix")
        if is_key001 or (op in ref140_p and op in touch_gt05):
            prio = 0
        elif (op in imp_touch) and not is_ix:
            prio = 1
        elif (op in touch_gt05) and not is_ix:
            prio = 2
        elif (op in touch_gt05) and is_ix:
            prio = 3
        elif op in ref140_p:
            prio = 4
        else:
            prio = 5
        # Within each priority, put gt05 first, balanced by file size
        sub = 0 if old_f[op] > 0.05 else 1
        items.append((prio, sub, fp.stat().st_size, op, rel, fp, old_f[op], is_key001, is_ix))

    items.sort()
    return items


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["surgical", "001"], required=True)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=2)
    ap.add_argument("--data_dir", type=Path, default=HERE / "data")
    ap.add_argument("--bench", type=Path, default=HERE / "benchmark_postgeom_cap60.json")
    ap.add_argument("--cache_005", type=Path, default=HERE / "cache_005")
    ap.add_argument("--cache_001", type=Path, default=HERE / "cache_001")
    ap.add_argument("--max_steps", type=int, default=350)
    ap.add_argument("--max_prio", type=int, default=4)
    ap.add_argument("--only_list", type=Path, default=None)
    args = ap.parse_args()

    args.cache_005.mkdir(parents=True, exist_ok=True)
    args.cache_001.mkdir(parents=True, exist_ok=True)

    calc32 = mace_off(model="small", device="cpu", default_dtype="float32")
    calc64 = mace_off(model="small", device="cpu", default_dtype="float64")

    all_items = build_surgical_list(args.bench, args.data_dir)
    if args.only_list is not None:
        wanted = set(json.loads(args.only_list.read_text(encoding="utf-8")))
        all_items = [x for x in all_items if x[3] in wanted]
    else:
        all_items = [x for x in all_items if x[0] <= args.max_prio]

    my_items = [x for idx, x in enumerate(all_items) if idx % args.nshards == args.shard]
    print(f"[stage={args.stage} sh={args.shard}/{args.nshards}] {len(my_items)}/{len(all_items)} items", flush=True)

    t_start = time.time()
    n_new = 0

    for idx, (prio, sub, sz, op, rel, fp, old_fmax, is_key001, is_ix) in enumerate(my_items):
        h = path_hash(op)
        c005 = args.cache_005 / f"{h}.npz"
        c001 = args.cache_001 / f"{h}.npz"

        if not c005.exists():
            t0 = time.time()
            s = parse_structure(str(fp))
            Z_conv = int(s["Z"])
            N_conv = len(s["species"])
            species_conv = list(s["species"])
            cell0, fracs0, species0 = s["cell"], s["fracs"], species_conv
            prim_M = None
            prim_info = try_primitive(cell0, fracs0, species0)
            if prim_info is not None:
                cell0, fracs0, species0, prim_M = prim_info

            _, _, _, al, be, ga, _ = cell_params(cell0)
            niggli_used = False
            if min(al, be, ga) < 55.0 or max(al, be, ga) > 125.0:
                _, P = niggli_cell(cell0)
                st_n = _transform_struct({"cell": cell0, "fracs": fracs0, "species": species0}, P)
                cell0, fracs0 = st_n["cell"], st_n["fracs"]
                if prim_M is not None:
                    prim_M = np.rint(prim_M @ np.linalg.inv(P)).astype(int)
                niggli_used = True

            res = relax_with_fallbacks(calc32, cell0, species0, fracs0, target=0.05,
                                       max_steps=args.max_steps, stage="005", is_ix=is_ix)
            if prim_M is not None:
                res["prim_species"] = species0
            elapsed = time.time() - t0
            finalize_and_save(c005, op, rel, res, species_conv, Z_conv, N_conv,
                              res["e_init_kj"], res["steps"], niggli_used, prim_M,
                              calc32, calc64, elapsed)
            n_new += 1
            if n_new % 5 == 0 or res["status"] != "converged" or prio in (0, 3):
                print(
                    f"  [005 p={prio} sh={args.shard}] {idx+1:3d}/{len(my_items)} "
                    f"({(time.time()-t_start)/60:.1f}m) N={N_conv:3d}({'P'+str(len(species0)) if prim_M is not None else 'F'}) "
                    f"st={res['steps']:3d} t={elapsed:5.1f}s f=({res['fmax_at']:.4f},{res['fmax_fcf']:.4f}) "
                    f"[{res['status']}/{res['method']}] {rel}",
                    flush=True,
                )

        need_001 = (args.stage == "001") or (args.stage == "surgical" and is_key001)
        if need_001 and not c001.exists() and c005.exists():
            t0 = time.time()
            z = np.load(c005, allow_pickle=False)
            cell0 = z["cell"]; fracs0 = z["fracs"]
            species_conv = [str(x) for x in z["species"]]
            Z_conv = int(z["Z"]); N_conv = int(z["N"])
            prev_steps = int(z["steps"]); e_init_orig = float(z["e_init_kj"])
            niggli_used = bool(z["niggli_used"])

            species0 = species_conv; prim_M = None
            prim_info = try_primitive(cell0, fracs0, species0)
            if prim_info is not None:
                cell0, fracs0, species0, prim_M = prim_info

            res = relax_with_fallbacks(calc32, cell0, species0, fracs0, target=0.01,
                                       max_steps=args.max_steps, stage="001", calc64=calc64, is_ix=is_ix)
            if prim_M is not None:
                res["prim_species"] = species0
            elapsed = time.time() - t0
            finalize_and_save(c001, op, rel, res, species_conv, Z_conv, N_conv,
                              e_init_orig, prev_steps + res["steps"], niggli_used, prim_M,
                              calc32, calc64, elapsed)
            print(
                f"  [001 p={prio} sh={args.shard}] {idx+1:3d}/{len(my_items)} "
                f"({(time.time()-t_start)/60:.1f}m) N={N_conv:3d} st=+{res['steps']:3d}({prev_steps+res['steps']:3d}) "
                f"t={elapsed:5.1f}s f=({res['fmax_at']:.4f},{res['fmax_fcf']:.4f}) "
                f"[{res['status']}/{res['method']}] {rel}",
                flush=True,
            )

    print(f"[DONE stage={args.stage} sh={args.shard}] elapsed={(time.time()-t_start)/60:.2f}m (new005={n_new})", flush=True)


if __name__ == "__main__":
    main()
