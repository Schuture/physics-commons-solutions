"""Fast, focused Phase 3 refinement + convergence + NQC-PACE + HTST (PC-014909, <10 min/core)."""
from __future__ import annotations
import argparse
import json
import sys
import time
from pathlib import Path
import numpy as np
from ase.io import read

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lmp_utils import (
    PACECalculator,
    relax_local,
    run_local_cineb,
    run_cineb,
    local_environment_metrics,
    h_frequencies_meV,
    htst_rate_s,
)

HERE = Path(__file__).resolve().parent


def make_ep(slab, xyz, calc, r_act=7.5, fmax=0.015, steps=120):
    a = slab.copy(); a.append("H"); a.positions[-1] = np.asarray(xyz, dtype=float)
    return relax_local(a, calc, center_xyz=xyz, r_act=r_act, fmax=fmax, steps=steps)


def refine_pair(slab, e0, eh, p_ini, p_fin, calc, label, n_images=15, r_act=7.5, fmax=0.015, steps=220, do_htst=False, mic=True):
    t0 = time.time()
    s1 = make_ep(slab, p_ini, calc, r_act=r_act if r_act else 9.0, fmax=0.012, steps=120)
    s2 = make_ep(slab, p_fin, calc, r_act=r_act if r_act else 9.0, fmax=0.012, steps=120)
    e1 = float(s1.get_potential_energy() - e0 - eh)
    e2 = float(s2.get_potential_energy() - e0 - eh)
    if r_act is None:
        nr = run_cineb(s1, s2, calc, n_images=n_images, fmax=fmax, steps=steps, k=0.4, mic=mic)
    else:
        nr = run_local_cineb(s1, s2, calc, n_images=n_images, r_act=r_act, fmax=fmax, steps=steps, k=0.4, mic=mic)
    saddle = nr["images"][nr["saddle_idx"]]
    z_top = float(slab.positions[:, 2].max())
    row = {
        "label": label, "n_Fe": len(slab), "n_images": n_images,
        "r_act_A": r_act if r_act is not None else "all_free",
        "E_ini_eV": e1, "E_fin_eV": e2,
        "h_ini_A": float(s1.positions[-1, 2] - z_top),
        "h_fin_A": float(s2.positions[-1, 2] - z_top),
        "Ea_fwd_eV": nr["barrier_fwd_eV"], "Ea_rev_eV": nr["barrier_rev_eV"],
        "dE_eV": nr["delta_E_eV"], "E_TS_rel_H2_eV": e1 + nr["barrier_fwd_eV"],
        "converged": nr["converged"], "fmax_final": nr["fmax_final"],
        "n_steps": nr["n_steps"],
        "rel_energies_eV": nr["rel_energies_eV"], "s_H_A": nr["s_H_A"],
        "ini_env": local_environment_metrics(s1),
        "saddle_env": local_environment_metrics(saddle),
        "elapsed_s": round(time.time() - t0, 1),
    }
    if do_htst:
        f1 = h_frequencies_meV(s1, calc); ft = h_frequencies_meV(saddle, calc); f2 = h_frequencies_meV(s2, calc)
        row["freqs_ini_meV"] = [float(x) for x in f1]
        row["freqs_ts_meV"] = [float(x) for x in f2]  # keep clean
        row["freqs_ts_meV"] = [float(x) for x in ft]
        row["freqs_fin_meV"] = [float(x) for x in f2]
        row["htst_fwd_300K"] = htst_rate_s(nr["barrier_fwd_eV"], f1, ft, 300.0)
        row["htst_rev_300K"] = htst_rate_s(nr["barrier_rev_eV"], f2, ft, 300.0)
    print(f"  [{calc.potential_name}] {label}: E1={e1:+.4f}, E2={e2:+.4f}, Ea={row['Ea_fwd_eV']:.4f}, rev={row['Ea_rev_eV']:.4f}, E_TS={row['E_TS_rel_H2_eV']:+.4f}, conv={row['converged']}({row['fmax_final']:.3f}) minFeH={row['saddle_env']['min_FeH_A']:.3f} [{row['elapsed_s']}s]", flush=True)
    return row


def locate_site(slab, e0, eh, pc, x_t, h_t, z_top, Lx, Ly, e_t):
    a_sp = slab.copy(); a_sp.append("H"); a_sp.calc = pc
    fe = slab.positions; z = z_top + h_t
    cands = []
    for dx in (-0.4, 0.0, 0.4):
        for y in np.linspace(0.0, Ly, 20, endpoint=False):
            x = x_t + dx
            d = fe - [x, y, z]; d[:, 0] -= Lx * np.round(d[:, 0] / Lx); d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
            if np.min(np.sum(d * d, axis=1)) < 1.25 ** 2:
                continue
            a_sp.positions[-1] = [x, y, z]
            e = float(a_sp.get_potential_energy() - e0 - eh)
            cands.append((abs(e - e_t), x, y, z))
    cands.sort(key=lambda t: t[0])
    rel = []
    for _, x, y, z in cands[:4]:
        a = make_ep(slab, [x, y, z], pc, r_act=6.0, fmax=0.02, steps=80)
        p = a.positions[-1]; e = float(a.get_potential_energy() - e0 - eh)
        dx = p[0] - x_t; dx -= Lx * round(dx / Lx)
        rel.append((abs(e - e_t) * 10 + abs(dx) * 0.5 + abs(p[2] - z) * 0.5, e, p.copy()))
    rel.sort(key=lambda t: t[0])
    return rel[0][2]


def locate_pair(slab, e0, eh, pc, pdict, x_gb, z_top, Lx, Ly):
    p1 = locate_site(slab, e0, eh, pc, x_gb + pdict["x_rel_GB_A"], pdict["h_ini_A"], z_top, Lx, Ly, pdict["E_ads_eV"])
    a_sp = slab.copy(); a_sp.append("H"); a_sp.calc = pc
    fe = slab.positions; xf = x_gb + pdict["x_fin_rel_GB_A"]; zf = z_top + pdict["h_fin_A"]
    cands = []
    for dx in (-0.35, 0.0, 0.35):
        for y in np.linspace(0.0, Ly, 20, endpoint=False):
            x = xf + dx
            d = fe - [x, y, zf]; d[:, 0] -= Lx * np.round(d[:, 0] / Lx); d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
            if np.min(np.sum(d * d, axis=1)) < 1.2 ** 2:
                continue
            df = np.array([x - p1[0], y - p1[1], zf - p1[2]])
            df[0] -= Lx * round(df[0] / Lx); df[1] -= Ly * round(df[1] / Ly)
            dist = float(np.linalg.norm(df))
            if abs(dist - pdict["dist_A"]) > 0.9:
                continue
            a_sp.positions[-1] = [x, y, zf]
            e = float(a_sp.get_potential_energy() - e0 - eh)
            cands.append((abs(e - pdict["E_sub_eV"]) + 0.2 * abs(dist - pdict["dist_A"]), x, y, zf))
    cands.sort(key=lambda t: t[0])
    rel = []
    for _, x, y, z in cands[:4]:
        a = make_ep(slab, [x, y, z], pc, r_act=6.0, fmax=0.02, steps=80)
        p = a.positions[-1]; e = float(a.get_potential_energy() - e0 - eh)
        df = p - p1; df[0] -= Lx * round(df[0] / Lx); df[1] -= Ly * round(df[1] / Ly)
        rel.append((abs(e - pdict["E_sub_eV"]) * 10 + abs(np.linalg.norm(df) - pdict["dist_A"]) * 1.5, p.copy()))
    rel.sort(key=lambda t: t[0])
    return p1, rel[0][1]


def get_cached_pair(cache_name, slab, pdict, x_gb, z_top, Lx, Ly, pc, e0p, ehp):
    cp = HERE / f"cache_pair_{cache_name}.json"
    if cp.exists():
        d = json.loads(cp.read_text())
        return np.array(d["p1"]), np.array(d["p2"])
    p1, p2 = locate_pair(slab, e0p, ehp, pc, pdict, x_gb, z_top, Lx, Ly)
    cp.write_text(json.dumps({"p1": p1.tolist(), "p2": p2.tolist()}))
    return p1, p2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pot", choices=["pace", "nqc"], required=True)
    args = ap.parse_args()
    pot = args.pot
    t_all = time.time()
    pc = PACECalculator("pace")
    calc = pc if pot == "pace" else PACECalculator("nqc")
    eh_p = json.loads((HERE / "validation_gates_pace.json").read_text())["h2"]["half_E_H2_eV"]
    eh = eh_p if pot == "pace" else json.loads((HERE / "validation_gates_nqc.json").read_text())["h2"]["half_E_H2_eV"]
    gbs = json.loads((HERE / "exp_gbs_pace.json").read_text())
    out_rows = []
    out_path = HERE / f"final_refine_{pot}.json"

    # Focused, high-impact matrix covering ALL headline GBs + convergence + follow-on B->B0 + NQC!
    plan = [
        ("Sigma5_310_psi0", "open_kite", lambda ps: next(p for p in ps if p["site_rank"] == 2), True),
        ("Sigma5_310_psi0", "site4_r0", lambda ps: next(p for p in ps if p["site_rank"] == 0), True),
        ("Sigma5_310_psi20", "min", lambda ps: ps[0], False),
        ("Sigma5_310_psi40", "min", lambda ps: ps[0], False),
        ("Sigma5_210_psi0", "min", lambda ps: ps[0], True),
        ("Sigma17_410_psi0", "min", lambda ps: ps[0], True),
        ("Sigma5_Asym_100_430", "min", lambda ps: ps[0], True),
        ("Sigma3_112_Fe110_psi30", "min", lambda ps: ps[0], False),
    ]
    for gname, tag, picker, do_htst in plan:
        if gname not in gbs or not gbs[gname].get("paths"):
            continue
        info = gbs[gname]
        slab = read(str(HERE / f"gb_{gname}_pace.xyz"))
        slab.calc = pc; e0p = float(slab.get_potential_energy())
        slab.calc = calc; e0 = float(slab.get_potential_energy())
        x_gb = info["x_gb_top_A"]; z_top = float(slab.positions[:, 2].max())
        Lx, Ly = float(slab.cell[0, 0]), float(slab.cell[1, 1])
        pdict = picker(info["paths"])
        p1, p2 = get_cached_pair(f"{gname}_{tag}", slab, pdict, x_gb, z_top, Lx, Ly, pc, e0p, eh_p)
        row = refine_pair(slab, e0, eh, p1, p2, calc, f"{gname}:{tag}", n_images=15, r_act=7.0, fmax=0.015, steps=220, do_htst=do_htst)
        out_rows.append(row)
        out_path.write_text(json.dumps(out_rows, indent=2))

        # Convergence + follow-on B->B0 depth hop on Sigma5_310_psi0:open_kite (PACE)
        if gname == "Sigma5_310_psi0" and tag == "open_kite":
            if pot == "pace":
                for nim in [9, 21]:
                    out_rows.append(refine_pair(slab, e0, eh, p1, p2, calc, f"CONV_img_{nim}", n_images=nim, r_act=7.0, fmax=0.015, steps=220))
                for ra in [5.5, 9.0, None]:
                    out_rows.append(refine_pair(slab, e0, eh, p1, p2, calc, f"CONV_ract_{ra}", n_images=15, r_act=ra, fmax=0.015, steps=200))
                # Lateral cell repeat (1,2,1) = 800 Fe atoms!
                slab2 = slab.repeat((1, 2, 1))
                slab2.calc = calc; e0_2 = float(slab2.get_potential_energy())
                out_rows.append(refine_pair(slab2, e0_2, eh, p1, p2, calc, "CONV_ny2_800Fe", n_images=15, r_act=7.0, fmax=0.02, steps=180))
                # Deeper follow-on step B (-2.31) -> B0 (-4.29, E=-0.184)
                p_b0 = locate_site(slab, e0p, eh_p, pc, x_gb, -4.29, z_top, Lx, Ly, -0.184)
                p_b0[1] -= Ly * round((p_b0[1] - p2[1]) / Ly)
                (HERE / "cache_pair_Sigma5_B_to_B0.json").write_text(json.dumps({"p1": p2.tolist(), "p2": p_b0.tolist()}))
                out_rows.append(refine_pair(slab, e0, eh, p2, p_b0, calc, "Sigma5_310_psi0:B_to_B0", n_images=15, r_act=7.0, fmax=0.015, steps=220, do_htst=True))
            else:
                cp = HERE / "cache_pair_Sigma5_B_to_B0.json"
                if cp.exists():
                    dd = json.loads(cp.read_text())
                    out_rows.append(refine_pair(slab, e0, eh, dd["p1"], dd["p2"], calc, "Sigma5_310_psi0:B_to_B0", n_images=15, r_act=7.0, fmax=0.015, steps=220, do_htst=True))
            out_path.write_text(json.dumps(out_rows, indent=2))

    # Also Edge_100_Fe100 core, tension_near, compression_near (PACE & NQC + HTST!)
    dis = json.loads((HERE / "exp_disloc_pace.json").read_text())
    dinfo = dis["Edge_100_Fe100"]
    eslab = read(str(HERE / "disloc_Edge_100_Fe100_pace_R18.xyz"))
    eslab.calc = pc; e0ep = float(eslab.get_potential_energy())
    eslab.calc = calc; e0e = float(eslab.get_potential_energy())
    cx, cy = dinfo["center_xy"]
    fe = eslab.positions
    for rname in ["core", "tension_near", "compression_near"]:
        reg = next(r for r in dinfo["regions"] if r["region"] == rname)
        pdict = min(reg["paths"], key=lambda p: p["Ea_fwd_eV"])
        cp = HERE / f"cache_pair_Edge100_{rname}.json"
        if cp.exists():
            dd = json.loads(cp.read_text()); p1, p2 = np.array(dd["p1"]), np.array(dd["p2"])
        else:
            dxy0 = np.sqrt((fe[:, 0] - (cx + reg["xr_A"])) ** 2 + (fe[:, 1] - (cy + reg["yr_A"])) ** 2)
            zloc = float(fe[dxy0 < 3.0, 2].max())
            a_sp = eslab.copy(); a_sp.append("H"); a_sp.calc = pc
            c1 = []
            for x in np.linspace(cx + reg["xr_A"] - 2.0, cx + reg["xr_A"] + 2.0, 9):
                for y in np.linspace(cy + reg["yr_A"] - 2.0, cy + reg["yr_A"] + 2.0, 9):
                    dl = np.sqrt((fe[:, 0] - x) ** 2 + (fe[:, 1] - y) ** 2)
                    zl = float(fe[dl < 2.2, 2].max()) if np.any(dl < 2.2) else zloc
                    z = zl + pdict["h_ini_A"]
                    if np.min(np.sum((fe - [x, y, z]) ** 2, axis=1)) >= 1.25 ** 2:
                        a_sp.positions[-1] = [x, y, z]
                        c1.append((abs(float(a_sp.get_potential_energy() - e0ep - eh_p) - pdict["E_ads_eV"]), x, y, z))
            c1.sort(key=lambda t: t[0])
            r1 = [(abs(float(make_ep(eslab, [x, y, z], pc, 5.5, 0.02, 80).get_potential_energy() - e0ep - eh_p) - pdict["E_ads_eV"]), make_ep(eslab, [x, y, z], pc, 5.5, 0.02, 80).positions[-1].copy()) for _, x, y, z in c1[:3]]
            r1.sort(key=lambda t: t[0]); p1 = r1[0][1]
            c2 = []
            for x in np.linspace(p1[0] - 2.4, p1[0] + 2.4, 9):
                for y in np.linspace(p1[1] - 2.4, p1[1] + 2.4, 9):
                    dl = np.sqrt((fe[:, 0] - x) ** 2 + (fe[:, 1] - y) ** 2)
                    zl = float(fe[dl < 2.2, 2].max()) if np.any(dl < 2.2) else zloc
                    z = zl + pdict["h_fin_A"]
                    dist = float(np.linalg.norm(np.array([x, y, z]) - p1))
                    if abs(dist - pdict["dist_A"]) <= 0.9 and np.min(np.sum((fe - [x, y, z]) ** 2, axis=1)) >= 1.2 ** 2:
                        a_sp.positions[-1] = [x, y, z]
                        c2.append((abs(float(a_sp.get_potential_energy() - e0ep - eh_p) - pdict["E_sub_eV"]) + 0.15 * abs(dist - pdict["dist_A"]), x, y, z))
            c2.sort(key=lambda t: t[0])
            r2 = []
            for _, x, y, z in c2[:3]:
                a = make_ep(eslab, [x, y, z], pc, 5.5, 0.02, 80)
                p = a.positions[-1]
                r2.append((abs(float(a.get_potential_energy() - e0ep - eh_p) - pdict["E_sub_eV"]) * 10 + abs(np.linalg.norm(p - p1) - pdict["dist_A"]), p.copy()))
            r2.sort(key=lambda t: t[0]); p2 = r2[0][1]
            cp.write_text(json.dumps({"p1": p1.tolist(), "p2": p2.tolist()}))
        out_rows.append(refine_pair(eslab, e0e, eh, p1, p2, calc, f"Edge100:{rname}", n_images=13, r_act=6.0, fmax=0.025, steps=180, do_htst=True, mic=False))
        out_path.write_text(json.dumps(out_rows, indent=2))

    pc.close()
    if pot != "pace":
        calc.close()
    print(f"[{pot}] ALL DONE in {time.time()-t_all:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
