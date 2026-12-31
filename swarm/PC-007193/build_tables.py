#!/usr/bin/env python3
"""Parse raw solver outputs into compact summary CSV/JSON files in data/."""
import csv
import json
import math
import os
import re
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
TMP = os.environ.get("WORK", os.path.normpath(os.path.join(ROOT, "..", ".tmp")))
DATA = os.path.join(ROOT, "data")
os.makedirs(DATA, exist_ok=True)


def load_jsonl_lines(path):
    rows = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s.startswith("{") and s.endswith("}"):
                rows.append(json.loads(s))
    return rows


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def main():
    # 1. Cylindrical R-scaling: bc_had=2 vs bc_had=1 (kappa_H=0.001, w=1.0, gs=1.5)
    bc2 = load_jsonl_lines(os.path.join(TMP, "cyl_R_bc2.jsonl"))
    bc1 = load_jsonl_lines(os.path.join(TMP, "cyl_R_bc1.jsonl"))
    r_rows = []
    for i, (r2, r1) in enumerate(zip(bc2, bc1)):
        row = {
            "R": r2["R"], "Nr": r2["Nr"], "Nz": r2["Nz"],
            "dE_bc2": r2["dE"], "dEg_bc2": r2["dE_gauge"],
            "dEk_bc2": r2["dE_kin"], "dEp_bc2": r2["dE_pot"],
            "phi8_top_bc2": r2["phi8_top"], "gnorm_bc2": r2["gnorm"],
            "dE_bc1": r1["dE"], "dEg_bc1": r1["dE_gauge"],
            "dEk_bc1": r1["dE_kin"], "dEp_bc1": r1["dE_pot"],
            "phi8_bot_bc1": r1["phi8_bot"], "phiM_sheet_bc1": r1["phiM_sheet"],
            "gnorm_bc1": r1["gnorm"],
            "diff_dE": r2["dE"] - r1["dE"],
            "diff_dEg": r2["dE_gauge"] - r1["dE_gauge"],
            "diff_dEk": r2["dE_kin"] - r1["dE_kin"],
            "diff_dEp": r2["dE_pot"] - r1["dE_pot"],
        }
        if i > 0:
            dln = math.log(r2["R"] / bc2[i - 1]["R"])
            row["slope_diff_dE"] = (row["diff_dE"] - r_rows[-1]["diff_dE"]) / dln
            row["slope_diff_dEg"] = (row["diff_dEg"] - r_rows[-1]["diff_dEg"]) / dln
            row["slope_dE_bc2"] = (row["dE_bc2"] - r_rows[-1]["dE_bc2"]) / dln
            row["slope_dE_bc1"] = (row["dE_bc1"] - r_rows[-1]["dE_bc1"]) / dln
        else:
            row["slope_diff_dE"] = ""
            row["slope_diff_dEg"] = ""
            row["slope_dE_bc2"] = ""
            row["slope_dE_bc1"] = ""
        r_rows.append(row)
    write_csv(os.path.join(DATA, "cyl_R_scaling.csv"), r_rows)

    # 2. Cylindrical suites (convergence, w-scan, gs-scan, kappa_H-scan, SU(3)_F+EM)
    cyl_sections = {}
    cur = None
    with open(os.path.join(TMP, "cyl_suites.log")) as f:
        for line in f:
            s = line.strip()
            if s.startswith("==="):
                cur = s.strip("= ").strip()
                cyl_sections[cur] = []
            elif s.startswith("{") and cur is not None:
                cyl_sections[cur].append(json.loads(s))
    all_cyl_suites = []
    for sec, rows in cyl_sections.items():
        short = sec.split("(")[0].strip()
        for r in rows:
            all_cyl_suites.append({"suite": short, **r})
    write_csv(os.path.join(DATA, "cyl_suites.csv"), all_cyl_suites)

    # 3. Proton + EM & w=0.1 sharp check (from cyl_w01_proton.log + cyl_extra.log)
    w01_p_log = os.path.join(TMP, "cyl_w01_proton.log")
    p_rows = []
    w01_rows = []
    if os.path.exists(w01_p_log):
        for r in load_jsonl_lines(w01_p_log):
            if r["w"] == 0.1:
                w01_rows.append(r)
            else:
                p_rows.append({"suite": "proton_e06_w05", **r})
    for r in load_jsonl_lines(os.path.join(TMP, "cyl_extra.log")):
        p_rows.append({"suite": "cyl_extra", **r})
    write_csv(os.path.join(DATA, "cyl_w01_sharp.csv"), w01_rows)
    write_csv(os.path.join(DATA, "cyl_proton_em.csv"), p_rows)

    w01_129_path = os.path.join(TMP, "cyl_w01_Nz129.jsonl")
    if os.path.exists(w01_129_path):
        by_R = {}
        for r in load_jsonl_lines(w01_129_path):
            by_R.setdefault(r["R"], {})[r["bc_had"]] = r
        w01_diff_rows = []
        for i, R in enumerate(sorted(by_R)):
            if 2 not in by_R[R] or 1 not in by_R[R]:
                continue
            r2, r1 = by_R[R][2], by_R[R][1]
            row = {
                "R": r2["R"], "Nr": r2["Nr"], "Nz": r2["Nz"], "w": r2["w"],
                "dE_bc2": r2["dE"], "dEg_bc2": r2["dE_gauge"], "dEk_bc2": r2["dE_kin"], "dEp_bc2": r2["dE_pot"],
                "gnorm_bc2": r2["gnorm"],
                "dE_bc1": r1["dE"], "dEg_bc1": r1["dE_gauge"], "dEk_bc1": r1["dE_kin"], "dEp_bc1": r1["dE_pot"],
                "phi8_bot_bc1": r1["phi8_bot"], "gnorm_bc1": r1["gnorm"],
                "diff_dE": r2["dE"] - r1["dE"], "diff_dEg": r2["dE_gauge"] - r1["dE_gauge"],
                "diff_dEk": r2["dE_kin"] - r1["dE_kin"], "diff_dEp": r2["dE_pot"] - r1["dE_pot"],
            }
            if w01_diff_rows:
                dln = math.log(r2["R"] / w01_diff_rows[-1]["R"])
                row["slope_diff_dE"] = (row["diff_dE"] - w01_diff_rows[-1]["diff_dE"]) / dln
                row["slope_diff_dEg"] = (row["diff_dEg"] - w01_diff_rows[-1]["diff_dEg"]) / dln
                row["slope_dE_bc2"] = (row["dE_bc2"] - w01_diff_rows[-1]["dE_bc2"]) / dln
                row["slope_dE_bc1"] = (row["dE_bc1"] - w01_diff_rows[-1]["dE_bc1"]) / dln
            else:
                row["slope_diff_dE"] = row["slope_diff_dEg"] = row["slope_dE_bc2"] = row["slope_dE_bc1"] = ""
            w01_diff_rows.append(row)
        write_csv(os.path.join(DATA, "cyl_w01_Nz129_diff.csv"), w01_diff_rows)

    kap_path = os.path.join(TMP, "cyl_kappa_gl.jsonl")
    if os.path.exists(kap_path):
        by_gR = {}
        for r in load_jsonl_lines(kap_path):
            by_gR.setdefault(r["gs"], {}).setdefault(r["R"], {})[r["bc_had"]] = r
        kap_rows = []
        for gs_val in sorted(by_gR, reverse=True):
            prev = None
            for R in sorted(by_gR[gs_val]):
                if 2 not in by_gR[gs_val][R] or 1 not in by_gR[gs_val][R]:
                    continue
                r2, r1 = by_gR[gs_val][R][2], by_gR[gs_val][R][1]
                dE, dEg = r2["dE"] - r1["dE"], r2["dE_gauge"] - r1["dE_gauge"]
                sd = (dE - prev[1]) / math.log(R / prev[0]) if prev else ""
                sg = (dEg - prev[2]) / math.log(R / prev[0]) if prev else ""
                kap_rows.append({
                    "gs": gs_val, "R": R, "Nr": r2["Nr"], "Nz": r2["Nz"], "Lz": r2["Lz"], "w": r2["w"],
                    "dE_bc2": r2["dE"], "dEg_bc2": r2["dE_gauge"], "gnorm_bc2": r2["gnorm"],
                    "dE_bc1": r1["dE"], "dEg_bc1": r1["dE_gauge"], "gnorm_bc1": r1["gnorm"],
                    "diff_dE": dE, "diff_dEg": dEg, "diff_dEk": r2["dE_kin"] - r1["dE_kin"],
                    "diff_dEp": r2["dE_pot"] - r1["dE_pot"], "slope_diff_dE": sd, "slope_diff_dEg": sg,
                })
                prev = (R, dE, dEg)
        write_csv(os.path.join(DATA, "cyl_kappa_gl_check.csv"), kap_rows)

    p20_path = os.path.join(TMP, "cyl_proton_20k.jsonl")
    if os.path.exists(p20_path):
        by_R = {}
        for r in load_jsonl_lines(p20_path):
            by_R.setdefault(r["R"], {})[r["np"]] = r
        p20_rows = []
        for R in sorted(by_R):
            if -2 not in by_R[R] or 2 not in by_R[R]:
                continue
            ra, rb = by_R[R][-2], by_R[R][2]
            diff = rb["dE"] - ra["dE"]
            sl = (diff - p20_rows[-1]["diff_P2b_minus_P2a"]) / math.log(R / p20_rows[-1]["R"]) if p20_rows else ""
            p20_rows.append({
                "R": R, "Nr": ra["Nr"], "Nz": ra["Nz"], "w": ra["w"], "iters": ra["iters"],
                "dE_P2a": ra["dE"], "phiM_sheet_P2a": ra["phiM_sheet"], "gnorm_P2a": ra["gnorm"],
                "dE_P2b": rb["dE"], "phiM_sheet_P2b": rb["phiM_sheet"], "gnorm_P2b": rb["gnorm"],
                "diff_P2b_minus_P2a": diff, "slope_P2b_minus_P2a": sl,
            })
        write_csv(os.path.join(DATA, "cyl_proton_20k.csv"), p20_rows)

    traj_path = os.path.join(TMP, "gl3d_unzip_traj.jsonl")
    if os.path.exists(traj_path):
        tkeys = ["iters", "E", "Eg", "Ek", "Ep", "Eg_iface", "abs_Bz8_iface", "abs_Br8_iface",
                 "r1_mid", "r1_z15", "r1_z35", "r1_ztop", "max_divB", "gnorm"]
        write_csv(os.path.join(DATA, "gl3d_unzip_trajectory.csv"),
                  [{k: d[k] for k in tkeys} for d in load_jsonl_lines(traj_path)])

    # 4. 3D Cartan suites + prior waist/gs/bc logs + tight bc_had=1 polish
    g3_rows = []
    def add_section_file(path, tag_prefix=""):
        if not os.path.exists(path):
            return
        cur_sec = tag_prefix
        with open(path) as f:
            for line in f:
                s = line.strip()
                if s.startswith("==="):
                    cur_sec = s.strip("= ").strip()
                elif s.startswith("{") and s.endswith("}"):
                    d = json.loads(s)
                    if "ic" in d:
                        g3_rows.append({"suite": cur_sec, **d})

    add_section_file(os.path.join(TMP, "gl3d_suites.log"))
    add_section_file(os.path.join(TMP, "gl3d_waist1.log"))
    add_section_file(os.path.join(TMP, "gl3d_waist2_bc.log"))
    add_section_file(os.path.join(TMP, "gl3d_gs_scan.log"))
    add_section_file(os.path.join(TMP, "gl3d_pin3_29_bc2.log"))
    add_section_file(os.path.join(TMP, "polish_gl3d.log"))
    add_section_file(os.path.join(TMP, "gl3d_released.jsonl"), "gl_3d RELEASED BOOJUM (pin_waist=0)")

    # Separate SU(3) rows from Cartan rows
    cartan_rows = [r for r in g3_rows if "su3" not in r["suite"].lower()]
    su3_rows = [r for r in g3_rows if "su3" in r["suite"].lower()]
    # Deduplicate any accidental overlap? Keep suite tags cleanly
    write_csv(os.path.join(DATA, "gl3d_summary.csv"), cartan_rows)

    grad_checks = {}
    polish = os.path.join(TMP, "polish_gl3d.log")
    if os.path.exists(polish):
        with open(polish) as f:
            for line in f:
                if "GRAD_CHECK" in line:
                    grad_checks["gl_3d" if "SU3" not in line else "gl_3d_su3"] = line.strip()

    with open(os.path.join(DATA, "su3_check.json"), "w") as f:
        json.dump({"grad_checks": grad_checks, "runs": su3_rows}, f, indent=2)

    # 5. Proton P1 axial/radial flux-balance summary from proton_P1_fields.csv
    def load_field_csv(path):
        with open(path) as f:
            rdr = csv.DictReader(f)
            cols = {k: [] for k in rdr.fieldnames}
            for row in rdr:
                for k, v in row.items():
                    cols[k].append(float(v))
        rs = sorted(set(cols["r"]))
        zs = sorted(set(cols["z"]))
        return np.array(rs), np.array(zs), {k: np.array(v).reshape(len(zs), len(rs)) for k, v in cols.items()}

    rs, zs, P1 = load_field_csv(os.path.join(TMP, "proton_P1_fields.csv"))
    gs, e = 1.5, 0.6
    gM = math.hypot(e, math.sqrt(3.0) / 2.0 * gs)
    cQ = (math.sqrt(3.0) / 2.0 * gs) / gM
    sQ = e / gM
    vPhi = 0.5080005094
    lamM = 1.0 / (gM * math.sqrt(4.0 / 3.0) * vPhi)
    lamP = 1.0 / (math.sqrt(8.0) * e * 1.0)
    PhiMp = -math.pi / gM
    PhiTp = -(math.pi / e) * cQ
    BMr = cQ * P1["Br8"] + sQ * P1["Brem"]
    BMz = cQ * P1["Bz8"] + sQ * P1["Bzem"]
    BTr = -sQ * P1["Br8"] + cQ * P1["Brem"]
    BTz = -sQ * P1["Bz8"] + cQ * P1["Bzem"]
    iz0 = int(np.searchsorted(zs, 0.0))
    flux_rows = []
    for ir in [16, 32, 48, 55]:
        r = float(rs[ir])
        fM_pos = float(2 * math.pi * r * np.trapezoid(BMr[iz0:, ir], zs[iz0:]))
        fM_neg = float(2 * math.pi * r * np.trapezoid(BMr[:iz0 + 1, ir], zs[:iz0 + 1]))
        fM_bot = float(2 * math.pi * np.trapezoid(rs[:ir + 1] * BMz[0, :ir + 1], rs[:ir + 1]))
        fT_pos = float(2 * math.pi * r * np.trapezoid(BTr[iz0:, ir], zs[iz0:]))
        fT_neg = float(2 * math.pi * r * np.trapezoid(BTr[:iz0 + 1, ir], zs[:iz0 + 1]))
        fT_top = float(2 * math.pi * np.trapezoid(rs[:ir + 1] * BTz[-1, :ir + 1], rs[:ir + 1]))
        fT_bot = float(2 * math.pi * np.trapezoid(rs[:ir + 1] * BTz[0, :ir + 1], rs[:ir + 1]))
        flux_rows.append({
            "r": r, "fM_zpos": fM_pos, "fM_zneg": fM_neg, "fM_bot": fM_bot,
            "fM_balance": fM_pos + fM_neg - fM_bot,
            "fT_zpos": fT_pos, "fT_zneg": fT_neg, "fT_top": fT_top, "fT_bot": fT_bot,
            "fT_balance": fT_pos + fT_neg + fT_top - fT_bot,
        })
    write_csv(os.path.join(DATA, "proton_P1_flux_balance.csv"), flux_rows)

    # Fit lam_M and compute median relative error vs exact closed-form London/Maxwell
    iz_fit = (zs >= 1.5) & (zs <= 6.0)
    ir_10 = int(np.argmin(np.abs(rs - 10.0)))
    slope, _ = np.polyfit(zs[iz_fit], np.log(np.abs(BMr[iz_fit, ir_10])), 1)
    lam_fit = float(-1.0 / slope)
    errs_BrM, errs_BM, errs_BT = [], [], []
    for iz, z in enumerate(zs):
        if z < 2.0 or z > 12.0:
            continue
        for ir, r in enumerate(rs):
            if r < 6.0 or r > 14.0:
                continue
            R = math.hypot(r, z)
            BrM_ex = (PhiMp / (2 * math.pi * r)) * (
                math.exp(-z / lamM) / lamM
                + (1.0 - (z * z / (R * R)) * (1 + R / lamM)) * math.exp(-R / lamM) / R
            )
            BzM_ex = (PhiMp / (2 * math.pi)) * (z / R ** 3) * (1 + R / lamM) * math.exp(-R / lamM)
            BrT_ex = (PhiTp / (2 * math.pi)) * r / (R ** 3)
            BzT_ex = (PhiTp / (2 * math.pi)) * z / (R ** 3)
            if abs(BrM_ex) > 1e-4:
                errs_BrM.append(abs(BMr[iz, ir] - BrM_ex) / abs(BrM_ex))
            errs_BM.append(math.hypot(BMr[iz, ir] - BrM_ex, BMz[iz, ir] - BzM_ex) / max(math.hypot(BrM_ex, BzM_ex), 1e-12))
            errs_BT.append(math.hypot(BTr[iz, ir] - BrT_ex, BTz[iz, ir] - BzT_ex) / max(math.hypot(BrT_ex, BzT_ex), 1e-12))

    # BDM field balance
    bdm_bal = {}
    for tag in ("bc2", "bc1"):
        rb, zb, B = load_field_csv(os.path.join(TMP, f"bdm_{tag}_fields.csv"))
        izb0 = int(np.searchsorted(zb, 0.0))
        ir = 48
        r = float(rb[ir])
        f_top = float(2 * math.pi * np.trapezoid(rb[:ir + 1] * B["Bz8"][-1, :ir + 1], rb[:ir + 1]))
        f_bot = float(2 * math.pi * np.trapezoid(rb[:ir + 1] * B["Bz8"][0, :ir + 1], rb[:ir + 1]))
        f_rc = float(2 * math.pi * r * np.trapezoid(B["Br8"][izb0:, ir], zb[izb0:]))
        f_rh = float(2 * math.pi * r * np.trapezoid(B["Br8"][:izb0 + 1, ir], zb[:izb0 + 1]))
        bdm_bal[tag] = {"r": r, "top": f_top, "bot": f_bot, "rad_cfl": f_rc, "rad_had": f_rh, "balance": f_top - f_bot + f_rc + f_rh}

    # Copy small 3D z-profiles
    for fn in ("dbg_str_profile.csv", "dbg_bcn_profile.csv", "pin3_r0_profile.csv",
               "pin3_r3_profile.csv", "rel_boojum_29_profile.csv",
               "su3_str_21_profile.csv", "su3_rel_21_profile.csv",
               "su3_str_25_profile.csv", "su3_rel_25_profile.csv"):
        src = os.path.join(TMP, fn)
        if os.path.exists(src):
            with open(src) as fs, open(os.path.join(DATA, fn), "w") as fd:
                fd.write(fs.read())

    # analytic_summary.json
    summary = {
        "proton_P1_w025_e06_gs15": {
            "gM": gM, "sinQ": sQ, "cosQ": cQ,
            "Phi_M_p_exact": PhiMp, "Phi_tilde_p_exact": PhiTp,
            "lam_M_exact": lamM, "lam_M_fit_r988": lam_fit, "lam_p_exact": lamP,
            "sharp_pearl_slope_1sided": PhiMp ** 2 / (4 * math.pi * lamM),
            "sharp_pearl_slope_2sided": PhiMp ** 2 / (4 * math.pi * (lamM + sQ * sQ * lamP)),
            "BrM_med_rel_err_r6_14_z2_12": float(np.median(errs_BrM)),
            "BM_vec_med_rel_err_r6_14_z2_12": float(np.median(errs_BM)),
            "BT_vec_med_rel_err_r6_14_z2_12": float(np.median(errs_BT)),
        },
        "e0_gs15_sharp_pearl_slope": (4 * math.pi / (math.sqrt(3) * 1.5)) ** 2 / (4 * math.pi / (1.5 * vPhi)),
        "bdm_flux_balance": bdm_bal,
        "eps_s_025_3vortex_sum": {
            "phi3_tot": 3.373028,
            "phi8_tot": 1.947417,
            "ratio": 3.373028 / 1.947417,
            "sqrt3": math.sqrt(3.0),
        },
    }
    # Compute exact eps_s sum directly from cyl_suites.csv
    es_rows = [r for r in all_cyl_suites if r["e"] == 0 and r["kappa_H"] == 1 and r["w"] == 1 and r["gs"] == 1.5 and r["m02_H"] != -0.1021505422]
    if len(es_rows) == 3:
        p3 = sum(r["phi3_top"] for r in es_rows)
        p8 = sum(r["phi8_top"] for r in es_rows)
        summary["eps_s_025_3vortex_sum"] = {"phi3_tot": p3, "phi8_tot": p8, "ratio": p3 / p8, "sqrt3": math.sqrt(3.0)}

    with open(os.path.join(DATA, "analytic_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("Wrote compact tables to", DATA)
    for fn in sorted(os.listdir(DATA)):
        print(" ", fn, os.path.getsize(os.path.join(DATA, fn)), "bytes")


if __name__ == "__main__":
    main()
