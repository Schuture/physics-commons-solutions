#!/usr/bin/env python3
"""
Compile the machine-parsed, verified, multi-observable localized FRB catalog
for PC-004019 from directly opened arXiv LaTeX sources and official repositories:
  1. Wang & Fang (Oct 2026, arXiv:2610.23333): 136 localized FRBs (Table A1: RA,
     Dec, DM_obs, z, NE2025 DM_MW_disk, YT2020 DM_MW_halo, PRS flag) + 20-host
     optical q=b/a and Gfinder group-count excess X (Table A2).
  2. Verdi et al. (DSA-110, Sep 2026, arXiv:2609.30616): 43 localized DSA-110 FRBs
     (Table A2: z, DM, RM_obs, RM_host, RM_host_err, observer-frame tau_1GHz
     detections and censored upper limits '<', Delta_nu).
  3. Marnoch et al. (Oct 2026, arXiv:2610.13062): 34 active CRAFT host GALFIT
     axis ratios q=b/a (tables/craft_sample.tex).
  4. Khrykin et al. (FLIMFLAM DR1, ApJ 2024/2025, arXiv:2402.00505): 8 localized
     FRBs with independent ARGO DM_IGM (f_IGM=1) and mapped foreground halo
     DM_halo_fg (f_gas=1) + host halo DM_host_halo (Table 3).
  5. Khrykin et al. (Dec 2025, arXiv:2509.08896): 14 localized FLIMFLAM+MUSE FRBs
     with RM_obs and Hutschenreuter+22 RM_MW (Table 1).
  6. Gordon et al. (ApJ 2024, arXiv:2311.10815): z=1.017 FRB 20220610A compact
     group DM_IGrM = 82 +/- 27 pc cm^-3, RM_host = 860 rad m^-2, tau_1.27GHz = 1.88 ms.
  7. Official repositories: github.com/FRBs/FRB (NE2001 DMISM, extra RM, 9 pulse
     scattering measurements, 19 Galaxy host b/a) & liamconnor/frb_baryon_connor2024
     (69-FRB baryon benchmark CSV) + Zhou et al. (Nov 2026, arXiv:2611.28068)
     92-FRB benchmark table.

All compiled outputs are saved compactly under submission/PC-004019/data/ so
downstream inference runs 100% offline.
"""
import csv
import glob
import json
import os
import re
import shutil
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
TMP_DIR = os.path.abspath(os.path.join(BASE_DIR, "..", "..", ".tmp", "PC-004019"))
os.makedirs(DATA_DIR, exist_ok=True)


def norm_frb_id(raw: str) -> str:
    """Normalize FRB names to canonical 'FRBYYYYMMDDX' (e.g., FRB20190608B)."""
    s = raw.strip().replace("~", "").replace(" ", "").replace("*", "")
    s = re.sub(r"\\tmark\[.*?\]", "", s)
    s = re.sub(r"\\tablenotemark\{.*?\}", "", s)
    s = s.replace("$", "").replace("^", "").replace("{", "").replace("}", "")
    s = re.sub(r"^FRB", "", s, flags=re.I)
    # Convert 6-digit YYMMDDX -> 20YYMMDDX
    if re.match(r"^\d{6}[A-Z]$", s):
        s = "20" + s
    # Known FLIMFLAM DR1 naming aliases -> canonical TNS names
    aliases = {
        "20211127A": "20211127I",
        "20190608A": "20190608B",
    }
    s = aliases.get(s, s)
    return "FRB" + s


def parse_val_err(cell: str):
    """Parse LaTeX number, '$v \\pm e$', '$v^{+u}_{-d}$', or '$<v$'."""
    s = cell.strip()
    s = re.sub(r"\\tmark\[.*?\]", "", s)
    s = s.replace("$", "").replace("~", "").replace(",", "").strip()
    if not s or s in ("--", "-", "---", "N/A", "..."):
        return None, None, False
    is_ul = False
    if s.startswith("<") or s.startswith(r"\lesssim") or s.startswith(r"\le"):
        is_ul = True
        s = re.sub(r"^(<|\\lesssim|\\le)\s*", "", s)
    # Match v \pm e
    m = re.match(r"^([+-]?\d+(?:\.\d+)?)\s*\\pm\s*([+-]?\d+(?:\.\d+)?)$", s)
    if m:
        return float(m.group(1)), float(m.group(2)), is_ul
    # Match v^{+u}_{-d} or v_{-d}^{+u}
    m = re.match(r"^([+-]?\d+(?:\.\d+)?)\s*\^\{\+?([+-]?\d+(?:\.\d+)?)\}_\{-?([+-]?\d+(?:\.\d+)?)\}$", s)
    if m:
        v = float(m.group(1))
        e = 0.5 * (abs(float(m.group(2))) + abs(float(m.group(3))))
        return v, e, is_ul
    m = re.match(r"^([+-]?\d+(?:\.\d+)?)\s*_\{-?([+-]?\d+(?:\.\d+)?)\}\^\{\+?([+-]?\d+(?:\.\d+)?)\}$", s)
    if m:
        v = float(m.group(1))
        e = 0.5 * (abs(float(m.group(2))) + abs(float(m.group(3))))
        return v, e, is_ul
    # Match compact uncertainty 0.669(8)
    m = re.match(r"^([+-]?\d+(?:\.\d+)?)\((\d+)\)$", s)
    if m:
        v_str, e_dig = m.group(1), m.group(2)
        v = float(v_str)
        if "." in v_str:
            dec = len(v_str.split(".")[1])
            e = float(e_dig) * (10.0 ** (-dec))
        else:
            e = float(e_dig)
        return v, e, is_ul
    # Plain float
    m = re.match(r"^([+-]?\d+(?:\.\d+)?)", s)
    if m:
        return float(m.group(1)), None, is_ul
    return None, None, is_ul


def parse_wang_fang_2610_23333():
    """Parse Table A1 (136 FRBs) and Table A2 (20 hosts with q=b/a & Gfinder X)."""
    path = os.path.join(TMP_DIR, "latex", "2610.23333", "sample701.tex")
    txt = open(path).read()

    # Table A1
    m1 = re.search(r"\\label\{tab:frb-sample\}.*?\\startdata(.*?)\\enddata", txt, re.S)
    parent = {}
    for line in m1.group(1).splitlines():
        line = line.strip()
        if not line or line.startswith("%") or "&" not in line:
            continue
        line = re.sub(r"\\\\.*$", "", line).strip()
        cols = [c.strip() for c in line.split("&")]
        if len(cols) < 10:
            continue
        fid = norm_frb_id(cols[0])
        parent[fid] = {
            "frb_id": fid,
            "ra_deg": float(cols[1]),
            "dec_deg": float(cols[2]),
            "dm_obs": float(cols[4]),
            "z": float(cols[5]),
            "dm_mw_ne2025": float(cols[6]),
            "dm_mw_yt2020": float(cols[7]),
            "in_gfinder": cols[8].strip().lower() == "yes",
            "is_prs": cols[9].strip().lower() == "yes",
            "source_primary": "2610.23333",
        }

    # Table A2 (20 hosts with q=b/a and Gfinder X)
    m2 = re.search(r"\\label\{tab:host-analysis-inputs\}.*?\\startdata(.*?)\\enddata", txt, re.S)
    host20 = {}
    for line in m2.group(1).splitlines():
        line = line.strip()
        if not line or line.startswith("%") or "&" not in line:
            continue
        line = re.sub(r"\\\\.*$", "", line).strip()
        cols = [c.strip() for c in line.split("&")]
        if len(cols) < 7:
            continue
        fid = norm_frb_id(cols[0])
        q_val, q_err, _ = parse_val_err(cols[1])
        X_val = int(float(cols[2].strip()))
        host20[fid] = {"b_over_a": q_val, "b_over_a_err": q_err, "gfinder_X": X_val}
    return parent, host20


def parse_verdi_2609_30616():
    """Parse Table A2 (43 localized DSA-110 FRBs with RM, RM_host, tau_1GHz)."""
    path = os.path.join(TMP_DIR, "latex", "2609.30616", "verdi2025.tex")
    txt = open(path).read()
    m = re.search(r"\\label\{table:burst_props\}.*?\\startdata(.*?)\\enddata", txt, re.S)
    out = {}
    for line in m.group(1).splitlines():
        line = line.strip()
        if not line or line.startswith("\\hline") or line.startswith("%") or "&" not in line:
            continue
        line = re.sub(r"\\\\.*$", "", line).strip()
        cols = [c.strip() for c in line.split("&")]
        if len(cols) < 11:
            continue
        fid = norm_frb_id(cols[0])
        z_val, _, _ = parse_val_err(cols[1])
        dm_val, _, _ = parse_val_err(cols[2])
        rm_obs, rm_obs_err, _ = parse_val_err(cols[4])
        rm_host, rm_host_err, _ = parse_val_err(cols[5])
        tau_val, tau_err, tau_ul = parse_val_err(cols[7])
        b_gal, _, _ = parse_val_err(cols[10])
        out[fid] = {
            "z": z_val,
            "dm_obs": dm_val,
            "rm_obs": rm_obs,
            "rm_obs_err": rm_obs_err,
            "rm_host": rm_host,
            "rm_host_err": rm_host_err,
            "tau_1ghz_obs_ms": tau_val,
            "tau_1ghz_obs_err_ms": tau_err,
            "tau_is_ul": tau_ul,
            "b_gal_deg": b_gal,
            "in_verdi26": True,
            "intervening_scatt_flag": (fid == "FRB20221219A"),
        }
    return out


def parse_marnoch_2610_13062():
    """Parse active CRAFT hosts with GALFIT q=b/a from tables/craft_sample.tex."""
    path = os.path.join(TMP_DIR, "latex", "2610.13062", "tables", "craft_sample.tex")
    out = {}
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("%") or not re.match(r"^20\d{6}[A-Z]", s):
            continue
        s = re.sub(r"\\\\.*$", "", s).strip()
        cols = [c.strip() for c in s.split("&")]
        if len(cols) < 8:
            continue
        fid = norm_frb_id(cols[0])
        q_val, q_err, _ = parse_val_err(cols[6])
        if q_val is not None and 0.0 < q_val <= 1.0:
            out[fid] = {"b_over_a": q_val, "b_over_a_err": q_err, "b_over_a_src": "2610.13062"}
    return out


def parse_flimflam_2402_00505():
    """Parse FLIMFLAM DR1 Table 3 (8 FRBs with ARGO DM_IGM & mapped foreground halos)."""
    path = os.path.join(TMP_DIR, "latex", "2402.00505", "cobra_dr1.tex")
    txt = open(path).read()
    m = re.search(r"\\label\{tbl:tab_dms\}.*?\\startdata(.*?)\\enddata", txt, re.S)
    out = {}
    for line in m.group(1).splitlines():
        s = line.strip()
        if not s or s.startswith("%") or "&" not in s:
            continue
        s = re.sub(r"\\\\.*$", "", s).strip()
        cols = [c.strip() for c in s.split("&")]
        if len(cols) < 8:
            continue
        fid = norm_frb_id(cols[0])
        z_v, _, _ = parse_val_err(cols[1])
        dm_argo, dm_argo_e, _ = parse_val_err(cols[2])
        dm_fg, dm_fg_e, _ = parse_val_err(cols[3])
        dm_hh, dm_hh_e, _ = parse_val_err(cols[4])
        logm, _, _ = parse_val_err(cols[5])
        dm_mw, _, _ = parse_val_err(cols[6])
        dm_frb, _, _ = parse_val_err(cols[7])
        out[fid] = {
            "frb_id": fid,
            "z": z_v,
            "dm_argo_f1": dm_argo,
            "dm_argo_f1_err": dm_argo_e,
            "dm_fg_halo_fgas1": dm_fg,
            "dm_fg_halo_fgas1_err": dm_fg_e,
            "dm_host_halo_fgas1": dm_hh,
            "dm_host_halo_fgas1_err": dm_hh_e,
            "log10_mhalo_host": logm,
            "dm_mw_flimflam": dm_mw,
            "dm_obs_flimflam": dm_frb,
        }
    return out


def parse_khrykin_rm_2509_08896():
    """Parse Khrykin et al. (Dec 2025) Table 1 (14 FRBs with RM_obs and RM_MW)."""
    path = os.path.join(TMP_DIR, "latex", "2509.08896", "aa57213-25.tex")
    txt = open(path).read()
    out = {}
    for line in txt.splitlines():
        s = line.strip()
        if not s.startswith("FRB~") or "&" not in s:
            continue
        s = re.sub(r"\\NN.*$", "", s).strip()
        cols = [c.strip() for c in s.split("&")]
        if len(cols) < 7:
            continue
        fid = norm_frb_id(cols[0])
        z_v, _, _ = parse_val_err(cols[3])
        dm_v, _, _ = parse_val_err(cols[4])
        rm_obs, rm_obs_e, _ = parse_val_err(cols[5])
        # Fix typo '+14.5 \pm 7.$0' in 2509.08896 LaTeX line 143
        c6 = cols[6].replace("7.$0", "7.0$")
        rm_mw, rm_mw_e, _ = parse_val_err(c6)
        if rm_obs is not None and rm_mw is not None:
            rm_exgal = rm_obs - rm_mw
            rm_exgal_e = np.hypot(rm_obs_e or 0.0, rm_mw_e or 10.0)
            rm_host = rm_exgal * (1.0 + z_v) ** 2
            rm_host_e = rm_exgal_e * (1.0 + z_v) ** 2
            out[fid] = {
                "z": z_v,
                "dm_obs": dm_v,
                "rm_obs": rm_obs,
                "rm_obs_err": rm_obs_e,
                "rm_mw": rm_mw,
                "rm_mw_err": rm_mw_e,
                "rm_host": rm_host,
                "rm_host_err": rm_host_e,
                "in_khrykin25": True,
            }
    return out


def parse_frbs_repo():
    """Parse NE2001 DMISM, RM, pulse scattering, and Galaxy b/a from github.com/FRBs/FRB."""
    frb_dir = os.path.join(TMP_DIR, "downloads", "FRB", "frb", "data", "FRBs")
    gal_dir = os.path.join(TMP_DIR, "downloads", "FRB", "frb", "data", "Galaxies")
    frbs = {}
    for p in sorted(glob.glob(os.path.join(frb_dir, "FRB*.json"))):
        d = json.load(open(p))
        fid = norm_frb_id(d.get("FRB", os.path.basename(p).replace(".json", "")))
        rec = {}
        if "DMISM" in d and isinstance(d["DMISM"], dict):
            rec["dm_mw_ne2001"] = float(d["DMISM"]["value"])
        if "RM" in d and isinstance(d["RM"], dict):
            rec["rm_obs_repo"] = float(d["RM"]["value"])
            if "RM_err" in d and isinstance(d["RM_err"], dict):
                rec["rm_obs_err_repo"] = float(d["RM_err"]["value"])
        if "pulse" in d and isinstance(d["pulse"], dict):
            ts = d["pulse"].get("tscatt")
            fq = d["pulse"].get("freq")
            if isinstance(ts, dict) and ts.get("value") is not None and isinstance(fq, dict) and fq.get("value"):
                freq_ghz = float(fq["value"])
                tau_1ghz = float(ts["value"]) * (freq_ghz / 1.0) ** 4.0
                te = d["pulse"].get("tscatt_err")
                tau_err = float(te["value"]) * (freq_ghz / 1.0) ** 4.0 if isinstance(te, dict) and te.get("value") else None
                rec["tau_1ghz_obs_ms_repo"] = tau_1ghz
                rec["tau_1ghz_obs_err_ms_repo"] = tau_err
        if "repeater" in d:
            rec["is_repeater"] = bool(d["repeater"])
        frbs[fid] = rec

    gals = {}
    for p in sorted(glob.glob(os.path.join(gal_dir, "*", "*_host.json"))):
        d = json.load(open(p))
        fid = norm_frb_id(d.get("FRB", os.path.basename(os.path.dirname(p))))
        morph = d.get("morphology", {})
        if isinstance(morph, dict) and morph.get("b/a") is not None:
            q_val = float(morph["b/a"])
            q_err = float(morph["b/a_err"]) if morph.get("b/a_err") is not None else None
            if 0.0 < q_val <= 1.0:
                gals[fid] = {"b_over_a": q_val, "b_over_a_err": q_err, "b_over_a_src": "FRBs/FRB"}
    return frbs, gals


def parse_connor24_and_zhou26():
    """Copy Connor+24 69-FRB CSV and parse Zhou+26 92-FRB table for limiting-case benchmarks."""
    c_src = os.path.join(TMP_DIR, "downloads", "frbsample_connor0924.csv")
    c_dst = os.path.join(DATA_DIR, "frbsample_connor0924.csv")
    shutil.copy2(c_src, c_dst)

    connor = {}
    with open(c_src) as f:
        for row in csv.DictReader(f):
            fid = norm_frb_id(row["TNSname"])
            connor[fid] = {
                "in_connor24": True,
                "connor_baryon_sample": row.get("baryon_sample", "").strip() == "True",
                "dm_mw_ne2001_connor": float(row["ne2001"]) if row.get("ne2001") else None,
            }

    # Parse Zhou et al. (Nov 2026, arXiv:2611.28068) Table 1 (92 FRBs)
    z_tex = open(os.path.join(TMP_DIR, "latex", "2611.28068", "arxiv.tex")).read()
    m = re.search(r"\\label\{tab:frb\}.*?\\startdata(.*?)\\enddata", z_tex, re.S)
    zhou_rows = []
    zhou_map = {}
    for line in m.group(1).splitlines():
        s = line.strip()
        if not s or s.startswith("%") or "&" not in s:
            continue
        s = re.sub(r"\\\\.*$", "", s).strip()
        cols = [c.strip() for c in s.split("&")]
        # Two-column layout: 5 cols left, 5 cols right
        for offset in (0, 5):
            if len(cols) >= offset + 4 and cols[offset].strip():
                fid = norm_frb_id(cols[offset])
                zv, _, _ = parse_val_err(cols[offset + 1])
                dmv, _, _ = parse_val_err(cols[offset + 2])
                mwv, _, _ = parse_val_err(cols[offset + 3])
                if zv is not None and dmv is not None and mwv is not None:
                    zhou_rows.append({"frb_id": fid, "z": zv, "dm_obs": dmv, "dm_mw_ism": mwv})
                    zhou_map[fid] = {"in_zhou26": True, "dm_mw_ism_zhou26": mwv}

    z_dst = os.path.join(DATA_DIR, "zhou26_92frbs.csv")
    with open(z_dst, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["frb_id", "z", "dm_obs", "dm_mw_ism"])
        w.writeheader()
        w.writerows(zhou_rows)
    return connor, zhou_map


def build_all():
    parent, host20 = parse_wang_fang_2610_23333()
    verdi = parse_verdi_2609_30616()
    marnoch = parse_marnoch_2610_13062()
    flimflam = parse_flimflam_2402_00505()
    khrykin_rm = parse_khrykin_rm_2509_08896()
    repo_frb, repo_gal = parse_frbs_repo()
    connor, zhou_map = parse_connor24_and_zhou26()

    # Save FLIMFLAM DR1 table separately as clean CSV
    ff_fields = [
        "frb_id", "z", "dm_argo_f1", "dm_argo_f1_err", "dm_fg_halo_fgas1",
        "dm_fg_halo_fgas1_err", "dm_host_halo_fgas1", "dm_host_halo_fgas1_err",
        "log10_mhalo_host", "dm_mw_flimflam", "dm_obs_flimflam",
    ]
    with open(os.path.join(DATA_DIR, "flimflam_dr1.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ff_fields)
        w.writeheader()
        for fid in sorted(flimflam):
            w.writerow(flimflam[fid])

    # Add any Verdi DSA-110 FRBs not already in Wang & Fang's 136 parent catalog
    # (for those, compute YT2020 approx ~ 35 pc cm^-3 and NE2001 from repo/Connor/Zhou if present)
    extra_verdi = 0
    for fid, vd in verdi.items():
        if fid not in parent:
            # Estimate NE2001/disk DM from Verdi DM_obs - DM_host/(1+z) - Macquart(z) only if no disk model;
            # better: check Connor/repo/Zhou first!
            mw_disk = None
            if fid in connor and connor[fid]["dm_mw_ne2001_connor"] is not None:
                mw_disk = connor[fid]["dm_mw_ne2001_connor"]
            elif fid in repo_frb and "dm_mw_ne2001" in repo_frb[fid]:
                mw_disk = repo_frb[fid]["dm_mw_ne2001"]
            elif fid in zhou_map:
                mw_disk = zhou_map[fid]["dm_mw_ism_zhou26"]
            if mw_disk is not None:
                parent[fid] = {
                    "frb_id": fid,
                    "ra_deg": "",
                    "dec_deg": "",
                    "dm_obs": vd["dm_obs"],
                    "z": vd["z"],
                    "dm_mw_ne2025": mw_disk,
                    "dm_mw_yt2020": 35.0,
                    "in_gfinder": False,
                    "is_prs": False,
                    "source_primary": "2609.30616",
                }
                extra_verdi += 1

    # Merge all layers cleanly into unified table
    rows = []
    mismatches = []
    for fid in sorted(parent):
        p = parent[fid]
        row = dict(p)

        # NE2001 disk DM (for Galactic model systematic comparison)
        ne2001 = None
        if fid in connor and connor[fid]["dm_mw_ne2001_connor"] is not None:
            ne2001 = connor[fid]["dm_mw_ne2001_connor"]
        elif fid in repo_frb and "dm_mw_ne2001" in repo_frb[fid]:
            ne2001 = repo_frb[fid]["dm_mw_ne2001"]
        elif fid in zhou_map:
            ne2001 = zhou_map[fid]["dm_mw_ism_zhou26"]
        row["dm_mw_ne2001"] = ne2001 if ne2001 is not None else ""

        # Flags for benchmark subsets
        row["in_connor24"] = connor.get(fid, {}).get("connor_baryon_sample", False)
        row["in_zhou26"] = zhou_map.get(fid, {}).get("in_zhou26", False)
        row["in_verdi26"] = fid in verdi
        row["in_flimflam"] = fid in flimflam
        row["in_khrykin25"] = fid in khrykin_rm

        # RM_host (priority: Verdi 2609.30616 -> Khrykin 2509.08896 -> Gordon 2311.10815)
        rm_host = rm_host_err = rm_src = ""
        if fid in verdi and verdi[fid]["rm_host"] is not None:
            rm_host = verdi[fid]["rm_host"]
            rm_host_err = verdi[fid]["rm_host_err"]
            rm_src = "2609.30616"
            if abs(verdi[fid]["z"] - p["z"]) > 0.01:
                mismatches.append((fid, "z_verdi", p["z"], verdi[fid]["z"]))
        elif fid in khrykin_rm:
            rm_host = round(khrykin_rm[fid]["rm_host"], 2)
            rm_host_err = round(khrykin_rm[fid]["rm_host_err"], 2)
            rm_src = "2509.08896"
        elif fid == "FRB20220610A":
            # Gordon et al. (2311.10815 Sec 4.5.2, quoting Ryder et al. 2023): rest-frame RM_host = 860 rad m^-2
            rm_host = 860.0
            rm_host_err = 30.0
            rm_src = "2311.10815"
        row["rm_host"] = rm_host
        row["rm_host_err"] = rm_host_err
        row["rm_src"] = rm_src

        # Observer-frame tau_1GHz [ms] + censoring flag (priority: Verdi 2609.30616 -> FRBs/FRB -> Gordon 2311.10815)
        tau_obs = tau_err = tau_is_ul = tau_src = ""
        intervening_scatt = False
        if fid in verdi and verdi[fid]["tau_1ghz_obs_ms"] is not None:
            tau_obs = verdi[fid]["tau_1ghz_obs_ms"]
            tau_err = verdi[fid]["tau_1ghz_obs_err_ms"] if verdi[fid]["tau_1ghz_obs_err_ms"] is not None else ""
            tau_is_ul = verdi[fid]["tau_is_ul"]
            tau_src = "2609.30616"
            intervening_scatt = verdi[fid]["intervening_scatt_flag"]
        elif fid in repo_frb and "tau_1ghz_obs_ms_repo" in repo_frb[fid]:
            tau_obs = round(repo_frb[fid]["tau_1ghz_obs_ms_repo"], 5)
            tau_err = round(repo_frb[fid]["tau_1ghz_obs_err_ms_repo"], 5) if repo_frb[fid]["tau_1ghz_obs_err_ms_repo"] else ""
            tau_is_ul = False
            tau_src = "FRBs/FRB"
        elif fid == "FRB20220610A":
            # Ryder et al. 2023 / Gordon et al. 2311.10815: 1.88 +/- 0.02 ms at 1.2725 GHz -> 1 GHz via nu^4
            tau_obs = round(1.88 * (1.2725 ** 4), 4)
            tau_err = round(0.02 * (1.2725 ** 4), 4)
            tau_is_ul = False
            tau_src = "2311.10815"
        row["tau_1ghz_obs_ms"] = tau_obs
        row["tau_1ghz_obs_err_ms"] = tau_err
        row["tau_is_ul"] = tau_is_ul
        row["tau_src"] = tau_src
        row["intervening_scatt_flag"] = intervening_scatt

        # Host optical axis ratio q = b/a (priority: Wang&Fang Tab A2 -> Marnoch 2610.13062 -> FRBs/FRB)
        q_val = q_err = q_src = ""
        if fid in host20:
            q_val = host20[fid]["b_over_a"]
            q_err = host20[fid]["b_over_a_err"]
            q_src = "2610.23333"
        elif fid in marnoch:
            q_val = marnoch[fid]["b_over_a"]
            q_err = marnoch[fid]["b_over_a_err"]
            q_src = "2610.13062"
        elif fid in repo_gal:
            q_val = repo_gal[fid]["b_over_a"]
            q_err = repo_gal[fid]["b_over_a_err"] if repo_gal[fid]["b_over_a_err"] is not None else ""
            q_src = "FRBs/FRB"
        row["b_over_a"] = q_val
        row["b_over_a_err"] = q_err
        row["b_over_a_src"] = q_src

        # Foreground tracers: Gfinder X (2610.23333 Tab A2), FLIMFLAM DR1 (2402.00505 Tab 3), 220610A IGrM (2311.10815)
        row["gfinder_X"] = host20[fid]["gfinder_X"] if fid in host20 else ""
        if fid in flimflam:
            row["flimflam_dm_argo_f1"] = flimflam[fid]["dm_argo_f1"]
            row["flimflam_dm_argo_f1_err"] = flimflam[fid]["dm_argo_f1_err"]
            row["flimflam_dm_fg_fgas1"] = flimflam[fid]["dm_fg_halo_fgas1"]
            row["flimflam_dm_fg_fgas1_err"] = flimflam[fid]["dm_fg_halo_fgas1_err"]
            row["flimflam_dm_host_halo_fgas1"] = flimflam[fid]["dm_host_halo_fgas1"]
        else:
            row["flimflam_dm_argo_f1"] = ""
            row["flimflam_dm_argo_f1_err"] = ""
            row["flimflam_dm_fg_fgas1"] = ""
            row["flimflam_dm_fg_fgas1_err"] = ""
            row["flimflam_dm_host_halo_fgas1"] = ""

        # Compact-group / direct halo obs-frame DM for FRB 20220610A (Gordon+24)
        row["direct_group_dm_obs"] = 82.0 if fid == "FRB20220610A" else ""
        row["direct_group_dm_obs_err"] = 27.0 if fid == "FRB20220610A" else ""

        rows.append(row)

    out_csv = os.path.join(DATA_DIR, "frb_unified_catalog.csv")
    fieldnames = list(rows[0].keys())
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    # Print comprehensive audit
    n_tot = len(rows)
    n_nonprs = sum(not r["is_prs"] for r in rows)
    n_rm = sum(r["rm_host"] != "" and not r["is_prs"] for r in rows)
    n_tau_det = sum(r["tau_1ghz_obs_ms"] != "" and r["tau_is_ul"] is False and not r["is_prs"] for r in rows)
    n_tau_ul = sum(r["tau_1ghz_obs_ms"] != "" and r["tau_is_ul"] is True and not r["is_prs"] for r in rows)
    n_ba = sum(r["b_over_a"] != "" and not r["is_prs"] for r in rows)
    n_gfX = sum(r["gfinder_X"] != "" and not r["is_prs"] for r in rows)
    n_ff = sum(r["in_flimflam"] for r in rows)
    n_ne2001 = sum(r["dm_mw_ne2001"] != "" and not r["is_prs"] for r in rows)
    n_multi = sum(
        (not r["is_prs"]) and (
            int(r["rm_host"] != "") + int(r["tau_1ghz_obs_ms"] != "") +
            int(r["b_over_a"] != "") + int(r["gfinder_X"] != "" or r["in_flimflam"])
        ) >= 2
        for r in rows
    )
    print(f"Compiled {out_csv}: N_total={n_tot} (extra Verdi={extra_verdi}), non-PRS={n_nonprs}, PRS={n_tot-n_nonprs}")
    print(f"  Non-PRS coverage: RM_host={n_rm}, tau_det={n_tau_det}, tau_UL={n_tau_ul} (total tau={n_tau_det+n_tau_ul}), "
          f"host b/a={n_ba}, Gfinder X={n_gfX}, FLIMFLAM DR1={n_ff}, NE2001={n_ne2001}, >=2 aux obs={n_multi}")
    print(f"  Benchmark subsets: Connor24 baryon_sample={sum(r['in_connor24'] for r in rows)}, Zhou26={sum(r['in_zhou26'] for r in rows)}")
    if mismatches:
        print(f"  Cross-catalog z differences (>0.01): {mismatches}")


if __name__ == "__main__":
    build_all()
